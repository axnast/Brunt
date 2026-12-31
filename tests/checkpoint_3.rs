//! Stage 1 checkpoint 3, as tests: elastic–plastic bar, uniaxial J2 with linear
//! isotropic hardening.

use axn::plastic1d::{J2Linear1D, PlasticState};
use axn::plastic_bar::PlasticBar;

const E: f64 = 68.5e9;
const RHO: f64 = 2700.0;
const L: f64 = 0.5;
const A: f64 = 1.0e-4;
const SIGMA_Y0: f64 = 200.0e6;
const H: f64 = 1.0e9;
const EPS_END: f64 = 0.02;
const LOAD_FACTOR: f64 = 2000.0;

fn material(hardening: f64) -> J2Linear1D {
    J2Linear1D {
        e_mod: E,
        yield_stress: SIGMA_Y0,
        hardening,
    }
}

fn closed_form(m: &J2Linear1D, eps: f64) -> f64 {
    let eps_y = m.yield_stress / m.e_mod;
    if eps <= eps_y {
        m.e_mod * eps
    } else {
        m.yield_stress + m.plastic_tangent() * (eps - eps_y)
    }
}

struct Run {
    sigma_end: f64,
    eps_p_end: f64,
    strain_spread: f64,
    energy_error: f64,
}

fn run(m: J2Linear1D, nel: usize) -> Run {
    let c = (E / RHO).sqrt();
    let t_end = LOAD_FACTOR * L / c;
    let v_ramp = EPS_END * L / t_end;

    let mut bar = PlasticBar::new(m, RHO, A, L, nel);
    bar.set_dt(0.5 * bar.stability_dt());
    let steps = (t_end / bar.dt).ceil() as usize;
    let last = bar.nnodes() - 1;

    for k in 1..=steps {
        bar.step();
        bar.u[last] = v_ramp * k as f64 * bar.dt;
        bar.v[last] = v_ramp;
    }

    let strains: Vec<f64> = (0..nel).map(|e| bar.strain(e)).collect();
    let mean = strains.iter().sum::<f64>() / nel as f64;
    let spread = strains.iter().fold(0.0f64, |acc, s| acc.max((s - mean).abs())) / mean.abs();

    // External work: bilinear force-displacement path.
    let u_end = bar.u[last];
    let f_end = bar.stress[nel / 2] * A;
    let eps_y = m.yield_stress / m.e_mod;
    let u_y = eps_y * L;
    let work = if u_end <= u_y {
        0.5 * f_end * u_end
    } else {
        let f_y = m.yield_stress * A;
        0.5 * f_y * u_y + 0.5 * (f_y + f_end) * (u_end - u_y)
    };
    let stored = bar.kinetic_energy() + bar.strain_energy() + bar.plastic_dissipation();
    let energy_error = (stored - work).abs() / work.abs();

    Run {
        sigma_end: bar.stress[nel / 2],
        eps_p_end: bar.state[nel / 2].eps_p,
        strain_spread: spread,
        energy_error,
    }
}

#[test]
fn return_map_matches_bilinear_curve() {
    let m = material(H);
    let mut st = PlasticState::default();
    let mut eps = 0.0;
    let de = 1e-4;
    for _ in 0..200 {
        eps += de;
        st = m.update(eps, &st);
    }
    let exact = closed_form(&m, eps);
    println!("sigma {:.6e}, closed {:.6e}", st.stress, exact);
    assert!((st.stress - exact).abs() / exact < 1e-9);
}

#[test]
fn elastic_increment_below_yield_has_no_plastic_strain() {
    let m = material(H);
    let st = m.update(0.5 * SIGMA_Y0 / E, &PlasticState::default());
    assert_eq!(st.alpha, 0.0);
    assert_eq!(st.eps_p, 0.0);
}

#[test]
fn perfectly_plastic_saturates_at_yield() {
    let m = material(0.0);
    let st = m.update(0.05, &PlasticState::default());
    println!("sigma {:.6e}", st.stress);
    assert!((st.stress - SIGMA_Y0).abs() / SIGMA_Y0 < 1e-12);
}

#[test]
fn hardening_modulus_changes_plastic_tangent() {
    let m = material(H);
    let expected = E * H / (E + H);
    assert!((m.plastic_tangent() - expected).abs() < 1e-6);
}

#[test]
fn checkpoint_3_stress_matches_closed_form() {
    let m = material(H);
    let exact = closed_form(&m, EPS_END);
    let r = run(m, 100);
    let err = 100.0 * (r.sigma_end - exact) / exact;
    println!("sigma {:.6e}, closed {:.6e}, error {:.5}%", r.sigma_end, exact, err);
    assert!(err.abs() <= 0.5, "limit 0.5%, got {err:.5}%");
}

#[test]
fn checkpoint_3_strain_is_uniform() {
    let r = run(material(H), 100);
    println!("strain spread {:.3e}", r.strain_spread);
    assert!(r.strain_spread <= 1.0e-2, "spread {:.3e}", r.strain_spread);
}

#[test]
fn checkpoint_3_energy_balances() {
    let r = run(material(H), 100);
    println!("energy error {:.3e}", r.energy_error);
    assert!(r.energy_error <= 1.0e-3, "error {:.3e}", r.energy_error);
}

#[test]
fn checkpoint_3_hardening_sweep() {
    for h in [5.0e8, 1.0e9, 5.0e9, 2.0e10] {
        let m = material(h);
        let exact = closed_form(&m, EPS_END);
        let r = run(m, 50);
        let err = 100.0 * (r.sigma_end - exact) / exact;
        println!("H = {h:.1e}: error {err:.5}%");
        assert!(err.abs() <= 0.5, "H={h:.1e}, error {err:.5}%");
    }
}

#[test]
fn checkpoint_3_eps_p_matches_closed_form() {
    let m = material(H);
    let exact = closed_form(&m, EPS_END);
    let r = run(m, 100);
    let eps_p_exact = EPS_END - exact / E;
    let err = (r.eps_p_end - eps_p_exact).abs() / eps_p_exact;
    println!(
        "eps_p {:.6e}, closed {:.6e}, relative error {:.3e}",
        r.eps_p_end, eps_p_exact, err
    );
    assert!(err <= 1.0e-2, "eps_p relative error {err:.3e}");
}
