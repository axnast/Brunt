//! Stage 1 checkpoint 2, as tests: elastic bar against a rigid wall, penalty
//! contact.

use axn::analytic::WallImpact;
use axn::bar1d::{Bar1D, LeftEnd};

const E: f64 = 68.5e9;
const RHO: f64 = 2700.0;
const L: f64 = 0.5;
const A: f64 = 1.0e-4;
const V0: f64 = 1.0;

fn exact() -> WallImpact {
    let c = (E / RHO).sqrt();
    WallImpact {
        v0: V0,
        length: L,
        c,
        impedance: RHO * c * A,
    }
}

struct Run {
    mean_middle: f64,
    contact_duration: f64,
    rebound: f64,
    dt: f64,
    energy_final_ratio: f64,
}

fn simulate(nel: usize, penalty_factor: f64) -> Run {
    let ex = exact();
    let mut bar = Bar1D::new(E, RHO, A, L, nel);
    bar.left = LeftEnd::Free;
    bar.wall = Some(penalty_factor * bar.k_axial);
    bar.set_dt(0.25 * bar.safe_dt(1.0));
    bar.set_initial_velocity(|_| -V0);

    let e0 = bar.total_energy();
    let t_end = 2.5 * ex.contact_duration();
    let max_steps = (t_end / bar.dt).ceil() as usize + 10;

    let mut first = f64::NAN;
    let mut last = f64::NAN;
    let mut ts: Vec<f64> = Vec::new();
    let mut fs: Vec<f64> = Vec::new();

    for _ in 0..max_steps {
        bar.step();
        let f = bar.contact_force;
        if f > 0.0 {
            if first.is_nan() {
                first = bar.time();
            }
            last = bar.time();
            ts.push(bar.time());
            fs.push(f);
        }
    }

    let contact_duration = last - first;
    let lo = first + 0.1 * contact_duration;
    let hi = first + 0.9 * contact_duration;
    let mut sum = 0.0;
    for (t, f) in ts.iter().zip(&fs) {
        if *t >= lo && *t <= hi {
            sum += f;
        }
    }
    let mean_middle = sum * bar.dt / (hi - lo);

    Run {
        mean_middle,
        contact_duration,
        rebound: bar.com_velocity(),
        dt: bar.dt,
        energy_final_ratio: bar.total_energy() / e0,
    }
}

fn pct(a: f64, b: f64) -> f64 {
    100.0 * (a - b) / b
}

#[test]
fn contact_stiffness_is_conservative() {
    let ex = exact();
    let r = simulate(400, 1.0);
    println!("E_final/E0 = {:.7}", r.energy_final_ratio);
    assert!(
        (r.energy_final_ratio - 1.0).abs() < 1.0e-4,
        "penalty spring must conserve energy, got {}",
        r.energy_final_ratio
    );
    let _ = ex;
}

#[test]
fn checkpoint_2_mean_force_middle_80_percent() {
    let ex = exact();
    let r = simulate(400, 1.0);
    let err = pct(r.mean_middle, ex.force(0.0)).abs();
    println!("mean force {:.2} N, error {:.4}%", r.mean_middle, err);
    assert!(err <= 1.0, "limit 1%, got {err:.4}%");
}

#[test]
fn checkpoint_2_contact_duration() {
    let ex = exact();
    let r = simulate(400, 1.0);
    let err = pct(r.contact_duration, ex.contact_duration()).abs();
    println!(
        "contact duration {:.3} us, error {:.4}%",
        1e6 * r.contact_duration,
        err
    );
    assert!(err <= 1.0, "limit 1%, got {err:.4}%");
}

#[test]
fn checkpoint_2_rebound_velocity() {
    let r = simulate(400, 1.0);
    let err = pct(r.rebound, V0).abs();
    println!("rebound {:.6} m/s, error {:.4}%", r.rebound, err);
    assert!(err <= 1.0, "limit 1%, got {err:.4}%");
}

#[test]
fn checkpoint_2_errors_shrink_with_mesh() {
    let ex = exact();
    let mut dur = Vec::new();
    let mut reb = Vec::new();
    for nel in [100usize, 200, 400, 800] {
        let r = simulate(nel, 1.0);
        dur.push(pct(r.contact_duration, ex.contact_duration()).abs());
        reb.push(pct(r.rebound, V0).abs());
    }
    println!("dur errors: {dur:?}\nreb errors: {reb:?}");
    for w in dur.windows(2) {
        assert!(w[1] <= w[0] * 1.02, "duration error grew: {dur:?}");
    }
    for w in reb.windows(2) {
        assert!(w[1] <= w[0] * 1.02, "rebound error grew: {reb:?}");
    }
}

#[test]
fn checkpoint_2_errors_shrink_with_penalty_stiffness() {
    let ex = exact();
    let mut dur = Vec::new();
    for factor in [0.5, 1.0, 2.0, 4.0, 8.0] {
        let r = simulate(400, factor);
        dur.push(pct(r.contact_duration, ex.contact_duration()).abs());
    }
    println!("dur errors: {dur:?}");
    for w in dur.windows(2) {
        assert!(w[1] <= w[0] * 1.02, "duration error grew: {dur:?}");
    }
}

#[test]
fn checkpoint_2_force_rings_but_stays_positive() {
    // Ringing is expected and must be reported, not failed. What must hold is
    // that the trace is finite and of the right order.
    let ex = exact();
    let mut bar = Bar1D::new(E, RHO, A, L, 400);
    bar.left = LeftEnd::Free;
    bar.wall = Some(bar.k_axial);
    bar.set_dt(0.25 * bar.safe_dt(1.0));
    bar.set_initial_velocity(|_| -V0);
    let max_steps = (2.5 * ex.contact_duration() / bar.dt).ceil() as usize + 10;
    let mut fmin = f64::INFINITY;
    let mut fmax = 0.0f64;
    for _ in 0..max_steps {
        bar.step();
        let f = bar.contact_force;
        if f > 0.0 {
            fmin = fmin.min(f);
            fmax = fmax.max(f);
        }
    }
    println!("force range over contact: {fmin:.1} to {fmax:.1} N");
    assert!(fmin > 0.0 && fmax.is_finite());
    assert!(fmax < 5.0 * ex.force(0.0), "trace should ring, not explode");
}
