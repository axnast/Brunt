//! Stage 1 checkpoint 1, as tests.
//!
//! These are the same measurements `case1_bar` prints, asserted against the
//! limits in `docs/BENCHMARKS.md`. `cargo test` is the gate.

use axn::analytic::FixedFreeMode1;
use axn::bar1d::{Bar1D, EnergyHistory, LeftEnd};

const E: f64 = 68.5e9;
const RHO: f64 = 2700.0;
const L: f64 = 1.0;
const U0: f64 = 0.1e-3;

fn case() -> FixedFreeMode1 {
    FixedFreeMode1 {
        u0: U0,
        length: L,
        c: (E / RHO).sqrt(),
    }
}

fn rms_initial(exact: &FixedFreeMode1, nel: usize) -> f64 {
    let h = L / nel as f64;
    let mut acc = 0.0;
    for i in 0..=nel {
        let e = exact.displacement(i as f64 * h, 0.0);
        acc += e * e;
    }
    (acc / (nel + 1) as f64).sqrt()
}

/// Run a mesh and return (normalised error, energy trend drift, oscillation).
fn run(exact: &FixedFreeMode1, nel: usize, cfl: f64, steps: usize) -> (f64, f64, f64) {
    let mut bar = Bar1D::new(E, RHO, 1.0, L, nel);
    bar.left = LeftEnd::Fixed;
    bar.set_dt(cfl * bar.stability_dt());
    bar.set_initial_displacement(|x| exact.displacement(x, 0.0));
    // Velocities are staggered to `t - dt/2`; initialise them there.
    let half = 0.5 * bar.dt;
    bar.set_initial_velocity(|x| exact.velocity(x, -half));

    let mut hist = EnergyHistory::new(bar.total_energy());
    bar.advance_recording(steps, &mut hist);

    let t = bar.time();
    let mut sq = 0.0;
    for i in 0..bar.nnodes() {
        let d = bar.u[i] - exact.displacement(bar.node_x(i), t);
        sq += d * d;
    }
    let rms = (sq / bar.nnodes() as f64).sqrt();
    (
        rms / rms_initial(exact, nel),
        hist.trend_drift(),
        hist.oscillation(),
    )
}

#[test]
fn wave_speed_matches_material() {
    let bar = Bar1D::new(E, RHO, 1.0, L, 100);
    assert!((bar.wave_speed() - 5036.9).abs() < 0.1);
    assert!((bar.stability_dt() - bar.h / bar.wave_speed()).abs() < 1e-18);
}

#[test]
fn checkpoint_1a_error_at_100_elements() {
    let exact = case();
    let (norm, _, _) = run(&exact, 100, 0.5, 1000);
    println!("normalised error at nel=100: {norm:.4e}");
    assert!(norm <= 1.0e-4, "limit 1.0e-4, got {norm:.4e}");
}

#[test]
fn checkpoint_1b_second_order_convergence() {
    let exact = case();
    let mut rates: Vec<f64> = Vec::new();
    let mut prev: Option<(f64, f64)> = None;
    for nel in [50usize, 100, 200, 400] {
        let (norm, _, _) = run(&exact, nel, 0.5, 10 * nel);
        if let Some((pn, pv)) = prev {
            let r = (pv / norm).log2() / (nel as f64 / pn as f64).log2();
            rates.push(r);
        }
        prev = Some((nel as f64, norm));
    }
    println!("rates: {rates:?}");
    for r in &rates {
        assert!((1.9..=2.1).contains(r), "rate {r:.3} outside 1.9..2.1");
    }
}

#[test]
fn checkpoint_1c_energy_does_not_drift() {
    let exact = case();
    let (_, drift, osc) = run(&exact, 100, 0.5, 1000);
    println!("trend drift {drift:.3e}, oscillation {osc:.3e}");
    assert!(drift <= 1.0e-4, "limit 1.0e-4, got {drift:.3e}");
    // Oscillation is bounded, not drifting: it must stay small too, but the
    // 0.01% budget is spent on the trend, because that is what accumulates.
    assert!(osc < 1.0e-2, "oscillation {osc:.3e} unexpectedly large");
}

#[test]
fn checkpoint_1d_above_stability_limit_diverges() {
    let mut bar = Bar1D::new(E, RHO, 1.0, L, 100);
    bar.left = LeftEnd::Fixed;
    bar.set_dt(1.01 * bar.stability_dt());
    bar.perturb_with_noise(U0, 20261314);

    let mut peak: f64 = 0.0;
    for _ in 0..5_000 {
        bar.step();
        peak = peak.max(bar.max_displacement());
        if !peak.is_finite() {
            break;
        }
    }
    println!("peak displacement: {peak:e}");
    assert!(!peak.is_finite() || peak > 1e3 * U0, "should diverge");
}

#[test]
fn stable_at_half_the_limit_with_noise() {
    let mut bar = Bar1D::new(E, RHO, 1.0, L, 100);
    bar.left = LeftEnd::Fixed;
    bar.set_dt(0.5 * bar.stability_dt());
    bar.perturb_with_noise(U0, 20261314);

    let mut peak: f64 = 0.0;
    for _ in 0..20_000 {
        bar.step();
        peak = peak.max(bar.max_displacement());
    }
    println!("peak displacement: {peak:e}");
    assert!(peak.is_finite() && peak < 10.0 * U0);
}

#[test]
fn fixed_end_never_moves() {
    let exact = case();
    let mut bar = Bar1D::new(E, RHO, 1.0, L, 100);
    bar.left = LeftEnd::Fixed;
    bar.set_dt(0.5 * bar.stability_dt());
    bar.set_initial_displacement(|x| exact.displacement(x, 0.0));
    bar.advance(500);
    assert_eq!(bar.u[0], 0.0);
    assert_eq!(bar.v[0], 0.0);
}
