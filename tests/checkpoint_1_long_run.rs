//! Long-run energy check, as a test.
//!
//! Same mode and time step as the frozen rows, held for 100 mode periods
//! (`t = 400 L/c`), so the boundedness of the energy error is measured rather
//! than assumed. Added after the first pass.

use axn::analytic::FixedFreeMode1;
use axn::bar1d::{Bar1D, EnergyHistory, LeftEnd};

const E: f64 = 68.5e9;
const RHO: f64 = 2700.0;
const L: f64 = 1.0;
const U0: f64 = 0.1e-3;
const NEL: usize = 100;

#[test]
fn long_run_energy_stays_bounded() {
    let c = (E / RHO).sqrt();
    let exact = FixedFreeMode1 {
        u0: U0,
        length: L,
        c,
    };
    let period = exact.period();

    let mut bar = Bar1D::new(E, RHO, 1.0, L, NEL);
    bar.left = LeftEnd::Fixed;
    bar.set_dt(0.5 * bar.stability_dt());
    bar.set_initial_displacement(|x| exact.displacement(x, 0.0));
    let half = 0.5 * bar.dt;
    bar.set_initial_velocity(|x| exact.velocity(x, -half));

    let e0 = bar.total_energy();
    let steps_per_period = (period / bar.dt).round() as usize;
    let total_steps = 100 * steps_per_period;

    let mut hist = EnergyHistory::new(e0);
    let mut first_period_max = f64::NEG_INFINITY;
    let mut last_period_max = f64::NEG_INFINITY;
    for _ in 0..total_steps {
        bar.step();
        let t = bar.time();
        let e = bar.total_energy();
        hist.push(t, e);
        if t <= period {
            first_period_max = first_period_max.max(e);
        }
        if t >= 99.0 * period {
            last_period_max = last_period_max.max(e);
        }
    }

    let max_dev = hist.max_deviation();
    let period_ratio = (last_period_max - first_period_max).abs() / first_period_max.abs();
    println!(
        "t_end = {:.4} ms, max|E-E0|/E0 = {:.3e}, period-max mismatch = {:.3e}, trend = {:.3e}",
        1e3 * bar.time(),
        max_dev,
        period_ratio,
        hist.trend_drift()
    );
    assert!(max_dev <= 1.0e-4, "limit 1e-4, got {max_dev:.3e}");
    assert!(period_ratio <= 1.0e-2, "limit 1e-2, got {period_ratio:.3e}");
}
