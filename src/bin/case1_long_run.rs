//! Stage 1, checkpoint 1 (long run): same mode and time step as the frozen
//! rows, but held for 100 mode periods so the boundedness of the energy error is
//! measured rather than assumed.
//!
//! Added after the first pass; the frozen rows are unchanged.

use axn::analytic::FixedFreeMode1;
use axn::bar1d::{Bar1D, EnergyHistory, LeftEnd};

const E: f64 = 68.5e9;
const RHO: f64 = 2700.0;
const L: f64 = 1.0;
const U0: f64 = 0.1e-3;
const NEL: usize = 100;

fn main() {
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

    // One period is 4L/c. Run 100 of them.
    let steps_per_period = (period / bar.dt).round() as usize;
    let total_steps = 100 * steps_per_period;
    let sample_every = 1.max(total_steps / 200_000);

    let mut hist = EnergyHistory::new(e0);
    let mut last_period_max = f64::NEG_INFINITY;
    let mut first_period_max = f64::NEG_INFINITY;
    let t_first_end = period;
    let t_last_start = 99.0 * period;

    for k in 0..total_steps {
        bar.step();
        let t = bar.time();
        let e = bar.total_energy();
        if k % sample_every == 0 || k + 1 == total_steps {
            hist.push(t, e);
        }
        if t <= t_first_end {
            first_period_max = first_period_max.max(e);
        }
        if t >= t_last_start {
            last_period_max = last_period_max.max(e);
        }
    }

    let t_end = bar.time();
    let max_dev = hist.max_deviation();
    let drift = hist.trend_drift();
    let osc = hist.oscillation();
    let period_max_ratio = (last_period_max - first_period_max).abs() / first_period_max.abs();

    println!("Checkpoint 1e — long run, 100 mode periods");
    println!("  mode period       = {:.6} ms", 1e3 * period);
    println!("  t_end             = {:.6} ms  (100 periods, 400L/c)", 1e3 * t_end);
    println!("  steps per period  = {steps_per_period}  (dt = 0.5 h/c)");
    println!("  E0                = {e0:.6e} J");
    println!("  max |E - E0| / E0 = {max_dev:.3e}   (limit 1.0e-4)");
    println!("  trend drift       = {drift:.3e}   (reported)");
    println!("  oscillation       = {osc:.3e}   (reported)");
    println!(
        "  max E, first period = {first_period_max:.6e} J\n  max E, last  period = {last_period_max:.6e} J"
    );
    println!("  period-max mismatch = {period_max_ratio:.3e}   (limit 1.0e-2)");

    let pass_dev = max_dev <= 1.0e-4;
    let pass_period = period_max_ratio <= 1.0e-2;
    println!("  -> {}", if pass_dev { "PASS" } else { "FAIL" });
    println!("  -> {}", if pass_period { "PASS" } else { "FAIL" });
}
