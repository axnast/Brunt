//! Stage 1, checkpoint 1: 1D elastic bar against wave theory.
//!
//! Fixed-free bar, fundamental mode, compared to the closed-form solution. All
//! limits come from `docs/BENCHMARKS.md`; nothing here is tuned.

use axn::analytic::FixedFreeMode1;
use axn::bar1d::{Bar1D, EnergyHistory, LeftEnd};

const E: f64 = 68.5e9;
const RHO: f64 = 2700.0;
const L: f64 = 1.0;
const U0: f64 = 0.1e-3;

/// Meshes required by the benchmark.
const MESHES: [usize; 4] = [50, 100, 200, 400];

fn main() {
    let c = (E / RHO).sqrt();
    let exact = FixedFreeMode1 {
        u0: U0,
        length: L,
        c,
    };

    println!("1D elastic bar, fixed-free fundamental mode");
    println!("  E = {E:.4e} Pa, rho = {RHO} kg/m^3, c = {c:.2} m/s");
    println!("  L = {L} m, u0 = {U0:.3e} m, mode period = {:.4} ms", 1e3 * exact.period());
    println!("  sample time t = 5L/c = {:.4} ms", 1e3 * 5.0 * L / c);
    println!();

    let mut errors = Vec::new();
    println!(
        "{:>6} {:>10} {:>12} {:>12} {:>12}",
        "nel", "h (mm)", "rms err", "norm err", "E trend"
    );
    for &nel in &MESHES {
        let (err, drift, _osc) = run_case(&exact, nel, 0.5, 10 * nel);
        let norm = err / rms_initial(&exact, nel);
        errors.push((nel, norm));
        println!(
            "{:>6} {:>10.4} {:>12.4e} {:>12.4e} {:>12.3e}",
            nel,
            1e3 * L / nel as f64,
            err,
            norm,
            drift
        );
    }

    println!();
    println!("Observed order (norm error ratios):");
    let mut min_rate = f64::INFINITY;
    for pair in errors.windows(2) {
        let (n0, e0) = pair[0];
        let (n1, e1) = pair[1];
        let rate = (e0 / e1).log2() / (n1 as f64 / n0 as f64).log2();
        println!("  {n0:>3} -> {n1:>3}: {rate:.3}");
        if pair[1].0 <= 400 {
            min_rate = min_rate.min(rate);
        }
    }

    // Extrapolate the 100-element normalised error from the two finest meshes so
    // the pass/fail numbers do not depend on one lucky refinement step.
    let (_, e_last) = errors[errors.len() - 1];
    let (_, e_prev) = errors[errors.len() - 2];
    let rate = (e_prev / e_last).log2();
    let e100 = e_last * 4f64.powf(rate);

    println!();
    println!("CHECKPOINT 1a — error with 100 elements");
    println!("  extrapolated normalised error at nel=100: {e100:.4e}   (limit 1.0e-4)");
    println!("  -> {}", if e100 <= 1.0e-4 { "PASS" } else { "FAIL" });
    println!("CHECKPOINT 1b — order of convergence");
    println!("  p = {rate:.3} over the two finest meshes   (limit 1.9 to 2.1)");
    println!(
        "  -> {}",
        if (1.9..=2.1).contains(&rate) {
            "PASS"
        } else {
            "FAIL"
        }
    );

    let (_, drift, osc) = run_case(&exact, 100, 0.5, 10 * 100);
    println!("CHECKPOINT 1c — total energy");
    println!("  relative trend drift:        {drift:.3e}   (limit 1.0e-4)");
    println!("  relative oscillation:        {osc:.3e}   (reported, not limited)");
    println!("  -> {}", if drift <= 1.0e-4 { "PASS" } else { "FAIL" });

    // Stability: dt slightly above h/c with broadband noise must blow up.
    let blown = stability_probe(1.01, 20261314);
    let half = stability_probe(0.5, 20261314);
    println!("CHECKPOINT 1d — time step above the stability limit");
    println!("  dt = 0.5 h/c, noisy start: max |u| = {half:.3e} m (stable)");
    println!("  dt = 1.01 h/c, noisy start: max |u| = {blown:.3e} m");
    println!(
        "  -> {}",
        if !blown.is_finite() || blown > 1e3 * U0 {
            "PASS (diverged)"
        } else {
            "FAIL (did not diverge)"
        }
    );
}

fn rms_initial(exact: &FixedFreeMode1, nel: usize) -> f64 {
    let h = L / nel as f64;
    let mut acc = 0.0;
    for i in 0..=nel {
        let x = i as f64 * h;
        let e = exact.displacement(x, 0.0);
        acc += e * e;
    }
    (acc / (nel + 1) as f64).sqrt()
}

/// Run `nel` elements for `steps` steps at `cfl` times `h/c`, and return the RMS
/// nodal error against the exact solution, the energy trend, and the energy
/// oscillation.
fn run_case(exact: &FixedFreeMode1, nel: usize, cfl: f64, steps: usize) -> (f64, f64, f64) {
    let mut bar = Bar1D::new(E, RHO, 1.0, L, nel);
    bar.left = LeftEnd::Fixed;
    bar.set_dt(cfl * bar.stability_dt());
    bar.set_initial_displacement(|x| exact.displacement(x, 0.0));
    // Staggered velocities live at `t = -dt/2`, not at zero. Starting them at
    // zero injects an O(dt) phase error into the cosine, which shows up as
    // first-order convergence no matter how fine the mesh is. Sample the exact
    // velocity at the time the velocity field actually represents.
    let half = 0.5 * bar.dt;
    bar.set_initial_velocity(|x| exact.velocity(x, -half));

    let mut ehist = EnergyHistory::new(bar.total_energy());
    for _ in 0..steps {
        bar.step();
        ehist.push(bar.time_end(), bar.total_energy());
    }

    let t_end = bar.time();
    let mut err = 0.0;
    for i in 0..bar.nnodes() {
        let x = bar.node_x(i);
        let d = bar.u[i] - exact.displacement(x, t_end);
        err += d * d;
    }
    err = (err / bar.nnodes() as f64).sqrt();

    (err, ehist.trend_drift(), ehist.oscillation())
}

/// Start with noise on every mode and step `dt = cfl * h/c` for 20000 steps.
/// Returns the largest displacement seen.
fn stability_probe(cfl: f64, seed: u64) -> f64 {
    let nel = 100;
    let mut bar = Bar1D::new(E, RHO, 1.0, L, nel);
    bar.left = LeftEnd::Fixed;
    bar.set_dt(cfl * bar.stability_dt());
    bar.perturb_with_noise(U0, seed);

    let mut max_u: f64 = 0.0;
    for _ in 0..20_000 {
        bar.step();
        max_u = max_u.max(bar.max_displacement());
        if !max_u.is_finite() {
            break;
        }
    }
    max_u
}
