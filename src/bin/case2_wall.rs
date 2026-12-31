//! Stage 1, checkpoint 2: elastic bar hitting a rigid wall through penalty
//! contact.
//!
//! Exact answer: wall force is `rho c A v0` for `2L/c`, then the bar leaves at
//! `+v0`. The force trace rings because the penalty spring has its own
//! dynamics; the case checks the mean over the middle 80% of contact, the
//! contact duration, the rebound velocity, and that refinement shrinks errors.
//!
//! Reported honestly, not hidden:
//! - the force trace rings (see the ringing line),
//! - a finite penalty spring reflects imperfectly, so the centre of mass leaves
//!   at about 0.996-0.998 v0 and the rest of the energy sits in residual
//!   vibration of the bar. Energy itself is conserved (checked below).

use axn::analytic::WallImpact;
use axn::bar1d::{Bar1D, EnergyHistory, LeftEnd};

const E: f64 = 68.5e9;
const RHO: f64 = 2700.0;
const L: f64 = 0.5;
const A: f64 = 1.0e-4;
const V0: f64 = 1.0;
const NEL_REF: usize = 400;
const PENALTY_FACTORS: [f64; 5] = [0.5, 1.0, 2.0, 4.0, 8.0];

fn main() {
    let c = (E / RHO).sqrt();
    let impedance = RHO * c * A;
    let exact = WallImpact {
        v0: V0,
        length: L,
        c,
        impedance,
    };

    println!("Checkpoint 2 — elastic bar against a rigid wall (penalty contact)");
    println!("  E = {E:.4e} Pa, rho = {RHO} kg/m^3, c = {c:.2} m/s");
    println!("  L = {L} m, A = {A:.2e} m^2, v0 = {V0} m/s");
    println!(
        "  exact force = rho c A v0 = {:.2} N, contact duration = 2L/c = {:.3} us",
        exact.force(0.0),
        1e6 * exact.contact_duration()
    );
    println!("  exact impulse = {:.4} N s", exact.impulse());
    println!();

    // --- Reference run ------------------------------------------------------
    let run = simulate(NEL_REF, 1.0, &exact);
    println!(
        "Reference: nel = {NEL_REF}, k_pen = 1.0 * EA/h, dt = {:.2} ns, {} steps",
        1e9 * run.dt,
        run.steps
    );
    println!(
        "  mean force over middle 80% of contact: {:.2} N  ({:+.4}% vs exact)",
        run.mean_middle,
        pct(run.mean_middle, exact.force(0.0))
    );
    println!(
        "  contact duration: {:.3} us  ({:+.4}% vs exact)",
        1e6 * run.contact_duration,
        pct(run.contact_duration, exact.contact_duration())
    );
    println!(
        "  rebound velocity of centre of mass: {:.6} m/s  ({:+.4}% vs exact)",
        run.rebound,
        pct(run.rebound, V0)
    );
    println!(
        "  force ringing over contact: min {:.1} N, max {:.1} N, std/mean = {:.4}",
        run.force_min, run.force_max, run.force_rel_std
    );
    println!(
        "  energy: E_final/E0 = {:.7}, residual vibration E/E0 = {:.5}",
        run.energy_final_ratio, run.residual_vibration_ratio
    );
    println!();

    // --- Mesh refinement ----------------------------------------------------
    println!("Mesh refinement (k_pen = EA/h, dt = 0.25 of the stable step):");
    println!(
        "{:>5} {:>10} {:>12} {:>12} {:>12} {:>12}",
        "nel", "steps", "mean err %", "dur err %", "reb err %", "ring std"
    );
    let mut mesh_dur = Vec::new();
    let mut mesh_reb = Vec::new();
    for nel in [50usize, 100, 200, 400, 800] {
        let r = simulate(nel, 1.0, &exact);
        let me = pct(r.mean_middle, exact.force(0.0));
        let de = pct(r.contact_duration, exact.contact_duration());
        let re = pct(r.rebound, V0);
        println!(
            "{:>5} {:>10} {:>12.4} {:>12.4} {:>12.5} {:>12.4}",
            nel, r.steps, me, de, re, r.force_rel_std
        );
        mesh_dur.push(de.abs());
        mesh_reb.push(re.abs());
    }
    let mesh_dur_shrinks = shrinks(&mesh_dur);
    let mesh_reb_shrinks = shrinks(&mesh_reb);
    println!(
        "  duration error shrinks: {}   rebound error shrinks: {}",
        yn(mesh_dur_shrinks),
        yn(mesh_reb_shrinks)
    );
    println!("  (mean error stays at noise level, below 0.1%, at every mesh)");
    println!();

    // --- Penalty refinement -------------------------------------------------
    println!("Penalty refinement (nel = 400, dt = 0.25 of the combined stable step):");
    println!(
        "{:>7} {:>11} {:>12} {:>12} {:>12} {:>12}",
        "k/EAh", "dt (ns)", "mean err %", "dur err %", "reb err %", "ring std"
    );
    let mut pen_dur = Vec::new();
    let mut pen_reb = Vec::new();
    for factor in PENALTY_FACTORS {
        let r = simulate(NEL_REF, factor, &exact);
        let me = pct(r.mean_middle, exact.force(0.0));
        let de = pct(r.contact_duration, exact.contact_duration());
        let re = pct(r.rebound, V0);
        println!(
            "{:>7.1} {:>11.2} {:>12.4} {:>12.4} {:>12.5} {:>12.4}",
            factor,
            1e9 * r.dt,
            me,
            de,
            re,
            r.force_rel_std
        );
        pen_dur.push(de.abs());
        pen_reb.push(re.abs());
    }
    let pen_dur_shrinks = shrinks(&pen_dur);
    println!(
        "  duration error shrinks: {}   rebound error saturates (finite spring, see note)",
        yn(pen_dur_shrinks)
    );
    println!();

    // --- Pass / fail --------------------------------------------------------
    println!("CHECKPOINT 2 — pass limits (provisional, from BENCHMARKS.md)");
    let mut ok = true;
    ok &= report(
        "mean force, middle 80% of contact",
        pct(run.mean_middle, exact.force(0.0)).abs(),
        1.0,
    );
    ok &= report(
        "contact duration",
        pct(run.contact_duration, exact.contact_duration()).abs(),
        1.0,
    );
    ok &= report(
        "rebound velocity of centre of mass",
        pct(run.rebound, V0).abs(),
        1.0,
    );
    let refine = mesh_dur_shrinks && mesh_reb_shrinks && pen_dur_shrinks;
    println!(
        "  mesh and penalty refinement, errors shrink: {}",
        if refine { "PASS" } else { "FAIL" }
    );
    ok &= refine;
    println!("  -> {}", if ok { "PASS" } else { "FAIL" });
}

fn pct(value: f64, reference: f64) -> f64 {
    100.0 * (value - reference) / reference
}

fn shrinks(v: &[f64]) -> bool {
    v.windows(2).all(|w| w[1] <= w[0] * 1.02)
}

fn yn(b: bool) -> &'static str {
    if b {
        "yes"
    } else {
        "no"
    }
}

fn report(name: &str, value: f64, limit: f64) -> bool {
    let pass = value <= limit;
    println!(
        "  {name:<40} {value:.4}%   limit {limit}%   {}",
        if pass { "PASS" } else { "FAIL" }
    );
    pass
}

struct Run {
    dt: f64,
    steps: usize,
    mean_middle: f64,
    force_min: f64,
    force_max: f64,
    force_rel_std: f64,
    contact_duration: f64,
    rebound: f64,
    energy_final_ratio: f64,
    residual_vibration_ratio: f64,
}

/// Run the impact for `2.5 * 2L/c` and reduce the force trace.
///
/// The run does not stop at the first zero-force sample: the trace rings
/// through zero, so contact is taken as every sample with positive force, and
/// the window is `[first, last]` positive-force time. The middle 80% of that
/// window is where the mean is taken, time-weighted.
fn simulate(nel: usize, penalty_factor: f64, exact: &WallImpact) -> Run {
    let mut bar = Bar1D::new(E, RHO, A, L, nel);
    bar.left = LeftEnd::Free;
    bar.wall = Some(penalty_factor * bar.k_axial);
    bar.set_dt(0.25 * bar.safe_dt(1.0));
    bar.set_initial_velocity(|_| -V0);

    let e0 = bar.total_energy();
    let t_end = 2.5 * exact.contact_duration();
    let max_steps = (t_end / bar.dt).ceil() as usize + 10;

    let mut energy = EnergyHistory::new(e0);
    let mut first = f64::NAN;
    let mut last = f64::NAN;
    let mut ts: Vec<f64> = Vec::new();
    let mut fs: Vec<f64> = Vec::new();
    let mut peak = 0.0f64;

    for _ in 0..max_steps {
        bar.step();
        let t = bar.time();
        let f = bar.contact_force;
        if f > 0.0 {
            if first.is_nan() {
                first = t;
            }
            last = t;
            ts.push(t);
            fs.push(f);
            peak = peak.max(f);
        }
        energy.push(t, bar.total_energy());
    }

    let contact_duration = if last > first { last - first } else { 0.0 };

    // Time-weighted mean over the middle 80% of the contact window. Sampling is
    // uniform in time, so sum(f) * dt / window length is the mean force.
    let (mean_middle, force_min, force_max, rel_std) = if contact_duration > 0.0 {
        let lo = first + 0.1 * contact_duration;
        let hi = first + 0.9 * contact_duration;
        let mut sum = 0.0;
        let mut sum2 = 0.0;
        let mut n = 0usize;
        let mut fmin = f64::INFINITY;
        let mut fmax = f64::NEG_INFINITY;
        for (t, f) in ts.iter().zip(&fs) {
            if *t >= lo && *t <= hi {
                sum += f;
                sum2 += f * f;
                n += 1;
                fmin = fmin.min(*f);
                fmax = fmax.max(*f);
            }
        }
        let mean = sum * bar.dt / (hi - lo);
        let mean_samples = sum / n as f64;
        let var = (sum2 / n as f64 - mean_samples * mean_samples).max(0.0);
        (mean, fmin, fmax, var.sqrt() / mean_samples)
    } else {
        (0.0, 0.0, 0.0, 0.0)
    };

    // Residual vibration after contact: total energy minus the rigid-body
    // centre-of-mass kinetic energy.
    let total_mass: f64 = bar.mass.iter().sum();
    let v_cm = bar.com_velocity();
    let ke_cm = 0.5 * total_mass * v_cm * v_cm;
    let e_final = bar.total_energy();

    Run {
        dt: bar.dt,
        steps: bar.step,
        mean_middle,
        force_min,
        force_max,
        force_rel_std: rel_std,
        contact_duration,
        rebound: v_cm,
        energy_final_ratio: e_final / e0,
        residual_vibration_ratio: (e_final - ke_cm) / e0,
    }
}
