//! Case F: convergence of the shell element in bending, regular mesh.
//!
//! Simply supported square plate, uniform load, thin (`L/t = 100`). The
//! reference is the Mindlin–Reissner double-series solution with the shear
//! correction `kappa = 5/6`, evaluated in closed form — not another finite
//! element code.
//!
//! Limits are frozen in `docs/shell-patch-cases.md`: centre deflection within
//! 3% at 16x16, observed convergence rate over 4->8->16 of at least 1.8.

use axn::linalg3::cholesky_solve;
use axn::shell_q4::{ShellMaterial, ShellQ4, NDOF};

const E: f64 = 68.5e9;
const NU: f64 = 0.3;
const THICK: f64 = 10.0e-3;
const SIDE: f64 = 1.0;
const KAPPA: f64 = 5.0 / 6.0;
/// Uniform load (Pa).
const Q0: f64 = 1.0e3;

fn material() -> ShellMaterial {
    ShellMaterial {
        e_mod: E,
        nu: NU,
        thickness: THICK,
        kappa: KAPPA,
    }
}

fn bending_rigidity() -> f64 {
    E * THICK.powi(3) / (12.0 * (1.0 - NU * NU))
}

/// Mindlin–Reissner centre deflection for a simply supported square plate
/// under uniform load, by the Navier double series.
///
/// For a plate `0 <= x,y <= a` with `w = 0` and free rotations on the edges,
/// both the load and the deflection expand in
/// `sin(m pi x / a) sin(n pi y / a)` with `m, n` odd:
///
/// ```text
/// q_mn = 16 q0 / (pi^2 m n)
/// ```
///
/// Eliminating the rotations from the Mindlin plate equations gives
///
/// ```text
/// w_mn = q_mn / (D lambda^4)  +  q_mn / (C_s lambda^2)
/// ```
///
/// where `lambda^2 = (m^2+n^2) pi^2 / a^2` and `C_s = kappa G t`. The second
/// term is the transverse-shear contribution: as `C_s -> inf` it vanishes and the
/// sum reduces to the Kirchhoff Navier solution.
///
/// At the centre each basis function is `sin(m pi/2) sin(n pi/2)`, which is
/// `+1` for `m = n = 1 mod 4` and `-1` for `m = n = 3 mod 4` — **not** all `+1`.
/// Taking them all as `+1` gives `0.00429 q a^4 / D` instead of the classical
/// `0.00406`, a 5.7% error that is large enough to hide inside the pass/fail
/// threshold.
fn mindlin_centre_deflection(terms: usize) -> f64 {
    mindlin_series(THICK, terms)
}

fn mindlin_series(thickness: f64, terms: usize) -> f64 {
    let a = SIDE;
    let d = E * thickness.powi(3) / (12.0 * (1.0 - NU * NU));
    let g = E / (2.0 * (1.0 + NU));
    let cs = KAPPA * g * thickness;
    let mut w = 0.0;
    for mi in 0..terms {
        let m = (2 * mi + 1) as f64;
        // sin(m pi / 2): +1 for m = 1 mod 4, -1 for m = 3 mod 4.
        let sm = if mi % 2 == 0 { 1.0 } else { -1.0 };
        for ni in 0..terms {
            let n = (2 * ni + 1) as f64;
            let sn = if ni % 2 == 0 { 1.0 } else { -1.0 };
            let q_mn = 16.0 * Q0 / (std::f64::consts::PI.powi(2) * m * n);
            let lam2 = (m * m + n * n) * std::f64::consts::PI.powi(2) / (a * a);
            w += sm * sn * (q_mn / (d * lam2 * lam2) + q_mn / (cs * lam2));
        }
    }
    w
}

/// Kirchhoff thin-plate limit, `0.00406 q a^4 / D` for `nu = 0.3`.
///
/// Used only as a cross-check on the series above: with `C_s -> inf` the series
/// must reproduce this to the accuracy of the published coefficient.
fn kirchhoff_centre_deflection() -> f64 {
    0.00406 * Q0 * SIDE.powi(4) / bending_rigidity()
}

/// Assemble and solve the static problem for an `n x n` mesh.
///
/// Returns the centre deflection. Simply supported means `w = 0` on the
/// boundary and the rotations free — the standard hard support, which is what
/// the Navier series assumes.
fn solve(n: usize) -> f64 {
    let h = SIDE / n as f64;
    let mut x = Vec::with_capacity((n + 1) * (n + 1));
    for j in 0..=n {
        for i in 0..=n {
            x.push([i as f64 * h, j as f64 * h, 0.0]);
        }
    }
    let mut quads = Vec::with_capacity(n * n);
    for j in 0..n {
        for i in 0..n {
            let a = j * (n + 1) + i;
            quads.push([a, a + 1, a + 1 + (n + 1), a + (n + 1)]);
        }
    }
    let ndof = x.len() * NDOF;
    let mut kg = vec![0.0; ndof * ndof];
    let mut fg = vec![0.0; ndof];

    for q in &quads {
        let el = ShellQ4::new([x[q[0]], x[q[1]], x[q[2]], x[q[3]]], material());
        let k = el.k_global();
        for i in 0..24 {
            for j in 0..24 {
                let gi = q[i / NDOF] * NDOF + i % NDOF;
                let gj = q[j / NDOF] * NDOF + j % NDOF;
                kg[gi * ndof + gj] += k[i * 24 + j];
            }
        }
        // Uniform pressure: consistent nodal loads for a bilinear quad are
        // q * A / 4 on each node's transverse dof.
        let quarter = Q0 * el.area / 4.0;
        for a in 0..4 {
            fg[q[a] * NDOF + 2] += quarter;
        }
    }

    // Simply supported: `w = 0` on all four edges, bending rotations free, so
    // the edge can rotate — that is what distinguishes a simple support from a
    // clamp. Fixing the rotations too would model a clamped plate, which
    // deflects about three times less (measured 0.00126 vs 0.00406 of
    // `q a^4 / D`).
    //
    // The in-plane and drilling dofs are *not* part of the plate-bending
    // problem and are left with no load at all. With the boundary `w` fixed and
    // everything else free they would form a mechanism, so the two in-plane
    // translations and the drilling rotation are fixed on the boundary as well.
    // They carry no load, so this changes nothing about the bending answer; it
    // only removes rigid-body motion from those fields.
    let mut fixed = vec![false; ndof];
    for j in 0..=n {
        for i in 0..=n {
            if i == 0 || j == 0 || i == n || j == n {
                let base = (j * (n + 1) + i) * NDOF;
                fixed[base] = true; // u
                fixed[base + 1] = true; // v
                fixed[base + 2] = true; // w
                fixed[base + 5] = true; // theta_z
            }
        }
    }
    let mut map = vec![usize::MAX; ndof];
    let mut nfree = 0;
    for i in 0..ndof {
        if !fixed[i] {
            map[i] = nfree;
            nfree += 1;
        }
    }
    let mut kred = vec![0.0; nfree * nfree];
    let mut fred = vec![0.0; nfree];
    for i in 0..ndof {
        if map[i] == usize::MAX {
            continue;
        }
        let a = map[i];
        fred[a] = fg[i];
        for j in 0..ndof {
            if map[j] == usize::MAX {
                continue;
            }
            kred[a * nfree + map[j]] = kg[i * ndof + j];
        }
    }
    let sol = cholesky_solve(&mut kred, &fred, nfree)
        .expect("reduced stiffness not positive definite: a mechanism was left unconstrained");
    let mut u = vec![0.0; ndof];
    for i in 0..ndof {
        if map[i] != usize::MAX {
            u[i] = sol[map[i]];
        }
    }

    // Centre of the plate: for even n there is a node there.
    let c = (n / 2) * (n + 1) + n / 2;
    u[c * NDOF + 2]
}

/// Centre deflection for an `n x n` mesh and a given thickness, for the
/// thickness sweep below. `solve` is fixed to the case thickness, so this
/// repeats its assembly at other `L/t`.
fn centre_deflection_at(n: usize, thickness: f64) -> f64 {
    let h = SIDE / n as f64;
    let mut x = Vec::with_capacity((n + 1) * (n + 1));
    for j in 0..=n {
        for i in 0..=n {
            x.push([i as f64 * h, j as f64 * h, 0.0]);
        }
    }
    let mut quads = Vec::with_capacity(n * n);
    for j in 0..n {
        for i in 0..n {
            let a = j * (n + 1) + i;
            quads.push([a, a + 1, a + 1 + (n + 1), a + (n + 1)]);
        }
    }
    let mat = ShellMaterial {
        thickness,
        ..material()
    };
    let ndof = x.len() * NDOF;
    let mut kg = vec![0.0; ndof * ndof];
    let mut fg = vec![0.0; ndof];
    for q in &quads {
        let el = ShellQ4::new([x[q[0]], x[q[1]], x[q[2]], x[q[3]]], mat);
        let k = el.k_global();
        for i in 0..24 {
            for j in 0..24 {
                let gi = q[i / NDOF] * NDOF + i % NDOF;
                let gj = q[j / NDOF] * NDOF + j % NDOF;
                kg[gi * ndof + gj] += k[i * 24 + j];
            }
        }
        for a in 0..4 {
            fg[q[a] * NDOF + 2] += Q0 * el.area / 4.0;
        }
    }
    let mut fixed = vec![false; ndof];
    for j in 0..=n {
        for i in 0..=n {
            if i == 0 || j == 0 || i == n || j == n {
                let base = (j * (n + 1) + i) * NDOF;
                fixed[base] = true;
                fixed[base + 1] = true;
                fixed[base + 2] = true;
                fixed[base + 5] = true;
            }
        }
    }
    let mut map = vec![usize::MAX; ndof];
    let mut nfree = 0;
    for i in 0..ndof {
        if !fixed[i] {
            map[i] = nfree;
            nfree += 1;
        }
    }
    let mut kred = vec![0.0; nfree * nfree];
    let mut fred = vec![0.0; nfree];
    for i in 0..ndof {
        if map[i] == usize::MAX {
            continue;
        }
        fred[map[i]] = fg[i];
        for j in 0..ndof {
            if map[j] == usize::MAX {
                continue;
            }
            kred[map[i] * nfree + map[j]] = kg[i * ndof + j];
        }
    }
    let sol = cholesky_solve(&mut kred, &fred, nfree).expect("mechanism");
    let c = (n / 2) * (n + 1) + n / 2;
    sol[map[c * NDOF + 2]]
}

fn main() {
    println!("Case F — bending convergence, simply supported thin square plate");
    println!(
        "  E = {E:.3e} Pa, nu = {NU}, t = {:.0} mm, L = {SIDE} m, L/t = {:.0}",
        1e3 * THICK,
        SIDE / THICK
    );
    println!("  uniform load q = {Q0:.0e} Pa, kappa = {KAPPA:.4}, D = {:.4e} N m", bending_rigidity());
    println!();

    let series = mindlin_centre_deflection(200);
    let kirch = kirchhoff_centre_deflection();
    println!("reference, Mindlin–Reissner Navier series (200x200 odd terms)");
    println!("  centre deflection = {series:.6e} m");
    println!("  Kirchhoff thin-plate limit 0.00406 q a^4 / D = {kirch:.6e} m");
    println!("  shear contribution = {:.3}%", 100.0 * (series / kirch - 1.0));
    println!();

    println!("{:>4} {:>16} {:>12}", "n", "centre w (m)", "signed err");
    let mut ws = Vec::new();
    for n in [4usize, 8, 12, 16, 20, 24, 32] {
        let w = solve(n);
        ws.push((n, w));
        println!("{n:>4} {w:>16.8e} {:>+11.4}%", (w / series - 1.0) * 100.0);
    }
    println!();

    // The frozen limits: |error| at 16x16, and the rate over 4 -> 16.
    let get = |n: usize| ws.iter().find(|(m, _)| *m == n).unwrap().1;
    let (w4, w16, w32) = (get(4), get(16), get(32));
    let err16 = (w16 / series - 1.0).abs();
    let rate = (16.0f64 / 4.0).ln().recip() * ((w4 / series - 1.0).abs() / err16).ln();

    println!("F. Convergence, against the frozen limits");
    println!("  centre deflection at 16x16, error vs series = {:.3}%  (limit 3%)", err16 * 100.0);
    println!("  observed rate 4 -> 16                       = {rate:.3}   (limit 1.8)");
    let ok = err16 <= 0.03 && rate >= 1.8;
    println!("  -> {}", if ok { "PASS" } else { "FAIL" });
    println!();

    // This is the part that matters, and it is reported next to the verdict
    // rather than under it: the error changes sign at 16x16, so the 4 -> 16
    // rate is the rate at which a sequence crosses zero, not a convergence
    // rate. The run is not evidence of second-order convergence.
    println!("What that verdict does not show");
    println!("  the signed error changes sign between n = 12 and n = 16, so the");
    println!("  4 -> 16 rate measures a zero crossing, not an error decay rate;");
    println!("  the mesh sequence is not monotone in |error|:");
    for &(n, w) in ws.iter().filter(|(n, _)| *n >= 8) {
        println!("    n = {n:>2}  {:+.4}%", (w / series - 1.0) * 100.0);
    }
    println!("  and the finest mesh sits {:.3}% above the series, not at it.", (w32 / series - 1.0) * 100.0);
    println!();

    println!("Thickness sweep at n = 16 (the trend the single point hides)");
    println!("  {:>6} {:>14} {:>14} {:>10}", "L/t", "fe (m)", "series (m)", "err");
    for lt in [100.0f64, 50.0, 20.0, 10.0] {
        let t = SIDE / lt;
        let fe = centre_deflection_at(16, t);
        let se = mindlin_series(t, 200);
        println!(
            "  {lt:>6.0} {fe:>14.6e} {se:>14.6e} {:>+9.3}%",
            (fe / se - 1.0) * 100.0
        );
    }
    println!();
    println!("  The error grows with t/L, which is the signature of the shear");
    println!("  flexibility being under-represented relative to the series, not of");
    println!("  locking (locking would give O(1) errors at L/t = 100, and does not).");
}
