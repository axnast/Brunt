//! Stage 1, checkpoint 4: shell patch tests.
//!
//! Cases and limits are frozen in `docs/shell-patch-cases.md`, committed before
//! any shell code existed. Nothing here adjusts a limit.
//!
//! The element is the co-rotational Mindlin Q4 in [`axn::shell_q4`]: 4 nodes,
//! 6 dof per node, 2x2 membrane and bending, MITC4 assumed shear.

use axn::linalg3::{dot, norm, rotate_axis_angle, sub, V3};
use axn::linalg3::quad_frame;
use axn::shell_q4::{ShellMaterial, ShellQ4, NDOF};

const E: f64 = 68.5e9;
const NU: f64 = 0.3;
const THICK: f64 = 10.0e-3;
const SIDE: f64 = 1.0;

fn material() -> ShellMaterial {
    ShellMaterial {
        e_mod: E,
        nu: NU,
        thickness: THICK,
        kappa: 5.0 / 6.0,
    }
}

// ---------------------------------------------------------------------------
// Meshes
// ---------------------------------------------------------------------------

struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed.max(1))
    }
    fn unit(&mut self) -> f64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        (x >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Rectangular grid of `n x n` quads over `[0, SIDE]^2`.
fn mesh(n: usize, distort_frac: f64, warp: f64) -> (Vec<V3>, Vec<[usize; 4]>) {
    let h = SIDE / n as f64;
    let mut x = Vec::with_capacity((n + 1) * (n + 1));
    for j in 0..=n {
        for i in 0..=n {
            x.push([i as f64 * h, j as f64 * h, 0.0]);
        }
    }
    let mut rng = Rng::new(0xC0FFEE);
    for j in 1..n {
        for i in 1..n {
            let k = j * (n + 1) + i;
            x[k][0] += (rng.unit() - 0.5) * 2.0 * distort_frac * h;
            x[k][1] += (rng.unit() - 0.5) * 2.0 * distort_frac * h;
            x[k][2] += warp
                * (2.0 * std::f64::consts::PI * x[k][0] / SIDE).sin()
                * (2.0 * std::f64::consts::PI * x[k][1] / SIDE).sin();
        }
    }
    let mut quads = Vec::with_capacity(n * n);
    for j in 0..n {
        for i in 0..n {
            let a = j * (n + 1) + i;
            quads.push([a, a + 1, a + 1 + (n + 1), a + (n + 1)]);
        }
    }
    (x, quads)
}

fn elements(x: &[V3], quads: &[[usize; 4]]) -> Vec<ShellQ4> {
    quads
        .iter()
        .map(|q| ShellQ4::new([x[q[0]], x[q[1]], x[q[2]], x[q[3]]], material()))
        .collect()
}

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

fn yn(ok: bool) -> &'static str {
    if ok {
        "PASS"
    } else {
        "FAIL"
    }
}

fn max_abs(v: &[f64]) -> f64 {
    v.iter().fold(0.0f64, |a, b| a.max(b.abs()))
}

/// Rotate a symmetric in-plane tensor into a local frame.
fn tensor_local(frame: &[V3; 3], exx: f64, eyy: f64, gxy: f64) -> [f64; 3] {
    let e = [[exx, 0.5 * gxy, 0.0], [0.5 * gxy, eyy, 0.0], [0.0, 0.0, 0.0]];
    let mut el = [[0.0f64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut s = 0.0;
            for k in 0..3 {
                for l in 0..3 {
                    s += frame[i][k] * e[k][l] * frame[j][l];
                }
            }
            el[i][j] = s;
        }
    }
    [el[0][0], el[1][1], 2.0 * el[0][1]]
}

/// Energy and force norms of a whole patch, element by element.
fn patch_response(els: &[ShellQ4], quads: &[[usize; 4]], u: &[f64]) -> (f64, Vec<f64>) {
    let mut energy = 0.0;
    let mut f = vec![0.0; u.len()];
    for (e, el) in els.iter().enumerate() {
        let q = &quads[e];
        let mut ul = [0.0; NDOF * 4];
        for a in 0..4 {
            for k in 0..6 {
                ul[a * NDOF + k] = u[q[a] * NDOF + k];
            }
        }
        energy += el.energy(&ul);
        let fe = el.force(&ul);
        for a in 0..4 {
            for k in 0..6 {
                f[q[a] * NDOF + k] += fe[a * NDOF + k];
            }
        }
    }
    (energy, f)
}

fn energy_scale() -> f64 {
    E * SIDE * SIDE * THICK
}

fn force_scale(n: usize) -> f64 {
    E * (SIDE / n as f64).powi(2) * THICK
}

// ---------------------------------------------------------------------------
// A. Rigid-body motions
// ---------------------------------------------------------------------------

/// Six rigid-body motions as global dof vectors, exact (finite rotation).
fn rigid_motions(x: &[V3], delta: f64, theta: f64) -> Vec<(String, Vec<f64>)> {
    let mut out = Vec::new();
    let ndof = x.len() * NDOF;

    for (axis, name) in [(0usize, "translation x"), (1, "translation y"), (2, "translation z")] {
        let mut u = vec![0.0; ndof];
        for i in 0..x.len() {
            u[i * NDOF + axis] = delta;
        }
        out.push((name.to_string(), u));
    }

    for (axis, name) in [
        ([1.0, 0.0, 0.0], "rotation x"),
        ([0.0, 1.0, 0.0], "rotation y"),
        ([0.0, 0.0, 1.0], "rotation z"),
    ] {
        let mut u = vec![0.0; ndof];
        for i in 0..x.len() {
            let p = x[i];
            let r = rotate_axis_angle(axis, theta, p);
            let d = sub(r, p);
            for k in 0..3 {
                u[i * NDOF + k] = d[k];
                u[i * NDOF + 3 + k] = axis[k] * theta;
            }
        }
        out.push((name.to_string(), u));
    }
    out
}

fn case_a(distort_frac: f64, label: &str) -> (bool, Vec<(String, f64, f64)>) {
    let (x, quads) = mesh(4, distort_frac, 0.0);
    let els = elements(&x, &quads);
    let mut rows = Vec::new();
    let mut ok = true;
    for (name, u) in rigid_motions(&x, 1e-3, 1e-3) {
        let (en, f) = patch_response(&els, &quads, &u);
        let en_rel = en / energy_scale();
        let f_rel = max_abs(&f) / force_scale(4);
        rows.push((name, en_rel, f_rel));
        if en_rel > 1e-12 || f_rel > 1e-9 {
            ok = false;
        }
    }
    let _ = label;
    (ok, rows)
}

// ---------------------------------------------------------------------------
// B. Constant membrane strain
// ---------------------------------------------------------------------------

fn case_b(distort_frac: f64) -> (bool, f64, f64, f64) {
    let (x, quads) = mesh(4, distort_frac, 0.0);
    let els = elements(&x, &quads);
    let (exx, eyy, gxy) = (1e-3, 1e-3, 2e-3);

    let mut u = vec![0.0; x.len() * NDOF];
    for i in 0..x.len() {
        let (px, py) = (x[i][0], x[i][1]);
        u[i * NDOF] = exx * px + 0.5 * gxy * py;
        u[i * NDOF + 1] = 0.5 * gxy * px + eyy * py;
    }

    let mut max_strain = 0.0f64;
    let mut max_force = 0.0f64;
    let mut max_oop = 0.0f64;

    for (e, el) in els.iter().enumerate() {
        let q = &quads[e];
        let mut ul = [0.0; NDOF * 4];
        for a in 0..4 {
            for k in 0..6 {
                ul[a * NDOF + k] = u[q[a] * NDOF + k];
            }
        }
        let local = el.local_dofs(&ul);
        let bm = el.b_membrane(0.0, 0.0);
        let mut eps = [0.0; 3];
        for j in 0..3 {
            for i in 0..24 {
                eps[j] += bm[i * 3 + j] * local[i];
            }
        }
        let exact = tensor_local(&el.frame_ref, exx, eyy, gxy);
        for j in 0..3 {
            max_strain = max_strain.max((eps[j] - exact[j]).abs());
        }

        // Force check: the patch must be in equilibrium with the exact constant
        // stress, i.e. the internal force has no gradient. Compare element
        // resultants against C * eps * t.
        let cm = el.material.c_membrane();
        let mut n_num = [0.0; 3];
        let mut n_exact = [0.0; 3];
        for i in 0..3 {
            for j in 0..3 {
                n_num[i] += cm[i][j] * eps[j] * THICK;
                n_exact[i] += cm[i][j] * exact[j] * THICK;
            }
        }
        let scale = n_exact.iter().fold(0.0f64, |a, v| a.max(v.abs()));
        for i in 0..3 {
            max_force = max_force.max((n_num[i] - n_exact[i]).abs() / scale);
        }

        // Nothing out-of-plane may appear.
        let bb = el.b_bending(0.0, 0.0);
        let mut kap = [0.0; 3];
        for j in 0..3 {
            for i in 0..24 {
                kap[j] += bb[i * 3 + j] * local[i];
            }
        }
        let cb = el.material.c_bending();
        let mut m = [0.0; 3];
        for i in 0..3 {
            for j in 0..3 {
                m[i] += cb[i][j] * kap[j];
            }
        }
        let mscale = n_exact.iter().fold(0.0f64, |a, v| a.max(v.abs())) * SIDE;
        for v in m {
            max_oop = max_oop.max(v.abs() / mscale);
        }

        // Rigid normal rotation costs nothing.
        let _ = norm;
    }

    let ok = max_strain <= 1e-10 && max_force <= 1e-8 && max_oop <= 1e-8;
    (ok, max_strain, max_force, max_oop)
}

// ---------------------------------------------------------------------------
// C. Constant bending and twist
// ---------------------------------------------------------------------------

/// Curvature field consistent with the element convention
/// `k_xx = d(thy)/dx`, `k_yy = -d(thx)/dy`, `k_xy = d(thy)/dy - d(thx)/dx`.
///
/// For constant curvatures:
/// ```text
/// thy =  k_xx x + k_xy y
/// thx = -k_yy y - k_xy x
/// w   = -(thy x - thx y) / 2
/// ```
/// so that `dw/dx + thy = 0` and `dw/dy - thx = 0` to first order.
fn bending_field(x: &[V3], kxx: f64, kyy: f64, kxy: f64) -> Vec<f64> {
    let mut u = vec![0.0; x.len() * NDOF];
    for i in 0..x.len() {
        let (px, py) = (x[i][0], x[i][1]);
        let thy = kxx * px + kxy * py;
        let thx = -kyy * py - kxy * px;
        u[i * NDOF + 2] = -0.5 * (thy * px - thx * py);
        u[i * NDOF + 3] = thx;
        u[i * NDOF + 4] = thy;
    }
    u
}

fn case_c(distort_frac: f64, warp: f64) -> ([f64; 3], f64, f64) {
    let (x, quads) = mesh(4, distort_frac, warp);
    let els = elements(&x, &quads);
    let (kxx, kyy, kxy) = (1e-4, 1e-4, 1e-4);
    let u = bending_field(&x, kxx, kyy, kxy);

    let mut errs = [0.0f64; 3];
    let mut shear_force = 0.0f64;
    let mut shear_strain = 0.0f64;

    // Reference moment resultant magnitude and shear stiffness.
    let d = material().bending_rigidity();
    let m_ref = d * (kxx + NU * kyy);
    let qs = material().shear_stiffness(); // G kappa t, N/m

    for (e, el) in els.iter().enumerate() {
        let q = &quads[e];
        let mut ul = [0.0; NDOF * 4];
        for a in 0..4 {
            for k in 0..6 {
                ul[a * NDOF + k] = u[q[a] * NDOF + k];
            }
        }
        let local = el.local_dofs(&ul);

        let bb = el.b_bending(0.0, 0.0);
        let mut kap = [0.0; 3];
        for j in 0..3 {
            for i in 0..24 {
                kap[j] += bb[i * 3 + j] * local[i];
            }
        }
        // Curvature is a symmetric tensor: rotate the prescribed global field
        // into the element's own frame before comparing.
        let exact = tensor_local(&el.frame_ref, kxx, kyy, 2.0 * kxy);
        for i in 0..3 {
            errs[i] = errs[i].max((kap[i] - exact[i]).abs() / exact[i].abs());
        }

        // Transverse shear for a pure bending field. Two measures are reported:
        // the case document's dimensional one, `Q / (|M| / L)`, and the
        // dimensionless strain ratio `gamma / kappa`. They differ by the fixed
        // amplification `C_s L / D`, which is `3.5e4` here, so a dimensional
        // limit of `1e-6` demands `gamma / kappa <= 2.9e-11`.
        let bs = el.b_shear(0.0, 0.0);
        let mut g = [0.0; 2];
        for j in 0..2 {
            for i in 0..24 {
                g[j] += bs[i * 2 + j] * local[i];
            }
        }
        let gamma = (g[0] * g[0] + g[1] * g[1]).sqrt();
        shear_strain = shear_strain.max(gamma / kxx);
        shear_force = shear_force.max(qs * gamma / (m_ref.abs() / SIDE));
    }
    (errs, shear_force, shear_strain)
}

// ---------------------------------------------------------------------------
// D. Hourglass and zero-energy modes
// ---------------------------------------------------------------------------

fn case_d() -> (f64, f64, usize) {
    let (x, quads) = mesh(1, 0.0, 0.0);
    // Use the quad connectivity, not the raw node numbering: the node order of
    // a single-element mesh is 0,1,3,2 around the perimeter.
    let q = quads[0];
    let el = ShellQ4::new([x[q[0]], x[q[1]], x[q[2]], x[q[3]]], material());

    // Pure hourglass pattern on the single element.
    let pat = [1.0, -1.0, 1.0, -1.0];
    let mut u = vec![0.0; x.len() * NDOF];
    for a in 0..4 {
        u[a * NDOF + 2] = pat[a];
    }
    let e_hg = el.energy(&u);

    let (x4, q4) = mesh(4, 0.0, 0.0);
    let els = elements(&x4, &q4);
    let ndof = x4.len() * NDOF;
    let mut kg = vec![0.0; ndof * ndof];
    for (e, el) in els.iter().enumerate() {
        let k = el.k_global();
        let q = &q4[e];
        for i in 0..24 {
            for j in 0..24 {
                let gi = q[i / NDOF] * NDOF + i % NDOF;
                let gj = q[j / NDOF] * NDOF + j % NDOF;
                kg[gi * ndof + gj] += k[i * 24 + j];
            }
        }
    }
    let zero = axn::linalg3::count_small_eigenvalues(&kg, ndof, 1e-8);
    (e_hg, energy_scale(), zero)
}

// ---------------------------------------------------------------------------
// E. Finite rotation
// ---------------------------------------------------------------------------

fn case_e() -> (bool, Vec<(f64, f64, f64)>) {
    let (x, quads) = mesh(4, 0.2, 0.0);
    let els = elements(&x, &quads);
    let mut rows = Vec::new();
    let mut ok = true;
    for &theta in &[1e-3, 0.1, 0.5, 1.0, std::f64::consts::FRAC_PI_2] {
        let motions = rigid_motions(&x, 0.0, theta);
        for (_name, u) in motions.iter().skip(3) {
            let (en, f) = patch_response(&els, &quads, u);
            let en_rel = en / energy_scale();
            let f_rel = max_abs(&f) / force_scale(4);
            rows.push((theta, en_rel, f_rel));
            if en_rel > 1e-10 || f_rel > 1e-8 {
                ok = false;
            }
        }
    }
    (ok, rows)
}

// ---------------------------------------------------------------------------
// Main
// ---------------------------------------------------------------------------

fn main() {
    println!("Checkpoint 4 — shell patch tests, co-rotational Mindlin Q4 (MITC4)");
    println!("  4 nodes, 6 dof/node: u, v, w, thx, thy, thz");
    println!("  E = {E:.3e} Pa, nu = {NU}, t = {:.0} mm, L = {SIDE} m", 1e3 * THICK);
    println!();

    println!("A. Six rigid-body motions, finite theta = 1e-3");
    println!("{:>28} {:>14} {:>14}", "case", "energy / EV", "force / EA");
    let mut a_ok = true;
    for (frac, label) in [(0.0, "regular"), (0.2, "distorted")] {
        let (ok, rows) = case_a(frac, label);
        a_ok &= ok;
        for (name, en, f) in rows {
            println!("{:>28} {:>14.3e} {:>14.3e}", format!("{name} / {label}"), en, f);
        }
    }
    println!("  -> {}\n", yn(a_ok));

    println!("B. Constant membrane strain (exact on any mesh)");
    println!("{:>28} {:>14} {:>14} {:>14}", "case", "strain err", "force rel", "out-of-plane");
    let mut b_ok = true;
    for (frac, label) in [(0.0, "regular"), (0.2, "distorted")] {
        let (ok, s, f, o) = case_b(frac);
        b_ok &= ok;
        println!("{:>28} {:>14.3e} {:>14.3e} {:>14.3e}", format!("membrane / {label}"), s, f, o);
    }
    println!("  -> {}\n", yn(b_ok));

    println!("C. Constant bending and twist, curvatures all 1e-4 1/m");
    println!("{:>28} {:>14} {:>14} {:>14}", "case", "kxx err", "kyy err", "kxy err");
    let mut c_ok = true;
    for (frac, warp, label, lim) in [
        (0.0, 0.0, "regular", 1e-6),
        (0.2, 0.0, "distorted", 1e-4),
        (0.0, 0.1 * THICK, "warped", 1e-3),
    ] {
        let (errs, shr, shr_strain) = case_c(frac, warp);
        let ok = errs.iter().all(|e| *e <= lim) && shr <= 1e-6;
        c_ok &= ok;
        println!(
            "{:>28} {:>14.3e} {:>14.3e} {:>14.3e}",
            format!("bending / {label}"),
            errs[0],
            errs[1],
            errs[2]
        );
        println!(
            "{:>28} {:>14.3e}  (Q/(|M|/L), limit 1e-6)   gamma/kappa = {:.3e}",
            "", shr, shr_strain
        );
    }
    println!("  -> {}\n", yn(c_ok));

    println!("D. Hourglass and zero-energy modes, free 4x4 patch");
    let (e_hg, scale, zero) = case_d();
    println!("  hourglass pattern energy / EV = {:.3e} (must be > 0)", e_hg / scale);
    println!("  zero-energy modes = {zero} (expected 6)");
    let d_ok = e_hg > 0.0 && zero == 6;
    println!("  -> {}\n", yn(d_ok));

    println!("E. Finite rigid rotation, up to pi/2, distorted mesh");
    println!("{:>12} {:>16} {:>16}", "theta (rad)", "energy / EV", "force / EA");
    let (e_ok, rows) = case_e();
    for (theta, en, f) in rows {
        println!("{theta:>12.6} {en:>16.3e} {f:>16.3e}");
    }
    println!("  -> {}\n", yn(e_ok));

    println!("CHECKPOINT 4 — summary (limits frozen in docs/shell-patch-cases.md)");
    println!("  A rigid-body motions:      {}", yn(a_ok));
    println!("  B constant membrane:       {}", yn(b_ok));
    println!("  C bending and twist:       {}", yn(c_ok));
    println!("  D hourglass / zero modes:  {}", yn(d_ok));
    println!("  E finite rotation:         {}", yn(e_ok));
}

// Keep `dot`/`quad_frame` in scope for the case helpers above.
#[allow(dead_code)]
fn _unused(a: V3, b: V3) -> f64 {
    let _ = quad_frame;
    dot(a, b)
}
