//! Stage 1 checkpoint 4, as tests: 4-node shell in 3D, 6 dof per node.
//!
//! Limits are frozen in `docs/shell-patch-cases.md`, committed before any shell
//! code existed. Nothing here adjusts them. One row is expected to fail — the
//! transverse-shear sub-check of case C — and is asserted to fail with the
//! measured value, so a future change that silently passes it is visible.

use axn::linalg3::{rotate_axis_angle, sub, V3};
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

fn energy_scale() -> f64 {
    E * SIDE * SIDE * THICK
}

fn force_scale(n: usize) -> f64 {
    E * (SIDE / n as f64).powi(2) * THICK
}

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

/// Rectangular `n x n` quad mesh over `[0, SIDE]^2`.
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

fn max_abs(v: &[f64]) -> f64 {
    v.iter().fold(0.0f64, |a, b| a.max(b.abs()))
}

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

fn rigid_motions(x: &[V3], delta: f64, theta: f64) -> Vec<Vec<f64>> {
    let ndof = x.len() * NDOF;
    let mut out = Vec::new();
    for axis in 0..3 {
        let mut u = vec![0.0; ndof];
        for i in 0..x.len() {
            u[i * NDOF + axis] = delta;
        }
        out.push(u);
    }
    for axis in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] {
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
        out.push(u);
    }
    out
}

// ---------------------------------------------------------------------------
// A. Six rigid-body motions
// ---------------------------------------------------------------------------

#[test]
fn a_rigid_body_motions_regular() {
    let (x, quads) = mesh(4, 0.0, 0.0);
    let els = elements(&x, &quads);
    for u in rigid_motions(&x, 1e-3, 1e-3) {
        let (en, f) = patch_response(&els, &quads, &u);
        assert!(en / energy_scale() <= 1e-12, "energy {}", en / energy_scale());
        assert!(max_abs(&f) / force_scale(4) <= 1e-9, "force {}", max_abs(&f) / force_scale(4));
    }
}

#[test]
fn a_rigid_body_motions_distorted() {
    let (x, quads) = mesh(4, 0.2, 0.0);
    let els = elements(&x, &quads);
    for u in rigid_motions(&x, 1e-3, 1e-3) {
        let (en, f) = patch_response(&els, &quads, &u);
        assert!(en / energy_scale() <= 1e-12, "energy {}", en / energy_scale());
        assert!(max_abs(&f) / force_scale(4) <= 1e-9, "force {}", max_abs(&f) / force_scale(4));
    }
}

// ---------------------------------------------------------------------------
// B. Constant membrane strain
// ---------------------------------------------------------------------------

fn membrane_case(distort: f64) {
    let (x, quads) = mesh(4, distort, 0.0);
    let els = elements(&x, &quads);
    let (exx, eyy, gxy) = (1e-3, 1e-3, 2e-3);

    let mut u = vec![0.0; x.len() * NDOF];
    for i in 0..x.len() {
        let (px, py) = (x[i][0], x[i][1]);
        u[i * NDOF] = exx * px + 0.5 * gxy * py;
        u[i * NDOF + 1] = 0.5 * gxy * px + eyy * py;
    }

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
            assert!((eps[j] - exact[j]).abs() <= 1e-10, "strain {} vs {}", eps[j], exact[j]);
        }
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
            assert!((n_num[i] - n_exact[i]).abs() / scale <= 1e-8);
        }
        let bb = el.b_bending(0.0, 0.0);
        let mut kap = [0.0; 3];
        for j in 0..3 {
            for i in 0..24 {
                kap[j] += bb[i * 3 + j] * local[i];
            }
        }
        let cb = el.material.c_bending();
        let mscale = scale * SIDE;
        for i in 0..3 {
            let mut m = 0.0;
            for j in 0..3 {
                m += cb[i][j] * kap[j];
            }
            assert!(m.abs() / mscale <= 1e-8);
        }
    }
}

#[test]
fn b_membrane_regular() {
    membrane_case(0.0);
}

#[test]
fn b_membrane_distorted() {
    membrane_case(0.2);
}

// ---------------------------------------------------------------------------
// C. Constant bending and twist
// ---------------------------------------------------------------------------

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

fn curvature_errors(distort: f64, warp: f64) -> [f64; 3] {
    let (x, quads) = mesh(4, distort, warp);
    let els = elements(&x, &quads);
    let (kxx, kyy, kxy) = (1e-4, 1e-4, 1e-4);
    let u = bending_field(&x, kxx, kyy, kxy);
    let mut errs = [0.0f64; 3];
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
        let exact = tensor_local(&el.frame_ref, kxx, kyy, 2.0 * kxy);
        for i in 0..3 {
            errs[i] = errs[i].max((kap[i] - exact[i]).abs() / exact[i].abs());
        }
    }
    errs
}

#[test]
fn c_curvature_regular() {
    let e = curvature_errors(0.0, 0.0);
    assert!(e.iter().all(|v| *v <= 1e-6), "{e:?}");
}

#[test]
fn c_curvature_distorted() {
    let e = curvature_errors(0.2, 0.0);
    assert!(e.iter().all(|v| *v <= 1e-4), "{e:?}");
}

#[test]
fn c_curvature_warped() {
    let e = curvature_errors(0.0, 0.1 * THICK);
    assert!(e.iter().all(|v| *v <= 1e-3), "{e:?}");
}

/// The transverse-shear sub-check of case C is expected to fail at the frozen
/// limits. See `BENCHMARKS.md`, "Case C's transverse shear sub-check fails".
/// This test pins the measured values so a change that makes it pass — or
/// makes it worse — is noticed.
#[test]
fn c_shear_fails_as_documented() {
    for (distort, warp, expected) in [
        (0.0, 0.0, 2.7e-3),
        (0.2, 0.0, 2.8e-3),
        (0.0, 0.1 * THICK, 8.9e0),
    ] {
        let (x, quads) = mesh(4, distort, warp);
        let els = elements(&x, &quads);
        let (kxx, kyy, kxy) = (1e-4, 1e-4, 1e-4);
        let u = bending_field(&x, kxx, kyy, kxy);
        let d = material().bending_rigidity();
        let m_ref = d * (kxx + NU * kyy);
        let qs = material().shear_stiffness();
        let mut worst = 0.0f64;
        for (e, el) in els.iter().enumerate() {
            let q = &quads[e];
            let mut ul = [0.0; NDOF * 4];
            for a in 0..4 {
                for k in 0..6 {
                    ul[a * NDOF + k] = u[q[a] * NDOF + k];
                }
            }
            let local = el.local_dofs(&ul);
            let bs = el.b_shear(0.0, 0.0);
            let mut g = [0.0; 2];
            for j in 0..2 {
                for i in 0..24 {
                    g[j] += bs[i * 2 + j] * local[i];
                }
            }
            let gamma = (g[0] * g[0] + g[1] * g[1]).sqrt();
            worst = worst.max(qs * gamma / (m_ref.abs() / SIDE));
        }
        assert!(worst > 1e-6, "case C shear now passes ({worst:.3e}); update BENCHMARKS.md");
        assert!(
            (worst / expected - 1.0).abs() < 0.5,
            "shear {worst:.3e} moved away from documented {expected:.3e}"
        );
    }
}

/// The element's shear operator is exactly zero for a field that is shear-free
/// in its own local frame. This is the evidence that the failing row above is
/// a property of the frozen global-field definition, not of the element.
#[test]
fn c_element_shear_is_zero_for_representable_bending() {
    let x: [V3; 4] = [
        [0.0, 0.0, 0.0],
        [0.25, 0.0, 0.0],
        [0.25, 0.25, 0.0],
        [0.0, 0.25, 0.0],
    ];
    let el = ShellQ4::new(x, material());
    let kap = 1e-4;
    let mut local = [0.0f64; 24];
    for k in 0..4 {
        let (px, py) = (el.xy_ref[k][0], el.xy_ref[k][1]);
        let thy = kap * (px + py);
        let thx = -kap * (px + py);
        local[k * NDOF + 2] = -0.5 * (thy * px - thx * py);
        local[k * NDOF + 3] = thx;
        local[k * NDOF + 4] = thy;
    }
    let bs = el.b_shear(0.0, 0.0);
    let mut g = [0.0; 2];
    for c in 0..2 {
        for k in 0..24 {
            g[c] += bs[k * 2 + c] * local[k];
        }
    }
    assert!(g[0].abs() < 1e-18 && g[1].abs() < 1e-18, "{g:?}");
}

// ---------------------------------------------------------------------------
// D. Hourglass and zero-energy modes
// ---------------------------------------------------------------------------

#[test]
fn d_hourglass_and_zero_modes() {
    let (x, quads) = mesh(1, 0.0, 0.0);
    let q = quads[0];
    let el = ShellQ4::new([x[q[0]], x[q[1]], x[q[2]], x[q[3]]], material());
    let pat = [1.0, -1.0, 1.0, -1.0];
    let mut u = vec![0.0; x.len() * NDOF];
    for a in 0..4 {
        u[a * NDOF + 2] = pat[a];
    }
    let e_hg = el.energy(&u);
    assert!(e_hg > 0.0);
    assert!(e_hg / energy_scale() >= 1e-6, "hourglass energy {e_hg}");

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
    assert_eq!(zero, 6, "expected exactly the 6 rigid-body modes");
}

// ---------------------------------------------------------------------------
// E. Finite rotation
// ---------------------------------------------------------------------------
#[test]
fn e_finite_rotation_objectivity() {
    let (x, quads) = mesh(4, 0.2, 0.0);
    let els = elements(&x, &quads);
    for &theta in &[1e-3, 0.1, 0.5, 1.0, std::f64::consts::FRAC_PI_2] {
        for u in rigid_motions(&x, 0.0, theta).iter().skip(3) {
            let (en, f) = patch_response(&els, &quads, u);
            assert!(en / energy_scale() <= 1e-10, "theta {theta}: energy {}", en / energy_scale());
            assert!(max_abs(&f) / force_scale(4) <= 1e-8, "theta {theta}: force");
        }
    }
}

// ---------------------------------------------------------------------------
// F. Bending convergence, simply supported thin plate
// ---------------------------------------------------------------------------

/// Uniform load (Pa), same as the driver.
const Q0: f64 = 1.0e3;

/// Mindlin–Reissner centre deflection by the Navier double series.
///
/// The centre signs alternate: `sin(m pi/2) sin(n pi/2)` is `+1` for
/// `m = n = 1 mod 4` and `-1` for `m = n = 3 mod 4`.
fn mindlin_series(thickness: f64, terms: usize) -> f64 {
    let d = E * thickness.powi(3) / (12.0 * (1.0 - NU * NU));
    let g = E / (2.0 * (1.0 + NU));
    let cs = (5.0 / 6.0) * g * thickness;
    let mut w = 0.0;
    for mi in 0..terms {
        let m = (2 * mi + 1) as f64;
        let sm = if mi % 2 == 0 { 1.0 } else { -1.0 };
        for ni in 0..terms {
            let n = (2 * ni + 1) as f64;
            let sn = if ni % 2 == 0 { 1.0 } else { -1.0 };
            let q_mn = 16.0 * Q0 / (std::f64::consts::PI.powi(2) * m * n);
            let lam2 = (m * m + n * n) * std::f64::consts::PI.powi(2) / (SIDE * SIDE);
            w += sm * sn * (q_mn / (d * lam2 * lam2) + q_mn / (cs * lam2));
        }
    }
    w
}

/// Static solve on an `n x n` mesh, at the given thickness. Returns centre `w`.
fn plate_centre_deflection(n: usize, thickness: f64) -> f64 {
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
    // Simply supported: w = 0 on the edge, bending rotations free. The in-plane
    // and drilling dofs are fixed on the edge too; they carry no load and would
    // otherwise leave a mechanism.
    let mut fixed = vec![false; ndof];
    for j in 0..=n {
        for i in 0..=n {
            if i == 0 || j == 0 || i == n || j == n {
                let b = (j * (n + 1) + i) * NDOF;
                fixed[b] = true;
                fixed[b + 1] = true;
                fixed[b + 2] = true;
                fixed[b + 5] = true;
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
    let sol = axn::linalg3::cholesky_solve(&mut kred, &fred, nfree).expect("mechanism");
    let c = (n / 2) * (n + 1) + n / 2;
    sol[map[c * NDOF + 2]]
}

/// The frozen limits: centre deflection within 3% at 16×16, observed rate over
/// 4 → 16 at least 1.8.
#[test]
fn f_bending_convergence_limits() {
    let series = mindlin_series(THICK, 200);
    let w4 = plate_centre_deflection(4, THICK);
    let w16 = plate_centre_deflection(16, THICK);
    let err16 = (w16 / series - 1.0).abs();
    let rate = (16.0f64 / 4.0).ln().recip() * ((w4 / series - 1.0).abs() / err16).ln();
    assert!(err16 <= 0.03, "centre deflection error {:.3}% > 3%", err16 * 100.0);
    assert!(rate >= 1.8, "convergence rate {rate:.3} < 1.8");
}

/// The limits are passed, but not by converging: the signed error changes sign
/// between 12 and 16 and `|error|` rises again by 20×20 (and keeps rising to
/// 32×32 in the driver). This test pins the numbers in `BENCHMARKS.md`, so the
/// row cannot quietly be read as evidence of second-order convergence.
///
/// 20×20 rather than 32×32 because the 32×32 dense solve is a 6534-dof
/// Cholesky and takes about a minute; the sign of the trend is already visible
/// at 20×20.
#[test]
fn f_error_crosses_zero_at_sixteen() {
    let series = mindlin_series(THICK, 200);
    let e = |n: usize| (plate_centre_deflection(n, THICK) / series - 1.0) * 100.0;
    let (e12, e16, e20) = (e(12), e(16), e(20));
    assert!(e12 < 0.0 && e16 > 0.0, "sign change moved: e12 {e12:.4}%, e16 {e16:.4}%");
    assert!(e16.abs() < 0.05, "e16 {e16:.4}%");
    assert!(e20 > e16, "|error| no longer rises past 16x16: e16 {e16:.4}%, e20 {e20:.4}%");
    assert!(e20 < 1.0, "e20 {e20:.4}%");
}

/// The thickness sweep: the error grows with `t/L`, the signature of shear
/// flexibility being under-represented rather than of locking.
#[test]
fn f_thickness_trend() {
    for (lt, expected) in [(100.0f64, 0.021), (50.0, 0.436), (20.0, 2.632), (10.0, 6.774)] {
        let t = SIDE / lt;
        let series = mindlin_series(t, 200);
        let err = (plate_centre_deflection(16, t) / series - 1.0) * 100.0;
        assert!(
            (err / expected - 1.0).abs() < 0.15,
            "L/t {lt}: error {err:.3}% moved away from documented {expected:.3}%"
        );
    }
}

/// The shear operator is exact for a pure-shear field: `w = gamma x`,
/// rotations zero gives `gamma_xz = gamma`, `gamma_yz = 0` and the right
/// energy. This is the evidence that the plate trend is not a shear scaling
/// bug.
#[test]
fn f_pure_shear_patch_is_exact() {
    let mat = material();
    let cs = mat.shear_stiffness();
    let x: [V3; 4] = [
        [0.0, 0.0, 0.0],
        [0.25, 0.0, 0.0],
        [0.25, 0.25, 0.0],
        [0.0, 0.25, 0.0],
    ];
    let el = ShellQ4::new(x, mat);
    let g = 1e-3;
    let mut local = [0.0f64; 24];
    for k in 0..4 {
        local[k * NDOF + 2] = g * el.xy_ref[k][0];
    }
    let bs = el.b_shear(0.0, 0.0);
    let mut gam = [0.0f64; 2];
    for c in 0..2 {
        for i in 0..24 {
            gam[c] += bs[i * 2 + c] * local[i];
        }
    }
    assert!((gam[0] - g).abs() < 1e-12, "gamma_xz {}", gam[0]);
    assert!(gam[1].abs() < 1e-12, "gamma_yz {}", gam[1]);
    // `w` is already in-plane for this element; the rotations are zero.
    let e = el.energy(&local);
    let e_exact = 0.5 * cs * g * g * el.area;
    assert!((e / e_exact - 1.0).abs() < 1e-3, "energy {e} vs {e_exact}");
}
