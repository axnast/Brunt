//! Verification harness for the hex8 solid: the manufactured-solution
//! convergence case (E), the near-incompressible probe (F), and the reference
//! floors those limits are judged against.
//!
//! Lives in the library so the drivers (`case5_solid_convergence`) and the
//! checkpoint tests share one implementation. Nothing here is used by the
//! production path: these are linear solves on the verification meshes, and the
//! explicit central-difference core never forms a global stiffness matrix.

use crate::hex8::{shape, Hex8, Integration, SolidMaterial, NDOF, NNODE};
use crate::linalg3::{mat3_det, Csr, V3};

/// Young's modulus of the solid cases (Pa).
pub const E: f64 = 68.5e9;
/// Poisson ratio of the solid cases.
pub const NU: f64 = 0.3;
/// Side length of the unit cube.
pub const SIDE: f64 = 1.0;
/// Amplitude of the manufactured displacement field.
pub const AMP: f64 = 1e-4;

/// Material for the solid cases.
pub fn material(nu: f64) -> SolidMaterial {
    material_hg(nu, 1.0)
}

/// Material with an explicit hourglass scale, for the locking diagnostics.
pub fn material_hg(nu: f64, hourglass_scale: f64) -> SolidMaterial {
    SolidMaterial {
        e_mod: E,
        nu,
        hourglass_scale,
    }
}

/// The manufactured displacement field, `u_x = a sin(pi x) cos(pi y/2)
/// cos(pi z/2)` cyclically, with `a = 1e-4 m`.
pub fn manufactured(x: f64, y: f64, z: f64) -> V3 {
    let a = AMP;
    let pi = std::f64::consts::PI;
    [
        a * (pi * x).sin() * (pi * y / 2.0).cos() * (pi * z / 2.0).cos(),
        a * (pi * x / 2.0).cos() * (pi * y).sin() * (pi * z / 2.0).cos(),
        a * (pi * x / 2.0).cos() * (pi * y / 2.0).cos() * (pi * z).sin(),
    ]
}

/// Gradient of the manufactured displacement, by central differences.
pub fn manufactured_grad(x: f64, y: f64, z: f64) -> [[f64; 3]; 3] {
    let h = 1e-7;
    let mut g = [[0.0f64; 3]; 3];
    for j in 0..3 {
        let mut p = [x, y, z];
        let mut m = [x, y, z];
        p[j] += h;
        m[j] -= h;
        let up = manufactured(p[0], p[1], p[2]);
        let um = manufactured(m[0], m[1], m[2]);
        for i in 0..3 {
            g[i][j] = (up[i] - um[i]) / (2.0 * h);
        }
    }
    g
}

/// Stress from a displacement gradient, engineering strain order.
pub fn stress_from_grad(g: &[[f64; 3]; 3], c: &[[f64; 6]; 6]) -> [f64; 6] {
    let eps = [
        g[0][0],
        g[1][1],
        g[2][2],
        g[0][1] + g[1][0],
        g[1][2] + g[2][1],
        g[2][0] + g[0][2],
    ];
    let mut s = [0.0f64; 6];
    for i in 0..6 {
        for j in 0..6 {
            s[i] += c[i][j] * eps[j];
        }
    }
    s
}

/// Body force `-div(sigma)` at a point, by central differences.
pub fn body_force(x: f64, y: f64, z: f64, c: &[[f64; 6]; 6]) -> V3 {
    let h = 1e-7;
    let mut f = [0.0f64; 3];
    for j in 0..3 {
        let mut p = [x, y, z];
        let mut m = [x, y, z];
        p[j] += h;
        m[j] -= h;
        let sp = stress_from_grad(&manufactured_grad(p[0], p[1], p[2]), c);
        let sm = stress_from_grad(&manufactured_grad(m[0], m[1], m[2]), c);
        // sigma components: [xx, yy, zz, xy, yz, zx]
        let d = match j {
            0 => [
                (sp[0] - sm[0]) / (2.0 * h),
                (sp[3] - sm[3]) / (2.0 * h),
                (sp[5] - sm[5]) / (2.0 * h),
            ],
            1 => [
                (sp[3] - sm[3]) / (2.0 * h),
                (sp[1] - sm[1]) / (2.0 * h),
                (sp[4] - sm[4]) / (2.0 * h),
            ],
            _ => [
                (sp[5] - sm[5]) / (2.0 * h),
                (sp[4] - sm[4]) / (2.0 * h),
                (sp[2] - sm[2]) / (2.0 * h),
            ],
        };
        for i in 0..3 {
            f[i] -= d[i];
        }
    }
    f
}

/// Hex mesh over `[0, SIDE]^3` with `n` elements per edge.
pub fn mesh(n: usize) -> (Vec<V3>, Vec<[usize; 8]>) {
    let h = SIDE / n as f64;
    let mut x = Vec::with_capacity((n + 1) * (n + 1) * (n + 1));
    for k in 0..=n {
        for j in 0..=n {
            for i in 0..=n {
                x.push([i as f64 * h, j as f64 * h, k as f64 * h]);
            }
        }
    }
    let mut hexes = Vec::with_capacity(n * n * n);
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                let base = |di: usize, dj: usize, dk: usize| -> usize {
                    ((k + dk) * (n + 1) + (j + dj)) * (n + 1) + (i + di)
                };
                hexes.push([
                    base(0, 0, 0),
                    base(1, 0, 0),
                    base(1, 1, 0),
                    base(0, 1, 0),
                    base(0, 0, 1),
                    base(1, 0, 1),
                    base(1, 1, 1),
                    base(0, 1, 1),
                ]);
            }
        }
    }
    (x, hexes)
}

/// `dN/dxi` for the trilinear hex8.
pub fn deriv(xi: f64, eta: f64, zeta: f64) -> [[f64; 3]; 8] {
    let nodes = [
        [-1.0, -1.0, -1.0],
        [1.0, -1.0, -1.0],
        [1.0, 1.0, -1.0],
        [-1.0, 1.0, -1.0],
        [-1.0, -1.0, 1.0],
        [1.0, -1.0, 1.0],
        [1.0, 1.0, 1.0],
        [-1.0, 1.0, 1.0],
    ];
    let mut d = [[0.0f64; 3]; 8];
    for a in 0..8 {
        let (x, e, z) = (nodes[a][0], nodes[a][1], nodes[a][2]);
        d[a][0] = 0.125 * x * (1.0 + e * eta) * (1.0 + z * zeta);
        d[a][1] = 0.125 * (1.0 + x * xi) * e * (1.0 + z * zeta);
        d[a][2] = 0.125 * (1.0 + x * xi) * (1.0 + e * eta) * z;
    }
    d
}

/// Gauss points and weights for the element's own scheme, in natural
/// coordinates (weights sum to 8).
fn gauss(integration: Integration) -> (Vec<[f64; 3]>, Vec<f64>) {
    match integration {
        Integration::Full => {
            let g = 1.0 / 3.0f64.sqrt();
            let mut p = Vec::new();
            for &z in &[-g, g] {
                for &e in &[-g, g] {
                    for &xx in &[-g, g] {
                        p.push([xx, e, z]);
                    }
                }
            }
            (p, vec![1.0; 8])
        }
        Integration::Reduced => (vec![[0.0, 0.0, 0.0]], vec![8.0]),
    }
}

/// Assemble the tangent stiffness on a mesh, with a consistent body-force load
/// vector from the manufactured field. Sparse assembly: an `n^3` mesh has
/// `3(n+1)^3` dofs and the dense matrix does not fit past `n = 16`.
fn assemble_manufactured(
    n: usize,
    integration: Integration,
    nu: f64,
) -> (Vec<V3>, Vec<[usize; 8]>, Csr, Vec<f64>) {
    let (x, hexes) = mesh(n);
    let mat = material(nu);
    let c = mat.c();
    let ndof = x.len() * NDOF;
    let mut rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); ndof];
    let mut fg = vec![0.0; ndof];
    let (pts, wts) = gauss(integration);

    for h in hexes.iter() {
        let x0 = [
            x[h[0]], x[h[1]], x[h[2]], x[h[3]], x[h[4]], x[h[5]], x[h[6]], x[h[7]],
        ];
        let el = Hex8::new(x0, mat, integration);
        let k = el.tangent();
        for i in 0..NDOF * NNODE {
            let gi = h[i / NDOF] * NDOF + i % NDOF;
            for j in 0..NDOF * NNODE {
                let gj = h[j / NDOF] * NDOF + j % NDOF;
                rows[gi].push((gj, k[i * NDOF * NNODE + j]));
            }
        }
        // Consistent nodal loads: int N^T f dV, same quadrature as the element.
        for (q, pt) in pts.iter().enumerate() {
            let nval = shape(pt[0], pt[1], pt[2]);
            let d = deriv(pt[0], pt[1], pt[2]);
            let mut pos = [0.0f64; 3];
            let mut jac = [[0.0f64; 3]; 3];
            for a in 0..8 {
                for i in 0..3 {
                    pos[i] += nval[a] * x0[a][i];
                    for j in 0..3 {
                        jac[i][j] += x0[a][i] * d[a][j];
                    }
                }
            }
            let det = mat3_det(&jac);
            let fb = body_force(pos[0], pos[1], pos[2], &c);
            let w = wts[q] * det;
            for a in 0..8 {
                for i in 0..3 {
                    fg[h[a] * NDOF + i] += nval[a] * fb[i] * w;
                }
            }
        }
    }
    let csr = Csr::from_rows(ndof, rows);
    (x, hexes, csr, fg)
}

/// Dirichlet mask for the manufactured case: all six faces fixed.
fn boundary_mask(x: &[V3], n: usize) -> Vec<bool> {
    let mut fixed = vec![false; x.len() * NDOF];
    for k in 0..=n {
        for j in 0..=n {
            for i in 0..=n {
                if i == 0 || j == 0 || k == 0 || i == n || j == n || k == n {
                    let idx = (k * (n + 1) + j) * (n + 1) + i;
                    for d in 0..3 {
                        fixed[idx * NDOF + d] = true;
                    }
                }
            }
        }
    }
    fixed
}

/// Solve the manufactured problem and return the `L2` relative displacement
/// error against the exact field.
pub fn solve_manufactured(n: usize, integration: Integration, nu: f64) -> f64 {
    let (x, hexes, kg, fg) = assemble_manufactured(n, integration, nu);
    let ndof = x.len() * NDOF;
    let fixed = boundary_mask(&x, n);
    let mut u = vec![0.0; ndof];
    for i in 0..x.len() {
        let e = manufactured(x[i][0], x[i][1], x[i][2]);
        for d in 0..3 {
            if fixed[i * NDOF + d] {
                u[i * NDOF + d] = e[d];
            }
        }
    }
    // Reduced system.
    let mut map = vec![usize::MAX; ndof];
    let mut nfree = 0;
    for i in 0..ndof {
        if !fixed[i] {
            map[i] = nfree;
            nfree += 1;
        }
    }
    let mut kred_rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); nfree];
    let mut fred = vec![0.0; nfree];
    for i in 0..ndof {
        if map[i] == usize::MAX {
            continue;
        }
        fred[map[i]] = fg[i];
        for k in kg.row_ptr[i]..kg.row_ptr[i + 1] {
            let j = kg.col[k];
            if map[j] != usize::MAX {
                kred_rows[map[i]].push((map[j], kg.val[k]));
            }
        }
    }
    // Move the Dirichlet contributions to the right-hand side.
    for i in 0..ndof {
        if map[i] != usize::MAX {
            continue;
        }
        for k in kg.row_ptr[i]..kg.row_ptr[i + 1] {
            let j = kg.col[k];
            if map[j] != usize::MAX {
                fred[map[j]] -= kg.val[k] * u[i];
            }
        }
    }
    let kred = Csr::from_rows(nfree, kred_rows);
    let (sol, rel) = kred.cg(&fred, 1e-12, 50000);
    assert!(
        rel < 1e-8,
        "CG did not converge at n = {n}: relative residual {rel:.2e}"
    );
    for i in 0..ndof {
        if map[i] != usize::MAX {
            u[i] = sol[map[i]];
        }
    }

    // L2 error of the displacement field, integrated with 2x2x2 Gauss.
    let mut num = 0.0;
    let mut den = 0.0;
    let g = 1.0 / 3.0f64.sqrt();
    for h in hexes.iter() {
        let x0 = [
            x[h[0]], x[h[1]], x[h[2]], x[h[3]], x[h[4]], x[h[5]], x[h[6]], x[h[7]],
        ];
        for &z in &[-g, g] {
            for &e in &[-g, g] {
                for &xx in &[-g, g] {
                    let nval = shape(xx, e, z);
                    let d = deriv(xx, e, z);
                    let mut pos = [0.0f64; 3];
                    let mut jac = [[0.0f64; 3]; 3];
                    for a in 0..8 {
                        for i in 0..3 {
                            pos[i] += nval[a] * x0[a][i];
                            for j in 0..3 {
                                jac[i][j] += x0[a][i] * d[a][j];
                            }
                        }
                    }
                    let det = mat3_det(&jac);
                    let mut uh = [0.0f64; 3];
                    for a in 0..8 {
                        for i in 0..3 {
                            uh[i] += nval[a] * u[h[a] * NDOF + i];
                        }
                    }
                    let ex = manufactured(pos[0], pos[1], pos[2]);
                    for i in 0..3 {
                        let diff = uh[i] - ex[i];
                        num += diff * diff * det;
                        den += ex[i] * ex[i] * det;
                    }
                }
            }
        }
    }
    (num / den).sqrt()
}

/// The `L2`-best trilinear approximation of the manufactured field on the same
/// mesh: the smallest error **any** hex8 solution can have, because the discrete
/// space cannot represent the field better than its `L2` projection onto it.
///
/// This is the number the case E limit has to be judged against. If the frozen
/// limit is below this floor, no implementation can pass it; the floor is the
/// defect, not the element.
///
/// The projection is integrated with 3x3x3 Gauss, not the element's 2x2x2: the
/// 8-point rule makes the 8x8 mass matrix singular (8 shape functions against 8
/// points), and a singular mass matrix reports a machine-zero error for any
/// field — the first version of this diagnostic did exactly that.
pub fn projection_floor(n: usize) -> f64 {
    const G3: [f64; 3] = [-0.7745966692414834, 0.0, 0.7745966692414834];
    const W3: [f64; 3] = [0.5555555555555556, 0.8888888888888888, 0.5555555555555556];
    let h = SIDE / n as f64;
    let mut num = 0.0;
    let mut den = 0.0;
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                let ox = i as f64 * h;
                let oy = j as f64 * h;
                let oz = k as f64 * h;
                let mut m = [[0.0f64; 8]; 8];
                let mut bb = [[0.0f64; 8]; 3];
                for (iz, &z) in G3.iter().enumerate() {
                    for (ie, &e) in G3.iter().enumerate() {
                        for (ix, &xx) in G3.iter().enumerate() {
                            let w = W3[iz] * W3[ie] * W3[ix];
                            let nv = shape(xx, e, z);
                            let mut pos = [ox, oy, oz];
                            for a in 0..8 {
                                let dx = if a == 1 || a == 2 || a == 5 || a == 6 { h } else { 0.0 };
                                let dy = if a == 2 || a == 3 || a == 6 || a == 7 { h } else { 0.0 };
                                let dz = if a >= 4 { h } else { 0.0 };
                                pos[0] += nv[a] * dx;
                                pos[1] += nv[a] * dy;
                                pos[2] += nv[a] * dz;
                            }
                            let ex = manufactured(pos[0], pos[1], pos[2]);
                            for a in 0..8 {
                                for b in 0..8 {
                                    m[a][b] += w * nv[a] * nv[b];
                                }
                                for q in 0..3 {
                                    bb[q][a] += w * nv[a] * ex[q];
                                }
                            }
                        }
                    }
                }
                let mut coef = [[0.0f64; 8]; 3];
                for q in 0..3 {
                    let mut mm = m;
                    let mut rhs = bb[q];
                    for c in 0..8 {
                        let mut p = c;
                        for r in c + 1..8 {
                            if mm[r][c].abs() > mm[p][c].abs() {
                                p = r;
                            }
                        }
                        mm.swap(c, p);
                        rhs.swap(c, p);
                        for r in c + 1..8 {
                            let f = mm[r][c] / mm[c][c];
                            for cc in c..8 {
                                mm[r][cc] -= f * mm[c][cc];
                            }
                            rhs[r] -= f * rhs[c];
                        }
                    }
                    for c in (0..8).rev() {
                        let mut s = rhs[c];
                        for cc in c + 1..8 {
                            s -= mm[c][cc] * coef[q][cc];
                        }
                        coef[q][c] = s / mm[c][c];
                    }
                }
                for (iz, &z) in G3.iter().enumerate() {
                    for (ie, &e) in G3.iter().enumerate() {
                        for (ix, &xx) in G3.iter().enumerate() {
                            let w = W3[iz] * W3[ie] * W3[ix];
                            let nv = shape(xx, e, z);
                            let mut pos = [ox, oy, oz];
                            let mut uh = [0.0f64; 3];
                            for a in 0..8 {
                                let dx = if a == 1 || a == 2 || a == 5 || a == 6 { h } else { 0.0 };
                                let dy = if a == 2 || a == 3 || a == 6 || a == 7 { h } else { 0.0 };
                                let dz = if a >= 4 { h } else { 0.0 };
                                pos[0] += nv[a] * dx;
                                pos[1] += nv[a] * dy;
                                pos[2] += nv[a] * dz;
                                for q in 0..3 {
                                    uh[q] += nv[a] * coef[q][a];
                                }
                            }
                            let ex = manufactured(pos[0], pos[1], pos[2]);
                            let det = h * h * h / 8.0;
                            for q in 0..3 {
                                let d = uh[q] - ex[q];
                                num += w * d * d * det;
                                den += w * ex[q] * ex[q] * det;
                            }
                        }
                    }
                }
            }
        }
    }
    (num / den).sqrt()
}

/// Case F as frozen: uniaxial strain, `nu = 0.4999`, `4^3` mesh, `sigma_zz`
/// against `(lambda + 2 mu) eps`.
///
/// Returns `(relative error, computed/exact ratio)`.
pub fn case_f_uniaxial_strain(n: usize, integration: Integration, nu: f64, eps: f64) -> (f64, f64) {
    let (x, hexes) = mesh(n);
    let mat = material(nu);
    let ndof = x.len() * NDOF;
    let mut rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); ndof];
    for h in hexes.iter() {
        let x0 = [
            x[h[0]], x[h[1]], x[h[2]], x[h[3]], x[h[4]], x[h[5]], x[h[6]], x[h[7]],
        ];
        let el = Hex8::new(x0, mat, integration);
        let k = el.tangent();
        for i in 0..NDOF * NNODE {
            let gi = h[i / NDOF] * NDOF + i % NDOF;
            for j in 0..NDOF * NNODE {
                let gj = h[j / NDOF] * NDOF + j % NDOF;
                rows[gi].push((gj, k[i * NDOF * NNODE + j]));
            }
        }
    }
    let kg = Csr::from_rows(ndof, rows);

    // Uniaxial strain: u_x = u_y = 0 on the sides, w = 0 at z = 0 and
    // w = eps L at z = L.
    let mut fixed = vec![false; ndof];
    let mut u = vec![0.0; ndof];
    for k in 0..=n {
        for j in 0..=n {
            for i in 0..=n {
                let idx = (k * (n + 1) + j) * (n + 1) + i;
                let on_side = i == 0 || j == 0 || i == n || j == n;
                if on_side {
                    fixed[idx * NDOF] = true;
                    fixed[idx * NDOF + 1] = true;
                }
                if k == 0 || k == n {
                    fixed[idx * NDOF + 2] = true;
                }
                if k == n {
                    u[idx * NDOF + 2] = eps * SIDE;
                }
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
    let mut kred_rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); nfree];
    let mut fred = vec![0.0; nfree];
    for i in 0..ndof {
        if map[i] != usize::MAX {
            continue;
        }
        for k in kg.row_ptr[i]..kg.row_ptr[i + 1] {
            let j = kg.col[k];
            if map[j] != usize::MAX {
                fred[map[j]] -= kg.val[k] * u[i];
            }
        }
    }
    for i in 0..ndof {
        if map[i] == usize::MAX {
            continue;
        }
        for k in kg.row_ptr[i]..kg.row_ptr[i + 1] {
            let j = kg.col[k];
            if map[j] != usize::MAX {
                kred_rows[map[i]].push((map[j], kg.val[k]));
            }
        }
    }
    let kred = Csr::from_rows(nfree, kred_rows);
    let (sol, rel) = kred.cg(&fred, 1e-12, 50000);
    assert!(
        rel < 1e-8,
        "CG did not converge in case F at n = {n}: {rel:.2e}"
    );
    for i in 0..ndof {
        if map[i] != usize::MAX {
            u[i] = sol[map[i]];
        }
    }
    // Reaction at the loaded face gives sigma_zz.
    let mut reaction = 0.0;
    for k in 0..=n {
        for j in 0..=n {
            for i in 0..=n {
                let idx = (k * (n + 1) + j) * (n + 1) + i;
                if k == n {
                    let dof = idx * NDOF + 2;
                    for kk in kg.row_ptr[dof]..kg.row_ptr[dof + 1] {
                        reaction += kg.val[kk] * u[kg.col[kk]];
                    }
                }
            }
        }
    }
    let sigma_zz_num = reaction / (SIDE * SIDE);
    let sigma_zz_exact = (mat.lambda() + 2.0 * mat.mu()) * eps;
    let err = (sigma_zz_num - sigma_zz_exact).abs() / sigma_zz_exact;
    (err, sigma_zz_num / sigma_zz_exact)
}

// ---------------------------------------------------------------------------
// A-D: rigid body, constant strain, dilation, spurious modes
// ---------------------------------------------------------------------------

/// Deterministic xorshift, same generator and seed as the shell cases.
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

/// `n x n x n` hex mesh over `[0, SIDE]^3`, interior nodes distorted by
/// `distort_frac` of the element size.
pub fn mesh_distorted(n: usize, distort_frac: f64) -> (Vec<V3>, Vec<[usize; 8]>) {
    let h = SIDE / n as f64;
    let mut x = Vec::with_capacity((n + 1) * (n + 1) * (n + 1));
    for k in 0..=n {
        for j in 0..=n {
            for i in 0..=n {
                x.push([i as f64 * h, j as f64 * h, k as f64 * h]);
            }
        }
    }
    let mut rng = Rng::new(0xC0FFEE);
    for k in 1..n {
        for j in 1..n {
            for i in 1..n {
                let idx = (k * (n + 1) + j) * (n + 1) + i;
                x[idx][0] += (rng.unit() - 0.5) * 2.0 * distort_frac * h;
                x[idx][1] += (rng.unit() - 0.5) * 2.0 * distort_frac * h;
                x[idx][2] += (rng.unit() - 0.5) * 2.0 * distort_frac * h;
            }
        }
    }
    let mut hexes = Vec::with_capacity(n * n * n);
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                let base = |di: usize, dj: usize, dk: usize| -> usize {
                    ((k + dk) * (n + 1) + (j + dj)) * (n + 1) + (i + di)
                };
                hexes.push([
                    base(0, 0, 0),
                    base(1, 0, 0),
                    base(1, 1, 0),
                    base(0, 1, 0),
                    base(0, 0, 1),
                    base(1, 0, 1),
                    base(1, 1, 1),
                    base(0, 1, 1),
                ]);
            }
        }
    }
    (x, hexes)
}

/// Elements for a mesh.
pub fn elements(x: &[V3], hexes: &[[usize; 8]], integration: Integration) -> Vec<Hex8> {
    hexes
        .iter()
        .map(|h| {
            Hex8::new(
                [
                    x[h[0]], x[h[1]], x[h[2]], x[h[3]], x[h[4]], x[h[5]], x[h[6]], x[h[7]],
                ],
                material(NU),
                integration,
            )
        })
        .collect()
}

/// Total strain energy and internal force for a nodal displacement field.
pub fn patch_response(els: &[Hex8], hexes: &[[usize; 8]], u: &[f64]) -> (f64, Vec<f64>) {
    let mut energy = 0.0;
    let mut f = vec![0.0; u.len()];
    for (e, el) in els.iter().enumerate() {
        let h = &hexes[e];
        let mut ul = [0.0; NDOF * NNODE];
        for a in 0..NNODE {
            for k in 0..NDOF {
                ul[a * NDOF + k] = u[h[a] * NDOF + k];
            }
        }
        energy += el.energy(&ul);
        let fe = el.force(&ul);
        for a in 0..NNODE {
            for k in 0..NDOF {
                f[h[a] * NDOF + k] += fe[a * NDOF + k];
            }
        }
    }
    (energy, f)
}

/// Energy scale `E V`.
pub fn energy_scale() -> f64 {
    E * SIDE.powi(3)
}

/// Force scale `E A` for an `n^3` mesh.
pub fn force_scale(n: usize) -> f64 {
    E * (SIDE / n as f64).powi(2)
}

/// Case A: worst `energy / EV` and worst `force / EA` over the six rigid
/// motions, `theta` up to `pi/2`.
pub fn case_a(distort: f64, integration: Integration) -> (f64, f64) {
    use crate::linalg3::{rotate_axis_angle, sub};
    let (x, hexes) = mesh_distorted(2, distort);
    let els = elements(&x, &hexes, integration);
    let ndof = x.len() * NDOF;
    let mut worst_e = 0.0f64;
    let mut worst_f = 0.0f64;
    for &theta in &[1e-3, 0.1, 0.5, 1.0, std::f64::consts::FRAC_PI_2] {
        let mut motions: Vec<Vec<f64>> = Vec::new();
        for axis in 0..3 {
            let mut u = vec![0.0; ndof];
            for i in 0..x.len() {
                u[i * NDOF + axis] = 1e-3;
            }
            motions.push(u);
        }
        for axis in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] {
            let mut u = vec![0.0; ndof];
            for i in 0..x.len() {
                let r = rotate_axis_angle(axis, theta, x[i]);
                let d = sub(r, x[i]);
                for k in 0..3 {
                    u[i * NDOF + k] = d[k];
                }
            }
            motions.push(u);
        }
        for u in motions {
            let (en, f) = patch_response(&els, &hexes, &u);
            worst_e = worst_e.max(en / energy_scale());
            worst_f = worst_f.max(f.iter().fold(0.0f64, |a, b| a.max(b.abs())) / force_scale(2));
        }
    }
    (worst_e, worst_f)
}

/// Case B: worst **absolute** strain error, worst relative stress error, and
/// relative energy error for `u = F x`.
///
/// Strain error is absolute, as frozen (`<= 1e-10`); stress and energy are
/// relative.
pub fn case_b(distort: f64, integration: Integration, f: [[f64; 3]; 3]) -> (f64, f64, f64) {
    let (x, hexes) = mesh_distorted(2, distort);
    let els = elements(&x, &hexes, integration);
    let mut u = vec![0.0; x.len() * NDOF];
    for i in 0..x.len() {
        for a in 0..3 {
            for b in 0..3 {
                u[i * NDOF + a] += f[a][b] * x[i][b];
            }
        }
    }
    let eps_exact = [
        f[0][0],
        f[1][1],
        f[2][2],
        f[0][1] + f[1][0],
        f[1][2] + f[2][1],
        f[2][0] + f[0][2],
    ];
    let c = material(NU).c();
    let mut sig_exact = [0.0f64; 6];
    for i in 0..6 {
        for j in 0..6 {
            sig_exact[i] += c[i][j] * eps_exact[j];
        }
    }
    let mut e_exact = 0.0;
    for i in 0..6 {
        e_exact += eps_exact[i] * sig_exact[i];
    }
    e_exact *= 0.5 * SIDE.powi(3);

    let mut strain_err = 0.0f64;
    let mut stress_err = 0.0f64;
    let mut energy = 0.0;
    for (e, el) in els.iter().enumerate() {
        let h = &hexes[e];
        let mut ul = [0.0; NDOF * NNODE];
        for a in 0..NNODE {
            for k in 0..NDOF {
                ul[a * NDOF + k] = u[h[a] * NDOF + k];
            }
        }
        energy += el.energy(&ul);
        let local = el.local_dofs(&ul);
        let nq = match integration {
            Integration::Full => 8,
            Integration::Reduced => 1,
        };
        for q in 0..nq {
            let b = el.b_matrix(q);
            let mut eps = [0.0f64; 6];
            for i in 0..6 {
                for j in 0..NDOF * NNODE {
                    eps[i] += b[i * NDOF * NNODE + j] * local[j];
                }
            }
            let mut sig = [0.0f64; 6];
            for i in 0..6 {
                for j in 0..6 {
                    sig[i] += c[i][j] * eps[j];
                }
            }
            for i in 0..6 {
                strain_err = strain_err.max((eps[i] - eps_exact[i]).abs());
                if sig_exact[i].abs() > 1e-12 * E {
                    stress_err =
                        stress_err.max((sig[i] - sig_exact[i]).abs() / sig_exact[i].abs());
                }
            }
        }
    }
    let energy_err = (energy - e_exact).abs() / e_exact;
    (strain_err, stress_err, energy_err)
}

/// Case B plus a rigid rotation: `u = (eps + omega) x`.
///
/// Reported next to case B, not as part of it. The corotational frame removes
/// the rotation to first order, so the strain the element sees is
/// `sym(R^T F) - I = sym(F) + sym(eps omega - omega eps) + O(g^3)`; the `O(g^2)`
/// term is the exact finite-rotation relation, not a defect.
pub fn case_b_rotation(distort: f64, integration: Integration, g: f64) -> (f64, f64) {
    let eps = [[0.0, g, 0.0], [g, 0.0, 0.0], [0.0, 0.0, 0.0]];
    let om = [[0.0, -g, 0.0], [g, 0.0, 0.0], [0.0, 0.0, 0.0]];
    let mut f = [[0.0f64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            f[i][j] = eps[i][j] + om[i][j];
        }
    }
    let (x, hexes) = mesh_distorted(2, distort);
    let els = elements(&x, &hexes, integration);
    let mut u = vec![0.0; x.len() * NDOF];
    for i in 0..x.len() {
        for a in 0..3 {
            for b in 0..3 {
                u[i * NDOF + a] += f[a][b] * x[i][b];
            }
        }
    }
    let eps_exact = [0.0, 0.0, 0.0, 2.0 * g, 0.0, 0.0];
    let scale = 2.0 * g;
    let mut worst_abs = 0.0f64;
    let mut worst_rel = 0.0f64;
    for (e, el) in els.iter().enumerate() {
        let h = &hexes[e];
        let mut ul = [0.0; NDOF * NNODE];
        for a in 0..NNODE {
            for k in 0..NDOF {
                ul[a * NDOF + k] = u[h[a] * NDOF + k];
            }
        }
        let local = el.local_dofs(&ul);
        let b = el.b_matrix(0);
        let mut e_num = [0.0f64; 6];
        for i in 0..6 {
            for j in 0..NDOF * NNODE {
                e_num[i] += b[i * NDOF * NNODE + j] * local[j];
            }
        }
        for i in 0..6 {
            worst_abs = worst_abs.max((e_num[i] - eps_exact[i]).abs());
            worst_rel = worst_rel.max((e_num[i] - eps_exact[i]).abs() / scale);
        }
    }
    (worst_abs, worst_rel)
}

/// Case C: pure dilation `u = eps I x`. Returns relative volumetric error,
/// deviatoric stress over `E`, and relative energy error.
pub fn case_c(distort: f64, integration: Integration, eps: f64) -> (f64, f64, f64) {
    let (x, hexes) = mesh_distorted(2, distort);
    let els = elements(&x, &hexes, integration);
    let mut u = vec![0.0; x.len() * NDOF];
    for i in 0..x.len() {
        for a in 0..3 {
            u[i * NDOF + a] = eps * x[i][a];
        }
    }
    let mut energy = 0.0;
    let mut worst_vol = 0.0f64;
    let mut worst_dev = 0.0f64;
    let c = material(NU).c();
    for (e, el) in els.iter().enumerate() {
        let h = &hexes[e];
        let mut ul = [0.0; NDOF * NNODE];
        for a in 0..NNODE {
            for k in 0..NDOF {
                ul[a * NDOF + k] = u[h[a] * NDOF + k];
            }
        }
        energy += el.energy(&ul);
        let local = el.local_dofs(&ul);
        let nq = match integration {
            Integration::Full => 8,
            Integration::Reduced => 1,
        };
        for q in 0..nq {
            let b = el.b_matrix(q);
            let mut eps_v = [0.0f64; 6];
            for i in 0..6 {
                for j in 0..NDOF * NNODE {
                    eps_v[i] += b[i * NDOF * NNODE + j] * local[j];
                }
            }
            let vol = eps_v[0] + eps_v[1] + eps_v[2];
            worst_vol = worst_vol.max((vol - 3.0 * eps).abs() / (3.0 * eps).abs());
            let mut sig = [0.0f64; 6];
            for i in 0..6 {
                for j in 0..6 {
                    sig[i] += c[i][j] * eps_v[j];
                }
            }
            let mean = (sig[0] + sig[1] + sig[2]) / 3.0;
            for i in 0..3 {
                worst_dev = worst_dev.max((sig[i] - mean).abs() / E);
            }
            for i in 3..6 {
                worst_dev = worst_dev.max(sig[i].abs() / E);
            }
        }
    }
    let k = material(NU).bulk();
    let e_exact = 4.5 * k * eps * eps * SIDE.powi(3);
    let energy_err = (energy - e_exact).abs() / e_exact;
    (worst_vol, worst_dev, energy_err)
}

/// Case D: zero-mode count on a free `n^3` mesh, plus the energy of the
/// hourglass checkerboard pattern on one element.
pub fn case_d(n: usize, integration: Integration) -> (usize, f64) {
    let (x, hexes) = mesh_distorted(n, 0.0);
    let els = elements(&x, &hexes, integration);
    let ndof = x.len() * NDOF;
    let mut kg = vec![0.0; ndof * ndof];
    for (e, el) in els.iter().enumerate() {
        let k = el.tangent();
        let h = &hexes[e];
        for i in 0..NDOF * NNODE {
            for j in 0..NDOF * NNODE {
                let gi = h[i / NDOF] * NDOF + i % NDOF;
                let gj = h[j / NDOF] * NDOF + j % NDOF;
                kg[gi * ndof + gj] += k[i * NDOF * NNODE + j];
            }
        }
    }
    let zero = crate::linalg3::count_small_eigenvalues(&kg, ndof, 1e-8);

    // Hourglass energy for the checkerboard mode on one element. `u_x = xi eta`
    // is orthogonal to 1, x, y, z at the nodes, so a 1-point scheme cannot see
    // it. The amplitude is 1e-3: at unit amplitude the displacements invert the
    // element and the frame is no longer a rotation, which reads as zero energy.
    let (x1, h1) = mesh_distorted(1, 0.0);
    let q = h1[0];
    let el = Hex8::new(
        [x1[q[0]], x1[q[1]], x1[q[2]], x1[q[3]], x1[q[4]], x1[q[5]], x1[q[6]], x1[q[7]]],
        material(NU),
        integration,
    );
    let xi = [-1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0, -1.0];
    let eta = [-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0];
    let amp = 1e-3;
    let mut u = [0.0f64; NDOF * NNODE];
    for a in 0..NNODE {
        u[a * NDOF] = amp * xi[a] * eta[a];
    }
    let e_hg = el.energy(&u);
    (zero, e_hg / energy_scale())
}

/// Cantilever under a tip shear load, the locking probe.
///
/// The frozen case F uses uniaxial strain, which is a **constant-strain** state
/// that hex8 represents exactly at any `nu` — it therefore passes at
/// `nu = 0.4999` for a fully integrated element that locks badly in bending.
/// This probe measures the locking the frozen case cannot see: a bending
/// problem where a locking element is far too stiff as `nu -> 1/2`.
///
/// Returns the tip deflection divided by the Euler–Bernoulli value
/// `F L^3 / (3 E I)`.
pub fn cantilever_tip_ratio(nu: f64, integration: Integration, nx: usize, ny: usize, nz: usize) -> f64 {
    cantilever_tip_ratio_hg(nu, integration, nx, ny, nz, 1.0)
}

/// As `cantilever_tip_ratio`, with an explicit hourglass scale (ignored by the
/// fully integrated scheme).
pub fn cantilever_tip_ratio_hg(
    nu: f64,
    integration: Integration,
    nx: usize,
    ny: usize,
    nz: usize,
    hourglass_scale: f64,
) -> f64 {
    let (lx, ly, lz) = (1.0f64, 0.2f64, 0.1f64);
    let hx = lx / nx as f64;
    let hy = ly / ny as f64;
    let hz = lz / nz as f64;
    let mut x = Vec::new();
    for k in 0..=nz {
        for j in 0..=ny {
            for i in 0..=nx {
                x.push([i as f64 * hx, j as f64 * hy, k as f64 * hz]);
            }
        }
    }
    let mut hexes = Vec::new();
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let b = |di: usize, dj: usize, dk: usize| -> usize {
                    ((k + dk) * (ny + 1) + (j + dj)) * (nx + 1) + (i + di)
                };
                hexes.push([
                    b(0, 0, 0),
                    b(1, 0, 0),
                    b(1, 1, 0),
                    b(0, 1, 0),
                    b(0, 0, 1),
                    b(1, 0, 1),
                    b(1, 1, 1),
                    b(0, 1, 1),
                ]);
            }
        }
    }
    let ndof = x.len() * NDOF;
    let mat = material_hg(nu, hourglass_scale);
    let mut rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); ndof];
    for h in hexes.iter() {
        let x0 = [
            x[h[0]], x[h[1]], x[h[2]], x[h[3]], x[h[4]], x[h[5]], x[h[6]], x[h[7]],
        ];
        let el = Hex8::new(x0, mat, integration);
        let k = el.tangent();
        for i in 0..NDOF * NNODE {
            let gi = h[i / NDOF] * NDOF + i % NDOF;
            for j in 0..NDOF * NNODE {
                let gj = h[j / NDOF] * NDOF + j % NDOF;
                rows[gi].push((gj, k[i * NDOF * NNODE + j]));
            }
        }
    }
    let kg = Csr::from_rows(ndof, rows);
    let mut fixed = vec![false; ndof];
    for k in 0..=nz {
        for j in 0..=ny {
            let idx = (k * (ny + 1) + j) * (nx + 1);
            for d in 0..3 {
                fixed[idx * NDOF + d] = true;
            }
        }
    }
    let mut fg = vec![0.0; ndof];
    let tip_count = ((ny + 1) * (nz + 1)) as f64;
    for k in 0..=nz {
        for j in 0..=ny {
            let idx = (k * (ny + 1) + j) * (nx + 1) + nx;
            fg[idx * NDOF + 1] = -1.0 / tip_count;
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
    let mut kred_rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); nfree];
    let mut fred = vec![0.0; nfree];
    for i in 0..ndof {
        if map[i] == usize::MAX {
            continue;
        }
        fred[map[i]] = fg[i];
        for k in kg.row_ptr[i]..kg.row_ptr[i + 1] {
            let j = kg.col[k];
            if map[j] != usize::MAX {
                kred_rows[map[i]].push((map[j], kg.val[k]));
            }
        }
    }
    let kred = Csr::from_rows(nfree, kred_rows);
    let (sol, rel) = kred.cg(&fred, 1e-10, 200000);
    assert!(
        rel < 1e-6,
        "CG did not converge in cantilever at nu = {nu}: {rel:.2e}"
    );
    let mut sum = 0.0;
    for k in 0..=nz {
        for j in 0..=ny {
            let idx = (k * (ny + 1) + j) * (nx + 1) + nx;
            sum += sol[map[idx * NDOF + 1]];
        }
    }
    let tip = sum / tip_count;
    let i_sec = lz * ly.powi(3) / 12.0;
    let eb = lx.powi(3) / (3.0 * E * i_sec);
    tip / eb
}
