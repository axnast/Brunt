//! 8-node trilinear hexahedron in 3D, 3 dof per node, corotational.
//!
//! This is the solid element the patch tests in `docs/solid-patch-cases.md`
//! target. Cases were frozen before this file existed.
//!
//! Two integration schemes are available, because the patch tests score both:
//!
//! * **Full** — 2x2x2 Gauss. Exact for a constant strain on a distorted
//!   element, but rank-sufficient only with an hourglass stabilisation, and it
//!   locks as `nu -> 1/2`.
//! * **Reduced** — 1-point Gauss at the element centre with Flanagan–Belytschko
//!   hourglass control. Cheap and unlockable, but its centre-point `B` cannot
//!   reproduce a constant strain on a distorted (non-parallelepiped) element.
//!
//! That second property is the same defect that eliminated Belytschko–Tsay for
//! shells, and the solid patch tests measure it rather than assume it.
//!
//! ## Corotational frame
//!
//! A small-strain strain measure gives `O(theta^2)` energy for a rigid rotation
//! of finite angle. Case A takes rotations to `pi/2`, so the element removes the
//! rigid rotation first: the frame is the polar rotation factor of the
//! deformation gradient built from the element's corner nodes in global axes,
//! and the local displacement is `R^T x_cur - x_ref`. Strain is measured
//! linearly in that frame. This is a description of the deformation, not a
//! change to the material law.
//!
//! ## Sign conventions
//!
//! Strain vector order is `[eps_xx, eps_yy, eps_zz, gamma_xy, gamma_yz,
//! gamma_zx]`, engineering shear. Stress is ordered the same way.

use crate::linalg3::{mat3_inv, mat3_mul, mat3_transpose, sub, V3};

/// Degrees of freedom per node.
pub const NDOF: usize = 3;
/// Nodes per element.
pub const NNODE: usize = 8;
/// Degrees of freedom per element.
pub const NEDOF: usize = NDOF * NNODE;

/// Integration scheme.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Integration {
    /// 2x2x2 Gauss.
    Full,
    /// 1-point Gauss with Flanagan–Belytschko hourglass control.
    Reduced,
}

/// Isotropic linear elastic material.
#[derive(Clone, Copy, Debug)]
pub struct SolidMaterial {
    /// Young's modulus (Pa).
    pub e_mod: f64,
    /// Poisson ratio.
    pub nu: f64,
    /// Hourglass stiffness scale for the reduced scheme. `1.0` is the
    /// Flanagan–Belytschko default; it is a numerical parameter, not a material
    /// property.
    pub hourglass_scale: f64,
}

impl SolidMaterial {
    /// Lame's first parameter.
    pub fn lambda(&self) -> f64 {
        self.e_mod * self.nu / ((1.0 + self.nu) * (1.0 - 2.0 * self.nu))
    }

    /// Shear modulus.
    pub fn mu(&self) -> f64 {
        self.e_mod / (2.0 * (1.0 + self.nu))
    }

    /// Volumetric (bulk) modulus.
    pub fn bulk(&self) -> f64 {
        self.lambda() + 2.0 * self.mu() / 3.0
    }

    /// 6x6 constitutive matrix, row-major, for the strain order above.
    pub fn c(&self) -> [[f64; 6]; 6] {
        let (l, m) = (self.lambda(), self.mu());
        let mut c = [[0.0f64; 6]; 6];
        for i in 0..3 {
            for j in 0..3 {
                c[i][j] = l;
            }
            c[i][i] = l + 2.0 * m;
        }
        for i in 3..6 {
            c[i][i] = m;
        }
        c
    }
}

/// The trilinear hex, with reference geometry and a corotational frame.
#[derive(Clone, Debug)]
pub struct Hex8 {
    /// Reference nodal positions.
    pub x_ref: [V3; NNODE],
    /// Material.
    pub material: SolidMaterial,
    /// Integration scheme.
    pub integration: Integration,
    /// Reference volume (m^3).
    pub volume: f64,
    /// `dN/dx` at the quadrature points, on the reference geometry.
    /// For the full scheme there are 8 points; for the reduced scheme, 1.
    dndx: Vec<[f64; NEDOF]>,
    /// Quadrature weights times `det J`, same length as `dndx`.
    weights: Vec<f64>,
}

/// Node natural coordinates, in the standard ordering.
const NODE_XI: [[f64; 3]; 8] = [
    [-1.0, -1.0, -1.0],
    [1.0, -1.0, -1.0],
    [1.0, 1.0, -1.0],
    [-1.0, 1.0, -1.0],
    [-1.0, -1.0, 1.0],
    [1.0, -1.0, 1.0],
    [1.0, 1.0, 1.0],
    [-1.0, 1.0, 1.0],
];

/// Trilinear shape functions at `(xi, eta, zeta)`.
pub fn shape(xi: f64, eta: f64, zeta: f64) -> [f64; 8] {
    let mut n = [0.0f64; 8];
    for a in 0..8 {
        let (x, e, z) = (NODE_XI[a][0], NODE_XI[a][1], NODE_XI[a][2]);
        n[a] = 0.125 * (1.0 + x * xi) * (1.0 + e * eta) * (1.0 + z * zeta);
    }
    n
}

/// Shape function derivatives with respect to the natural coordinates.
fn shape_deriv(xi: f64, eta: f64, zeta: f64) -> [[f64; 3]; 8] {
    let mut d = [[0.0f64; 3]; 8];
    for a in 0..8 {
        let (x, e, z) = (NODE_XI[a][0], NODE_XI[a][1], NODE_XI[a][2]);
        d[a][0] = 0.125 * x * (1.0 + e * eta) * (1.0 + z * zeta);
        d[a][1] = 0.125 * (1.0 + x * xi) * e * (1.0 + z * zeta);
        d[a][2] = 0.125 * (1.0 + x * xi) * (1.0 + e * eta) * z;
    }
    d
}

impl Hex8 {
    /// Build the element from reference nodal coordinates (global, metres).
    pub fn new(x: [V3; NNODE], material: SolidMaterial, integration: Integration) -> Self {
        // Quadrature points and weights.
        let g = 1.0 / 3.0f64.sqrt();
        let (points, weights): (Vec<[f64; 3]>, Vec<f64>) = match integration {
            Integration::Full => {
                let mut p = Vec::with_capacity(8);
                for &z in &[-g, g] {
                    for &e in &[-g, g] {
                        for &x in &[-g, g] {
                            p.push([x, e, z]);
                        }
                    }
                }
                (p, vec![1.0; 8])
            }
            Integration::Reduced => (vec![[0.0, 0.0, 0.0]], vec![8.0]),
        };

        let mut dndx = Vec::with_capacity(points.len());
        let mut wts = Vec::with_capacity(points.len());
        for (k, p) in points.iter().enumerate() {
            let dn = shape_deriv(p[0], p[1], p[2]);
            // Jacobian J[i][j] = d x_i / d xi_j.
            let mut j = [[0.0f64; 3]; 3];
            for a in 0..8 {
                for i in 0..3 {
                    for jj in 0..3 {
                        j[i][jj] += x[a][i] * dn[a][jj];
                    }
                }
            }
            let det = crate::linalg3::mat3_det(&j);
            assert!(
                det > 0.0,
                "inverted or degenerate element: det J = {det}"
            );
            let inv = mat3_inv(&j);
            // dN/dx = J^{-T} dN/dxi.
            //
            // Not `J^{-1} dN/dxi`: the chain rule is
            // `dN/dxi_k = sum_i (dN/dx_i) J[i][k]`, i.e. `grad_xi N = J^T grad_x N`,
            // so the inverse is transposed. The two agree when `J` is symmetric
            // — a cube, or any mesh whose elements happen to have a symmetric
            // Jacobian — and disagree for a sheared or distorted element. The
            // first version used `J^{-1}` and was exact on the regular mesh and
            // `5.7e-4` wrong on a sheared parallelepiped.
            let mut row = [0.0f64; NEDOF];
            for a in 0..8 {
                for i in 0..3 {
                    let mut s = 0.0;
                    for kk in 0..3 {
                        s += inv[kk][i] * dn[a][kk];
                    }
                    row[a * NDOF + i] = s;
                }
            }
            dndx.push(row);
            wts.push(weights[k] * det);
        }

        let volume: f64 = wts.iter().sum();
        Self {
            x_ref: x,
            material,
            integration,
            volume,
            dndx,
            weights: wts,
        }
    }

    /// Rotation factor of the element's deformation gradient, built from the
    /// corner nodes in global axes.
    ///
    /// Nodes 0-1-3 span two independent reference directions and node 4 gives
    /// the third, so the three columns are the images of `(1,0,0)`, `(0,1,0)`
    /// and `(0,0,1)` under the affine part of the deformation.
    /// Element rotation `R`, and the local displacements it produces.
    ///
    /// The local displacement is measured against the **rigidly rotated
    /// reference**, not against the reference itself:
    ///
    /// ```text
    /// u_local = R^T (x_cur - c_cur) - (x_ref - c_ref)
    /// ```
    ///
    /// The obvious `R^T u` is wrong. For a pure rigid rotation `x_cur = R x_ref`
    /// it gives `R^T(R x_ref - x_ref) = x_ref - R^T x_ref`, which is `O(theta)`,
    /// not zero — the element would report a first-order strain for a rigid
    /// rotation. Subtracting the rotated reference is what makes case A come out
    /// at machine zero instead of `O(theta)`.
    fn frame_and_local(&self, u_global: &[f64]) -> ([[f64; 3]; 3], [f64; NEDOF]) {
        let cur = |a: usize| -> V3 {
            let mut p = self.x_ref[a];
            for i in 0..3 {
                p[i] += u_global[a * NDOF + i];
            }
            p
        };
        let e1 = sub(cur(1), cur(0));
        let e2 = sub(cur(3), cur(0));
        let e3 = sub(cur(4), cur(0));
        let x1 = sub(self.x_ref[1], self.x_ref[0]);
        let x2 = sub(self.x_ref[3], self.x_ref[0]);
        let x3 = sub(self.x_ref[4], self.x_ref[0]);
        // F = [e1 e2 e3] [x1 x2 x3]^{-1}.
        let m = [[x1[0], x2[0], x3[0]], [x1[1], x2[1], x3[1]], [x1[2], x2[2], x3[2]]];
        let e = [[e1[0], e2[0], e3[0]], [e1[1], e2[1], e3[1]], [e1[2], e2[2], e3[2]]];
        let f = mat3_mul(&e, &mat3_inv(&m));
        let r = crate::linalg3::polar_rotation(&f);
        let rt = mat3_transpose(&r);

        // Centroids, and the reference centroid carried by the rotation.
        let mut c_ref = [0.0f64; 3];
        let mut c_cur = [0.0f64; 3];
        for a in 0..NNODE {
            for i in 0..3 {
                c_ref[i] += self.x_ref[a][i] / NNODE as f64;
                c_cur[i] += cur(a)[i] / NNODE as f64;
            }
        }
        let mut out = [0.0f64; NEDOF];
        for a in 0..NNODE {
            let d = sub(cur(a), c_cur);
            let mut dr = [0.0f64; 3];
            for i in 0..3 {
                let mut s = 0.0;
                for k in 0..3 {
                    s += rt[i][k] * d[k];
                }
                dr[i] = s;
            }
            for i in 0..3 {
                out[a * NDOF + i] = dr[i] - (self.x_ref[a][i] - c_ref[i]);
            }
        }
        (r, out)
    }

    /// Rotation of the element.
    pub fn frame(&self, u_global: &[f64]) -> [[f64; 3]; 3] {
        self.frame_and_local(u_global).0
    }

    /// Displacement of every node in the corotational frame.
    pub fn local_dofs(&self, u_global: &[f64]) -> [f64; NEDOF] {
        self.frame_and_local(u_global).1
    }

    /// Strain at one quadrature point, from local nodal displacements.
    fn strain_at(&self, q: usize, ul: &[f64; NEDOF]) -> [f64; 6] {
        let d = &self.dndx[q];
        // d u_i / d x_j
        let mut gu = [[0.0f64; 3]; 3];
        for a in 0..NNODE {
            for i in 0..3 {
                for j in 0..3 {
                    gu[i][j] += d[a * NDOF + i] * ul[a * NDOF + j];
                }
            }
        }
        [
            gu[0][0],
            gu[1][1],
            gu[2][2],
            gu[0][1] + gu[1][0],
            gu[1][2] + gu[2][1],
            gu[2][0] + gu[0][2],
        ]
    }

    /// `B` matrix at quadrature point `q`, 6 x 24, row-major, on local dofs.
    pub fn b_matrix(&self, q: usize) -> Vec<f64> {
        let d = &self.dndx[q];
        let mut b = vec![0.0f64; 6 * NEDOF];
        for a in 0..NNODE {
            let (dx, dy, dz) = (d[a * NDOF], d[a * NDOF + 1], d[a * NDOF + 2]);
            let c = a * NDOF;
            b[0 * NEDOF + c] = dx;
            b[1 * NEDOF + c + 1] = dy;
            b[2 * NEDOF + c + 2] = dz;
            b[3 * NEDOF + c] = dy;
            b[3 * NEDOF + c + 1] = dx;
            b[4 * NEDOF + c + 1] = dz;
            b[4 * NEDOF + c + 2] = dy;
            b[5 * NEDOF + c] = dz;
            b[5 * NEDOF + c + 2] = dx;
        }
        b
    }

    /// The four hourglass base vectors: an orthonormal basis of the nodal
    /// vectors orthogonal to the constant and linear fields.
    ///
    /// They are computed, not guessed. Eight nodes with the constant and three
    /// linear fields as constraints leave a four-dimensional space of nodal
    /// patterns that the centre point cannot see, and those four vectors **are**
    /// the hourglass modes. Deriving them this way makes three mistakes
    /// impossible:
    ///
    /// * Guessing `xi^2 - 1` gives a mode that is **identically zero at every
    ///   node**, because every node sits at `xi = +-1`. Three of the four modes
    ///   vanish, only one rank of stabilisation is added, and the element keeps
    ///   18 zero modes instead of 6.
    /// * Guessing an **odd** pattern such as `(-1, +1, -1, ...)` stabilises a
    ///   rigid **reflection**, which has zero strain. The element then reports
    ///   hourglass energy for a motion that is not a deformation.
    /// * Orthogonalising against the *natural* coordinates instead of the
    ///   *reference* coordinates leaves the stabilisation seeing a constant
    ///   strain on a distorted element, because `x` is not linear in `xi` there.
    ///   Measured `~1e-3` spurious hourglass energy for a constant uniaxial
    ///   strain on a 20%-distorted mesh before this was corrected.
    ///
    /// The constraints are therefore taken in reference coordinates, scaled by
    /// the element size so the Gram-Schmidt stays well conditioned.
    fn hourglass_modes(&self) -> [[f64; NNODE]; 4] {
        // Constraint rows in R^8: 1, x, y, z at the nodes.
        let scale = (self.volume / NNODE as f64).cbrt();
        let mut basis = [[0.0f64; NNODE]; 4];
        for a in 0..NNODE {
            basis[0][a] = 1.0;
            basis[1][a] = self.x_ref[a][0] / scale;
            basis[2][a] = self.x_ref[a][1] / scale;
            basis[3][a] = self.x_ref[a][2] / scale;
        }
        // Gram-Schmidt on the constraints.
        for i in 0..4 {
            for j in 0..i {
                let mut d = 0.0;
                for a in 0..NNODE {
                    d += basis[i][a] * basis[j][a];
                }
                for a in 0..NNODE {
                    basis[i][a] -= d * basis[j][a];
                }
            }
            let mut n = 0.0;
            for a in 0..NNODE {
                n += basis[i][a] * basis[i][a];
            }
            let n = n.sqrt();
            for a in 0..NNODE {
                basis[i][a] /= n;
            }
        }

        // Null space: project the coordinate directions off the constraints.
        let mut modes = [[0.0f64; NNODE]; 4];
        let mut found = 0;
        for start in 0..NNODE {
            if found == 4 {
                break;
            }
            let mut v = [0.0f64; NNODE];
            v[start] = 1.0;
            for _ in 0..2 {
                for c in basis.iter() {
                    let mut d = 0.0;
                    for a in 0..NNODE {
                        d += v[a] * c[a];
                    }
                    for a in 0..NNODE {
                        v[a] -= d * c[a];
                    }
                }
                for k in 0..found {
                    let mut d = 0.0;
                    for a in 0..NNODE {
                        d += v[a] * modes[k][a];
                    }
                    for a in 0..NNODE {
                        v[a] -= d * modes[k][a];
                    }
                }
            }
            let mut n = 0.0;
            for a in 0..NNODE {
                n += v[a] * v[a];
            }
            let n = n.sqrt();
            if n > 1e-8 {
                for a in 0..NNODE {
                    modes[found][a] = v[a] / n;
                }
                found += 1;
            }
        }
        assert_eq!(found, 4, "hex8 must have exactly 4 hourglass modes");
        modes
    }

    /// Hourglass stiffness coefficient.
    ///
    /// Flanagan–Belytschko write the hex8 stabilisation as
    /// `(lambda + 2 mu) V / 8` on the **raw** `+-1` hourglass vectors, which
    /// have `sum h_a^2 = 8`. The modes here are orthonormal (`sum h_a^2 = 1`),
    /// so the same physical stiffness needs the coefficient multiplied by 8:
    /// `(lambda + 2 mu) V`. Using the raw-mode coefficient on orthonormal modes
    /// makes the stabilisation 8x too soft — measured hourglass energy for a
    /// checkerboard of `6.7e-7 EV` against `1.15e-6 EV` from full integration,
    /// i.e. the reduced scheme was *softer* than the fully integrated one for
    /// the very mode the stabilisation exists to control.
    ///
    /// The modulus is the **shear** modulus, not the dilatational one. The four
    /// hourglass modes are deviatoric — their mean volumetric strain is zero —
    /// so the stiffness that resists them is `mu`. Scaling with
    /// `lambda + 2 mu` makes the stabilisation diverge as `nu -> 1/2`, and the
    /// element then locks in bending: measured tip deflection of a cantilever
    /// at `nu = 0.4999` was `0.052` of Euler–Bernoulli at `8x2x2`, and dropping
    /// the hourglass scale to `0.01` restored it to `0.841`. With the shear
    /// modulus the coefficient stays finite as `nu -> 1/2` and the reduced
    /// scheme no longer locks; the fully integrated scheme still does, which is
    /// the behaviour case F is meant to detect.
    ///
    /// `hourglass_scale` is the exposed knob; `1.0` is the FB default.
    fn hourglass_coefficient(&self) -> f64 {
        let mu = self.material.mu();
        self.material.hourglass_scale * mu * self.volume
    }

    /// Generalised hourglass displacements, `[mode][direction]`.
    fn hourglass_gamma(&self, ul: &[f64; NEDOF]) -> [[f64; 3]; 4] {
        let h = self.hourglass_modes();
        let mut gamma = [[0.0f64; 3]; 4];
        for (k, mode) in h.iter().enumerate() {
            for (dir, g) in gamma[k].iter_mut().enumerate() {
                let mut s = 0.0;
                for a in 0..NNODE {
                    s += mode[a] * ul[a * NDOF + dir];
                }
                *g = s;
            }
        }
        gamma
    }

    /// Internal force from local nodal displacements.
    fn force_local(&self, ul: &[f64; NEDOF]) -> [f64; NEDOF] {
        let c = self.material.c();
        let mut f = [0.0f64; NEDOF];
        for q in 0..self.dndx.len() {
            let eps = self.strain_at(q, ul);
            let mut sig = [0.0f64; 6];
            for i in 0..6 {
                for j in 0..6 {
                    sig[i] += c[i][j] * eps[j];
                }
            }
            let b = self.b_matrix(q);
            let w = self.weights[q];
            for i in 0..NEDOF {
                let mut s = 0.0;
                for k in 0..6 {
                    s += b[k * NEDOF + i] * sig[k];
                }
                f[i] += s * w;
            }
        }
        // Reduced scheme: add the hourglass force, which is the exact gradient
        // of the hourglass energy below.
        if self.integration == Integration::Reduced {
            let h = self.hourglass_modes();
            let gamma = self.hourglass_gamma(ul);
            let coef = self.hourglass_coefficient();
            for k in 0..4 {
                for dir in 0..3 {
                    let fq = coef * gamma[k][dir];
                    for a in 0..NNODE {
                        f[a * NDOF + dir] += fq * h[k][a];
                    }
                }
            }
        }
        f
    }

    /// Strain energy for global nodal displacements.
    pub fn energy(&self, u_global: &[f64]) -> f64 {
        let (_, ul) = self.frame_and_local(u_global);
        let c = self.material.c();
        let mut e = 0.0;
        for q in 0..self.dndx.len() {
            let eps = self.strain_at(q, &ul);
            let mut s = 0.0;
            for i in 0..6 {
                for j in 0..6 {
                    s += eps[i] * c[i][j] * eps[j];
                }
            }
            e += 0.5 * s * self.weights[q];
        }
        if self.integration == Integration::Reduced {
            let gamma = self.hourglass_gamma(&ul);
            let coef = self.hourglass_coefficient();
            for g in gamma.iter() {
                for v in g.iter() {
                    e += 0.5 * coef * v * v;
                }
            }
        }
        e
    }

    /// Internal force in global components.
    pub fn force(&self, u_global: &[f64]) -> [f64; NEDOF] {
        let (r, ul) = self.frame_and_local(u_global);
        let fl = self.force_local(&ul);
        // Back to global: f_global = R f_local.
        let mut out = [0.0f64; NEDOF];
        for a in 0..NNODE {
            for i in 0..3 {
                let mut s = 0.0;
                for k in 0..3 {
                    s += r[i][k] * fl[a * NDOF + k];
                }
                out[a * NDOF + i] = s;
            }
        }
        out
    }

    /// Stiffness in global components, by central differences on `force`.
    ///
    /// Only used by the verification patches; production assembly would call
    /// the analytic `B^T C B` instead. Differential stiffness is used because
    /// the corotational frame makes an analytic small-strain `K` wrong for any
    /// non-trivial rotation, and the patch tests ask for the tangent, not the
    /// reference-geometry stiffness.
    pub fn tangent(&self) -> Vec<f64> {
        self.tangent_at(&[0.0; NEDOF])
    }

    /// Tangent in global components at a given displacement (differential).
    pub fn tangent_at(&self, u: &[f64; NEDOF]) -> Vec<f64> {
        let mut k = vec![0.0; NEDOF * NEDOF];
        let delta = 1e-7 * self.volume.cbrt();
        for j in 0..NEDOF {
            let mut up = u.to_vec();
            up[j] += delta;
            let fp = self.force(&up);
            let mut um = u.to_vec();
            um[j] -= delta;
            let fm = self.force(&um);
            for i in 0..NEDOF {
                k[i * NEDOF + j] = (fp[i] - fm[i]) / (2.0 * delta);
            }
        }
        k
    }
}
