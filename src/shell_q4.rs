//! 4-node Mindlin shell in 3D, 6 DOF per node, co-rotational.
//!
//! This is the element the shell patch tests actually target. It is a
//! conventional displacement Q4 with three ingredients that the patch tests
//! force:
//!
//! * **2 x 2 integration** for membrane and bending, so the membrane and
//!   bending patch tests are exact on distorted meshes (the single-point
//!   Belytschko–Tsay scheme is not — that is measured separately).
//! * **MITC4 assumed transverse shear**: the covariant shear strains are tied
//!   at the four mid-edge points and interpolated, which removes shear locking
//!   in the thin limit without reducing the membrane/bending integration.
//! * **A co-rotational local frame** built from the *current* nodal positions,
//!   so a finite rigid rotation produces zero strain energy. A small-strain
//!   element without this cannot pass the objectivity case, and the check is
//!   there to prove it.
//!
//! A drilling stiffness `1e-3 * G kappa t` on
//! `theta_z - 0.5 (dv/dx - du/dy)` removes the in-plane rotation zero mode. It
//! vanishes for a rigid rotation and does not touch membrane, bending or shear.
//!
//! Sign conventions, in the local frame `(x, y, z)` with `z` the normal:
//!
//! ```text
//! kappa_xx = d(theta_y)/dx,  kappa_yy = -d(theta_x)/dy,
//! kappa_xy = d(theta_y)/dy - d(theta_x)/dx
//! gamma_xz = dw/dx + theta_y,  gamma_yz = dw/dy - theta_x
//! ```
//!
//! These follow from the rotation of the normal: a rotation vector `theta`
//! moves a point at height `z` by `theta x (0, 0, z)`, giving
//! `u_x = z theta_y`, `u_y = -z theta_x`.

use crate::linalg3::{cross, dot, normalize, sub, V3};

/// Degrees of freedom per node.
pub const NDOF: usize = 6;
/// Nodes per element.
pub const NNODE: usize = 4;
/// Degrees of freedom per element.
pub const NEDOF: usize = NDOF * NNODE;

/// Isotropic elastic material for a shell.
#[derive(Clone, Copy, Debug)]
pub struct ShellMaterial {
    /// Young's modulus (Pa).
    pub e_mod: f64,
    /// Poisson ratio.
    pub nu: f64,
    /// Thickness (m).
    pub thickness: f64,
    /// Shear correction factor, `5/6` for a Mindlin plate.
    pub kappa: f64,
}

impl ShellMaterial {
    /// Plane-stress membrane constitutive matrix for
    /// `[eps_xx, eps_yy, gamma_xy]`, 3x3, row-major.
    pub fn c_membrane(&self) -> [[f64; 3]; 3] {
        let f = self.e_mod / (1.0 - self.nu * self.nu);
        [
            [f, f * self.nu, 0.0],
            [f * self.nu, f, 0.0],
            [0.0, 0.0, f * (1.0 - self.nu) * 0.5],
        ]
    }

    /// Bending rigidity `D = E t^3 / (12 (1 - nu^2))` (N m).
    pub fn bending_rigidity(&self) -> f64 {
        self.e_mod * self.thickness.powi(3) / (12.0 * (1.0 - self.nu * self.nu))
    }

    /// Bending constitutive matrix for `[kappa_xx, kappa_yy, kappa_xy]`,
    /// 3x3, row-major.
    pub fn c_bending(&self) -> [[f64; 3]; 3] {
        let d = self.bending_rigidity();
        [
            [d, d * self.nu, 0.0],
            [d * self.nu, d, 0.0],
            [0.0, 0.0, d * (1.0 - self.nu) * 0.5],
        ]
    }

    /// Transverse shear stiffness `G kappa t` (N/m).
    pub fn shear_stiffness(&self) -> f64 {
        let g = self.e_mod / (2.0 * (1.0 + self.nu));
        g * self.kappa * self.thickness
    }
}


const NODE_XI: [f64; 4] = [-1.0, 1.0, 1.0, -1.0];
const NODE_ETA: [f64; 4] = [-1.0, -1.0, 1.0, 1.0];

/// A 4-node Mindlin shell element with a co-rotational frame.
#[derive(Clone, Debug)]
pub struct ShellQ4 {
    /// Reference nodal positions.
    pub x_ref: [V3; NNODE],
    /// Material.
    pub material: ShellMaterial,
    /// Reference local frame (`e1`, `e2` in-plane, `e3` normal).
    pub frame_ref: [V3; 3],
    /// Reference in-plane local coordinates of the nodes.
    pub xy_ref: [[f64; 2]; NNODE],
    /// Reference area in the local plane (m^2).
    pub area: f64,
    /// Local elastic stiffness, 24 x 24, row-major, on the reference geometry.
    k_local: Vec<f64>,
}

impl ShellQ4 {
    /// Build the element from reference nodal coordinates (global, metres).
    pub fn new(x: [V3; NNODE], material: ShellMaterial) -> Self {
        let frame_ref = crate::linalg3::quad_frame(&x);
        let mut xy_ref = [[0.0f64; 2]; NNODE];
        let c = avg(&x);
        for i in 0..NNODE {
            let d = sub(x[i], c);
            xy_ref[i] = [dot(d, frame_ref[0]), dot(d, frame_ref[1])];
        }
        let area = area_of(&xy_ref);
        let k_local = build_k(&xy_ref, &material);
        Self {
            x_ref: x,
            material,
            frame_ref,
            xy_ref,
            area,
            k_local,
        }
    }

    /// Current co-rotational frame from the deformed geometry: the reference
    /// frame rotated by the polar rotation at the element centre.
    pub fn current_frame(&self, u_global: &[f64]) -> [V3; 3] {
        let r = self.frame_rotation(u_global);
        let mut out = [[0.0; 3]; 3];
        for i in 0..3 {
            for jj in 0..3 {
                for k in 0..3 {
                    out[i][jj] += r[i][k] * self.frame_ref[k][jj];
                }
            }
        }
        out
    }

    /// Best-fit rotation of the reference geometry onto the current geometry.
    ///
    /// The deformation gradient is built in **global axes** and completed to 3x3
    /// by its own normal column `c1 x c2`. Both details matter:
    ///
    /// * Building it in global axes is required for objectivity. Projecting the
    ///   deformed nodes onto the reference plane first — the obvious shortcut —
    ///   turns an out-of-plane rotation into an in-plane stretch, because the
    ///   component along the normal is discarded.
    /// * The normal column is required for a flat element, whose bare gradient
    ///   has rank 2 and would make the polar iteration singular.
    ///
    /// The completed `F` is exactly `I + eps` for a uniform symmetric strain
    /// (polar factor `I`, so no spurious rotation in the membrane patch test)
    /// and exactly `R` for a rigid rotation (polar factor `R`, so no spurious
    /// strain under a finite rotation).
    fn frame_rotation(&self, u_global: &[f64]) -> [[f64; 3]; 3] {
        let mut x_cur = [[0.0; 3]; NNODE];
        for i in 0..NNODE {
            for k in 0..3 {
                x_cur[i][k] = self.x_ref[i][k] + u_global[i * NDOF + k];
            }
        }
        let dn = dshape(0.0, 0.0);
        let (j, det) = jac(&self.xy_ref, 0.0, 0.0);

        let mut f = [[0.0f64; 3]; 3];
        for i in 0..NNODE {
            let gx = (j[1][1] * dn[i][0] - j[0][1] * dn[i][1]) / det;
            let gy = (-j[1][0] * dn[i][0] + j[0][0] * dn[i][1]) / det;
            // Reference shape-function gradient in global axes.
            let mut g = [0.0; 3];
            for k in 0..3 {
                g[k] = gx * self.frame_ref[0][k] + gy * self.frame_ref[1][k];
            }
            for a in 0..3 {
                for b in 0..3 {
                    f[a][b] += x_cur[i][a] * g[b];
                }
            }
        }
        let c1 = [f[0][0], f[1][0], f[2][0]];
        let c2 = [f[0][1], f[1][1], f[2][1]];
        let n = cross(c1, c2);
        for a in 0..3 {
            f[a][2] = n[a];
        }
        polar_rotation(&f)
    }

    /// Local dofs `[u, v, w, thx, thy, thz] x 4` in the co-rotational frame.
    ///
    /// Translational dofs are the current offsets minus the rotated reference
    /// offsets, both projected on the co-rotational frame. Nodal rotations are
    /// the nodal rotation vectors relative to the frame, by composing rotation
    /// matrices rather than subtracting rotation vectors. Both vanish
    /// identically for a rigid motion.
    pub fn local_dofs(&self, u_global: &[f64]) -> [f64; NEDOF] {
        let r = self.frame_rotation(u_global);
        let f_cur = self.current_frame(u_global);

        let mut x_cur = [[0.0; 3]; NNODE];
        for i in 0..NNODE {
            for k in 0..3 {
                x_cur[i][k] = self.x_ref[i][k] + u_global[i * NDOF + k];
            }
        }
        let c_ref = avg(&self.x_ref);
        let mut c_cur = [0.0; 3];
        for i in 0..NNODE {
            for k in 0..3 {
                c_cur[k] += 0.25 * x_cur[i][k];
            }
        }

        let mut out = [0.0; NEDOF];
        for i in 0..NNODE {
            let a = sub(self.x_ref[i], c_ref);
            let mut arot = [0.0; 3];
            for j in 0..3 {
                for k in 0..3 {
                    arot[j] += r[j][k] * a[k];
                }
            }
            let cur = sub(x_cur[i], c_cur);
            for k in 0..3 {
                out[i * NDOF + k] = dot(cur, f_cur[k]) - dot(arot, f_cur[k]);
            }
            // Nodal rotation relative to the co-rotational frame, by composing
            // rotation *matrices*. Subtracting rotation vectors (`Q^T tg - th_f`)
            // is only first-order correct and leaves an `O(kappa^3)` shear
            // residual: measured `gamma/kappa = 9.9e-8` on the regular 4x4 mesh
            // at `kappa = 1e-4`, which the `C_s L / D = 3.5e4` amplification
            // turns into `Q/(M/L) = 2.7e-3`.
            let tg = [
                u_global[i * NDOF + 3],
                u_global[i * NDOF + 4],
                u_global[i * NDOF + 5],
            ];
            let rn = rotation_matrix(tg);
            // Frame rotation `Q` (global components): `Q = f_cur * frame_ref^T`.
            let mut qq = [[0.0f64; 3]; 3];
            for a in 0..3 {
                for b in 0..3 {
                    for k in 0..3 {
                        qq[a][b] += f_cur[a][k] * self.frame_ref[b][k];
                    }
                }
            }
            // Relative rotation in global components: `Q^T R_node`.
            let mut rg = [[0.0f64; 3]; 3];
            for a in 0..3 {
                for b in 0..3 {
                    let mut s = 0.0;
                    for k in 0..3 {
                        s += qq[k][a] * rn[k][b];
                    }
                    rg[a][b] = s;
                }
            }
            // Express in the current local basis: `f_cur * rg * f_cur^T`.
            let mut rel = [[0.0f64; 3]; 3];
            for a in 0..3 {
                for b in 0..3 {
                    let mut s = 0.0;
                    for k in 0..3 {
                        for l in 0..3 {
                            s += f_cur[a][k] * rg[k][l] * f_cur[b][l];
                        }
                    }
                    rel[a][b] = s;
                }
            }
            let rl = rotation_vector(&rel);
            for k in 0..3 {
                out[i * NDOF + 3 + k] = rl[k];
            }
        }
        out
    }

    /// Strain energy of the element for a global nodal dof vector.
    pub fn energy(&self, u_global: &[f64]) -> f64 {
        let ul = self.local_dofs(u_global);
        let mut e = 0.0;
        for i in 0..NEDOF {
            let mut s = 0.0;
            for j in 0..NEDOF {
                s += self.k_local[i * NEDOF + j] * ul[j];
            }
            e += ul[i] * s;
        }
        0.5 * e
    }

    /// Internal force `f = K u` in global dofs.
    pub fn force(&self, u_global: &[f64]) -> [f64; NEDOF] {
        let ul = self.local_dofs(u_global);
        let mut fl = [0.0; NEDOF];
        for i in 0..NEDOF {
            for j in 0..NEDOF {
                fl[i] += self.k_local[i * NEDOF + j] * ul[j];
            }
        }
        // Rotate the local force back to global dofs: the frame at the centre,
        // and the same rotation for the rotational components.
        let r = self.frame_rotation(u_global);
        let f_cur = self.current_frame(u_global);
        let mut q = [[0.0f64; 3]; 3];
        for a in 0..3 {
            for b in 0..3 {
                for k in 0..3 {
                    q[a][b] += f_cur[a][k] * self.frame_ref[b][k];
                }
            }
        }
        let mut out = [0.0; NEDOF];
        for i in 0..NNODE {
            for a in 0..3 {
                let mut s = 0.0;
                for b in 0..3 {
                    s += q[b][a] * fl[i * NDOF + b];
                }
                out[i * NDOF + a] = s;
                let mut s2 = 0.0;
                for b in 0..3 {
                    s2 += q[b][a] * fl[i * NDOF + 3 + b];
                }
                out[i * NDOF + 3 + a] = s2;
            }
        }
        let _ = r;
        out
    }

    /// Membrane strain-displacement matrix at `(xi, eta)`, 24 x 3.
    pub fn b_membrane(&self, xi: f64, eta: f64) -> Vec<f64> {
        b_membrane_at(&self.xy_ref, xi, eta)
    }

    /// Bending strain-displacement matrix at `(xi, eta)`, 24 x 3.
    pub fn b_bending(&self, xi: f64, eta: f64) -> Vec<f64> {
        b_bending_at(&self.xy_ref, xi, eta)
    }

    /// MITC4 transverse shear strain-displacement matrix at `(xi, eta)`, 24 x 2.
    pub fn b_shear(&self, xi: f64, eta: f64) -> Vec<f64> {
        b_shear_mitc4(&self.xy_ref, xi, eta)
    }

    /// Local stiffness, 24 x 24 row-major.
    pub fn k_local(&self) -> &[f64] {
        &self.k_local
    }

    /// Local stiffness rotated to global dofs, 24 x 24 row-major.
    pub fn k_global(&self) -> Vec<f64> {
        // Q maps global components to reference-local components.
        let mut q = [[0.0f64; 3]; 3];
        for a in 0..3 {
            for b in 0..3 {
                q[a][b] = self.frame_ref[a][b];
            }
        }
        // Transformation T on the 24 dofs: block diagonal, each block Q.
        let mut t = vec![0.0; NEDOF * NEDOF];
        for i in 0..NNODE {
            for a in 0..3 {
                for b in 0..3 {
                    t[(i * NDOF + a) * NEDOF + (i * NDOF + b)] = q[a][b];
                    t[(i * NDOF + 3 + a) * NEDOF + (i * NDOF + 3 + b)] = q[a][b];
                }
            }
        }
        // K_global = T^T K_local T.
        let mut tmp = vec![0.0; NEDOF * NEDOF];
        for i in 0..NEDOF {
            for j in 0..NEDOF {
                let mut s = 0.0;
                for k in 0..NEDOF {
                    s += self.k_local[i * NEDOF + k] * t[k * NEDOF + j];
                }
                tmp[i * NEDOF + j] = s;
            }
        }
        let mut out = vec![0.0; NEDOF * NEDOF];
        for i in 0..NEDOF {
            for j in 0..NEDOF {
                let mut s = 0.0;
                for k in 0..NEDOF {
                    s += t[k * NEDOF + i] * tmp[k * NEDOF + j];
                }
                out[i * NEDOF + j] = s;
            }
        }
        out
    }
}

fn avg(x: &[V3; NNODE]) -> V3 {
    let mut c = [0.0; 3];
    for p in x {
        for k in 0..3 {
            c[k] += 0.25 * p[k];
        }
    }
    c
}

fn area_of(xy: &[[f64; 2]; NNODE]) -> f64 {
    let mut a = 0.0;
    for i in 0..NNODE {
        let j = (i + 1) % NNODE;
        a += xy[i][0] * xy[j][1] - xy[j][0] * xy[i][1];
    }
    0.5 * a.abs()
}

fn shape(xi: f64, eta: f64) -> [f64; NNODE] {
    [
        0.25 * (1.0 - xi) * (1.0 - eta),
        0.25 * (1.0 + xi) * (1.0 - eta),
        0.25 * (1.0 + xi) * (1.0 + eta),
        0.25 * (1.0 - xi) * (1.0 + eta),
    ]
}

fn dshape(xi: f64, eta: f64) -> [[f64; 2]; NNODE] {
    [
        [-0.25 * (1.0 - eta), -0.25 * (1.0 - xi)],
        [0.25 * (1.0 - eta), -0.25 * (1.0 + xi)],
        [0.25 * (1.0 + eta), 0.25 * (1.0 + xi)],
        [-0.25 * (1.0 + eta), 0.25 * (1.0 - xi)],
    ]
}

/// Jacobian `[[dx/dxi, dy/dxi], [dx/deta, dy/deta]]` and its determinant.
fn jac(xy: &[[f64; 2]; NNODE], xi: f64, eta: f64) -> ([[f64; 2]; 2], f64) {
    let dn = dshape(xi, eta);
    let mut j = [[0.0f64; 2]; 2];
    for a in 0..NNODE {
        j[0][0] += dn[a][0] * xy[a][0];
        j[0][1] += dn[a][0] * xy[a][1];
        j[1][0] += dn[a][1] * xy[a][0];
        j[1][1] += dn[a][1] * xy[a][1];
    }
    let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
    (j, det)
}

/// Covariant shear `gamma_xi = dw/dxi + theta_y dx/dxi - theta_x dy/dxi`
/// at the tying point `(xi = 0, eta = eta_m)`, as a row over the 24 dofs.
fn cov_xi_row(xy: &[[f64; 2]; NNODE], eta_m: f64) -> [f64; NEDOF] {
    let mut row = [0.0; NEDOF];
    let mut dxdxi = 0.0;
    let mut dydxi = 0.0;
    for j in 0..NNODE {
        let d = 0.25 * NODE_XI[j] * (1.0 + NODE_ETA[j] * eta_m);
        dxdxi += d * xy[j][0];
        dydxi += d * xy[j][1];
    }
    for i in 0..NNODE {
        let n = 0.25 * (1.0 + NODE_ETA[i] * eta_m);
        let d = 0.25 * NODE_XI[i] * (1.0 + NODE_ETA[i] * eta_m);
        row[i * NDOF + 2] += d; // w
        row[i * NDOF + 4] += n * dxdxi; // theta_y
        row[i * NDOF + 3] += -n * dydxi; // theta_x
    }
    row
}

/// Covariant shear `gamma_eta = dw/deta + theta_y dx/deta - theta_x dy/deta`
/// at the tying point `(xi = xi_m, eta = 0)`.
fn cov_eta_row(xy: &[[f64; 2]; NNODE], xi_m: f64) -> [f64; NEDOF] {
    let mut row = [0.0; NEDOF];
    let mut dxdeta = 0.0;
    let mut dydeta = 0.0;
    for j in 0..NNODE {
        let d = 0.25 * NODE_ETA[j] * (1.0 + NODE_XI[j] * xi_m);
        dxdeta += d * xy[j][0];
        dydeta += d * xy[j][1];
    }
    for i in 0..NNODE {
        let n = 0.25 * (1.0 + NODE_XI[i] * xi_m);
        let d = 0.25 * NODE_ETA[i] * (1.0 + NODE_XI[i] * xi_m);
        row[i * NDOF + 2] += d;
        row[i * NDOF + 4] += n * dxdeta;
        row[i * NDOF + 3] += -n * dydeta;
    }
    row
}

/// MITC4 shear B-matrix at `(xi, eta)`, 24 x 2, `[gamma_xz, gamma_yz]`.
fn b_shear_mitc4(xy: &[[f64; 2]; NNODE], xi: f64, eta: f64) -> Vec<f64> {
    let r_xi_m = cov_xi_row(xy, -1.0);
    let r_xi_p = cov_xi_row(xy, 1.0);
    let r_eta_m = cov_eta_row(xy, -1.0);
    let r_eta_p = cov_eta_row(xy, 1.0);
    let (j, det) = jac(xy, xi, eta);
    let mut b = vec![0.0; NEDOF * 2];
    for i in 0..NEDOF {
        let g_xi = 0.5 * (1.0 - eta) * r_xi_m[i] + 0.5 * (1.0 + eta) * r_xi_p[i];
        let g_eta = 0.5 * (1.0 - xi) * r_eta_m[i] + 0.5 * (1.0 + xi) * r_eta_p[i];
        // [gamma_xz; gamma_yz] = J^{-T} [gamma_xi; gamma_eta]
        b[i * 2 + 0] = (j[1][1] * g_xi - j[1][0] * g_eta) / det;
        b[i * 2 + 1] = (-j[0][1] * g_xi + j[0][0] * g_eta) / det;
    }
    b
}

fn b_membrane_at(xy: &[[f64; 2]; NNODE], xi: f64, eta: f64) -> Vec<f64> {
    let dn = dshape(xi, eta);
    let (j, det) = jac(xy, xi, eta);
    let mut b = vec![0.0; NEDOF * 3];
    for a in 0..NNODE {
        let dx = (j[1][1] * dn[a][0] - j[0][1] * dn[a][1]) / det;
        let dy = (-j[1][0] * dn[a][0] + j[0][0] * dn[a][1]) / det;
        let c = a * NDOF;
        b[c * 3 + 0] = dx;
        b[(c + 1) * 3 + 1] = dy;
        b[c * 3 + 2] = dy;
        b[(c + 1) * 3 + 2] = dx;
    }
    b
}

fn b_bending_at(xy: &[[f64; 2]; NNODE], xi: f64, eta: f64) -> Vec<f64> {
    let dn = dshape(xi, eta);
    let (j, det) = jac(xy, xi, eta);
    let mut b = vec![0.0; NEDOF * 3];
    for a in 0..NNODE {
        let dx = (j[1][1] * dn[a][0] - j[0][1] * dn[a][1]) / det;
        let dy = (-j[1][0] * dn[a][0] + j[0][0] * dn[a][1]) / det;
        let c = a * NDOF;
        // kappa_xx = d(thy)/dx
        b[(c + 4) * 3 + 0] = dx;
        // kappa_yy = -d(thx)/dy
        b[(c + 3) * 3 + 1] = -dy;
        // kappa_xy = d(thy)/dy - d(thx)/dx
        b[(c + 4) * 3 + 2] = dy;
        b[(c + 3) * 3 + 2] = -dx;
    }
    b
}

fn build_k(xy: &[[f64; 2]; NNODE], mat: &ShellMaterial) -> Vec<f64> {
    let mut k = vec![0.0; NEDOF * NEDOF];
    let d_m = mat.c_membrane();
    let d_b = mat.c_bending();
    let t = mat.thickness;
    let g = mat.e_mod / (2.0 * (1.0 + mat.nu));
    let cs = g * mat.kappa * t;
    let drill = 1e-3 * cs;

    let mut d6 = [0.0; 36];
    for i in 0..3 {
        for j in 0..3 {
            d6[i * 6 + j] = d_m[i][j] * t;
            d6[(i + 3) * 6 + (j + 3)] = d_b[i][j];
        }
    }

    let gp = [-1.0 / 3f64.sqrt(), 1.0 / 3f64.sqrt()];
    for &xi in &gp {
        for &eta in &gp {
            let (_, det) = jac(xy, xi, eta);
            let bm = b_membrane_at(xy, xi, eta);
            let bb = b_bending_at(xy, xi, eta);
            let mut b6 = vec![0.0; NEDOF * 6];
            for i in 0..NEDOF {
                for j in 0..3 {
                    b6[i * 6 + j] = bm[i * 3 + j];
                    b6[i * 6 + 3 + j] = bb[i * 3 + j];
                }
            }
            crate::linalg3::bt_d_b(&b6, &d6, det, &mut k);

            let bs = b_shear_mitc4(xy, xi, eta);
            for i in 0..NEDOF {
                for j in 0..NEDOF {
                    k[i * NEDOF + j] += cs * det
                        * (bs[i * 2] * bs[j * 2] + bs[i * 2 + 1] * bs[j * 2 + 1]);
                }
            }

            // Drilling: `theta_z - 0.5 (dv/dx - du/dy)`, one point per node.
            //
            // A single-point version at the element centre has rank 1 and leaves
            // 3 spurious zero-energy drilling modes per element (measured: 9 zero
            // modes for a single element instead of 6). Penalising at each node
            // gives a full-rank 4x4 constraint that still vanishes for a rigid
            // in-plane rotation and does not touch membrane, bending or shear.
            let _ = (xi, eta);
        }
    }
    // Nodal drilling penalty, evaluated at the four corners.
    let corners = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    for &(cx, cy) in &corners {
        let dn = dshape(cx, cy);
        let (j, det) = jac(xy, cx, cy);
        let w = det * 4.0 / 4.0; // corner weight of the 2x2 Gauss rule
        let mut bd = [0.0; NEDOF];
        for a in 0..NNODE {
            let dx = (j[1][1] * dn[a][0] - j[0][1] * dn[a][1]) / det;
            let dy = (-j[1][0] * dn[a][0] + j[0][0] * dn[a][1]) / det;
            bd[a * NDOF + 0] = 0.5 * dy;
            bd[a * NDOF + 1] = -0.5 * dx;
            bd[a * NDOF + 5] = shape(cx, cy)[a];
        }
        for i in 0..NEDOF {
            for j2 in 0..NEDOF {
                k[i * NEDOF + j2] += drill * w * bd[i] * bd[j2];
            }
        }
    }
    k
}

/// Rotation matrix of a rotation vector (Rodrigues).
fn rotation_matrix(t: V3) -> [[f64; 3]; 3] {
    let phi = (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt();
    if phi < 1e-14 {
        return [[1.0, -t[2], t[1]], [t[2], 1.0, -t[0]], [-t[1], t[0], 1.0]];
    }
    let (s, c) = phi.sin_cos();
    let k = 1.0 - c;
    let a = [t[0] / phi, t[1] / phi, t[2] / phi];
    let (x, y, z) = (a[0], a[1], a[2]);
    let (xs, ys, zs) = (x * s, y * s, z * s);
    let (xy, yz, zx) = (x * y * k, y * z * k, z * x * k);
    [
        [c + x * x * k, xy - zs, zx + ys],
        [xy + zs, c + y * y * k, yz - xs],
        [zx - ys, yz + xs, c + z * z * k],
    ]
}

/// Rotation vector of a rotation matrix.
fn rotation_vector(q: &[[f64; 3]; 3]) -> V3 {
    let tr = q[0][0] + q[1][1] + q[2][2];
    let c = ((tr - 1.0) * 0.5).clamp(-1.0, 1.0);
    let v = [q[2][1] - q[1][2], q[0][2] - q[2][0], q[1][0] - q[0][1]];
    let s = 0.5 * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    // `atan2(s, c)` is accurate at both ends. `acos(c)` is not: near identity
    // `c` rounds to just below 1, giving `phi ~ 1e-8` and sending the
    // near-pi branch into play for a rotation that is actually zero.
    let phi = s.atan2(c);
    if phi < 1e-8 {
        [0.5 * v[0], 0.5 * v[1], 0.5 * v[2]]
    } else if phi > std::f64::consts::PI - 1e-6 {
        // Near pi: recover the axis from the diagonal.
        let mut axis = [0.0; 3];
        let mut best = 0;
        for i in 1..3 {
            if q[i][i] > q[best][best] {
                best = i;
            }
        }
        let denom = (1.0 + q[best][best]).max(1e-300).sqrt();
        axis[best] = denom;
        for i in 0..3 {
            if i != best {
                axis[i] = (q[i][best] + q[best][i]) / (2.0 * denom);
            }
        }
        let n = normalize(axis).unwrap_or([1.0, 0.0, 0.0]);
        [phi * n[0], phi * n[1], phi * n[2]]
    } else {
        let f = phi / (2.0 * s);
        [f * v[0], f * v[1], f * v[2]]
    }
}

/// Inverse of a 3x3 matrix, by cofactors.
fn inv3(a: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let det = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    let mut inv = [[0.0f64; 3]; 3];
    inv[0][0] = (a[1][1] * a[2][2] - a[1][2] * a[2][1]) / det;
    inv[0][1] = (a[0][2] * a[2][1] - a[0][1] * a[2][2]) / det;
    inv[0][2] = (a[0][1] * a[1][2] - a[0][2] * a[1][1]) / det;
    inv[1][0] = (a[1][2] * a[2][0] - a[1][0] * a[2][2]) / det;
    inv[1][1] = (a[0][0] * a[2][2] - a[0][2] * a[2][0]) / det;
    inv[1][2] = (a[0][2] * a[1][0] - a[0][0] * a[1][2]) / det;
    inv[2][0] = (a[1][0] * a[2][1] - a[1][1] * a[2][0]) / det;
    inv[2][1] = (a[0][1] * a[2][0] - a[0][0] * a[2][1]) / det;
    inv[2][2] = (a[0][0] * a[1][1] - a[0][1] * a[1][0]) / det;
    inv
}

/// Polar decomposition `F = R U` by the Higham iteration, returning `R`.
///
/// Starting from `R0 = F`, iterate `R_{n+1} = (R_n + R_n^{-T}) / 2`. For a
/// well-conditioned `F` this converges quadratically to the orthogonal polar
/// factor, and it is exact to machine precision in a handful of steps. It is
/// also exact for the case that matters here: if `F` is symmetric positive
/// definite (a uniform pure strain), then `R = I` by construction, so the
/// membrane patch test is exact rather than `O(eps^2)`. A nodal best-fit
/// rotation does **not** have that property, and that difference was visible
/// in the distorted-mesh membrane check at `7e-7`.
fn polar_rotation(f: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut r = *f;
    for _ in 0..30 {
        let inv = inv3(&r);
        // R^{-T}
        let mut rit = [[0.0f64; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                rit[i][j] = inv[j][i];
            }
        }
        let mut next = [[0.0f64; 3]; 3];
        let mut delta: f64 = 0.0;
        for i in 0..3 {
            for j in 0..3 {
                next[i][j] = 0.5 * (r[i][j] + rit[i][j]);
                delta = delta.max((next[i][j] - r[i][j]).abs());
            }
        }
        r = next;
        if delta < 1e-16 {
            break;
        }
    }
    r
}

