//! Solid patch tests, cases A-D: rigid-body motion, constant strain, pure
//! dilation, spurious modes. Cases E (convergence) and F (near-incompressible)
//! are in `case5_solid_convergence.rs`.
//!
//! Cases and limits are frozen in `docs/solid-patch-cases.md`. The checks live
//! in `axn::solid_checks` so the tests and this driver run the same code.

use axn::hex8::Integration;
use axn::solid_checks::{case_a, case_b, case_b_rotation, case_c, case_d, E, NU};

fn main() {
    println!("Case 5 — solid patch tests, hex8, E = {E:.3e}, nu = {NU}");
    println!("  (limits frozen in docs/solid-patch-cases.md)");
    println!();

    for (label, integration) in [
        ("F, full 2x2x2", Integration::Full),
        ("R, reduced 1-point + hourglass", Integration::Reduced),
    ] {
        println!("=== {label} ===");
        for (mesh_name, distort) in [("regular", 0.0), ("distorted", 0.2)] {
            let (e, f) = case_a(distort, integration);
            let ok = e <= 1e-12 && f <= 1e-9;
            println!(
                "  A rigid body, {mesh_name:9}  energy {e:.2e}  force {f:.2e}  {}",
                if ok { "PASS" } else { "FAIL" }
            );
        }
        for (mesh_name, distort) in [("regular", 0.0), ("distorted", 0.2)] {
            // A constant *strain* field has a symmetric displacement gradient:
            // `u = eps x` with `eps = eps^T`. The frozen case says "constant
            // strain", so the shear and triaxial entries are symmetric tensors.
            // A non-symmetric `F` contains a rotation, and a corotational
            // element legitimately removes it — see `case_b_rotation`.
            let cases: [(&str, [[f64; 3]; 3]); 4] = [
                ("uniaxial", [[1e-3, 0.0, 0.0], [0.0, -0.3e-3, 0.0], [0.0, 0.0, -0.3e-3]]),
                ("biaxial", [[1e-3, 0.0, 0.0], [0.0, 1e-3, 0.0], [0.0, 0.0, -0.6e-3]]),
                ("shear", [[0.0, 1e-3, 0.0], [1e-3, 0.0, 0.0], [0.0, 0.0, 0.0]]),
                (
                    "triaxial",
                    [[1e-3, 0.5e-3, -0.3e-3], [0.5e-3, -0.7e-3, 0.4e-3], [-0.3e-3, 0.4e-3, 0.8e-3]],
                ),
            ];
            for (name, f) in cases {
                let (se, ste, ee) = case_b(distort, integration, f);
                let ok = se <= 1e-10 && ste <= 1e-8 && ee <= 1e-8;
                println!(
                    "  B {name:8} {mesh_name:9}  strain {se:.2e}  stress {ste:.2e}  energy {ee:.2e}  {}",
                    if ok { "PASS" } else { "FAIL" }
                );
            }
        }
        for (mesh_name, distort) in [("regular", 0.0), ("distorted", 0.2)] {
            let (abs, rel) = case_b_rotation(distort, integration, 1e-3);
            println!(
                "  B+rotation {mesh_name:9}  |sym(R^T F) - sym(F)| = {abs:.2e}  ({rel:.2e} of shear)"
            );
        }
        for (mesh_name, distort) in [("regular", 0.0), ("distorted", 0.2)] {
            let (vol, dev, ee) = case_c(distort, integration, 1e-3);
            let ok = vol <= 1e-10 && dev <= 1e-10 && ee <= 1e-8;
            println!(
                "  C dilation {mesh_name:9}  vol {vol:.2e}  dev {dev:.2e}  energy {ee:.2e}  {}",
                if ok { "PASS" } else { "FAIL" }
            );
        }
        for n in [2usize, 3] {
            let (zero, e_hg) = case_d(n, integration);
            let hg_ok = integration == Integration::Full || e_hg > 0.0;
            println!(
                "  D free {n}^3 mesh  zero modes {zero}  (want 6)  hourglass energy {e_hg:.3e}  {}",
                if zero == 6 && hg_ok { "PASS" } else { "FAIL" }
            );
        }
        println!();
    }
}
