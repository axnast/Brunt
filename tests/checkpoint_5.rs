//! Stage 1 checkpoint 5, as tests: 8-node hexahedron, 3 dof per node.
//!
//! Limits are frozen in `docs/solid-patch-cases.md`, committed before any solid
//! code existed. Nothing here adjusts them. Two rows are expected to fail at the
//! frozen limits — case E's `<= 1e-3` at `16^3`, which is below the best error
//! any hex8 can reach, and the case F locking row as frozen, which passes
//! trivially because uniaxial strain is a constant-strain state and cannot see
//! locking. Both are pinned with their measured values so a change that makes
//! them pass, or makes them worse, is noticed. See `BENCHMARKS.md`.

use axn::hex8::Integration;
use axn::solid_checks::{
    case_a, case_b, case_b_rotation, case_c, case_d, case_f_uniaxial_strain,
    cantilever_tip_ratio, cantilever_tip_ratio_hg, projection_floor, solve_manufactured, NU,
};

const FULL: Integration = Integration::Full;
const REDUCED: Integration = Integration::Reduced;

// ---------------------------------------------------------------------------
// A. Rigid-body motion
// ---------------------------------------------------------------------------

#[test]
fn a_rigid_body_regular_and_distorted() {
    for integration in [FULL, REDUCED] {
        for distort in [0.0, 0.2] {
            let (e, f) = case_a(distort, integration);
            assert!(e <= 1e-12, "{integration:?} distort {distort}: energy {e:.2e}");
            assert!(f <= 1e-9, "{integration:?} distort {distort}: force {f:.2e}");
        }
    }
}

// ---------------------------------------------------------------------------
// B. Constant strain
// ---------------------------------------------------------------------------

fn b_cases() -> [(&'static str, [[f64; 3]; 3]); 4] {
    [
        ("uniaxial", [[1e-3, 0.0, 0.0], [0.0, -0.3e-3, 0.0], [0.0, 0.0, -0.3e-3]]),
        ("biaxial", [[1e-3, 0.0, 0.0], [0.0, 1e-3, 0.0], [0.0, 0.0, -0.6e-3]]),
        ("shear", [[0.0, 1e-3, 0.0], [1e-3, 0.0, 0.0], [0.0, 0.0, 0.0]]),
        (
            "triaxial",
            [[1e-3, 0.5e-3, -0.3e-3], [0.5e-3, -0.7e-3, 0.4e-3], [-0.3e-3, 0.4e-3, 0.8e-3]],
        ),
    ]
}

#[test]
fn b_constant_strain_regular() {
    for integration in [FULL, REDUCED] {
        for (name, f) in b_cases() {
            let (se, ste, ee) = case_b(0.0, integration, f);
            assert!(se <= 1e-10, "{integration:?} {name} regular: strain {se:.2e}");
            assert!(ste <= 1e-8, "{integration:?} {name} regular: stress {ste:.2e}");
            assert!(ee <= 1e-8, "{integration:?} {name} regular: energy {ee:.2e}");
        }
    }
}

#[test]
fn b_constant_strain_distorted() {
    for integration in [FULL, REDUCED] {
        for (name, f) in b_cases() {
            let (se, ste, ee) = case_b(0.2, integration, f);
            assert!(se <= 1e-10, "{integration:?} {name} distorted: strain {se:.2e}");
            assert!(ste <= 1e-8, "{integration:?} {name} distorted: stress {ste:.2e}");
            assert!(ee <= 1e-8, "{integration:?} {name} distorted: energy {ee:.2e}");
        }
    }
}

/// The frozen doc expected reduced integration to fail a constant strain on a
/// distorted mesh. With `dN/dx = J^{-T} dN/dxi` it does not: the centre-point
/// `B` reproduces a constant strain exactly on any element whose Jacobian is
/// evaluated correctly. Recorded here so the discrepancy between the frozen
/// prediction and the measurement is visible.
#[test]
fn b_reduced_distorted_passes_contrary_to_frozen_prediction() {
    let (se, _, _) = case_b(0.2, REDUCED, b_cases()[3].1);
    assert!(
        se < 1e-12,
        "reduced distorted triaxial strain error moved: {se:.2e}"
    );
}

/// The `O(g^2)` normal strain a corotational element sees when the applied field
/// contains a rotation. Not a frozen row: `sym(R^T F) - I` is exact, and the
/// difference from `sym(F)` is the finite-rotation term.
#[test]
fn b_rotation_is_documented_property() {
    for integration in [FULL, REDUCED] {
        for distort in [0.0, 0.2] {
            let (abs, rel) = case_b_rotation(distort, integration, 1e-3);
            assert!((abs - 1.5e-6).abs() < 1e-9, "distort {distort}: {abs:.3e}");
            assert!((rel - 7.5e-4).abs() < 1e-6, "distort {distort}: {rel:.3e}");
        }
    }
}

// ---------------------------------------------------------------------------
// C. Pure dilation
// ---------------------------------------------------------------------------

#[test]
fn c_dilation_regular_and_distorted() {
    for integration in [FULL, REDUCED] {
        for distort in [0.0, 0.2] {
            let (vol, dev, ee) = case_c(distort, integration, 1e-3);
            assert!(vol <= 1e-10, "{integration:?} distort {distort}: vol {vol:.2e}");
            assert!(dev <= 1e-10, "{integration:?} distort {distort}: dev {dev:.2e}");
            assert!(ee <= 1e-8, "{integration:?} distort {distort}: energy {ee:.2e}");
        }
    }
}

// ---------------------------------------------------------------------------
// D. Spurious modes
// ---------------------------------------------------------------------------

#[test]
fn d_zero_modes_free_meshes() {
    for integration in [FULL, REDUCED] {
        for n in [2usize, 3] {
            let (zero, _) = case_d(n, integration);
            assert_eq!(zero, 6, "{integration:?} free {n}^3 mesh: {zero} zero modes");
        }
    }
}

#[test]
fn d_hourglass_energy_positive_for_reduced() {
    let (_, e_hg) = case_d(2, REDUCED);
    assert!(e_hg > 0.0, "reduced scheme hourglass energy {e_hg:.3e} is not positive");
    // The checkerboard must be the mode the stabilisation exists to control, so
    // the energy is reported, not just its sign.
    assert!((e_hg - 5.385e-6).abs() < 2e-7, "hourglass energy moved: {e_hg:.3e}");
    // The full scheme has no hourglass term: the same pattern is ordinary strain.
    let (_, e_full) = case_d(2, FULL);
    assert!((e_full - 1.154e-6).abs() < 1e-7, "full checkerboard energy moved: {e_full:.3e}");
}

// ---------------------------------------------------------------------------
// E. Convergence, manufactured solution
// ---------------------------------------------------------------------------

#[test]
fn e_convergence_rate_in_window() {
    for integration in [FULL, REDUCED] {
        let e4 = solve_manufactured(4, integration, NU);
        let e8 = solve_manufactured(8, integration, NU);
        let e16 = solve_manufactured(16, integration, NU);
        let r48 = (e4 / e8).log2();
        let r816 = (e8 / e16).log2();
        let r416 = (e4 / e16).log2() / 2.0;
        assert!(r48 >= 1.9 && r48 <= 2.1, "{integration:?} rate 4->8 = {r48:.3}");
        assert!(r816 >= 1.9 && r816 <= 2.1, "{integration:?} rate 8->16 = {r816:.3}");
        assert!(r416 >= 1.9 && r416 <= 2.1, "{integration:?} order 4->16 = {r416:.3}");
    }
}

/// The frozen `<= 1e-3` at `16^3` is **below** the `L2`-best trilinear
/// approximation of the manufactured field, so no hex8 solution can pass it.
/// Pinned as a failure with the measured values and the floor, per
/// `BENCHMARKS.md`, "Case E's 16^3 limit is below the interpolation floor".
#[test]
fn e_16_cubed_limit_fails_as_documented() {
    let floor16 = projection_floor(16);
    assert!(
        (floor16 - 1.523e-3).abs() < 5e-6,
        "projection floor moved: {floor16:.4e}"
    );
    assert!(
        floor16 > 1e-3,
        "floor {floor16:.4e} is now below 1e-3; the frozen limit is reachable"
    );
    for integration in [FULL, REDUCED] {
        let e16 = solve_manufactured(16, integration, NU);
        assert!(
            e16 > 1e-3,
            "{integration:?} at 16^3 now passes ({e16:.4e}); update BENCHMARKS.md"
        );
        // The FE error sits between the L2 projection floor and the nodal
        // interpolant; a large move either way is a change in the element.
        assert!(
            e16 > floor16 && e16 < 5e-3,
            "{integration:?} at 16^3 = {e16:.4e} outside (floor {floor16:.4e}, 5e-3)"
        );
    }
    let e16_full = solve_manufactured(16, FULL, NU);
    assert!((e16_full - 3.667e-3).abs() < 2e-4, "full 16^3 error moved: {e16_full:.4e}");
    let e16_red = solve_manufactured(16, REDUCED, NU);
    assert!((e16_red - 4.010e-3).abs() < 2e-4, "reduced 16^3 error moved: {e16_red:.4e}");
}

// ---------------------------------------------------------------------------
// F. Near-incompressible
// ---------------------------------------------------------------------------

#[test]
fn f_uniaxial_strain_at_nu_0p4999() {
    for integration in [FULL, REDUCED] {
        let (err, ratio) = case_f_uniaxial_strain(4, integration, 0.4999, 1e-4);
        assert!(err <= 0.05, "{integration:?}: sigma_zz error {err:.3e}");
        assert!(ratio >= 0.8, "{integration:?}: locking ratio {ratio:.3}");
    }
}

/// The frozen case F uses uniaxial strain, which is a constant-strain state that
/// hex8 reproduces exactly at any `nu` — so it passes even for an element that
/// locks badly in bending. This pins the locking the frozen row cannot see.
#[test]
fn f_locking_probe_bending_is_not_locked_at_nu_0p4999() {
    // At nu = 0.3 the bending solution is close to Euler-Bernoulli.
    for integration in [FULL, REDUCED] {
        let r = cantilever_tip_ratio(0.3, integration, 8, 2, 2);
        assert!(r.abs() > 0.7, "{integration:?} nu 0.3 bending ratio {r:.3}");
    }
    // At nu = 0.4999 the fully integrated element locks: the tip deflection is
    // an order of magnitude below Euler-Bernoulli and is still falling with
    // refinement. Pinned so a future formulation that unlocks it is visible.
    let locked = cantilever_tip_ratio(0.4999, FULL, 8, 2, 2);
    assert!(
        locked.abs() < 0.15,
        "full integration bending at nu=0.4999 is no longer locked: {locked:.3}"
    );
    let locked_fine = cantilever_tip_ratio(0.4999, FULL, 16, 4, 4);
    assert!(
        locked_fine.abs() < 0.25,
        "full integration bending at nu=0.4999 is no longer locked: {locked_fine:.3}"
    );
}

/// The reduced scheme's locking at `nu -> 1/2` is caused by the hourglass
/// coefficient, not by the integration: the coefficient scales with
/// `lambda + 2 mu`, which diverges as `nu -> 1/2`, so the stabilisation itself
/// becomes stiff enough to lock the bending response.
///
/// This pins the mechanism, so if the coefficient is rebased on the shear
/// modulus (the proposed fix in `docs/solid-refreeze-proposal.md`) the sweep
/// changes and this test notices.
#[test]
fn f_reduced_locking_is_the_hourglass_coefficient() {
    // Softening the stabilisation unlocks the element at nu = 0.4999.
    let stiff = cantilever_tip_ratio_hg(0.4999, REDUCED, 8, 2, 2, 1.0);
    let soft = cantilever_tip_ratio_hg(0.4999, REDUCED, 8, 2, 2, 0.01);
    assert!(stiff.abs() < 0.1, "stiff hourglass is no longer locking: {stiff:.3}");
    assert!(soft.abs() > 0.7, "soft hourglass is still locking: {soft:.3}");
    assert!(
        (stiff.abs() - 0.052).abs() < 0.01,
        "hourglass scale 1.0 ratio moved: {stiff:.3}"
    );
    assert!(
        (soft.abs() - 0.841).abs() < 0.05,
        "hourglass scale 0.01 ratio moved: {soft:.3}"
    );
}
