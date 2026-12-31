//! Solid patch tests, cases E and F: convergence on a manufactured solution,
//! and near-incompressible response.
//!
//! Cases and limits are frozen in `docs/solid-patch-cases.md`. The solvers live
//! in `axn::solid_checks` so the tests and this driver run the same code.

use axn::hex8::Integration;
use axn::solid_checks::{
    cantilever_tip_ratio, case_f_uniaxial_strain, projection_floor, solve_manufactured, NU,
};

fn main() {
    println!("Case 5 — solid patch tests E, F");
    println!("  (limits frozen in docs/solid-patch-cases.md)");
    println!();

    println!("E. Convergence, manufactured solution");
    for (label, integration) in [
        ("F, full 2x2x2", Integration::Full),
        ("R, reduced 1-point + hourglass", Integration::Reduced),
    ] {
        println!("  {label}");
        let mut prev: Option<(usize, f64)> = None;
        for n in [4usize, 8, 16] {
            let err = solve_manufactured(n, integration, NU);
            let rate = match prev {
                Some((n0, e0)) => (e0 / err).log2() / (n as f64 / n0 as f64).log2(),
                None => f64::NAN,
            };
            println!("    n {n:>3}  L2 rel err {err:.4e}  rate {rate:.3}");
            prev = Some((n, err));
        }
        let e4 = solve_manufactured(4, integration, NU);
        let e16 = solve_manufactured(16, integration, NU);
        let rate = (e4 / e16).log2() / 2.0;
        let ok = rate >= 1.9 && rate <= 2.1 && e16 <= 1e-3;
        println!(
            "    order 4 -> 16 = {rate:.3} (limit 1.9-2.1), err at 16^3 = {e16:.3e} (limit 1e-3)  {}",
            if ok { "PASS" } else { "FAIL" }
        );
    }
    // The floor: the L2-best trilinear approximation of the same field, which no
    // hex8 solution can beat. Reported so the 16^3 limit can be judged.
    let floor16 = projection_floor(16);
    println!(
        "  best possible hex8 L2 error at 16^3 (L2 projection floor) = {floor16:.3e}"
    );
    println!(
        "  -> the frozen 1e-3 limit at 16^3 is {} the floor: {}",
        if 1e-3 < floor16 { "below" } else { "above" },
        if 1e-3 < floor16 {
            "unreachable by any hex8, see BENCHMARKS.md"
        } else {
            "reachable"
        }
    );
    println!();

    println!("F. Near-incompressible, nu = 0.4999, uniaxial strain (as frozen)");
    for (label, integration) in [
        ("F, full 2x2x2", Integration::Full),
        ("R, reduced 1-point + hourglass", Integration::Reduced),
    ] {
        let (err, ratio) = case_f_uniaxial_strain(4, integration, 0.4999, 1e-4);
        let ok = err <= 0.05 && ratio >= 0.8;
        println!(
            "  {label:32} n 4  sigma_zz err {:.2}%  ratio {ratio:.3}  {}",
            err * 100.0,
            if ok { "PASS" } else { "FAIL" }
        );
    }
    println!();
    println!("F, locking probe the frozen row cannot see: cantilever tip deflection");
    println!("  (ratio to Euler-Bernoulli; an unlocked element approaches 1)");
    for (label, integration) in [
        ("F, full 2x2x2", Integration::Full),
        ("R, reduced 1-point + hourglass", Integration::Reduced),
    ] {
        for nu in [0.3, 0.4999] {
            let r8 = cantilever_tip_ratio(nu, integration, 8, 2, 2);
            let r16 = cantilever_tip_ratio(nu, integration, 16, 4, 4);
            println!(
                "  {label:32} nu {nu:<7}  8x2x2 {r8:+.3}  16x4x4 {r16:+.3}"
            );
        }
    }
}
