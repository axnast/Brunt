# BRUNT

An open-source crash and impact simulation core. Rust, explicit, CPU-first with
GPU-ready data layout. Apache-2.0.

This repository is at **Stage 0/1**: the scoreboard exists, and four
verification checkpoints have been attempted. Checkpoints 1–3 pass; checkpoint 4
(shell patch tests) passes four of its five case groups and **fails one
sub-check**, reported in `BENCHMARKS.md`. Its bending-convergence row passes its
frozen limits but the pass is not second-order convergence, and that is recorded
next to it. Nothing here is validated against a physical test yet, and nothing
here is fit for safety certification.

## Status

| Stage | State |
| --- | --- |
| 0. Scoreboard | Started — [`BENCHMARKS.md`](BENCHMARKS.md) |
| 1. Core solver | Checkpoints 1 (1D elastic bar), 2 (rigid-wall impact) and 3 (elastic–plastic bar) pass; checkpoint 4 (shell patch) passes A, B, D, E and the curvature rows of C, fails C's transverse-shear row; bending convergence passes its limits, qualified |
| 2. GPU engine | Not started |
| 3–8 | Not started |

## Run the checkpoints

```sh
cargo run --release --bin case1_bar       # 1D elastic bar, frozen rows
cargo run --release --bin case1_long_run  # 100 mode periods
cargo run --release --bin case2_wall      # rigid-wall impact, penalty contact
cargo run --release --bin case3_plastic_bar  # elastic-plastic bar
cargo run --release --bin case4_shell_patch  # shell patch tests (3D, 6 dof/node)
cargo run --release --bin case4_plate_bending  # simply supported plate, convergence
cargo test --release                      # all limits, as tests
```

Output on this machine (Ryzen 5 5500U, Windows, `rustc 1.99.0`):

```
case1_bar
   nel     h (mm)      rms err     norm err      E trend
    50    20.0000    1.7169e-8    2.4281e-4     6.928e-6
   100    10.0000    4.2872e-9    6.0630e-5     1.615e-6
   200     5.0000    1.0712e-9    1.5149e-5     3.894e-7
   400     2.5000    2.6771e-10    3.7861e-6     9.555e-8
order: 2.002, 2.001, 2.000

case1_long_run (100 mode periods, t = 400L/c)
  max |E - E0| / E0 = 1.542e-5   (limit 1.0e-4)
  period-max mismatch = 2.214e-10   (limit 1.0e-2)

case2_wall (nel = 400, k_pen = EA/h)
  mean force over middle 80%: 1359.41 N  (-0.041% vs exact)
  contact duration: 199.279 us  (+0.375% vs exact)
  rebound velocity: 0.996992 m/s  (-0.301% vs exact)
  force ringing: 1171.2 N to 1548.6 N over contact; std/mean = 0.0980

case4_shell_patch (4x4 mesh, 20% distortion, warp 0.1t)
  A rigid-body motions      PASS   energy 4.9e-48..2.7e-32, force 3.1e-16..2.0e-15
  B constant membrane       PASS   strain 6.96e-16 regular, 4.63e-16 distorted
  C bending and twist       FAIL   curvatures pass (4.1e-16 / 5.0e-9 / 4.0e-6)
                                   shear Q/(|M|/L) = 2.7e-3, 2.8e-3, 8.9e0 (limit 1e-6)
  D hourglass / zero modes  PASS   energy 0.427 EV, 6 zero modes
  E finite rotation to pi/2 PASS   energy 3.1e-32..1.1e-31, force 1.3e-15..4.4e-15

case4_plate_bending (simply supported, L/t = 100, q = 1 kN/m^2)
   n      centre w (m)   signed err        F convergence against frozen limits
   4     6.33324262e-4     -2.2557%          err at 16x16 = 0.021%   (limit 3%)
   8     6.45086489e-4     -0.4404%          rate 4 -> 16  = 3.381    (limit 1.8)
  12     6.47196140e-4     -0.1148%          -> PASS
  16     6.48074418e-4     +0.0208%        but the error changes sign at 16, and
  20     6.48599730e-4     +0.1019%        |error| rises again to 0.251% at 32
  24     6.48983091e-4     +0.1610%
  32     6.49566300e-4     +0.2510%
```

Case 4's failing row is diagnosed in `BENCHMARKS.md`: the element's shear
operator is exactly zero for a shear-free field in its own frame, and the
residual is an `O(kappa^3)` term from reading a globally-defined bending field
through a bent co-rotational frame, amplified by `C_s L / D = 3.5e4`. The frozen
limit is left unchanged.

The bending-convergence row passes its limits, but not by converging: the signed
error crosses zero at 16×16, so the 3% limit is met by being near a
superconvergence point and the rate of 3.38 is the rate of a zero crossing. The
thickness sweep at 16×16 (error +0.02%, +0.44%, +2.63%, +6.77% at L/t = 100, 50,
20, 10) shows the underlying `O(t^2/L^2)` difference from the Mindlin–Reissner
series, which is shear flexibility being under-represented rather than locking.
A pure-shear patch and the solve residuals rule out a shear-scaling bug and the
solver. Full numbers and the two driver bugs found while building the row are in
`BENCHMARKS.md`, "Case 4 F, as run".

## Layout

```
src/lib.rs               library root
src/bar1d.rs             1D two-node bar element, lumped mass, explicit stepping, penalty wall
src/plastic1d.rs         1D J2 plasticity, linear isotropic hardening, radial return
src/plastic_bar.rs       1D bar with plasticity and lumped mass
src/shell_q4.rs          4-node Mindlin shell, 6 dof/node, co-rotational, MITC4 shear
src/linalg3.rs           3D vectors, element frame, symmetric eigen helpers
src/analytic.rs          closed-form solutions used as ground truth
src/bin/case1_bar.rs     checkpoint 1 driver (frozen rows)
src/bin/case1_long_run.rs checkpoint 1e driver (100 mode periods)
src/bin/case2_wall.rs    checkpoint 2 driver (rigid-wall impact)
src/bin/case3_plastic_bar.rs checkpoint 3 driver (elastic-plastic bar)
src/bin/case4_shell_patch.rs checkpoint 4 driver (shell patch tests)
src/bin/case4_plate_bending.rs checkpoint 4 driver (plate bending convergence)
tests/checkpoint_1.rs    checkpoint 1 limits as tests
tests/checkpoint_1_long_run.rs  long-run energy test
tests/checkpoint_2.rs    checkpoint 2 limits as tests
tests/checkpoint_3.rs    checkpoint 3 limits as tests
tests/checkpoint_4.rs    checkpoint 4 limits as tests
docs/shell-patch-cases.md  shell cases and limits, frozen before implementation
BENCHMARKS.md            the scoreboard, pass limits, and what is still open
```

## Method notes

- **Element force.** Consistent element stiffness `f = (EA/h)(u_R - u_L)`.
  The velocity-jump shortcut is first-order and cannot pass the convergence
  check.
- **Mass.** Row-sum lumped: interior nodes `rho A h`, free ends `rho A h / 2`.
  No matrix solve, matching the explicit solver.
- **Time step.** Symplectic Euler. Stability limit is `h / c` for the uniform
  mesh; the checkpoint runs at `0.5 h / c`. A penalty wall adds its own limit,
  `dt < 2 / sqrt(k_pen / m_end)`, and the driver takes the stricter of the two.
- **Staggered start.** Velocities live at `t - dt/2`, so the initial velocity
  field must be sampled at `-dt/2`. Sampling it at `0` gives an O(dt) phase
  error that masks the second-order convergence.
- **Energy.** Positions and velocities are half a step apart, so energy must be
  evaluated at one time level: kinetic from `v^(n+1/2)`, strain and contact from
  `u^(n+1/2)`. Mixing raw `u^(n+1)` with `v^(n+1/2)` produces a spurious O(dt)
  offset that looks like drift.
- **Contact.** A conservative penalty spring at the left end. It adds its
  energy to the total; it does not dissipate. The force trace rings, which is
  reported and not failed — the limit is on the time-averaged force.
- **Plasticity.** 1D J2 with linear isotropic hardening, resolved by radial
  return. The state stores signed `eps_p` as well as accumulated `alpha`, because
  `alpha = integral |d eps_p|` cannot be inverted once loading reverses. The
  plastic dissipation is `sigma_y0 alpha + 0.5 H alpha^2` per unit volume — the
  half is easy to drop and wrong if dropped.
- **Shell element.** Co-rotational Mindlin Q4, 2×2 integration for membrane and
  bending, MITC4 assumed transverse shear. Belytschko–Tsay was abandoned because
  its single in-plane integration point cannot reproduce a constant membrane
  strain on a distorted mesh, which the patch test demands be exact. The
  co-rotational frame is the polar factor of the element-centre deformation
  gradient built in **global** axes and completed to 3×3 by its own normal
  column — a bare 3×3 polar factor is singular for a flat element, and
  projecting onto the reference plane first turns an out-of-plane rotation into a
  spurious stretch. Nodal rotations are made frame-relative by composing
  rotation **matrices**; subtracting rotation vectors is only first-order
  correct and leaves an `O(kappa^3)` shear residual.

## What this is not

The verification cases show the code solves the 1D equations correctly. They
say nothing about whether the equations match reality. That is what the tube
tests in `BENCHMARKS.md` are for, and none of them has been read yet.
