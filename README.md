# AXN

An open-source crash and impact simulation core. Rust, explicit, CPU-first with
GPU-ready data layout. Apache-2.0.

This repository is at **Stage 0/1**: the scoreboard exists, and the first
verification checkpoint passes. Nothing here is validated against a physical
test yet, and nothing here is fit for safety certification.

## Status

| Stage | State |
| --- | --- |
| 0. Scoreboard | Started — [`BENCHMARKS.md`](BENCHMARKS.md) |
| 1. Core solver | Checkpoint 1 (1D elastic bar) passes |
| 2. GPU engine | Not started |
| 3–8 | Not started |

## Run the first checkpoint

```sh
cargo run --release --bin case1_bar   # prints the scoreboard row
cargo test --release                  # the same limits, as tests
```

Output on this machine (Ryzen 5 5500U, Windows, `rustc 1.99.0`):

```
   nel     h (mm)      rms err     norm err      E trend
    50    20.0000    1.7169e-8    2.4281e-4     6.928e-6
   100    10.0000    4.2872e-9    6.0630e-5     1.615e-6
   200     5.0000    1.0712e-9    1.5149e-5     3.894e-7
   400     2.5000    2.6771e-10    3.7861e-6     9.555e-8

order: 2.002, 2.001, 2.000
```

## Layout

```
src/lib.rs          library root
src/bar1d.rs        1D two-node bar element, lumped mass, explicit stepping
src/analytic.rs     closed-form solutions used as ground truth
src/bin/case1_bar.rs  checkpoint 1 driver (prints the scoreboard row)
tests/checkpoint_1.rs checkpoint 1 limits as tests
BENCHMARKS.md       the scoreboard, pass limits, and what is still open
```

## Method notes

- **Element force.** Consistent element stiffness `f = (EA/h)(u_R - u_L)`.
  The velocity-jump shortcut is first-order and cannot pass the convergence
  check.
- **Mass.** Row-sum lumped: interior nodes `rho A h`, free ends `rho A h / 2`.
  No matrix solve, matching the explicit solver.
- **Time step.** Symplectic Euler. Stability limit is `h / c` for the uniform
  mesh; the checkpoint runs at `0.5 h / c`.
- **Staggered start.** Velocities live at `t - dt/2`, so the initial velocity
  field must be sampled at `-dt/2`. Sampling it at `0` gives an O(dt) phase
  error that masks the second-order convergence.
- **Energy.** Positions and velocities are half a step apart, so raw total
  energy oscillates even in a conservative run. The scoreboard limits the
  least-squares trend drift, not the oscillation.

## What this is not

The verification case shows the code solves the 1D equations correctly. It says
nothing about whether the equations match reality. That is what the tube tests
in `BENCHMARKS.md` are for, and none of them has been read yet.
