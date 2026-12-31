# BRUNT

An open-source crash and impact simulation core. Rust, explicit, CPU-first with
GPU-ready data layout. Apache-2.0.

This repository is at **Stage 0/1**: the scoreboard exists, and the first two
verification checkpoints pass. Nothing here is validated against a physical test
yet, and nothing here is fit for safety certification.

## Status

| Stage | State |
| --- | --- |
| 0. Scoreboard | Started — [`BENCHMARKS.md`](BENCHMARKS.md) |
| 1. Core solver | Checkpoints 1 (1D elastic bar), 2 (rigid-wall impact) and 3 (elastic–plastic bar) pass |
| 2. GPU engine | Not started |
| 3–8 | Not started |

## Run the checkpoints

```sh
cargo run --release --bin case1_bar       # 1D elastic bar, frozen rows
cargo run --release --bin case1_long_run  # 100 mode periods
cargo run --release --bin case2_wall      # rigid-wall impact, penalty contact
cargo run --release --bin case3_plastic_bar  # elastic-plastic bar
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
```

## Layout

```
src/lib.rs               library root
src/bar1d.rs             1D two-node bar element, lumped mass, explicit stepping, penalty wall
src/plastic1d.rs         1D J2 plasticity, linear isotropic hardening, radial return
src/plastic_bar.rs       1D bar with plasticity and lumped mass
src/analytic.rs          closed-form solutions used as ground truth
src/bin/case1_bar.rs     checkpoint 1 driver (frozen rows)
src/bin/case1_long_run.rs checkpoint 1e driver (100 mode periods)
src/bin/case2_wall.rs    checkpoint 2 driver (rigid-wall impact)
src/bin/case3_plastic_bar.rs checkpoint 3 driver (elastic-plastic bar)
tests/checkpoint_1.rs    checkpoint 1 limits as tests
tests/checkpoint_1_long_run.rs  long-run energy test
tests/checkpoint_2.rs    checkpoint 2 limits as tests
tests/checkpoint_3.rs    checkpoint 3 limits as tests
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

## What this is not

The verification cases show the code solves the 1D equations correctly. They
say nothing about whether the equations match reality. That is what the tube
tests in `BENCHMARKS.md` are for, and none of them has been read yet.
