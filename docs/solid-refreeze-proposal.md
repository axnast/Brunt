# Proposal to re-freeze two solid rows (E threshold, F locking measure)

Status: **proposal, not applied**. The rows in `docs/solid-patch-cases.md` are
frozen and stay frozen. This file records what the measurements say the two
defective rows should be replaced with, so the decision is a deliberate,
reviewed change rather than a silent edit after seeing a result.

Both defects were found by the first run of `tests/checkpoint_5.rs`; neither is
an element bug. Details and the full measurement table are in `BENCHMARKS.md`,
"Case 5, as run".

## E. The `16^3` error limit is below the element's own floor

Frozen: `L2` relative displacement error at `16^3 <= 1e-3`, order over 4→8→16 in
`[1.9, 2.1]`.

Measured: order **2.013** (F) / **2.041** (R) — inside the window. Error at
`16^3` **3.667e-3** (F) / **4.010e-3** (R) — outside the limit.

Why it cannot pass: the `L2`-best trilinear approximation of the manufactured
field on the `16^3` mesh has error **1.523e-3** (`solid_checks::projection_floor`,
3×3×3 quadrature). No hex8 solution can beat its own `L2` projection onto the
discrete space, so `1e-3` is unreachable by any implementation of this element.
The measured FE error lies between that floor and the nodal interpolant
(4.809e-3), which is exactly where a consistent element should be.

The floor scales as `h^2`: `n = 16 -> 1.523e-3`, `n = 24 -> 6.772e-4`,
`n = 32 -> 3.809e-4`.

### Proposed replacement

| Measure | Proposed pass limit | Basis |
| --- | --- | --- |
| `L2` relative displacement error, order over 4→8→16 | `>= 1.9` and `<= 2.1` | unchanged, already passed |
| `L2` relative displacement error at `16^3` | `<= 2.0e-3` | 1.3× the measured floor `1.523e-3`; F 3.667e-3 and R 4.010e-3 still fail it, which is the honest outcome for a limit set below the element's accuracy |

Alternative, if the intent is a limit the element *should* pass: keep `<= 1e-3`
but move the mesh to `n = 20` (floor `~9.8e-4` by the `h^2` scaling) or `n = 24`
(floor `6.772e-4`). At `n = 24` the FE error is `~1.6e-3`, still above `1e-3`,
so the limit would still fail — the field's amplitude `a = 1e-4` sets the scale,
and a `1e-3` relative error at `16^3` simply requires a smaller-amplitude or
smoother field. The cleanest fix is to state the limit relative to the
interpolation floor, i.e. `<= 2.0e-3` at `16^3`.

The order window is kept as is: it is the part of the row that actually tests
the element, and it passes.

## F. The uniaxial-strain row cannot detect locking

Frozen: uniaxial strain at `nu = 0.4999` on a `4^3` mesh; `sigma_zz` error
`<= 5%`, locking ratio `>= 0.8`.

Measured: **0.00%**, ratio **1.000** for both schemes — a vacuous pass.
Uniaxial strain is a constant-strain state, which hex8 represents exactly at
any `nu`, so the row cannot distinguish a locking element from an unlocked one.

A bending probe added beside the row (`solid_checks::cantilever_tip_ratio`, a
tip-shear cantilever, tip deflection relative to Euler–Bernoulli) does see the
locking:

| Scheme | `nu` | 8×2×2 | 16×4×4 |
| --- | --- | --- | --- |
| F | 0.3 | 0.847 | 0.968 |
| F | 0.4999 | **0.086** | **0.185** |
| R | 0.3 | 1.290 | 1.085 |
| R | 0.4999 | **0.052** | **0.296** |

The fully integrated element locks at `nu = 0.4999`, as expected, and recovers
only slowly with refinement (0.086 -> 0.185). The reduced scheme locks harder
still, and the cause is the hourglass coefficient: it scales with
`lambda + 2 mu`, which diverges as `nu -> 1/2`. Sweeping the hourglass scale at
`nu = 0.4999`, 8×2×2: scale 1.0 -> 0.052, 0.1 -> 0.220, 0.01 -> 0.841. The
stabilisation itself is locking. Proposed fix (not applied): base the hourglass
coefficient on the shear modulus `mu` rather than the dilatational modulus, since
the hourglass modes are deviatoric.

### Proposed replacement row

| Measure | Proposed pass limit | Basis |
| --- | --- | --- |
| Bending locking probe, `nu = 0.4999`, tip deflection / Euler–Bernoulli, `8×2×2` | `>= 0.8` | a locking-free element approaches 1; F measures 0.086, R 0.052, both fail |
| Same, `16×4×4` | `>= 0.8` | F 0.185, R 0.296, both fail; a mixed or B-bar element should pass |
| Same, `nu = 0.3`, `8×2×2` | `>= 0.7` | sanity: F 0.847, R 1.290 — the element is fine away from `nu -> 1/2` |

These limits are set so that the current displacement-based hex8 **fails**, as
the frozen row intended, and a later mixed/B-bar formulation can be scored
against the same numbers. They are proposed after the measurement, not before,
so they are recorded here as a proposal and the frozen row is left untouched.

## What is not proposed

No frozen limit is loosened in place. The frozen `1e-3` and the frozen
uniaxial-strain row remain in `docs/solid-patch-cases.md` and in the tests; the
tests pin the failure and the vacuous pass so that any change is visible.
