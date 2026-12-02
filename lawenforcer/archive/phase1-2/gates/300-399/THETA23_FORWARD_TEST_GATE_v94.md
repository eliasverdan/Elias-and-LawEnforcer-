# Forward test of maximal atmospheric mixing: the model predicts 0.135, not 0.475 (v94)

**Gate 369 - 2026-07-29**
**Certificate:** `scripts/369_theta23_forward_test.py` (5/5)
**Follows:** `PAPERS_MODEL_HONEST_FULL_GATE_v94.md` (Gate 368)

---

## Why a forward test

Gate 368's joint fit returned `sin^2 theta_23 = 0.204`, but there the optimiser was
trading PMNS against eleven mass constraints, so that number does not test the
paper's claim. A claimed **forward** result must be tested forward: constrain only
what the claim assumes -- the masses -- and read the mixing off as a prediction.

Gate 367 showed the model fits the masses *exactly* (chi^2 = 8.6794, the charged
floor) once the unmeasured lightest neutrino mass is not fabricated. So the mixing
can be read off cleanly.

---

## The mechanism is real, but it is a limit

With `M_R` on the grading-0 2+1 support and `Y_nu` **diagonal**,

    m_nu ~ diag(d) M_R^-1 diag(d) = [[d1^2/a, 0, 0], [0, 0, d2 d3/b], [0, d2 d3/b, 0]]

and `m m^dagger` has a **repeated eigenvalue**: the pseudo-Dirac pair is exactly
degenerate (verified to < 1e-15 over 50 random draws). At exact degeneracy
`theta_23` is *basis-ambiguous* -- any rotation in that subspace diagonalises
equally well, and an eigensolver returns an arbitrary one. **`theta_23` becomes a
derived angle only once the degeneracy is lifted.**

Lifting it recovers maximality as a limit:

| off-diagonal scale | `sin^2 theta_23` (U_nu alone) |
|---:|---:|
| 1e-4 | 0.500000 |
| 1e-3 | 0.500001 |
| 1e-2 | 0.500140 |
| 0.1 | 0.513637 |
| 0.3 | 0.599794 |

*(A first version of this check tested `s[2] == s[1]`, the two largest singular
values. The degenerate pair need not be the two largest -- `d1^2/a` can exceed both
-- so that check spuriously failed. Corrected to test for any repeated eigenvalue.)*

**But what lifts the degeneracy is exactly `p = |x|^2` and `r = |u|^2`**, the
off-diagonal entries of `Y_nu = kappa(H0 - 3F)`. By Gate 361's pencil those are
also what carry CKM and the light-fermion masses (`det Y_u = -(p y + r v)`). The
same parameters that make `theta_23` well-defined are pinned by the charged
sector.

---

## The forward prediction

600 starts on the mass sector only (9 charged masses + the two measured
mass-squared splittings; **mixing never fitted**). Best chi^2 = 8.6794, exactly
Gate 367's floor. Over the 9 solutions within `chi^2 <= best + 2`:

| observable | **predicted** | observed | paper's derived |
|---|---:|---:|---:|
| **sin^2 theta_23** | **0.1353**  (0.1343 - 0.1398) | 0.573 | **0.475** |
| sin^2 theta_12 | 0.0886 | 0.304 | -- |
| sin^2 theta_13 | 0.0011 | 0.02219 | -- |

p10-p90 spread: **0.0025**.

**The prediction is sharp and it is wrong.** It covers neither the observed value
nor the paper's derived one. This is not a loose model that could accommodate
anything: fitting the masses fixes `theta_23` to a quarter of a percent, and fixes
it at 0.135.

Nor is it only `theta_23` -- all three PMNS angles are wrong once the masses are
fitted, by factors of 4.2, 3.4 and 20.

---

## What maximality costs

| `sin^2 theta_23` held in | best mass-sector chi^2 |
|---|---:|
| unconstrained | **8.68** |
| [0.30, 0.70] | 333.99 |
| [0.40, 0.60] | 333.99 |
| [0.45, 0.55] | 333.99 |

Near-maximal mixing **is** reachable, on a branch costing a factor of **38** in the
mass sector. The identical value across all three windows shows it is a distinct
solution branch, not a continuous trade-off.

---

## Verdict, and its scope

Within the committed model as implemented -- grading-0 2+1 `M_R`, brane-broken
`Y_nu = kappa(H0 - 3F)`, PS charged sector, thm:weld on the physical masses --
**`sin^2 theta_23 = 0.475` is not a forward prediction. The model predicts 0.135.**

This is the strongest negative result of the Gate 353-369 sequence, and it differs
in kind from the others: those were fits failing to reach a target, which Gate 356
established says little. This is a *stated forward prediction* contradicted by the
model's own mass-fitting solution, with a sharp spread, so it does not soften with
more search.

**Scope caveat, and it matters.** The paper's derivation uses `M_ell = M_d^T` and a
diagonal Froggatt-Nielsen limit in the companion note; the `U_ell` here comes from
diagonalising the fitted `Y_e Y_e^dagger`. If those differ, this refutes the model
**as implemented in Gates 367-369**, not the note's internal logic. Confirming
that against script 139 directly is the next step and has not been done.

The honest summary: either the implementation here departs from the note's
assumptions -- in which case the discrepancy locates that departure -- or the
claimed maximal atmospheric mixing does not survive contact with the mass sector.
Both are worth knowing, and they are distinguishable by a targeted comparison.
