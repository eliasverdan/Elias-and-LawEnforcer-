# A6, SDP step: the mixing-sector relaxation pipeline — first nonvacuous bound, informativeness ladder scoped (v94)

**Gate 391 - 2026-07-31**
**Certificate:** `scripts/391_sdp_mixing_sector_bound.py` (6/6)
**Dependency (author-authorised):** cvxpy 1.9.2 (+ CLARABEL 0.11.1, SCS 3.2.11, OSQP, HiGHS) — the programme's first declared solver dependency
**Follows:** gate 390 (the trace-propagation layer)

---

## What was built

The mixing-sector obstruction is formulated as a polynomial optimisation
problem over the charged-feasible region: 12 variables
(p, r, y, v, o, k₁, k₂, g, h, E₂, E₃, s), with the up-sector trace/
determinant/quartic bands (gate 390's propagation at C = 9), the two-sided
weld on the seesaw scales (k₁ ∈ [1368, 12566] eV; |b| ∈ [0.109, 9.19]),
the ν 2–3 block (E₂ = k₁p, E₃ = 9k₁r, off-diagonal ceiling
o ≤ 3(k₁√(pr) + k₂|vy|)), the atmospheric-scale and solar-splitting
couplings, and objective **max s = sin²2θ₂₃** — solved by a hand-built
**Lasserre level-2 moment relaxation** (91-monomial basis, correct
per-constraint localizer orders, all variables pre-scaled to O(1)).

Every declared simplification is **relaxation-safe**: dropped constraints
(the (1,1) solar sector, complex phases beyond the adversary-best real
case, the d/e charged coupling) only enlarge the feasible set, so the
computed maximum remains a valid upper bound for the full model.

## The result

| stage | bound on sin²2θ₂₃ | reading |
|---|---|---|
| uncoupled closed form | 1.000 (vacuous) | the gap can vanish; coupling is everything |
| first run (mis-ordered localizers, 10⁻¹⁷-scaled det) | 1.0000 | vacuous — two implementation defects found and fixed |
| corrected Lasserre-2 | **0.9997** | **first nonvacuous statement: exact maximality (sin²θ₂₃ ∈ 0.492–0.508) is excluded** over the feasible set — the SDP sees the same structure as G369's "maximality costs ×38" |

Threshold for decisiveness: s_ub < 4·0.573·0.427 = **0.9787** would
exclude the observed sin²θ₂₃ = 0.573 (the exclusion is a *window around
maximality*, both octants — the earlier one-sided mapping was corrected).
At 0.9997 the observed value is **not yet excluded**; solver status
`optimal_inaccurate` (numerical-certificate grade).

## The informativeness ladder (scoped, in order of expected yield)

1. **Couple the d/e charged sector.** G369's actual pinning mechanism runs
   through the charged-lepton sector (p, r fixed by *three* sectors, not
   one); the down/lepton trace and α/β determinant constraints from gate
   390 are polynomial and drop straight into this formulation. Expected to
   be the largest single tightening.
2. **Relaxation order 3** (455-monomial basis — heavy but Clarabel-feasible
   with the equality-reduced variable set).
3. **Solver precision** (SCS at tightened tolerances; Clarabel settings) to
   clear `optimal_inaccurate`.
4. **Rational SOS extraction** for a rigorous (non-floating-point)
   certificate once the numerical bound is informative.

## Status of A6 after this gate

The certified-bound programme now has: the trace-propagation layer
(gate 390, full-model valid), a working SDP pipeline with its first
nonvacuous mixing statement (this gate), and a precise four-step ladder to
the decisive branch-retiring bound. The dependency decision is recorded:
cvxpy is now a declared requirement of scripts 391+ only (the certificate
suite through 390 remains dependency-free).
