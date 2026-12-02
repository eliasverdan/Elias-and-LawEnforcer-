# A6 executed at the fix-#1 level: the trace-propagation certificate layer (v94)

**Gate 390 - 2026-07-30/31**
**Certificate:** `scripts/390_trace_propagated_certified_bound.py` (6/6)
**Addresses:** audit avenue **A6** — the certified flavour bound; G361's first named fix ("constraint propagation on the exact trace identities")
**Scope:** the weld-enforced graded pencil model — the exploratory two-spurion branch (not a monolith claim, per G370's correction)

---

## What is delivered

**The propagation layer, certified.** The exact, phase-free identities
T_u = X+U, T_d = AX+BU, T_e = AX+9BU, T_ν = X+9U (A = |r_h|², B = |r_f|²,
X = q+2p, U = s+2r) and det(c_H H0 + c_F F) = −(c_H³py + c_F³rv) are
verified to machine precision on complex draws. Given a charged-mass χ²
budget C, the data pin certified intervals for (AX, BU, X+U) — **the
7-dimensional, 31-decade naive box of gate 361 collapses to three
effective dimensions (X, p, r) with A, B determined and phases enclosed.**
At C = 9 the bands are e.g. AX ∈ [3.1, 10.8]×10⁻⁵; and the model's own
consistency requirement T_e > T_d **holds at M3 centrally**
(1.081×10⁻⁴ > 0.687×10⁻⁴), confirming G357's test-at-the-right-scale
caveat from the certified side.

**New constraints the naive box never had.** The down/lepton determinant
system gives certified bounds |α| ∈ [(27Dd−De)/28, (27Dd+De)/28] and
|β| ∈ [(Dd−De)/28, (Dd+De)/28] (α = A^{3/2}|py|, β = B^{3/2}|rv|, free
phases; 2000-draw containment).

**Full-model validity.** All certificates (Weyl singular-value enclosures,
determinant enclosures) are magnitude-only, hence valid over the full
arg ρ circle — **repairing gate 361's real-ρ restriction**, which had made
even a successful naive bound inapplicable to the full model.

## The result, read correctly

The reduced-space branch-and-bound returns a certified charged-mass-sector
LB = 0.0000 — and for *this* sector, **zero is the correct value**, not a
vacuity: the charged-mass sector is genuinely feasible (G357's analytic
infimum 0.035 dex; G361-C5's achieved upper bound), so the two-sided
enclosure [0, UB] closes in agreement. This differs in kind from G361's
zero, which was uninformative against an unknown infimum in a restricted
parametrisation.

## What remains for the decisive branch-retiring bound — precisely re-scoped

The obstruction is **not** in masses (G357/G361-C5, now certified-consistent)
and **not** in the ν scale on honest data (G367's regularisation-artefact
finding — confirmed structurally here: the s-carries-m_c corner keeps the
seesaw scale viable). It is in **PMNS mixing** (G368: δ at +22.9σ, s₂₃ at
−17.2σ). A certified bound must therefore control mixing *angles* over the
feasible mass manifold, which needs one of:

1. **eigenvector enclosures** — interval perturbation bounds on the
   degenerate 2–3 block (the G369 mechanism: the pseudo-Dirac degeneracy is
   lifted by exactly the charged-pinned p, r), built on this gate's reduced
   space; or
2. **a moment/SDP relaxation** — *no SDP solver is installed in this
   environment* (cvxpy/scs/ecos/mosek all absent). Installing one is a
   recorded dependency decision for the author, not taken silently.

Either route now starts from a three-dimensional certified feasible region
instead of a 31-decade box — that is what fix #1 was for.
