# The bosonic Krein grading gate (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 575 — 2026-08-12**
**Certificate:** `scripts/575_bosonic_krein_grading.py`
**Commission:** candidate 4 of the new-structure frontier, user-directed:
g.562 located the positivization of the DeWitt `(6,4)` fibre signature as
the reason the bosonic side has no committed grading. The question posed:
*what actually breaks if `(6,4)` is kept indefinite* — and if nothing, does
the restored Krein grading extend the fermionic protection theorem to the
bosonic sector (where the ENTIRE remaining EW tuning lives)?
**Consumes:** g.427/562 (the fermionic protection theorem: every term
factorizes through `Str_F(D^{2j}) = 0` or `Str_F(1) = 0`; the bosonic-side
finding "no committed grading"; DeWitt `(6,4)` enters positivized),
`lem:grav-quadratic-positivity` (the coercivity criterion: conversion
`(α,β,γ) → (a,b,g)` with `a = α + β/4 + γ/6, b = β + 2γ, g = γ`;
domination `Q ≥ c|Riem|²`, `c = min(6a, b/2, g)`), the finite-action ⟹
ADE-crease chain that consumes it, the quadratic-sector ledger
(`κ_Δ, δ_EW, ℓ_cc, m₁₂²`; `κ_x(Λ) = 0.0286`), the standing rules.

## 0. THE REGISTRATION-TIME SHARPENING, disclosed

My pitch framed the positivization as possibly "a choice" whose removal
might cost nothing. The machinery read sharpens this BEFORE running: the
coercivity lemma is not a convenience — it is the analytic engine of the
**finite-action ⟹ `Riem ∈ L²` ⟹ ALE/ADE classification** step, i.e. the
TOPOLOGY SELECTION itself (the E₆/creases chain). If the quadratic form is
kept indefinite, finite action no longer bounds curvature and the
discrete sector's derivation loses its anchor. So the scouted answer to
"what breaks?" is: **the theory's own topology selection** — a fatal
price, not a free choice. And independently: even GRANTING a Krein
grading, every candidate graded unit-trace the committed structure offers
is NON-zero (fibre: `6 − 4 = 2`; BRST-graded base metric sector:
`10 − 2×4 = 2` — the two physical graviton polarizations), so the g.562
fermionic mechanism (which needed `Str_F(1) = 0`) has no bosonic
analogue. Expected exit: **negative on BOTH horns (~85%)**, upgrading
"the tuning is purely bosonic" to a mechanism statement: *the unremovable
residue is the physical graviton*.

## 1. Frozen computations

- **T1 — the coercivity lemma, regressed exactly.** The dimension-four
  conversion identities (`|Riem|² = |W|² + 2|E|² + R²/6`,
  `|Ric|² = |E|² + R²/4` ⟹ `a = α + β/4 + γ/6`, `b = β + 2γ`, `g = γ`)
  verified EXACTLY on random 4d curvature-type tensors with the correct
  symmetries (build W traceless+Bianchi, E traceless, R scalar;
  Fractions/high-precision); the domination constant `c = min(6a, b/2,
  g)` verified as a valid lower bound on random definite samples and
  SHARP (approached) on pure-mode fields.
- **T2 — HORN 1: what breaks, exhibited.** With the INDEFINITE form (any
  committed reading of `(6,4)` giving some negative direction in
  `(a, b, g)`-space): construct an explicit one-parameter curvature
  family with `Q(t)` BOUNDED while `|Riem(t)|² → ∞` (mode-mixture along
  the negative direction) ⟹ finite quadratic action no longer implies
  `Riem ∈ L²` ⟹ the committed finite-action ⟹ ALE/ADE step loses its
  hypothesis. The positivization is LOAD-BEARING for the topology
  selection — candidate 4's "nothing breaks" premise is FALSE.
- **T3 — HORN 2: even granting the grading.** Take `J_B = diag(+1⁶,
  −1⁴)` (the fibre signature operator — definable, nothing new needed)
  and the BRST-graded base sector: compute the graded unit-traces:
  `tr J_B = 2 ≠ 0`; base metric sector `10 − 2×4 = 2 ≠ 0` (the physical
  polarizations). The g.562 tower mechanism required `Str(1) = 0` and
  `Str(D^{2j}) = 0` — REGRESS the fermionic side's `Str_F(1) = 0` on the
  committed degeneracies `(2,0,0,0,0,6,8)` with the KO-6 pairing (from
  562's own structure) to exhibit the CONTRAST: the fermionic grading
  pairs everything; every bosonic grading the committed structure offers
  leaves the 2 physical polarizations unpaired ⟹ no identity-level
  `Λ²`-cancellation theorem can exist. The committed non-vanishing
  witness `κ_x(Λ) = 0.0286 ≠ 0` cited as the quadratic-sector anchor
  (named, not recomputed).
- **T4 — verdict.** Candidate 4 CLOSES NEGATIVE on both horns:
  (i) keeping `(6,4)` indefinite breaks the topology selection (the
  price is the discrete sector); (ii) even with the grading, the graded
  unit-trace equals the physical graviton count — **δ_EW is
  re-confirmed at a fourth angle, now with the mechanism named: the two
  transverse-traceless polarizations are the unremovable residue; "the
  hierarchy is the graviton's."** The revival invoice: a grading that
  pairs the physical graviton with something — i.e. gravitational
  supersymmetry-grade NEW structure, which the corpus does not commit
  (and g.562's "naturalness without SUSY" scope is thereby sharpened:
  fermionic yes, bosonic impossible without a graviton partner). No
  ledger change; no monolith edit.

## 2. Hand scout (disclosed)

T1 exact identities ~95%. T2 counterexample family ~90% (one negative
direction suffices; the construction is elementary). T3 arithmetic ~95%.
Exits: N ~85%; P (a committed grading with vanishing graded unit-trace
found — would need the graviton paired by committed structure; no
candidate is known) ~3%; machinery ~12%.

## 3. Pre-registered kills

- **K1 (voids).** The conversion identities fail on symmetric-tensor
  samples (my curvature bookkeeping wrong, not the lemma's).
- **K2 (THE PRIZE → Exit P).** A committed grading with `Str(1) = 0` on
  the bosonic sector exists (T3 finds a pairing) — mandatory adversarial
  follow-up.
- **K3 (vacuity guard).** T2's family fails to keep `Q` bounded at
  unbounded `|Riem|²` (the load-bearing claim would be untested).
- **K4 (verbatim).** δ_EW not weakened or reopened as a claim; the
  quadratic-sector ledger untouched; `κ_x` cited not recomputed; no
  monolith edit.

## 4. Declared exits

- **Exit N — TWO-HORN NEGATIVE; δ_EW mechanism named (~85%).**
- **Exit P — A COMMITTED BOSONIC PAIRING (K2, ~3%).**
- **Exit 3 — MACHINERY (~12%).**

*(Everything above this line was written before the script was run.)*

---

## 5. Results (2026-08-12; script 575, **9/9 computed + 2 asserted, first run**)

**VERDICT: EXIT N — TWO-HORN NEGATIVE; THE δ_EW MECHANISM NAMED.**

- **T1:** the coercivity lemma's conversion identities verified EXACTLY
  (8 rational samples); the domination constant `c = min(6a, b/2, g)`
  holds and is sharp (pure-mode ratios `3, 3/2, 2`).
- **HORN 1:** with one negative direction (`g = −1`), the exact family
  `(R = 0, |E|² = (Q₀+|W|²)/2)` keeps `Q = 5` while `|Riem|²` runs
  `25 → 20005` ⟹ finite action no longer bounds curvature ⟹ **the
  committed finite-action ⟹ ALE/ADE chain — the topology selection —
  loses its hypothesis. The positivization is load-bearing; "nothing
  breaks" is false.**
- **HORN 2:** every candidate bosonic graded unit-trace equals 2 — the
  fibre signature (`6 − 4`) and the BRST-graded base (`10 − 2×4`) both
  count the physical graviton's polarizations; the fermionic contrast
  `Str_F(1) = 0` regressed on the 427/562 block structure. No 562-style
  identity can exist; `κ_x(Λ) = 0.0286 ≠ 0` stands (cited).

**δ_EW re-confirmed at a FOURTH angle, mechanism named: the hierarchy is
the graviton's — the two transverse-traceless polarizations are the
unremovable residue.** g.562's "naturalness without SUSY" sharpened:
fermionic YES (theorem), bosonic IMPOSSIBLE without a committed graviton
partner (the named revival invoice). No ledger change; no monolith edit.

Next free script: 576.
