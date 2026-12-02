# The specification theorem (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 554 — 2026-08-10 (deeper-layer arc, gate a)**
**Certificate:** `scripts/554_specification_theorem.py`
**Consumes:** the week's no-gos — g.543/544/553 (automorphism blindness),
g.454 (decoration corollary), g.523 (divisibility), g.545 (additivity; action
backwards), g.520 K7 (minimality backwards), g.546/548 (premise (b) =
well-formedness), g.552 (BPS flatness), g.444 (U(1)² theorem), g.453
(counterterm census), g.427 (σ/EW two data), the CC no-gos,
`rem:trivial-vacuum`.

## 0. The question

Assemble the established no-gos into a single **specification**: for each
irreducible ledger item, exactly which theorem blocks its derivation, and
therefore exactly what property any deeper layer must have to fix it. Then
test whether the specification is (i) exhaustive over the ledger, (ii)
partitioned into disjoint mechanism classes, (iii) **satisfiable** — the
negation space non-empty, witnessed by toy mechanisms where computable.

This is the honest publishable form of "here is what the theory cannot
determine and what would have to attach". It also hardens the corpus against
re-proposing closed routes.

## 1. Frozen tests

- **T1 — regression battery.** Recompute the computational core of each
  no-go from scratch: (a) identical coset trace multisets + the η-ledger
  `(167/144, −25/144, −25/144)` + conjugate-evenness [544]; (b) vanishing
  conditions are automorphism-invariant on both order-9 candidates [553];
  (c) ADE curvature energies are functions of `(χ, σ, |Γ|)` alone [552];
  (d) additivity + the exact degeneracy `2×(−2/3) = −4/3` [545];
  (e) action `128/3 < 167/3` and ranks `6 < 8` — both selectors backwards
  [545/520]; (f) the g.523 divisibility at its own (`W₄`) scope:
  `n₁+n₂ ∈ {36, 60, 96}`, all `≡ 0 mod 3`.
- **T2 — THE PARTITION.** Items × blockers incidence matrix (computed entries
  from T1; asserted entries with named sources). Declared partition to be
  verified: **D** = {I3, A4, A5} (discrete/decoration), **M** = {η}
  (modulus), **N** = {σ/ℓ_cc} (state normalization), **C** = {κ_Δ, δ_EW,
  m₁₂²} (interface counterterms); **premise (b) requires NOTHING**
  (well-formedness, g.546/548). Checks: disjoint, exhaustive, every item has
  ≥1 sourced blocker.
- **T3 — THE NEGATION SPEC + non-vacuity toys.** Each block's required
  property = the formal negation of its blocking theorems:
  **P-D**: a conjugation-**odd**, **energy-valued** condition of
  **non-vanishing (matching) type**, decoration-sensitive;
  **P-M**: a potential on the cap Kähler moduli (beyond `a₄`, or `b₂⁺ > 0`
  calibration);
  **P-N**: fixes the state normalization (the CC-problem class);
  **P-C**: UV matching for finite counterterms.
  Toy witnesses (property-class existence only, no mechanism claimed):
  D-toy — a matching condition `α = β` with `φ(β) ≠ β` separates the vacua on
  both candidate groups (computed); M-toy — a declared potential with an
  interior minimum selects an `η*` (computed, trivial); N/C — `[ASSERT]`, the
  classes exist in EFT practice, no committed candidate.
- **T4 — mutual consistency.** The properties do not contradict any committed
  theorem or each other: the D-toy separates *while* `η₁ = η₂` remains true
  (matching ≠ invariant-reality); a moduli potential is an *addition*, not a
  contradiction of BPS flatness of the committed action.
- **T5 — route-shape census.** Classify every closed route of the programme
  into failure shapes {preference, vanishing/even, additive,
  vacuous/unavailable} with its certificate source; check the spec negates
  each shape.

## 2. Kills / exits

- **K1 (voids):** any T1 regression fails.
- **K2:** the negation space is empty (two required properties contradict
  given committed theorems) → **Exit 2 — ABSOLUTE IRREDUCIBILITY** (scoped to
  the formalized property classes; would be the stronger result).
- **K3:** some item has no theorem-backed blocker → **Exit 3 — audit
  finding**, that item's "certified irreducible" status downgrades to "open".
- Otherwise → **Exit 1 — THE SPECIFICATION THEOREM** (partition + negation
  properties + satisfiability witnesses).

## 3. Predictions

**P1** T1 passes. **P2** the partition is exactly D/M/N/C + (b)-none.
**P3** D and M toys succeed; N/C stay assert-level. **P4 → Exit 1.**

*(Everything above this line was written before the script was run.)*

---

## Results (2026-08-10; script 554, **14/14 computed + 7 asserted — EXIT 1**)

**THE SPECIFICATION THEOREM HOLDS.** All predictions confirmed; no kill fired.
The six-part regression battery passed (η-ledger + evenness, automorphism
blindness on both order-9 candidates, BPS type-only energies, additive
degeneracy, both preference selectors backwards, the 523 divisibility at its
own scope). The partition is exactly **D {I3, A4, A5} / M {η} / N {σ/ℓ_cc} /
C {κ_Δ, δ_EW, m₁₂²}**, disjoint and exhaustive, every item ≥1 sourced blocker,
premise (b) in no block. Non-vacuity: the D-toy (matching separates on both
groups) and M-toy (interior minimum) are computed; N/C remain assert-level.
Consistency: the D-toy separates *while* `η₁ = η₂` remains true. The
route-shape census classifies all **14** closed routes into the four negated
shapes. **The no-gos carve a precise, non-empty complement — this document +
certificate is the citable specification of what any deeper layer must
supply.** Next free script: 555.
