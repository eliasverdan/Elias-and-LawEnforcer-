# The single-object test (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 555 — 2026-08-10 (deeper-layer arc, gate b)**
**Certificate:** `scripts/555_single_object_test.py`
**Consumes:** g.554 (the partition), g.544 (full-`W` branchings, the η-ledger
recomputation), g.523 (the `W₄`-scope phases), g.452/454 (torsion triple,
decoration corollary), g.552 (η flatness), g.453 (counterterm census), g.427,
`rem:trivial-vacuum`, sc.230/546 (scan kills, for the non-vacuity control).

## 0. The question

Is the irreducible set `{I3, A4, A5, η, σ/ℓ_cc, κ_Δ, δ_EW, m₁₂²}` the
component set of **one object** — concretely: are these exactly the
**flat or undetermined directions of the committed boundary state
functional**, with everything *derived* sitting in directions where the
state genuinely selects?

**FULL DISCLOSURE (523/473 idiom).** A hand scout preceded this registration:
extending gate 523's trivial-vs-SM phase comparison from its `W₄`-only scope
to the **full Wilson line** (exactly the extension gate 544 made for A5)
appears to give a **non-integer** phase difference — expected `ΔΦ ≡ 1/3
mod 1`, driven by the **45**s (whose `su(2)` adjoints and `(6,2,2)` block are
charge-blind at `W₄` scope but not at full `W`). The registration freezes this
as a prediction; the certificate must recompute it from the branchings, and
if it contradicts the scout, the certificate wins.

## 1. Frozen tests — the flatness table

For each irreducible item, compute (or assert with source) the committed
state's behaviour along that direction:

- **A5 row (flat).** Full-`W` content `3×16 ⊕ 2×45`: SM `(65, 50, 23)` vs
  mirror `(65, 23, 50)`; assembled η-phases must be **equal** (η₁ = η₂).
- **I3 row (flat).** Identical coset trace multisets ⟹ every real
  trace-determined state functional is decoration-blind — mini-sweep over
  100 random rational trace-functions; torsion equality `[ASSERT]` g.452
  with the computed multiset identity as its reason.
- **A4 row (NOT flat — and not selecting).**
  (i) `W₄` scope: recompute g.523's integer differences (48, 80, 128);
  (ii) **full-`W` scope (the scout's target):** trivial `(138, 0, 0)` vs SM
  `(65, 50, 23)`; predicted `ΔΦ = 73·(4/3) = 292/3 ≡ 1/3 mod 1 ≠ 0`;
  per-block: `16`s integer (Δn₀ = 33 ≡ 0 mod 3), `45`s non-integer
  (Δn₀ = 40 ≡ 1 mod 3);
  (iii) energy: `[ASSERT]` `rem:trivial-vacuum` — the state *prefers* the
  trivial sector.
  **Scope rail, frozen now:** a phase *difference* is a discriminating
  invariant, not a selection — nothing here obstructs either sector, and
  g.523's exit is NOT overturned; its necessary condition for an obstruction
  becomes **met** at full-`W` scope, exactly as its `W₄`-scope analysis
  becomes an incomplete decomposition in the same way g.544 found for A5.
- **η row (flat).** Energies type-only (recompute); matter probe `[ASSERT]`
  g.552 T4.
- **σ/ℓ_cc row.** `[ASSERT]` normalization freedom (gravity arc; g.427).
- **κ_Δ/δ_EW/m₁₂² rows.** `[ASSERT]` counterterm-basis freedom (g.453; g.444).

**Non-vacuity control (mandatory):** derived outcomes must be NON-flat —
recompute two scan kills exactly (`E₇` cap `A₅` has even disc 6; survivor
`E₆` disc 3 odd), and `[ASSERT]` the Σ_cosm volume margin (g.454, 5e123) and
the `r = 25/106` stability margins (sc.233/237). If a *derived* quantity were
state-flat too, the characterization is vacuous (K3).

## 2. Kills / exits

- **K1 (voids):** the A5/I3/η recomputations fail, or the A4 `W₄`-scope
  regression fails.
- **K2 (scout refuted):** full-`W` `ΔΦ` is an integer after all — the scout
  was wrong; record and keep 523 unqualified.
- **K3 (vacuous):** a derived control quantity is also flat.
- **Exit 1 — STRATIFIED SINGLE-OBJECT THEOREM:** all items attach to the one
  boundary state functional, in exactly the strata {flat-phase (I3, A5),
  flat-modulus (η), normalization freedom (σ/ℓ_cc), counterterm freedom (C)},
  with **A4 the unique non-flat non-selecting item**.
- **Exit 2:** some item fails to attach — the set is not single-object.
- **Exit 4 — machinery.**

## 3. Predictions

**P1** A5 phases equal (both `1505/24`). **P2** the scout holds:
`ΔΦ(A4, full W) = 292/3 ≡ 1/3 mod 1`, with the `45`s driving it. **P3** the
controls are non-flat. **P4 → Exit 1**, with A4 unique.

*(Everything above this line was written before the script was run.)*

---

## Results (2026-08-10; script 555, **8/8 computed + 6 asserted — EXIT 1**)

**THE STRATIFIED SINGLE-OBJECT THEOREM HOLDS**, and the hand scout is
**CONFIRMED AS A NEW COMPUTED FACT**. All items attach to the one committed
boundary state functional: flat-phase {I3, A5} (A5: SM `(65,50,23)` vs mirror
`(65,23,50)`, phases both `1505/24`; I3: 100/100 random trace-functionals
blind), flat-modulus {η}, normalization {σ/ℓ_cc}, counterterms {κ_Δ, δ_EW,
m₁₂²} — and **A4 is the UNIQUE non-flat non-selecting item**.

**THE NEW FACT:** extending g.523's trivial-vs-SM comparison from `W₄` scope
to the **full Wilson line** (exactly the extension g.544 made for A5):
`ΔΦ = 292/3 ≡ 1/3 mod 1 ≠ 0`. Per block: the `16`s stay integer (`Δn₀ = 33 ≡
0 mod 3`, Δ = 44) while **the `45`s go non-integer** (`Δn₀ = 40 ≡ 1 mod 3`,
Δ = 160/3) — the `su(2)` adjoints and the `(6,2,2)` block are charge-blind at
`W₄` scope but not at full `W`. The `W₄`-scope integers (48/80/128) regress
exactly, so g.523's computation was right at its scope; its scope was
incomplete in the same way for A4 as 544 found for A5.

**SCOPE RAIL (frozen in the registration, repeated here):** a phase
*difference* is a discriminating invariant, not a selection. **g.523's exit is
NOT overturned** — its *necessary condition* for an obstruction is now MET at
full-`W` scope, and nothing is obstructed absent a matching layer. Candidate
monolith remark: author decision, not applied. Next free script: 556.
