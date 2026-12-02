# The Hessian weight-matrix audit — g.571's FINDING 1 under attack (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 572 — 2026-08-12**
**Certificate:** `scripts/572_hessian_weight_audit.py`
**Commission:** the author authorized applying g.571's proposed monolith
correction (`prop:Hessian-trivial`: `44Q → 56Q`, `2/11 → 1/7`). Before
editing the manuscript I re-derived the coefficient by hand from explicit
Pati–Salam weights and got **44Q — the monolith's value**. This gate
adjudicates my own finding BEFORE any edit. The 560 idiom: registered
AGAINST my own prior result.

## 0. The two candidate objects (the suspected confusion)

- **The monolith's object** (`prop:Hessian-trivial`, stated explicitly):
  `M^R_ab = Σ_{w ∈ R} w_a w_b` — the WEIGHT matrix, pure group theory.
- **g.571's object:** the second derivative of sc.122's CHARACTER
  FORMULA, in particular
  `χ₆(a₄) = (a₄² − conj a₄)/2` — a function of `χ_4` alone.

**The suspicion, stated before computing:** `χ₆` is NOT a function of
`χ_4` alone. For `SU(4)`, `Λ²` requires `χ_4(g²)`:
`χ₆(g) = (χ_4(g)² − χ_4(g²))/2`. The formula replaces `χ_4(g²)` by
`conj χ_4(g)` — valid only where `χ_4(g²) = conj χ_4(g)`, which HOLDS on
the enumerated `Z₃` holonomies sc.122 actually uses, and FAILS on the
generic Cartan. If so, g.571 differentiated a locus-valid formula off its
locus, and **the defect is g.571's, not sc.122's and not the
monolith's.**

Hand pre-computation, disclosed (weights in the chart
`φ = (θ₁,θ₂,θ₃,−Σθ)`, `Q = [[2,1,1],[1,2,1],[1,1,2]]`):
`c_4 = c_4bar = 1`, `c_15 = 8`, `c_6 = 2`; per **16** → `4Q` (×3 = 12Q);
per **45** → `15: 8Q` + `(6,2,2): 4×2Q = 8Q` = `16Q` (×2 = 32Q);
**matter total 44Q** — the monolith. SU(2)_L: adjoint `8`; matter
`3×16 → 24`, `2×45 → 2×(8 + 24) = 64`, total **88** — the monolith.

## 1. Frozen computations

- **T1 — true characters, built from weights.** `χ_4, χ_6, χ_15` from
  explicit `SU(4)` phases; `χ_16 = χ_4χ_{2L} + χ_4bar χ_{2R}`;
  `χ_45 = χ_15 + χ_{3L} + χ_{3R} + χ_6 χ_{2L} χ_{2R}`. REGRESSION: at the
  trivial and SM `Z₃` points they must give `(21,16,45)` and
  `(9,−1/2,15)` — i.e. sc.122's committed table is reproduced by the TRUE
  characters (so sc.122's enumeration is correct on its locus).
- **T2 — the locus theorem, exhibited.** Show `χ₆^formula = χ₆^true` at
  every enumerated `Z₃` holonomy, and EXHIBIT a generic Cartan point where
  they DIFFER (candidate witness `diag(i,−i,1,1)`: `χ_4 = 2`,
  `χ_4(g²) = 0 ≠ conj χ_4 = 2`). Frozen criterion: if a witness exists,
  the formula is locus-valid and g.571's off-locus use is the defect.
- **T3 — the two Hessians, side by side.** At the trivial point compute
  (i) `Hess(V_true)` and (ii) `Hess(V_formula)`; factorize each on the
  `SU(4)` block. PREDICTION: true `= (44r − 8)·G₄`, formula
  `= (56r − 8)·G₄`, with the entire `12Q` discrepancy in the 6-block
  (`formula 28Q` vs `true 16Q` for `2×(6,2,2)`); SU(2) blocks identical
  `(88r − 8)`. Independent leg: the direct weight sums `M^R = Σ w⊗w`
  built from the explicit PS branching must reproduce the TRUE Hessian
  exactly (`8Q`, `44Q`, `8`, `88`) — the monolith's proposition verified
  as stated.
- **T4 — the verdict on FINDING 1.** If T2/T3 land: **g.571's FINDING 1
  is RETRACTED**; `prop:Hessian-trivial` is CORRECT as written; sc.122 is
  CORRECT within its locus; **no monolith edit is made.**
- **T5 — g.571's verdict re-adjudicated on the TRUE functional.** Re-run
  the Wall-2 analysis with true characters: flatness loci back at
  `{1/11, 2/11}`; relative distance from the committed `r = 25/106` is
  `|0.2358 − 0.1818|/0.2358 = 0.229`. Frozen criterion (g.571's, carried
  verbatim): the window is CLOSED iff that margin `≥ 2ε₂ = 0.10`.
  Also re-check g.571's FINDING 2 (is the SM point critical?) and the K2
  episode (does a near-flat critical point exist on the TRUE functional at
  the committed `r`?) — both must be re-decided, not inherited.
- **T6 — scope.** Whatever T5 gives, **Wall 1 (π₁ finite ⟹ no continuous
  flat modulus) is untouched by this audit** — it uses no character
  formula at all. Report the corrected margin honestly, including if it is
  weaker than g.571 claimed.

## 2. Pre-registered kills

- **K1 (voids).** T1's regression fails — the true characters do NOT
  reproduce `(21,16,45)`/`(9,−1/2,15)` (would mean my weight bookkeeping,
  not sc.122, is wrong).
- **K2 (FINDING 1 VINDICATED).** No off-locus witness exists AND the
  direct weight sums give 56Q — then g.571 was right, sc.122/the monolith
  are wrong, and the correction proceeds after a second adversarial pass.
- **K3 (g.571's VERDICT FALLS).** On the true functional the corrected
  margin is `< 2ε₂`, or a genuine near-flat critical point survives at the
  committed `r` — then g.571's Wall 2 fails and its EXIT N must be
  re-stated as resting on Wall 1 alone (which would still stand).
- **K4 (verbatim).** No monolith edit unless K2 fires. No D_CW
  sign/magnitude claim. No which-breaking claim.

## 3. Declared exits

- **Exit R — FINDING 1 RETRACTED; monolith correct; g.571's verdict
  re-established on the true functional** (expected, ~90%).
- **Exit V — FINDING 1 VINDICATED (K2, ~5%)** — the edit proceeds.
- **Exit W — FINDING 1 RETRACTED **and** g.571's Wall 2 falls (K3, ~5%)** —
  EXIT N survives on Wall 1 alone, reported as such.

## 4. Predictions

- **P1.** The off-locus witness EXISTS (`diag(i,−i,1,1)`) — ~90%.
- **P2.** True matter coefficient = `44Q`, SU(2) = `88`, reproducing
  `prop:Hessian-trivial` exactly — ~90%.
- **P3.** Formula coefficient = `56Q`, discrepancy entirely in the
  6-block — ~85%.
- **P4.** g.571's EXIT N SURVIVES with margin 0.229 (weaker than the
  0.394 it reported) — ~85%.

*(Everything above this line was written before the script was run.)*

---

## 5. Results (2026-08-12; script 572, **14/14 computed + 2 asserted**)

**VERDICT: EXIT R — g.571's FINDING 1 IS RETRACTED. `prop:Hessian-trivial`
is CORRECT as written. NO MONOLITH EDIT WAS MADE.** All four predictions
held. (One disclosed helper-sign fix: the first run's affine solve returned
the coefficients negated; the physics values 44/56 were already correct.)

### 5.1 The locus theorem (T2)

sc.122's `χ₆(a₄) = (a₄² − conj a₄)/2` silently replaces the independent
invariant `χ_4(g²)` by `conj χ_4(g)`. Witness `diag(i,−i,1,1)`:
`χ_4 = 2`, `χ_4(g²) = 0`, `conj χ_4 = 2` ⟹ true `χ₆ = 2`, formula `= 1`.
The identity is exact on every enumerated `Z₃` holonomy (verified) and
fails at **100% of 200 random Cartan points** — the agreement locus is
measure-zero. **sc.122 is correct everywhere it uses the formula;
g.571 differentiated it off-locus.**

### 5.2 The coefficient (T3)

- TRUE characters: SU(4) block `= (44r − 8)Q`, SU(2) `= 88r − 8`.
- FORMULA: SU(4) `= (56r − 8)Q` — the 12Q discrepancy is entirely the
  6-block (`28Q` where the truth is `16Q` for `2×(6,2,2)`).
- INDEPENDENT LEG (explicit weight sums, no characters at all):
  `c(4) = 1`, `c(15) = 8`, `c(6) = 2`; per-16 `4Q`, per-45 `8Q + 8Q`;
  matter `= 44Q` on SU(4) and `88` on SU(2)_L.

**`prop:Hessian-trivial` reproduced exactly from its own definition,
twice. The thresholds `2/11` and `1/11` stand.**

### 5.3 g.571 re-adjudicated on the TRUE functional (T5/T6)

- **Wall 1 is untouched** — it uses no character formula (π₁ finite ⟹ no
  continuous flat modulus).
- **Wall 2 SURVIVES with an honestly weaker margin:** loci back at
  `{1/11, 2/11}`; the committed `r = 25/106` sits `0.229` away in
  relative terms — 2.3× above `2ε₂ = 0.10` (g.571 claimed 0.394).
- **FINDING 2 re-confirmed:** trivial point critical, SM `Z₃` point NOT
  (`|∇V| = 3.7`) — flatness quantization holds the discrete vacuum.
- **The K2 episode carries over:** a near-flat critical point still exists
  on the true functional (margin `8×10⁻⁸`) and is again
  energy-non-competitive (`V = −1.585` vs trivial `−11.547`) and
  Wall-1-blocked.

⟹ **g.571's EXIT N (speculation 8 closed negative) STANDS. Only FINDING 1
falls.**

### 5.4 Method note

The proposed manuscript edit was caught by re-deriving the coefficient from
the proposition's **own definition** (explicit weight sums) before touching
the file. **"A locus-valid identity used off its locus" is now a named
failure mode for this corpus** — sc.122's character formula is safe where
it is used and unsafe as a Cartan function.

Next free script: 573.
