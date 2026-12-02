# The Hosotani transmutation probe (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

> **CORRECTION 2026-08-12 (gate 572) — READ FIRST. §7.1's "FINDING 1" is
> RETRACTED.** The claim that `prop:Hessian-trivial`'s SU(4) matter
> weight-sum is 56Q was WRONG: it came from differentiating sc.122's
> character formula `χ₆ = (a₄² − conj a₄)/2` OFF the locus where that
> identity holds (it drops the independent invariant `χ_4(g²)`; witness
> `diag(i,−i,1,1)`, and it fails at 100% of random Cartan points). The
> TRUE Hessian gives **44Q**, confirmed twice (true characters; direct
> weight sums) — **`prop:Hessian-trivial` is CORRECT as written, sc.122 is
> correct on its locus, and NO monolith edit was made.** The proposed
> correction in §7.1 must NOT be applied.
>
> **The verdict of this gate (EXIT N) STANDS**, re-adjudicated on the true
> functional in gate 572: Wall 1 uses no character formula and is
> untouched; Wall 2 survives with the corrected — and honestly weaker —
> margin **0.229** (loci back at `{1/11, 2/11}`, 2.3× above `2ε₂`) rather
> than the 0.394 claimed below; FINDING 2 re-confirmed; the K2 episode's
> adjudication carries over. See `HESSIAN_WEIGHT_AUDIT_GATE_v94.md`.

**Gate 571 — 2026-08-11**
**Certificate:** `scripts/571_hosotani_transmutation_probe.py`
**Commission:** speculation 8 of the 2026-08-11 frontier menu, user-directed:
*"two-loop CW exponent with the sc.110 exact Casimirs — one bounded probe;
the corpus computed signs (D_CW), never the ratio."* The question behind it:
can the Hosotani/Wilson-line sector generate the electroweak hierarchy
`v/Λ` by dimensional transmutation?
**Consumes:** sc.122 (`V(W)/c_B = χ_adj − r(3χ₁₆ + 2χ₄₅)`; thresholds
`8/73` (sign) and `2/11` (trivial-vacuum stability); the trivial-point
Cartan Hessian closed forms `{−32+176r, −8+44r ×2, −8+88r ×2}`; the flat
anchor `r = 1` with the "factor-few" honest band), sc.110/129/130 (the
exact-Hurwitz Casimir layer; `V_dim ~ 0.50`), the committed
`tab:Z3-enumeration` characters, g.427/562 (δ_EW: the tuning is purely
bosonic — NOT reopened, potentially re-confirmed), the standing rules.

## 0. Declared question and prior

> Does the committed Hosotani sector admit a dimensional-transmutation
> mechanism for `v/Λ` — a continuous Wilson-line direction whose one-loop
> curvature is small enough that two-loop effects set an exponentially
> displaced minimum?

Prior, disclosed: **~15–20% positive** (stated to the user before this
registration and unchanged by the machinery read). The committed one-loop
structure has O(1) depth and O(1) curvature margins; and there is a
kinematic wall the scout sharpened during the read (below). Expected exit:
the two-wall negative at ~85%.

## 1. The scouted shape: TWO walls again

- **Wall 1 (kinematic — the carrier is absent).** Transmutation needs a
  light CONTINUOUS modulus whose potential is loop-generated. On the
  committed boundary `S³/T*`, `π₁ = T*` is FINITE, so flat connections
  form the FINITE set `Hom(T*, G)/G` — there is no continuous Wilson-line
  modulus at all. Any interpolating configuration is a non-flat gauge
  field with TREE-level gradient energy `O(Λ²)`, not a loop-suppressed
  direction. (This is exactly why the corpus's own Hosotani computations
  — 115/116/122 — only ever COMPARE discrete vacua: the character
  functional on continuous `W` is a formal interpolation, not a modulus
  potential.) The committed enumeration `tab:Z3-enumeration` is that
  finite set for the canonical line.
- **Wall 2 (dynamic — even the formal direction is rigid).** Grant the
  interpolating functional anyway. Its Cartan Hessian at the trivial
  vacuum has closed-form eigenvalues `{−32+176r, −8+44r ×2, −8+88r ×2}`
  (sc.122 Part 3): the flatness loci sit at **`r ∈ {1/11, 2/11}`** —
  while the committed `r` is `O(1)` (flat anchor 1, curved estimate
  `O(1)`, honest band `[1/3, 3]`). The nearest flatness locus is ~0.45
  away in RELATIVE terms even at the pessimistic band edge; a two-loop
  relative correction is `ε₂ ≲ 0.05` for any perturbative coupling ⟹ the
  window is closed by ≥ ~9× (≥ 16× at the anchor). Producing
  `v/Λ ~ 10⁻¹⁴` would need `|r − r_flat|` tuned to ~`10⁻²⁴⁻²⁸` — some
  24+ orders below the available structure.

## 2. Frozen computations

- **T1 — regressions.** The committed characters (trivial `(21,16,45)`,
  SM `(9,−1/2,15)`); `V_dim/c_B = −12 + 109.5r` with sign threshold
  `8/73` exactly; trivial-vacuum stability threshold `2/11`; the
  trivial-point Hessian closed forms reproduced by direct second
  differentiation of the character functional on the 5-dim Cartan
  (calibrating the overall normalization `c₀ > 0`, which must be
  eigenvalue- and r-independent).
- **T2 — Wall 1, exhibited.** `|T*| = 24` finite (recomputed);
  the canonical-line hom set = the committed finite `Z₃` enumeration
  (character rows regressed); [ASSERT, named]: representations of a
  finite group into a compact Lie group are RIGID — finitely many
  conjugacy classes — so `Hom(T*, G)/G` is a finite set and no
  continuous flat modulus exists; interpolations carry tree-level
  `O(Λ²)` gradient energy.
- **T3 — Wall 2, exhibited.** The full 5×5 Cartan Hessian of
  `V(θ; r)` at (i) the trivial point, (ii) the SM `Z₃` point, and
  (iii) every continuous local minimum found by a deterministic
  40-start descent, for `r ∈ {1/3, 1, 3}` (the committed band edges and
  anchor): report the minimum |eigenvalue| in calibrated units and each
  eigenvalue's flatness locus in `r`. Criterion, frozen: the
  transmutation window is OPEN iff some critical point in the committed
  band has relative curvature margin `< 2ε₂` with `ε₂ = 0.05` (the
  generous perturbative bound, declared). Scout: every margin `≥ 0.4`.
- **T4 — the hierarchy arithmetic.** The tuning that WOULD be needed:
  `v = 246 GeV` against the committed `Λ_det ∈ [3.2, 6.4]×10¹⁴ GeV`
  (sc.122's band): exhibit the required `|r − r_flat|` for a
  transmutation-generated `v/Λ` under both quadratic and linear
  sensitivity readings — expect ~24 and ~12 orders of magnitude below
  the committed structure respectively.
- **T5 — verdict + scope.** If both walls stand: **speculation 8 CLOSES
  NEGATIVE — the Hosotani sector cannot generate `v/Λ`;** δ_EW's status
  (the EW hierarchy as a purely bosonic interface tuning, g.427/562/444)
  is re-confirmed from a third independent angle. D_CW's sign and
  magnitude are consumed, untouched; the which-breaking question
  (`r > 4/3`, sc.115/116) stays open and is NOT claimed; no monolith
  edit; no ledger-row change.

## 3. Hand scout (disclosed)

Flatness loci at trivial: `{1/11, 2/11}` (closed form). SM-point loci: not
hand-computed; expected in the same `O(0.1)` range (weight-sums scale
comparably); K2 tests the surprise. Margins at the band edge `r = 1/3`:
nearest locus `2/11` ⟹ relative distance `≈ 0.45`; at `r = 1`: `≈ 0.82`.
`ε₂ = 0.05` is generous (the committed couplings at `Λ_PS` are
perturbative; e.g. `λ(Λ_PS) = 0.0176`). Exits: N ~85%, T (prize) ~5%,
machinery ~10%.

## 4. Pre-registered kills

- **K1 (voids).** Any T1 regression fails (characters, thresholds, the
  closed-form Hessian reproduction, or `c₀` fails to be constant).
- **K2 (THE PRIZE → Exit T).** A critical point in the committed band
  with relative curvature margin `< 2ε₂` — a genuine transmutation
  candidate. Mandatory in-session adversarial follow-up before any
  claim.
- **K3 (vacuity guard).** The flatness loci do not exist (no eigenvalue
  crosses zero in `r > 0`) — the "window" framing would be empty; report
  as such.
- **K5 (verbatim).** No reopening of the D_CW magnitude calibration, no
  which-breaking claim, no δ_EW weakening claim, no monolith edit. The
  one analytic import (finite-group representation rigidity) is named
  and tallied.

## 5. Declared exits

- **Exit N — TWO-WALL NO-GO (the pre-registered negative, ~85%).**
- **Exit T — TRANSMUTATION CANDIDATE (K2, ~5%):** adversarial follow-up
  mandatory.
- **Exit 3 — MACHINERY (~10%).**

## 6. What this gate does NOT do

- It does not weaken or reopen D_CW (sign forward, magnitude
  calibrated-band — both consumed as committed).
- It does not decide the global Hosotani minimum (`r > 4/3`,
  sc.115/116 — untouched).
- It does not claim a new mechanism for the hierarchy — it closes a
  candidate one; δ_EW remains the interface datum.

*(Everything above this line was written before the script was run.)*

---

## 7. Results (2026-08-11; script 571, **18/18 computed + 1 asserted**)

**VERDICT: EXIT N — THE TWO-WALL NO-GO**, reached through a fired-and-
adjudicated K2 and with THREE findings beyond the negative. Disclosed
corrections: (i) the single-c₀ and per-eigenvalue calibrations were chart
artifacts (matrix-level factorization is the honest invariant); (ii) the
frozen scout wrongly presumed the SM `Z₃` point critical; (iii) the frozen
band followed sc.122's `r = O(1)` anchor — the corpus's DERIVED committed
value `r = 25/106` (sc.232) supersedes it and the window test was re-run
there.

### 7.1 FINDING 1 — a defect in sc.122 Part 3 / `prop:Hessian-trivial`

The trivial-point Cartan Hessian factorizes as **`(56r−8)·G₄`** (G₄ fixed,
positive, eigenvalue pattern `{1,1,4}`) on the SU(4) block — the fermion
weight-sum is **56Q, not the claimed 44Q** (falsifying exhibit: the block
vanishes at `r = 1/7` and is size-4.36 at the claimed `2/11`; hand
derivation: `3χ₁₆ → 12Q`, `2|a₄|² → 16Q`, the 6-block → `32Q − 4Q`). The
SU(2) coefficient 88 is exact (`c₂ = 1.000000`). **Every downstream
conclusion survives and strengthens:** `8/73 < 1/7` (the sign-vs-stability
ordering), and the derived `r = 25/106` clears the TRUE threshold by factor
1.65 (was 1.30). **PROPOSED monolith correction** (author decision, NOT
applied): `prop:Hessian-trivial` (~line 28393) and its citations (~24475,
24482, 24487): `44Q → 56Q`, spectrum `(56r−8)×{4,1,1} + (88r−8)×{1,1}`,
threshold `2/11 → 1/7`.

### 7.2 FINDING 2 — flatness quantization alone holds the vacuum

The SM `Z₃` point is NOT a critical point of the interpolating functional
(`|∇V| = 56` at `r = 1`): the discrete vacuum is held by Wall 1 (finite
`π₁` ⟹ discrete flat set), not by continuous stationarity. The corpus's
discrete V-comparisons are untouched.

### 7.3 The K2 episode and its adjudication (the registered follow-up)

At the committed `r = 25/106` the frozen window criterion FIRED: a critical
point with relative margin `8×10⁻⁴`. Adversarial block: (a) Newton-polished
to `|∇V| < 10⁻⁸`, margin `8.5×10⁻¹⁵` — real; (b) h-stable; identified as
**the total character-zero point** `a₄ = a_L = a_R = 0`,
`θ = (0, π, 0, 3π/2, 3π/2)`, with TWO exactly-zero directions; (c)
branch-continued over `r ∈ [0.15, 0.35]`: flat EVERYWHERE (max margin
`5.5×10⁻⁷`) — an r-INDEPENDENT exact valley of the character geometry, not
an r-tuned window; (d) NOT energy-competitive: `V = −1.585` vs trivial
`−11.547` at the committed `r`. And Wall 1 blocks any physical reading
regardless. **No transmutation candidate survives; the frozen K2 criterion
tested the formal functional's geometry without the flatness constraint —
the registration's lesson, disclosed.**

### 7.4 The verdict

- **Wall 1:** `π₁(S³/T*) = T*` finite (`|T*| = 24` recomputed) ⟹ flat
  Wilson moduli form the committed finite enumeration; no continuous
  carrier; interpolations cost tree-level `O(Λ²)`.
- **Wall 2:** at the committed `r = 25/106` the vacuum-relevant curvature
  is rigid — the corrected loci `{1/11, 1/7}` sit 0.394 away in relative
  terms (~4× above `2ε₂`), band margins 0.25; the hierarchy would need
  11–23 orders of tuning (`|r − r_flat| ≲ 8×10⁻¹³` linear,
  `6×10⁻²⁵` quadratic, vs the actual 0.093).

**Speculation 8 CLOSES NEGATIVE. δ_EW is re-confirmed as a purely bosonic
interface tuning from a third independent angle.** D_CW sign/magnitude
untouched; which-breaking (`r > 4/3`) untouched. The frontier menu is now
FULLY adjudicated (1–8 all closed, half-true, or parked-behind-named-
postulates). Next free script: 572.
