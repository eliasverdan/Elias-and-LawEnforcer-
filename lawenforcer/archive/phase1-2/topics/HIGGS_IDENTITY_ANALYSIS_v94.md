# What *is* the Higgs field? — the metric-section VEV vs the ν-field doublet (v94)

> **Status refinement (SC260):** the universality calculations below do not
> complete a physical Wilsonian match.  They insert the heavy--light coupling
> and the map \(C(w)=1-|\rho|^2/(wd)\), while the monolith's trace operator and
> SC136 use different interaction structures.  Gate 5 also excludes the
> wrong-sign trace scalar as a microscopic particle.  Therefore
> \(\Delta\lambda_{\rm tr}=(31/36)\log(189)/(16\pi^2)\) and the associated
> Higgs mass are conditional matching hypotheses, not forward predictions.
> The numerical and spectral checks below remain useful as tests of that
> hypothesis.

**Research report, 2026-06-28.** Companion to `CONTINUOUS_SECTOR_PARTITION_v94.md`
and `PROGRAMME_STOCKTAKE_v94_CURRENT.md`. New scripts this session: **131**
(identity test), **132** (mass partition), **133** (Wilsonian |H|⁴), **134**
(de-note protection), **135** (hierarchy verdict), **136** (closing the
conformal-weight-four universality), **137** (the one-loop `c₃` —
non-universality made airtight). All pass (66 checks: 18/9/11/7/6/8/7),
numbered to sit beside the committed `01–130`.

The continuous **scale** sector closed by *identifying the right object* (the Casimir
`ζ(−1/2)`, not the log-determinant `ζ′(0)`; scripts 129/130). This report applies the
same discipline to the Higgs: the central question was conceptual — *what is the
propagating 125 GeV scalar?* — and it is now settled, with quantitative consequences
for `m_H`, the EW hierarchy, and the `HiggsHierarchyNote` dependence.

---

## 0. Headline

> **The split is real: the metric-section VEV and the ν-field doublet are TWO
> distinct fields, not the H/H̃ halves of one complex doublet (script 131).** The
> metric Higgs lives in the SO(10) **vector 10**; the ν Higgs in the **spinor 16** —
> inequivalent representations, with both composite-lock channels forbidden. The
> brief's rank-1 "illusory split" hypothesis is **falsified**. The propagating Higgs
> is unambiguously the **ν-field doublet** `(1,2)₋₁/₂`; the metric section is a
> non-propagating order parameter coupled to it by the standard SO(10) `16·16·10`
> Yukawa (the metric VEV is the ν's *mass source*, not its other half).
>
> With the field fixed: **`m_H ≈ 125–126 GeV` is a forward prediction of the boson
> mass given `v = 246`.** The one un-rigorous step — that the conformal-weight-four
> |H|⁴ matching is field-agnostic — is now **closed (scripts 136 + 137)**: the Weyl
> weight is a spacetime property (4 for any scalar's |H|⁴), the coefficient 31/36 is
> fibre data (field-independent), and — the airtight part — the *entire* one-loop
> potential scales as `e⁻⁴ᵗ` (weight 4, verified to machine precision), so the leading
> trace-mode coupling is conformal for gauge *and* `16·16·10` fermion loops alike. The
> non-universal contamination is pushed to Planck/Yukawa-suppressed channels (`ε ≤
> M_τ/M_Pl ≈ 8×10⁻⁴`), giving `Δλ ≲ 2×10⁻⁸` — a **shift in `m_H` of ~10⁻⁵ GeV**, below
> its ±2 GeV uncertainty by five orders. **The EW hierarchy remains an irreducible
> ~6.5-order tuning** (forward-improved from the quoted ~7.5 by the lower forward
> `M_KK`) — *not* a forced ratio and *not* a clean no-go.

---

## 1. The verdict on identity (Deliverable 1) — TWO fields

**Result (script 131, 18/18): the H-identity hypothesis is falsified as a literal
single-field identity, and as a composite lock.**

### 1A. The two objects sit in inequivalent SO(10) representations

| Object | Lives in | SU(5) slot | Higgs doublet | Role |
|---|---|---|---|---|
| metric section `σ_g` | **vector 10** (`R⁴₋ ⊂ 10`) | `5` | `(1,2)₊₁/₂` | order parameter (geometry) |
| ν-field doublet | **spinor 16** (untwisted) | `5̄` | `(1,2)₋₁/₂` | propagating scalar |

The metric R⁴₋ = `(2,2)` of `SU(2)_L×SU(2)_R` is the SO(4) **vector**, i.e. part of
the SO(10) vector `10`. The ν-field is the chiral fibre **spinor** `16`; its untwisted
zero mode is the `5̄` of SU(5) (`prop:nu-splitting`). The `10` and `16` are
inequivalent irreps (different dimension **and** different `Z₄` N-ality, 2 vs 1), so
there is **no Spin(6,4)-equivariant linear map** between them: they cannot literally be
one field.

### 1B. The opposite-hypercharge "clue" is necessary but not sufficient — and is a partial misreading

The metric `(1,2)₊₁/₂` and the ν `(1,2)₋₁/₂` do carry the **H and H̃ quantum numbers**.
But:

- The metric `R⁴₋ = (2,2)` is a **real 4-dim** multiplet = *already one complex
  doublet's worth*, containing **both** `(2)₊₁/₂` and `(2)₋₁/₂`. (The brief and Step 11
  quote only the `(2)₊₁/₂` VEV component; the full object carries both hypercharges.)
- The ν light `(2)₋₁/₂` is a **complex doublet**, also 4 real d.o.f. — a full doublet
  by itself, containing its own charge-conjugate `H̃`.
- So neither is the "missing half" of the other. They are **two whole doublets**, not
  two halves — at most a 2HDM-like or order-parameter-plus-scalar structure.

### 1C. No geometric map identifies them — both composite channels are forbidden

The brief asked for a geometric involution (trace-reversal `T`, σ-parity, or the χ–ν
map). None works:

- **Trace-reversal / σ-parity** act *within* the metric (vector) sector; they do not
  reach the spinor.
- **Composite `⟨νν⟩`:** `16⊗16 = 10 ⊕ 120 ⊕ 126` *does* contain the vector (allowed by
  the centre), so a composite metric is *a priori* possible. But the light-ν bilinear
  has the **wrong quantum numbers**: `(2)₋₁/₂ ⊗ (2)₋₁/₂ = (3)₋₁ ⊕ (1)₋₁`, hypercharge
  `Y = −1`, never a `(2)₊₁/₂` doublet (convention-free SU(2)×U(1)_Y obstruction).
  The U(1)_X sharpening confirms it: light-ν `5̄` has `X = −3`, so `⟨νν⟩` has `X = −6`,
  while the metric vector's doublets have `X = ∓2`; `−6 ∉ {±2}`.
- **Composite `⟨ν̄ν⟩` (the χ–ν channel):** `16⊗16̄ = 1 ⊕ 45 ⊕ 210` contains **no
  vector 10 at all** (centre class 0). It sources the `45` adjoint — exactly
  `thm:chi-nu-reduction`, which feeds the gauge connection, **not** the metric Higgs.

### 1D. What *does* link them: a coupling, not an identity

`10⊗16 = 16̄ ⊕ 144̄`, and `16·16·10` is an SO(10) singlet — the **standard SO(10)
10-Higgs Yukawa**. So the metric VEV gives the ν-doublet a **Dirac mass**: the metric
is the ν's *mass source*, not its conjugate half. The coupling is tree-protected
(`V_tree = 0`), so it does **not** transmit the Planck-scale metric VEV to the ν mass.

This is precisely the **composite-Higgs / pNGB two-object picture** that the monolith's
own `rem:hierarchy-anatomy` already names — now *derived* (the split is real and
representation-theoretically forced), with the "illusory single field" alternative
ruled out.

> **A textual finding that should be fixed.** The symbol `v̂` is **overloaded**:
> `thm:EW`/`eq:vhat-decomp` define it as the **metric-section** VEV in `R⁴₋`, while
> `sec:nu-seesaw` (`eq:seesaw-matrix`, L24836) uses `v̂ = ⟨ν⟩` as the **ν-field** VEV
> "at the electroweak scale." The framework has not decided which field carries
> 246 GeV. The honest resolution (below): the **propagating 246-GeV VEV is `⟨ν⟩`**;
> the metric section provides the algebraic *direction*, not the dynamical EW scale.

---

## 2. The mass partition (Deliverable 2) — an open tuning, quantitative

**Result (script 132, 9/9): the bare ~10⁸ GeV vs physical 125 GeV "gap" conflates two
different quantities; once disentangled, the genuine residual is a ~6.5-order tuning,
not a forced ratio.**

### 2A. The disentanglement (the key sharpening)

- **`m_soft`** — the one-loop (Hosotani/Casimir) **mass parameter** of the ν-doublet,
  `~ √0.35/(4π)·M_KK`. With the **forward** `M_KK = M_3 = 5.61×10⁹ GeV` this is
  `m_soft ≈ 2.64×10⁸ GeV` — the "~10⁸" candidate, recomputed with the forward scale.
- **`m_H = 125 GeV`** — the physical **boson mass** = curvature of `V` at the EW
  minimum = `√(2λ) v`. It is set by `(λ, v)`, **not** by the mass parameter. The
  corresponding mass parameter is `|μ| = m_H/√2 ≈ 88.5 GeV`.

So the EW hierarchy ("why is `|μ| ≈ 88 GeV`, not `~2.6×10⁸`?") and the value of `m_H`
("is `λ` forward?") are **logically separate**. The brief's "bare 10⁸ vs physical 125"
gap conflates the mass parameter scale with the boson mass.

### 2B. The ζ-object check (the methodological lesson) — *no rescue*

`Λ_det` looked calibrated only because scripts 106/107 used the log-determinant
`ζ′(0)` where the vacuum energy is the Casimir `ζ(−1/2)` (129/130). Is the ν mass a
victim of the same wrong object? **No.** The Hosotani mass `m² = V″_CW(0)` is a
convergent Casimir-class (`ζ(−1/2)`/Bernoulli) sum already — the right object. There
is **no analogue of the log-det→Casimir correction** to shrink it. The `~10⁸ GeV`
bare scale is **genuine**.

### 2C. The gap and the forced-ratio test

- Mass-parameter gap: `m_soft/|μ| ≈ 2.98×10⁶` (**~6.5 orders**), equivalently
  `v_pred/v_obs ≈ 2.98×10⁶`. *Forward improvement:* the monolith quotes ~7.5 orders
  using `M_KK ~ 10¹⁰–10¹³`; the forward `M_3 = 5.61×10⁹` lowers it to **~6.5**.
- Required suppression `S = |μ|/m_soft ≈ 3.35×10⁻⁷ = e^{−14.91}`. The closest clean
  forward invariant is `e^{−57/4} = e^{−14.25}` — but it **misses by a factor ~2**,
  and has no mechanism linking the anomaly stationary point to the Higgs mass. Not a
  forced ratio.

---

## 3. `m_H` status (Deliverable 3) — forward given `v`, universality now closed to ppm

**Result (scripts 133 + 136 + 137, 11/11 + 8/8 + 7/7): the Morse-trace |H|⁴ threshold
transfers to the ν-field, and the universality that licenses the transfer is closed —
the one-loop trace coupling is conformal to machine precision, with non-universality
computed at `Δλ ≤ 2×10⁻⁸` (a ~10⁻⁵ GeV shift in `m_H`); `m_H` is upgraded from
"assertion for the wrong field" to a forward boson-mass prediction given `v`.**

The Morse-trace threshold `Δλ_tr = (31/36)·log 189/(16π²) = 0.0285835` is derived for
the **metric** trace mode ("the trace mode is the conformal metric scaling direction,
and |H|⁴ is a local metric density of conformal weight four," L19954). The propagating
Higgs is the ν-field — so this is computed for the wrong field.

**The resolution.** "Conformal weight four" is a **Weyl-weight** statement, and `|H|⁴`
has Weyl weight 4 for *any* complex scalar — the metric Higgs or the ν Higgs alike.
The trace mode is the Weyl/conformal scaling direction; its coupling to a dimension-4
scalar density is fixed by that weight, hence **field-agnostic**. The depletion
coefficient `31/36 = 1 − |ρ|²/(4d)` is **fibre-Plancherel data** (`d=9, |ρ|²=5`) — a
property of the trace determinant's regularisation, the *same* for any `|H|⁴` it
renormalises. The only non-universal ν–trace coupling (the `16·16·10` Yukawa) is
**tree-protected**, so the leading coupling is the universal conformal one.

- The threshold has the genuine **Wilsonian form** `(C_tr/16π²)·log(M_tr²/Λ²)` with
  `M_tr²/Λ² = Δ_W = 189` (a heavy trace mode at the Witten gap); the convention stress
  test (harmonic gap 135 / unit coefficient) confirms only `189 × 31/36` closes the gap.
- The **script-30 T10 obstruction** (`λ = 0.0176` reached at `~3×10⁷ GeV` vs
  `Λ_det ~ 7.5×10¹⁴`) is genuinely bridged by the threshold (a real local determinant
  contribution, not gauge running), and is **robust to the forward `M_KK` update**:
  both `Δλ_tr` and the target `0.0176` are scale-independent, so the `μ_M ~ 10¹³` vs
  `M_3 ~ 5.6×10⁹` tension does not undo the closure.

### 3A. Closing the universality (scripts 136 + 137, 8/8 + 7/7)

The "conformal-weight-four universality" is no longer an assertion. Four facts, each of
which could have failed:

1. **Wilsonian structure.** A two-cutoff extraction of the Euclidean bubble gives the
   log slope `1/16π²` to 5 significant figures; the matching log is `log Δ_W = log 189`
   (the heavy trace mode at the Witten gap). The threshold has the genuine form
   `(C/16π²)·log(M_tr²/Λ²)`.
2. **Weyl weight is a *spacetime* property.** Any 4D canonical scalar has Weyl weight
   `−1`, so `|H|⁴` has weight 4 — *identically* for the metric Higgs (internal vector
   `10`) and the ν Higgs (internal spinor `16`). The internal origin is irrelevant to
   the spacetime Weyl weight; the trace mode (the Weyl direction) couples by that weight.
3. **The coefficient is field-independent.** `C(w) = 1 − |ρ|²/(w·d)` with `w = 4` (the
   quartic's weight), `d = 9`, `|ρ|² = 5` → `31/36`. None of these is field-specific (a
   `w=2` operator would get `13/18` — weight matters, field does not).
4. **The non-universal channel is negligible — now computed (script 137).** The leading
   result is a *theorem*: the entire one-loop Coleman–Weinberg/Hosotani potential is a
   dimension-4 density whose only scale is the τ-dependent compactification scale
   `M_KK(τ) = M_KK⁰ e⁻ᵗ`, so `V_CW ∝ e⁻⁴ᵗ` — **exactly Weyl weight 4** (verified from the
   Hosotani mode sum to machine precision: doubling `1/R` scales `V` by `2⁴=16.0000`).
   Since fermion masses also scale conformally (`m_ψ ∝ eᵗ`), the `16·16·10` fermion loop
   is conformal too. **So there is *no* non-universal trilinear at one loop.** The genuine
   non-universal `c₃` is pushed to: (A) Planck-scale Weyl-breaking, `ε ≡ c₃ⁿᵒⁿ/c₃ᵘⁿⁱᵛ ~
   M_τ/M_Pl ≈ 8.4×10⁻⁴` → `Δλ ≈ 2.0×10⁻⁸`; (B) the `16·16·10` Yukawa loop (conservatively
   Λ-scale fermions), `ε ≈ 6×10⁻⁴` → `Δλ ≈ 1.0×10⁻⁸`; (C) the Wilson radiative cross-term,
   `Δλ ≈ 7×10⁻¹⁸`. The worst, `Δλ ≈ 2×10⁻⁸`, shifts `m_H` by **~10⁻⁵ GeV** — below the
   ±2 GeV (m_t/3-loop) uncertainty by five orders.

**Status.** `m_H ≈ 125–126 GeV` is a **forward prediction of the boson mass given
`v = 246`**, resting on: (i) field = ν [settled, §1]; (ii) `λ(Λ) = 0` [de-noted, §4];
(iii) conformal-weight-four universality [**closed, §3A**: the former "minimal-coupling
residual" is now a *computed* Planck-suppressed bound `ε ≤ M_τ/M_Pl ≈ 8×10⁻⁴`, shifting
`m_H` by ~10⁻⁵ GeV — no assumption survives at the m_H precision level]; (iv) `v = 246`
[input; the open tuning, §2/§5]. Net: a **genuine upgrade** — `m_H` now sits on the same
footing as the forward ratios (GJ, `δ_CKM`): a forward boson-mass prediction whose only
free input is the EW scale itself.

---

## 4. Honest ledger (Deliverable 4)

### 4A. De-noting the protection (script 134, 7/7)

`V_tree = 0`, `ξ = 0`, and the Hosotani mass `m_H² ~ g²N_F/(16π²R²)` — currently
attributed to `HiggsHierarchyNote` (Thms 5.1, 6.1; 13 cites) — are **reproduced from
in-repo geometry**:

- The fibre `GL(4,R)/O(3,1)` is a **Riemannian symmetric space** (Cartan decomposition
  verified) with **covariantly constant, field-independent** curvature `R_F = −36`
  (re-derived via the Ambrose–Singer curvature + DeWitt metric, matching script 108).
- `V_tree = 0`: the spectral-action potential is built from curvature invariants, which
  are field-independent on the symmetric space (`dR_F/dφ = 0`) → flat along the Higgs
  (coset) direction.
- `ξ = 0`: the `ξ R_X |φ|²` term needs a φ-dependent fibre-curvature coupling to the
  base Ricci; `R_F` is field-independent, so none is generated.
- Hosotani mass: the flat direction is lifted only at one loop by the Wilson-line
  Coleman–Weinberg potential (a convergent Casimir sum), giving `m_soft ≈ 2.6×10⁸ GeV`.
- Kinetic (Thm 3.1) = `prop:nu-propagates` (in-repo); quartic (Thm 4.1) = scripts
  59/60/133 (in-repo).

**So the `HiggsHierarchyNote` dependence for the Higgs protection is removed.** The
conformal-weight-four universality that was the last un-rigorous step is now closed
(§3A, scripts 136 + 137): the one-loop trace coupling is conformal to machine precision,
and the residual non-universality is a computed Planck-suppressed bound shifting `m_H` by
~10⁻⁵ GeV.

### 4B. Stratified ledger

| Item | Status | Basis |
|---|---|---|
| Field identity: metric ≠ ν (two fields) | **FORWARD (settled)** | rep theory, script 131 |
| Propagating Higgs = ν-doublet `(1,2)₋₁/₂` | **FORWARD** | `prop:nu-splitting`, `prop:nu-propagates`, 131 |
| `V_tree = 0`, `ξ = 0` (tree protection) | **FORWARD; de-noted** | symmetric space + `R_F=−36`, script 134 |
| Hosotani bare mass `~2.6×10⁸ GeV` | **FORWARD; de-noted** | one-loop Casimir, script 134 |
| Morse-trace `Δλ_tr = 0.02858` | **Layer-A** | scripts 59/60 |
| `m_H ≈ 125–126 GeV` | **FORWARD given `v`** | field-agnostic threshold (133/136) + `λ(Λ)=0` (134) + `v=246` |
| Conformal-weight-four universality | **CLOSED (airtight)** | scripts 136 + 137 — `V_CW∝e⁻⁴ᵗ` exactly; residual `Δλ≤2×10⁻⁸` (δm_H~10⁻⁵ GeV), a computed Planck bound |
| EW hierarchy (smallness of `v`) | **OPEN TUNING (~6.5 orders)** | scripts 132/135 |

### 4C. Is the EW hierarchy a clean no-go or a closable forced ratio? — *neither* (script 135, 6/6)

A three-way verdict:

- **Not a forced ratio.** A lattice scan over the framework's forward invariants finds
  **18 matches within 5%, 7 within 2%, 3 within 1%** of the target `S ≈ 3.35×10⁻⁷`.
  Numerical proximity is therefore *meaningless without a mechanism* (the
  anti-numerology guard). And no mechanism reaches it: the four bridges
  (McKay scalar seesaw, conformal SU(4) sequestering, instanton suppression,
  Hartle–Hawking BC) all fail for calculable reasons. The genuine forced invariants of
  the programme (`n_gen = disc(E₆) = 3`, `δ_CKM = arccos(1/3)`, `M_X = √189 Λ`,
  `M_3 = √135 e^{−57/4} Λ`) have **derivations**, not fits — `S` has none.
- **Not a clean no-go.** Unlike the **CC magnitude** — which is the structurally
  discarded `Λ¹⁰` absolute trace, with an impossibility proof (script 126) — the ν mass
  parameter is **computable** (`m_soft`); the smallness is unexplained but not shown
  inaccessible.
- **Verdict: an irreducible OPEN TUNING** — the honest residual, with a status strictly
  more hopeful than the CC-magnitude no-go. The `ξ = 0` protection (FORWARD) shields it
  from the *quadratic* UV; the *finite* residual is untuned.

---

## 5. Falsifiable consequences (Deliverable 5)

- **A second Higgs-like sector is predicted, not optional.** The framework is
  effectively a **two-doublet** structure: a heavy/order-parameter doublet (metric
  `10`, with both `(2)₊₁/₂` and `(2)₋₁/₂`) and the light propagating doublet (ν `5̄`,
  `(2)₋₁/₂`). The `(2)₊₁/₂` partner of the ν-sector sits in the **twisted `5` of the
  16**, at `M_GUT` — a heavy colour-singlet doublet (the "down-type" partner). Its
  existence and `M_GUT` mass are a forward statement of the field assignment.
- **The propagating Higgs is a scalar in the matter `16`** (a `5̄` "slepton-like"
  doublet), coupled to the metric `10` by the SO(10) `16·16·10` Yukawa. This *is* the
  standard SO(10) up-type/Dirac-neutrino Yukawa channel — a sharp structural prediction
  tying the Higgs to the same operator that gives Dirac masses.
- **`m_H` and the coupling-splitting `Δ ≈ 3.9` are linked** (`rem:hierarchy-anatomy`):
  both live in the non-perturbative remainder of `D_Y²` near `Λ`. A first-principles
  non-perturbative spectral action would predict *both* — and the conformal-weight-four
  universality (§3A, now closed: scripts 136 + 137) is the bridge that lets the trace-mode
  threshold speak for the ν quartic.
- **The forward `m_H` chain:** `m_H = √(2λ) v` with `λ(Λ)=0 ⊕ Δλ_tr` → `λ(M_t)≈0.263`
  → `m_H = 126 ± 2 GeV` (NNLO → ~125), **independent of the forward `Λ_det`/`M_KK`
  update** (the threshold and target are scale-independent). A measured shift of the
  high-scale ledger does *not* move `m_H` at this precision — a consistency test.

---

## 6. Feedback to the monolith (recommended edits)

1. **`cor:no-Higgs` / Step 17 / `rem:hierarchy-anatomy`:** upgrade the "two objects"
   remark to the *derived* statement — metric (vector `10`) and ν (spinor `16`) are
   inequivalent reps; the single-field/composite-lock identifications are
   representation-theoretically **ruled out** (script 131); the surviving link is the
   `16·16·10` Yukawa (metric = ν mass source).
2. **Resolve the `v̂` overloading** between `thm:EW` (metric VEV) and `sec:nu-seesaw`
   (`v̂ = ⟨ν⟩`): the propagating 246-GeV VEV is `⟨ν⟩`; the metric section provides the
   algebraic direction/order parameter, not the dynamical EW scale.
3. **`prop:higgs-mass` / `rem:near-critical`:** restate `m_H` as a forward boson-mass
   prediction given `v`, resting on the **conformal-weight-four universality** (the
   field-agnostic Weyl-weight claim, scripts 133 + 136, closed to ppm), now applied to
   the **ν-field** quartic — not the metric. Cite the `λ(Λ)=0` de-noting (script 134).
4. **`prop:higgs-morse-trace-threshold` (proof, L19954):** replace "the Higgs quartic
   is a local metric density of conformal weight four" with the field-agnostic
   Weyl-weight argument; note the depletion `31/36` is fibre-Plancherel data, universal
   to any `|H|⁴`; cite scripts 136 + 137 (the Wilsonian matching, the `V_CW∝e⁻⁴ᵗ`
   conformal-scaling theorem, and the computed `Δλ ≤ 2×10⁻⁸` non-universality bound).
5. **Step 15 / `rem:hierarchy-status` / `rem:hierarchy-anatomy`:** cite scripts 134
   (de-noting `HiggsHierarchyNote` Thms 3.1/4.1/5.1/6.1) and 132/135; update the
   residual hierarchy to **~6.5 orders** (forward `M_KK`) and label it explicitly an
   **open tuning** — not a forced ratio, not a clean no-go.

---

## 7. One-line bottom line

*The propagating 125 GeV Higgs is the **ν-field doublet** (a scalar in the matter `16`);
the metric section is a **separate** non-propagating order parameter (the SO(10) vector
`10`) coupled to it by the `16·16·10` Yukawa — the two are **not** one field. With the
field fixed, the conformal-weight-four universality is **closed** (scripts 136 + 137:
the one-loop trace coupling is conformal to machine precision; residual `Δλ ≤ 2×10⁻⁸`,
`δm_H ~ 10⁻⁵ GeV`), so **`m_H ≈ 125 GeV` is a forward boson-mass prediction given
`v=246`**, the Higgs protection is **de-noted**, and the EW hierarchy is an honest
**~6.5-order open tuning** — weaker than the CC-magnitude no-go, stronger than a fit.*
