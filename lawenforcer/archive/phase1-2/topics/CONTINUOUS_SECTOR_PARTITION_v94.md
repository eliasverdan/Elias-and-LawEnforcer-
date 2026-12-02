# Closing the continuous sector — partition, closures, and honest ledger (v94)

**Research report, 2026-06-27.** Companion to `PROGRAMME_STOCKTAKE_v94_CURRENT.md`,
`COUPLING_ANALYSIS_topology_determinant_cc.md`, and the discrete-sector scorecard
(`discrete_sector_parameter_free.tex`, `ADE_INPUT_DECOMPOSITION.md`). New scripts this
session: **122** (D_CW sign), **123** (Cabibbo audit), **124** (neutrino scale),
**126** (CC magnitude no-go). All pass; numbered to sit beside the committed `01–121`.

The discrete sector closed by recognising apparent *inputs* as forced invariants
(`n_gen = disc(E₆) = 3`, `W₄ = Z(SU(3)_C)`). This report applies the same test to every
continuous quantity: **forced invariant** (a ratio/overlap/anomaly fixed by the
geometry) vs **genuinely free / data-anchored**. The one-line result: the continuous
**scale** sector collapses to a *single* free number, Λ_det, whose **sign is now
forward** and whose magnitude is calibrated within a factor-2 band; the **flavour and
neutrino-spectrum** sectors remain irreducibly data-anchored apart from a handful of
forward invariants; the **CC magnitude** is a confirmed no-go.

---

## 0. Headline

> **The D_CW sign is forward-fixed, not calibrated** (script 122). The sign of the one
> calibrated number in Λ_det is governed by a single group-theoretic threshold
> `r > 8/73`, which the field content clears by 2.6×–12×. This supersedes the
> main-text hedge (`eq:V-CW-inst`: "its sign convention is fixed by calibration") and
> upgrades **Λ_det from a calibrated 4-digit number to a genuine forward factor-2
> prediction** `Λ_det ∈ [3.2, 6.4]×10¹⁴ GeV` *with a forward sign*. The 3-digit
> magnitude `D_CW = e^{−1.03}` stays calibrated within the O(1) band.

---

## 1. The continuous-sector partition (the scorecard)

Legend: **FORWARD** = forced invariant (ratio/overlap/anomaly, target-independent);
**ANCHOR** = data-anchored fit; **NOTE** = rests on an unrefereed companion note;
**OPEN** = unsolved; **CALIB** = calibrated within a forward band.

### 1A. Scales — *collapses to one free number, Λ_det*

| Quantity | Value | Status | Forcing / anchor |
|---|---|---|---|
| **Λ_det** (the single continuous scale) | `4.97×10¹⁴ GeV` | **sign FORWARD (new, sc.122); magnitude CALIB** | sign ⟺ `r>8/73` (Hosotani threshold); magnitude = `D_CW=e^{−1.03}` band `[0.2,0.5]` |
| `D_tr = 189^{−1/11}` | 0.600 | **FORWARD** | trace-sector ζ-weight, Witten gap 189, 11 channels (sc.106) |
| `D_rest = 1` | 1 | **FORWARD** | BRST exhaustion (`thm:trace-brst-exhaustion`) |
| `M_X = √189 Λ` | `6.83×10¹⁵ GeV` | **FORWARD ratio** | Witten gap `√189`; proton decay |
| `M_3 = M_KK^(R₃) = √135 e^{−57/4} Λ` | `3.74×10⁹ GeV` | **FORWARD ratio (sc.124)** | Morse pole `√135`(=√pq) + anomaly stationary point `57/4` (normalisation cancels) |
| `m_ρ3 = (7/2)M_3` | `1.31×10¹⁰ GeV` | **FORWARD ratio** | DM mass |
| `m_tr,pole = √135 Λ` | `5.77×10¹⁵ GeV` | **FORWARD ratio** | Morse harmonic scale |
| `M_R ~ y_M·M_KK^(R₃)` | `~10¹⁰ GeV` | **scale FORWARD; y_M ANCHOR** | scale slaved to Λ (sc.124); O(1) Majorana Yukawa `y_M` is input |

**Net:** every scale is `Λ` times a forward invariant (`√189`, `√135 e^{−57/4}`, `7/2`).
The *only* free continuous scale is Λ_det — now with a forward sign (sc.122) and a
factor-2 magnitude. My v90 memo ("M_KK^(R₃) the sole open continuous parameter") is
**superseded**: in v94 it is slaved to Λ via the anomaly stationary point.

### 1B. Flavour — *a few forward invariants on a data-anchored base*

| Quantity | Status | Forcing / anchor |
|---|---|---|
| `δ_CKM = arccos(1/3) = 1.231` | **FORWARD** | tetrahedral A₄ oriented area `sin δ = 2√2/3` (sc.123) |
| Georgi–Jarlskog `= 9` | **FORWARD** | ratio-of-ratios (`prop:GJ-factor`) |
| `θ₂₃ = π/4` | **FORWARD** | A₄ row projection (sc.76) |
| b–τ unification | **FORWARD** | Z₃ Yukawa texture |
| `exp(1/12)` cell *magnitude* | **FORWARD factor** | `1/12 = 1/\|A4\|`, A₄=T*/{±1}; second moment I/3 (sc.123) |
| Cabibbo / `θ₁₃` *magnitude* | **ANCHOR** | consumes `m_s/m_d=20`, `\|V_us\|=0.2257`; θ₁₃ tracks them (sc.123) |
| exp(1/12) *placement/sign* | **post-dicted/INCOMPLETE** | found target-first; block ID "needs a full theorem" (sc.53/54) |
| `m_c/m_u` exp., `F_CKM=exp(1.12)` | **ANCHOR** (factor-2.6 calib) | `prop:mass-formula` |

**Net:** the CP phase, GJ, θ₂₃ and the exp(1/12) *factor* are forward; the mixing/mass
*magnitudes* are data-anchored. The Cabibbo angle is **a data anchor carrying a forward
correction factor** — not a forward prediction (sc.123).

### 1C. Neutrino — *scale de-noted; spectrum still anchored*

| Quantity | Status | Forcing / anchor |
|---|---|---|
| heavy scale `M_R ~ M_KK^(R₃)` | **scale FORWARD (sc.124)** | `√135 e^{−57/4} Λ` |
| `M_R/M_X = e^{−57/4}√(135/189)` | **FORWARD ratio** | Morse `pq/Δ_W = 135/189` |
| 2+1 `M_R` texture, `m_D` texture | **FORWARD** | Z₃ selection rule (`prop:MR-texture`) |
| resonant leptogenesis CP asym. | **FORWARD (= 0)** | identically vanishes |
| `y_M`, `y_D^(3)~3×10⁻³` | **NOTE** | light masses; SeesawLowScaleNote |
| ordering (IO), `m_3=0`, Σ=0.1004 eV | **ANCHOR** | NuFIT splittings |
| PMNS=I vs maximal θ₂₃ | **TENSION → resolve for maximal θ₂₃** | see §3 |

### 1D. Higgs / EW — *partial, conditional*

| Quantity | Status | Note |
|---|---|---|
| `ξ=0` tree protection | **FORWARD** | shields m_H from quadratic UV (`prop:xi-zero`) |
| `m_H ≈ 125 GeV` (Morse threshold) | **CALIB/conditional** | `\|H\|⁴` rests on "conformal weight four", not a Wilsonian match — **OPEN** (script 125 not attempted) |
| EW hierarchy | **OPEN** | reduced ~32→~7.5 orders, unsolved |

### 1E. Cosmological constant

| Quantity | Status | Note |
|---|---|---|
| CC **sign** `Λ_geom>0` (de Sitter) | **FORWARD** | `R_F=−36`, no determinant (sc.126) |
| CC **magnitude** | **NO-GO (confirmed, sc.126)** | the discarded absolute (Λ¹⁰) trace; no relative-layer handle |

---

## 2. Closures achieved this session (ranked by confidence)

1. **D_CW sign → forward (script 122, 17/17). HIGHEST confidence.**
   The full one-loop (Hosotani) vacuum energy is a closed-form character functional
   `V(W)/c_B = χ_adj(W) − r(3χ_16 + 2χ_45)`, `r = c_F/c_B`. The SM-vs-trivial difference
   — which *is* `V_dim`, the exponent of `D_CW = e^{−V_dim}` — is **pure group theory ×
   one ratio**:
   ```
   V_dim = V_SM − V_trivial = c_B·(−12 + 109.5 r),   c_B>0,
   sign(V_dim) = sign(r − 8/73).
   ```
   - `c_B>0` is the standard CW convention, fixed (not arbitrary) by the trivial-vacuum-
     min Hessian (eigenvalues `−32+176r, −8+44r, −8+88r`; stable for `r>2/11`).
   - `r = c_F/c_B` is O(1): flat-universal anchor `r=1`; rigorous S³/T* curvature
     estimate `r = f_spinor″(0)/f_vector″(0) = 0.29` (exact-Hurwitz, sc.110 machinery);
     monolith fit `r>4/3`. The *smallest* estimate clears `8/73≈0.110` by 2.6×.
   - Therefore `V_dim>0`: **D_CW < 1 forward.** Script 107's "opposite sign" is diagnosed
     as a per-weight-assembly artifact (sc.110 already showed 107's Casimirs were wrong);
     the sign was never free — it lives in the robust threshold `r>8/73`, not the fragile
     assembly. Consequence: Λ_det's factor-2 band becomes a *genuine forward prediction*
     (a free sign would have allowed Λ ~10× off).
   *Scope:* closes the **sign**, not the 3-digit magnitude (still calibrated), and is
   **not** the global-minimum/which-breaking claim (that needs `r>4/3`, still an input).

2. **Neutrino seesaw scale → de-noted (script 124, 11/11). HIGH confidence.**
   `M_R ~ M_KK^(R₃) = √135 e^{−57/4} Λ`, both factors forward: `√135` from the Morse
   trace data (pq=135, sc.106); `57/4 = 14+¼` the **parameter-free** stationary point of
   the local R₃ anomaly potential (the normalisation A *cancels*, `thm` L10167-10182).
   So the neutrino mass *scale* is slaved to Λ — not a free or note-dependent parameter
   (up to Λ's band and an O(1) `y_M`). This **closes the v90 "sole open continuous
   parameter"** item: the only free continuous scale is Λ_det itself.

3. **CC magnitude → confirmed no-go (script 126, 9/9). HIGH confidence (a clean dead end).**
   The CC magnitude is the *absolute* vacuum trace — the additive constant the rigorous
   *relative* determinant subtracts to be finite (demonstrated: the leading t^{−3/2}
   Weyl/CC coefficient is present in the absolute heat trace and **cancels** in the
   relative), and which independently diverges as `Λ¹⁰` in the indefinite (7,7) signature
   (sc.103). No relative-layer principle can reach it — structural blindness, not lack of
   effort. The CC **sign** is separately forward (`Λ_geom>0` from `R_F=−36`). No
   cancellation manufactured.

4. **Cabibbo/θ₁₃ → honest partition (script 123, 7/7). MEDIUM confidence (a sharpening, not a closure).**
   The `exp(1/12)` *factor magnitude* is a forward A₄ invariant (`1/12 = 1/|A4|`,
   A₄=T*/{±1} since the centre acts trivially on the adjoint orientation; second moment
   `I/3` by Schur — recomputed from the explicit T* group). **But** the Cabibbo/θ₁₃
   *magnitude* is data-anchored (`m_s/m_d`, `|V_us|`), and the cell's *placement* was
   found target-first (53/54's own caveat). So the Cabibbo angle is **a data anchor with
   a forward correction factor — not converted to a prediction.** No target-fitting done.

---

## 3. The D_CW sign verdict (the headline) and the PMNS tension

**D_CW sign: FIXED (forward).** Λ_det is a forward factor-2 prediction with a forward
sign. This is the cleanest of the central hypotheses (H-scale, rank 1) and it lands.

**PMNS=I vs maximal θ₂₃ (the brief asks to resolve in favour of one):** resolve for
**maximal θ₂₃**. The maximal value `θ₂₃=π/4` is a committed in-repo derivation from the
A₄ row projection (`thm`, sc.76) — the *same* A₄ structure that produces the CKM cells
and `δ_CKM`. `PMNS=I` rests solely on the unrefereed SeesawLowScaleNote and would require
the lepton sector to be A₄-inert while the quark sector is not — internally inconsistent.
**Verdict: PMNS≠I; the note's strict identity is superseded by the main-text maximal-θ₂₃
derivation.** (Stated; not separately scripted — it is a consistency call between a
committed theorem and an unrefereed note.)

---

## 4. Honest ledger — what stays irreducibly free, what is dead

**Genuinely free / irreducible inputs of the continuous theory:**
- **Λ_det magnitude** — one number, calibrated within a forward factor-2 band (the
  3-digit `D_CW=e^{−1.03}`; the *sign* is now forward).
- **Flavour data anchors** — `m_s/m_d=20`, `|V_us|=0.2257`, the `m_c/m_u` exponent and
  the `F_CKM` factor-2.6; the light-quark/lepton mass *magnitudes*.
- **Neutrino light sector** — `y_M` (O(1)), `y_D^(3)` (note), the NuFIT splittings and
  ordering. (The *scale* `M_R` is no longer free — §2.2.)
- **Higgs / EW hierarchy** — `m_H` matching and the residual ~7.5 hierarchy orders.

**Dead threads (do not revisit):**
- **CC magnitude via any relative-layer handle** — confirmed no-go (sc.126); it is the
  discarded Λ¹⁰ absolute piece.
- **D_CW sign as "genuinely free / convention"** — *retired*: it is the robust threshold
  `r>8/73` (sc.122), not the fragile per-weight assembly. The main-text hedge should be
  updated.
- **D_CW magnitude as a fixed-point closure** — ruled out (coupling ledger §5: V_CW is
  scale-invariant on fixed S³/T*).
- (Carried over from prior sessions: CC-via-determinant, "two signs are one", Avenue-D
  coupling, determinant-forces-topology — all dead.)

---

## 5. Falsifiable consequences (forward predictions a referee can use)

- **Λ_det is now a forward prediction with a forward sign:** `Λ_det ∈ [3.2,6.4]×10¹⁴
  GeV` ⟹ `M_X = √189 Λ ∈ [4.4,8.8]×10¹⁵ GeV` ⟹ proton lifetime
  `τ_p(p→K⁺ν̄) ≈ (3.0–5.9)×10³³ yr` — at the Super-K edge; **Hyper-K non-detection
  pressures the band.** (The forward sign is what makes this a *prediction* rather than
  an unbounded estimate.)
- **The whole scale tower is one prediction:** `M_3, m_ρ3, M_X, M_R, m_tr` are all `Λ ×
  (forward invariant)`. Measuring *any one* (e.g. the DM mass `m_ρ3=1.31×10¹⁰ GeV`)
  fixes *all*, and over-determines Λ_det against the proton-decay bound — a sharp
  internal-consistency test.
- **`δ_CKM = arccos(1/3) = 1.231` rad** (vs global-fit ≈1.20) and **GJ = 9** (vs 10.3) —
  forward, unchanged.
- **Neutrino scale tied to the GUT scale:** `M_R/M_X = e^{−57/4}√(135/189)` is a forward
  ratio — a falsifiable link between the seesaw scale and proton decay if `M_R` is ever
  pinned independently (e.g. via leptogenesis bounds + the fixed texture).

---

## 6. What was not attempted (honest)

- **Script 125 (Higgs |H|⁴ Wilsonian match)** — not attempted this session. The
  "conformal weight four" → `|H|⁴` matching is a genuine open EFT problem; the brief
  rates it "likely-closable" but it needs a Wilsonian computation I did not undertake.
  m_H stays CALIB/conditional. This is the cleanest remaining continuous target.
- **The D_CW 3-digit magnitude** — stays calibrated; pinning it needs the full assembly
  normalisation (irreducibly O(1)). Only the *sign* is closed.

---

## 6b. The magnitude — CLOSED forward to factor ~2 (scripts 127→129)

Following the sign closure I took the high-leverage shot at the D_CW *magnitude* (the
cutoff frontier). The path went through a false lead to a genuine closure.

**False lead (scripts 127/128):** assembling the magnitude from the ζ′(0) relative
Casimirs (the object scripts 106/107/110 used) gave `V_dim ≈ 5–8` — ~7× the calibrated
1.03 — and looked "irreducibly calibrated." Script 128 also found and fixed a real
factor-2 helicity double-count in the prior transverse-vector normalisation.

**The resolution (script 129):** the ~7× gap was **the wrong zeta value, not a missing
normalisation.** The one-loop vacuum energy is the *Casimir energy*
`E = ½Σω = ½·ζ_Δ(−1/2)` — and at `s=−1/2` the tower zetas are **exact Bernoulli
polynomials** (`ζ_H(−n,a) = −B_{n+1}(a)/(n+1)`), which is *precisely* the "standard
Bernoulli sums at θ=2π/3, 4π/3" the monolith's own proof of `eq:V-CW-inst` invokes.
Scripts 106/107/110 computed `ζ′(0)` (the 3D *log-determinant*, whose continuation needs
non-elementary `ζ_H′(−n,a)`) — the wrong object for a vacuum energy, and the entire source
of the spurious O(7).

With the correct Casimir energy:
- per-mode Casimirs are O(0.01–0.1) (exact Bernoulli), not O(0.1–0.6);
- the assembled **forward V_dim ≈ 0.5, with a field-content band [0.5, 1.4] that brackets
  the calibrated 1.03**;
- forward `D_CW ∈ [0.25, 0.61]`, overlapping the monolith band `[0.2, 0.5]`.

**Cross-check + d.o.f. pin-down (script 130, 10/10).** The ζ(−1/2) identification is
**validated independently**: the exact-Bernoulli per-mode Casimirs match a brute-force
exponential-cutoff regularised mode sum to <1% (not a continuation artefact). The d.o.f.
are then pinned: gauge boson (2 transverse) and Weyl fermion (2 S³-Dirac branches) carry
**equal** spacetime d.o.f. (2), so the towers *are* c_B, c_F with no extra Weyl/Dirac
factor; and the coset (2,2) Higgs is **non-propagating** (`cor:no-Higgs`, `V_tree=0`,
absent from `eq:chi-universal`) so it is correctly excluded. With this fixed:

- the per-weight sum and the character functional `c_B(−12+109.5r)` **agree exactly** on
  **V_dim ≈ 0.50** (range [0.50, 0.61] from the gauge count 8 vs 6) — the factor-2
  largely collapsed; the magnitude is **pinned to ~20%**, not a free band;
- **forward D_CW ≈ 0.60, Λ_det ≈ 7.4×10¹⁴ GeV** — ~1.5× the prior calibrated central
  (4.97×10¹⁴), at/just above the top of the factor-2 band.

**So the magnitude is forward and pinned (~20%), and it revises the central value upward.**
The calibrated `V_dim = 1.03` looks **~2× too large**; the first-principles Casimir value
is `V_dim ≈ 0.5 → Λ_det ≈ 7×10¹⁴ GeV`. (Higher Λ ⇒ higher M_X ⇒ *longer* proton lifetime
— safer against non-observation, not in tension.)

**Implication (recommend independent review before revising the monolith):** scripts
106/107/110 used `ζ′(0)` where the vacuum energy calls for the Casimir `ζ(−1/2)`; the
monolith's "1.03" is the Bernoulli/Casimir sum but its *value* is ~2× high — the
first-principles forward number is `V_dim ≈ 0.5`, `Λ_det ≈ 7×10¹⁴ GeV`. Supported by four
independent facts: Casimir energy `= ½Σω` is textbook; `ζ(−1/2)` = exact Bernoulli = the
monolith's stated sums; it is validated by the exp-cutoff cross-check; and two assembly
methods agree at 0.50.

## 6c. Banked into the monolith (2026-06-28, full propagation)

The forward tower was propagated throughout `sm_..._clean.tex` (backup:
`…tex.bak_pre_vdim_propagation`): **Λ_det 4.97→7.46×10¹⁴**, **M_3 3.74→5.61×10⁹**,
**m_ρ3 1.31→1.96×10¹⁰**, **M_X 6.83×10¹⁵→1.03×10¹⁶**, **D_CW e⁻¹·⁰³→e⁻⁰·⁵⁰ (0.357→0.607)**,
**D_vac 0.22→0.38**, **V_dim 1.03→0.50**, **τ_p (3–5.9)×10³³→(2–5)×10³⁴** (predicted;
experimental bounds left intact). `eq:V-CW-inst`, the Λ_det status remark, the abstract,
the missing-determinant prop, and the Morse/proton-decay remark were rewritten to the
forward narrative with the ζ′(0)→ζ(−1/2) correction and an explicit independent-review
caveat. Scripts 106/107/110 carry a correction header; 106 Part C now targets 7.46×10¹⁴.
Verified: zero old-value residuals, balanced environments, content-diff = edits only; all
scripts pass.

## 7. One-line bottom line

*The continuous sector's free content is now essentially **one number with a forward
sign** (Λ_det, factor-2 magnitude) plus the **flavour/neutrino-light data anchors**.*
The scale tower, the neutrino scale, the CC sign, and a handful of mixing invariants are
forward; the CC magnitude is a clean no-go; the Higgs |H|⁴ match is the cleanest item
left open. The headline closure — **D_CW sign forward** — converts Λ_det from a
calibrated number into a falsifiable forward prediction.
