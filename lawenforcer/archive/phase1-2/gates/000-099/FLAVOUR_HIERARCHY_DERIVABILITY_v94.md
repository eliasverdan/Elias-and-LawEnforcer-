The disputed claim is confirmed: lambda(Lambda)=0 is the demoted *diagnostic*; the active mainline is lambda(Lambda_det)=(17.6±0.8)e-3. This kills CC4 cleanly. I have what I need.

# Memo: Can the Anchored CKM/PMNS Magnitudes and the EW-Hierarchy Tuning Be Derived?

**To:** Programme author
**Re:** Synthesis verdict on the ~20-avenue dossier for T1 (GJ-9), T2 (m_s/m_d exponent), T3 (neutrino spectrum), H (EW hierarchy)
**Date:** 2026-06-29

---

## 1. Verdict up front

| Target | Verdict | Best surviving avenue |
|---|---|---|
| **T1 — GJ factor 9** | **Structurally stuck** (no derivation; one direction-only sharpening worth banking) | none resolves; **T1-A** salvage-core only (chirality-opposite-sign nugget) |
| **T2 — m_s/m_d exponent S_eff** | **Partially reducible** — not an independent anchor; collapses onto the single g/M_KK scale knob | **T2-C** (certify the g↔δ circularity) + **T2-B revised** (single-M_KK consistency) |
| **T3 — neutrino spectrum** | **Partially derivable** — ordering and θ12-baseline are the real openings; absolute scale stays anchored | **T3-C** (inverted ordering as naturalness bound), then **T3-B** (conditional θ12=1/3) |
| **H — EW hierarchy** | **Structurally stuck → cleanly reducible to Layer-C/CC; NOT independently attackable** | **H-2** (layer-membership theorem + residual partition) |

No avenue *resolves* any target. The honest yield is: T2 and T3-ordering are genuine **reductions** (fewer/sharper knobs, falsifiable predictions); T1 and H are **reframes/no-gos** where the most valuable output is a certified obstruction.

---

## 2. CKM / PMNS (T1–T3): top surviving avenues

### (Best) T3-C — Inverted ordering as a quantified naturalness bound
- **Target:** T3 mass ordering + Δm² direction.
- **Mechanism:** `eq:nu-pair-iso-ratio` gives m_pair/m_iso = (|BC|/|A|²)(M_ee/M_τμ)/ε ≫ 1, so the (q=1,q=2) pseudo-Dirac pair is heavier than the q=0 isolated state → inverted, m_3≈0. Both Majorana entries M_ee and M_τμ are **tree-level Z3-allowed** (charge sums 0+0 and 1+2), so neither carries an instanton e^{−S} factor; the only way to flip to normal is a non-instanton Majorana ratio ≥ O(ε^{−1}) ~ 10²–10⁴.
- **Buys:** **REDUCES** — converts the table's "branch test" caveat into a quantified naturalness statement and a near-term-falsifiable (JUNO/DUNE) prediction.
- **Obstruction & evasion:** Does *not* fully evade the wavefunction-overlap gap (line 25817): "same radius R_3" forbids an *exponential* split but not an O(1)-vs-O(ε^{1/2}) overlap-geometry difference. So the **strong** "M_ee/M_τμ forced O(1)" claim is not delivered; the **weak** robustness theorem is.
- **First step:** Extend script 77. (1) Re-emit the 1/ε table adding the explicit flip threshold r_flip = (|BC|/|A|²)/ε per audited ε; (2) verify both entries tree-allowed via Z3 charge sums; (3) **honesty gate** — compute the actual S³/T* overlap integrals for single-arm (q2,q2) vs cross-arm (q1,q2) Majorana contractions in the script-147 Haar apparatus, report O_ee/O_τμ. PASS the strong theorem only if that ratio is provably O(1) (Galois-degenerate like 147); else PASS only the weak bound and print "gap line 25817 survives."

### (2) T3-B — θ12 = 1/3 on the symmetric A4 direction (conditional)
- **Target:** T3 solar angle.
- **Mechanism:** The master ledger already lists sin²θ12 = (1/3)e^{−1/12} = 0.30668. The 1/3 is the A4 adjoint second-moment projector ⟨n_i n_j⟩=δ_ij/3 (script 76). Prove the **conditional**: IF the degeneracy-lifting insertion lies in the A4-invariant tetrahedral direction (1,1,1)/√3, THEN the q=0/pair solar overlap is pinned to sin²θ12=1/3 independent of the lifting magnitude.
- **Buys:** **REFRAMES** (toward conditional-forward) — reconciles the live contradiction between the forward ledger row and `rem:solar-angle`'s "θ12 not predicted, O(1) regardless." Upgrades "O(1) regardless" → "O(1) for generic direction, but pinned to 1/3 on the symmetric direction."
- **Obstruction & evasion:** Does *not* evade — the lifting **direction** is unforced, and is gated on the (underived) T3-A parity-odd insertion. Do **not** claim e^{−1/12} or its sign as derived; keep attenuation magnitude/sign as the explicit residual.
- **First step:** Build on scripts 76/77. Build M_ν(ε,n) symbolically; (A) scan n over the sphere, confirm sin²θ12 sweeps [0,~1) (reproduces `rem:solar-angle`); (B) set n=(1,1,1)/√3, verify sin²θ12→1/3 in ε→0 and stays 1/3 across ε. PASS the 1/3 only if it emerges from diagonalisation. Treat exp(−1/12) sign separately and report as residual if it does not fall out.

### (3) T3-D — y_D^(3) floor-certification + falsifiable m_ν3 ↔ M_R correlation
- **Target:** T3 Dirac Yukawa / absolute light-ν scale.
- **Mechanism:** Two-part. (A) **No-go half:** on S^1/Z2 with massless bulk matter, zero modes are *flat*; the opposite-brane (ν_R at πR, u_R at 0) Yukawa overlap is O(1), NOT exp(−c M_KK πR) — geometric suppression to 3e-3 requires a bulk Dirac mass = a new continuous knob the framework deliberately avoids (y_M-cancellation). (B) **Forward half:** with M_R=√135 e^{−57/4}Λ forward and y_M-cancelled, the entire absolute ν-scale rests on the single number y_D^(3); produce the m_ν3(y_D^(3);Λ) curve.
- **Buys:** **TESTS-FEASIBILITY** → realistic outcome is honest-FAIL on derivation, PASS on floor-certification — converts a loose "8% anchor" into one structural lever + falsifiable correlation. Does **not** reduce to Layer-C/CC (M_R is a clean Morse/anomaly ratio).
- **First step:** New KK-overlap script reusing 124/141 profiles. (1) flat-zero-mode overlap on S^1/Z2 → confirm O(1); (2) feed forward M_R; (3) emit m_ν3 vs y_D^(3) over Λ∈[3.2,6.4]e14, show 3e-3 lands m_ν3∈[0.03,0.08] eV; invert against NuFIT Σm_ν. Verdict: "irreducible brane-table input + one-parameter lever."

### T1 — what to bank, since nothing resolves it
The factor 9 is the SU(4) B−L Clebsch squared (3²) — an **internal-symmetry** eigenvalue ratio living in the absent (15,2,2)/126. Every route to manufacture it from derived geometry **fails for the same reason**:
- **T1-A** (eta-defect ρ=−4/3 as parity-odd weight): the eta enters as a **phase** (modulus 1 by the cutoff convention, lines 24590/24624); the one *real* eta-exponent is S_frac, which is channel-universal and **cancels** in the quark/lepton ratio. Dead as a magnitude carrier.
- **T1-B** (geometric LR-parity σ): σ is a cotangent-fibre time-reversal with **no SU(4)/B−L index**; it conjugates Y→Y† identically for quarks and leptons (ratio 1), same cancellation class as script 145 B1/B2.
- **T1-C** (⟨ν_R⟩/126 effective operator): the B−L *direction* is forward but the *magnitude* rides on an orientation-even overlap = √2 (script 147), not 9. **Survives only as a falsifiable GJ↔M_R correlation**, which is largely already in `rem:GJ-status`.

**Bank this one true nugget** (from T1-A's salvage): down and charged-lepton place the untwisted q=0 (large-overlap) zero mode on **opposite chiralities** (down q=0 is R-handed; lepton q=0 is L-handed, from `prop:z3-texture`/`rem:lepton-vs-quark-texture`). This explains *why* any genuine GJ-type splitting is quark-vs-lepton and **generation-independent** (ρ=−4/3 is a fixed deck invariant, not a per-generation charge) — which is precisely why the colour-Wilson generation-dependence obstruction is absent. It is a **direction/sign** sharpening, not a magnitude. Add one sentence to `rem:GJ-status`; do not promote.

---

## 3. EW hierarchy (H): the honest classification

**No genuinely new surviving bridge.** All four candidate "new" avenues collapse into one of three buckets:

**(i) A clean structural reduction to the Layer-C/STr-M²/CC knob — this is what the evidence supports.** The decisive result is **H-2** (priority 4, survives), upgraded with H-1's and H-3's true cores:

- **m_soft is safe.** m_soft = V_CW''(0) is a finite, trace-class **Casimir on the compact** S³/T*×S¹/Z2 (weight-1 curvature-supertrace coefficient, c_φ=0.885, ~2.6e8 GeV) — a Layer-A/B object **untouched** by the (7,7) obstruction. The CC no-go's engine (structural blindness to an additive constant) acts as the **identity** on a second derivative, so it provably **cannot** be ported to m_soft. This makes script 132 T7b / 135 T7's *asserted* contrast a *proven* contrast.
- **The hard half is welded to Layer-C.** The operative residual is S = |μ|/m_soft with **|μ| = m_H/√2 fixed by the observed v**. That v-determination is exactly the quantity the paper's named "real resolution" (first-principles non-perturbative spectral-action trace on Y¹⁴ forcing v=246) assigns to the **obstructed non-compact (7,7) trace** (not trace-class, STr M²≠0, retracted SUSY, ~105-order CC). So: **EW scale m_soft = relative, no-go-immune (proven); EW suppression v = co-located with the Layer-C/CC frontier (open).**

**(ii) A no-go on the most seductive false lead.** **H-4** (the e^{−57/4} near-coincidence) is *already done* in scripts 132 T6 / 135 T2, but a one-paragraph **positive foreclosure** is worth banking: 57/4 is the anomaly stationary point on the internal radius ratio x=log(R3/R1) (−4+(4x−1)/14=0), a *different functional on a different variable* than the radiative-EWSB β-function exponent; mechanism (d) reaches only ln(2.6e8/3e7)≈2.16, **8× short** of the needed 14.9; and the match is off by a factor 1.93 with closer lattice competitors. Document, don't pursue.

**(iii) Dead repackagings of the four known-dead bridges.**
- **CC4 (Coleman-Weinberg/Gildener-Weinberg)** is **dead**: it requires classical scale invariance λ(Λ)=0, but I confirmed in the live monolith (lines 7736–7741) that λ(Λ)=0 is **explicitly a demoted diagnostic** — the active mainline is λ(Λ_det)=(17.6±0.8)e-3 > 0. Worse, its "overshoot artefact" claim is wrong: `prop:radiative-ewsb` already computes the one-loop minimum (v_pred~8e8), which *is* the GW vacuum; the GW reframing reproduces the identical overshoot because it is the identical one-loop potential. Its only non-trivial sub-question (is Str M⁴ trace-class where Str M⁰/M² are not?) is itself a Layer-C question and, even if favourable, yields a compact-spectrum number that overshoots.
- **H1** is an empty placeholder (single-letter fields) — non-evaluable, reject.

**Bottom line for H:** The evidence supports **a clean reduction, not a resolution, and not an independent no-go.** The EW hierarchy is **not independently attackable**: its hard half (the small v) is welded to the same obstructed (7,7) absolute trace / STr M² / CC frontier as the gravity sector. What *is* newly provable is the **partition** that isolates exactly which half is safe (m_soft) and which inherits the frontier (v).

---

## 4. Single highest-value next computation

**Target + avenue: T2 via T2-C (the circularity-certification), executed as the decisive g↔δ dichotomy script.**

Rationale (promise × tractability × fit): it is the **only** avenue that delivers a genuine *reduction* of an anchored magnitude (T2's S_eff collapses onto the single continuous scale Λ via g=α₄⁻¹(M_KK)), it is **fully self-contained** (no Layer-C/CC dependency — `prop:BPS-exact` is metric-independent, the eta sector is a finite compact APS computation), it is cheap (reuses scripts 34/35/42 + 129/130), and it triggers a needed **honesty edit** to the `[Rigour: derived]` tag on `prop:two-inst-det` and the `rem:mass-hierarchy-status` (v) "no free parameters" claim.

**First script to write — `verify_Seff_circularity_dichotomy.py`:**
1. Define δ_corr(g) = −ln(2/(N_ω D₁ J₁(g))) + ln ξ(g) from the named spectral pieces (N_ω=8, D₁ from V_CW=0.50 via sc.129/130, J₁=(S_frac(g)/2π)²). Compute on grid g∈[0.55,0.70].
2. Define the data-match δ_match(g) = S_frac(g) − ln(588).
3. Assert the two curves **do not intersect** in the forward window [0.58,0.591] — i.e. 2.07 is recoverable *only* by feeding in the inverted S_eff=5.26 (= the mass data) and the back-solved g=0.670.
4. Separately recompute the dilute term from D₁=0.61, J₁ and print −1.70 vs the paper's −1.17 to surface the hidden normalization.

**First lemma to attempt:**
> **Lemma (T2 reduction).** ln(m_s/m_d) = S_eff(g) − ln 9 with S_eff(g) = π²/(3g²) − δ(g), and g determined **solely** by the no-bridge M_KK(Λ) Morse slaving (sc.124) — *no* eta/one-loop-phase term enters the inter-generation ratio (it cancels by Galois Z2, `rem:mass-hierarchy-status` (v)). Hence T2 is **not an independent anchor** but the image of the single scale Λ; and δ(g) and g cannot **both** be forward with current inputs (certified circularity).

Expected outcome: clean reduction of T2 to the Λ knob + a certified circularity that drives a one-line honesty edit. This is the best ratio of real progress to effort in the entire dossier.

---

## 5. Honest dead-ends / reframes-only

| Avenue | Resolution | One-line reason |
|---|---|---|
| **T1-A** eta-defect parity weight | dead (magnitude) | eta is phase-only by cutoff convention; the one real exponent (S_frac) cancels in the q/ℓ ratio |
| **T1-B** geometric LR-parity σ | dead | σ is B−L-blind (cotangent-fibre), conjugates Y→Y† identically → ratio 1, not 3 |
| **T1-C** ⟨ν_R⟩/126 operator | reframe only | direction forward, magnitude rides on orientation-even overlap = √2 not 9; correlation already in `rem:GJ-status` |
| **T2-A** eta-spectral-flow | dead | the eta-jump it needs is the Galois-degenerate object proven to **cancel** (item v) |
| **T2-B** instanton-renormalized g | dead | e^{−S_frac}~6.5e-5 makes any coupling shift ~466× too small to move α₄⁻¹ 36.8→28 |
| **T2-D** conformal-weight universality | reframe only | sc.136 is a scalar-quartic result; inter-sector e^{−S} universality already proven by T*-vs-SU(4) decoupling; F_CKM already named |
| **T3-A** solar=GJ unification | dead | neutrino pair lifted by **parity-even diagonal** (chi1+chi2); GJ needs **parity-odd** (chi1−chi2) — orthogonal channels, no forced correlation |
| **CC1** T' modular flavour | reframe only | requires dynamical modulus τ; the only fibre modulus is the Berger squashing, proven **inert** on inter-generation structure (`prop:Berger-nogo`) |
| **CC2** Froggatt-Nielsen | reframe only | accurate *naming* of existing structure; transfers no new number — "9=(FN unit)²" is a coincidence (3 ≠ e^{−S_frac}) |
| **CC3** eclectic CP / 1'/1'' | reframe only (T3) | A4 1'/1'' Clebsch ratio is **identically 1** for any real-symmetric insertion (refuted directly); GJ=9 dead. Salvage: identify Galois Z2 = geometric CP σ → may discretise CP phases |
| **H-1** | reject | empty placeholder, non-evaluable |
| **H-3** orthogonality | reframe (bookkeeping) | localises residual to single μ_c, but μ_c **is** the Layer-C Casimir object; over-determination of {λ,m_H} already in `~line 14652` |
| **H-4** e^{−57/4} | no-go (already done) | functional mismatch (8× short reach); near-coincidence has no mechanism |
| **CC4** Coleman-Weinberg | **dead** | requires λ(Λ)=0, which is the **demoted diagnostic** (lines 7736-41); reproduces the existing overshoot; Str M⁴ is a Layer-C question |

---

## 6. Bottom line

Realistically, the flavour sector splits cleanly: **T2 and the T3 ordering are derivable as *reductions*** — T2's S_eff is not an independent anchor but the image of the single continuous scale Λ (via g/M_KK), and the inverted neutrino ordering is a quantified, falsifiable naturalness bound rather than a free branch choice. **The θ12 baseline (1/3) is conditionally forward** on the symmetric A4 direction, reconciling a live internal contradiction. But the two *magnitudes* that the question most wants — **the GJ factor 9 and the absolute neutrino scale (y_D^(3))** — stay anchored: 9 is an internal SU(4) B−L Clebsch from the absent 126, and every geometric proxy (eta-phase, σ, effective-126 overlap) provably either carries modulus 1 or is B−L-blind. The honest yield there is a certified obstruction plus one direction-only sharpening (opposite-chirality q=0 placement).

**The EW hierarchy is not independently attackable.** No new bridge survives, and the four old ones stay dead. The strongest true statement is a *partition*, not a solution: the soft scale m_soft is a finite compact Casimir provably immune to the CC no-go, but the actual ~6.5-order residual is the small v, and v is welded to the same obstructed non-compact (7,7) absolute trace / STr M² / retracted-SUSY / CC frontier that the paper already names as its "real resolution." The most valuable EW deliverable is therefore the H-2 layer-membership theorem that makes this welding precise and forecloses the seductive false leads (CC4, the e^{−57/4} coincidence) — converting "irreducible open tuning" into "the tuning is exactly the v-determination at the Layer-C frontier, and nothing in the relative/compact sector can supply it."

---

**Relevant files:**
- Monolith: `<repo>/sm_from_lorentzian_metrics_standalone_clean.tex` (λ(Λ)=0-is-diagnostic confirmed at lines 7736–7741; mainline λ(Λ_det)=17.6e-3 at line 7948)
- Scripts to extend (highest-value first): `v94/scripts/{34,35,42,129,130}_*.py` (T2-C dichotomy), `v94/scripts/77_*.py` (T3-C ordering), `v94/scripts/{76,77}_*.py` (T3-B θ12), `v94/scripts/{124,141}_*.py` (T3-D brane overlap), `v94/scripts/{126,132}_*.py` (H-2 layer partition)