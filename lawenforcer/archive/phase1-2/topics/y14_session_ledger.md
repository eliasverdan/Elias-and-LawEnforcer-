# Y14 Spectral-Algebra Programme — Session Results and Work Ledger

**Purpose.** Handoff document for the editing agent integrating this session's
results into the consolidated paper (original companion paper + metric-bundle
monolith). Source-of-truth precedence: **certificate scripts (SC303–SC311) >
this document > chat transcript**. Every numbered claim below has a
machine-checkable witness in the corresponding script.

**Context.** The companion paper proves: (i) the Pati–Salam star envelope from
factorwise spin holonomy on Y14; (ii) the Segre variety as the unique closed
Majorana orbit; (iii) C ⊕ H ⊕ M3(C) as the unique maximal first-order
equalizer, conditional on nonzero Majorana activation; (iv) a
Majorana-activation no-go for the bare tangential geometry. This session's
goal was to close or precisely characterize the remaining gaps.

---

## 1. Results ledger

| ID | Audit | Result | Status |
|----|-------|--------|--------|
| SC303 | 13/13 | Warped-to-cone reduction of the density-weighted fibre metric: G_s = dτ² + c²τ² dσ̄², c = s/(2α), α² = −(λ+1/4), τ ∝ (det g)^{s/2} (DeWitt's ζ at s = 1/2; reproduces his n = 3 constant c² = 3/32). ESA gate: extensions at the tip iff link gap b < c/2. With SC302's gap (tr-normalization assumed), b = 1/√2 vs threshold 1/4: **essentially self-adjoint, margin 2√2 — the tip is Dirac-invisible; Theorem 7.1 extends to the cone completion.** Forcing regime only λ ∈ (−9/32, −1/4) at s = 1/2, or s > √2. Flip only if SC302's F0 metric is k²·(trace form) with k < √2/4 ≈ 0.354. | Proved (model-level; normalization caveat) |
| SC304 | 16/16 | Product triple is KO-dim 2, AZ class DIII (signs verified on the explicit 32-dim model incl. Prop 6.1 relations and first order). All path/small-loop invariants vanish identically (det D_ν = \|y_ν\|⁴ m-independent; signed, mod-2, and Kramers-paired flows all zero; det winding zero). 4d anomaly closure with the derived hypercharges (all perturbative sums, Witten parities 4 & 4, full B−L tower with ν_R). **Z16 slot-forcing:** Ω₅^{Spin-Z4} ≅ Z16; ν = 16 ≡ 0 with ν_R, 15 without — the carrier is exactly anomaly-complete; the Majorana bilinear has Z4-charge 2 = (−1)^F, so the anomaly forces the slot and provably cannot force the coefficient. | Proved |
| SC305 | 8/8 | 2T = SL(2,3) constructed; exactly three spinorial irreps 2, 2′, 2″ (Z3 twist); half-integer levels purely spinorial; multiplicity table (j = 1/2: (1,0,0); 3/2: (0,1,1); 5/2: (1,1,1) first triplet); affine-E6 McKay graph (generations = the three arms); Out(2T) ≅ Z2 fixes 2, swaps 2′ ↔ 2″. | Proved as representation theory; **sector assignment now conditional — see SC309** |
| SC306 | 8/8 | Exact (H, σ)-slice potential of the product triple at N_g = 3: V = −κ(4a v² + 2c w²) + λ(4b v⁴ + 2d w⁴ + 8e v²w²), coefficients = exact flavour traces (identifications verified). Cauchy–Schwarz defect lemma: b_ν d − e² = 0 at N_g = 1 and at alignment, > 0 generically at N_g = 3. **Activation criterion: w* > 0 ⟺ bc > 2ae.** PS-matched hierarchical limit: ρ = (M†M)₃₃/Tr(M†M) < 1/2 (boundary at ρ_c = 1/2, verified). N_g = 1 forces ρ = 1: **the one-generation Δ = 0 minimum is a flavour-alignment artifact.** | Proved on the slice (σ-prescription is a named input) |
| SC307 | 9/9 | **Texture theorem:** 2T invariant pairings exist exactly for (2,2), (2′,2″), (2″,2′) ⇒ M_R = [[A,0,0],[0,0,B],[0,B,0]]; singlet Higgs forces the same Yukawa pattern. ρ = B²/(A²+2B²) ≤ 1/2 identically. FS indicators (−1, 0, 0): bare A obstructed in the spinorial branch (leading order at ρ = 1/2); Sym²(2) = 3 ⇒ the A4-triplet flavon generates A. Seesaw gives the TBM skeleton (θ₂₃ = 45°, θ₁₃ = 0, degenerate 2–3 pair) and CKM = 1 at leading order. Exact activation threshold **A/B ≈ 0.037** (closed form; the earlier √2·y_c/y_t ≈ 0.010 is only the up-sector floor — down-quark and lepton quadratic traces dominate). **Bridge:** ν_R line e₄⊗f₁ on the Segre orbit (minors vanish); equalizer re-derived at that point (24-dim kernel of χ_ℓ − χ_R = C ⊕ H ⊕ M3(C), multiplicatively closed); §5.1 hypercharges reproduced; SU(4)×SU(2) covariant. | Proved (scale lookup vs v51 outstanding) |
| SC308 | 5/5 | Transfer-model PS-side rerun: SU(2)_R **alignment saddle** under simultaneous minimization (descent toward the small-Yukawa orientation; present at N_g = 1 and 3 — candidate identification of the §8 descent direction); exact gauge flatness of the rank-one orientation at v = 0 (Cor. 4.2); alignment-sequenced vacuum with **jointly minimized magnitudes** activates (v*, w* > 0, magnitude Hessian positive) and beats Δ = 0. Joint minimum dynamically drives w_B/w_A ~ 10⁻² (off-top drift). Sequencing legitimacy = a relative-EFT question (the programme's machinery). | Model-level (composite-Δ transfer, minimal PS Yukawas, fixed v_d/v_u are named inputs) |
| SC309 | 5/5 | **Diagonal-lift stress test / the fork.** Embedding verified: V6 = 5⊕1, V4 = 3⊕1 under spatial SO(3); chiral 4 → spin-3/2, chiral 2 → spin-1/2; the carrier (4,2,1) is spin-2 ⊕ spin-1: **central-even**. With the left-invariant framing the bare 2T action does not twist fermions: the flavour twist is additional flat-bundle data. Branches: (a) **spinorial** (labels 2,2′,2″; SC305/307 as stated; leading order at ρ = 1/2); (b) **bosonic** (labels 1,1′,1″; first triplet at j = 4; A unobstructed, FS(1) = +1; strictly activated, no criticality). **Robust across both:** the Z3 texture, ρ ≤ 1/2, activation. | Proved; branch selection = monolith lookup (port question #1) |
| SC310 | 4/4 | The 3 of 2T restricted to Z3 carries all three charges: one flavon feeds both A and θ₁₃. θ₁₃ channel amplified by ~1/y_c ≈ 137 (measured ≈ 90). **Spinorial branch + single democratic flavon: implied A/B at measured θ₁₃ falls ~30× below the 0.037 threshold (activated fraction of the O(1) Clebsch ensemble only a few %): scenario in tension.** Rescues: flavon alignment n₀/n₁ ≳ 12, or the bosonic branch. | Proved as a discriminator (Clebsch normalization = port question #2) |
| SC311 | 5/5 | **Reality dichotomy / KO-6 from signature.** Cl(6,4) admits exactly two charge conjugations with J² signs {+1, −1}; the J² = +1 one anticommutes with chirality: the exact KO-6 pair of Prop 6.1. Cl(7,3): both structures J² = −1 (quaternionic, |p−q| ≡ 4): **no Majorana pairing possible on the non-gravitational branch** — convention-robust ((4,6)/(3,7) checked). Irreducible Cl(6,4) module is 32-dim = dim_C H_F per family. Dimension scan: n = 4 smallest (and, under the paper's convention, unique in 2–12) passing chirality ∧ reality ∧ SU(3); n = 5 (Spin(10)×Spin(5)) quaternionic-obstructed. **Consequence: KO-dimension 6 is the mod-8 residue of the gravitational DeWitt signature; the GHP import in §2.1 can be replaced by (or shown equivalent to) the reality requirement.** | Proved (equivalence write-up outstanding) |

---

## 2. Corrections and supersessions (do NOT propagate stale claims)

1. **ρ = 1/2 "criticality" narrative:** downgraded. It is spinorial-branch-conditional and currently disfavoured by SC310. Do not present the three "near-criticality landings" as a pattern; at most a remark tied to the branch fork.
2. **Route-2 mod-2 claim:** the suggestion that mod-2/Kramers counting could differ on the crossing packet was verified FALSE (SC304). All path-level invariants vanish.
3. **Activation threshold:** 0.037, not ~0.010. The √2·y_c/y_t figure is the up-sector floor only (SC307/X5).
4. **SC305's spinorial sector claim:** now conditional on the flat twist (SC309). The triplication statement that survives unconditionally: three flavour classes = the Z3-graded irreducible labels (either branch).
5. **SC308 "sequenced" semantics:** sequencing fixes the alignment (gauge choice on the flat orbit); magnitudes are then minimized jointly. The earlier frozen-magnitude comparison was wrong and is fixed in the script.
6. **SC310 original framing** (θ₁₃–activation as a positive prediction) is superseded by the discriminator framing in the current script.

---

## 3. Claim hierarchy (for the consolidated paper's §1.2-style table)

**Proved (with certificates).** Tip-invisibility extension of the no-go
(SC303); anomaly closure and Z16 slot-forcing (SC304); Z3 flavour
triplication and the texture theorem with ρ ≤ 1/2 (SC305/307/309, branch-robust
parts); exact activation criterion on the (H,σ) slice and the N_g = 1
alignment-artifact identification (SC306); bridge-point equalizer and
hypercharges (SC307); alignment-saddle/gauge-flatness/sequenced-activation
structure (SC308, within the transfer model); reality dichotomy and KO-6 from
signature (SC311).

**Conditional.** Strict activation via flavon-generated A above ~0.037·B
(spinorial branch) or via unobstructed A (bosonic branch); sequencing
legitimacy (relative-EFT adjudication); the σ-prescription; the twist/branch
selection; exactly-three-light-families (level selection).

**Modeling inputs to replace with the programme's machinery.** Composite-Δ
transfer; minimal PS Yukawa unification; fixed v_d/v_u; tr-normalization of
the F0 metric (SC303 caveat); Clebsch normalizations.

---

## 4. Remaining work

### Blocked on the uploads (.tex of the companion paper + the monolith)
1. **§8 full-field port at N_g = 3** in the programme's own machinery, and the
   sequencing adjudication inside relative-EFT (SC308's checks are the port
   template).
2. **Twist selection** (port question #1): does the character-theoretic
   topology sector couple the fermions to the twisted flat 2T sectors
   (spinorial branch) or not (bosonic branch)?
3. **Flavon Clebsches and orientation** (port question #2): fixes SC310's band
   to a number; decides the spinorial-branch tension.
4. **v51 lookup:** the ν_R VEV magnitude vs the bridge normalization.
5. **Cutoff sector conventions** (GHP contour, conformal integral) — needed
   for item 6 below.

### Open theory
6. **Cutoff as the fibre's spectral shadow** (top prize; closes "Layer 3").
   Define the 4d spectral action as the fibre-integrated trace; the Plancherel
   density of F0, the Σ³ spectrum, and the cone-regularized conformal integral
   determine the moment ratios f₂/f₀, f₄/f₀. If fixed, the free function
   collapses to one scale and SC306's κ, λ become geometric.
7. **Factorwise reformulation** (drafting): attach the finite data pointwise
   via the fibre point's isotropy, canonical up to conjugation (matches Cor.
   3.3/4.2). **Warning: do not attempt to prove the (V6,V4) split
   holonomy-parallel — the traceless 9 is SO(4)-irreducible along the
   Riemannian fibre, so the parallel-split route likely fails.**
8. **GHP ⇔ reality equivalence** write-up (SC311 consequence; replaces the
   §2.1 physics import).
9. **Poincaré duality / orientability repair** via relative K-homology
   (correlated failure on the right-lepton doublet; possibly at the F0 Satake
   boundary). Untried.
10. **Level-selection statement** for exactly three light families.
11. **Lean targets:** Theorem 5.1 (equalizer), the texture theorem, the SC311
    dichotomy.
12. **Main-paper items:** p = 5..11 instability proofs; |Riem|² Casimir;
    CC re-run in the activated vacuum; reconcile SC308 Hessians with the v33
    thresholds (r > 2/11, physical r > 4/3).

### Write-up plan
One consolidated paper (record) + a 15–20 page extraction (interface),
leading with the equalizer/no-go pair and SC311; certificates as appendix;
authorship/venue policy handled per the outreach notes (AI systems excluded
from bylines by journal/arXiv policy; full-disclosure contribution note).

---

## 5. Notes for the editing agent

- Conventions anchored in the scripts: λ = −1/2, s = 1/2, α = 1/2, c = 1/2;
  F0 gap assumed tr-normalized; (p,q) = (#c(v)² = +1, #c(v)² = −1); Clifford
  sign-swap robustness established in SC311/V3.
- The Z16 material cites García-Etxebarria–Montero (2018) and the
  Ω₅^{Spin-Z4} ≅ Z16 literature; the ESA window criterion cites the
  cone-Dirac limit-point/limit-circle theory (Chou; Brüning–Seeley; Lesch).
- SC file manifest (all in outputs): sc303_cone_esa.py, sc304_ko_anomaly.py,
  sc305_generations.py, sc306_vacuum.py, sc307_texture_bridge.py,
  sc308_ps_vacuum.py, sc309_lift_fork.py, sc310_theta13_relation.py,
  sc311_ko_signature.py.
- When in doubt, re-run the script; the audit lines are the claims.
