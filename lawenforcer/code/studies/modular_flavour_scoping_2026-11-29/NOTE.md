# Scoping MF0: modular level-3 flavour symmetry on the construction (29 Nov 2026)

*Route 2 of the author's request of 29 Nov ("do route 1 then 2"). Main session. **Unrefereed.** Literature reads
(delegated, at source, tagged [V]/[A]/[U]): `LIT_MODULAR_GUT.txt`, `LIT_MODULAR_GCP.txt` in this folder. Rests on
Test SR0 (`../../RESULTS_2026-11-29_testSR0_benchmark_sumrule.md`, FAIL; results referee SOUND WITH CORRECTIONS, FAIL
confirmed by an independent ±8σ scan).*

## 0. Short answer

- **Inside the benchmark's own Yukawa form, no flavour symmetry can help — modular or not.** SR0's relation
  M_e = x M_u + y M_d (x = 0.0626, y = −3.000) holds for *any* Hermitian Φ- and Σ-family matrices once only Φ and Σ
  couple and the light doublet is the benchmark's. A flavour symmetry adds constraints on Y and S; it cannot undo an
  eigenvalue relation that already fails (with m_d at its measured value it fits m_μ or m_e but not both; both only
  with m_d(m_R) halved, −6.9σ).
- **The published modular Pati–Salam model escapes SR0 only by breaking LR parity.** Ding, Jiang, King, Lu, Qu
  (arXiv:2404.06520, [V]) use exactly the benchmark's Yukawa Higgs content, Φ(1,2,2) + Σ(15,2,2) + Δ_R(10,1,3), with
  modular A4 at level 3; 19 real parameters, complex couplings (no gCP), SUSY, χ² ≈ 5.7–7.0. Their matter assignments
  put F^c in a triplet and F in singlets (or the reverse), so the Yukawa matrices are not Hermitian: P is absent.
- **The construction singles out a modular model nobody has built.** Three conditions, each forced:
  1. **P ⇒ F and F^c in the same A4 representation with the same weight** (P maps one to the other).
  2. **P on holomorphic Yukawas ⇒ P acts on the modulus as τ → −τ\*.** Hermiticity of Y(τ) needs Y(τ)† = Y(τ') for
     the P-image τ'; with real Clebsch–Gordan coefficients in the symmetric basis (which exists for Γ₃ ≅ A4 and
     Γ'₃ ≅ T', LIT_MODULAR_GCP §1) this is the generalized-CP action. So **all couplings are real and Re τ is the only
     source of CP and of P violation** — the gCP structure of Novichkov–Penedo–Petcov–Titov (1905.11970), arrived at
     from the construction's own P. [I; to be checked in the protocol.]
  3. **SR0 ⇒ the Φ̃ and Σ̃ couplings must be present** (Peccei–Quinn-violating Yukawas). In the benchmark's light
     doublet h ≈ (0.871, 0.0005, 0.014, −0.491), Ỹ enters M_d with the large h₀, so it supplies down-type masses
     directly and lifts the failed sum rule.
- **No modular GUT with gCP, and no T′ GUT, exists in the literature** (two targeted searches; absence of evidence,
  LIT_MODULAR_GUT §4). The closest predictive cousins: A4 + gCP lepton models with 7 parameters for 12 observables
  (Yao–Lu–Ding 2012.13390; χ² ≈ 4.9, NO only, Σm_ν ≈ 76 meV); A4 + gCP quark+lepton with one τ, 16 parameters for 22
  observables (same paper, §6).

## 1. The model the construction selects ("MF-PR")

- Content: the benchmark's — Φ, Σ, Δ_R (and Δ_L by P); one light doublet with the benchmark's stored composition
  (tanβ, u, d), family-universal and real.
- Matter: F = (4,2,1) and F^c = (4̄,1,2) both A4 triplets of the same weight k_F (P); Higgs fields A4 singlets of
  weights k_Φ, k_Σ, k_Δ (P relates Φ and Φ† weights; to be fixed in the protocol).
- Yukawas: Y(τ), Ỹ(τ), S(τ), S̃(τ) for Φ, Φ̃, Σ, Σ̃ and f(τ) for Δ_R: each the sum over the A4-invariant contractions of
  3 ⊗ 3 with the level-3 modular forms of the matching weight, one **real** coupling per contraction (gCP).
- Counting at the lowest weight (weight-2 forms: one triplet Y⁽²⁾): each Dirac matrix has a symmetric (3_S) and an
  antisymmetric (3_A) contraction, 2 real couplings each → 8; the Majorana matrix only the symmetric one → 1; plus
  Re τ, Im τ, and the seesaw scale (fixed by w as in Test Y) → about **11 real parameters for 18 observables**, with
  the light-doublet composition fixed by the benchmark. One overall normalisation per matrix is not free: it is set by
  the couplings. [I; exact count in the protocol.] Higher weights add singlet forms and couplings; the protocol must
  fix the weights in advance.
- Expected difficulty: triplet–triplet assignments make hierarchies hard (the literature's viable models use
  triplet–singlet assignments or large weights, LIT_MODULAR_GUT §1–2; hierarchies come from tuned coupling ratios or
  τ near a fixed point, LIT_MODULAR_GCP §3). So the forced assignment may simply fail. That would be a clean,
  construction-specific negative.

## 2. Look-elsewhere

The weights (k_F, k_Φ, k_Σ, k_Δ) and the choice A4 vs T′ are discrete choices. The protocol must either freeze one
minimal choice (lowest weights allowed by modular invariance, A4) with the alternatives as reported variants, or
enumerate a small family and apply a trial factor. P already removes the largest freedom of the literature (which of
F, F^c is a triplet).

## 3. Priors and cost

- PASS-SHARP (fits with real predictions and power): 0.10–0.15. FAIL (no fit at the frozen weights): 0.6. PASS-BROAD
  or LOW-POWER: the rest. Low parameter count makes LOW-POWER unlikely if it fits at all.
- Cost: about a day: level-3 modular forms (q-expansions; LIT_MODULAR_GUT §4 gives the T′ weight-1 basis from
  η-quotients, from which the A4 weight-2 triplet follows), the A4 symmetric-basis Clebsch–Gordan tables, a check
  that P ⇔ τ → −τ\* with real couplings yields Hermitian matrices, and a fit reusing Test Y's data and search engine.
- τ is fitted (a flat direction in the bottom-up setting; stabilisation is not addressed, LIT_MODULAR_GCP §4).

## 4. Recommendation

Build Test MF-PR as a pre-registered test: freeze the lowest-weight A4 assignment allowed by P and modular
invariance (variants: next weight; T′), the counting, the Hermiticity check, and Test Y's decision rules with
profiles and power controls. Check first that SR0's referee confirms SR0, since MF-PR's reason for the Φ̃/Σ̃
couplings rests on it.

## 5. Addendum (29 Nov, late): the minimal-weight model is excluded by algebra

From the pre-freeze referee of Test MF-PR (`../test_mfpr_2026-11-29/referee_prefreeze.txt`, REVISE, M1), reproduced
in the main session:
- **Lemma (computed).** With F, F^c A4 triplets of weight 1 and trivial-singlet Higgs (the assignment of §1), every
  Dirac coupling matrix lies in the real span {M_S(Y), i M_A(Y)} of the weight-2 triplet Y(τ). With Φ̃/Σ̃ present the
  Higgs mixing is invertible, so each of M_u, M_d, M_e, M_D is α M_S(Y) + iβ M_A(Y) for some real α, β (checked to
  4e-16 by the referee). Over τ (|Re τ| ≤ ½, 0.5 ≤ Im τ ≤ 6) and all α:β, **s₂/s₁ ≥ 1/2** (referee: 2.4 M grid + polish,
  min 0.5007; main session: 2 × 10⁵ random points + Nelder–Mead, min 0.50001). The infimum sits at the cusp, where
  Y → (1, 0, 0) and M_S has singular values (2, 1, 1). Without Φ̃/Σ̃ the span is the same, so the bound holds too.
- **Consequence.** m_c/m_t, m_s/m_b, m_μ/m_τ ≪ ½ cannot be produced: the minimal-weight modular A4 model on the
  construction (both with and without Φ̃/Σ̃) is POOR in every cell **before any fit**. Test MF-PR as drafted is not run.
- **Scope (referee M2).** "Fixed by P" was too strong: P forces F and F^c into the same representation and weight, but
  Higgs fields in 1′/1″ are also P-covariant (with a real coefficient), and F = F^c = 1 ⊕ 1′ ⊕ 1″ with per-family
  weights is allowed. The exclusion covers *triplet F, F^c with trivial-singlet Higgs at weight 2*.
- **What remains.** Weight 4 (F, F^c weight 2): the Dirac span is 4-dimensional {Y_𝟏 M₁, Y_𝟏′ M₁″, M_S(Y_𝟑), i M_A(Y_𝟑)}
  and hierarchies become reachable (rarely: s₂/s₁ < 0.05 at about 0.1 % of random points, referee). With Φ̃/Σ̃ the four
  sectors decouple (22 parameters > 18 observables: no predictions possible). **Without Φ̃/Σ̃ (the benchmark's own
  Yukawa form) there are 14 parameters**, and the relation M_e = 0.0626 M_u − 3 M_d still holds, now for non-Hermitian
  matrices (Re τ ≠ 0 breaks P), so SR0's no-go does not apply directly. That is the one predictive candidate left on
  this route.

## 6. Addendum (30 Nov): weight 4 — the strong-CP / SR0 dichotomy; Test MF4 withdrawn before freezing

Test MF4 (weight 4, benchmark Yukawa form, 14 parameters; `../../RESULTS_2026-11-30_testMF4_modular_weight4.md`) was
refereed twice before freezing (`../test_mf4_2026-11-30/referee_prefreeze.txt`, `referee_prefreeze2.txt`, both
REVISE). It was **withdrawn before freezing** at the author's rule ("A if it doesn't take too long, otherwise B"): a
third revision round plus about 15 h of runs, for a fit that could at best pass on a tuned θ̄. What the reviews and
the scripts in this folder established:

- **Off the P loci θ̄_tree is generically O(1).** With Re τ ≠ 0 the mass matrices are not Hermitian; θ_QCD = 0 by P,
  but θ̄_tree = −arg det(M_u M_d) has median 1.2 rad over random points (`theta_dichotomy.py`, (1)).
- **On the P loci (Re τ = 0, ±½) θ̄_tree ∈ {0, π} exactly and the CKM phase is not protected** (|sin δ_CKM| median
  0.37; the imaginary antisymmetric coupling i b M_A breaks CP while P holds). There the Dirac matrices are Hermitian
  (Re τ = 0: to 4e-14) or Hermitian after one common diagonal rephasing (Re τ = ½: to 5e-11) (`theta_dichotomy.py`,
  (2)–(3)), so **Test SR0's no-go applies**: M_e = 0.0626 M_u − 3 M_d with Hermitian matrices fits m_μ or m_e, not
  both. (|τ| = 1 protects neither θ̄ nor δ_CKM: median |θ̄| 1.6 rad, (4).) The first MF4 referee's statement that the
  CKM phase cannot be produced on these loci was wrong (second referee M2).
- **Near the cusp θ̄ is naturally small, and Hermiticity returns with it** (`theta_cusp.py`, `cusp_hermiticity.py`):

  | Im τ | median \|θ̄\| | light-state L/R defect M_d, M_e | median \|sin δ_CKM\| |
  |---|---|---|---|
  | 0.5–1 | 1.5 | 0.40, 0.39 | 0.52 |
  | 2–3 | 0.16 | 0.015, 0.011 | 0.29 |
  | 3–4 | 8e-5 | 0.003, 0.004 | 0.30 |

  (defect = 1 − |⟨u, v⟩| for the lightest left/right singular vectors; 0 for a Hermitian matrix.)
- **Reading (an argument, not a theorem).** In this model θ̄_tree is natural only where the mass matrices are
  Hermitian or nearly so — exactly on the P loci, approximately near the cusp, where θ̄ and the Hermiticity defect
  shrink together. Where they are Hermitian, SR0's no-go applies. An EDM-level θ̄ (≲ 10⁻¹⁰) without tuning would need
  near-exact Hermiticity and so inherit SR0's failure; escaping SR0 needs O(1) non-Hermiticity and hence a tuned θ̄.
  **Not computed:** whether the near-cusp region (defect ~ 10⁻³ at θ̄ ~ 10⁻⁴) can relieve SR0's tension, which
  requires m_d(m_R) to move by a factor 2; and any θ̄-removing modular mechanism (e.g. weight conditions of
  Feruglio–Strumia–Titov 2023, not read here), which under P would face equal weights for F and F^c.
- **Status of the route.** Modular A4 with triplet matter and trivial-singlet Higgs is excluded at weight 2 by
  algebra (§5). At weight 4 it is **not tested by a fit**; a natural strong-CP solution and an escape from SR0 pull in
  opposite directions. MF4's code and two referee reports remain in the record if the test is ever resumed (fixes
  still owed: θ̄-projected random plants, the count (19 conditions on 14 parameters: 5 spare), CKM-angle and heavy-mass
  plant acceptance, θ̄ recorded per job, off-locus plants).

## 7. Pointer (30 Nov, later; added from Scoping MSC's session at the author's request, the lines above are unchanged)

§6's item "not computed: any θ̄-removing modular mechanism (e.g. weight conditions of Feruglio–Strumia–Titov 2023)"
was scoped the same day in `../modular_strong_cp_msc_2026-11-30/` (Scoping MSC; refereed once, SOUND WITH CORRECTIONS;
`DISPOSITIONS_MSC.txt` takes precedence; its §10 is the counterpart of this pointer and is not refereed).

- **Equal weights for F and F^c are no obstacle.** The mechanism's simplest model has them: singlet families of
  weights (−6, 0, 6), Higgs weight 0. Under P the determinant of each Dirac matrix is −|a|² b for every τ, so
  θ̄_tree is 0 or π off the P loci too, with non-Hermitian matrices. §6's dichotomy is therefore specific to
  assignments whose determinant has non-zero weight, such as the triplets here.
- **It does not lower the count.** The tree-level zero needs three declarations that the record cannot source without
  supersymmetry (holomorphic Yukawa couplings, a potential and a θ term independent of τ), and the one-loop term
  −8 Im Tr(F†F Y_Φ† Y_Σ) returns the angle at about 5×10⁻⁵ (estimate; exceptions stated there).
- **This folder's material bears on it in return.** With P and CP that texture is complex symmetric, so the first MF4
  referee's generic result (`../test_mf4_2026-11-30/referee_prefreeze.txt`, `ref_mf4b` and S1: SR0's tension survives
  on symmetric matrices, lepton χ² ≥ 821 at central quark values, quark nuisances not varied) applies to it [I, from
  MSC's session; not re-run]. MSC's τ is exactly redundant for real couplings, and its 18 observables see 15
  parameters.

### 6b. Correction (30 Nov, after the S9 §7 referee re-read)

The "Reading" and "Status" of §6 overstated the dichotomy. `cusp_far.py` (n = 600 per bin; θ̄ split into the 0- and
π-branches — θ̄ = π is a negative light-quark mass, not viable, and takes about one third of points; misalignment
angle = arccos|⟨u, v⟩| of the lightest left/right singular vectors):

| Im τ | 0-branch | median \|θ̄\| (0-branch) | frac < 1e-10 | misalignment angle M_d, M_e |
|---|---|---|---|---|
| 3–4 | 0.64 | 2.4e-6 | 0.00 | 0.078, 0.086 rad |
| 4–5 | 0.68 | 2.3e-9 | 0.21 | 0.043, 0.044 rad |
| 5–6 | 0.67 | 5.1e-12 | 0.71 | 0.050, 0.032 rad |
| 6–7 | 0.64 | 1.0e-14 | 0.89 | 0.002, 0.007 rad |

So θ̄ reaches the EDM level **without tuning** at Im τ ≈ 5–6 while the light states remain misaligned by a few
hundredths of a radian. **Status corrected: weight 4 is open, confined to the near-cusp window Im τ ≈ 5–6.** The
question it reduces to — whether a misalignment of ~0.03–0.05 rad can relieve SR0's tension (m_d(m_R) × 0.5) — was
not computed. The §6 median 8e-5 for Im τ 3–4 was a quantile of a bimodal distribution; the 0-branch median is 2.4e-6.
Also (referee S1): SR0's best sign pattern has det(M_u M_d) < 0, θ̄ = π; the best θ̄ = 0 pattern gives χ² = 55.1.
A natural successor test: MF4 restricted to Im τ ∈ [4.5, 7] (θ̄ natural there; the tuned θ̄ constraint then unneeded).
