# Scoping MSC: modular invariance and the strong-CP angle on the construction (30 Nov 2026)

*Exploratory scoping at the author's request ("Yes, scope it", 30 Nov), after the main session's survey of open angles.
The brief (`BRIEF.txt`) fixed the steps, verdict classes and priors before anything was computed. Not a frozen test.
**Refereed once** on 30 Nov by an independent read with its own code (`working/referee_msc/REFEREE_MSC.txt`: SOUND WITH
CORRECTIONS; 1 MUST, 9 SHOULD, 7 MINOR, all accepted and applied here). `DISPOSITIONS_MSC.txt` takes precedence over
this note. The text as refereed is `working/NOTE_as_refereed.md`. Nothing outside this folder was edited. No fit to
the measured flavour data was made.*

Tags: **[R]** the record (file, line); **[C]** computed here (`working/`, script and output named); **[Ref]** computed
by the referee (`working/referee_msc/`); **[L]** literature (`LIT_MSC_A.txt`, `LIT_MSC_B.txt`: two delegated reads at
source, with their own [V]/[A]/[U] tags); **[A]** argued here; **[I]** inference. N = `spectral_route_2026-09/notes/`.
TB = Scoping TB, `N/theta_bar_scoping_2026-11-11/` (TB-TENSION, unrefereed, with a main-session check).

## 0. Bottom line

**MSC-TREE-YES and MSC-LOOP-TENSION. The count of declared inputs does not fall (R5 not met).**

1. **Tree level works, by symmetry.** The published mechanism (Feruglio, Strumia, Titov, arXiv:2305.08908 [L]) fits the
   construction's parity P without change: its simplest model already gives left- and right-handed fields the same
   modular weights (−6, 0, 6), which is what P requires. In the benchmark's Yukawa form (Φ and Σ only), with P acting
   as τ → −τ\*, the determinant of every Dirac mass matrix is a real constant for every τ, so arg det(M_u M_d) is
   exactly 0 or π at tree level while the charged-current CP violation is non-zero off the CP-conserving lines of τ
   [C, confirmed Ref].
2. **It rests on three declarations the record cannot source.** (a) Holomorphic Yukawa couplings. Every paper read
   gets holomorphy from supersymmetry, and none builds a version without it [L]. In the non-supersymmetric modular
   framework (Qu, Ding, arXiv:2406.02527) forms of negative weight exist and products of forms leave the space, so
   neither the texture zeros nor the constant determinant survive [L; the second half is the reader's inference].
   (b) A scalar potential that does not depend on τ. (c) A θ term that does not depend on τ: without supersymmetry
   nothing forbids θ(τ, τ̄) G G̃ with θ modular-invariant and odd under τ → −τ\*, which respects P and CP and gives an
   O(1) angle once Re τ ≠ 0 (referee S7; in the papers the gauge kinetic function is holomorphic, hence constant
   [L: A, Q4]). The record's strict K2 excludes superpartners at any mass [R], so here all three are declared.
3. **The loop brings the angle back.** With Re τ ≠ 0 the Dirac matrices are not Hermitian (the modulus breaks P), and
   TB's one-loop term generalises to an exact identity: coefficient of the Φ–Σ mixing coupling (element 12)
   = −8 Im Tr(F†F Y_Φ† Y_Σ) [C; confirmed Ref in a separately built toy, same factor]. It does not vanish on the
   texture. At 23 data-like points (synthetic hierarchical quark targets, random texture Majorana matrices) the
   leading-log estimate is **|θ̄| ≈ 5×10⁻⁵ at the median (5 to 6 orders above the bound; point medians 5×10⁻⁷ to
   2.5×10⁻³; none of 184 draws below 10⁻¹⁰)** [C, ESTIMATE; the referee's own Majorana matrices give 5.2×10⁻⁵ to
   5.9×10⁻⁵]. TB's comparator for the same Yukawa form is 1.2×10⁻⁵ ("to a factor of ten"). Two qualifications: the
   size falls linearly if the Majorana matrix is dominated by its 22 entry (10⁻⁹ at a hierarchy of 10⁻⁵, section
   4(d)), and one parameter that no flavour observable fixes can cancel the leading term, as in TB (section 5).
4. **What the principle would trade.** Out: the 13 declared CP-odd zeros (14 with the main check's) and the "real
   couplings" item, at tree level only. In: CP as a symmetry of the start (premise P16), a modulus and its expectation
   value, holomorphy without supersymmetry, a τ-independent potential and θ term, the weight assignment, one sign.
   That trade is neutral or worse by itself, whatever the loop's size. The record's expectation for this class (a CP
   symmetry broken by an added sector: "net ≥ 0", deeper-theories E3 [R]) is confirmed for the modular realisation.

**Correction to the main session's chat statement of 30 Nov** ("the record has not touched this"): the record had not
run the modular mechanism, but it had graded the class and inferred the loop result. Deeper-theories E3
(`N/deeper_theories_2026-11-15/working/Q_SCREEN_B.txt` l.147–154, RELOCATES) says a spontaneously broken CP needs an
added sector, "net >= 0", and "[I] If CP breaks above m_R, the effective couplings below are complex and those terms
apply". Premise inventory P16 and Scoping CPS (`NOTE.md` l.62–64; DISPOSITIONS_CPS FINAL) say the same of the count.
That should have been quoted before the route was offered.

## 1. Record check (S0)

- **θ̄ at the benchmark** [R: TB SCOPING_REPORT §0, §2.2, §4.2; MAIN_CHECK]. 13 parity-even CP-odd quartic couplings
  are zero at Λ_b by declaration; six combinations feed θ̄ at tree level; the one-loop Yukawa term regenerates them
  through Im Tr(F†F [A, B]) traces; θ̄(m_R) ≈ 1.2×10⁻⁵ (two Dirac matrices: the benchmark's Yukawa form) and 8.2×10⁻⁵
  (four), estimate grade. TB trusts the two-matrix number "to a factor of ten" and gives 2.1×10⁻⁸ with a
  third-family-only response (§4.2). TB's own exits: "a tuned phase ... or new structure (CP as a symmetry broken
  softly with extra matter, or an axion)". MAIN_CHECK adds a fourteenth declared zero (the common phase of the parity
  partners).
- **The CP premise** [R: DISPOSITIONS_CPS FINAL, refereed MINOR]. "At the benchmark a CP symmetry of the start leaves
  no CP violation, so it cannot be the reason for real couplings; keeping it needs added content." The modulus is such
  added content: CP is broken by ⟨τ⟩, not by the scalar vacuum, so CPS's closure does not apply to it and its
  "trade of D1 for a declared sector" does.
- **Parity on the modulus** [R: MF4 protocol §1.2; MF-PR pre-freeze referee `ref_mf1`]. P requires
  M(τ) = M(−τ\*)† for each Dirac coupling matrix; P forces F and F^c into the same representation and weight; the
  singlet assignment F = F^c = 1 ⊕ 1′ ⊕ 1″ with per-family weights is P-compatible and not covered by MF4 (referee M2).
  On Scoping MF0's sentence "all couplings are real and Re τ is the only source of CP" [I there]: Re τ is the only
  source of P violation, but with P alone the couplings are Hermitian, not real, so CP is broken by the couplings as
  well (T5). Real couplings need CP imposed too.
- **Not in the record** (keyword search of N/ for the mechanism's papers, "QCD angle", "weight-zero", "Strumia",
  "Nelson-Barr": hits only in E3, CPS and unrelated literature lists; several searches hit the tool's time limit, so
  this is not exhaustive): the modular mechanism itself, and TB's identity for non-Hermitian matrices.

## 2. Literature (S1)

Read at source by two sub-agents; their files give sections and equations. What this note uses:

- **Mechanism** [L: A, Q1]. CP-invariant N = 1 supersymmetric theory; CP acts as τ → −τ†; real couplings; θ_QCD = 0;
  CP broken only by ⟨τ⟩. det(Y_u Y_d) is a modular form of weight Σ(2k_Q + k_u + k_d) + 3(k_Hu + k_Hd); if that is
  zero it is a τ-independent real constant. Simplest model: level 1, k_Q = k_u = k_d = (−6, 0, 6), Higgs weight 0,
  entries 11, 12, 21 zero, constants at 13, 22, 31, E₆ at 23 and 32, c E₄³ + c′ E₆² at 33; seven real couplings per
  sector. The gauge kinetic function is constant.
- **The CKM phase** [L: A, Q2] needs two independent forms of one weight and representation in some entry; with one
  form per entry all phases factor out.
- **Hierarchies** [L: A, Q3]. In the constant-determinant models they come from coupling ratios and the factors
  (2 Im τ)^(k/2), not from small forms, and no such quark model is predictive (at least 14 parameters for 10
  observables). Two later papers with a τ-dependent determinant differ: arXiv:2505.20395 (6 + τ for 8 ratios) and
  Liu, Ratz, Stewart, arXiv:2608.13796 (two couplings and τ, hierarchies from the cusp, an imperfect fit).
- **Supersymmetry** [L: A, Q4] supplies holomorphy, non-renormalisation and independence of the Kähler potential. "No
  paper constructs a non-supersymmetric version"; the review (Strumia, arXiv:2501.16427) needs the supersymmetry-
  breaking scale below the scale at which the modular symmetry is broken.
- **Not addressed in any paper read** [L: A, Q5, Q7]: bidoublets or several Higgs doublets per sector; Majorana
  couplings feeding θ̄; left-right parity, Pati–Salam or SO(10).
- **Without supersymmetry** [L: B, topic 1]. Polyharmonic Maass forms exist at every integer weight including zero and
  negative; the product of two is in general not one; generalised CP is consistent; "no radiative-stability argument
  is given". No paper treats θ̄ in that framework.
- **Parity models at one loop** [L: B, topic 2]. Kuchimanchi (arXiv:1408.6382 eq. 5; 2406.14480 eq. 25) and
  Senjanović–Tello (2004.04036 eq. 23): the term TB reproduced, with an unsuppressed third-family piece
  |θ̄| ~ f₃₃² h̃₃₃ h₃₃ |sin δ_CP|/4. It vanishes if F†F and the Dirac matrices are real. Kuchimanchi's P-and-CP solution
  (1009.5961, 1203.2772) makes them real and puts the CKM phase in a heavy vector-like quark family; it then has no
  leptonic CP violation and θ̄ ~ 10⁻¹² to 10⁻¹⁰ for heavy masses near the Planck scale.
- **The C-symmetric case** [L: B, end of topic 2]. Senjanović–Tello: with C as the left-right symmetry the mass
  matrices are symmetric, arg det is arbitrary, and "it makes no sense to speak of radiative corrections to
  theta-bar"; Kuchimanchi: with C and no P "axions would likely need to be added anyway". This is the case the
  modular model lands in below ⟨τ⟩ (section 5).

## 3. Tree level (S2) [C: `working/msc_tree.py`, `msc_tree_run2_output.txt`; `msc_lib.py`; confirmed Ref, `ref_tree.py`]

**Assignment.** F_i and F^c_i trivial singlets of weights (−k, 0, +k), the same for both (P); Φ, Σ, Δ_R weight 0.
A Dirac entry (i, j) carries the holomorphic forms of weight k_i + k_j:

        ( 0    0     a          )
    M = ( 0    b     g A(τ)     )     k = 6:  A = E₆,  B = E₄³,  C = E₆²
        ( a′   g′ A  d B + e C  )

P gives a′ = a\*, g′ = g\*, and b, d, e real (Hermitian couplings). CP as well gives a, g real.

**Why this assignment** [A, with T7; the level-1 part confirmed Ref by hand and by brute force over |k_i| ≤ 12]. For
one-dimensional representations and one common Higgs weight, a weight-zero determinant that is not identically zero
needs a permutation σ with k_i + k_σ(i) = 0 for every i (each factor's weight is non-negative and they sum to zero), so
with F and F^c sharing weights the set is (−k, 0, k); P excludes the papers' second option (−6, −2, 6)/(−6, 2, 6). A
physical phase needs an entry with two independent forms. Under the full modular group that first happens at weight 12
(level 1: E₄³, E₆²; level 3 one-dimensional representations: T7 counts 0, 1+1, 1, 1+1+1, 1+1, **2**+1+1 at weights 2
to 12; T7 was not recomputed by the referee), so k = 6. Lower weights are possible only if the symmetry is a subgroup
alone: Γ(3) with (−1, 0, 1) and 10 couplings per sector, or Γ(2) with (−2, 0, 2) [L: A, Q1].

| Check | Result |
|---|---|
| T1 modular covariance M(γτ) = D M(τ) D | 3.8×10⁻¹⁴ |
| T2 det M = −\|a\|² b for random τ, Hermitian couplings | 1.0×10⁻¹⁵ |
| T3 P covariance M(τ) = M(−τ\*)† | exact; M itself non-Hermitian at Re τ ≠ 0 (median 0.32 relative), Hermitian on Re τ = 0 |
| T4 arg det(M_u M_d) in the benchmark form, real light doublet, 500 random points | within 0.0 of {0, π}, with P and CP and with P only |
| T4 sign | π at 0.47 of random points; π iff b_u b_d < 0 (Ref: 2000 of 2000), a rephasing-invariant sign: one discrete condition |
| T5 charged-current CP violation, k = 6, real couplings | non-zero at generic τ; exactly zero on Re τ = 0 (Ref: also on Re τ = ½ and \|τ\| = 1) |
| T5 k = 6, Hermitian complex couplings, Re τ = 0 | non-zero: with P alone CP is broken explicitly by the couplings |
| T5 k = 4, real couplings | zero (10⁻²⁰): one form per entry, phases factor out |
| T6 d θ̄ / d phase(h₀, h₁, h₂, h₃) | 3.00, 0.00, 0.28, 2.98 (medians): the texture does not protect against a phase of the light doublet |

T4 holds for any real combination of Y_Φ and Y_Σ because the combination has the same texture [A]. T6 is the opening
the loop uses: det M_d = −a_d² b_d with a_d = h₂ a_Φ + k_q h₃ a_Σ, so a phase of the light doublet is a phase of the
determinant. (Run 1 of `msc_tree.py` printed 0.53 for h₂, a wrapping artefact found by the referee, m1; run 2 wraps
the difference. Nothing else changed between the runs.)

**τ is redundant for real couplings, exactly** [C: `msc_redund.py`; Ref S2]. M(τ) = D M₀ D with
D = diag(e^(−iα), 1, e^(iα)), α = arg E₆, and M₀ the texture with entries a, b, g|A|, |d B + e C| e^(iψ),
ψ = arg(d B + e C) − 2α. The same D serves Y_Φ, Y_Σ, F and F_L and has unit determinant, so F → D⁻¹F, F^c → D⁻¹F^c
removes τ from the renormalisable Lagrangian without an anomaly [Ref]. The map (d, e) → d B + e C is onto off the
CP-conserving lines. So with P and CP the model is a texture: complex symmetric matrices with zeros at 11 and 12 and
one phase each, five physical real numbers per matrix. (My numerical check reaches 3×10⁻⁸, limited by the conditioning
of the light masses.)

**Counting** [Ref M1, S2; `ref_count.py`, `ref_flat.py`]. The Lagrangian has 16 physical parameters in the benchmark
form: Y_Φ 5 + Y_Σ 5 + Majorana 5 + v_t 1 (the referee's invariant-rank count gives 15 without v_t and confirms that
the Majorana phase is physical and no phase was missed). **The 18 flavour observables of Test Y see only 15 of
them.** The 13 quark and charged-lepton observables depend on the 10 Dirac numbers. The light-neutrino matrix
m_ν = s v_t F − M_D F⁻¹ M_Dᵀ keeps the texture (zeros at 11 and 12, real 13, 22, 23, one complex 33 entry), so it
depends on five real combinations of the six numbers (a_F, b_F, g_F, |X_F|, ψ_F, v_t): by hand, and numerically the
18 × 16 Jacobian has rank 15 (sixteenth singular value 7×10⁻¹⁸). So the effective count is 15 for 18, with the three
spare relations all in the quark and charged-lepton sector and the neutrino sector 5 for 5, and one curve in (F, v_t)
leaves every low-energy flavour observable unchanged. With P only: 21 of 26 raw parameters, no spare.
`msc_rank_run1_output.txt` is superseded on two points: its "rank max 11" is finite-difference noise at one of 40
points (referee m3), and its closing line "18 real parameters for 18" counted τ, which is redundant.

## 4. Loop level (S3) [C: `working/msc_loop.py`, `msc_loop_run1_output.txt`, `msc_loop_output.json`]

The projection of tr[(M M†)²] on the 191 invariants was rebuilt for general complex family matrices (TB's 48 × 48
construction copied, not imported; TB's field points; fit residuals 5×10⁻¹⁵ to 7×10⁻¹⁵).

- **(a) Control.** TB's Hermitian case is reproduced: coefficient of element 12 = +0.584845 = −8 Im Tr(H Y S),
  elements 12 and 42 only. All-real matrices give 2×10⁻¹⁴.
- **(b) The identity for general matrices.** With Φ and Σ couplings only, independent complex symmetric F and F_L:

      element 12 (R R~ P S~, feeds Im M_u01):                 −8 Im Tr(H Y_Φ† Y_Σ),   H = F†F     (residual 1×10⁻¹⁴)
      element 42 (its L partner; no vev, does not feed θ̄):   −8 Im Tr(H_Lᵀ Y_Φ Y_Σ†)             (residual 5×10⁻¹⁵)

  In TB's stored blocks element 12 feeds Im M_u01 only (element 10 feeds both entries), so the response runs through
  the phase of the Σ_u admixture h₁ (referee m2). No other element that feeds the light doublet's block is sourced
  (elements 22, 25, 29 of type R L~ are sourced, not by these traces, and do not feed the block; the Dirac-only part
  sources 53, 55, 62, which do not feed it either). **Independent confirmation** [Ref S3, `ref_loop_toy.py`]: in the
  neutral-lepton matrix [[0, M_D], [M_Dᵀ, v F]] with M_D = p Y + s S, the |v|² part of tr[(N†N)²] is
  4 Tr(F†F M_D†M_D), whose coefficient of Im(p\* s) is −8 Im Tr(F†F Y†S); 60 draws, ratio −8.0000000000, no second
  trace. That the full model sources no other feeder rests on my projection alone.
- **(c) On the textures** (random couplings; feeders' norm over total norm):

  | Case | median | min | max |
  |---|---|---|---|
  | P and CP (real couplings), Re τ ≠ 0 | 5.6×10⁻³ | 2.1×10⁻⁴ | 0.22 |
  | P and CP, Re τ = 0 | 6×10⁻¹⁵ | | 1.4×10⁻¹⁴ |
  | P only (Hermitian complex couplings), Re τ = 0 | 1.4×10⁻² | 9.8×10⁻⁴ | 0.13 |
  | P only, Re τ ≠ 0 | 6.1×10⁻² | 2.1×10⁻³ | 0.24 |

  So the term is structurally non-zero whenever there is any CP violation. **Its leading piece is not TB's**
  (referee S4). For Hermitian matrices TB's trace needs two non-commuting Dirac matrices and a misaligned Majorana
  matrix, and vanishes for F†F ∝ 1. For non-Hermitian matrices neither condition is needed: the source is
  Tr(H · (Y_Φ†Y_Σ − Y_Σ†Y_Φ)/2i), and on the texture its leading piece is the third-family, alignment-independent
  term (F†F)₃₃ Im(Y_Φ†Y_Σ)₃₃ with Im(Y_Φ†Y_Σ)₃₃ = (d_Φ e_Σ − e_Φ d_Σ) Im(B\* C) = |Y₃₃||S₃₃| sin(ψ_Σ − ψ_Φ), the same
  two-form interference that makes the CKM phase, while Im(Y_Φ†Y_Σ)₁₁ = Im(Y_Φ†Y_Σ)₂₂ = 0 [C, Ref]. It is the
  analogue of Kuchimanchi's unsuppressed third-family piece [L: B].
- **(d) Size.** Quark sector of the texture fitted to 40 synthetic hierarchical targets (the ranges of
  `mf_common.synthetic_target`; 400 seeded starts each): **23 fitted** to 1 %, 17 not (costs 2.8 to 2400; whether
  the optimiser or inequalities of the texture, with 10 physical parameters for 10 observables, is not known). At
  each fitted point, 8 texture Majorana matrices with random real couplings (log-uniform over three decades, random
  signs), largest singular value 0.41 (K1's f₃), F_L = F; leading log from zero at Λ_b with TB's L = 3.503; exact
  response of arg det(M_u M_d) through K1's stored 4 × 4 doublet block and TB's Hessian blocks.

  | | \|θ̄\| |
  |---|---|
  | median of the 23 point medians | 5.5×10⁻⁵ |
  | range of point medians | 4.8×10⁻⁷ to 2.5×10⁻³ |
  | smallest of the 184 draws | 2.0×10⁻⁸ |
  | draws below 10⁻¹⁰ | none |
  | referee, own Majorana matrices incl. a K1-like hierarchy, heavy state in slot 3 | 5.2×10⁻⁵ to 5.9×10⁻⁵ |

  **How it compares with TB** (referee S4, S6). The invariant here is about 30 times TB's (median 6×10⁻⁵ against
  2.09×10⁻⁶), because the third-family piece is unsuppressed; the response is smaller (median d θ̄/d c₁₂ ≈ 5 against
  TB's 32). The similar θ̄ is a coincidence of the two factors. The comparator for the benchmark's Yukawa form is
  TB's 1.2×10⁻⁵, which TB trusts to a factor of ten.

  **Where it does not hold** (referee S5). If the Majorana matrix is dominated by its 22 entry the estimate falls
  linearly, because Im(Y_Φ†Y_Σ)₂₂ = 0: with b_F = 0.41 and g_F = |X_F| = ε the median is 5.7×10⁻⁷ (ε = 5×10⁻³),
  1.1×10⁻⁷ (10⁻³), 1.0×10⁻⁸ (10⁻⁴), 1.0×10⁻⁹ (10⁻⁵, with 13 % of draws below 10⁻¹⁰) [Ref]. "None of 184 draws below
  10⁻¹⁰" therefore reflects the three-decade range of my draws. That corner is a hierarchy, not a cancellation;
  whether neutrino data allow it is not known.

  **Disclosures on the fitted points** (referee S6). 9 of the 23 fitted τ lie within 0.02 of a CP-conserving line
  and two points sit on the fit's bound |d|, |e| = 50; since τ is redundant this is harmless for the matrices, but
  the listed τ values carry no information and the couplings as written are not O(1). Besides the two branches
  (heavy family in slot 3 or in slot 2), 8 points are on neither cleanly, so the output's |Y₃₃|, |S₃₃| columns are
  not third-family numbers at every point. The response sits in the light entries,
  d θ̄/d c₁₂ = 1.24 (2 a_Σ/a_Φ + b_Σ/b_Φ) + small terms [Ref, `ref_sens.py`, agreeing with my chain to 3×10⁻⁷]: ratios
  of the 13 and 22 couplings that a fit including the charged leptons would constrain and this one does not.

  Label: ESTIMATE. It inherits TB's leading-log and tree-level-response approximations and TB's unrefereed blocks,
  and adds: synthetic targets instead of the measured values, Majorana matrices not fitted to neutrino data, charged
  leptons not fitted, K1's block instead of H_b's. The logarithm starts at Λ_b; if the zero is set at ⟨τ⟩ above Λ_b
  it is larger, so in that respect the estimate is on the low side. I would trust the order of magnitude of the
  median, not the range's ends.

## 5. Reading

- **The symmetry removes the declared zeros at tree level, not the tension.** The 13 CP-odd zeros (and the main
  check's fourteenth) and the reality of the couplings follow from CP, given the three declarations of section 0. The
  loop term returns, through a leading piece that needs no misalignment at all.
- **Why, structurally** (referee S8). P and CP both act as τ → −τ\*, so their product C leaves τ fixed and stays
  exact. Below ⟨τ⟩ the model is the C-symmetric left-right model: symmetric Dirac matrices and F_L = F. For that case
  the literature says arg det is not protected (section 2).
- **One unfixed parameter remains, as in TB** (referee M1; this replaces the refereed text's "no free phase left, so
  θ̄ would be a number fixed by the flavour fit", which is withdrawn). Along the curve in (F, v_t) that leaves all
  flavour observables unchanged, Im Tr(F†F Y_Φ†Y_Σ) is not constant: its derivative along the curve is 0.1 to 2 times
  its value at the 9 points the referee tried, and it changed sign on 2 of the 9 curves followed (at O(1) couplings,
  not at data-like points, and not against the v_t band or f_max). So the leading term can be cancelled by a
  parameter that only heavy-neutrino physics (leptogenesis, K1's history) could fix. The modular version is not
  sharper than TB.
- **Without supersymmetry the tree-level zero is not protected.** A CP-odd quartic, or a θ term, may appear with a
  coefficient that is a modular-invariant function of (τ, τ̄), odd under τ → −τ\*; nothing but holomorphy forbids it,
  and the loop term of section 4 is exactly such a function [A].
- **The literature's working exit is a different model** [L: B]. P and CP with real Standard-Model Yukawa couplings
  and the CKM phase from heavy vector-like quarks: the loop term vanishes at leading order and θ̄ ~ 10⁻¹² to 10⁻¹⁰.
  It adds a vector-like family and removes leptonic CP violation. The record grades the class net ≥ 0 (E3), and K1's
  history uses leptonic phases (TB §5), so it is not a route here without a separate check.

**R5 line.** The count does not fall. θ̄ stays declared (construction), and D1 "real couplings" stays class X
(benchmark). T_hard stays 7. Two statements of different grade (referee m5):
- the route "modular invariance with P supplies θ̄" is **CLOSED as an input reducer**, by the trade of section 0
  item 4 alone (argued; E3's class), independent of any estimate;
- the size of the regenerated angle, about 5×10⁻⁵ at the median, is **ESTIMATE grade**, with the 22-dominated corner
  and the unfixed parameter as its stated exceptions.
As a flavour texture the assignment is MODEL-BUILDING (below).

## 6. What is left that could be run, and whether to

- **Test of the texture as a flavour model.** P and CP, weights (−6, 0, 6), benchmark Yukawa form: 15 effective
  parameters for 18 observables, the three spare relations in the quark and charged-lepton sector (10 numbers for 13
  observables) and none in the neutrino sector, so it cannot predict δ_PMNS, the lightest mass or m_ββ. 23 of 40
  generic quark targets were reachable. It could reuse MF4's engine with the singlet texture. The loop angle would
  not be a number at an admitted fit but a function on the one-parameter family of section 5, so a decision clause
  would have to ask whether that family reaches |θ̄| < 10⁻¹⁰ and at what tuning. I do not recommend it as a route to
  θ̄. As a flavour test it is a three-relation test of the quark and charged-lepton masses on the construction; my
  prior that the measured data pass it is about 10 % (the benchmark form ties M_e to M_u and M_d, and SR0's relation
  already failed for Hermitian matrices).
- **A rider for Test MF4** (another session's test, not frozen when this was written): report arg det(M_u M_d) at each
  admitted fit. In MF4's triplet assignment the determinant has weight 12, so I expect an O(1) value at Re τ ≠ 0
  [I, not computed]. That is the owning session's decision.
  *Superseded the same day: MF4 was withdrawn before freezing and the value was computed there (median 1.2 rad).
  See section 10, which also lowers the prior of the bullet above.*
- **Not recommended:** the Γ(3)- or Γ(2)-only variants (more couplings, no gain); the non-holomorphic framework (the
  tree-level argument is lost).

## 7. Not done

- No neutrino sector: the Majorana matrices are random textures, not fits; type II and v_t not included in the code.
- No fit to measured data, so nothing here says whether the texture fits the real quark and lepton masses.
- No two-loop terms, thresholds or dimension-six operators (TB §4.3 estimates apply unchanged).
- The response uses K1's block and TB's Hessian blocks, which are unrefereed; the referee used them too.
- The 17 unreached targets were not examined.
- The curve of section 5 was not followed at a data-like point, nor against the v_t band, f_max or K1's history.
- Whether neutrino data allow a 22-dominated Majorana matrix.
- The level-3 enumeration covers one-dimensional representations under the full modular group only, and was not
  recomputed by the referee. "One form per entry conserves CP" was checked at level 1 only.
- The τ-dependent potential and θ term of sections 0 and 5 are argued, not constructed.
- Literature: the sub-agents list what they did not open (LIT_MSC_A end; LIT_MSC_B l.243 ff.). The referee compared
  this note with the two files, not with the papers.

## 8. Refereeing

`working/referee_msc/REFEREE_MSC.txt` (independent sub-agent, no prior context, own code, no web search). Verdict
SOUND WITH CORRECTIONS: the three verdict lines stand; one headline claim withdrawn (M1). Confirmed with its own code:
T1–T6, the weight argument, the exact redundancy of τ, the Lagrangian count, the loop identity with its factor, the
re-evaluation of the 23 fits (within 3×10⁻⁴ of their targets) and the size of the invariant. All record quotations
were found correct. Dispositions: `DISPOSITIONS_MSC.txt`.

## 9. Files

`BRIEF.txt`; `LIT_MSC_A.txt`, `LIT_MSC_B.txt`; `NOTE.md` (this file); `DISPOSITIONS_MSC.txt`;
`working/NOTE_as_refereed.md`; `working/msc_lib.py`; `msc_tree.py` + `msc_tree_run1_output.txt` (before the T6 fix)
and `msc_tree_run2_output.txt`; `msc_rank.py` + output (superseded on two points, section 3); `msc_redund.py` +
output; `msc_loop.py` + `msc_loop_run1_output.txt` (with Python's stderr warnings from failed trial points) +
`msc_loop_output.json`; `working/referee_msc/` (the report, nine scripts and their outputs). Python 3.11.9,
numpy 2.3.3, scipy 1.16.2. Read-only inputs: TB's `s2_hess_blocks.npz`,
`N/gl_joint_nt2_2026-11-11/gljn2/out/S2_c1_it1.json`, `N/gl_mechanisms_2026-11-06/glhe/basis_191.pkl`, W1's
`fields.py` and `invariants.py`.

## 10. Addendum (30 Nov, later): cross-reference with the closure of Test MF4

*Appended at the author's request ("Add cross-reference") after refereeing; sections 0–9 are unchanged except the
dated line in section 6. Not refereed. Nothing here was computed; it relates two results of the same day.*

Another session wrote up the triplet branch of the modular route while this scoping ran (commit 4dd2f02f, corrected
by its commit 82de74c4):
`N/modular_flavour_scoping_2026-11-29/NOTE.md` §6, with Test MF4 **withdrawn before freezing**
(`RESULTS_2026-11-30_testMF4_modular_weight4.md`, banner; two pre-freeze referee reports in
`N/test_mf4_2026-11-30/`, both REVISE). Citations of "the MF4 protocol" in sections 1 and 3 are to that last draft.

- **What that note found** [R: MF0 NOTE §6]. For triplet families at weight 4: off the P loci θ̄_tree is O(1) (median
  1.2 rad); on Re τ = 0, ±½ it is 0 or π but the Dirac matrices are Hermitian, so Test SR0's no-go applies; near the
  cusp θ̄ and the Hermiticity defect shrink together. Its reading, "an argument, not a theorem": in that model a
  natural θ̄ and an escape from SR0 pull in opposite directions.
- **Its own correction, §6b (commit 82de74c4, after a referee re-read of S9 §7)** [R: MF0 NOTE §6b, `cusp_far.py`].
  The dichotomy was overstated: at Im τ ≈ 5–6 the tree-level θ̄ reaches 10⁻¹⁰ without tuning (71 % of points on the
  viable branch) while the light states stay misaligned by 0.03–0.05 rad. "Status corrected: weight 4 is open,
  confined to the near-cusp window Im τ ≈ 5–6"; whether that misalignment relieves SR0 was not computed; a successor
  test (MF4 restricted to Im τ ∈ [4.5, 7]) is named there.
- **What this scoping adds to that window** [I, not computed for the triplet model]. "θ̄ natural" in §6b is a
  tree-level statement. The one-loop term is separate: TB's Im Tr(F†F [Y_Φ, Y_Σ]) for Hermitian matrices, and its
  generalisation −8 Im Tr(F†F Y_Φ† Y_Σ) here, need only CP violation in the Yukawa and Majorana matrices, which the
  triplet model has through its couplings (T5's P-only case). On TB's and this note's estimates it gives 10⁻⁵ to 10⁻⁴
  unless a phase is tuned or the Majorana matrix is special. A successor test that drops the θ̄ constraint because
  the tree-level value is small would still owe this term.
- **Its open item is this scoping.** MF0 §6 lists as not computed "any θ̄-removing modular mechanism (e.g. weight
  conditions of Feruglio–Strumia–Titov 2023, not read here), which under P would face equal weights for F and F^c".
  Equal weights are what that mechanism's simplest model has (section 2), so P is no obstacle.
- **Where the singlet assignment sits relative to the dichotomy.** With weights (−6, 0, 6) arg det(M_u M_d) is 0 or π
  for every τ while the matrices are far from Hermitian (T3: median 0.32 relative), so the dichotomy's first horn does
  not hold for it: it is specific to assignments whose determinant has non-zero weight. The angle returns at one loop
  instead (section 4), so the conclusion for the count is the same.
- **A result of the MF4 referee that bears on section 6** [R: `N/test_mf4_2026-11-30/referee_prefreeze.txt`, script
  `ref_mf4b`, "generic, not ModelMF", and its S1]. For any complex symmetric Dirac matrices with
  M_e = 0.0626 M_u − 3 M_d, left and right rotations are tied and SR0's tension survives with continuous phases in
  place of signs: minimum lepton χ² 821 at central quark values at m_R (2 % errors; m_e fits, m_μ comes out 43 MeV
  against 100). Its run with quark nuisances was stopped for time, and the script is not in the record. With P and CP
  the texture of section 3 is complex symmetric, so this applies to it [I]: **the three spare relations of section 6
  are expected to fail on the charged leptons**, on that referee's computation with measured values (not mine, and
  not re-run here). My prior that the measured data pass the texture test falls from about 10 % to about 2 %. With P
  only the 23 and 32 entries differ (g A and g\* A), the matrices are not symmetric and the result does not apply, but
  that version has no spare relation (21 of 26) and breaks CP by its couplings.
- **Net** (as of commit 82de74c4). For "modular level-1 or level-3 flavour under the construction's parity, in the
  benchmark's Yukawa form": triplets are excluded by algebra at weight 2 and, at weight 4, open only in the near-cusp
  window of §6b (not tested by a fit; the loop term above still owed); singlets with a weight-zero determinant are
  closed as a route to θ̄ by the loop term here and, with CP, expected to fail the charged leptons by the
  symmetric-matrix result above. Not covered by either note: Higgs fields in 1′ or 1″; the Φ̃/Σ̃ couplings (no
  predictions possible there, MF0 §5); non-holomorphic forms.
