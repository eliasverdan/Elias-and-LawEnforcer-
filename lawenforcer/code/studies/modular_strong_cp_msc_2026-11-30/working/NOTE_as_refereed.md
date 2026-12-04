# Scoping MSC: modular invariance and the strong-CP angle on the construction (30 Nov 2026)

*Exploratory scoping at the author's request ("Yes, scope it", 30 Nov), after the main session's survey of open angles.
The brief (`BRIEF.txt`) fixed the steps, verdict classes and priors before anything was computed. Not a frozen test.
**Unrefereed** when written; if `DISPOSITIONS_MSC.txt` exists in this folder it takes precedence. Nothing outside this
folder was edited. No fit to the measured flavour data was made.*

Tags: **[R]** the record (file, line); **[C]** computed here (`working/`, script and output named); **[L]** literature
(`LIT_MSC_A.txt`, `LIT_MSC_B.txt`: two delegated reads at source, with their own [V]/[A]/[U] tags); **[A]** argued here;
**[I]** inference. N = `spectral_route_2026-09/notes/`. TB = Scoping TB, `N/theta_bar_scoping_2026-11-11/`
(TB-TENSION, unrefereed, with a main-session check).

## 0. Bottom line

**MSC-TREE-YES and MSC-LOOP-TENSION. The count of declared inputs does not fall (R5 not met).**

1. **Tree level works, by symmetry.** The published mechanism (Feruglio, Strumia, Titov, arXiv:2305.08908 [L]) fits the
   construction's parity P without change: its simplest model already gives left- and right-handed fields the same
   modular weights (−6, 0, 6), which is what P requires. In the benchmark's Yukawa form (Φ and Σ only), with P acting
   as τ → −τ\*, the determinant of every Dirac mass matrix is a real constant for every τ, so θ̄ is exactly 0 or π at
   tree level while the charged-current CP violation is non-zero once Re τ ≠ 0 [C].
2. **It rests on a declaration the record cannot source.** The zero needs holomorphic Yukawa couplings. Every paper
   read gets holomorphy from supersymmetry, and none builds a version without it [L]. In the non-supersymmetric
   modular framework (Qu, Ding, arXiv:2406.02527) forms of negative weight exist and products of forms leave the
   space, so neither the texture zeros nor the constant determinant survive [L, the second half is the reader's
   inference]. The record's strict K2 excludes superpartners at any mass [R], so here holomorphy is a declared
   premise, and so is "the scalar potential does not depend on τ".
3. **The loop brings the angle back at the old size.** With Re τ ≠ 0 the Dirac matrices are not Hermitian (the
   modulus breaks P), and TB's one-loop term generalises to an exact identity, coefficient of the Φ–Σ mixing
   coupling (element 12) = −8 Im Tr(F†F Y_Φ† Y_Σ) [C]. It does not vanish on the texture. At 23 data-like points
   (synthetic hierarchical quark targets, random texture Majorana matrices) the leading-log estimate is
   **|θ̄| ≈ 5×10⁻⁵ (median; point medians 5×10⁻⁷ to 2.5×10⁻³; none of 184 draws below 10⁻¹⁰; smallest 2×10⁻⁸)** [C,
   ESTIMATE]. TB found 1.2×10⁻⁵ and 8.2×10⁻⁵ without the symmetry.
4. **What the principle would trade.** Out: the 13 declared CP-odd zeros and the "real couplings" item, at tree level
   only. In: a modulus and its expectation value, holomorphy without supersymmetry, a τ-independent potential, the
   weight assignment, one sign. And the angle still needs a tuning of about 10⁻⁵, now with no free phase left to tune
   (section 5). The record's general expectation for this class (a CP symmetry broken by an added sector: "net ≥ 0",
   deeper-theories E3 [R]) is confirmed for the modular realisation.

**Correction to the main session's chat statement of 30 Nov** ("the record has not touched this"): the record had not
run the modular mechanism, but it had graded the class. Deeper-theories E3 (`N/deeper_theories_2026-11-15/working/
Q_SCREEN_B.txt` l.147–154, RELOCATES), premise inventory P16 and Scoping CPS (`NOTE.md` l.62–64; DISPOSITIONS_CPS
FINAL) all say a spontaneously broken CP needs an added sector and is count-neutral or worse. That should have been
quoted before the route was offered.

## 1. Record check (S0)

- **θ̄ at the benchmark** [R: TB SCOPING_REPORT §0, §2.2, §4.2; MAIN_CHECK]. 13 parity-even CP-odd quartic couplings
  are zero at Λ_b by declaration; six combinations feed θ̄ at tree level; the one-loop Yukawa term regenerates them
  through Im Tr(F†F [A, B]) traces; θ̄(m_R) ≈ 1.2×10⁻⁵ (two Dirac matrices) and 8.2×10⁻⁵ (four), estimate grade.
  TB's own exits: "a tuned phase ... or new structure (CP as a symmetry broken softly with extra matter, or an axion)".
  MAIN_CHECK adds a fourteenth declared zero (the common phase of the parity partners).
- **The CP premise** [R: DISPOSITIONS_CPS FINAL, refereed MINOR]. "At the benchmark a CP symmetry of the start leaves
  no CP violation, so it cannot be the reason for real couplings; keeping it needs added content." The modulus is such
  added content: CP is broken by ⟨τ⟩, not by the scalar vacuum, so CPS's closure does not apply to it and its
  "trade of D1 for a declared sector" does.
- **Parity on the modulus** [R: MF4 protocol §1.2; MF-PR pre-freeze referee `ref_mf1`]. P requires
  M(τ) = M(−τ\*)† for each Dirac coupling matrix; P forces F and F^c into the same representation and weight; the
  singlet assignment F = F^c = 1 ⊕ 1′ ⊕ 1″ with per-family weights is P-compatible and not covered by MF4 (referee M2).
  Scoping MF0's sentence "all couplings are real and Re τ is the only source of CP" [I there] is right for P and wrong
  for CP: P alone makes the coupling matrices Hermitian, not real (section 3).
- **Not in the record** (keyword search of N/ for the mechanism's papers, "QCD angle", "weight-zero", "Strumia",
  "Nelson-Barr": hits only in E3, CPS and unrelated literature lists; several searches hit the tool's time limit, so
  this is not exhaustive): the modular mechanism itself, and TB's identity for non-Hermitian matrices.

## 2. Literature (S1)

Read at source by two sub-agents; their files give sections and equations. What this note uses:

- **Mechanism** [L: A, Q1]. CP-invariant N = 1 supersymmetric theory; CP acts as τ → −τ†; real couplings; θ_QCD = 0;
  CP broken only by ⟨τ⟩. det(Y_u Y_d) is a modular form of weight Σ(2k_Q + k_u + k_d) + 3(k_Hu + k_Hd); if that is
  zero it is a τ-independent real constant. Simplest model: level 1, k_Q = k_u = k_d = (−6, 0, 6), Higgs weight 0,
  entries 11, 12, 21 zero, constants at 13, 22, 31, E₆ at 23 and 32, c E₄³ + c′ E₆² at 33; seven real couplings per
  sector.
- **The CKM phase** [L: A, Q2] needs two independent forms of one weight and representation in some entry; with one
  form per entry all phases factor out.
- **Hierarchies** [L: A, Q3] come from coupling ratios and the factors (2 Im τ)^(k/2), not from small forms. No quark
  model in these papers is predictive (at least 14 parameters for 10 observables).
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

## 3. Tree level (S2) [C: `working/msc_tree.py`, `msc_tree_run1_output.txt`; `msc_lib.py`]

**Assignment.** F_i and F^c_i trivial singlets of weights (−k, 0, +k), the same for both (P); Φ, Σ, Δ_R weight 0.
A Dirac entry (i, j) carries the holomorphic forms of weight k_i + k_j:

        ( 0    0     a          )
    M = ( 0    b     g A(τ)     )     k = 6:  A = E₆,  B = E₄³,  C = E₆²
        ( a′   g′ A  d B + e C  )

P gives a′ = a\*, g′ = g\*, and b, d, e real (Hermitian couplings). CP as well gives a, g real.

**Why this assignment** [A, with T7]. A weight-zero determinant that is not identically zero needs a permutation σ
with k_i + k_σ(i) = 0 for every i (each factor's weight is non-negative and they sum to zero), so with F and F^c
sharing weights the set is (−k, 0, k). A physical phase needs an entry with two independent forms. Under the full
modular group that first happens at weight 12 (level 1: E₄³, E₆²; level 3 one-dimensional representations: T7 counts
0, 1+1, 1, 1+1+1, 1+1, **2**+1+1 at weights 2 to 12), so k = 6. Lower weights (−1, 0, 1) are possible only if the
symmetry is the subgroup Γ(3) alone, with 10 couplings per sector [L: A, Q1].

| Check | Result |
|---|---|
| T1 modular covariance M(γτ) = D M(τ) D | 3.8×10⁻¹⁴ |
| T2 det M = −\|a\|² b for random τ, Hermitian couplings | 1.0×10⁻¹⁵ |
| T3 P covariance M(τ) = M(−τ\*)† | exact; M itself non-Hermitian at Re τ ≠ 0 (median 0.32 relative), Hermitian on Re τ = 0 |
| T4 θ̄_tree in the benchmark form, real light doublet, 500 random points | within 0.0 of {0, π}, with P and CP and with P only |
| T4 sign | θ̄ = π at 0.47 of random points: one discrete sign condition on the couplings |
| T5 charged-current CP violation, k = 6, real couplings | non-zero at Re τ ≠ 0; exactly zero on Re τ = 0 |
| T5 k = 6, Hermitian complex couplings, Re τ = 0 | non-zero: with P alone CP is broken explicitly by the couplings |
| T5 k = 4, real couplings | zero (10⁻²⁰): one form per entry, phases factor out |
| T6 d θ̄ / d phase(h₀, h₁, h₂, h₃) | 3.00, 0.00, 0.53, 2.98 (medians): the texture does not protect against a phase of the light doublet |

T4 holds for any real combination of Y_Φ and Y_Σ because the combination has the same texture [A]. T6 is the opening
the loop uses: det M_d = −a_d² b_d with a_d = h₂ a_Φ + k_q h₃ a_Σ, so a phase of h₃ is a phase of the determinant.

**τ is redundant for real couplings** [C: `msc_redund.py`, `msc_rank.py`]. Each Dirac matrix has five physical real
numbers (a, b, g|A|, |d B + e C|, and the phase ψ = arg(d B + e C) − 2 arg A). Any τ off the CP-conserving lines gives
the same family of matrices: 200 random pairs (τ, τ′) reproduce all 13 quark and charged-lepton observables to
3×10⁻⁸. So with P and CP the model is a texture: complex symmetric matrices with zeros at 11 and 12 and one phase each.
Count in the benchmark form: Y_Φ 5 + Y_Σ 5 + Majorana 5 + v_t 1 = **16 physical parameters for the 18 flavour
observables of Test Y** (the Majorana sector counted, not coded). With P only: 7 + 7 + more, no spare.

## 4. Loop level (S3) [C: `working/msc_loop.py`, `msc_loop_run1_output.txt`, `msc_loop_output.json`]

The projection of tr[(M M†)²] on the 191 invariants was rebuilt for general complex family matrices (TB's 48 × 48
construction copied, not imported; TB's field points; fit residuals 5×10⁻¹⁵ to 7×10⁻¹⁵).

- **(a) Control.** TB's Hermitian case is reproduced: coefficient of element 12 = +0.584845 = −8 Im Tr(H Y S),
  elements 12 and 42 only. All-real matrices give 2×10⁻¹⁴.
- **(b) The identity for general matrices.** With Φ and Σ couplings only, independent complex symmetric F and F_L:

      element 12 (R R~ P S~, feeds Im M_u01 and Im M_d01):   −8 Im Tr(H Y_Φ† Y_Σ),   H = F†F     (residual 1×10⁻¹⁴)
      element 42 (its L partner; no vev, does not feed θ̄):   −8 Im Tr(H_Lᵀ Y_Φ Y_Σ†)             (residual 5×10⁻¹⁵)

  No other element that feeds the light doublet's block is sourced. (Elements 22, 25, 29 of type R L~ are sourced but
  not by these four traces, residual 0.8, and they do not feed the block; the Dirac-only part sources 53, 55, 62, which
  do not feed it either.) Equivalently the source is Tr(H · (Y_Φ†Y_Σ − Y_Σ†Y_Φ)/2i): it vanishes for every H only if
  Y_Φ†Y_Σ is Hermitian.
- **(c) On the textures** (random couplings; feeders' norm over total norm):

  | Case | median | min | max |
  |---|---|---|---|
  | P and CP (real couplings), Re τ ≠ 0 | 5.6×10⁻³ | 2.1×10⁻⁴ | 0.22 |
  | P and CP, Re τ = 0 | 6×10⁻¹⁵ | | 1.4×10⁻¹⁴ |
  | P only (Hermitian complex couplings), Re τ = 0 | 1.4×10⁻² | 9.8×10⁻⁴ | 0.13 |
  | P only, Re τ ≠ 0 | 6.1×10⁻² | 2.1×10⁻³ | 0.24 |

  So the term is structurally non-zero whenever there is any CP violation. On the texture the 33 entry alone gives
  (Y_Φ†Y_Σ)₃₃ ∋ X_Φ\* X_Σ with Im = (d_Φ e_Σ − e_Φ d_Σ) Im(B\* C), the same two-form interference that makes the CKM
  phase [A].
- **(d) Size.** Quark sector of the texture fitted to 40 synthetic hierarchical targets (the ranges of
  `mf_common.synthetic_target`; 400 seeded starts each): **23 fitted** to 1 %, 17 not (costs 2.8 to 2400). At each
  fitted point, 8 texture Majorana matrices with random real couplings (log-uniform over three decades, random signs),
  largest singular value 0.41 (K1's f₃), F_L = F; leading log from zero at Λ_b with TB's L = 3.503; exact response of
  arg det(M_u M_d) through K1's stored 4 × 4 doublet block and TB's Hessian blocks.

  | | \|θ̄\| |
  |---|---|
  | median of the 23 point medians | 5.5×10⁻⁵ |
  | range of point medians | 4.8×10⁻⁷ to 2.5×10⁻³ |
  | smallest of the 184 draws | 2.0×10⁻⁸ |
  | draws below 10⁻¹⁰ | none |

  Label: ESTIMATE. It inherits TB's leading-log and tree-level-response approximations and TB's unrefereed blocks,
  and adds: synthetic targets instead of the measured values, Majorana matrices not fitted to neutrino data, charged
  leptons not fitted (their masses at the fitted points are unconstrained outputs), K1's block instead of H_b's. The
  fitted points include both branches of the texture (heavy family in slot 3 or in slot 2), so the columns |Y₃₃|,
  |S₃₃| of the output are not "third-family" numbers at every point. I would trust the order of magnitude of the
  median, not the range's ends.

## 5. Reading

- **The symmetry removes the declaration, not the tension.** At tree level the 13 CP-odd zeros (and MAIN_CHECK's
  fourteenth) and the reality of the couplings follow from CP, given a τ-independent potential. The loop term has the
  same form and size as in TB, because it needs only two non-commuting Dirac matrices and a misaligned Majorana
  matrix, and the modulus makes all three complex at once.
- **Sharper than TB in one respect** [I]. TB could cancel the leading term by tuning a phase that no observable fixes.
  With P and CP the texture has 16 physical parameters for 18 observables and no free phase, so θ̄ would be a number
  fixed by the flavour fit. The estimate puts it five orders above the bound unless the fit happens to sit on the zero
  surface of one real function.
- **Without supersymmetry the tree-level zero is not protected.** A CP-odd quartic may appear with a coefficient that
  is a modular-invariant function of (τ, τ̄), odd under τ → −τ\*; nothing but holomorphy forbids it, and the loop term
  of section 4 is exactly such a function [A].
- **The literature's working exit is a different model** [L: B]. P and CP with real Standard-Model Yukawa couplings
  and the CKM phase from heavy vector-like quarks: the loop term vanishes at leading order and θ̄ ~ 10⁻¹² to 10⁻¹⁰.
  It adds a vector-like family and removes leptonic CP violation. The record grades the class net ≥ 0 (E3), and K1's
  history uses leptonic phases (TB §5), so it is not a route here without a separate check.

**R5 line.** The count does not fall. θ̄ stays declared (construction), and D1 "real couplings" stays class X
(benchmark). T_hard stays 7. Grade for the route "modular invariance with P supplies θ̄": **CLOSED as an input
reducer at estimate grade; MODEL-BUILDING as a flavour texture** (below).

## 6. What is left that could be run, and whether to

- **Test of the texture as a flavour model.** P and CP, weights (−6, 0, 6), benchmark Yukawa form: 16 parameters for
  18 observables, so in principle predictive, and 23 of 40 generic quark targets were reachable. It could reuse MF4's
  engine with the singlet texture, and θ̄_loop could be a decision clause computed at each admitted fit. My prior that
  it both fits the measured data and gives θ̄ < 10⁻¹⁰: about 1 %. I do not recommend it as a route to θ̄. It would be a
  clean construction-specific negative if the author wants one for the flavour note (S9).
- **A rider for Test MF4** (another session's test, not frozen when this was written): report arg det(M_u M_d) at each
  admitted fit. In MF4's triplet assignment the determinant has weight 12, so I expect θ̄_tree = O(1) at Re τ ≠ 0
  [I, not computed]. That is the owning session's decision.
- **Not recommended:** the Γ(3)-only variant (more couplings, no gain); the non-holomorphic framework (the tree-level
  argument is lost).

## 7. Not done

- No neutrino sector: the Majorana matrices are random textures, not fits; type II and v_t not included.
- No fit to measured data, so nothing here says whether the texture fits the real quark and lepton masses.
- No two-loop terms, thresholds or dimension-six operators (TB §4.3 estimates apply unchanged).
- The response uses K1's block and TB's Hessian blocks, which are unrefereed.
- The level-3 enumeration covers one-dimensional representations under the full modular group only.
- The τ-dependent potential of section 5 is argued, not constructed.
- Literature: the sub-agents list what they did not open (LIT_MSC_A end; LIT_MSC_B l.243 ff.).

## 8. What a referee should check first

1. The identity −8 Im Tr(H Y_Φ† Y_Σ) for element 12 with an independent construction, and that no other feeder is
   sourced.
2. T2 and T4 by hand (det M = −|a|² b; the benchmark combination keeps the texture), and the sign statement.
3. Whether "τ is redundant" is exact (my check reaches 3×10⁻⁸, limited by the light masses' conditioning).
4. The count 16 for 18, including the Majorana sector and whether P and CP together leave any further phase.
5. Section 4(d): are the fitted points sensible model points, and does the estimate survive a different choice of
   Majorana matrices (hierarchical like K1's) and of the block (H_b)?
6. The record and literature quotations, against the dispositions files and the two LIT files.

## 9. Files

`BRIEF.txt`; `LIT_MSC_A.txt`, `LIT_MSC_B.txt`; `NOTE.md` (this file);
`working/msc_lib.py`, `msc_tree.py` + `msc_tree_run1_output.txt`, `msc_rank.py` + output, `msc_redund.py` + output,
`msc_loop.py` + `msc_loop_run1_output.txt` (with Python's stderr warnings from failed trial points) +
`msc_loop_output.json`. Python 3.11.9, numpy 2.3.3, scipy 1.16.2. Read-only inputs: TB's `s2_hess_blocks.npz`,
`N/gl_joint_nt2_2026-11-11/gljn2/out/S2_c1_it1.json`, `N/gl_mechanisms_2026-11-06/glhe/basis_191.pkl`, W1's
`fields.py` and `invariants.py`.
