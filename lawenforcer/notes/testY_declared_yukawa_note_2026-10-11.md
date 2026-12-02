# Test Y: a declared Spin(10)-factorised Yukawa tensor at the programme's scales -- frozen protocol (11 October 2026)

*Written at the author's request of 10 Oct 2026 ("yes, build Test Y"), from the scoping report
`notes/declared_yukawa_scoping_2026-10-10/NOTE.md` (section 4).*
- *Refereed before the freeze (11 Oct; `notes/test_y_2026-10-11/referee_2026-10-11.txt`). Section 0.4 lists the
  changes made in response.*
- *The author's instruction to build the test is taken as the approval to freeze and run.*
- *Frozen before any fit to the real data. Everything above the marker line at the end is frozen. Results are appended
  below it, and deviations are recorded there as deviations, with the verdict under the frozen rules always reported
  first.*

## 0. Purpose, rules and inputs

### 0.1 The question

- **The principle P-Y (declared, not derived).** At three families the construction's J-real Dirac and Majorana menu is
  Sym²(16 ⊗ C³) = (10 ⊕ 126) ⊗ Sym²(C³) ⊕ 120 ⊗ Λ²(C³) [R: DIP inventory §3; `notes/flavour_scoping_2026-10-10/`].
  - P-Y: the Yukawa tensor carries one family matrix per Spin(10) label of the menu: Y₁₀ and Y₁₂₆ symmetric, Y₁₂₀
    antisymmetric.
  - Within a label the Higgs directions are the vacuum's.
- **Why it is declared.** Spin(10) and Spin(6,4) are not symmetries of D_F, so the construction does not supply P-Y.
  By the 7 Oct screen, a test of P-Y tests the principle, which any Pati–Salam model can adopt. It does not test the
  bundle.
- **What the programme adds.**
  - The Majorana VEV is fixed: M_νc = w Y₁₂₆ with w = √2 m_R/g_R, where m_R comes from the gauge data.
  - The type-II VEV's size comes from BAU-S.
  - Published fits tune both. Here the seesaw scale relative to the fitted matrices still runs through the (15,2,2)
    doublet VEV v₁₂₆, which is confined to a window (section 1.3), not fixed. The scoping note was corrected on this
    point on 11 Oct.
- **The question.** With these inputs, can P-Y fit the 18 measured flavour observables (section 2.3)? If it can, what
  does it predict for δ_PMNS, the lightest neutrino mass (and Σm_ν), m_ββ and the ordering?

### 0.2 Rules

1. **Freezing.** Nothing above the marker changes after freezing.
   - The frozen record is the sha256 of the raw bytes up to and including the marker text (not its newline). The
     marker occurs exactly once.
   - The file is LF and is never re-saved after the freeze. Results are appended in binary mode.
2. **Scripts.**
   - The scripts are `scripts/ty_common.py`, `ty_controls.py` and `ty_run.py`.
   - Each checks, at start-up:
     - the frozen-prefix hash;
     - the runtime: the Codex 3.12 interpreter, with numpy 2.5.3 and scipy 1.18.1 from `scripts/_deps`, and the
       single-thread BLAS pins;
     - the pinned inputs (section 0.3).
   - Each refuses a real run until EXPECTED_SHA is set.
   - No module of an earlier test is imported. `bau_common.py` is pinned as the source of four typed constants (m_R,
     w, f_max, η), which K-0 compares with it. Its IN['MD'] enters only the reported cross-check K-5.
   - `ty_run.py` refuses a dry run on the real data (TY_DRY=1 requires TY_DEV_SYN=1).
   - It also refuses a real run whose controls record was written under another prefix or another `ty_common.py`.
3. **Records.**
   - Logs: `results/ty_<name>_runN_output.txt`. Records: `results/ty_<name>_runN.json`, plus a per-job checkpoint
     `results/ty_run_runN_checkpoint.jsonl`.
   - Failed runs are kept.
   - A dry run (environment TY_DRY=1) writes only to `notes/test_y_2026-10-11/dry/`.
4. **Variants outside the set.** A variant that is not in section 4.4 may be reported, but it cannot change a verdict.
5. **Blindness.** Before the freeze no fit to the real data was run, for any form, ordering or variant. Section 0.4
   lists what was evaluated.

### 0.3 Inputs

- **Programme scales**, typed from `scripts/bau_common.py` IN (sha256 ae0bb13f...f7d4; the frozen inputs of Tests
  BAU, BAU-S and Q-Λ):
  - m_R = 4.517989547496192 × 10¹³ GeV;
  - w = 1.1815567500730402 × 10¹⁴ GeV (= √2 m_R/g_R, g_R(m_R) = 0.540761);
  - f_max = 1.588199082971082, the largest Y₁₂₆ eigenvalue that stays perturbative up to Λ (DIP B3, c_f = 17/2,
    ceiling √(4π));
  - η = 0.7674424660487358 (reported cross-check only).
- **Type-II band**, from `results/bau_sign_run_run1.json` (sha256 ec704a03...2472), the record of Test BAU-S run 1.
  - Its `sign_ranges` (job S-sign) over the strict passes of H1 and H2 give v_t ∈ [3.271816833369664 × 10⁻¹¹,
    1.0082780113566181 × 10⁻¹⁰] GeV.
  - All have v_t > 0 (n_vt_neg = 0).
- **Data at M_Z:**
  - running masses at M_Z (full SM, MS-bar): Huang and Zhou, PRD 103 (2021) 016010;
  - CKM: PDG 2024 eq. (12.28): sin θ₁₂ = 0.22501 ± 0.00068, sin θ₂₃ = 0.04183 ± 0.00074,
    sin θ₁₃ = 0.003732 ± 0.0000875, δ = 1.147 ± 0.026;
  - gauge couplings: α_s = 0.1180, α_em⁻¹ = 127.951, sin²θ_W = 0.23122 (MS-bar);
  - λ(M_Z) = 0.1293.
- **Neutrino data:** NuFIT 6.0 (arXiv:2410.05380, Table 1). These are best fits with the 1σ errors symmetrised:

  | data set | ordering | sin²θ₁₂ | sin²θ₁₃ | sin²θ₂₃ | Δm²₂₁ (eV²) | Δm²₃ℓ (eV²) |
  |---|---|---|---|---|---|---|
  | with SK-atm (primary) | NO | 0.308 ± 0.0115 | 0.02215 ± 0.00057 | 0.470 ± 0.015 | (7.49 ± 0.19) × 10⁻⁵ | (2.513 ± 0.020) × 10⁻³ |
  | with SK-atm (primary) | IO | 0.308 ± 0.0115 | 0.02231 ± 0.00056 | 0.550 ± 0.0135 | (7.49 ± 0.19) × 10⁻⁵ | (−2.484 ± 0.020) × 10⁻³ |
  | without SK-atm (variant N) | NO | 0.307 ± 0.0115 | 0.02195 ± 0.00056 | 0.561 ± 0.0135 | (7.49 ± 0.19) × 10⁻⁵ | (2.534 ± 0.024) × 10⁻³ |
  | without SK-atm (variant N) | IO | 0.308 ± 0.0115 | 0.02224 ± 0.000565 | 0.562 ± 0.0135 | (7.49 ± 0.19) × 10⁻⁵ | (−2.510 ± 0.0245) × 10⁻³ |

  - The ordering offsets are those of Table 1: with SK-atm IO is disfavoured by Δχ² = 6.1, and without SK-atm NO is
    disfavoured by 0.6.
  - The 3σ δ_CP ranges: with SK-atm NO 124°–364° and IO 201°–335°; without, NO 96°–422° and IO 201°–348°.
- **External bound:** the cosmological bound m_lightest ≤ 0.023 eV (NO) and ≤ 0.024 eV (IO) used by Test BAU-S
  (`bau_common.py` ML_MAX; arXiv:2503.14744).
- **Runtime:** `<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe` (3.12.14),
  numpy 2.5.3, scipy 1.18.1 (`scripts/_deps`).

### 0.4 Pre-freeze inventory

- **The SM running** (data-independent; K-1 and K-5 below).
  - A first version with one-loop Yukawa RGEs was about 5–6 % high for quarks at 10¹² GeV against Huang–Zhou.
  - Two-loop terms were added. A colour factor 3 wrongly put on the quark traces of Y₄(S) was found and removed. The
    check is the top's two-loop coefficients (393/80, 225/16, 36) and γ_H ⊃ 20 g₃² y_t².
  - All nine masses now agree to 0.2–0.7 %.
- **The data vector at m_R** (the running of the inputs, not a fit) was computed and printed.
- **The fitter on synthetic data only.**
  - Timing, the batched Jacobian, and the recovery of planted points by the global search of section 3.2.
  - These dry runs prompted:
    - the bounds and the sinh maps of section 3.1, after exp overflows in an unbounded first version;
    - the informed starts;
    - parallel fitting.
- **One scratch smoke test before these changes was stopped unread.**
  - Its script would have run a 20-start real-data "quick look" after a synthetic stage.
  - It was stopped (10–11 Oct) after printing only numpy overflow warnings.
  - No real-data fit result was seen, and the code it ran has since been replaced.
- **Dry runs (synthetic data only; logs in the dry folder).**
  - `ty_controls` run 1 (old K-3, six generic cases): K-0 to K-2 passed and K-3 recovered 6/6, at 3.4–4.6 min per
    search.
  - `ty_run` runs 1–4 (TY_DEV_SYN with TY_DEV_FAST, plumbing):
    - run 1 ended in an undiagnosed BrokenProcessPool at its first job;
    - run 2 was killed by an external timeout;
    - run 3 completed;
    - run 4 exercised the revised decision layer.
  - `ty_controls` run 2, the revised K-3 with a fixed three S2 rounds: K-0 to K-2 passed, and K-3 recovered 11 of
    12.
    - The fit-built V1 NO case 521 stopped at χ² = 2.74. Its S2 was still descending: 183.8 after S1, then 36.4,
      16.8 and 2.76.
    - The fit-built IO case 623 needed all three rounds (780 after S1).
    - This prompted the adaptive S2 rule of section 3.2. Checked on synthetic cases only:
      - 521 reached χ² = 0.070 in seven rounds (history 184, 36.4, 16.8, 2.76, 2.74, 0.070, 0.070, 0.070), just inside
        K-3's 0.1;
      - 623 reached 5.7 × 10⁻²¹ in three rounds;
      - 624 reached 1.6 × 10⁻²³ in three rounds.
    - The first three S2 rounds are unchanged by the rule, so the other cases cannot get worse. The full twelve-case
      K-3 runs as the real control after the freeze.
- **The referee report** (`notes/test_y_2026-10-11/referee_2026-10-11.txt`): 8 MUST-FIX, 9 SHOULD-FIX and 10 NOTE
  items. The physics core was checked and found correct, and every MUST-FIX was adopted:
  - M1: an empty set never supports SHARP;
  - M2: m_ββ is judged against the oscillation-only set (section 4.2 (c));
  - M3: the profiles keep the best admissible fit per grid value;
  - M4: verification of every candidate SHARP set (section 3.3);
  - M5: the reference χ² takes the lowest profile minimum;
  - M6: K-3 has twelve cases, including data-like hierarchies, IO-like spectra, a type-II-dominated case and a
    scale-free case;
  - M7: the dry-run blindness guard;
  - M8: the budgets are stated consistently.
- **SHOULD-FIX items adopted:**
  - S1: NuFIT's ordering offsets;
  - S2: the job result is the best admissible fit over all stages, and the penalty is raised to 1000;
  - S3: the violation measure keeps increasing when the window closes;
  - S4: seed set C;
  - S5: the grids reach −0.5, sets must lie inside them, and the external reading;
  - S6: the controls record must match `ty_common.py`;
  - S7: SF runs at the primary budget with two seed sets, a scale-free K-3 case is added, and the section 7 reading
    is softened;
  - S8: faulthandler and task-level fallback in the worker pool;
  - S9: the remaining choices are stated (sections 3.2, 3.3, 5).
- **NOTEs taken:** N2 (wording), N3, N5 (heavy masses and the threshold estimate reported), N6 (Takagi residual in
  admissibility, basis stability reported), N7, N8, N10 (Jacobian hygiene). N9 is stated in section 1.3.
- **Construction checks of the K-3 cases.**
  - Random draws give data-like quark sectors easily, but not IO-like spectra: 0 in 200 000 draws per case, hence the
    fit-built cases.
  - Six fit-built cases were made on synthetic targets (outside the NuFIT 3σ ranges), in 30–50 s each.

## 1. Model

### 1.1 P-Y and its two forms

- **V2 (full menu; primary).** Y₁₀ and Y₁₂₆ are complex symmetric; Y₁₂₀ is complex antisymmetric.
- **V1 (minimal; a declared variant).** Y₁₂₀ = 0. This is the Ohlsson–Pernow minimal model at the programme's scales.
  The scoping's prior is FAIL at about 80 %.
- **The Higgs content.**
  - The menu's bidoublets are complex (real dimension 8). So each label's (1,2,2) and (15,2,2) directions give
    independent complex up-type and down-type VEVs: one for the 10, one for the 126, two for the 120.
  - The family matrix of the label is shared. This is the Peccei–Quinn-like structure of a complex 10, with no
    reality conditions (not Babu–Bajc–Saad).

### 1.2 Conventions and mass matrices

- **Fields and mass terms.**
  - Fields are all left-handed Weyl.
  - A Dirac-type mass term is ψ^T M χ, with rows the doublet (Q or L) and columns the singlet.
  - A Majorana term is (1/2) ν^T m ν.
- **Diagonalisation.** For M = W S X† (SVD), the doublet rotation is U = W*.
  - CKM = U_u† U_d and PMNS = U_e† U_ν.
  - U_ν^T m U_ν = diag(m_i) (Takagi), with m_i ≥ 0.
  - The PDG parameters are extracted rephasing-invariantly: the angles from |V_e2|, |V_e3| and |V_μ3|; δ from the
    Jarlskog invariant and |V_μ1|.
- **Mass labels.** NO: (m₁, m₂, m₃) ascending. IO: m₃ lightest.
  - Δm²₂₁ = m₂² − m₁².
  - Δm²₃ℓ = m₃² − m₁² (NO) or m₃² − m₂² (IO).
  - m_ββ = |Σᵢ U_ei² mᵢ|.
- **Mass matrices at the matching scale μ_m (= m_R):**

      M_d = H + F + G,          M_u = r (H + s F + t_u G),
      M_e = H − 3F + t_e G,     M_D = r (H − 3 s F + t_D G),
      M_νc = (w / v₁₂₆) F,      M_L = s_II (v_t / v₁₂₆) F,
      m = M_L − M_D M_νc⁻¹ M_D^T.

- **Definitions.**
  - H = v_d^10 Y₁₀, made real, non-negative and diagonal by the U(3) basis choice. A common rephasing of the 16s makes
    v_d^10 real.
  - F = v₁₂₆ Y₁₂₆, with v₁₂₆ the (15,2,2) down-type VEV.
  - G = (v_d^120,1 + v_d^120,15) Y₁₂₀.
  - r = v_u^10/v_d^10 and s = (v_u^126/v₁₂₆)/r.
  - t_u, t_e and t_D are the ratios fixed by the 120's four VEVs, with the (15,2,2) Clebsch −3 on leptons.
  - The SO(10) Clebsch normalisations of the doublet components are absorbed into the VEVs. Section 1.3 states what
    that leaves uncertain.
- **The type-II relation is holomorphic.** M_L ∝ M_νc ∝ Y₁₂₆ with the same matrix, because both triplets sit in one
  126-bar invariant. That D-parity lies in Spin(10) is a corollary.
  - Tests BAU, BAU-S and Q-Λ used the P-type relation m̂ = v_t G* + m_D (wG)⁻¹ m_D^T.
  - The two coincide only for real Y₁₂₆. Here BAU-S is used only for the size of v_t (section 1.3).
- **Phases.** arg r is unobservable in the charged sector (it is the overall phase of M_u) and enters m only through
  r² in the type-I term.
  - So it carries the one physical relative phase between the type-I and type-II terms.
  - With complex VEVs the sign s_II is therefore immaterial, since r → i r maps s_II → −s_II. The referee confirmed
    this numerically (≤ 1.7 × 10⁻⁹).
  - The primary keeps s_II = −1 nominally.
  - The BAU-S sign has content only when the VEV ratios are real (variant R; r → −r changes nothing there).

### 1.3 The programme's scales and the feasibility window

- **The Majorana scale.** M_νc = w Y₁₂₆ with w fixed (section 0.3). Y₁₂₆ = F/v₁₂₆.
- **Perturbativity.** σ_max(Y₁₂₆) ≤ f_max gives v₁₂₆ ≥ v_min = σ_max(F)/f_max.
  - Y₁₀ and Y₁₂₀ are bounded by √(4π) at m_R, while Y₁₂₆ uses f_max (perturbative up to Λ).
  - No variant tests the tighter reading for Y₁₀ and Y₁₂₀ (referee N9).
- **The VEV sum rule.** With v = 174.104 GeV:

      |v_d^10|² (1 + |r|²) + v₁₂₆² (1 + |r s|²) + S₁₂₀ ≤ v²,

  - v_d^10 ≥ max(H)/√(4π), from Y₁₀ ≤ √(4π);
  - S₁₂₀ = c² [|3 + t_e|² + |1 − t_e|² + |r|² (|3t_u + t_D|² + |t_u − t_D|²)]/16, with c = σ_max(G)/√(4π), the
    smallest sum of the 120's four squared VEVs allowed by Y₁₂₀ ≤ √(4π).
  - This gives v₁₂₆ ≤ v_max. "room" is v² minus the 10 and 120 terms.
- **The window, the violation and the penalty.**
  - v₁₂₆ ranges over [v_min, v_max] through a logistic coordinate. If v_max < v_min, v₁₂₆ = v_min.
  - The violation is (v_min − v_max)₊/v_min + (−room)₊/v². This is continuous and keeps increasing when the window
    has closed completely.
  - The penalty residual is 1000 × the violation, and it enters the minimised objective, not χ².
  - A fit is admissible if the violation is ≤ 1 % and its Takagi residual is < 10⁻⁸.
  - The upper end carries the unknown O(1) Clebsch normalisation of the doublet VEVs. Variant SW (no 10/120 terms,
    v_max × 3) covers it.
- **The type-II coefficient.** M_L = s_II v_t Y₁₂₆, with v_t log-uniform over the BAU-S band [3.27 × 10⁻¹¹,
  1.008 × 10⁻¹⁰] GeV.
  - At v₁₂₆ = v_min the largest type-II eigenvalue is v_t f_max ≈ 0.05–0.16 eV. That is comparable to m₃(m_R), so
    the band is not a negligible input.
  - The band is a declared input. BAU-S's passes are a P-type statement, and nothing in P-Y fixes v_t.
- **The scale-free variants (SF).** These are the published-fit setting.
  - c_I = v₁₂₆/w ∈ [10⁻²², 10⁻⁸] and |c_II| = v_t/v₁₂₆ ∈ [10⁻¹⁶, 10⁻⁴] are free (log maps).
  - There is no window: m = c_II F − c_I M_D F⁻¹ M_D^T.

### 1.4 Counting

- V1 has 21 real parameters: H (3), F (12), r (2), s (2), and the positions of v₁₂₆ and v_t.
- V2 has 33: those plus G (6) and t_u, t_e, t_D (6).
- There are 18 fitted observables (section 2.3).
- Fixed: w, f_max, the v_t band, the Clebsches and μ_m.

## 2. Data and running

### 2.1 Inputs at M_Z

As section 0.3. The gauge couplings are GUT-normalised (g₁ = √(5/3) g_Y).

### 2.2 Running to μ_m

- **The SM in MS-bar:**
  - two-loop gauge RGEs, including the Yukawa terms;
  - two-loop matrix Yukawa RGEs (Arason et al., PRD 46 (1992) 3945; Luo, Wang and Xiao, PRD 67 (2003) 065019), with
    Y₄(S) carrying the colour factor in its coefficients;
  - one-loop λ, starting from λ(M_Z) = 0.1293;
  - DOP853 with rtol 10⁻¹⁰.
- **κ running.** The neutrino mass operator runs by the flavour-universal factor R_κ = κ(μ_m)/κ(M_Z), at one loop:
  16π² d ln κ/dt = 4λ − 3g₂² + 2 Tr(3Y_u†Y_u + 3Y_d†Y_d + Y_e†Y_e).
  - The y_τ-dependent non-universal term (≲ 10⁻⁴) is neglected.
  - So are heavy-neutrino thresholds below m_R. Their size is estimated at every job result and reported, as
    Σᵢ (Y′†Y′)ᵢᵢ ln(μ_m/Mᵢ)/16π² in the heavy mass basis (referee N5).
- **No thresholds** between M_Z and μ_m: SM content only.
- **Extraction.** The masses at μ_m are singular values; the CKM comes from the left rotations.

### 2.3 The fitted data vector (18 entries)

| entries | value at μ_m | error |
|---|---|---|
| m_u, m_c, m_t, m_d, m_s, m_b, m_e, m_μ, m_τ | run (2.2) | relative: max(Huang–Zhou relative error, floor) |
| sin θ₁₂, sin θ₂₃, sin θ₁₃ (CKM) | run | relative: max(PDG relative error, floor) |
| δ_CKM | run | max(0.026, floor) rad |
| sin²θ₁₂, sin²θ₁₃, sin²θ₂₃ (PMNS) | NuFIT 6.0 best fit | symmetrised 1σ |
| Δm²₂₁, Δm²₃ℓ | NuFIT × R_κ² | max(NuFIT 1σ, floor) × R_κ² |

- **Primary floors:** masses 2 %, CKM angles 2 %, δ_CKM 0.05 rad, Δm² 1 %.
  - These are theory floors for the matching at m_R, running and thresholds. K-1 checks the running to 1 %. The
    one-loop matching thresholds at m_R are O(y²/16π², g²/16π² × logs), estimated at 1–2 %.
  - Variant F1 uses tight floors: 1 %, 1 %, 0.026 rad, 1 %.
- **Not fitted.** δ_PMNS is not fitted. NuFIT's non-Gaussian θ₂₃ likelihood is replaced by the symmetrised Gaussian.
  The octant enters through variant N.
- **χ²** = Σ (pull)² over the 18 entries. The δ_CKM pull uses the wrapped difference.

## 3. Fit

### 3.1 Parameterisation, bounds, local fit

- **Coordinates** (u-space):
  - ln Hᵢᵢ;
  - asinh(Re/Im F_k / 10⁻⁷ GeV) for the six entries of F, and the same for G;
  - ln|r| and arg r;
  - asinh(Re/Im s / 10⁻⁴) and the same for t_u, t_e and t_D;
  - logistic positions z_v and z_t.
- **Bounds:**
  - Hᵢᵢ ∈ [10⁻¹⁰, 100] GeV;
  - |Re/Im F_k|, |Re/Im G_k| ≤ 100 GeV;
  - |r| ∈ [10⁻³, 10⁵], arg r ∈ [−8, 8];
  - |Re/Im s| ≤ 10⁴ and |Re/Im t| ≤ 10⁵;
  - z ∈ [−25, 25].
- **Local fit.** scipy `least_squares` (trf, x_scale = jac, ftol = xtol = gtol = 10⁻¹⁰).
  - The residual vector is the 18 pulls plus the penalty, and in a profile also the target residual.
  - The Jacobian is by central differences (relative step 10⁻⁶), evaluated as one batch of 2n points. Wrapped angles
    are differenced on the circle.
  - A point whose linear algebra fails gets residuals 10³, and any Jacobian column that involves such a point is set
    to zero.

### 3.2 Global search (per job)

- **Budgets.**
  - The primary, V1 and SF jobs and K-3 use N_s = 800 starts and between 3 and 12 S2 rounds.
  - The other variants use N_s = 400 and between 2 and 6 rounds.
  - Everything else is common.
- **S1.** Fit from N_s starts, max_nfev 300. Each start is informed with probability 1/2 (an independent draw per
  start) and random otherwise. The random starts are:
  - log-uniform magnitudes: Hᵢᵢ ∈ [10⁻⁶, 3]; F entries ∈ [10⁻⁶, 3] GeV; |r| ∈ [1, 10³]; |s| ∈ [10⁻², 10²];
    G ∈ [10⁻⁶, 1] GeV; |t| ∈ [10⁻², 10²];
  - uniform phases and signs; z ~ N(0, 2).

  The informed starts are:
  - M_d = W_d* D_d W_d† and M_e = W_e* D_e W_e†, with the data's d- and e-type masses at μ_m;
  - W_d is Haar; W_e = W_d Q, with Q Haar (probability 1/4) or exp(i ε A) (A Hermitian Gaussian,
    ε ∈ [10^-2.5, 10^0.3] log-uniform);
  - H and F follow from M_d = H + F and M_e = H − 3F, rotated to H real diagonal (Takagi);
  - s and the t's as above; G with entries ∈ [10⁻⁶, 0.1] GeV, so V2's informed starts match the d and e spectra only
    up to the G terms; |r| = m_t/σ_max(H + sF + t_u G).
- **S2.** Rounds of basin hopping, with generator seed = job seed + 7919.
  - After the minimum number of rounds, S2 stops when the best objective has improved over the last two rounds by less
    than max(0.05, 1 % of its value), and in any case at the maximum.
  - A job that reaches the maximum while still improving by more than that is flagged S2-CAPPED (reported).
  - From each of the 20 best distinct points, 10 moves: Gaussian steps in u-space with scales cycling through (0.05,
    0.2, 0.5, 1.0), and π × scale in arg r.
  - max_nfev 600. The best 20 distinct points by objective are kept.
  - "Distinct" means objective values within 10⁻⁶ (relative) and parameters within 10⁻³ (absolute) count as
    duplicates.
- **S3.** Polish the 10 best, with max_nfev 3000.
- **The job result.** The admissible fit with the lowest χ² over all stages (S1, S2 and S3). The 20 best distinct
  admissible fits are kept as the job's seed list.
- **Seed sets.** The primary and V1 jobs run with two independent seed sets, A and B, and the lower χ² counts.
  - Labels that differ are flagged (reported).
  - If both are POOR and their χ² differ by more than 4, a third seed set C runs. The ordering is then resolved if its
    two lowest χ² lie within 4 of each other.
- **Seeds:**
  - primary: V2 NO 1101, 2101, 7101; V2 IO 1201, 2201, 7201 (A, B, C);
  - V1: NO 3101, 4101, 7301; IO 3201, 4201, 7401;
  - SF: NO 5901, 5902; IO 6001, 6002;
  - other variants: section 4.4.
- **Worker processes.** The results do not depend on the number of worker processes (11) or on completion order.
  - A broken worker pool is restarted and its batch repeated once.
  - If it breaks again, the batch runs task by task. A task that kills its worker is recorded as failed fits (status
    −98, never admissible).
  - Every such event is logged and counted. Workers enable faulthandler.

### 3.3 Profiles

- **When.** For each form (V2; V1 reported) and each passing ordering whose offset χ² is within 4 of the form's
  reference (section 4.2).
- **Profiled quantities, at low energy** (masses divided by R_κ):
  - δ_PMNS on 0°, 10°, …, 350° (36 points);
  - log₁₀(m_lightest/eV) on −4.0, −3.75, …, −0.5 (15 points);
  - log₁₀(m_ββ/eV) on the same grid.
- **The constraint.** Each value is imposed by an extra residual (achieved − q)/scale, with scale 0.5° or 0.005
  decades. A fit is on target if |achieved − q| ≤ 2° or 0.02 decades.
- **Starts per point:**
  - the 10 lowest-χ² admissible points of the ordering's seed sets;
  - the neighbour's point and the value's own records;
  - 6 fresh starts (S1 mix), with generator seeds (job seed × 100) + an offset per quantity (0, 10⁵ or 2 × 10⁵) + a
    running counter.

  Two sweeps are made (up, then down), with max_nfev 600.
- **Records per grid value.** Two are kept:
  - the admissible on-target fit with the lowest χ², which is what the allowed sets read;
  - the fit with the lowest objective, which is the continuation point when no admissible on-target fit exists.
- **Allowed sets.** A grid value of ordering o is allowed when its admissible on-target χ² satisfies
  χ² + offset_o ≤ χ²_ref + 4 (section 4.2).
- **Verification of candidate SHARP sets** (referee M4). Before a set can support SHARP:
  - every grid value adjacent to it is re-fitted: neighbours on either side, circularly for δ, gaps included;
  - the starts are the 20 best admissible points of each of the ordering's seed sets, the solutions at all allowed
    values, and two perturbations of each (scales 0.05 and 0.3), at max_nfev 1500;
  - values that become allowed are added, and the pass repeats until it adds nothing;
  - the criteria of section 4.2 are applied to the verified sets. A logml set is verified whenever criterion (c) is a
    candidate, since (c) depends on it.
- **Σm_ν** is reported from the allowed m_lightest values with the NuFIT central splittings.

## 4. Decision rules

### 4.1 Fit labels (per job, on its result)

- **GOOD:** χ² ≤ 4 and every |pull| < 2.
- **ACCEPTABLE:** χ² ≤ 9 and every |pull| < 3.
- **POOR:** otherwise, including no admissible point.
- The pull conditions are implied by the χ² conditions (equality aside), so the labels are monotone in χ².

### 4.2 Verdict (primary: V2, programme scales, primary floors, NuFIT with SK)

- **Labels per ordering.** For each ordering, the label is that of the lowest-χ² seed set (section 3.2).
- **FAIL.** V2 is POOR in both orderings. If an ordering needed seed set C and is not resolved, FAIL reads
  SEARCH-UNSTABLE. Otherwise, if K-3 failed, it reads SEARCH-LIMITED. A PASS needs neither, since an acceptable point is
  a fact.
- **Ordering offsets.** Orderings are compared with NuFIT's own Δχ² added: with SK-atm, offset_NO = 0 and
  offset_IO = 6.1.
  - χ²_ref is the lowest of χ²_min,o + offset_o over the passing orderings.
  - χ²_min,o includes any lower admissible on-target profile point.
  - The fit labels themselves use the model's χ² without offsets.
- **PASS.** Otherwise, with these qualifiers:
  - **Allowed orderings.** These are the passing orderings with χ²_min,o + offset_o ≤ χ²_ref + 4. The qualifier is
    NO-ONLY, IO-ONLY or BOTH.
  - **The predicted sets.** These are the unions over the allowed orderings of the (verified) allowed sets.
  - **PASS-SHARP** if at least one of these holds, on verified, non-empty sets:
    - (a) the δ_PMNS set has at most 12 of the 36 grid values (the effective resolution admits up to about 130°);
    - (b) the m_lightest set lies strictly inside the grid (above −4.0 and below −0.5) and spans at most 0.5 decade
      (the 0.25-decade grid admits true spans just under one decade);
    - (c) the m_ββ set lies strictly inside the grid and has at most half as many grid values as the oscillation-only
      set O.
  - **The set O.** These are the grid values of log₁₀ m_ββ reachable, within 0.02 decades, with:
    - NuFIT central angles and splittings for each allowed ordering;
    - free Majorana phases;
    - m_lightest over the model's own allowed set, widened by half a grid step (0.125 decade) on each side.
  - **Empty sets.** An empty set supports nothing. If a profiled set is empty, it is reported as PROFILE-LIMITED.
  - **PASS-BROAD** otherwise.
- **External reading.** Fits do not use these data, so a prediction they already exclude is a failure.
  - If every allowed m_lightest value lies above the cosmological bound of section 0.3 for its ordering, the verdict
    is FAIL-EXTERNAL.
  - The same holds if every allowed δ_PMNS value lies outside NuFIT 6.0's 3σ range for its ordering.
  - If a set is empty, its best-fit value is used.
  - The fractions inside the external ranges are reported in every case.

### 4.3 V1

- V1 gets the same labels, seed sets and, if it passes, profiles, verification and qualifiers.
- They are reported as V1's label, and they do not change the verdict.

### 4.4 Variants (reported; they cannot change the verdict)

All are V2 unless stated. Each runs with one seed set and the variant budget (section 3.2), except SF, which uses the
primary budget and two seed sets. Seeds are in brackets.

| id | change | orderings |
|---|---|---|
| N-noSK | NuFIT without SK | NO (5101), IO (5201) |
| F1 | tight floors | NO (5301), IO (5401) |
| TI | type I only (v_t = 0) | NO (5501), IO (5601) |
| TW | v_t ∈ [10⁻¹³, 10⁻⁸] GeV | NO (5701) |
| SW | window without the 10/120 terms, v_max × 3 | NO (5801) |
| SF | scale-free: c_I and c_II free (primary budget, seed sets A and B) | NO (5901, 5902), IO (6001, 6002) |
| R | real VEV ratios (r, s and t real), s_II = −1 (the BAU-S sign) | NO (6101) |
| Rp | real VEV ratios, s_II = +1 | NO (6201) |
| MS3, MSd3 | relations imposed at 3 m_R and at m_R/3; w unchanged | NO (6301, 6401) |
| L1 | one-loop Yukawa running | NO (6501) |
| K4 | the literature anchor: V1, scale-free, type I only (the Ohlsson–Pernow minimal-model setting at μ_m = m_R) | NO (6601) |

- **K-4 comparison.** Ohlsson and Pernow report χ² = 85.9 (NO) with different scales (M_I = 4.8 × 10¹¹ GeV), a 2HDM
  below M_I, older data and different errors. K-4 is reported, not decisive.

### 4.5 Reading the variants (stated in advance)

- **SF passes but the primary fails.** Then the programme's inputs are what P-Y cannot accommodate within the search's
  demonstrated reach.
- **TI or R differs from the primary.** Then the type-II input or the phase freedom matters.
- **N differs.** The verdict is octant-sensitive.
- **MS3/MSd3 or L1 differs.** The verdict rests on matching or running details at the stated floors.

## 5. Controls (`ty_controls.py`; K-0 to K-2 must pass before the run counts)

| control | criterion |
|---|---|
| K-0 | the prefix, the runtime pins and the input pins. The typed m_R, w, f_max and η equal `bau_common.py` IN exactly. The typed v_t band equals the BAU-S record's sign_ranges union exactly, with n_vt_neg = 0. |
| K-1 | the Huang–Zhou M_Z inputs (α_s 0.1179) run to 10¹² GeV reproduce all nine of their masses within 1 %. One-loop Yukawa running is reported. |
| K-2 | (a) the PDG round trip on 1000 random matrices with rephasings, < 10⁻¹⁰; (b) a planted CKM through `left_rotation` (200 cases), < 10⁻¹⁰; (c) Takagi on 1000 random symmetric matrices: residual and unitarity < 10⁻¹², masses ascending; (d) the 18 observables, δ_PMNS and m_ββ are invariant under M → U^T M U for all matrices (20 points, NO and IO), < 10⁻⁸ relative; (e) planted PMNS, spectra and m_ββ in both orderings (50 each), < 10⁻⁸ |
| K-3 | synthetic recovery by the frozen global search at the primary budget (seed 10 × the case seed), judged by the job rule: the job result must have χ² < 0.1 in every constructed case, with at least 10 cases constructed. A case whose plant cannot be constructed is listed and not counted. A K-3 failure turns FAIL into SEARCH-LIMITED. The cases are listed below. |
| K-5 | reported: R_κ(m_R) against the record's 1/η = 1.303; m_u, m_c and m_t at m_R against IN['MD']; the data vector at m_R |

**The K-3 cases.** Each comes with synthetic data and the data's relative errors (absolute errors for δ_CKM and the
PMNS s²).
- **Generic:**
  - V1 NO 501 (informed generator) and 502 (random generator);
  - V2 NO 601 (informed) and 602 (random).
- **Data-like quark sector, analytic (hier):** V1 NO 511 and V2 NO 611.
  - M_d and M_u carry the data's masses and CKM at m_R. With r and s drawn, F = (M_d − M_u/r)/(1 − s) and H = M_d − F.
  - V2 adds G entries ∈ [10⁻⁷, 10⁻⁴] GeV and |t| ∈ [0.1, 10].
  - The neutrino sector (z_v, z_t, arg r) is redrawn until the point is feasible with Δm²₂₁/|Δm²₃ℓ| < 0.1 and
    s²₁₃ < 0.1.
- **Fit-built realistic:** V1 NO 521 and IO 523; V2 NO 621 and IO 623; V2 NO 624 (type-II share > 0.3); V2 NO 625
  (scale-free).
  - Each is the best admissible point of a small search (88 starts, one S2 round; seeds case × 100 + attempt) on a
    synthetic target, not data:
    - masses and CKM angles at m_R × 10^U(−0.3, 0.3), with δ_CKM uniform;
    - PMNS s² outside NuFIT's 3σ ranges: s²₁₂ ∈ [0.20, 0.26] ∪ [0.36, 0.42], s²₁₃ ∈ [0.03, 0.06],
      s²₂₃ ∈ [0.30, 0.40] ∪ [0.62, 0.70];
    - Δm²₂₁/|Δm²₃ℓ| ∈ [0.04, 0.09];
    - |Δm²₃ℓ| = the data's × 10^U(−0.5, 0.5).
  - The plant is accepted if it is ordering-like (Δm²₂₁/|Δm²₃ℓ| < 0.1), with s²₁₂ and s²₂₃ > 0.1 and s²₁₃ < 0.1, and
    for 624 a type-II share > 0.3 (its search confined to v₁₂₆ near v_min and v_t near the top of the band). There
    are up to six attempts.

`ty_run.py` re-runs K-0 to K-2. It reads the controls record for K-3, and requires the same prefix and the same
`ty_common.py`.

## 6. Stated priors (before running)

- **V1:** FAIL (POOR in both orderings) about 80 %, from the closest published setting.
- **V2:** PASS about 40 %; given a PASS, NO-ONLY about 60 % and SHARP about 50 %.
- **SF:** V2 passes about 70 % (the literature's extended model fits for NO).
- **R (real VEVs):** harder than the primary.

## 7. What the test can and cannot conclude

- **PASS-SHARP.** A falsifiable package for P-Y at the programme's scales: ordering, δ_PMNS, m_lightest/Σm_ν, m_ββ.
  These are testable by DUNE, Hyper-K, JUNO, KATRIN, LEGEND and nEXO. It tests the declared principle with the
  programme's inputs, not the bundle (7 Oct screen).
- **PASS-BROAD.** P-Y accommodates the data at these inputs, but the route gives no sharp numbers.
- **FAIL-EXTERNAL.** P-Y fits the 18 observables, but its predictions are already excluded by cosmology or by NuFIT's
  δ_CP.
- **FAIL.** P-Y is incompatible with the data at the programme's inputs, within the search's demonstrated reach (K-3).
  - If SF passes, the inputs are the cause, and that is a statement about the programme's scales.
  - If SF fails too (two seed sets at the primary budget), P-Y has no acceptable point in this setting within that
    reach.
- **Not concluded.** The test does not derive P-Y, the vacuum or the family number.

## 8. Implementation

- **`ty_common.py`** (a library; nothing runs at import except the path and environment pins):
  - the guard, records and runtime checks;
  - the SM running and data;
  - the batched model and observables;
  - the residuals and the batched Jacobian;
  - the starts and moves;
  - the resilient worker pool;
  - the global search, profiles, verification and the oscillation-only m_ββ set;
  - labels and summaries.
- **`ty_controls.py`.** Section 5, including the K-3 plant constructions. It writes `ty_controls_runN.json`.
- **`ty_run.py`.** In order:
  - re-run K-0 to K-2;
  - read K-3;
  - the primary and V1 jobs, with seed set C where needed;
  - the profiles, verification and decision;
  - SF;
  - the variants.

  It writes `ty_run_runN.json`, its log and a checkpoint.

(Results follow below; nothing above this line was edited after the run.)



## Freeze record (appended 11 October 2026, at freezing)

- **Prefix sha256** (up to and including the marker text): `568ad03301732edaf1b22065c73d25652de75af68913e092b7b05b939a4be70f`.
- **Approval.** Frozen on the author's instruction to build and run Test Y ("yes, build Test Y", 10 Oct). Refereed
  before the freeze; the report is `notes/test_y_2026-10-11/referee_2026-10-11.txt` and its adoption is listed in
  section 0.4.
- **Start-up check.** `scripts/ty_common.py` (EXPECTED_SHA) checks the prefix at start-up for every script.
- **Dry-run records (pre-freeze; section 0.4)** are in `notes/test_y_2026-10-11/dry/`. All used synthetic data only.
  - `ty_controls_run1`: the old K-3.
  - `ty_controls_run2`: the twelve-case K-3; K-0 to K-2 passed. K-3 recovered 11 of 12 with the fixed three-round S2 (case 521 at chi2 2.74). After the adaptive S2 rule, a scratch check recovered 521 (0.070), 623 and 624 (section 0.4).
  - `ty_run_run1` to `run4`: plumbing with TY_DEV_SYN and TY_DEV_FAST.
- **Interpreter:** the Codex 3.12 runtime (`<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe`),
  with numpy 2.5.3 and scipy 1.18.1 from `scripts/_deps`.


## Results: controls (run 1, 11 October 2026)

- **Script:** `scripts/ty_controls.py` (sha256 c3266cd7...), with `ty_common.py` (bf222502...).
- **Log and record:** `results/ty_controls_run1_output.txt` (86a53454...) and `results/ty_controls_run1.json`
  (a0690486...).
- **Wall time:** 27 930 s. About 6.7 h of it was a sleep of the computer during case 602's second S2 round. The
  computation is deterministic per start, so the sleep changed only the wall time.
- **K-0 PASS:**
  - prefix 6201d92d... = EXPECTED_SHA;
  - runtime pins and both input pins;
  - m_R, w, f_max and η equal `bau_common.py` IN exactly;
  - the v_t band equals the BAU-S sign_ranges union, with n_vt_neg = 0.
- **K-1 PASS:** max |ratio − 1| = 0.00715 against Huang–Zhou at 10¹² GeV. One-loop Yukawa running (reported):
  0.0577.
- **K-2 PASS:** (a) 3.6 × 10⁻¹³, (b) 1.1 × 10⁻¹², (c) 8.4 × 10⁻¹⁵, (d) 2.8 × 10⁻¹¹, (e) 9.8 × 10⁻¹⁴.
- **K-3 PASS: 12 of 12 constructed cases recovered.**
  - Case 521 (fit-built V1 NO) reached χ² = 0.070 in seven S2 rounds, as in the pre-freeze check.
  - Every other case reached ≤ 1.1 × 10⁻¹¹.
- **K-5 (reported):**
  - R_κ(m_R) = 1.28520 against the record's 1/η = 1.30303 (ratio 0.986);
  - m_u, m_c and m_t at m_R against IN['MD']: ratios 0.969, 1.002 and 0.990.

## Results: Test Y (run 1, 11 October 2026)

- **Script:** `scripts/ty_run.py` (sha256 b554c00b...), with `ty_common.py` (bf222502...) and `ty_controls.py`
  (c3266cd7...).
- **Log and record:** `results/ty_run_run1_output.txt` (50f13b80...), `results/ty_run_run1.json` (29e45fef...),
  checkpoint `results/ty_run_run1_checkpoint.jsonl` (8735ca22...).
- **Run:** 9 573 s (11:08–13:47). The worker pool had 0 restarts and 0 failed tasks.
- **Start-up:** the prefix check passed, and the controls record matched the prefix and `ty_common.py`. K-0 to K-2
  re-ran and passed.

### Verdict under the frozen rules: PASS-BROAD (NO-ONLY)

- **V2 is GOOD in both orderings.**
  - NO: χ² 5.5 × 10⁻²⁴ (A) and 1.2 × 10⁻²⁴ (B).
  - IO: χ² 2.3 × 10⁻²³ (A) and 1.8 × 10⁻²² (B).
  - The labels agree across seed sets, and no S2 was capped.
- **NO-ONLY is NuFIT's preference, not the model's.** P-Y fits IO exactly as well. IO's offset χ² is 6.1 > 4 only
  through NuFIT 6.0's own Δχ²(IO − NO).
- **The predicted sets (NO; section 4.2):**
  - δ_PMNS: all 36 grid values, with profile χ² = 0.00 at every value;
  - log₁₀(m_lightest/eV): −4.0 … −2.0, with χ² 0.00. The upper edge is an artefact; see the post-run diagnostic
    below;
  - log₁₀(m_ββ/eV): −4.0 … −1.0, with χ² ≤ 0.21; −0.75 has 1815;
  - the oscillation-only set O over the model's m_lightest set: −4.0 … −2.0.
- **No criterion met, and no verification triggered.**
  - (a) 36 > 12;
  - (b) the set reaches the lowest grid value;
  - (c) the m_ββ set reaches the grid's lower edge and is not smaller than O.
  - No set was empty.
- **External reading: not FAIL-EXTERNAL.**
  - Every allowed m_lightest value is below the cosmological bound (fraction 1.0).
  - 24 of the 36 δ values lie inside NuFIT 6.0's NO 3σ range (fraction 0.67).

### V1: SEARCH-UNSTABLE (reported; does not change the verdict)

- **POOR in both orderings, but the C rule leaves both unresolved.**
  - NO: A 122.9, B 212.9, C 48.18. Each seed set's S2 converged to its own basin; the histories end flat at 123.0,
    212.9 and 48.2.
  - IO: A 2250, B 2460, C 2195.
- **NO's best (C).** The largest pull is sin²θ₂₃ = 0.394 (pull −5.1), then m_d (−3.6) and sin θ₁₂ (CKM, +1.9).
  This is the octant tension of the minimal model in the literature (Ohlsson–Pernow: 0.287).
- **IO.** It puts sin²θ₂₃ at 0.9999 (pull 33) and misses the quark sector badly. By any reading it is no fit.
- **K-4 (the literature anchor, V1 scale-free type I only, NO): POOR, χ² 25.48, S2-CAPPED.**
  - Its history ran 202.7, 71.1, 43.0, 36.9, 29.0, 26.2, 26.1, so it was still improving at the cap.
  - The largest pulls are m_d (−4.3) and sin²θ₂₃ (−1.6).
  - It sits below the published 85.9, with lenient floors, a different scale and different data. It is reported, not
    decisive.

### Variants (reported)

| job | label | χ² | δ_PMNS at the result | m_lightest (eV) | m_ββ (eV) | type-II share |
|---|---|---|---|---|---|---|
| SF-NO-A / B | GOOD / GOOD | 6 × 10⁻²⁴ / 1 × 10⁻²³ | 26° / 185° | 0.0014 / 0.0036 | 0.0023 / 0.0004 | 0.42 / 0.47 |
| SF-IO-A / B | GOOD / GOOD | 2 × 10⁻²² / 7 × 10⁻²² | 48° / 46° | 0.065 / 0.059 | 0.059 / 0.073 | 0.51 / 0.53 |
| N-noSK-NO / IO | GOOD / GOOD | 2 × 10⁻²⁴ / 9 × 10⁻²³ | 331° / 295° | 0.0020 / 0.036 | 0.0006 / 0.050 | 0.52 / 0.63 |
| F1-NO / IO | GOOD / GOOD | 6 × 10⁻²⁴ / 1 × 10⁻²² | 344° / 212° | 0.0029 / 0.039 | 0.0002 / 0.024 | 0.53 / 0.23 |
| TI-NO / IO | GOOD / GOOD | 2 × 10⁻²⁵ / 1 × 10⁻²¹ | 331° / 336° | 0.0022 / 0.078 | 0.0003 / 0.077 | 0 / 0 |
| TW-NO | GOOD | 4 × 10⁻²⁵ | 246° | 0.0001 | 0.0018 | 0.00 |
| SW-NO | GOOD | 4 × 10⁻²³ | 133° | 0.0047 | 0.0024 | 0.13 |
| R-NO / Rp-NO | GOOD / GOOD | 4 × 10⁻²⁴ / 9 × 10⁻²⁵ | 47° / 354° | 0.0030 / 0.0034 | 0.0020 / 0.00005 | 0.48 / 0.19 |
| MS3-NO / MSd3-NO | GOOD / GOOD | 3 × 10⁻²⁴ / 2 × 10⁻²³ | 345° / 20° | 0.0015 / 0.0016 | 0.0008 / 0.0006 | 0.24 / 0.16 |
| L1-NO | GOOD | 9 × 10⁻²⁴ | 357° | 0.0023 | 0.0005 | 0.52 |
| K4 (V1, SF, type I only) | POOR | 25.48 | 40° | 0.0033 | 0.0004 | 0 |

Every variant of section 4.5 agrees with the primary. Read in advance:
- **SF passes and the primary passes.** The programme's inputs do not restrict V2.
- **TI, R and Rp pass.** Neither the type-II input nor the phase freedom matters; real VEVs fit with either BAU-S
  sign.
- **N passes.** The verdict is octant-insensitive.
- **MS3, MSd3 and L1 pass.** It does not rest on matching or running details.

### The job results (illustrative; the profiles carry the predictions)

| job | δ_PMNS | m_lightest (eV) | Σm_ν (eV) | m_ββ (eV) | heavy masses (GeV) | v₁₂₆ (GeV) in window | type-II share |
|---|---|---|---|---|---|---|---|
| P-NO-A | 14° | 0.0018 | 0.0609 | 0.0003 | 2.0e11, 1.6e13, 1.7e14 | 0.31 in [0.28, 11.7] | 0.51 |
| P-NO-B | 359° | 0.0014 | 0.0603 | 0.0006 | 1.4e7, 6.2e11, 6.4e12 | 8.44 in [0.29, 8.46] | 0.07 |
| P-IO-A | 73° | 0.0034 | 0.1026 | 0.0482 | 1.1e9, 1.6e13, 2.6e13 | 1.13 in [0.15, 16.9] | 0.24 |
| P-IO-B | 277° | 0.033 | 0.1526 | 0.0587 | 1.2e11, 9.0e12, 3.9e13 | 0.67 in [0.14, 4.05] | 0.20 |

- **Threshold estimates.** The heavy-neutrino threshold estimate (section 2.2) is ≤ 0.002 at every primary result,
  and ≤ 0.0054 over all jobs.
- **Window position.** v₁₂₆ sits anywhere in its window, from the lower edge (P-NO-A) to the upper edge (P-NO-B). The
  seesaw scale is effectively free.

### Post-run diagnostic: the m_lightest profile's upper edge (not part of the verdict)

- **The problem.** The m_ββ profile's admissible on-target points include exact fits with large m_lightest. The
  m_lightest profile reported poor fits there.
  - At log₁₀ m_ββ = −1.75, −1.5, −1.25 and −1.0: m_lightest = 0.020, 0.072, 0.132 and 0.236 eV, with χ² = 0.000,
    0.000, 0.000 and 0.206. These fits are type-I dominated, with v₁₂₆ near the top of its window.
  - The m_lightest profile reported χ² = 82, 275, 510 and 3512 at log₁₀ m_lightest = −1.75 … −1.0.
- **The cause.** The m_lightest profile continued upward from small-mass seeds and never reached the type-I-dominated
  region. The m_ββ profile did.
- **The correct reading.** The m_lightest set in NO runs from ≤ 10⁻⁴ eV to at least 0.24 eV, and cosmology cuts it to
  ≤ 0.023 eV.
- **Effect on the verdict: none.** The set only widens, and a wider set cannot become SHARP. The external reading is
  unchanged.
- **The lesson.** This is the referee's M4 risk (under-explored profiles), realised on a BROAD set, which the protocol
  did not verify. A cross-profile consistency check (m_ββ ≤ Σᵢ|U_ei|² mᵢ ties m_ββ to m_lightest) would have caught
  it. Diagnostic script: session scratch `testy/postdiag.py`, reading `results/ty_run_run1.json`.

### Reading

- **P-Y fits but predicts nothing.** With the 120 (V2), the full-menu Spin(10)-factorised Yukawa tensor at the
  programme's scales accommodates all 18 flavour observables exactly:
  - in both orderings, and in all 17 V2 variant jobs, including real VEVs with either type-II sign;
  - δ_PMNS is unconstrained;
  - the spectrum runs from strongly hierarchical to quasi-degenerate, with m_ββ from below 10⁻⁴ eV to about 0.1 eV;
  - the ordering qualifier is NuFIT's own.
- **The programme's two inputs do not bite.**
  - w is fixed, but v₁₂₆ floats in a window about two decades wide, so the seesaw scale relative to the fitted
    matrices is free.
  - The type-II band is never needed: type I alone fits.
  - This is the scoping's correction of 11 Oct, made concrete. With about 33 parameters against 18 observables, V2
    has no leverage left.
- **The minimal form fails.** V1 (no 120) fails to fit in either ordering, on θ₂₃ in NO, as in the literature.
  - Its search did not converge across seed sets (SEARCH-UNSTABLE), so "V1 fails" is not certified at the frozen
    standard.
  - The best NO χ² over three seed sets is 48. In the scale-free type-I anchor it is 25 and still falling.
  - Had V1 fitted, it would have been the predictive form.
- **Against the stated priors:**
  - V2 PASS (40 %): yes, but BROAD (SHARP 50 %: no);
  - NO-ONLY (60 %): yes, but only through NuFIT's offset;
  - SF passes (70 %): yes;
  - V1 FAIL (80 %): POOR in both orderings, read as SEARCH-UNSTABLE.
- **For the quest for numbers.** The declared-principle route gives no numbers at the programme's scales. Of the four
  routes scoped on 10 Oct, three were closed by the record, and this one is now closed by a frozen test:
  - its only predictive form (V1) does not fit;
  - its fitting form (V2) does not predict.
