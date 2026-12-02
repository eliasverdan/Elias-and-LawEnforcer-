# Test BAU-S: the sign and size of the type-II term from the fermion-induced tadpole -- frozen protocol (30 September 2026)

*Written at the author's request ("Sharpen it"), after Test BAU (SR/RESULTS_2026-09-29_testBAU_baryogenesis.md) and
Test BAU-E (SR/RESULTS_2026-09-29_testBAU-E_edge_followup.md). Test BAU scans the type-II coefficient vt as a declared
nuisance; this protocol replaces the scan by what the construction's fermions induce. The draft (v1) was reviewed by an
independent referee (NOTES/referee_r1.txt: READY WITH FIXES, three MAJOR findings); v2 implemented every finding
(NOTES/fix_log_r1.txt); round 2 (NOTES/referee_r2.txt: READY WITH FIXES, two MAJOR text and code items) is implemented
in this text, v3 (NOTES/fix_log_r2.txt). Everything above the marker line is frozen at the freeze; results are appended
below it, verdict first, deviations recorded there. SR = spectral_route_2026-09/, NOTES = SR/notes/test_bau_s_2026-09-30/.*

## 0. Question, status and rules

### 0.1 The question

- In Test BAU the P-type left-right seesaw is mhat = vt G* + m_D (w G)^{-1} m_D^T (Test BAU sec. 1.3), and vt is real
  of either sign with |vt| in [1e-14, 5e-10] GeV: a declared nuisance, because the beta-type quartics that induce the
  Delta_L vev, such as Tr(Phi Delta_R Phi^dag Delta_L^dag), have declared coefficients in reading N (DIP card C0,
  sec. 2 D8). Test BAU's decisive card T0-P(real) passed in both histories, over 16 classes (sign of vt x 8
  reconstruction branches), with neutrino ranges that span most of the normal-ordering window.
- **Declared principle P_F (triplet parities).** At a boundary scale Lambda_beta in [Lambda, Mbar_Pl], Lambda =
  1.3527e15 GeV (DIP B2, MENU-LR two loops), Mbar_Pl = 2.435e18 GeV, the scalar potential is invariant under the two
  parities Z2^L: Delta_L -> -Delta_L and Z2^R: Delta_R -> -Delta_R (P maps one to the other). Equivalently, every
  renormalisable coupling odd under U(1)_{Delta_L} (Delta_L -> e^{i a} Delta_L, everything else fixed) vanishes there,
  together with its P-image (odd under U(1)_{Delta_R}). With U(1)_F imposed (reading N), the list in the MENU-LR
  content includes:
  - the beta-type operators Delta_L^dag Delta_R X Y with X, Y in {Phi, Phi~, Sigma, Sigma~} and every SU(4) and SU(2)
    contraction, mixed Phi-Sigma ones included;
  - O_X = Delta_L S_{L,R}^dag Sigma Phi (and Phi~) and O_Y = Delta_L S_{L,R}^dag Sigma Sigma(^dag) (10 x 6 x 15
    contains an SU(4) singlet; referee r1 finding 2), and O_Z = eps_ijk Delta_L^i Delta_L^j Delta_L^dag,k S_{L,R}^dag
    (referee r2, N7);
  - their P-images, for example Delta_R S^dag Sigma Phi.
  Below Lambda_beta the odd couplings are induced by the fermions.
- **Why P_F is technically natural.** The parities are broken only by the Majorana Yukawa couplings: as spurions,
  Delta_L's coupling f_L is Z2^L-odd and Delta_R's coupling f_R is Z2^R-odd, and the Dirac couplings are even. The
  beta-type operators are odd under both parities, so at lowest order their coefficient is the fermion four-cycle
  f_L Y Y f_R. O_X and O_Y would need a Sigma Yukawa coupling, which vanishes for T0 (pure 10 Dirac block), so they are
  not generated at one loop, and their feed into the beta-type operators is at least two-loop. Even couplings such as
  the rho_4-type Tr(Delta_L Delta_L) Tr(Delta_R^dag Delta_R^dag) stay free; a rho_4 insertion enters the beta-type
  coefficients only together with a conjugate four-cycle, at higher order. Gauge loops renormalise the odd operators
  multiplicatively. No gauge-invariant cubic contains a single Delta_L (the SU(4) singlets of 10 x 6 x 15 and
  10 x 1 x 15 are killed by SU(2)_L; 10 x 1 x 1, 10 x 15 x 15 and 10 x 6 x 6 have none), and O_X, O_Y, O_Z give no
  tree-level tadpole because the colour sextet S has no vev; a one-loop four-point function built from them is a
  bubble that cannot produce the beta-type operators (referee r2, N7). Without U(1)_F (reading G) further operators,
  such as Delta_L Delta_R Sigma Sigma, would be odd as well; reading G has no sign rule in any case.
- **Question.** What does P_F say about vt, and what is left of Test BAU's pass and of its neutrino ranges once vt
  obeys it?

### 0.2 The answer of the derivation (sec. 1), in brief

- Under P_F, at leading logarithmic order, the induced coefficient is vt = 4 c_eff w T_b / M_Delta^2, with
  T_b = Re Tr(G* m_D* G m_D^dag) and c_eff(Lambda_beta) = (ln Lambda_beta^2 - L_s)/(32 pi^2), L_s the share-weighted
  mean of ln M_i^2 over the heavy states (sec. 1.3-1.4).
- For a Hermitian positive-definite Dirac matrix (Test BAU's T0 with S_u = +1), T_b = ||m_D^{T/2} G m_D^{1/2}||_F^2 > 0
  for every symmetric G. So **sign(vt) = sign(c_eff(Lambda_beta))**.
- c_eff is positive whenever all heavy states' shares are positive. The shares can have either sign, however, and
  c_eff(Lambda) can then be small or negative (referee r1, finding 1: c_eff(Lambda) <= 0 at about 1e-5 of
  reconstructed synthetic points). So P_F excludes vt < 0 point by point, not identically. With the allowances of
  sec. 1.4 a vt < 0 point passes the sign test only where the band's lower edge lo is negative, which for
  c_eff(Lambda) >= 0 means c_eff(Lambda) < 2d = 1/(16 pi^2) = 0.0063 (the allowances let higher orders reverse a small
  positive coefficient); and then only for |vt| <= 4 (-lo) w T_b/(m_R/3)^2 (referee r2, N1). Control C1 (f) records
  the counts at its sample size; the referee's larger sample gives c_eff(Lambda) < 2d at 2 of 6489 capped vt < 0
  points.
- The size is fixed up to the declared bands: Lambda_beta (through the logarithm), the triplet mass M_Delta in
  [m_R/3, 3 m_R] (Test BAU's band, taken as continuous), and the allowances of sec. 1.4.
- Physical reading (with the caveat of mixed shares): the fermion vacuum energy favours the Delta_L vev that lowers the
  share-weighted heavy masses. Where c_eff > 0 this makes the type-II and type-I terms add in the light mass matrix
  (Test BAU's cancellation measure Delta = 1).

### 0.3 Not blind

- This protocol was designed after Test BAU run 1 and Test BAU-E were read, including the run-1 strict passing points
  with their vt signs (the author's review of 29 Sep). In H1 all 7 strict passes have vt > 0. In H2, 17 of 24 have
  vt > 0 and 7 have vt < 0 (class 2). The vt > 0 strict passes span m_1 = 4.9-19.7 meV and Sigma m_nu = 65.2-95.0 meV
  (both histories together). The lowest-m_1 strict passes (H2, m_1 = 2.75-3.6 meV, Sigma ~ 62-63 meV) are class-2
  vt < 0 points. Also read: Test BAU's card-details table (the best point by R_lo of every card; for example V4's best
  points are in class 3, vt < 0, TUNED) and BAU-E's E1 strict ranges.
- Not computed before the freeze for any T0 point: T_b, c_eff, the shares or any P_F decision; any search under P_F
  (S, the profile, S-sign, V3-S, V4-S); the classes of V3's and V4's strict passes in Test BAU.
- Pre-freeze runs:
  - the derivation-stage checks (sec. 1.5), on synthetic inputs only (random Dirac matrices and unitaries; no T0 Dirac
    mass, no V_CKM);
  - dry runs of the controls, whose C2 (b) re-evaluates the run-1 strict passes with the frozen evaluator (numbers
    already recorded in run 1, no P_F quantity);
  - a synthetic end-to-end run of bau_sign_run.py (BAU_S_SYNTH=1: random V_L, D = (2e-3, 1, 60) GeV, tiny sizes);
  - the referee's scratch checks (NOTES/referee_scratch/), on synthetic inputs only.

### 0.4 What is inherited

- Everything in the Test BAU protocol above its marker (prefix sha256 08e76264...f13e): conventions, inputs, cards,
  histories, stages, the scheme, the bracket (including M_Delta in {m_R/3, m_R, 3 m_R} in the type-II CP asymmetry),
  the overlap and heavier-state rules, the pass rule, HIERARCHICAL and TUNED, the labels and search diagnostics, and
  the sizes, except as stated in sec. 2.
- The Test BAU scripts, unchanged. The new scripts import them and, as Test BAU-E did, change only module-level names
  at run time inside the process that evaluates: the scan seeds S_SCAN, the m_1 range ML_MIN and ML_MAX (profile
  jobs), the polish-start selector _diverse_top (profile jobs), and the fast and exact evaluators fast_eval and
  exact_eval. These are wrapped, not edited: the wrapper calls the frozen function and then applies the card's rule.

### 0.5 Pins

| item | sha256 |
|---|---|
| Test BAU protocol prefix | 2b5fc90aca1f992b857e4c1970a43af24628e2d380ae4958330473521b582e63 |
| SR/scripts/bau_common.py | 06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da |
| SR/scripts/bau_controls.py | ea33a0eaf0dc0d581376a7ebaabbbec90e0251c08901f1418124d5e28e93b66d |
| SR/scripts/bau_run.py | ce055d4ab746a1c615e378dad5b8bf79baf051fec5ea78c45992e30827a91621 |
| SR/results/bau_run_run1.json (card F, control C2) | bac736816bc79ae52d68735c11b1d58250c82f95a0a2cf911837d21cd82df886 |
| SR/results/bau_edge_run_run1.json (card F) | 16cdc30520afc52a46503fbcb09c578136394ba376a58b9b62b20a6515b6f598 |

### 0.6 Rules

1. **Freeze.** As Test BAU rule 1, for this file: the prefix is the raw bytes up to and including the last line of this
   frozen text (the marker line, which begins "(Results follow below"); the marker occurs once; every script
   recomputes the sha256 and aborts on mismatch.
2. **Runtime and logs.** As Test BAU rules 2 and 4 (CPython 3.12.14 with SR/scripts/_deps; ASCII output; a log per
   script and run, never overwritten; JSON records), with file names bau_sign_<name>_runN_output.txt,
   bau_sign_<name>.json and bau_sign_<name>_runN.json.
3. **Order.** bau_sign_controls.py first; bau_sign_run.py aborts unless the controls JSON of the same run and prefix
   records every control passing.
4. **Seeds.** Scans: S + 100000 card + 10000 variant + 1000 draw + 10 class + history (Test BAU's formula), card 0,
   history 0 (H1) or 1 (H2), with variant 0 (S), 1 (S-sign), 2 (V3-S), 3 (V4-S) and 4 (the profile, draw = bin index
   0-9); S_A = 20260930000000, S_B = 20260930500000 (disjoint from Test BAU's and Test BAU-E's). Calibration draws
   seed + 7, as in Test BAU. Synthetic inputs of the controls: numpy default_rng(20260930900 + 10 k) for C1, and
   20260930900 + 20000 + k for the C2 (d) draws.
5. **BROKEN, INCOMPLETE.** As Test BAU rule 7 (verdict lines "Test BAU-S: BROKEN" and "Test BAU-S: INCOMPLETE
   (...)"). Tolerances, grids, seeds, sizes, bands and rules never change after the freeze.
6. **Workload.** Fixed by this protocol; a slower run is not cut.
7. **Development guards.** bau_sign_run.py refuses BAU_S_DRY without BAU_S_SYNTH and BAU_S_SYNTH without BAU_S_DRY; a
   dry run refuses to write into SR/results, and a real run refuses to write anywhere else. The synthetic dry run
   exercises card F with a synthetic Dirac block and V_L at the recorded chart coordinates (no T0 quantity).

## 1. Derivation (frozen)

### 1.1 The seesaw in block form

- Four-component Yukawas with P (f_L = f_R = f): -f (lbar_L^c i sigma2 Delta_L l_L + lbar_R^c i sigma2 Delta_R l_R)
  + h.c. With -(1/2) nubar_L m_L nu_L^c and -(1/2) nubar_R^c M_R nu_R one finds m_L = 2 f* <delta_L>* and
  M_R = 2 f <delta_R>. With <delta_R> = w/sqrt2 and M_R = w G, G = sqrt2 f and m_L = sqrt2 G* <delta_L>*.
- The barred 6x6 in (nu_L, nu_R^c) is M6 = [[m_L, m_D], [m_D^T, w G]], with light block m_L - m_D (wG)^{-1} m_D^T.
  Test BAU's mhat (Di Bari's dropped sign) is minus this, so m_L = -vt G*, i.e. <delta_L> = -vt/sqrt2 (real vt). The
  light block carries G* and the heavy block G because of the P-type relation. (With C-type parity, f_L = f_R*, the
  light block is proportional to G and the tadpole below is sign-indefinite.)
- The tadpole is invariant under the common lepton rephasing (m_L, M_R) -> (-m_L, -M_R) and under complex conjugation,
  so its sign is convention-free (referee r1, finding 4).
- Derivation-stage check (sec. 1.5, C5): on 213 synthetic textures with a type-II share of at least 10 %, the Schur
  complement of M6 reproduces Test BAU's mhat to 2.5e-6, while the alternative +vt G* misses by at least 0.18.

### 1.2 The fermion-induced potential

- Below Lambda_beta the fermion loop gives, at leading logarithmic order, V_F = (1/32 pi^2) sum_k lambda_k^2
  [ln(Lambda_beta^2/lambda_k) + 1/2] - (1/16 pi^2) Lambda_beta^2 Tr(M6 M6^dag), over the six Majorana masses
  m_k = lambda_k^{1/2} (the singular values of M6), plus field-independent and higher-order terms.
  - The m^4 coefficient is positive. This is the standard sign below a cutoff: for the Higgs quartic it is the
    -6 y_t^4 of 16 pi^2 beta_lambda, which makes lambda grow toward the infrared.
  - The quadratic term is even in vt.
  - The +1/2 cancels in dV_F/dvt.
  - The leading logarithm runs with the PS fermion content between m_R and Lambda_beta, including the range above
    Lambda, the cutoff of the construction's spectral description.
- The Delta_L vev enters M6 only through the block -vt G*. Its mass term is (M_Delta^2/2) vt^2, where M_Delta is the
  mass of the CP-even neutral component of Delta_L's nu nu direction. A rho_4-type holomorphic mass shifts it and is
  covered by the band, since the bracket keeps all three M_Delta values.

### 1.3 Proposition (sign)

- **Linear response.** At fixed Lagrangian couplings (G, m_D, w), d Tr((M6 M6^dag)^2)/d vt at vt = 0 equals -4 w T_b,
  with T_b = Re Tr(G* m_D* G m_D^dag).
  - Proof: with E = dM6/dvt = [[-G*, 0], [0, 0]], d Tr((M M^dag)^2) = 4 Re Tr(E M^dag M M^dag), and the upper-left
    block of M^dag M M^dag at vt = 0 is w m_D* G m_D^dag.
- **Weights.** Write wG = U diag(M_i) U^T (Takagi) and Q = U^T m_D U* (Hermitian, positive definite).
  - Then T_b = sum_ij M_i M_j Re(Q_ij^2)/w^2.
  - The heavy states' shares of the linear response are s_i = M_i Re(sum_j M_j Q_ij^2)/(w^2 T_b), which sum to 1.
    This is the referee's closed form, leading order in m_D/M; the light states contribute ~1e-47 relative.
  - The log-weighted potential gives dV_F/dvt = -4 w c_eff T_b, with c_eff(Lambda_beta) = (ln Lambda_beta^2 - L_s)/(32
    pi^2) and L_s = sum_i s_i ln M_i^2.
  - Off-diagonal Re(Q_ij^2) has either sign, so the shares can be negative.
- **Minimum.** With the mass term, vt = 4 c_eff w T_b / M_Delta^2. The vt-dependence of the Tr term beyond linear order
  is negligible against M_Delta^2 at these scales.
- **Positivity of T_b.** If m_D = P is Hermitian positive definite, let C = P^{T/2} G P^{1/2}. Then
  T_b = Tr(C^dag C) = ||C||_F^2 > 0 for every nonzero symmetric G.
  - In Test BAU's reconstruction variables (m_D = V^dag D V, G = V^T D^{1/2} Y D^{1/2} V),
    T_b = sum_jk D_j^2 D_k^2 |Y_jk|^2.
  - For computation, T_b = sum_jk D_j D_k |(V* G V^dag)_jk|^2.
- **Consequence.** sign(vt) = sign(c_eff(Lambda_beta)), and c_eff rises with Lambda_beta. So vt > 0 is P_F-allowed at
  a point iff the allowed coefficient band of sec. 1.4 reaches above 0, and vt < 0 iff it reaches below 0; with the
  allowances the latter holds for c_eff(Lambda) < 2d = 0.0063 (for c_eff(Lambda) >= 0) or c_eff(Lambda) < 0. c_eff > 0
  whenever all shares are non-negative, but not in general (sec. 0.2). Since c_eff(Mbar_Pl) - c_eff(Lambda) = 0.0475,
  the sign rule is in effect a rule on vt < 0.
- **Scope.**
  - S_u = +1 only: for S_u = diag(1, 1, -1), T_b < 0 in about 10 % of random draws (sec. 1.5, C6). The other sign
    classes are not tested, as in Test BAU.
  - Reading G (declared odd couplings) has no sign rule.
- **Robustness.** At one loop the fermion box is the only source of the beta-type operators. Gauge loops are
  multiplicative, and scalar loops need an odd vertex, which P_F removes at tree level. Higher-order corrections can
  reverse the sign only where |c_eff| is of order 1/(32 pi^2) = 0.0032. The additive allowance of sec. 1.4 covers that
  region.

### 1.4 Size window (declared bands)

- **Per point.** The P_F decision uses the closed form of sec. 1.3 in double precision, in both the fast and the exact
  path. The exact records also carry L_s from the mpmath route (eigen-decomposition of H = M6 M6^dag at vt = 0,
  dps 160, first-order perturbation theory, normalised by its own sum_k 2 lambda_k dlambda_k/dvt), the deviation, and
  the response check sum_k 2 lambda_k dlambda_k/dvt / (-4 w T_b). Tolerance: if at an exact point the closed-form L_s
  differs from the mpmath route by more than 1e-8 relative, or the closed-form T_b from its Frobenius form by more than
  1e-8, that point is decided with the mpmath L_s and the Frobenius T_b and flagged (precision fallback); the count is
  printed with the verdict (referee r2, N4).
- **Allowances.** The leading log omits the running of the couplings between Lambda_beta and m_R, the anomalous
  dimensions of the odd operators and the scheme constant.
  - A rough gauge anomalous dimension (sum of C_2 ~ 16 at g^2 ~ 0.3, about 0.09 per e-fold) gives factors ~0.6-1.7 at
    the Planck end (referee r1, finding 6). A multiplicative factor 2 is declared.
  - The scheme constant is additive, about one unit of the log, so an additive d = 1/(32 pi^2) is declared.
  - A leading-log value c becomes the interval [c/2 - d, 2c + d] if c >= 0, and [2c - d, c/2 + d] if c < 0.
- **The band.** Over Lambda_beta in [Lambda, Mbar_Pl] the leading-log coefficient runs linearly in ln Lambda_beta from
  a = c_eff(Lambda) to b = c_eff(Mbar_Pl). The allowed band is [lo, hi] with lo = a/2 - d (a >= 0) or 2a - d (a < 0),
  and hi = 2b + d (b >= 0) or b/2 + d (b < 0).
- The combined edges are intended. For a >= 0 the lower edge a/2 - d is negative iff a < 2d = 0.0063: combining the
  factor 2 with the additive d doubles the reversal threshold relative to d alone (referee r2, N1).
- **SIGN-CONSISTENT** iff T_b > 0 and ((vt > 0 and hi > 0) or (vt < 0 and lo < 0)).
- **P_F-CONSISTENT** iff SIGN-CONSISTENT and |vt| lies in the own-sign window [4 c_min w T_b/(3 m_R)^2,
  4 c_max w T_b/(m_R/3)^2].
  - For vt > 0: c_min = max(lo, 0), c_max = hi.
  - For vt < 0: c_min = max(-hi, 0), c_max = -lo.
- **Reported with it:** the implied M_Delta interval, the coefficient at M_Delta = m_R, c(m_R) = vt m_R^2/(4 w T_b),
  the minimum share, and a verdict per point: P_F-ALLOWED, "excluded by sign" or "excluded by size".
- The bracket of the leptogenesis evaluation keeps all three M_Delta values of Test BAU. This is conservative: a
  P_F-consistent point must pass at every M_Delta, including values its window may not select.
- The spectral-action normalisation (c = 1/(8 g^2) from the dead a4 relation a = 4 g^2) is not used. A spectral a4 term
  would itself be a tree-level odd source, contrary to P_F (referee r1, finding 7).

### 1.5 Derivation-stage checks (scratch, synthetic inputs; NOTES/deriv_checks*.py, test_shares.py, test_closed.py and their logs)

- C1: T_b real and equal to ||C||_F^2: max |Im T_b|/|T_b| 5e-16, relative deviation 7e-15 (2000 draws).
- C2: the linear response -4 w T_b: 4e-6 (O(1) scales, central differences, 500 draws); 5e-11 at w = 1.2e14 GeV with
  Dirac masses (1e-3, 0.3, 80) GeV in mpmath (40 draws).
- C3: the minimiser of c Tr((M6 M6^dag)^2) + (M_Delta^2/2) vt^2 equals 4 c w T_b/M_Delta^2 to 1e-6 (12 draws, all
  positive at c > 0).
- C4 (deriv_checks2; deriv_checks run 1's C4, at dps 60 and h = 1e-20, is superseded as numerically unresolved): the
  log-weighted potential with Lambda_beta = 1.35e15 or 2.4e18 GeV. Minimiser positive in 10 of 10 draws; c_eff =
  0.009-0.013 and 0.057-0.059 respectively. c_eff lies outside [min_i c_i, max_i c_i] at 54-60 % of points (referee
  statistics), as mixed shares imply.
- C5: the block form (sec. 1.1).
- C6: T_b = sum D_j^2 D_k^2 |Y_jk|^2 to 4e-15. With S_u = diag(1, 1, -1), T_b < 0 in 206 of 2000 draws.
- The share-weighted c_eff against central differences of the log-weighted potential: 6 digits (4 draws;
  test_shares.py).
- The closed form of sec. 1.3 against the mpmath route: 1.9e-15 in L_s and 1.2e-14 in T_b (300 random-G draws;
  test_closed.py). Minimum share -1.74; c_eff(Lambda) <= 0 at 23 of the 300 random-G draws. Random G is not a
  reconstruction; the referee's reconstructed samples give ~1e-5.
- Referee r1 (NOTES/referee_scratch/): the closed form against shares_mp to 1e-14 (120 points, shares down to -0.70).
  Synthetic frequencies on reconstructed points: a negative share at 96 % of vt > 0 and 64-67 % of vt < 0 points;
  c_eff(Lambda) <= 0 at 8 of 4.0e5 vt < 0 points (min -0.031) and at a few of 1.2e5 vt > 0 points (min -0.026);
  c_eff(Mbar_Pl) > 0 at every point sampled; no vt < 0 point was inside its own negative-sign window under the v1
  window (no additive allowance). Referee r2 (with the v2 band, 40000 draws): c_eff(Lambda) < 2d at 2 of 6489 capped
  vt < 0 points and none <= 0 (min 0.0040); P_F-consistent at 0 vt < 0 and 203 vt > 0 points.

## 2. Cards (all 16 classes, both signs of vt, the frozen evaluators wrapped by the card's rule)

- **S (primary; P_F: sign and size).**
  - Card T0-P(real), NO, histories H1 and H2 as frozen in Test BAU; full m_1 range; primary sizes (16, 32, 8, 32, 4,
    seeds A and B).
  - A point is ACCEPTED only if it is also P_F-CONSISTENT (sec. 1.4). The fast objective sets J_pass = J_fail = -inf
    otherwise. The exact evaluation sets accepted = false and keeps the frozen evaluator's record (accepted_frozen =
    true). A point whose mpmath reconstruction fails is rejected.
- **S profile (P_F).**
  - As S, with m_1 restricted to one of ten bins (eV): [1e-7, 1e-3], [1e-3, 2e-3], [2e-3, 3e-3], [3e-3, 4e-3],
    [4e-3, 4.249e-3], [4.249e-3, 5e-3], [5e-3, 6.5e-3], [6.5e-3, 8.5e-3], [8.5e-3, 1.2e-2], [1.2e-2, 2.3e-2].
  - m_1* = 4.249 meV is where Sigma m_nu = 64.2 meV at NuFIT 6.0 NO, so bins 0-4 lie wholly below it.
  - Profile sizes (14, 16, 4, 16, 2, seeds A and B).
  - Declared change: inside a bin the polish starts are the k best by the objective with no per-decade cap (Test BAU's
    cap of a quarter per decade of m_1 would leave a narrow bin with one or two starts).
  - Per bin and history: the Test BAU label, accepted, passing and strict counts, the best strict R_lo, and the number
    of rule-rejected points.
- **S-sign (sign only; reported).** As S with the sign rule only (SIGN-CONSISTENT), variant sizes (15, 16, 4, 16, 2,
  seeds A and B): what the sign alone does, without the size windows.
- **V3-S (P_F).** As S with delta and theta_23 free over their NuFIT 3 sigma ranges (Test BAU variant V3); variant
  sizes. Reported: the delta (degrees) and s23^2 ranges of the strict passes.
- **V4-S (P_F).** As S with inverted ordering (Test BAU variant V4); variant sizes.
- **F (DETERMINATION, not blind).**
  - Points: the strict passing points of T0-P(real) in Test BAU run 1 (both signs) and of Test BAU-E E1 (both z_tail
    values), from the recorded chart point and class.
  - Per point: T_b, the shares, c_eff at Lambda and Mbar_Pl, the band, the windows and the verdict (P_F-ALLOWED,
    "excluded by sign", "excluded by size").
  - A reproduction check: the recomputed heavy masses, m_1 and vt equal the recorded ones to 1e-9 relative. A row that
    fails it is "not reproduced" and is left out of the verdict counts (counted separately). If card F raises, the
    verdict line and the JSON are still written, with "card F FAILED" (referee r2, N3).

## 3. Decisive quantities, labels and verdict line

- **P_F label** of a history: PASS if some strict pass (Test BAU's pass rule, HIERARCHICAL and not TUNED) exists among
  the accepted points of S and the profile together; FINE-TUNED-ONLY if some pass but no strict one. With no pass, over
  the labels of card S and the ten bins: FAIL only if all are FAIL or EMPTY with at least one FAIL; EMPTY only if all
  are EMPTY; otherwise THEORY-LIMITED if any is THEORY-LIMITED, else SEARCH-LIMITED (referee r2, N2). The component
  labels are printed. The primary label is the better of the two histories.
- **Sharpened ranges.** For each history, over the strict passes of S and the profile: the ranges of m_1, Sigma m_nu,
  m_bb, vt (with the number of vt < 0 passes), the dominant state's mass and z_start, c(m_R); and Sigma_min.
- **DESI label.** Uses DIP row D2 (Sigma m_nu <= 0.0642 eV, DESI DR2 with CMB, LCDM, 95 %). D2 is a prior-mixed flag,
  reported only (DIP OD1: D2 cannot decide a verdict on its own); the frozen acceptance row stays Test BAU's D2'
  (m_1 <= 0.023 eV).
  - N/A if no history PASSes.
  - DESI-COMPATIBLE if some strict pass (S and profile, a PASS history) has Sigma m_nu <= 0.0642 eV.
  - DESI-TENSION if, in every PASS history, no strict pass has Sigma m_nu <= 0.0642 eV and every profile bin wholly
    below m_1* (bins 0-4) has the label FAIL (its search diagnostics pass) or EMPTY.
  - DESI-UNDECIDED otherwise.
- **IO.** V4-S's labels. The run reports "no IO pass under P_F" iff both are FAIL or EMPTY.
- **S-sign** labels and ranges, reported: the difference between S-sign and S is what the size windows add.
- **Card F**: the verdict counts per source, and the reproduction deviation.
- **Verdict line:** "Test BAU-S: P_F (sign and size) T0-P(real) <label> [H1 <label>, H2 <label>]; strict ranges H1 m1
  [a, b] meV Sigma [c, d] meV mbb [e, f] meV, H2 [...] -> DESI-COMPATIBLE|DESI-TENSION|DESI-UNDECIDED|N/A; S-sign <label>
  [H1, H2]; V4-S (IO) <label> [H1, H2] (-> no IO pass under P_F); V3-S [H1, H2] (delta [..] deg, s23^2 [..]); F: run-1
  strict passes H1 {verdict counts}, H2 {verdict counts}". The per-bin labels are printed with it.

## 4. Controls (all must pass before bau_sign_run.py runs)

- **C0 pins:** this file's prefix hash and marker; the Test BAU prefix hash; the sha256 of the three Test BAU scripts
  and of the two JSON records of sec. 0.5; Test BAU's K0 checks.
- **C1 identities** (synthetic, rng 20260930910):
  - (a) T_b is real and equals sum_jk D_j D_k |(V* G V^dag)_jk|^2 and ||m_D^{T/2} G m_D^{1/2}||_F^2 to 1e-12 relative
    (500 draws).
  - (b) The linear response d Tr((M6 M6^dag)^2)/d vt at 0 equals -4 w T_b to 1e-8 relative (mpmath, dps 80, 20 draws at
    w = 1.2e14 GeV, Dirac masses (1e-3, 0.3, 80) GeV times e^{0.3 N(0,1)}).
  - (c) At c = 0.05 the minimiser of c Tr((M6 M6^dag)^2) + (M_Delta^2/2) vt^2 equals 4 c w T_b/M_Delta^2 to 1e-6
    (10 draws).
  - (d) The closed-form c_eff equals the central difference of the log-weighted potential at Lambda_beta = Lambda and
    Mbar_Pl to 1e-6 (relative to max(|c|, 1e-3)), and the mpmath response check equals 1 to 1e-9 (10 draws x 2
    scales, dps 160).
  - (e) The block form of sec. 1.1 on synthetic textures through the frozen reconstruction: Schur complement to 1e-5,
    while the alternative sign misses by more than 1e-2, on at least 50 draws with a type-II share of at least 10 %.
  - (f) The closed-form shares against the mpmath route: 1e-10 in L_s, on every 15th of at least 1000 reconstructed
    synthetic points that pass Test BAU's acceptance cap (M_3 <= cap, M_1 > 0; random light data, vt of either sign in
    [1e-13, 5e-10] GeV, random branch; 40000 draws). Recorded: the number of points with a negative share, with
    c_eff(Lambda) < 2d and <= 0, and the minimum, at this sample size.
  - (g) The module's band and window code (c_band, pf_decide) against an independent re-implementation of sec. 1.4 on a
    table of cases: a > 2d, 0 <= a < 2d, a < 0 < b, b < -2d; vt of both signs at, inside and outside the windows (edges
    x(1 +- 1e-9)); vt = 0; T_b <= 0 and NaN. No disagreement, and both the vt < 0 acceptance and rejection branches and
    the vt > 0 acceptance branch occur (referee r2, N5).
- **C2 plumbing:**
  - (a) The cards scan all 16 classes (ids 8-15 = vt > 0), and the worker state is restored after the probes.
  - (b) The exact evaluation of all 31 run-1 strict passes (both signs) with the frozen evaluator reproduces their
    run-1 R_lo, R_hi, R_core,lo and R_c to 1e-9 relative, and their strict flags (no P_F quantity is computed).
  - (c) Inside worker processes, with bins 0, 4 and 9: the card's m_1 at log_m1 = 0, 1/2, 1 equals lo, sqrt(lo hi),
    hi. The scan's decade bookkeeping follows, the uncapped start selector returns the k largest finite objectives, the
    wrappers are installed during the job, and the state is restored after.
  - (d) On 6000 synthetic draws (random Dirac masses near (1e-3, 0.3, 80) GeV and unitaries, random chart points in all
    16 classes; the sign rule for odd k, P_F for even k), with at least 300 existing points that pass the acceptance cap
    and lie farther than 1e-6 relative from a window edge: the fast rule on the double-precision chart and the exact
    rule on the mpmath reconstruction agree at every such point. The closed-form L_s agrees with the mpmath route to
    1e-10. Recorded: the number of vt < 0 points the exact rule keeps.

## 5. Expectations (priors, written before any P_F computation on T0)

- P_F label PASS in at least one history: 80 %. Synthetic windows at T_b ~ 1e3-2e4 GeV^2 span vt ~ 1e-12-4e-9 GeV at
  vt > 0, which covers run 1's vt > 0 passes. Run 1's vt < 0 passes (|vt| up to 5e-10 GeV) survive only if
  c_eff(Lambda) < 2d and |vt| <= 4 (-lo) w T_b/(m_R/3)^2 <= 36 d w T_b/m_R^2 ~ 7e-11 GeV x (T_b/1e4 GeV^2).
- DESI-COMPATIBLE 30 %, DESI-TENSION 25 %, DESI-UNDECIDED 45 %. FAIL is hard to certify in a bin, because the overlap
  envelope's no-washout end keeps R_hi up (Test BAU sec. 5).
- V4-S: FAIL or EMPTY in both histories 35 %; a strict pass 35 %; otherwise 30 %.
- Card F: most run-1 vt > 0 strict passes P_F-ALLOWED (75 %); every run-1 vt < 0 strict pass excluded, by sign or,
  where c_eff(Lambda) < 2d, by size (85 %).

## 6. What the outcomes mean

- **The sign rule** (sec. 1.3) is a result of the derivation, not of the run: under P_F and S_u = +1,
  sign(vt) = sign(c_eff). The run decides where that leaves the predictions.
- **P_F label PASS** with ranges narrower than Test BAU's: the construction's own fermion-induced type-II term, of the
  induced sign and size within the declared bands, gives the observed baryon asymmetry, and the neutrino predictions
  narrow to the strict-pass ranges of S and the profile.
- **DESI-TENSION**: under P_F the construction needs Sigma m_nu above DIP's row D2. Row D2 is prior-mixed and not a
  frozen exclusion, so this is a tension to be watched as the cosmological bounds tighten, not a falsification.
  **DESI-COMPATIBLE**: P_F allows passes with Sigma m_nu <= 0.0642 eV. **DESI-UNDECIDED**: the low-m_1 bins neither
  pass nor certify a FAIL; no statement.
- **V4-S FAIL or EMPTY in both histories**: no IO pass under P_F in the tested branches (same conditions).
- The mechanism stays PS-generic (Test BAU sec. 0.1). What the construction adds is the forcing: exact B makes
  leptogenesis the only route, P forces the type-II term, T0 is its natural Dirac block, and P_F fixes its sign and
  size.
- Input accounting (brainstorm question 6): P_F is one declared principle. It replaces the scanned nuisance vt (sign
  and 4.7 decades of size) by a point-by-point sign and a size fixed within the declared M_Delta, Lambda_beta and
  allowance bands.

## 7. Scripts, outputs, budget

- SR/scripts/bau_sign_common.py: pins, start-up, guards, the P_F rule (closed form, mpmath route, band, windows),
  wrappers, the job runner and card F.
- SR/scripts/bau_sign_controls.py: C0-C2 -> SR/results/bau_sign_controls_runN_output.txt, bau_sign_controls.json.
- SR/scripts/bau_sign_run.py: the cards -> SR/results/bau_sign_run_runN_output.txt, bau_sign_run.json, a per-job
  checkpoint.
- Pool of 8 worker processes, longest jobs first. Jobs (each in H1 and H2, all 16 classes): S (primary sizes), S-sign,
  V3-S and V4-S (variant sizes), and the profile (10 bins, profile sizes). Card F runs in the main process.
- Budget (estimates, not rules): controls ~10 min; the run ~2-3 h wall.

(Results follow below; nothing above this line was edited after the run.)

## Results (run 1, 30 September 2026)

### Verdict under the frozen rules

**P_F label PASS in both histories (H1 PASS, H2 PASS). Every strict pass of every P_F card has vt > 0, so the derived
sign holds. DESI label: DESI-COMPATIBLE, but only marginally at the pinned oscillation angles: the lowest strict pass has
Sigma m_nu = 64.1 meV, against 64.2 meV for D2. Once delta and theta_23 float, compatibility is comfortable (V3-S reaches
60.4 meV). V4-S (IO): THEORY-LIMITED in both histories, so no IO pass was found and none is excluded. Card F, frozen
counts: run-1 H1 {P_F-ALLOWED 3, not reproduced 4}, H2 {P_F-ALLOWED 14, not reproduced 10}. The "not reproduced" rows
are a precision artefact of the reproduction check (see "Card F" below).** The full verdict line is printed further down.

- The run:
  - controls C0-C2 ALL PASS (bau_sign_controls run 1, 10:00:47-10:01:30);
  - bau_sign_run run 1, 10:01:43-10:55:50 (3247 s, pool of 8, kappa tables 311 s): 28 jobs, none failed; card F status
    ok.
- Precision: no precision fallback at any exact point. The closed-form L_s agrees with the mpmath route to at most
  5.8e-15, and the response check is within 4.4e-16 of 1.
- The exact rule agreed with the fast rule at every exact point: 0 rule-rejected points in every job.
- No code or text above the marker changed after the freeze (prefix sha256 f64dd030...e647). No deviations.

### What P_F does

1. **Sign.**
   - 0 of the 136 strict passes of S and the profile have vt < 0 (H1 30, H2 106), and 0 of the 29 strict passes of
     S-sign and V3-S.
   - In every P_F job c_eff(Lambda) >= 2d at every exact point, so no vt < 0 point was admitted.
   - At the 165 strict passes of all cards, c_eff(Lambda) = 0.0123-0.0211. That is at least 1.9 times the reversal
     threshold 2d = 0.0063.
   - The corner that the allowances leave open for vt < 0 does exist, but it makes no asymmetry. S-sign (sign rule
     only) admitted 26 vt < 0 points per history with c_eff(Lambda) < 2d. One of them has c_eff(Lambda) = -0.0004, with
     a share of -1.87. None passes: the best R_hi is 0.14 in H1 and 0.05 in H2.
   - Negative shares are generic, not rare: 2349 of the 2353 exact points have at least one. Sign reversal needs more
     than a negative share: it needs c_eff(Lambda) < 2d, and no strict pass comes close.
2. **Size.**
   - The strict passes have vt = +3.3e-11 to +1.45e-10 GeV. The implied coefficient at M_Delta = m_R,
     c(m_R) = vt m_R^2/(4 w T_b), is 0.019-0.22: the size of a one-loop log, as the Proposition says. One V3-S pass needs
     1.22, which means M_Delta near m_R/3; it sits 3 % inside the upper edge of its window.
   - The window is wide, however. At the strict passes it is |vt| in [~8e-13, ~2.4e-9] GeV (medians), 3.2-3.5 decades.
   - It removes nothing that baryogenesis keeps: every strict pass of S-sign (5 in H1, 10 in H2) is also
     P_F-consistent. The sign does the work.
3. **The floor at the pinned angles.** With delta = 212 deg and s23^2 = 0.47 (the NuFIT 6.0 NO best fit, as in Test
   BAU), the profile gives:
   - m_1 < 2 meV (bins 0-1): EMPTY in both histories. No vt > 0 sample there passes Test BAU's acceptance cap
     (M_3 <= cap); in bin 0 only 16 % of the vt > 0 samples exist at all. Every vt < 0 sample that passes the cap fails
     the P_F rule.
   - m_1 in [2, 3] meV: certified FAIL in both histories (best R_hi 0.0011 in H1, 0.057 in H2; the search diagnostics
     pass).
   - m_1 in [3, 4] meV: certified FAIL in H2 (best R_hi 0.0086). SEARCH-LIMITED in H1: the best R_hi is 0.27 from one
     seed and 0.0086 from the other.
   - m_1 in [4, 4.249] meV: PASS in H2 with 2 strict passes, both at R_lo 2.80 (MARGINAL). THEORY-LIMITED
     (configuration) in H1.
   - Every bin above m_1* is PASS in both histories.
   - So at the pinned angles the lower edge is m_1 = 4.19 meV (Sigma m_nu = 64.1 meV) in H2. It is bracketed by the
     certified FAIL below 4.0 meV (63.8 meV).
   - In H1 the lower edge is m_1 = 4.83 meV (65.1 meV), and that point has R_lo 1.00. S-sign has a P_F-consistent H1
     strict pass at 4.68 meV (64.9 meV), outside the frozen range definition.
   - The run-1 passes that reached lower all had vt < 0: H2, class 2, m_1 2.75-3.59 meV, Sigma 62.0-63.2 meV.
4. **The floor does not survive free angles.**
   - V3-S (delta and theta_23 over their NuFIT 3 sigma ranges, P_F rule) has strict passes below the floor of item 3:
     - H1: m_1 = 1.50 meV (Sigma 60.4 meV), at delta = 364 deg (the 3 sigma edge), s23^2 0.484, R_lo 6.1;
     - H2: m_1 = 2.82, 3.45, 3.61 and 3.74 meV (Sigma 62.1-63.4 meV), at delta 254-288 deg.
   - So the floor of item 3 is a property of the best-fit angles, not of P_F.
   - A hint, not a result: in H2 every strict pass below 4 meV has delta between 254 and 288 deg, and every one at
     delta < 210 deg has m_1 >= 5.1 meV. This is a possible delta-m_1 correlation, seen in 11 points; V3-S has no
     profile.

### Profile (card S and the ten m_1 bins, P_F rule)

| bin | m_1 (meV) | H1 label | H1 acc / pass / strict | H1 best strict R_lo | H2 label | H2 acc / pass / strict | H2 best strict R_lo |
|---|---|---|---|---|---|---|---|
| 0 | 1e-4 - 1 | EMPTY | 0 / 0 / 0 | - | EMPTY | 0 / 0 / 0 | - |
| 1 | 1 - 2 | EMPTY | 0 / 0 / 0 | - | EMPTY | 0 / 0 / 0 | - |
| 2 | 2 - 3 | FAIL | 36 / 0 / 0 | - | FAIL | 36 / 0 / 0 | - |
| 3 | 3 - 4 | SEARCH-LIMITED | 37 / 0 / 0 | - | FAIL | 40 / 0 / 0 | - |
| 4 | 4 - 4.249 | THEORY-LIMITED | 76 / 0 / 0 | - | PASS (MARGINAL) | 64 / 2 / 2 | 2.80 |
| 5 | 4.249 - 5 | PASS | 108 / 8 / 7 | 6.19 | PASS | 112 / 21 / 21 | 6.57 |
| 6 | 5 - 6.5 | PASS | 108 / 18 / 9 | 12.5 | PASS | 109 / 18 / 18 | 6.22 |
| 7 | 6.5 - 8.5 | PASS | 112 / 20 / 4 | 4.53 | PASS | 111 / 18 / 18 | 5.21 |
| 8 | 8.5 - 12 | PASS (MARGINAL) | 107 / 13 / 2 | 2.28 | PASS | 114 / 18 / 16 | 4.53 |
| 9 | 12 - 23 | PASS | 105 / 5 / 2 | 4.03 | PASS | 113 / 13 / 13 | 3.53 |
| S | 1e-4 - 23 | PASS | 208 / 22 / 6 | 12.3 | PASS | 204 / 18 / 18 | 6.55 |

- Rule-rejected points: 0 in every job.
- The labels RV-HIER10, RV-TUNE100 and RV-SEQ equal the primary labels in every job.

### Sharpened ranges (strict passes of S and the profile) against Test BAU run 1

| | H1, P_F | H2, P_F | H1, Test BAU run 1 | H2, Test BAU run 1 |
|---|---|---|---|---|
| strict passes | 30 | 106 | 7 | 24 |
| m_1 (meV) | 4.83 - 18.0 | 4.19 - 23.0 | 5.1 - 12 | 2.8 - 23 |
| Sigma m_nu (meV) | 65.1 - 91.2 | 64.1 - 102.7 | 65.5 - 78.3 | 62 - 103 |
| m_bb (meV) | 0.80 - 6.62 | 0.094 - 16.8 | 1.4 - 6.1 | 0.28 - 17.5 |
| vt (GeV) | +3.3e-11 to +8.6e-11 | +3.9e-11 to +1.34e-10 | +3.3e-11 to +6.6e-11 | -5.0e-10 to +9.9e-11 (7 negative) |
| branch classes | 9, 10, 11, 13, 14, 15 | 10, 11, 15 | 10, 11, 13, 14 | 2, 10, 11, 15 |
| dominant state (GeV) | 1.9e12 - 1.04e13 | 9.4e11 - 3.0e12 | 4.2e12 - 1.04e13 | 1.7e12 - 3.0e12 |
| z_start of the dominant state | 0.55 - 3.00 | 0.94 - 3.00 | | |
| c(m_R) | 0.0195 - 0.106 | 0.0191 - 0.216 | | |

- Delta = 1 at every strict pass. The class-2 points, with Delta up to 9.7 (near the TUNED threshold), are gone.
- The upper ends of m_1 and Sigma m_nu are not results: m_1 <= 23 meV is Test BAU's acceptance row D2', an input.
- Apart from the H2 floor, the ranges are wider than run 1's, not narrower. The profile searched every bin, where run 1
  found 7 and 24 strict passes.
- Edge concentration persists.
  - 20 of 30 strict passes (H1) and 103 of 106 (H2) have z_start >= 2.9.
  - The best interior strict passes (z_start < 2.9) have R_lo 12.5 (H1) and 4.86 (H2).
  - Test BAU-E showed that run 1's passes survive a tighter tail rule; these new passes were not retested.
- The two passes that make the DESI label COMPATIBLE:
  - H2, bin 4: m_1 4.19 and 4.23 meV, Sigma 64.11 and 64.16 meV, both at R_lo 2.80 (below 3 R_thr = 2.94);
  - one of them is on the tail edge (z_start 3.000), the other interior (z_start 1.92).

### S-sign, V3-S, V4-S

- **S-sign** (sign only): PASS in both histories.
  - Strict passes: H1 5 (m_1 4.68-17.2 meV, Sigma 64.9-89.5 meV); H2 10 (m_1 4.85-21.1 meV, Sigma 65.1-98.3 meV).
  - All have vt > 0, and all are P_F-consistent.
  - 26 vt < 0 points per history were accepted (c_eff(Lambda) from -0.0004 to 0.0063); none passes.
- **V3-S**: PASS in both histories; all strict passes have vt > 0.
  - H1, 3 strict passes: m_1 1.50-12.7 meV, Sigma 60.4-79.8 meV, m_bb 1.3-10.8 meV, delta 124-364 deg, s23^2
    0.451-0.572.
  - H2, 11 strict passes: m_1 2.82-23 meV, Sigma 62.1-102.7 meV, m_bb 0.56-18.6 meV, delta 157-288 deg, s23^2
    0.435-0.578.
  - H1's delta range is the whole 3 sigma range: its three passes sit at 124, 190 and 364 deg. H2's range, from 11
    points, is not a constraint. No statement about delta or theta_23 follows.
- **V4-S (IO)**: THEORY-LIMITED in both histories (reasons: configuration in H1, tail in H2), with 0 passes.
  - Test BAU's V4 (without P_F) passed in H2.
  - The run does not state "no IO pass under P_F", which needs FAIL or EMPTY in both histories. IO is unsupported, not
    excluded.

### Card F (recorded strict passes of Test BAU run 1 and Test BAU-E E1)

| source | strict passes (vt > 0) | frozen verdict counts | row-level verdicts (all rows) |
|---|---|---|---|
| run 1 H1 | 7 (7) | P_F-ALLOWED 3, not reproduced 4 | P_F-ALLOWED 7 |
| run 1 H2 | 24 (17) | P_F-ALLOWED 14, not reproduced 10 | P_F-ALLOWED 17, excluded by sign 7 |
| BAU-E z_tail 1 H1 | 7 (4) | P_F-ALLOWED 4, not reproduced 3 | P_F-ALLOWED 4, excluded by sign 3 |
| BAU-E z_tail 1 H2 | 1 (1) | P_F-ALLOWED 1 | P_F-ALLOWED 1 |
| BAU-E z_tail 2 H1 | 5 (5) | P_F-ALLOWED 4, not reproduced 1 | P_F-ALLOWED 5 |
| BAU-E z_tail 2 H2 | 17 (9) | P_F-ALLOWED 9, not reproduced 8 | P_F-ALLOWED 9, excluded by sign 8 |

- **Why rows fail the check.** The worst reproduction deviation is 1.04e-6, against the frozen 1e-9. This is a
  precision artefact of the check as implemented, not a mismatch of chart points:
  - card F recomputed the heavy masses by a double-precision Takagi factorisation of the double-rounded G, while Test
    BAU recorded them from its mpmath Takagi (dps 40). The protocol did not specify the route;
  - every failing row has M_1/M_3 between 6e-11 and 1.5e-9 (classes 2, 10, 14). There the double route can lose up
    to about eps M_3/M_1 (1e-7 to 4e-6) in M_1; the observed deviations are 2.5e-9 to 1.04e-6;
  - the rows with M_1/M_3 ~ 1e-2 reproduce to 3e-14 or better.
- **Post-run diagnostic** (NOTES/cardF_repro_diag.py and its output; not part of the protocol). All 61 rows recomputed
  along Test BAU's own mpmath route reproduce the recorded heavy masses, m_1 and vt exactly (deviation 0). m_1 and vt
  were already exact in card F. The frozen counts stand.
- **The P_F decisions at these rows are unaffected.** The closed-form L_s agrees with the mpmath route to at most
  4.4e-16 at every card F row. The mpmath route works on the 6 x 6 mass matrix, not on the double Takagi masses. No
  precision fallback occurred.
- **Row level.** Every recorded vt > 0 strict pass (43 rows) is P_F-ALLOWED. Every recorded vt < 0 strict pass (18
  rows, all class 2) is excluded by sign, with c_eff(Lambda) = 0.0125-0.0214.

### Against the priors (sec. 5)

- P_F label PASS in at least one history (80 %): PASS in both histories.
- DESI: COMPATIBLE had 30 % (TENSION 25 %, UNDECIDED 45 %).
- V4-S: the residual outcome (neither FAIL or EMPTY in both histories, nor a strict pass) had 30 %.
- Card F:
  - "Most run-1 vt > 0 strict passes P_F-ALLOWED" (75 %): met under the frozen counts (17 of the 24 counted as allowed,
    7 not reproduced) and at the row level (24 of 24).
  - "Every run-1 vt < 0 strict pass excluded" (85 %): not decided by the frozen counts, since all 7 are "not
    reproduced". At the row level all 7 are excluded by sign.

### Reading (sec. 6)

- **The sign holds.** Under P_F and S_u = +1, the type-II coefficient is positive at every point that produces the
  baryon asymmetry. Test BAU's vt < 0 passes are excluded; they were all class 2, some near the tuning threshold. The
  corner the allowances leave open for vt < 0 produces no asymmetry.
- **The size is consistent but tells us nothing.** The natural one-loop size (c(m_R) ~ 0.02-0.2) covers the values
  baryogenesis selects. But the window is 3.5 decades wide and cut nothing.
- **Input accounting.** One declared principle (P_F) replaces the scanned nuisance vt (its sign and 4.7 decades of size)
  with a derived sign and a window of natural size, and the construction still passes. That is the gain.
- **The neutrino predictions did not sharpen much.**
  - At the best-fit angles the lower edge of m_1 rises to 4.2 meV (Sigma m_nu >= 64.1 meV), right at DESI's D2 bound.
  - But V3-S has passes down to m_1 = 1.5 meV (Sigma 60.4 meV) once delta and theta_23 range over 3 sigma.
  - So this test gives no robust Sigma m_nu floor. IO is unsupported but not excluded, and delta is not predicted.
  - What remains: normal ordering favoured; vt > 0 and of natural size; Sigma m_nu anywhere from about 60 meV up to the
    acceptance edge.
- **A possible next test.** A floor that depends on delta would be a correlated prediction: delta from DUNE and
  Hyper-K, Sigma m_nu from cosmology. V3-S hints at one in H2. A two-dimensional (delta, m_1) profile under P_F would
  test it.

### Verdict line and run record

```
Test BAU-S: P_F (sign and size) T0-P(real) PASS [H1 PASS, H2 PASS]; strict ranges H1 m1 [4.83, 18] meV Sigma [65.1, 91.2] meV mbb [0.805, 6.62] meV, H2 m1 [4.19, 23] meV Sigma [64.1, 103] meV mbb [0.0941, 16.8] meV -> DESI-COMPATIBLE; S-sign PASS [H1 PASS, H2 PASS]; V4-S (IO) THEORY-LIMITED [H1 THEORY-LIMITED, H2 THEORY-LIMITED]; V3-S [H1 PASS, H2 PASS] (delta H1 [124, 364] H2 [157, 288] deg, s23^2 H1 [0.451, 0.572] H2 [0.435, 0.578]); F: run-1 strict passes H1 {'not reproduced': 4, 'P_F-ALLOWED': 3}, H2 {'not reproduced': 10, 'P_F-ALLOWED': 14}
```

- Frozen prefix sha256: 9fc88b12ac6b9d6c140edfc8e97d7fcb758fc0b6dd6b52351ea39a71229d55e9 (run 1).
- Controls all pass: True. Run elapsed 3247 s; pool 8.
- Source sha256: bau_sign_run.py b8fbfe202998167f0f8acd9e10255caf1c19e0cad0f4d3238f98845b177e0353; bau_sign_common.py
  988ab7575efd0fc81e24f9a4be4bdc47a52e1a045eca213372859d15d5ab2af6.
- Records: SR/results/bau_sign_run_run1_output.txt, bau_sign_run.json and bau_sign_run_run1.json (identical), and
  bau_sign_run_run1_checkpoint.jsonl.

### Controls (run 1)

| control | pass | key numbers |
|---|---|---|
| C0 | True | this prefix, the Test BAU prefix, the three Test BAU scripts, the two JSON records and K0: all MATCH |
| C1 | True | (a) Im T_b 2.4e-16, sum form 8.1e-16, Frobenius form 9.3e-15; (b) 3.3e-11; (c) 3.6e-16; (d) 7.5e-15, response 2.2e-16; (e) 317 draws, 6.0e-6, alternative sign min 0.18; (f) 6637 capped points, L_s 4.4e-16, a negative share at 4552, c_eff(Lambda) < 2d at 3, <= 0 at 0, min 0.0029; (g) 1020 cases, 0 disagreements (vt < 0 accepted 77, rejected 409; vt > 0 accepted 80) |
| C2 | True | (a) 16 classes, worker state restored; (b) the 31 run-1 strict passes reproduced (deviation 0, strict flags equal); (c) bin probes in workers; (d) 802 tested points, 0 mismatches, L_s 8.6e-16, vt < 0 kept 0 |
