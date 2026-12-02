# Outside dynamics: options 1, 2 and 5 (scoping, 30 September 2026)

*Written at the author's request ("lets look at 1, 2 and 5"), after the options list of 30 Sep: 1 = quantum gravity sets
the numbers at the Planck scale (criticality, MPP, asymptotic safety); 2 = the vacuum as a topological sector (Test S);
5 = a pure-state principle (Test U). Three scoping reports were written in parallel, and this note combines them:
[S1_planck_criticality.txt](S1_planck_criticality.txt), [S2_topological_vacuum.txt](S2_topological_vacuum.txt) and
[S5_purity_principle.txt](S5_purity_principle.txt), with scratch work in S1_scratch/, S2_scratch/ and S5_scratch/.*

*Not pre-registered. Nothing here is frozen. No decisive quantity of any proposed test was computed.*

## 0. Bottom line

1. **None of the three is a dynamical principle that lowers the number of declared inputs.**
   - Option 1 can at best set magnitudes, and its one success is fragile.
   - Option 2 changes the vacuum input from an assumption into a topological initial condition: a different type of
     input, not fewer inputs.
   - Option 5 is the cleanest statement of the vacuum assumption, but it derives nothing on its own.
2. **The options are not independent.**
   - **Option 5 folds into option 2.** The purity principle has no source for its complex structure J in the separated
     reading. It becomes a genuine choice of state only if the W_B holonomy sector is stable, and that is exactly
     Test S's question. On the cone carrier with W_B, purity's D5 is redundant. So option 5 becomes a small "card"
     inside Test S (S5, sec. C1).
   - **Options 1 and 2 exclude each other as formulated.** MPP needs four-dimensional Pati-Salam running up to about
     1e17 GeV, while W_B breaks SU(4) at the compactification scale mu_* ~ 1e13-1e14 GeV. Keeping PS up to 1e17 forces
     m_WR down to 1e9-1e10 GeV, where Test S is trivially passed and says nothing, and where the leptogenesis pass dies
     (S2, sec. D2).
3. **Both surviving options sit in a different Higgs content from the leptogenesis success.**
   - Test BAU passed with Higgs triplets (the renormalisable (10,1,3) carrier with Delta_L supplying the type-II term)
     and with the texture T0 (n = 1).
   - **Option 1** lives only in the doublet content: the (4,1,2) carrier with a singlet stand-in (Test LD broke the
     triplet version). Its fit needs n = 1.13-1.49, and n = 1 lies outside the MPP window at every k_tr. Moving a
     BAU-size type-II term into the doublet content needs a left-doublet vev of 88-185 GeV, which spoils Test M's
     one-doublet matching (S1, sec. B1-B2).
   - **Option 2** also forbids triplets. Its type-II analogue, mu_Phi X_L^dag Phi X_R, is odd under an exact symmetry
     of the cone package, so fermion loops never generate it: BAU-S's derivation does not carry over, and mu_Phi has to
     be declared. Without it, leptogenesis reverts to type I only, which was THEORY-LIMITED with H2 a certified FAIL.
     Test S also caps the heaviest right-handed neutrino, while BAU's passes put it near the perturbative cap (S2, sec.
     D1).
   - So **the construction's best cosmological result and both of its remaining dynamics routes currently use
     incompatible field contents.** Whether leptogenesis works in the doublet content is the question common to both
     routes.

## 1. What each study found

### Option 1: Planck-scale criticality (S1)

- **The records already disfavour it.**
  - MPP plus parity fits (M_h, M_t) only for k_tr in 10^16.12-10^17.77 GeV. Mbar_Pl, M_Pl and the asymptotic-safety
    band all lie outside that window.
  - n must be 1.13-1.49, and no principle fixes it. The AS Yukawa fixed point is inconsistent [R: planck_boundary_map;
    T3A; T3B; T4].
- **Calibration.** The SM's own multiple point, with its scale fitted to M_h, gives M_t = 170.9 GeV [C]. The
  construction adds about +2 GeV at the cost of two free inputs (k_tr and n).
- **A missing multiplet.** Test M's engine omits the (15,2,2) Sigma that its fitted n requires. Sigma shifts the
  one-loop gauge coefficients by (+16/3, +5, +5), almost exactly Test LD's content shift.
- **No usable outside scale.** The one outside scale inside the window, the heterotic string scale (about 10^17.4 GeV),
  conflicts three times:
  - level one forbids the (15,2,2);
  - a string-suppressed Majorana term gives m_3 ~ 50 eV;
  - 1/alpha_4 - 1/alpha_L = +7.3 there.

  So the brainstorm's string test M-1 is inconsistent as stated.
- **Tests.**
  - **Test M-Sigma** (about a day; a closure test): Test M with the Sigma its n needs. Prior 60 % that the window
    closes.
  - **Test P'** (half a day): asymptotic safety at the AS scale with n = 1. It has zero fitted parameters and a real SM
    discriminator (the SM alone misses M_h by 3.6 GeV there). Prior 15 % PASS, 55 % INCONCLUSIVE.
  - **Test Q-Lambda** (the joint MPP + BAU closure in the triplet content): prior 5 %.

### Option 2: the vacuum as a topological sector, Test S (S2)

- **Test S is a real test only in the spectral cone reading**, where the potential and the kinetic metric both come from
  the finite spectral triple (as in the Hessian record). With an elementary (4bar,1,2) and free quartics, the tachyon is
  a free parameter and nothing is tested.
- **Setting.**
  - M^4 x L(3,1), where L(3,1) = S^3/Z_3. The W_B connection is rigid: there is no Wilson-line modulus and no Hosotani
    potential.
  - Elementary bulk gauge fields.
  - The families are complete 16s on a brane, which keeps T0.
- **Structural finding [C].**
  - The six shape tachyons carry the same W_B twist as the leptoquark vectors, so at tree level the twisted gap is
    exactly the geometric leptoquark mass. The brainstorm's "1/(3R)" came from circle bookkeeping.
  - Test S therefore reads M_LQ,geom^2 > 2 c_2 = 4 c_4 M_eff^2, with M_eff ~ M_3: the heaviest right-handed neutrino
    sets the tachyon.
  - One scale stays free (m_WR). The brainstorm's "1/R ~ m_R" is the least favourable corner.
- **Decisive quantity.** The threshold M_eff* at which the lowest twisted mass^2 vanishes, with the heavy masses tied to
  m_WR through the a4 relation (the most favourable case), compared with the heavy spectra of the Test BAU and BAU-S
  passes.
  - Labels: FULL, OVERLAP, FAIL or MARGINAL, with a margin of about 0.3 fixed in advance.
  - Cost: about 1.5 days.
  - Prior: 45 % OVERLAP or FULL (FULL at most 5 %), 45 % FAIL, 10 % MARGINAL.
  - The main risk is normalisation: an O(sqrt2) slip is the size of the margin, so the conventions must be pinned
    first.
- **What a pass would mean.** D5 becomes a stable discrete datum instead of a saddle or a hard constraint, and the
  leptoquark, the sextet zero modes and the (10,1,3) leg drag all disappear. It is kinematics, not dynamics: the W_B
  sector is a metastable choice made by history, and the input count does not fall.
  - **Lost:** the 4D PS phase above mu_*, Test M, and the triplet type II.
  - **Gained:** one new relation, the heaviest nu_R bounded by the leptoquark scale. Through T0's seesaw it could raise
    the neutrino-mass floor, which is the only observable handle.
- **Follow-ups.**
  - **Test S-nu** (the neutrino re-check at the Test S point, with the doublet type II vt_eff = w_L^2/w and mu_Phi
    declared), run only if S gives OVERLAP or FULL.
  - **Test S-lin** (1-2 h control): W_B cannot stabilise D5 on the linear (10,1,3) arena. Prior 90 %.

### Option 5: the pure-state principle, Test U (S5)

- **It is still a REFORMULATION.** In the separated reading nothing supplies J.
  - The framed observer supplies J on the metric fibre, not on the internal one. Carrying it across means the excluded
    identified reading, a Lorentz-violating field, or a relabelling.
  - The Bogoliubov/BCS argument is blind in second quantisation: every Majorana mass has a pure quasi-free vacuum. At
    the Clifford level it is circular: the condensate is its own Hartree-Fock fixed point only if it is already pure
    [C].
  - The only purity-favouring heavy exchange is the non-native (1,1,3). This is Test J again.
- **What kind of principle it is.** In form it is a state axiom; in practice it acts as a hard constraint, because D5
  is a saddle. It becomes a genuine Bunch-Davies or Hartle-Hawking-type choice of state only through W_B
  superselection.
- **Families: compatible with Test BAU.** "Common family line" means one common *internal* direction, so
  M_R = w G (x) l l^T with G any symmetric 3x3 matrix [C]. BAU's full-rank G lies in exactly this set, so P_U neither
  predicts nor falsifies it.
- **Scope.** P_U must be restricted to the heavy, PS-breaking condensate. The type-II term and the Weinberg operator sit
  on the mirror line.
- **Recommendation.** No separate protocol. Fold a "P_U card" into Test S (Test U-W, prior about 0.25). An optional
  closure test U-X (P_U on the Dirac sector; prior 5 %) is available.

## 2. Recommended sequence

1. **Choose between options 1 and 2 by closing option 1 cheaply first: Test M-Sigma** (about a day). If the MPP window
   closes, record "magnitudes = the SM's criticality +- 2 GeV", stop the MPP line, and the choice is made. Test P' is a
   cheap optional extra, the only zero-parameter Planck test with an SM discriminator.
2. **Test BAU-L: leptogenesis in the doublet content** (about 1.5 days; prior about 30 %). This is the question common to
   both routes.
   - Cards: S1's singlet-fermion completion (a linear term -2 eps Re m_D, flavour fixed by M_u) and S2's heavy-mediator
     doublet type II (vt_eff = w_L^2/w with a declared mu_Phi).
   - If it fails, the construction's best cosmological result needs the triplets that both dynamics routes forbid. That
     is a real structural conflict, worth knowing before building either route further.
3. **Test S with the P_U card and the S-lin control** (about 1.5 days), in the spectral cone reading, with its labels tied
   to the neutrino sector. Then Test S-nu if it passes.
4. **Test BAU-D** (frozen, 4-5 h) is independent and can run as frozen. It lives in the triplet content, so its value
   drops if the doublet content becomes the working hypothesis.

## 3. What the outcomes would mean

- **M-Sigma closes the window.** The Planck scale does not set the numbers in any content the construction has. The
  magnitudes are the SM's own near-criticality.
- **BAU-L fails.** The leptogenesis success is tied to the triplet content, which the remaining dynamics routes exclude.
  Either the cosmology or the dynamics route has to give.
- **Test S passes and S-nu passes.** The construction is consistent as a Pati-Salam model on a small internal space,
  with the vacuum as a stable topological datum and one new neutrino relation. This is still not a derivation.
- **Test S fails.** D5 stays a declared hard constraint, and P_U stays a reformulation. What is left of outside dynamics
  are the long shots (E11; level-two string models), or accepting the vacuum as an initial condition.

## 4. Outcomes of the three tests (added 1 October 2026)

The user asked for items 1-3 of sec. 2 ("lets do 1 2 and 3"). Each was designed, refereed (two or three rounds),
frozen and run; the results are below each protocol's marker.

- **Test BAU-L** (SR/RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md, frozen 30 Sep 22:07): **doublet content PASS
  under both X-parity declarations, in both histories.** A referee showed that the sign of the doublet type II depends on
  how parity acts on the precursors X, which the construction does not fix (vt < 0 for P, vt > 0 for P o Z2^L); both were
  run as co-decisive cards and both pass. With vt < 0 the certified passes came from the untuned and y_t^PS <= 1
  sub-scans (H1: X_L share of the light Higgs 25-51 %, y_t^PS <= 0.66). The triplet content is not needed, so the conflict
  of sec. 0 item 3 does not arise; the price is a sizeable left-doublet vev (w_L ~ 90-180 GeV).
- **Test S** (SR/RESULTS_2026-09-30_testS_superselected_D5.md, frozen 30 Sep 23:06): **MARGINAL.** With the corrected
  normalisations (chat4 = 1/2; the spectral link sum (M_N/M_WR)^2 = 8, not 16; MS-bar matching), the twisted gap of
  L(3,1) matches the D5 tachyon (sigma = 1.01-1.11) only for the lightest doublet-content spectra (M_3 ~ 8e13 GeV), and
  falls short for the rest; no entry reaches the margin (sigma >= 2.04). Label B (evaluated at the W_R mass the
  leptogenesis used) is FAIL by a bound proved before the run. P_U INCONCLUSIVE; S-lin CONE-NECESSARY.
- **Test M-Sigma** (SR/RESULTS_2026-09-30_testMSigma_mpp_sigma_closure.md, frozen 1 Oct 02:48): **SURVIVES.** With the
  (15,2,2) Sigma that the fitted n requires, the fold disappears and the multiple-point fit reaches M_t = 172.3 GeV
  (crossing the measured value) for every Sigma mass in [m_R, 3e15] GeV, but in a window 10^15.25-10^17.2 GeV, 1-3
  decades below the Planck scale (at Mbar_Pl it gives 174.6-176.5 GeV). It is 1.4-2.3 GeV above the SM's own multiple
  point, with caveats C-q (Sigma's quartics run negative) and C-r (dropped Sigma Yukawas, 4-24 %).
- **Net.** Options 1 and 2 still exclude each other. Option 1 survives its closure test, but as a boundary just above
  unification rather than at the Planck scale, and its joint consistency with Test BAU-L's leptogenesis (which needs a
  large X_L share that Test M's one-doublet matching does not include) is not established. Option 2 is undecided at the
  margin, and its only window lies in the direction (lower m_WR) that needs Test S-nu. Option 5 stays a reformulation.
