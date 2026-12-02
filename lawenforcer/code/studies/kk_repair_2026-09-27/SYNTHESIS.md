# KK repair search, 27 Sep 2026: synthesis

Scope: exploratory, not pre-registered. Inputs are three proposer/referee pairs in `working/`: `control_*`, `quotient_*` and `vacuum_*`, each a `_report.txt` and a `_referee.txt`, plus their `.py` and `_output.txt` files. Every number below comes from those files or from the 27 Sep RESULTS files. `[inferred]` marks a statement nobody computed.

## 1. Answer: does the KK mechanism fail?

**Yes, as a complete mechanism. Its kinematics are fine.** KK reduction on N = (S^5(a) x S^3(b))/Z2 gives the PS gauge group as isometries, a neutral graviton and g_L = g_R. The gauge fields couple universally to the finite chiral family realised as Killing spinors. All of this stands. The failures are elsewhere:

- **Chirality (F1).** The tower itself is vectorlike: the Dirac index is 0 (Witten). The finite family repairs this, but that is an import, not a KK output.
- **Higgs (F2).** No geometric Higgs exists. The minimal spectral Higgs is dead (M_t = 186.2). Doublet-triplet splitting on N hinges on a/b < 1.291, against data of 1.31-1.33.
- **Control (F3).** This is structural. For any gauge field that comes from an isometry, (M_D l_K)^2 V_P f = 2/g^2 at tree level, with no Mbar and no warp factor in it. At g ~ 0.5 this forces M_D R to be about 1. On N, M12 a = 0.850 and M12 b = 0.640.
  - The honest theory uncertainty ranges from 11% (per-component curvature, generous species scale) to O(1): the internal Ricci scalar over Lambda_s^2 is 2.45, and the one-loop power terms exceed tree, |P4|/K4 = 1.34.
  - So the absolute KK scale is uncertain by up to +-0.19 decades.
- **Predictivity (F4).** a/b is set by flux densities (sqrt2 q3/q5) in the only stable vacuum. The one ratio-fixing flux, F8, is tachyonic.
  - The programme's own full spectral action on S^5 x S^3 has V_E > 0 everywhere and rolls away to decompactification, with no interior minimum (vacuum referee).
  - The only sharp output is M_KK = g4 Mbar/sqrt6 = 4.8e17 GeV (about 5%). It depends on the flux doubling: without flux it would be 3.6e17.

**The repair search does not rescue the mechanism.**
- F3 and F4 have no repair inside higher-dimensional gravity. Every route tried for them is DEAD: other spaces, free quotients, warping, large flux, species, the string/WZW reading, Casimir energy, curvature-squared terms, and the full spectral action.
- F2 has one partial repair, the W_B lens quotient N3 = (S^5/Z3 x S^3)/Z2. It makes doublet-triplet splitting geometric and the Majorana carrier colour-blind. It pays with:
  - a declared topological bit equivalent to D5;
  - the loss of the 4D PS phase, and with it Test M;
  - a low m_R (about 1e6-1e10 GeV, depending on the declared light content).
- The net verdict on the KK line is **kinematic success, dynamical and quantitative failure**. N3 is a sharper, more falsifiable variant. It is not a repair of what killed the line.

## 2. All candidate repairs, ranked

Ranking rule: referee verdict (SURVIVES > WOUNDED > DEAD), then how much of the construction the candidate keeps, then how cheap its decisive test is.

| # | Candidate | Lens | Failure | Proposer | Referee | One-line reason |
|---|---|---|---|---|---|---|
| 1 | C1: N3 geometric DT splitting (untwisted odd Phi) | quotient | F2 | PROMISING | **SURVIVES** (corrected) | The triality projection is exact. (1,2,2) is the lightest untwisted odd mode and (6,1,1) is absent, but only for a/b < sqrt7; the flux-vacuum stability is unverified. |
| 2 | Two-flux Minkowski F5 + F3 (+F8) | vacuum | F4 | MARGINAL | WOUNDED | It is the line's only stable vacuum, but a/b = sqrt2 q3/q5 is an input, and stability is checked for homogeneous modes only. |
| 3 | R8: robust-content reading (no repair) | control | F3/F4 bookkeeping | MARGINAL | WOUNDED | The policy is right. The equal-radii exclusion ranges from 3.9 sigma down to 1.5 sigma or less, depending on the uncertainty prescription. |
| 4 | C2: N3 gauge relations, m_R "prediction" | quotient | F4, F3 | PROMISING | WOUNDED | LOW-mR holds in direction. m_R is a function of the declared content (the claimed L-R consistency condition was an artefact), and the thresholds are mis-estimated. |
| 5 | LENS-3221 (same object as C1+C2) | vacuum | F2, F4 | PROMISING | WOUNDED | The boson group theory holds. The family does not descend as a single field, so test L3 is ill-posed. Merge with C1/C2. |
| 6 | C3': family from three independent Z3-character sectors | quotient | F1/F2 on N3 | MARGINAL | WOUNDED | Consistent and anomaly-free, one 16 in total. It is the hybrid family with two free Yukawas and loses the PS Yukawa relations. |
| 7 | R2: W_B lens quotient as a control repair | control | F3 (weak), topology | MARGINAL | WOUNDED (DEAD for F3) | The gain is 1.116x, so M12 b = 0.714 is still sub-Planckian. The Z3 needs J on R^6, which relocates the input. |
| 8 | C3: reg-bundle family with a single coupling | quotient | F1/F2 | DEAD | DEAD | y_nu = y_t at the predicted m_R gives m_nu of 0.19 keV to 2.9 MeV. The single coupling is an extra assumption. |
| 9 | C4: colour-singlet geometric Majorana (1,1,3) on N3 | quotient | F2 | DEAD | DEAD | 9 + 4 rho^2 > 8 + 3 rho^2 always, so it is never lightest (1.99e18 GeV). A gauge 3-form has no mass parameter. |
| 10 | C5: N3 plus Test M's PS running | quotient | F4 | DEAD | DEAD | N3 has no 4D SU(4). It would need about 21 units of threshold. |
| 11 | C6 / "larger quotient": Hopf Z_n for control | quotient, vacuum | F3 | DEAD | DEAD | M12 grows as n^(1/10) but the injectivity radius falls as 1/n. n not dividing 3 kills nu^c nu^c. M12 b >= 1 needs n >= 87. |
| 12 | R1: large free quotients N/Gamma | control | F3 | DEAD | DEAD | The Guenther cap is min(M12 R, M12 sys) ~ 2.02. Keeping PS allows only RP5 x RP3, which is not spin. |
| 13 | C7: N/U(1)_{p,q} (Witten's M^{pqr}) | quotient | F2/F4 | DEAD | DEAD | No (p,q) keeps both Q and the Higgs untwisted, so every multiplet needs its own monopole bundle. |
| 14 | Metric squashing / AdS tachyon as geometric Higgs | vacuum | F2 | DEAD | DEAD | Normaliser lemma: all 11 SU(3) x SU(2)_L-invariant metrics are U(1)_{B-L}-invariant. |
| 15 | F8 + Lambda Minkowski (Einstein product) | vacuum | F4 | DEAD | DEAD | Volume-only sources make the relative mode a tachyon: m^2 a^2 = -8.0. |
| 16 | Freund-Rubin + F5/F3 admixture (AdS) | vacuum | F4 | DEAD | DEAD | The ratio is freed again, and the AdS radius L ~ 0.57 a is Planckian. |
| 17 | Curvature-squared + Lambda (GB, a4, Ric^2, Riem^2, Weyl^2, R^2) | vacuum | F4 | DEAD | DEAD | Ghosts, saddles or negative Planck mass. The full spectral action is a positive runaway, and the a4 "1.2383" point is a truncation artefact. |
| 18 | Casimir + Lambda | vacuum | F4 | DEAD | DEAD | Needs about 1e5 fields for g4^2 = 0.22. The ratio is scheme-dependent (zeta(-2) = 0.3128). |
| 19 | R7: string / current-algebra reading | control | F3, F4 | MARGINAL | DEAD | S^5 has no WZW realisation, and L and R sit on opposite worldsheet chiralities [literature, recalled]. The minimal (10,1,3)-admitting levels are 7-8 units of alpha_4^-1 off. |
| 20 | R3: other internal spaces | control | F3 | DEAD | DEAD | M_D R = 0.40-1.18 for every PS-containing space at g ~ 0.5. Large spheres are worse by Ricci_int (856 on S^59, 2320 on S^145). |
| 21 | R4: warping / non-compact internal space | control | F3 | DEAD | DEAD | The 4D Yang-Mills term is Weyl invariant, so 1/g^2 carries no warp factor. |
| 22 | R5: large flux quanta | control | F3, F4 | DEAD | DEAD | g4^2 ~ a^-7 at fixed M12 and b: control is bought only with small g. |
| 23 | R6: species / induced gravity / tower thresholds | control | F3 | DEAD | DEAD | Induced Mbar does not enter the identity. Charged species screen. Loop > tree at Lambda_s. |

Items 1, 4, 5, 6 and 7 are the same geometry, N3, seen through three lenses. Section 3 treats them as a single repair. Items 2 and 3 are not repairs. Item 2's stability gap is a precondition for every KK candidate, including N3, so it is folded into Protocol K below.

## 3. The surviving repair: the W_B lens quotient N3

### 3.1 Idea

W_B = exp(2 pi i (B-L)) = diag(w,w,w,1) acts on R^6 = Lambda^2 C^4 with eigenvalues w (three times) and w^2 (three times), and never 1. So it acts freely on S^5 as the Hopf Z3. The quotient N3 = (S^5/Z3 x S^3)/Z2 has the following properties (all three lenses agree):
- pi_1(N3) = Z6;
- isometry group SU(3) x U(1)_{B-L} x SU(2)_L x SU(2)_R (centraliser u(3) + so(4));
- a unique order-3 spin lift, and the lens space is spin.

An untwisted field keeps exactly the colour-triality-0 part of every harmonic, because W_B acts on an irrep as w^triality. This is a theorem, re-derived by the referee through Gelfand-Tsetlin branching. The triality-0 dimensions are:

| SU(4) irrep | 6 | 10 | 15 | 20' | 50 | 64 |
|---|---|---|---|---|---|---|
| triality-0 dim | 0 | 1 | 9 | 8 | 20 | 16 |

### 3.2 What it fixes

**Doublet-triplet splitting becomes geometric** (C1, referee check R2). The lowest untwisted odd Phi modes at rho = a/b = 1.32716, in units of m^2 a^2:

| mode | m^2 a^2 |
|---|---|
| (1,2,2) | 5.284 |
| (8,2,2) | 17.284 |
| (10,1,1)_{-2} + (10bar,1,1)_{+2} | 21 |
| (1,4,4) | 26.42 |

- The (6,1,1) triplet and every triality != 0 state are absent.
- The QQ and q^c q^c Yukawa channels carry characters w^2 and w, so the triplet Yukawa channel vanishes too.
- The question of a/b against sqrt(5/3) = 1.291 on N becomes moot.
- **Correction (referee E1):** the claim holds only for a/b < sqrt7 = 2.646. Above that the decuplets at 21/a^2 are lighter than the bidoublet, and tachyonic after tuning the bidoublet massless (-0.87/a^2 at rho = 2.7). At the data radii (1.26-1.33) the margin is wide.

**No leptoquark vectors** appear anywhere in the spectrum.

**The Majorana carrier becomes colour-blind** (C4 by-product, confirmed by the vacuum referee). The (10,1,3) in C3 keeps only (1,1,3)_{+-2}, and the (10,3,1) keeps only (1,3,1)_{+-2}. Any carrier respecting the quotient has no u^c leg and no colour direction.

**SU(4) relation is protected.** g3 = g~ holds at tree level and is protected against every local correction, because N3 is locally N. SU(4) breaking enters only through twisted images:
- The twisted heat trace is about 1e-12 at t = 0.02 for two independent tower types: functions give -1.45e-12, co-exact 1-forms give 3.16e-12.
- zeta_D(0) = 0.
- zeta_D'(0) = +0.2975 for the scalar tower and +0.119 for the 1-form tower.

### 3.3 What it costs

**A declared bit.** The Hopf Z3 needs the complex structure J on R^6 (U(3) inside SO(6)), and the programme has proved that no spacetime datum supplies J. N is canonical in R^{6,4}; N3 is not. The Z3 *is* the vacuum-shape bit D5, entered as topology. Referees of the control and quotient lenses agree on this.

**No 4D PS phase.** Test M's PS running above m_R cannot exist on N3. Recovering m_R = 4.5e13 would need 20.8 units of alpha^-1 threshold (14 x ln(5e17/4.5e13)/2pi).

**Low m_R, set by the declared light content.** The conditions are alpha3 = alpha~, g_L = g_R and g4 = sqrt6/(Mbar a), all at 1/a.
- At one loop m_R depends on the content only through B_eff = (b_R - b_L) + (2/3)(b~ - b3).
- The asymmetric-content "FAIL" in the quotient report is withdrawn. Both referees agree that alpha_R(m_R) is free and only alpha_Y is matched.

Referee one-loop values, g_L = g_R imposed at 1/a (1/a = 5.04e17 GeV; 5.70e17 with the (8,2,2)):

| content | m_R (GeV) |
|---|---|
| Phi + Delta_R + Delta_L | 5.41e6 |
| Phi + Delta_R (asymmetric) | 2.39e7 |
| Phi + chi_R (+ chi_L, T) | 2.21e9 |
| Phi only | 5.30e9 |
| with a light (8,2,2) | 2.21e10 |

The other lenses' numbers, and where they differ:
- **Quotient proposer, two loops:** 1.70e6, 1.54e9 and 2.46e10 GeV for the corresponding contents.
- **Vacuum proposer, one loop, g_L = g_R imposed at 1/b:** 2.22e7 GeV (minimal LR, a/b needed 1.2444) and 5.14e6 GeV (parity LR, a/b needed 1.2820). Its +-10% UV corners run from 3.2e3 to 1.6e11 GeV.
- **Disagreement:** the vacuum referee calls the 1.6e11 corner not credible, because g3 = g_BL is locally protected.
- **Scale choice:** whether g_L = g_R is matched at 1/a or at 1/b shifts m_R by about 8% (2.22e7 vs 2.39e7) [inferred attribution]. A frozen protocol must declare the scale.

**The m_R precision claim is unsupported (disagreement).** The quotient proposer bounds the twisted threshold at 1-2 units. The referee applies helicity weights relative to a real scalar: -21 per massive vector, -115 per massive spin-2, +4 per Weyl fermion.
- Computed towers: -0.083 (vector-type), -0.45 (spin-2), -0.033 (1-form vector).
- The plausible total is O(1-8) units, mostly negative [inferred: the 3-form and 2-form towers were not computed].
- At slope 0.785 per unit that is a factor of up to about 500 in m_R. The sign pushes m_R lower, which strengthens LOW-mR.

**Worse Einstein ratio.** g3^2/g_L^2 = 0.889-1.0 on N3, against the Einstein product's 3/4 (19-28% off).

**Families.** No single spin^c lift of the Z6 keeps a complete 16: the survivors are 4, 6 or 6 states (leptons, Q or q^c).
- The fix is the regular-representation bundle pi_*C, which is exactly one 16 in 4D. The "3x cost" is an accounting error (quotient referee E4); the vacuum referee's "3x content" repeats it.
- This bundle has two independent Z3-invariant Yukawas: e0 e0 for leptons and e1 e2 for quarks.
- If they are set equal (y_nu = y_t), y = 0.4 gives m_nu = 2.85 MeV, 3.23 keV and 0.194 keV at M_N = 1.7e6, 1.5e9 and 2.5e10 GeV. That is dead.
- If they are left independent (C3'), the needed y_nu is 5.3e-5, 1.6e-3 or 6.4e-3, and the PS Yukawa relations are lost.
- N3 acts freely, so there are no fixed points where a brane family could sit.

**What it leaves untouched.**
- The Majorana scale.
- The Higgs hierarchy: mu^2 ~ -3/b^2 tuning, with the bidoublet a KK mode at about 1.1e18 GeV.
- F3: M12 a = 0.934 and M12 b = 0.719, with injectivity M12 (pi a/3) = 0.978; U falls only from 11.1% to 8.9%.
- The free a/b.

**An open inference.** The vacuum referee notes that the counting lemma used to rule out ratio-fixing sources covers SO(6) x SO(4)-invariant sources only. On S^5/Z3 new invariant data exist: the contact form eta with d eta = 2 omega, and H^2(S^5/Z3; Z) = Z3 [inferred, standard topology]. Nobody has checked whether these fix a/b stably. The Hopf-squashing mode is a massive U(3)-singlet fluctuation whose mass has not been computed.

### 3.4 Protocol K: N3 kinematic certification and background stability (cheap; run first)

**Questions.**
- (K1) On N3 with Phi untwisted, is (1,2,2) the lightest untwisted odd Phi mode for rho in [0.5, sqrt7), with no triality != 0 survivor?
- (K2) Does the untwisted C3 (10,1,3) keep exactly (1,1,3)_{+-2}?
- (K3) Is the two-flux vacuum (F5 + F3, option (i) of fsk_run) stable against the l >= 1 coupled metric + F5 + F3 fluctuations, including the Hopf-squashing mode?
  - For N3 only the triality-0 sector matters. N3 inherits every triality-0 instability of N.

**Method.**
- K1/K2: build the explicit W_B action on the hyb_run harmonics (X_A, Y_B and the C3 forms from fsk_run). Check the invariant subspaces against the triality-0 prediction. Rerun the Gelfand-Tsetlin + Hodge enumeration (the quotient_spectrum.py logic) for chi in {1, w, w^2}.
- K3: build the coupled scalar sector per harmonic (k <= 6 on S^5, l <= 6 on S^3): the two breathing/trace modes plus the F5 and F3 potential modes, with the fsk kinetic matrix. Report the lowest m^2 per (k,l). Vector and tensor sectors come second, and only if the scalar sector is stable.

**Controls.**
- chi = 1 on N reproduces the hyb_run tables.
- The invariant dimensions summed over chi equal the SU(4) irrep dimension.
- In K3, the (0,0) harmonic reproduces the homogeneous masses m^2 a^2 = 4.132 and 21.654 at a/b = 1.3219.
- The Freund-Rubin S^5 x S^3 limit reproduces m^2 L^2 = -18/7.

**Labels.**
- DT-GEOMETRIC if K1 holds on the whole declared range. DT-FAIL otherwise. The decuplet crossing at sqrt7 is recorded, not scored.
- MAJ-SINGLET if K2 holds.
- STABLE if every m^2 >= 0 up to the harmonic cutoff. UNSTABLE(k,l) otherwise.
  - UNSTABLE in the triality-0 sector kills the only stable vacuum of the KK line, on N and on N3 alike.
  - UNSTABLE only in triality != 0 harmonics kills N but not N3 [inferred consequence].

**Priors** (from the proposer, with the range corrected): DT-GEOMETRIC 97%, MAJ-SINGLET 97%, squashing mode STABLE 80%.

**Runtime.** About 1 h for K1/K2 (proposer estimate). A few hours for the K3 scalar sector [inferred].

### 3.5 Protocol R: the N3 content-to-m_R map and the N3 analogue of Test M (decisive)

Run only if Protocol K returns DT-GEOMETRIC and STABLE.

**Stage R1: the m_R map.**
- **Question.** For light contents fixed in advance, what are m_R, 1/a and a/b once the full twisted thresholds are included?
- **Contents:**
  - (A) Phi + Delta_R + Delta_L;
  - (B) Phi + chi_R + chi_L + T_R + T_L;
  - (C) Phi + Delta_R (asymmetric).
- **Method.** Two loops. Impose alpha3 = alpha~, g_L = g_R and g4 = sqrt6/(Mbar a) at a declared matching scale 1/a, and record the variant with g_L = g_R at 1/b. Solve alpha_R(m_R), do not impose it. Use one-loop matching at m_R with the heavy spectrum varied by x1/2 and x2. Include the twisted threshold for all metric, C4 and C2 towers with explicit helicity weights -21/-115/+4, computed from zeta_D'(0) = int K_D dt/t.
- **Controls.**
  - The SM crossing alpha3 = alpha~ at 4.52e13 GeV.
  - The SM two-loop coefficients.
  - One loop reproduces the referee's 5.41e6 / 2.21e9 / 2.39e7 (g_L = g_R at 1/a) and the vacuum proposer's 2.22e7 / 5.14e6 (at 1/b).
  - Twisted trace below 1e-12 at t = 0.02 a^2, with a zeta_D(0) = 0 check per tower.
  - Test M's central trajectory reproduced in the same engine.
- **Labels.**
  - LOW-mR if m_R < 1e11 GeV for every declared content including thresholds.
  - SEESAW-COMPATIBLE if any declared content gives m_R within a factor 3 of 4.5e13 GeV.
  - INTERMEDIATE otherwise.
- **Prior:** LOW-mR 95%.

**Stage R2: M_t from multiple-point criticality at k_tr = 1/a.**
- **Question.** What is M_t from MPP at k_tr = 1/a, using R1's m_R and LR content?
- **Setup.**
  - No PS phase.
  - Yukawas from C3' (y_nu decoupled).
  - Majorana f on nu^c only.
  - lambda_h = beta_lambda = 0 at k_tr, with M_h fitted.
- **Controls.**
  - Test M is reproduced when the LR phase is switched off.
  - The LR gauge RGEs agree with quotient_running.py.
- **Labels.** PASS if |M_t - 172.57| <= 0.58 + Delta_th, with Delta_th built as in Test M. FAIL otherwise.
- **Prior:** PASS 20% (proposer, [inferred]).

**Consequence.** A FAIL means N3 repairs only doublet-triplet splitting, at the cost of the programme's only ALIVE top-mass result. The N3 line then closes.

**Runtime.** About 2 h for R1. About a day for R2, since the Test M pipeline has to be rewired to LR (proposer estimates).

## 4. Structurally closed: do not re-propose

- **UV control of isometry gauge fields at g ~ 0.5.** (M_D l_K)^2 V_P f = 2/g^2 holds with no warp factor and no Mbar. No internal space, free quotient (Guenther cap ~2.02), warping, flux, species count or induced gravity gives M_D R >> 1.
- **Large spheres "for control".** They are worse by the contracted invariant: l_D^2 Ricci_int = 856 on S^59 and 2320 on S^145.
- **PS-preserving free quotients.** RP5 x RP3 is the only one: a 2^(1/10) gain, and not spin.
- **Hopf Z_n for control.** The injectivity radius falls faster than M12 grows. n not dividing 3 kills nu^c nu^c.
- **Ratio fixing by volume-only sources** (F8, Lambda). The relative mode is always tachyonic: -R_int is concave at fixed volume, and F8 + Lambda gives m^2 a^2 = -8.
- **Ratio fixing by a source on one sphere.** No vacuum exists.
- **Freund-Rubin plus admixture.** The ratio is freed again, and the AdS radius is Planckian (L ~ 0.57 a).
- **Curvature-squared stabilisers.** They bring spin-2 ghosts at M_KK, saddles or a negative Planck mass. The a4 "1.2383 vs 1.2444" coincidence is a truncation artefact.
- **The programme's own full spectral action as a stabiliser.** V_E > 0 everywhere for f >= 0, with a monotone runaway to decompactification.
- **Casimir stabilisation.** Needs about 1e5 fields, and the ratio is scheme-dependent (the curvature^6 log term).
- **Metric Higgs / rank reduction to hypercharge.** Every SU(3) x SU(2)_L-invariant metric is U(1)_{B-L}-invariant. The only sub-BF-bound AdS mode is a PS singlet.
- **Geometric Majorana (10,1,3) or (1,1,3), on N or N3.** Never the lightest mode. A gauge 3-form has no mass parameter.
- **U(1)_{p,q} quotients / Witten's M^{pqr}.** They need per-multiplet monopole bundles, which re-input the SM charges.
- **The string/WZW reading of N.** No S^5 CFT; L and R on opposite worldsheet chiralities [recalled]; the minimal admissible levels are 7-8 units off.
- **N3 combined with PS running above m_R (Test M as it stands).** There is no 4D SU(4).
- **A single-coupling family on N3 (y_nu = y_t).** Gives keV-MeV neutrinos.
- **Chirality from the KK tower.** Index 0 (Witten); the fluxes give 16 + 16bar.

Claims to stop quoting:
- a/b as a prediction.
- The KK scale to better than +-0.2 decades.
- "1/b lies outside the k_tr window": it is 0.035 decades above the edge, within the +-0.19 decade loop uncertainty.
- Einstein 3/4 as a test: it is 1.28-1.30 U off and has no stable vacuum.
- The equal-radii exclusion without naming the prescription: 3.9 sigma per-component, 3.0 with the power terms added, 1.5 with WZW calibration, none with invariants.

What may be quoted: M_KK = g4 Mbar/sqrt6 = 4.8e17 GeV (flux-doubled normalisation), and g_L = g_R (parity, [inferred]; Chern-Simons signs unchecked).

## 5. Relation to the Majorana synthesis and to Test M

**Majorana synthesis** (`notes/majorana_mechanisms_2026-09-27/SYNTHESIS.md`).
- **The W_B suggestion is realised exactly.** The synthesis proposed a W_B holonomy near M_KK so that only the colour-singlet part of the triplet stays light. N3 does this as a free isometric quotient. Because pi_1 is finite, no Wilson-line dynamics is needed, which also sidesteps the topology review's "Hosotani never picks W_B".
- **Leg drag is removed at the group level.** The (10,1,3) becomes (1,1,3)_{+-2}, so a renormalisable f couples to nu^c nu^c (plus nu^c e^c and e^c e^c) and never to u^c. y_t is not dragged.
- **The colour half of the alignment problem goes away.** The carrier has no colour direction.
- **The charge bit survives.** nu^c nu^c, nu^c e^c and e^c e^c all sit in the (1,1,3), so the SM Majorana direction is still a declared bit (or Test J's triplet exchange). N3 halves D5; it does not remove it. The Z3 itself needs J, so D5's colour half is relocated into the topology rather than derived.
- **The synthesis's negative verdict stands.** N3 supplies no Majorana scale: C4's colour singlet sits at 1.99e18 GeV, and the carrier Delta_R at m_R is an added non-KK field.
- **The topology review's two requirements.** N3 supplies "pi_1 containing Z3" (pi_1 = Z6). "Brane-localised or character-compensated families" can only mean the character-compensated option (C3'), because the action is free and has no fixed points.

**Test M** (M_t = 173.53 at k_tr = Mbar, PS content, m_R = 4.5e13).
- **On N the KK line is compatible with Test M but adds nothing.** 1/a = 4.804e17 GeV lies inside the (k_tr, n) window 10^16.12-10^17.77. 1/b = 6.375e17 GeV sits at the edge (0.035 decades above, within the uncertainty). PS is unbroken down to m_R, as Test M assumes. The synthesis's leg-drag threat to Test M remains open on N, because Test M used a singlet stand-in for f.
- **On N3 Test M is lost in its current form.** The leg drag disappears only because SU(4) is broken at 1/a. That same breaking moves the alpha3 = alpha~ condition from 4.52e13 GeV up to 1/a, which forces m_R down to about 1e6-1e10 GeV. Thresholds would need about +15-21 units against an estimated O(1-8) of negative sign.
- **So there are two options, and no third.**
  - Keep N, with PS running to m_R: Test M lives, and the leg drag and doublet-triplet ordering stay unresolved.
  - Take N3: doublet-triplet splitting and leg drag are resolved, Test M is lost, and Protocol R2 decides whether an LR-phase analogue recovers M_t.

None of the three lenses found a third option.