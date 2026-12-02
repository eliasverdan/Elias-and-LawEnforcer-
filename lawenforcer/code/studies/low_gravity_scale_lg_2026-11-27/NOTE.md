# Scoping LG: gravity's own scale at the start (27 November 2026)

*Unrefereed scoping, single agent. Brief: `BRIEF_LG.txt`; predictions frozen before computing: `PREDICTIONS_LG.txt`.
Scripts and outputs in `working/` (py -3.11, one thread). Nothing outside this folder edited; nothing committed.
Labels: [R] record file:line (DISPOSITIONS take precedence), [C] computed here, [L-mem] literature from memory (never
decisive), [E] estimate, [H] heuristic, [I] inference. N = spectral_route_2026-09/notes.*

## Short answer

- **Geometry: yes, easily.** A gravity-only bulk can put gravity's strong scale at the benchmark's start: flat n = 1-10
  or warped (k pi r_c = 7.48, Goldberger-Wise with m/k ~ 0.73). The KK tower is the species the record's count
  lacked, and it meets the requirement identically. KK cosmology, the proton (gauged Z_3) and the Weinberg operator
  are harmless.
- **B1: only by assumption.** Tree-level gravity induces no quartic at all [C]. A quartic appears only as a
  regulator- or UV-dependent power divergence. Its form is per-multiplet norm-only, i.e. B1's form, and rank one only
  in limits. That holds only if the completion couples to the scalars through the metric alone. That premise is B1
  moved up a level, and it goes against the expectation that quantum gravity breaks global symmetries at its own
  scale. The size lambda_N >= 1 forces gravity (or a |xi| ~ 4 pi sector) to strong coupling.
- **Inflation does not kill it** (the same xi's pass for one sign), but nothing is predicted. Generic UV terms at
  Lambda_b exceed the lightest Majorana coupling by 1e7.
- **Count: unchanged (7 hard items), premises +2 or more. Grade: MODEL-BUILDING (flat and warped); T2 CONDITIONAL on a
  metric-only completion. Prior for lowering the count: <= 2 %.**

## T0. Record check

**Verdict: the record has NOT closed this idea by name. Its one closure of "bring gravity's scale down" is by a
species count that left out a graviton tower. Most of the parts the idea needs are already fixed by the record,
and several fix the outcome (listed below).**

What the record says, at source:
- **Closure by count only.** "Gravity with many species: CLOSED by count ... N ~ (Mbar/Lambda_b)^2 ... N = 0.93-2.6e6
  ... The construction has N = 144-412" [R: N/b1_origin_scoping_2026-11-08/SCOPING_REPORT.txt l.272-277, row 11
  l.432]. Repeated in Planck line item 2 [R: N/planck_line_scoping_2026-11-17/NOTE.md l.75-77], corrected to 2.64e6
  at 1.5e15 and 5.93e4 at 1e16 [R: DISPOSITIONS_PL.txt l.15-16, l.49-50], and in the QG EFT statement [R:
  N/qg_eft_statement_2026-11-11/REPORT.txt l.103-105, l.305-309]. Species saturation (deeper theories A8) is
  CLOSED-BY-RECORD on the same count [R: N/deeper_theories_2026-11-15/working/Q_SCREEN_A.txt l.401-406]. All of these
  count the model's own fields. **A KK graviton tower was never counted. That is the opening, and the only one.**
- **Gravity's property for B1.** "The scalar couplings it induces are all O(n)-symmetric ... right property, scale
  wrong by a factor 10-100" [R: N/gl_mechanisms_2026-11-06/NOTE.md l.90-99]; same in [R: planck_line NOTE l.67-68]
  and [R: QG EFT REPORT l.158-159].
- **No search hit for ADD, Randall-Sundrum, Goldberger-Wise, "KK graviton" or "gravity-only bulk" in any NOTE,
  DISPOSITIONS or REPORT file.** The hits for "warped" are gauge-Higgs unification (closed on R1 / J2: [R:
  N/premise_audit_2026-10-25/NOTE.md l.64, l.109]; frontier survey row 7) and warped KK of gauge fields. A grep miss is
  not proof of absence.
- **27 Sep KK series and Y^14.** These make *gauge fields* from isometries. Their structural result, "(M_D l_K)^2 V_P f
  = 2/g^2 ... forces M_D R to be about 1", kills large volumes *for gauge fields* [R: N/kk_repair_2026-09-27/SYNTHESIS.md
  l.11, l.19, l.54]. That does not apply when the gauge fields sit on a brane, so it does not bear on a gravity-only
  bulk. One lesson carries over: "volume-only sources make the relative mode a tachyon" [R: same l.46, l.221], so
  the modulus needs its own stabilising sector. The metric bundle "as a Kaluza-Klein space ... yields only gravity"
  [R: N/dynamics_options_2026-10-13/working/B_y14.txt l.104]. Its fibre is the space of metrics at a point, not a
  spacetime direction.
- **Planck-line entry test** [R: planck_line NOTE l.134-149]. E1 (a massless spin-two field with full diffeomorphism
  invariance) holds below M_*. E2 (no gauge-neutral fermion) forbids bulk fermions and a gravitino, so the bulk
  is bosonic. E4 (elementary gauge fields) holds for brane gauge fields. E5 (do not make the negative directions
  physical) forbids using the (6,4) fibre as the bulk. E7 (fix a declared input by consistency) is the target here.
- **Swampland, row 18:** "FILTER ... parity and the Z_3 gauged on this basis" [R: planck_line NOTE l.108].
- **Proton and Z_3.** The adopted gauged Z_3 = exp(2 pi i X/3), X the fermion number, "forbids ... every operator
  with X not a multiple of 12, and it leaves the proton exactly stable" [R:
  N/qg_eft_statement_2026-11-11/working/adoption_z3.txt l.8-11, l.33-36]. Proton-decay audit: M_* = 5.1-6.5e15 [R: QG
  EFT REPORT l.121-124]. A Lambda_b-scale baryon violation needs c' <= 0.016-0.026 [R: same l.229-233].
- **Even dimension.** "Every gauge- and Lorentz-invariant local operator has even dimension ... NO dimension-five
  term: no Weinberg operator" [R: QG EFT REPORT l.194-204]. The Weinberg operator in Pati-Salam form is dimension six
  [R: l.212-214]. Planck-suppressed Majorana-sector terms are flagged as "a condition on the completion" [R: l.216-224].
- **The completion's dimension-six operators** must be below about 0.1-0.2/Lambda_b^2 in the portal and shape
  directions [R: QG EFT REPORT l.277-292, E3 items 9-12 l.342-349]. If M_* is about Lambda_b, gravity's completion
  *is* this Lambda_b sector.
- **Start origin:** "The start must be set near 1e16 GeV, not at the Planck scale" (Lambda_b/M_WR saturates at
  130-200); "B1 across the triplets and Phi stays declared" [R: N/start_origin_round_2026-11-26/NOTE.md l.29-35].
  The benchmark H_b re-declares Lambda_b = 1.3750e15 GeV [R: N/benchmark_sextet_bs_2026-11-25/DISPOSITIONS_BS.txt
  l.49-52]. Its boundary is (sqrt(lN) A + sqrt(pF) F + sqrt(pS) S)^2 with lN = 1, pF = 0.3, pS = 0.9, A = |D_R|^2 +
  |D_L|^2 (+ |X|^2), F = |Phi|^2, S = |Sigma|^2 [R: working/PROTOCOL_BS.txt l.8-11, l.16-18].
- **Scoping RF / TD** [R: N/rotated_form_rf_2026-11-26/DISPOSITIONS_RF_TD.txt]. The light Higgs uses b84 and b86
  (l.12-15). Under the Z_3 only (Tr X)^2 survives, so pF = pS = lambda_N and the fit FAILS (pF = 1 against
  0.2-0.42; l.19-23). The pole lies 0.295-0.308 e-fold above Lambda_b (l.36), i.e. at about 1.85e15 GeV.
- **Scoping XI** [R: N/curvature_coupling_xi_2026-11-26/DISPOSITIONS_XI.txt l.29-32; NOTE.md l.20-22, l.104-116,
  l.150-177]. xi_eff = 0.711 xi_Phi + 0.289 xi_Sigma - (K/2B) xi_Delta + ...; survival needs xi_eff >= -0.0132
  at the adopted point. The one-loop propagator for (xi - 1/6) runs Lambda_b -> m_R; the slopes d xi_eff/d xi_i at
  Lambda_b are Delta_R -1.39, Delta_L +0.21, Phi +0.73, Sigma +0.72, sextet +0.03.
- **Inflation and reheating** [R: N/vacuum_caveats_vc_2026-11-23/DISPOSITIONS_VC.txt l.18-35]. K1's history:
  m_phi = 1.35e10 GeV, T_RH = 5.6e8 GeV, H_inf >= 6.7e9 GeV (up to ~3e11). It needs a small-field inflaton or xi !=
  1/6. IH-MARGINAL [R: N/inflation_higgs_ih_2026-11-24/DISPOSITIONS_IH.txt l.43-48].
- **B1's tolerance**: the nearest face of the D5-first region lies at M-distance 2.90e-3 (sufficient, not
  necessary). "In the Euclidean norm of the coefficients, or on the relative change of the potential, the vacuum
  faces are at 1.5 % and 5 to 8 %" [R: N/b1_tolerance_2026-11-10/working/DISPOSITIONS_B1T.txt l.9-12, l.19-25,
  l.89-90]. The portals are good to 1.5-2.3 %, b84 to 5 % [R: QG EFT REPORT l.338-340].
- **Adjacent closures:** "Norm-only gravity coupling (B1 extended to xi phi.phi R)": KILLED-QUICK [R:
  N/higgs_creative_round_2026-11-22/working/S/SCREEN_HC.txt l.160-161]. F2 scalon = scalaron: ACCIDENT, a free xi or
  f0 absorbs the match [R: N/coincidence_scan_2026-11-19/f2_scalon_scalaron/REPORT_F2.txt l.8-10]. Agravity: MB, with
  protection only for f0 = f2 <~ 1e-3 to 2e-2 [R: N/qg_bundle_scoping_2026-10/NOTE.md l.330-345; planck_line NOTE
  row 11 l.101].

What is new and must be graded here: (i) the KK tower as the species that the count lacked (T1); (ii) whether
gravity *at its own strong scale* gives B1's form and size (T2). Everything else is the record's.

## T1. Geometry sizing [C: `working/lg_geometry.py` -> `lg_geometry_output.txt`]

- **The brief's numbers check out** in the convention Mbar^2 = M_*^(n+2) R^n (B): (Mbar/Lambda_b)^2 = 3.136e6 at
  1.375e15; M_* R = 12.10 (n = 6), 4.46 (n = 10); warped k pi r_c = ln(Mbar/Lambda_b) = 7.479.
- **Convention matters by up to (2 pi)^(n/(n+2)) ~ 4 in M_*.** With V_n = (2 pi R)^n (A), at M_* = 1.375e15:
  m_KK1 = 1/R = 2.8e9 (n = 1), 4.9e12 (2), 7.1e14 (6), 1.9e15 GeV (10). The first KK mode passes M_* at n = 9.
  In (B): 4.4e8, 7.8e11, 1.1e14, 3.1e14 GeV. Radii are 1e-31 to 5e-25 m.
- **Species count.** N_KK(< M_*) / N_req is 2.0-5.3 for every n in (B), and 0.32 (n = 1) down to 3e-8 (n = 10) in
  (A). The convention-free statement: at the brane-graviton strong scale E_s, defined by Omega_n (E_s R)^n E_s^2 /
  Mbar^2 = 16 pi^2, the tower below E_s holds exactly 16 pi^2 (Mbar/E_s)^2 modes. **So the KK tower meets the record's
  species requirement identically. The b1 scoping's "CLOSED by count" (row 11) does not apply to a gravity-only
  bulk.** E_s/M_* = 6-8 (A) and 1.4-4.3 (B). What has to sit at Lambda_b is E_s, not a convention-dependent M_*.
- **Warped (RS1, matter on the IR brane, Lambda_pi = Mbar e^(-k pi r_c) = M_*):** k pi r_c = 7.48 (1.375e15), 7.39
  (1.5e15), 6.88 (2.5e15), 5.50 (1e16). The first KK graviton is at 0.038 / 0.38 / 3.8 M_* for k/Mbar = 0.01 / 0.1 / 1.
  Goldberger-Wise k pi r_c = 4 (k/m)^2 ln(v_h/v_v) [L-mem, hep-ph/9907447] needs m/k = 0.73-0.85 with ln(v_h/v_v) = 1.
  These are O(1) inputs, and the value of the exponent is still a declared tuple (m/k, v_h/v_v).
- **Stabilisation** needs its own sector: the 27 Sep result "volume-only sources make the relative mode a tachyon"
  [R: kk_repair SYNTHESIS l.46, l.221]. Under strict K2 / E2 the bulk must be bosonic: GW scalar or fluxes, no
  gravitino.
- **The record's fibre cannot be the bulk** [I]. It is the 10-dimensional space of metrics at a point with the
  indefinite (6,4) DeWitt form: not a spacetime direction, non-compact, and E5 forbids making its negative directions
  physical. A (4+n)-dimensional bulk metric has a larger fibre: Spin(D(D-1)/2) x Spin(D), complex only for D = 4 mod 8
  [R: DISPOSITIONS_SD l.16-19]. The construction would then have to use the *induced* 4D metric on the brane, which is
  a new premise. (If instead it were applied to the bulk, D = 12, i.e. n = 8, would be the only n in 1-10 passing SD's
  arithmetic. Recorded as a curiosity only.)
- **Grade T1: no obstruction.** The geometry is easy and the count objection is evaded by an identity. Nothing here
  fixes a number: Lambda_b becomes the modulus (R or k pi r_c).

## T2. Does gravity at M_* give B1? [C: `working/lg_b1.py`, `lg_rank.py` and outputs]

**(a) Structure.**
- **Tree level gives no quartic** [C, sympy]. Take L = (1/2)(M^2 + sum xi_i phi_i^2) R + alpha R^2 - (1/2)(d phi)^2 - V.
  In the Einstein frame with the scalaron s = Omega^2, U_E = [V + M^4 (s - 1 - X)^2/(16 alpha)]/s^2 with
  X = sum xi_i N_i / M^2. For V = 0 the minimum over s is U_E = 0 at s = 1 + X, for every phi, xi and alpha. For V =
  lam phi^4/4 the quartic is unchanged and the first correction is -lam xi phi^6/(2M^2). Flat directions stay flat:
  gravity couples to energy, and a constant field with V = 0 has none.
- **The one scalar mode that couples is rank one, but it is a derivative operator.** The Einstein-frame kinetic
  matrix is delta_ij/Omega^2 + 6 xi_i xi_j phi_i phi_j/Omega^4 [C, rank 1]. Exchange of the trace (conformal) mode,
  or the scalaron, gives (3/(2M^2)) (d sum_i xi_i N_i)^2, with w_i = xi_i. That is a dimension-six kinetic term, not
  (sum w_i N_i)^2 in the potential.
- **A quartic appears only through a non-covariant regulator or a UV prescription.** It vanishes in dimensional
  regularisation and in field-space-covariant schemes. With a Jordan-frame constant C one gets C/Omega^4 =
  C - 2CX + 3CX^2 [C]: a rank-one quartic *tied* to a mass term -2CX with the same weights. The measure term
  ln det K brings in a second combination [C: det K = Omega^(-2n)(1 + 6Y/Omega^2), Y = sum xi_i^2 N_i;
  quartic part N X^2/2 - 6XY - 18Y^2]. So generically Q = aX^2 + 2bXY + cY^2, which is rank two. It is rank one only
  when one term dominates: pure X^2 gives w = xi, and pure Y^2 (large |xi|) gives w = xi^2. At higher orders the
  further moments sum xi^k N_i enter, and the form is then any per-multiplet norm quartic.
- **What gravity's universality does give:** a potential that depends on the multiplet norms only (O(n_A) x O(n_F) x
  O(n_S) on 132 + 8 + 120 real components). That is B1's *per-multiplet form* with six free numbers (three weights,
  three portals). **This holds only if nothing but the metric (with one xi per irreducible multiplet) couples the
  scalars to the UV.** The sextet enters A with the decuplets only if xi_X = xi_Delta, which is a condition, as in BS1.
- **Weights.** On the leading rank-one term the benchmark's (1, 0.548, 0.949) needs xi ratios 1 : 0.548 : 0.949
  (w = xi) or 1 : 0.740 : 0.974 (w = xi^2). Both are real and reachable.
- **Portals.** The benchmark needs 1, 1, 1 to under 1 % (flags) / 0.1-0.2 % (margins) [R: status_summary NOTE l.97].
  Over the regulator mixes scanned, 1 - s_ij runs from 0 to 7e-2 [C: lg_rank_output]. It is small at large |xi| (Y
  dominance: <= 5e-4 at |xi| = 12.6) and percent-level at |xi| ~ 1. Not supplied in general.
- **Inflation with the same xi's** [C on Scoping XI's slopes; cross-checked with XI's propagator, the same -0.0671].
  Along the weight direction d xi_eff/ds = -1.15 (A) + 0.400 (F) + 0.683 (S) = -0.067. The A and F+S terms nearly
  cancel, so the inflation side barely sees the weights. Survival (xi_eff >= -0.0132) needs s <= -1.14 for w = xi
  (all xi negative: -1.14, -0.62, -1.08), or s <= -0.40 for w = xi - 1/6. For w = xi^2 (sign free) it needs
  s >= +0.84. **So inflation does not kill the idea: it fixes a sign and gives a lower bound on |xi| of O(1).** This
  goes against my prediction T2a. It is not a relation either: the overall size of xi is tied to lambda_N only through
  the unknown loop coefficient c (lambda_N = c s^2/16 pi^2), so xi_eff is not predicted. The linear response is
  exact in xi at tree level and one loop, but Scoping XI computed it near xi = 1/6, and its first e-fold below
  Lambda_b is non-perturbative [R: XI NOTE l.117-122].

**(b) Size.** [E] (scheme: cutoff at the brane-graviton strong scale; zero in dimensional regularisation.)
- The record fixes the requirement: lambda_N = 1 at Lambda_b, and the pole lies only 0.3 e-fold higher (1.85e15)
  [R: RF_TD l.36]. lambda_N falls towards the infrared, so a start at M_* >= Lambda_b needs lambda(M_*) >= 1. A
  perturbative gravitational loop gives lambda ~ eps xi^2 kappa with eps = (Lambda/E_s)^(n+2)/(16 pi^2)-type
  suppression.
- Two regimes: (i) xi ~ 1 needs eps kappa ~ 1, i.e. gravity at strong coupling (NDA); (ii) gravity loop-suppressed
  (eps ~ 1/16 pi^2) needs |xi| ~ 4 pi = 12.6. In (ii) the xi-sector itself is at strong coupling (eps xi^2 ~ 1).
- **M_* = 2.5e15 and 1e16 lie above the scalar sector's own pole** (for H_b). There the scalar sector is
  non-perturbative before gravity is, and nothing connects M_* to Lambda_b. Only M_* (strictly E_s) in [1.375e15,
  1.85e15] can set H_b's start: a window of x1.35, which the modulus has to hit.

**(c) PQ couplings** [I]. The universal couplings (T_munu, xi_i |phi_i|^2 R) are PQ-blind, so b84 and b86 (the
Higgs lever E_ud and the second PQ number) are not supplied. One exception: the PQ-charged curvature coupling
xi' R Re Tr(Phi^dag Phi~) (and Sigma's analogue) is PS-, Z_3- and dimension-4-allowed. In the induced square it would
give PQ quartics tied to the weights. That needs a declared xi' and was not computed: the identification of b84-b93
in basis_191 is "NOT CHECKED" in the record too [R: RF_TD l.46-47]. So SF-RF-1 stands: the light Higgs's PQ items stay
declared.

**(d) The main objection: the start is set by gravity's UV completion, not by its universality.**
- The induced quartic is a power divergence. Its value is the UV completion's brane-localised contact term, and
  that term has no reason to respect O(132) x O(8) x O(120). These are global symmetries far larger than PS, and the
  standard expectation is that quantum gravity breaks global symmetries, unsuppressed at its own scale [L-mem;
  record row 18 uses the same lore to gauge parity and Z_3].
- **Suppression needed** [C: lg_b1 s.3]. Shape terms relative to lambda_N = 1 must be <= 1.5 % (Euclidean) to 5-8 %
  (relative change of V) for B1T's nearest face, and the portals need under 1 % / 0.1-0.2 %. At NDA strong coupling
  (regime (i)) generic shape/blind ~ O(1): a suppression of 1e-2 to 1e-3 is needed in about 200 directions. In
  regime (ii) the non-xi-enhanced terms are ~ 1/(16 pi^2) = 0.6 % if their coefficient is O(1). **This is the one
  parametric reason the idea offers: shape/blind ~ 1/xi^2.** It needs gravity weakly coupled at the start while
  |xi| ~ 4 pi (a declared hierarchy). It also needs all scalars on one thin brane (different localisations give
  different form factors), and it does not cover the portals at 0.1-0.2 %.
- **Nothing in the construction supplies the suppression.** The brane fields carry only PS, Z_3 and parity. The
  per-multiplet O(n_i) is exactly B1 restated as a property of the completion.
- **The same issue in the flavour sector** (T3): generic QG contact terms at M_* ~ Lambda_b are 1e6-1e7 times f_1.
- **Grade T2: B1's per-multiplet form follows from gravitational universality only under the premise that the
  completion couples to the scalars through the metric alone. That premise is B1 moved one level up, and it runs
  against the no-global-symmetry expectation. Its numbers are swapped for xi's plus an unknown UV coefficient.
  CONDITIONAL on that premise; MODEL-BUILDING as a mechanism.**

## T3. Proton decay and neutrinos [C: `lg_b1.py` s.3; inputs L-mem unless marked]

- **Proton: no constraint.** The adopted gauged Z_3 forbids Delta B = 1 and 2 exactly [R: adoption_z3 l.8-11,
  l.33-36]. Gauged discrete symmetries are expected to survive quantum gravity, so this holds for any M_*. Without
  the Z_3, the PS form of QQQL (F_L^4, F_R^4: gauge-invariant through epsilon_abcd, dimension six [R: QG EFT REPORT
  l.229-231]) gives tau_p(c = 1) = 2.4-5.3e32 yr at 1.375e15 and 0.8-1.8e33 at 1.85e15 (W0 = 0.10-0.15 GeV^2,
  A_L = 1.25). Against Super-K p -> e+ pi0 > 2.4e34 yr [L-mem: arXiv:2010.16098] that means c <= 0.10-0.15, or
  0.18-0.27 at 1.85e15. The record's refereed scaling gives c' <= 0.016-0.026 at 1.5e15 [R: l.232]. Mine is looser
  by about 6: a single operator with no enhancement factors. Not decisive either way.
- **Weinberg operator.** There is no dimension-five term [R: QG EFT REPORT l.194-204]. The PS form F_L F_L Phi Phi
  Delta_R^*/M_*^2 gives c v_ew^2 v_R/M_*^2 = 2.1e-3 c eV at 1.375e15 (1.2e-3 at 1.85e15), i.e. 19 % (11 %) of K1's
  m_1 = 0.011 eV. It is compatible for c <~ 1: a perturbation that can be re-fitted, and it does not spoil the
  type-II fit.
- **Majorana couplings: the sharp number.** A generic dimension-six F F Delta^*(Delta^dag Delta)/M_*^2 shifts f by
  c v_R^2/(2 M_*^2) = 4.7e-3 c at 1.375e15, against K1's f = (2.95e-10, 7.06e-5, 0.403): delta f/f = 1.6e7 c,
  66 c, 0.012 c. The lightest heavy neutrino would move from 3.9e4 GeV to ~6e11 c GeV. That is above m_phi =
  1.35e10 and T_RH = 5.6e8 GeV [R: DISPOSITIONS_VC l.19], so K1's non-thermal leptogenesis history would be lost.
  It survives only with c <~ 6e-9 in that entry, or a family-aligned completion. A dimension-four family-violating
  contact term of loop size, 6e-3, is worse still. Universal (family-blind) gravity renormalises f multiplicatively
  and is harmless. The danger is again the completion's non-universality, as in T2(d). This is the record's E3
  item 12 [R: QG EFT REPORT l.349] moved from Mbar, where delta f/f = 5c, down to Lambda_b, about 3e6 times
  sharper.

## T4. Other constraints [C: lg_geometry; E]

- **KK cosmology: harmless.** The normalcy temperature is 3e13-7e14 GeV at M_* = 1.375e15 (n = 1-10), against
  T_RH = 5.6e8: T_RH/T_norm <= 2e-5. KK gravitons decay in < 1e-13 s. For n = 1, m_KK1 = 0.4-2.8e9 GeV is below
  H_inf (>= 6.7e9), and it decays at once. A radion with m_r ~ 1/R or ~0.1 Lambda_IR is far above H_inf, so there is
  neither a moduli problem nor a destabilisation. The boundary stage precedes inflation anyway [R: start_origin
  l.22].
- **Start near 1e16 vs M_*.** "Near 1e16" belongs to W1's content. For H_b (sextet) the start is 1.375e15 and the
  pole 1.85e15, so E_s must land in a x1.35 window (T2(b)). M_* = 2.5e15 and 1e16 cannot set H_b's start.
- **Unitarity.** The brane-graviton amplitudes are strong at E_s = (1.4-8) M_* by construction. The large-xi variant
  is strong at about M_*/|xi|^(2/(n+2)) [E], i.e. below E_s for |xi| ~ 12.
- **B3.** The gravitational tadpole delta m^2 ~ c_m xi M_*^2/(16 pi^2) = 6.3e-3 c_m xi Lambda_b^2, against a tolerance
  of 1.9-5.2e-5: c_m xi <~ 3-8e-3. In the large-xi variant this is a further ~1e-3 cancellation inside a premise that is
  already declared and already 1e-4-tuned [R: QG EFT REPORT l.176-182]. It does not change the count, but it replaces
  the record's "gravity adds 1e-9 to a tuning of 1e-4" with gravity *being* the tuning.
- **Entry test.** E1 holds below E_s; E2 forces a bosonic bulk (no SUSY completion; the named non-SUSY strings are
  closed in the record: type 0' moduli runaway, heterotic one-loop anti-D5 [R: memory index, not re-read]); E4 holds
  (brane gauge fields); E5 holds if the fibre is not the bulk; **E7 fails** (no declared input fixed). R6 is now a
  premise imposed at E_s. Strict K2 holds with a bosonic bulk. The radion is a gauge singlet, so the even-dimension
  rule [R: QG EFT REPORT l.206-207] gets dimension-five terms r O_4/Lambda_r. For a classically scale-invariant
  sector they are trace-suppressed [E], not checked.

## T5. Bookkeeping (R5 and Check ST's swap rule)

| variant | removes | adds | net | grade |
|---|---|---|---|---|
| F (flat n) or W (warped), minimal xi ~ 1, gravity strong at E_s = Lambda_b | the species-count closure (not an item); Lambda_b becomes E_s (swap for R or k pi r_c) | n or warp; modulus value; stabilisation sector; one-brane localisation; xi_X = xi_Delta; the UV coefficient; B1 restated as "the completion couples only through the metric" (premise for premise) | >= +2 | MODEL-BUILDING |
| large-xi variant (gravity loop-suppressed, \|xi\| ~ 4 pi) | as above; B1's shape terms suppressed by ~1/xi^2 (a reason, not a derivation) | as above + the hierarchy \|xi\| ~ 4 pi; a non-covariant UV prescription; the sign fixed by inflation (a condition) | >= +2 | MODEL-BUILDING |
| weights from xi | lambda_N, pF, q swapped for c xi^2 and two xi ratios | portals still declared (rank one only in limits); PQ items still declared | 0 (swap) | swap |
| as a constraint set | — | Majorana flavour alignment to ~1e-8 at Lambda_b; B3 tuning against gravity's tadpole | — | FILTER (on completions) |

- Lambda_b is a premise of the setting [R: status_summary l.85-87]. Replacing it by the modulus is a number for a
  number. Goldberger-Wise turns it into O(1) inputs times a logarithm, which by the record's rule is still a swap.
- B1 (the per-multiplet shape-neutral start) is a premise, not one of the 7 hard items [R: status_summary l.85-100].
  The idea replaces it by a premise about the completion (metric-only coupling, one brane, one xi per multiplet)
  that QG is generically expected to violate. No hard item is fixed: lambda_N, pF and q are swapped; the portals,
  E_ud, the real couplings and the neutrino fit are untouched.
- **Count: unchanged at best (7 hard items); the premises grow by at least two (bulk geometry + stabilisation,
  metric-only coupling).** R5 not met.
- **Prior** that a gravity-only bulk lowers the count: <= 2 %. Prior that it is *consistent* with the benchmark
  (geometry, cosmology, proton, inflation sign): ~60 %. The two numbers are different questions.

## Predictions (PREDICTIONS_LG.txt) scored

T0 held. T1 held, except that the species match depends on the convention (an identity only at E_s). T2a held on
tree level, rank one and the swap, but was **wrong on inflation**: the same xi's pass for one sign at any |xi| >~ 1,
and fail only for the other. T2b held. T2c held, with the xi' caveat. T2d held, with the 1/xi^2 suppression as a
partial counterpoint. T3 held (Majorana 1.6e7 c). T4 held. T5 held.

## Not checked

- No referee. The loop-level structure (X, Y moments, regulator coefficients a, b, c) is illustrative. No graviton
  loop was computed with a brane regulator. Whether the xi-enhanced piece survives a physical brane thickness is
  not known.
- The PQ-charged xi' route to b84/b86: not computed (needs the basis_191 identification).
- Scoping XI's linear response at |xi| >> 1 and the non-perturbative first e-fold. VC-T, GL-I and D5's survival at
  large negative xi_Delta.
- The radion's dimension-five couplings; the warped case's IR-brane localisation of Delta, Phi, Sigma with
  different profiles; brane-localised curvature terms against R6.
- The proton matrix element and the Super-K bound are from memory (non-decisive: the Z_3 forbids the operator).
- No web reading was done; all literature is [L-mem].
