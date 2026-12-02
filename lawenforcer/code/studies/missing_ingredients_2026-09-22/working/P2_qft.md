# P2 -- QFT / dynamics lens (stage 2 supplier), 2026-09-22

ROOT = `<repo>`, SR = `ROOT\spectral_route_2026-09`, PA = `SR\paper_reading_A`,
S2 = `scratchpad\missing\stage2\` (all scripts and outputs below; nothing was written to the repository).
Labels: [E] established in the corpus or a reference I saw; [C] computed here (script + output named); [I] my inference; [S] speculation.
Engine: a guarded copy of the Stage D tensor engine (`S2\p2_common.py`, copied from `SR\scripts\coupled_running.py` l.31-258,
all file writes removed). STATUS: final (all runs completed).

## 1. Headline

1. **Accidental U(8): CONFIRMED, and sharper than stated** [C, `p2_t1_audit_output.txt`]. At F = 0 the tree single-trace
   quartic, the universal mass, the Majorana Yukawa, the Majorana fermion box, the Yukawa anomalous dimension, and even the
   H-phi portal for the *quaternionic* bidoublet (Phi^dag Phi is proportional to 1) preserve all 64 generators of u(8). The only
   H-sector U(8) breaking at one loop is gauge: the vector box, the gauge legs, the Lambda^2 gauge term and the thermal gauge
   mass all preserve exactly the 19-dimensional su(4)+su(2)_R+u(1). The Dirac Yukawa breaks U(8) to u(4) (16) but does not
   enter the one-loop H quartic. A complex-bidoublet vev breaks the portal's symmetry to u(4)+u(4) (32).
2. **Structural theorem [C+I, high]: scalar and Majorana-Yukawa dynamics can never produce the Li sign.** U(8)-invariant quartics
   on Sym^2(C^8) are spanned by the single trace a·tr(H^dag H)^2 and the double trace b·(tr H^dag H)^2, and the cone shape is
   eta = -4a.
   - At a = 0 the pure-scalar theory is O(72)-symmetric, so a = 0 is an invariant hyperplane of the pure-scalar flow to all
     orders.
   - The Majorana box pushes a positive towards the infrared (one loop: a pure single-trace piece of sign opposite to Li).
   - Only U(8)-breaking gauge loops can move eta, and they do so at O(g^4/16pi^2) per e-fold against a tree eta = -32 g^2 (the
     vector box alone would need about 136 e-folds).
   Two-loop check [C, `p2_twoloop_scalar_output.txt`, validated on O(N) for N = 1, 2, 4]: the pure-scalar two-loop term cancels
   53% of the one-loop d(eta/alpha)/dt at Lambda. It does this by generating a positive infrared double trace, so it cannot flip
   eta. It does show that Stage D's "unbounded at t = -2.25" (which is driven by the double trace running negative) is not
   robust.
3. **Gauge vacuum alignment disfavours the SM orientation (standard positive sign)** [C, `p2_t1_t2_output.txt`]. On the rank-one
   U(8) orbit H = w w^T (w in C^4 x C^2), the Casimir / Peskin-Preskill energy sum_a g^2 ||T^a H||^2 = g^2 [(13/2)||P_10 H||^2 +
   (5/2)||P_6 H||^2] is **maximal** at product w (SM, 13/2) and minimal at maximally entangled w (colour-breaking, 11/2; sextet
   fraction s1^2 s2^2 <= 1/4). This is so even though entangled w breaks more generators (12 against 9). The reason is that
   gauge alignment minimises tr M_V^2, and product states maximise the moment-map norm. In a hard cutoff this is a split
   m_6^2 - m_10^2 = -12 g^2 Lambda^2/16pi^2 = -0.021 Lambda^2, which is about -70 m_R^2: wrong sign, and 35 times the needed
   magnitude.
4. **Mass-independent scheme: right sign, too small** [C, `p2_massrun_output.txt`]. From equal tachyonic masses at Lambda, the
   one-loop mass-tensor flow (validated on the SM: 16pi^2 beta_{m^2} = m^2(12 lambda + 6 y_t^2 - 9/2 g^2 - 3/2 g'^2) to 1e-15)
   makes the decuplet more tachyonic, which favours rank one. The split rate is exactly 2(gamma_10 - gamma_6) = -6.72/16pi^2,
   and the lambda-contraction is U(8)-universal. At m_R (t = -4.0), (m_6^2 - m_10^2)/|m_10^2| = 0.204, against the balance
   requirement (m_6^2 - m_10^2) > -(eta/alpha)|m_10^2|/2 = 2.45: a factor of 12 short. Conclusion: the relative
   sextet-decuplet mass at m_R is a scheme-dependent UV datum. The two natural schemes give opposite signs, and the cutoff
   ambiguity (about 70 m_R^2) dwarfs the needed 2 m_R^2. **The sign is an irreducible input**, and it is sufficient only on the
   cone arena (||P_6 H||^2 = d exactly, [C]). On the linear arena the maximally spread decuplet has no sextet component.
5. **M1(b), the doublet wall, generalises to a Weyl-monotonicity lemma, and a second wall appears: the axion** [C,
   `p2_t3_ew_output.txt`].
   - At the nu_R slot, on the full (1+15, 2, 2) Dirac block (128 real), the Majorana-induced mass form is PSD on the up column
     (eigenvalues 4 x16, 0 x48), zero on the down column, with zero up-down mixing. PQ U(1) (B -> e^{ia}B) is exact to 1e-12.
   - Hence M_u = K + A with A >= 0 and M_d = K, where K is any SU(2)_R-invariant PS mass, so lambda_min(M_u) >= lambda_min(M_d).
   - The (15,2,2) does supply a light quark-coupled up doublet with no nu_R coupling (the quark-universal up direction is 100% in
     the null space, top entry 0.577, nu-Dirac 0). But it comes with a degenerate down-type partner, so the light sector is a
     PQ-symmetric bidoublet. Its tree quartic prefers k_u = k_d (m_t = m_b; `A4`).
   - Both vevs nonzero means PQ is spontaneously broken at v. PQ acts on all psi_L, so it is QCD-anomalous, and its Goldstone
     (the "massless neutral pseudoscalar" of the corpus CLE result, `SR\RESULTS_2026-09-17_connes_lott_elsner.md` l.64-66) is a
     Weinberg-Wilczek visible axion, which is excluded.
   - In the quaternionic image (one doublet) the wall becomes m_t = m_b (custodial) instead.
   - RG-improved one-loop running of the up-down split (80-field engine) reduces it from 0.56 to 0.38 w^2 at m_R. There is no
     crossing, and the mixing stays exactly zero.
6. **One sign for three choices** [C+I]. sec9's two sign flips are both flips of single-trace pieces of Tr D_E^4 = 16 tr P^2 +
   8 tr(P R_H) + 2q (PA\sec9_dynamics.tex l.107-108): -kappa q (M1a), and -2 rho b tr(P R_H) (M1b, inside rho||P - v^2 - b R_H||^2,
   l.153-154). A Li-regime finite functional -c1 Tr D_F^4 + c2 (Tr D_F^2)^2 does all three jobs [C, A5]:
   - rank-one Majorana;
   - up lighter than down (quadratic coefficients 5 against 6);
   - a rank-one bidoublet vev (EW quartic 5.5 at pure up or pure down against 5.75 at k_u = k_d), i.e. m_t != 0, m_b = 0, with PQ
     unbroken (no axion).
   This compresses sec9's (kappa, rho-sign, rank-one bidoublet) into one sign, but it violates H3/H5 relative to the f0 lock. It
   is an input, not a 4D-QFT output. On the linear arena a second sign (a heavier sextet, sec9's eta||S||^2) is still needed to
   orient the rank-one orbit, because gauge alignment prefers the colour-breaking entangled points. On the cone it is not.
7. **Non-perturbative and history criteria all point to colour breaking or decide nothing** [C+I].
   - The Majorana-Yukawa channel is U(8)-universal, so it cannot beat the gauge MAC (6,1,1) unless m_10^2 < m_6^2 by about 50%.
   - Thermal gauge masses: Pi_10 - Pi_6 = g^2 T^2 exactly (Pi_6/Pi_10 = 0.930), so the sextet goes tachyonic first unless the
     zero-T decuplet mass is more tachyonic by at least 7.5%.
   - On the cone the rank-one -> spread instability has no barrier, so the zero-T minimum decides regardless of history.
   - Post-inflation PS -> SM at m_R overcloses with monopoles (Omega h^2 ~ 1e7, Kibble estimate; Preskill 1979).
8. **Irreducible vacuum inputs** (section 4): (I1) the Majorana-shape sign: a negative purity coefficient on the linear arena, or
   m_6^2 - m_10^2 > 2|m_10^2| on the cone; (I2) up-down split sign: M_d^2 - M_u^2 > 0 at m_R, beating +4 g_U^2 w^2; (I3) explicit
   PQ breaking if m_b != 0 from the same doublet sector; (I4) two hierarchy tunings (m_R, v); (I5) the arena. None is
   predictable in ordinary 4D QFT from the spectral boundary data. I1 and I2 are the same sign if a single principle flips the
   finite single trace.

## 2. Findings by task

### T1. The accidental U(8) (BRIEF2 item 3) -- CONFIRMED with corrections [C, high]
Method: for each term, the dimension of the subalgebra of u(8) (H -> tH + Ht^T, phi inert) that leaves the term invariant.
It is computed as 64 minus the rank of the linear map from generators to the variation, evaluated at 100 random field points
(`S2\p2_t1_audit.py`, output `p2_t1_audit_output.txt`; a first version with 40 samples under-determined the kernel and is
superseded).

| term (spectral boundary data at F = 0, one loop) | preserved dim in u(8) |
|---|---|
| tree tr(H^dag H)^2 | 64 |
| full tree quartic incl. quaternionic-phi portal | 64 |
| universal mass tr H^dag H | 64 |
| Majorana Yukawa psi_R H psi_R (with psi_R -> conj(t) psi_R) | invariant, residual 9e-16 |
| one-loop Majorana fermion box | 64 |
| Yukawa part of the H anomalous dimension | 64 |
| one-loop vector box on H | 19 |
| gauge Casimir form (legs, Lambda^2 gauge term, thermal gauge mass) | 19 |
| Dirac Yukawa (u(8)_R rotations compensable by psi_L) | 16 = u(4) |
| complex-bidoublet portal tr(B^dag B N^dag N) at Phi = diag(1, 0.3) | 32 = u(4)+u(4) |

- Every U(8)-breaking term in the H sector preserves exactly su(4)+su(2)_R+u(1) (19), i.e. gauging.
- Corrections to BRIEF2 item 3:
  - (a) the quaternionic portal is also U(8)-invariant;
  - (b) the Dirac Yukawa breaks U(8), but enters the H quartic only at two loops;
  - (c) with a complex bidoublet or a (15,2,2), the portal breaks U(8) once F != 0 (irrelevant at F = 0).
- Consequences:
  - the U(8) orbit type (rank one vs spread) is set by a (the single-trace sign) alone;
  - the six "accidental flat directions" of PA\sec9_dynamics.tex Prop. spectral-saddle (l.128-131: 15 tangent = 9 gauge + 6
    accidental) are pseudo-Goldstones of U(8) -> U(7)-type. They are exactly the product -> entangled deformations, and their
    mass sign is the gauge-alignment question of T2(b).
- Independent checks reproduced before trusting anything:
  - the tree cone fit g^2(8, -32, 32), i.e. (alpha, eta, kappa) proportional to (1, -4, 4) [C];
  - 16pi^2 gamma_(10, 6, phi) = (-4.34, -0.98, -0.14) (corpus value, `SR\RESULTS_2026-09-22_cone_rg_flow.md` l.77);
  - Casimir g^2 C_2 = (1.82, 0.70) = (13/2, 5/2) g^2;
  - the corpus one-loop shape coefficients vector : fermion : scalar = -264 : 512 : -336 (per g^4, g^4, lambda^2;
    PA\sec7_spectral.tex l.280-283) as -132 : 256 : -168. The ratios agree exactly, so the overall factor 2 is a normalisation
    convention.

**Invariant-hyperplane check** [C, `S2\p2_invariant_plane.py`, output `p2_invariant_plane_output.txt`]. The test starts from
a pure double-trace H quartic (a = 0; cone fit (0.373, 0, 0)) and computes the one-loop 16pi^2 (alpha, eta, kappa)-dot by piece.
- Gauge off, Yukawa off: scalar loop (22.30, 0, 0). No single trace is generated.
- Gauge off, Yukawa on: the fermion box gives (-5.02, +20.07, -20.07), a pure single trace with IR sign a > 0 (anti-Li). The
  Dirac Yukawa gives nothing here.
- Gauge on: the vector box gives (3.88, -10.35, 7.53), IR eta > 0 (Li direction, U(8)-breaking). The legs give eta-dot = +5.02.
- Net at a = 0: 16pi^2 eta-dot = +14.74, i.e. the spectral dynamics push the theory from the Li boundary into the anti-Li region.

Consequence for any supplied Li sign (survival requirement for I1): over ln(Lambda/m_R) = 4.05 the erosion is about
14.7 x 4.05/16pi^2 = 0.38 in eta (cone units, g^2 = 0.28). A supplied eta(Lambda) > 0 must exceed about 0.4, which is about 4%
of the spectral |eta| = 8.96, or it is lost before m_R [C+I].

### T2. The relevant-operator lever: sign of the sextet-decuplet split
Cone normalisation [C]: ||q||^2 = 2 z^2 and ||P_6 q||^2 = 2d, i.e. ||P_6 H||^2 = d exactly (in the ||H|| normalisation, c = 1).
V_cone = m_10^2 z^2 + Delta m^2 d + alpha z^4 + eta z^2 d + kappa d^2. At the rank-one minimum z^2 = |m_10^2|/(2 alpha), so the
d-slope is Delta m^2 + (eta/alpha)|m_10^2|/2. **Rank one is a local minimum iff Delta m^2 > 2|m_10^2|** (at eta/alpha = -4;
2.1-2.3 after running). This confirms A2 F7's balance condition with c = 1.

(a) **Mass-independent scheme** [C, `S2\p2_massrun.py`, `p2_massrun_output.txt`, trajectory `p2_massrun_traj.json`].
- Method: 16pi^2 beta_{m^2_AB} = lambda_ABCD m^2_CD + (gamma m^2 + m^2 gamma)_AB, with no fermion mass parameters at the
  symmetric point. Validated on the SM Higgs to 9e-16. The flow is run together with the Stage D flow of (lambda, Y, g), from
  equal masses m^2(Lambda) = -1 on all 76 fields.
- Boundary mass-beta matrix (rows/cols 10, 6, phi): [[58.52, 13.44, 2.24], [67.2, 11.48, 2.24], [33.6, 6.72, 1.4]]. The PS
  block-scalar structure holds to 1e-14.
- The lambda-contraction is U(8)-universal on H (row sums 10 and 6 differ only by the legs). So 16pi^2 d(m_6^2 - m_10^2)/dt =
  2(gamma_10 - gamma_6)16pi^2 |m^2| = -6.72|m^2| at Lambda, and the decuplet becomes more tachyonic towards the infrared:
  **favourable sign**.
- Result (m^2 in units of |m^2(Lambda)|; balance = -(eta/alpha)/2 is the split/|m_10^2| needed for rank one):

  | t | eta/alpha | m_10^2 | m_6^2 | m_phi^2 | (m_6^2 - m_10^2)/abs(m_10^2) | balance needed | V_prod | V_ent |
  |---|---|---|---|---|---|---|---|---|
  | 0 | -4.000 | -1 | -1 | -1 | 0 | 2.000 | 0.560 | 0.560 |
  | -1.0 | -4.281 | -0.728 | -0.695 | -0.814 | 0.045 | 2.140 | 0.3641 | 0.3596 |
  | -2.0 | -4.492 | -0.626 | -0.566 | -0.698 | 0.095 | 2.246 | 0.2765 | 0.2709 |
  | -3.0 | -4.691 | -0.584 | -0.497 | -0.607 | 0.148 | 2.346 | 0.2259 | 0.2205 |
  | -4.0 (about m_R) | -4.906 | -0.575 | -0.458 | -0.524 | **0.204** | **2.453** | 0.1920 | 0.1875 |
  | -4.25 | -4.965 | -0.577 | -0.451 | -0.504 | 0.218 | 2.482 | 0.1851 | 0.1809 |

- **At m_R the favourable split is 0.20|m_10^2| against the 2.45|m_10^2| required: a factor of 12 short.** It grows about
  linearly (0.05 per e-fold), so it would need about 50 e-folds. The eta/alpha column reproduces Stage D exactly (-4.542 at
  t = -2.25, `SR\RESULTS_2026-09-22_coupled_running.md` l.105), an independent reproduction of that trajectory.
- Caveat: beyond t = -2.25 the linear-arena quartic is unbounded along the spread decuplet (Stage D), so the rows past -2.25
  are formal. The two-loop scalar term (T4c) makes that scale uncertain. The mass numbers depend only weakly on it.

(b) **Cutoff (Lambda^2) gauge term** [C]. V_1 contains (3 Lambda^2/32pi^2) tr M_V^2(q), and tr M_V^2(q) = q^T (g^2 C_2) q
(verified equal numerically).
- Split: delta m_10^2 - delta m_6^2 = (3 Lambda^2/16pi^2) g^2 (13/2 - 5/2) = 12 g^2 Lambda^2/16pi^2 = 0.0213 Lambda^2 = 69.5 m_R^2
  (Lambda/m_R = 57): **the sextet is lighter** in a hard cutoff with the standard positive gauge sign.
- On the rank-one U(8) orbit (all points degenerate at tree level: tree V = 0.56 at every point [C]):

| w | sextet fraction | sum_a g^2||T^a H||^2 / g^2||q||^2 | tr M_V^4 / g^4 ||q||^4 | massive vectors |
|---|---|---|---|---|
| product (SM) | 0 | 6.500 | 8.25 | 9 |
| s2 = 0.3 | 0.082 | 6.172 | 6.56 | 14 |
| s2 = 0.5 | 0.1875 | 5.750 | 4.69 | 14 |
| maximally entangled | 0.25 | 5.500 | 3.75 | 12 |

  The Peskin-Preskill energy therefore prefers **maximally entangled (colour-breaking)** w. The SM orientation is its maximum on
  the orbit, so the six PGBs of item T1 are tachyonic in a hard cutoff. [I] This contradicts the slogan "gauge forces preserve
  gauge symmetry". The standard statement is "minimise the vector mass sum" (M. E. Peskin, Nucl. Phys. B 175 (1980) 197,
  bibliographic record seen). For rank-one symmetric tensors the product state has the larger moment-map norm, hence the larger
  mass sum, although it breaks fewer generators.
- The Lambda^2 coefficient is regulator-dependent; its gauge-parameter dependence was not checked. The spectral a2 term is
  exactly U(8)-universal (tr D_F^2 = y_M^2 tr H^dag H + ...), so the spectral boundary condition is m_10^2 = m_6^2 at Lambda.
  But the spectral action is a classical functional and does not specify the regulator of the quantum theory. How "equal at
  Lambda" matches onto renormalised masses at m_R therefore depends on that regulator: a mass-independent scheme gives (a), a
  hard Wilsonian cutoff gives (b). The Casimir-weighted Lambda^2 piece is a regulator datum, not a spectral output [I, high].
- Log (M^4 ln M^2) regime: the vector box prefers product w (tr M_V^4 8.25 against 3.75; one-loop vector-box dV/dt 0.970
  against 0.441). The gauge legs prefer entangled (-9.72 against -7.84). In running (renormalised) coordinates the net is
  entangled by 1% (V_prod 0.3975, V_ent 0.3936 at t = -0.75, `p2_massrun_output.txt`). In bare coordinates, where the kinetic
  metric absorbs the legs, the vector box alone decides: product. Either way the effect is a 1-2% loop effect, relevant only
  once the Li sign is supplied (it then orients the vacuum among the 6 PGBs).
- **Verdict on 2(b): ordinary gauge dynamics does not favour the SM orientation.** In a cutoff it disfavours it strongly. In a
  mass-independent scheme it is marginal (vector box for, legs against).
- Compare the balance condition c Delta m^2 >~ 2|m^2|: under a single hierarchy tuning the cutoff split (|Delta m^2| ~ 70 m_R^2)
  swamps the balance for either sign. The outcome is decided by the sign of a Lambda^2-sized, regulator-dependent quantity. The
  natural sign is wrong. The mass-independent sign is right but its magnitude is 10x short. [I, high]

### T3. The doublet-splitting / top-mass wall (M1(b)) [C, `S2\p2_t3_ew.py`, `p2_t3_ew_output.txt`]
Sequential setting: the Majorana vacuum N = w e e^T is fixed at the nu_R slot (e = lepton x R-up), then the bidoublet(s) are
examined alone. Basis: all-left Weyl, M_F = [[0, B], [B^T, N]], B in the full (1+15, 2, 2) (128 real coordinates,
orthonormal: tr B^dag B = identity to 4e-16).
- **A0**: the quadratic part of Tr(M^dag M)^2 in B is 2tr(B^dag B N^dag N) + 2tr(B* N N^dag B^T), checked against finite
  differences to 1e-4.
- **A1**:
  - up-down cross block = 0 exactly;
  - down-down block = 0 exactly;
  - up-up block eigenvalues {4 x16, 0 x48}. The 16 massive ones are the components whose right colour index is the lepton.
  - This reproduces the corpus's +4 g_U^2 w^2 up / 0 down (PA\sec7_spectral.tex l.240-245;
    `SR\RESULTS_2026-09-18_alignment_doublet_identity.md` D1) and extends it to the (15,2,2).
- **A2**: PQ U(1), B -> e^{ia}B (compensated by psi_L -> e^{-ia}psi_L), is an exact invariance of Tr D^2 and Tr D^4 (residual
  2e-12) and of the full tree quartic of the 80-field complex-bidoublet engine (3e-14). It holds for Tr f(D^2) to all orders,
  being a unitary conjugation.
- **Weyl-monotonicity lemma** [I, high; generalises A4's 2x2 lemma]. By Schur, any SU(2)_R-invariant PS mass acts as K x 1_2 on
  the R index, so the up and down columns carry the same K. The Majorana vacuum adds A >= 0 to the up column only, at tree level
  and through the one-loop fermion box (below). PQ forbids up-down mixing. Hence M_u = K + A, M_d = K, and
  lambda_min(M_u) >= lambda_min(M_d). A massless up state u (K u + A u = 0 with K, A >= 0) forces K u = 0, so **a down-type state
  with the same colour structure is exactly as light**.
- **A3**:
  - the up null space is 48-dimensional (right colour index = quark);
  - the quark-universal up direction diag(1,1,1,0)/sqrt3 x E_uu lies 100% in it, with couplings top 0.577, nu-Dirac 0,
    leptoquark 0;
  - the colour-universal (1,2,2) up direction is only 75% massless (Q = 1).
  So the (15,2,2)/S_c direction of the general seed, or the linear (15,2,2), **does** give a light up-type doublet with an O(1)
  top Yukawa and no nu_R coupling at tree level (A1 F9's hint is realised). By the lemma it arrives with a degenerate down-type
  partner.
- **A4**, the EW quartic on the light bidoublet: Tr D^4 at fixed norm on neutral (k_u, k_d) = (cos th, sin th) is
  0.5 -> 0.25 -> 0.5 for S = I4/2, and 0.667 -> 0.333 -> 0.667 for the quark direction. The minimum is at k_u = k_d, reproducing
  the corpus's "SU(2)_diag, m_u = m_d" (PA\sec7_spectral.tex l.195-196).
- **Sequential outcomes with spectral data only** [I, high]:
  - (i) Tune the lightest state: the light sector is down-type or a degenerate bidoublet. With k_u = 0: m_t = 0. With
    k_u = k_d != 0: m_t = m_b, and PQ is spontaneously broken at v.
  - (ii) The PQ current acts on all left-handed quarks, so it is QCD-anomalous and cannot be absorbed in B-L, Y or B.
    - Its Goldstone is the "physical massless mode ... the relative phase of the up-type and down-type vacuum values" that the
      corpus's CLE calculation found (`SR\RESULTS_2026-09-17_connes_lott_elsner.md` l.64-66, E6 "massless neutral
      pseudoscalar").
    - That mode is a Peccei-Quinn-Weinberg-Wilczek visible axion with f ~ v. It is experimentally excluded: K+ -> pi+ a
      (Peccei, arXiv:hep-ph/9606475, seen via search snippet stating the original PQ model and its variants are ruled out;
      Weinberg PRL 40 (1978) 223 and Wilczek PRL 40 (1978) 279, records seen).
    - This is a new exclusion of the complex-bidoublet spectral/CLE EW sector without explicit PQ breaking [I, high].
  - (iii) Make the up-type light instead (m^2 = -4 g_U^2 w^2): the down-type is tachyonic at ~m_R (A4's lemma).
  - (iv) Quaternionic image, one doublet h (PA\sec7_spectral.tex l.160-162): the Majorana term gives |h|^2 w^2, one tuning makes
    h light, and it has an O(1) top Yukawa. But k_u = k_d* gives m_t = m_b (custodial; PA\sec6_dirac.tex l.37). So there M1(b)
    *is* M4.
- **One-loop running of the split** [C, 80-field engine: H + complex colour-singlet bidoublet; Yukawa gauge invariance fixes
  conj(Phi); `p2_t3_ew_output.txt` B3]. Boundary 16pi^2 d/dt of the Majorana-induced masses (up, down), in units where the tree
  is (0.56, 0):

  | piece | up | down |
  |---|---|---|
  | scalar loop | +37.16 | +10.51 |
  | vector | +0.47 | +0.47 (up-down symmetric, as argued from {theta^X, theta^Y} proportional to 1 on the bidoublet) |
  | fermion box | -1.25 | 0 |
  | legs | -5.64 | 0 |
  | total | +30.73 | +10.98 |
  | cross (mixing) | 0 | 0 |

  - Initially the split (up - down) shrinks at 19.75/16pi^2 = 0.125 w^2 per e-fold, and the down-type Majorana-induced mass
    turns negative. (A naive fixed-coupling extrapolation would reach zero at t = -4.5.)
  - **RG-improved flow** (`S2\p2_t3_run.py`, `p2_t3_run_traj.json`): the reduction decelerates as the couplings run.

    | t | up | down | split | up-down mixing |
    |---|---|---|---|---|
    | 0 | 0.560 | 0 | 0.560 | 0 |
    | -1.0 | 0.440 | -0.033 | 0.474 | 0 |
    | -2.0 | 0.389 | -0.040 | 0.428 | 0 |
    | -3.0 | 0.363 | -0.038 | 0.401 | 0 |
    | -4.0 (about m_R) | 0.351 | -0.032 | **0.383** | 0 |

  - **No crossing: at m_R the up column is still heavier by 0.38 w^2 (68% of the tree split), and the mixing stays exactly zero
    (PQ).** Loops therefore reduce but do not reverse the Weyl ordering.
  - The same caveat applies beyond t = -2.25 (unbounded linear arena), but the result is monotone and far from zero.
- **The twisted Yukawa (A1 F9)** [I, med]: E_up - E_dn (mostly the twisted longitudinal shift) is a Yukawa *direction*. It
  separates up and down Dirac masses, i.e. it is what the complex arena already contains as independent E_up, E_dn, and it
  lifts m_t = m_b in the quaternionic image. It is not a mass term. The Weyl lemma uses only the scalar potential: the column
  that couples to nu_R gets A >= 0. So it applies whichever Yukawa basis is used, and the twisted direction does not by itself
  make the up doublet lighter.
  - The only way a twisted/Krein structure could supply I2 is through a signed trace that flips the sign of the tr(P R_H)
    portal. The corpus's Krein sector (`SR\RESULTS_2026-09-22_krein_sector.md`) is H-only and did not compute the portal:
    untested [S], outside this lens.
- **Verdict on M1(b)**: no light doublet coupling to the top exists without a non-spectral term. The minimal non-spectral input
  is (I2) a T3R-odd up-lighter-than-down split larger than the spectral one, plus (I3) explicit PQ breaking. sec9 supplies both
  (the -2 rho b tr(P R_H) cross term and lambda_d |det phi - uv|^2, whose -2 lambda_d uv Re det phi is a PQ-breaking mass mixing;
  PA\sec9_dynamics.tex l.153-154). The corpus V_dec (l.220-223) is also PQ-breaking (Re det phi).

### T4. Non-perturbative and history criteria
- **(a) Gap equation / MAC** [C+I, med].
  - The gauge channel strengths are (A2 F6): (6,1,1) +1.25 g_4^2 + 1.5 g_R^2 (attractive), (10,1,3) -0.75 g_4^2 - 0.5 g_R^2
    (repulsive).
  - The Majorana Yukawa is U(8)-universal (T1), so elementary-H exchange gives the same four-fermion strength y_M^2/m_R^2 in
    every channel. The Yukawa channel beats the gauge MAC only through the scalar-mass split. Heuristically this needs
    y_M^2 (m_6^2 - m_10^2)/m^2 >~ 4 g^2, i.e. Delta m^2/m^2 >~ 4g^2/y_M^2 = 1/2 at the spectral y_M^2 = 8 g^2 [I].
  - It reduces to T2, whose mass-independent value is ~0.2.
  - Gauge is anyway far subcritical: ladder criticality needs about C alpha > pi/3, against 2.75 g^2/4pi = 0.06 [I, standard
    ladder estimate, UNVERIFIED reference].
  - A composite (no elementary H) reading has only gauge attraction, and so selects (6,1,1) if anything.
  - Verdict: **dead** as a supplier.
- **(b) First instability during cooling** [C, `p2_t1_t2_output.txt`].
  - Pi/T^2 = lambda_ABCC/24 + Re tr(Y^A dag Y^B)/12 + C_2/4 gives: (10,1,3) 4.0017 = 3.4533 (quartic, U(8)-universal) + 0.0933
    (Yukawa, universal) + 0.455 (gauge); (6,1,1) 3.7217 (gauge 0.175); phi 1.948.
  - Pi_10 - Pi_6 = g^2 T^2 exactly. With equal zero-T masses **the sextet goes tachyonic first** (colour breaking first). The
    decuplet goes first only if m_10^2 <= 1.075 m_6^2 (both negative), i.e. a >=7.5% more tachyonic decuplet. The
    mass-independent running supplies about 20% by m_R, which would reverse the order.
  - History cannot rescue the shape: on the cone the rank-one -> spread direction has no barrier (kappa > 0, second-order loss
    of stability when Delta m^2 + eta z^2 changes sign), so the zero-T balance decides [I].
  - Monopoles [I, standard estimate]: PS -> SM leaves U(1)_em, so pi_2 contains Z.
    - M_M ~ 4 pi m_R/g ~ 1e15 GeV.
    - Kibble n_M/s ~ (T_c/M_Pl)^3 ~ 4e-17.
    - Omega_M h^2 ~ M (n/s)(2.7e8 GeV^-1) ~ 1e7.
    So a post-inflation thermal PS -> SM transition at 1e13-1e14 GeV overcloses (Preskill, PRL 43 (1979) 1365, record seen by
    A4). Any history-based selection must happen before or during inflation, where Hubble/inflaton-induced masses (not spectral
    data) decide.
  - Verdict: **dead**.
- **(c) Two-loop sign** [C, partial: pure-scalar two-loop only; gauge and Yukawa two-loop terms not included].
  - Formula: beta^(2)_abcd = -2 sum_(3 pairings) lambda_abef lambda_cegh lambda_dfgh + sum_legs gamma^(2) lambda, with
    gamma^(2)_ab = lambda_acde lambda_bcde/12.
  - Validated: it reproduces O(N) beta = (N+8)/3 lambda^2 - (3N+14)/3 lambda^3 for N = 1, 2, 4 exactly.
  - At Lambda on the cone the pure-scalar two-loop rate is (alpha, eta, kappa)-dot = (-12154, 37821, -37821)/(16pi^2)^2, i.e.
    single-trace a' = -9455 and double-trace b' = -2699 (the U(8)-invariant form eta = -kappa exactly).
  - d(eta/alpha)/dt = -4819/(16pi^2)^2 = -0.193 per e-fold, against the one-loop total +57.19/16pi^2 = +0.362 (scalar +54.88,
    vector +2.31). Two-loop/one-loop = -0.53; alpha-rate ratio -0.32.
  - Reading:
    - the one-loop sign "eta/alpha moves the wrong way" is **not robust** (A2 F6 was right);
    - but eta itself cannot cross zero through U(8)-invariant dynamics at any order (the invariant-hyperplane argument), so the
      "no crossing" verdicts stand;
    - Stage D's unboundedness scale (driven by b running negative) is **not robust**, since the two-loop term opposes it by
      about 55% at Lambda;
    - the loop expansion at Lambda is marginal (two-loop/one-loop ~ 0.3-0.5).

## 3. Candidates (suppliers), adversarially assessed

| id | mechanism | supplies | hypothesis violated / legitimacy | new inputs | test run, outcome | verdict |
|---|---|---|---|---|---|---|
| Q1 | Mass-independent running of the PS-invariant masses from equal masses at Lambda (sextet-decuplet split via gamma_10 != gamma_6) | M1(a) on the cone | None of H1/H3/H5 (the relevant operator is outside the fixed-norm quartic criterion); legitimate but scheme-bound | none beyond hierarchy tuning | `p2_massrun.py`: sign favourable; 0.204 vs 2.45 needed at m_R | dead as derivation (12x short) |
| Q2 | Cutoff Lambda^2 gauge (Peskin-Preskill) alignment | M1(a) orientation / split | regulator-dependent (the spectral a2 is universal) | a regulator | `p2_t1_t2.py`: prefers entangled (13/2 vs 11/2); sextet lighter by 70 m_R^2 | dead (wrong sign) |
| Q3 | Log-regime vector box orienting the rank-one orbit | orientation inside the U(8) orbit (after Li) | none; legitimate | none | tr M_V^4 8.25 (product) vs 3.75; legs oppose; net ±1-2% | open, only after I1 is supplied |
| Q4 | Higher loops (two-loop scalar) flipping eta | M1(a) | none | none | `p2_twoloop_scalar.py`: 53% of the one-loop d(eta/alpha)/dt, but the invariant hyperplane a = 0 forbids a flip | dead for M1(a); Stage D unboundedness not robust |
| Q5 | Gap equation / Yukawa channel beating the gauge MAC | M1(a) | premise change (composite H) | compositeness at Lambda | U(8)-universal Yukawa channel; needs Delta m^2/m^2 >~ 0.5; gauge subcritical | dead |
| Q6 | Thermal first instability plus history | M1(a) | H4 (history) | cosmology | Pi_6 < Pi_10 (sextet first); no barrier; monopoles Omega h^2 ~ 1e7 | dead |
| Q7 | (15,2,2)/S_c: light quark-coupled up doublet with no nu_R coupling | M1(b) | none (inside the general seed / linear arena) | PS-invariant mass for the (15,2,2) | `p2_t3_ew.py` A3: exists (top 0.577, nu 0), but Weyl lemma gives a degenerate down partner; PQ exact; EW quartic k_u = k_d; visible axion | dead without I2 + I3 |
| Q8 | One-loop running of the up-down split | M1(b) | none | none | `p2_t3_run.py`: split 0.56 -> 0.38 w^2 at m_R, no crossing, mixing 0 (PQ) | dead |
| Q9 | Li-regime finite functional -c1 Tr D_F^4 + c2 (Tr D_F^2)^2, c2 > c1 (bounded since Tr D^4 <= (Tr D^2)^2) (one sign) | M1(a) U(8)-level + M1(b) + rank-one bidoublet | H3/H5 against the f0 lock: the finite quartic's sign must be decoupled from the Yang-Mills f0; not derivable in 4D QFT | 1 sign + c2 (+ still the sextet-mass orientation sign on the linear arena, see below) | `p2_t3_ew.py` A5: up 5 < down 6; EW quartic minimal at rank one (5.5 < 5.75); no axion at tree level (PQ' unbroken, m_b = 0) | promising as an input principle, not a derivation |

Adversarial notes on Q9 [I]:
- (1) On the linear arena, Li selects the whole rank-one U(8) orbit. The orientation among its 6 PGBs is then set by gauge
  loops: the cutoff Casimir term picks colour-breaking entangled w (T2b), and the mass-independent regime is marginal. So a
  second sign is still needed: a heavier sextet (sec9's eta||S||^2; S = 0 on a rank-one H forces product z = c x r,
  PA\sec9_dynamics.tex l.180-181). On the cone, rank one is automatically product and this second sign is not needed.
  Net: sec9's three signed choices (kappa, eta, the rho cross-term sign) become two (Li flip, sextet sign) on the linear arena,
  one on the cone.
- (2) m_b = 0 at tree level. Any m_b then breaks PQ' explicitly, which is harmless (no Goldstone) but is an input (I3/M4).
- (3) The flip must survive running. At the Li boundary the one-loop spectral dynamics erode eta at 14.7/16pi^2 per e-fold
  (T1), so |eta(Lambda)| >~ 0.4 is needed.
- (4) No known principle inside the construction gives it. A chirality-graded trace Tr(gamma_F D_F^4) vanishes identically for
  odd D_F, since D_F^2 is isospectral on the two chiralities. The Krein weighting was already tested by the corpus (same
  eta/alpha, `SR\RESULTS_2026-09-22_krein_sector.md`).
- (5) Boson loops do push the single trace towards Li (one-loop scalar a' = +210.7 in beta), but only asymptotically: a = 0 is
  an invariant hyperplane. The only one-loop generator of eta > 0 at a = 0 is the vector box (-132 g^4 in 16pi^2 eta-dot), and it
  is beaten by the Majorana box (+4 y_M^4 = +256 g^4 at y_M^2 = 8 g^2). 4D gauge dynamics could drive Li only if both
  y_M^2 <~ 5.7 g^2 and a(Lambda) <= 0 held; both contradict the spectral boundary data [C+I].

## 4. Irreducible inputs for the vacuum (after all of the above)

1. **I1, Majorana shape sign.**
   - Linear arena: the single-trace (purity) coefficient must be negative with a dominant double trace, i.e. Li:
     -kappa q + lambda t^2 with lambda > kappa > 0 (PA\sec9 kappa(t^2 - q)). The spectral value is +8 g^2.
   - I1' (linear arena only): a heavier sextet, m_6^2 > m_10^2 (sec9 eta||S||^2 > 0), is also needed to orient the rank-one
     orbit. It must beat the gauge-alignment preference for entangled w, which is Lambda^2-sized in a cutoff and 1-2% in
     mass-independent running.
   - Cone arena: alternatively m_6^2 - m_10^2 > 2|m_10^2| at the condensation scale (sign +). Hard cutoff gives -70 m_R^2;
     MS-bar from equal masses gives about +0.2|m^2|.
   - Not predictable: the U(8)-sector sign is RG-protected against it, and the mass split is regulator data.
2. **I2, up-down split sign.** M_d^2 - M_u^2 > 0 at m_R, with magnitude > 4 g_U^2 w^2 minus the loop reduction. Equivalently the
   Majorana-Dirac portal tr(P R_H) must have a net negative coefficient (spectral +8, PA\sec9 l.108). Not predictable: the
   tree/fermion-box sign is locked to f0 > 0; the scalar loop narrows the gap; PQ forbids the mixing escape.
3. **I3, explicit PQ breaking** (a Re det phi / Tr(phi-tilde^dag phi) mass mixing or a phi-tilde Yukawa).
   - Needed whenever k_u and k_d are both nonzero; otherwise there is a visible axion.
   - Magnitude: enough to lift the would-be axion above the K -> pi a bounds.
   - The sign or phase is free (it fixes the relative vev phase).
   - Absent from every spectral functional (exact accidental symmetry).
   - Avoidable only if the bidoublet vev is rank one (k_d = 0, m_b = 0 at tree level; the Li regime gives this) and m_b comes
     from elsewhere (M4).
4. **I4, two hierarchy tunings**: m_10^2 ~ -m_R^2 against Lambda^2, and m_h^2 ~ -v^2 (M2; shared with every spectral model).
5. **I5, the arena** (a reading decision): cone (composite X) versus linear Sym^2(C^8) plus a complex or quaternionic
   bidoublet. It decides:
   - whether I1 is a quartic sign or a mass sign;
   - whether M1(b) is a doublet-splitting problem (complex) or m_t = m_b (quaternionic).

Could any be predicted? Not in ordinary 4D QFT from the spectral boundary data (verdict high for I1 and I3, med-high for I2).
The only compression found is Q9: one sign (a negative finite single trace with a positive double trace) produces I1, I2 and a
rank-one bidoublet (hence no I3 at tree level). Its origin would have to lie outside 4D QFT: a signed or graded finite trace
(H5), or an operator distinct from the one whose a4 gives the Yang-Mills term (H1).

## 5. Not done / pending
- Both background flows completed: `p2_massrun` to t = -4.25 and `p2_t3_run` to t = -4.0 (its last step was not needed).
- Not done:
  - full two-loop (gauge and Yukawa two-loop terms), and the constrained-cone version of the mass-split run (Stage F engine not
    copied);
  - the xi-dependence of the Lambda^2 coefficient (stated from general knowledge, not computed);
  - the ladder criticality reference (UNVERIFIED);
  - the neutrino-threshold sign literature (Vissani, PRD 57 (1998) 7027, record seen; not needed, since the threshold is g^2/8pi^2
    ~ 0.4% of the tree split).
- Literature seen this session:
  - Peskin, NPB 175 (1980) 197 (ScienceDirect record);
  - Weinberg PRL 40 223 and Wilczek PRL 40 279 (citation records);
  - Peccei arXiv:hep-ph/9606475 (search snippet on the PQWW exclusion);
  - Peccei hep-ph/0607268 (abstract; does not itself state the exclusion);
  - Vissani hep-ph/9709409;
  - Preskill PRL 43 (1979) 1365 (APS/ADS record, this session);
  - L.-F. Li PRD 9 (1974) 1723 (APS record, this session).
  - Raby-Dimopoulos-Susskind 1980 was seen by A2, not re-fetched.
