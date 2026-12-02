# P1 -- NCG / bosonic-principle lens (stage 2 supplier), 2026-09-22

STATUS: COMPLETE (2026-09-22). All four items done; three test scripts and the CLE script were run (paths below).

## 1. Headline
1. **The f0 lock is exact and total for one family.** Take any gauge-invariant weighting of the trace: the commutant of PS on
   H_F is the four sectors pL, pR, aL, aR, with arbitrary real weights. The Majorana cone quartic is (w_pR + w_aR)(1,-4,4) =
   (1/8) x the SU(2)_R kinetic coefficient = the Majorana-field kinetic coefficient. The Li sign therefore comes only with
   SU(2)_R and Sigma ghosts. Tr(chi_- F), the Krein form of reading A, is the concrete example: Li sign, SU(2)_R ghost, no gluon
   kinetic term. [established here]
2. **M1(b) is locked the same way.** The up-type portal at the nu_R slot is (k_L + 3k_R)/8 > 0 and the down-type portal is 0 in
   every sector. No weighting makes the up-type doublet light. [established here]
3. **The family-graded loophole is real but useless.** W_f = (+,+,-) with the heaviest Majorana eigenvalue in the eps = -1 family
   gives the Li sign with healthy gauge, Sigma and Higgs kinetic terms, in the window 1.19 < r3/r < 1.41. But the shape stays
   (1,-4,4), so the quartic is negative and unbounded, and the exact flat functional runs away monotonically along both the
   rank-one and the spread ray (the spread ray ends lower). [established here]
4. **Bosons break the f0 lock legitimately.** Complex scalars screen too: +1/12 against +1/3 for Dirac fermions, ratio 4. Their
   potential enters with the opposite sign. But every Laplace-type sector is again a single trace. SUSY partners cancel the
   Majorana quartic, the SUSY D-term prefers spread (eta/alpha = -3.2), and Kuchimanchi-Mohapatra (PRD 48 (1993) 4352) found
   exactly this charge-breaking D-term wall in SUSY left-right models. [established here + E]
5. **Why no single trace can work.** For any single trace on the composite cone, eta > 0 <=> alpha < 0. Li's regime needs a
   positive DOUBLE trace, which no Yukawa-coupled sector supplies. The only heat-kernel construction found that bounds a Li-sign
   quartic needs two new sectors: bosonic partners, plus fermions in adjoint-type representations whose invariant has the
   tr M_V^4 shape (33,-88,64), mixed in a tuned ratio 1/33 < t < 1/24. That is model building. [established arithmetic]
6. **The CLE Sigma ghost is convention-dependent, but not removable inside reading A.** The kinetic sign follows the effective
   finite trace form beta_eff = gamma_F eta_F:
   - reading A (eta_F = chi_-) gives beta_eff = chi_+, so Sigma is a ghost;
   - Besnard-Brouder (eta_F = gamma_F) gives beta_eff = 1, so all fields are healthy.
   But reading A's J-real D_L (anti-Hermitian Dirac block, Hermitian Majorana block) is Krein-self-adjoint only for eta_F = chi_-.
   Removing the ghost means dropping the finite Wick rotation: a reading decision. [established here]
7. **Decisive CLE test.** With the ghost removed (BB-type positive form, Euclidean D_E, Majorana line dynamical, neutral corpus
   input), the Connes-Lott potential on the PS first-order field space is EXACTLY DEGENERATE. 24/24 random minimisations reach
   V = 0 at configurations that are not gauge-equivalent to the input. They have:
   - electric charge broken (|[Q,D]|/|D| = 0.24-0.59);
   - a rank-two Majorana block;
   - stabiliser 5 instead of 10.
   The Sigma directions get no quadratic mass. CLE does not supply M1 on the PS triple. [established here]
8. **Literature items.**
   - Boyle-Farnsworth (NJP 22 (2020) 073023) constructs no action at all.
   - Dabrowski-Sitarz constrains D_F's flavour data (M4), not the potential.
   - Grand symmetry (DLM, JHEP 01 (2014) 042) IMPOSES PS -> SM through the first-order condition. The Devastato-Martinetti twist
     makes it dynamical, but along an input nu_R direction, and the corpus G4 theorem implies eta/alpha = -4 there.
   [E + I]
9. **Verdict: no principled NCG-side functional supplies M1(a) or M1(b).** The sec9 kappa(t^2 - q), eta||S||^2 and rho-terms
   remain declared inputs.

## 2. Findings

Scripts and outputs (all in `scratchpad\missing\stage2\`): `p1_graded.py` (+`_output.txt`), `p1_family.py` (+`_output.txt`),
`p1_bosonic.py` (+`_output.txt`). Conventions re-implemented from `SR\scripts\dynamics_model_III.py` (DE, T, finitegen); no corpus
module imported, nothing written to the repository.

## Item 1. Graded / weighted spectral traces S = Tr(eps F(D^dag D))

Setting. eps must commute with the PS gauge action (else S is not gauge invariant). CHECK (p1_graded): the commutant of the PS
gauge action on the one-family H_F (32) has complex dimension 4 = the four isotypic sectors pL=(4,2,1), pR=(4,1,2), aL, aR. So the
most general admissible eps (one family) is eps = w_pL P_pL + w_pR P_pR + w_aL P_aL + w_aR P_aR with REAL weights (gradings: w = +-1;
gamma_F = (+,-,-,+); particle/antiparticle = (+,+,-,-); chi_- = (+,-,+,-); J-parity forces w_pX = w_aX). Gilkey's smeared a4,
tr(eps(E^2/2 + Omega^2/12)), is linear in the weights, so every coefficient is a linear form in (w_pL, w_pR, w_aL, w_aR).

Consistency check: eps = 1 gives (alpha, eta, kappa) = (2, -8, 8) = 2 x (1, -4, 4), eta/alpha = -4.000000 (resid 7e-14): the known
single-trace cone coefficients. Portal at the nu_R slot: up-type column +8, down-type 0 (the known "+4 g_U^2 w^2 on the doublet
coupled to nu_R, 0 on the other").

Exact linear coefficients (p1_graded_output.txt):

| quantity | pL | pR | aL | aR |
|---|---|---|---|---|
| Majorana quartic on cone (alpha,eta,kappa) | 0 | (1,-4,4) | 0 | (1,-4,4) |
| su(4) kinetic | 4 | 4 | 4 | 4 |
| su(2)_L kinetic | 8 | 0 | 8 | 0 |
| su(2)_R kinetic | 0 | 8 | 0 | 8 |
| Majorana (Sigma/H) kinetic | 0 | 1 (2 off-diag) | 0 | 1 (2 off-diag) |
| bidoublet kinetic | 4 | 4 | 4 | 4 |
| Higgs quartic | 4 | 4 | 4 | 4 |
| portal, up-type doublet | 1 | 3 | 1 | 3 |
| portal, down-type doublet | 0 | 0 | 0 | 0 |

**Finding 1.1 (the f0 lock, exact form) [established here, high].** For every gauge-invariant sector weighting (not only gradings,
any real weights), Majorana quartic coefficient = (w_pR + w_aR) (1,-4,4) = (1/8) x su(2)_R kinetic coefficient = Majorana-field
kinetic coefficient. The shape eta/alpha = -4 is weight-independent; only the overall sign can change, and it changes exactly when
SU(2)_R and the Majorana field become ghosts. So NO one-family eps gives eta > 0 (Li sign) with positive gauge kinetic terms. With
+-1 gradings the only eps with all three gauge kinetic terms positive is eps = 1 (each su(2) weight is a sum of two +-1's).
**M1(b) is locked too:** the up-type portal is (1/8)(k_L + 3 k_R) with k_L, k_R the su(2)_L, su(2)_R kinetic weights, and the
down-type portal is 0 in every sector. Healthy gauge kinetic terms => the doublet coupled to nu_R is heavy. No weighting can make
the up-type doublet light.


Named Krein/graded weights read off the table (one family; weights (pL,pR,aL,aR)):

| eps | Majorana quartic | su(4) | su(2)_L | su(2)_R | Majorana kinetic | verdict |
|---|---|---|---|---|---|---|
| 1 | +2(1,-4,4) | +16 | +16 | +16 | +2 | spectral action (spread preferred) |
| gamma_F = (+,-,-,+) | 0 | 0 | 0 | 0 | 0 | no gauge or Majorana dynamics at all |
| chi_+ = particle/antiparticle (+,+,-,-) | 0 | 0 | 0 | 0 | 0 | same |
| chi_- = (+,-,+,-) (reading A's Krein form) | -2(1,-4,4): Li sign | 0 | +16 | -16 (ghost) | -2 (ghost) | no gluon kinetic term, SU(2)_R and Sigma ghosts |
| -chi_- | +2(1,-4,4) | 0 | -16 | +16 | +2 | SU(2)_L ghost |
So the "Krein-weighted trace" Tr(chi_- F(D^dag D)) does produce the Li sign -- and pays for it with exactly the f0-lock price
(SU(2)_R and the Majorana field become ghosts, colour loses its kinetic term). This is the precise content of the lock.

**Finding 1.2 (family-graded loophole: exists, and fails for boundedness) [established here, high].** With three families,
eps = 1 (x) W_f (W_f any Hermitian family matrix commutes with PS), K = Majorana family Yukawa, Y = Dirac. Computed (p1_family):
Majorana quartic = 2 tr(W_f (K K^dag)^2) (1,-4,4) (eta/alpha = -4.0000 in every case), gauge kinetic = 16 tr W_f (all three
factors equal), Majorana kinetic = 2 tr(W_f K K^dag), bidoublet kinetic and Higgs quartic = 16 sum eps y^4-type. So the loophole is
real: W_f = diag(+,+,-), K = diag(1,1,1.3): gauge +16, Majorana kinetic +0.62, Majorana quartic alpha = -1.71 (Li sign), and with the
top Yukawa in an eps=+1 family the bidoublet kinetic (+23.7) and Higgs quartic (+25.4) stay positive. Window (r1=r2=1):
2^(1/4) = 1.189 < r3 < sqrt 2 = 1.414; a hierarchical Majorana spectrum (0.01, 0.1, 1) gives a Majorana GHOST (kinetic -1.98); the
top in the eps=-1 family gives a Higgs ghost (-12.2) and a negative Higgs quartic. But:
- the shape is unchanged (single trace), so the Li sign comes with a NEGATIVE quartic and no positive double trace: the a4 potential
  is unbounded below along the rank-one ray. Li's regime needs BOTH signs; a weighted single trace supplies only one.
- the exact (untruncated) flat functional (p1_family, heat-kernel and smooth-step cutoffs) is MONOTONE DECREASING along both the
  rank-one and the maximally spread rays: no finite vacuum at all, and at large field the spread ray ends lower (V -> 0) than the
  rank-one ray (V -> 1.5, three zero eigenvalues). The truncated Li sign is an a4 artefact of the E1 type.
- physical meaning: eps_f = -1 means the bosonic functional counts that family's induced contribution with bosonic statistics. The
  fermions themselves are unchanged (no Hilbert-space ghost), but S is no longer the fermion-induced action, the family basis and
  one sign per family are inputs, and the window is a tuning (r3/r in [1.19, 1.41], heaviest Majorana eigenvector misaligned with
  the top). More inputs than the sec9 EFT's single kappa. Verdict: DEAD as an M1(a) supplier.

## Item 2. Supertrace / bosonic finite sectors

**Finding 2.1 (bosons break the f0 lock legitimately) [established, high; standard QFT reproduced].** S-a (p1_bosonic): gauge part
of a4 per |F|^2 is +2/3 for a Dirac operator (4 spinor components, the sigma.F term in E) and -1/12 for a complex-scalar Laplacian.
With induced-action statistics weights (fermion +1/2 a4(D^2), complex boson -a4(P_B)) both give POSITIVE Yang-Mills terms
(+1/3 and +1/12, ratio 4 = b_Dirac/b_scalar), while the potential terms have OPPOSITE signs (fermion +tr D_F^4, boson -(1/2) tr M_B^4:
the Coleman-Weinberg supertrace). So a scalar sector entering with bosonic weight lowers the quartic without touching the gauge
kinetic sign. (Vectors are different: gauge-field loops antiscreen, so including the vector modes with a common f0 would push the
gauge kinetic coefficient negative -- standard asymptotic freedom, not re-derived here.)

**Finding 2.2 (but every Laplace-type bosonic sector is again a single trace) [established here, high].** Gilkey's a4 of any
Laplace-type P_B is tr_B(E_B^2)/2: single trace over the bosonic finite space. If the bosons carry the fermions' representation
with mass operator built from D_F (the SUSY-type choice, e.g. scalar partners of the right-handed multiplet as in supersymmetric
almost-commutative geometries), the Majorana quartic is (c_F - c_B) tr(H^dag H)^2: eta/alpha = -4, sign = fermion excess minus
boson excess. Exact SUSY content gives c_F = c_B (Str M^4 = 0 on this sector): the spectral quartic cancels, and the potential is the
tree F- and D-terms. A boson excess gives the Li sign with a negative quartic and no double trace: the same boundedness failure as
1.2. There is no consistent Z2-graded finite space that gives Li's regime (negative single trace AND positive double trace) at a4.

**Finding 2.3 (shapes of the genuinely non-single-trace bosonic invariants) [established here, high].** On the composite cone
(p1_bosonic, orthonormal generators; Casimir checks: (10,1,3) 4.5 + 2.0, (6,1,1) 2.5 + 0; ||P_6 H||^2 = d exactly):
- vector mass matrix, quadratic: tr M_V^2 = 13 z^2 - 8 d. With the bosonic sign (+Lambda^2 Str M^2) the spread (d > 0) is LOWER:
  the vector-loop quadratic term favours the charge-breaking sextet, as A2 F7 guessed.
- vector quartic: tr M_V^4 = (33, -88, 64), eta/alpha = -2.67. With the bosonic sign (-tr M_V^4 log) this contributes +88 to eta
  and -33 to alpha: the only Li-directed piece found, but it is the one-loop gauge contribution already inside Stages D-F (loop
  size, no crossing), and it cannot be promoted to a tree term without also taking the vector a4 into the gauge kinetic term
  (antiscreening -> the lock again).
- SUSY D-term (H alone): sum_a D_a^2 = (2.5, -8, 0), eta/alpha = -3.2: a positive quartic that prefers spread (wrong sign). With the
  conjugate partner Hbar, D-flat directions exist and the shape is decided by F-terms / soft terms (inputs).
Verdict item 2: the supertrace is the principled way to break the f0 lock, but inside the Laplace-type heat-kernel framework it
still produces only single traces over each finite sector, so it can flip the single-trace sign but never supply the positive
double trace. Supersymmetric completion removes the spectral quartic and hands the problem to F/D-terms (SUSY left-right
literature: to be checked, item 4). DEAD as a principle for M1(a) at a4; OPEN only as "SUSY Pati-Salam", which is a different
theory with new multiplets and SUSY breaking as inputs.

(Items 3, 4 and the verdict follow.)

**Finding 2.4 (the SUSY completion reproduces the wall; literature) [E: reference seen].** Kuchimanchi-Mohapatra, "No parity
violation without R-parity violation", PRD 48 (1993) 4352, hep-ph/9306290 (ar5iv text seen): in the minimal SUSY left-right model
with triplets, the tree-level global minimum either preserves parity or violates electric charge unless R-parity is broken (sneutrino
vev); "it is the D-term whose value is lower for the Q_em violating configuration while all other terms have the same value". This
is the same sign as my D-term shape (eta/alpha = -3.2, spread preferred). Aulakh-Benakli-Senjanovic, PRL 79 (1997) 2188
(hep-ph/9703434, abstract seen) repair it with an extended field content and an intermediate B-L scale. So "add the bosonic
partners" does not supply the Li sign either; the SUSY literature needs extra multiplets or R-parity breaking.

**Finding 2.5 (a two-sector supertrace can bound a Li-sign quartic, in a tuned window) [established arithmetic, speculation as
physics].** Combining a boson-weighted single trace -(1,-4,4) with a FERMION-weighted adjoint-type invariant of the vector-mass
shape +t(33,-88,64) (e.g. fermions in two-index / adjoint-type representations whose mass matrix is linear in H, gaugino-like),
the cone quartic is bounded, positive and has its fixed-norm global minimum at rank one iff 1/33 < t < 1/24
(`p1_twosector_window.py`: window [0.03030, 0.04167]). This is the only Li-regime quartic I could build from heat-kernel traces,
and it needs two new sectors, one of them bosonic partners of the right-handed multiplet, and a ratio tuned to about 30%. It is
model building, not a principle, and costs more inputs than the sec9 kappa. Verdict: DEAD as a principle.

## Item 4. Literature-level checks (Boyle-Farnsworth, Dabrowski-Sitarz, grand symmetry)

- **Boyle-Farnsworth, arXiv:1910.11888, New J. Phys. 22 (2020) 073023** (PDF pp. 1, 12-13 seen). Jordan-algebra "geometry": the SM
  algebra comes out with three nu_R, a complex scalar phi and a Higgsed U(1)_{B-L}; the PS extension is A_F = J_2^L(C) + J_2^R(C) +
  J_4(C) (their eq. 16). The paper constructs NO bosonic action and no scalar potential; its Discussion says much work remains on
  the physics side and notes that for PS Aut(A) contains several copies of Diff(M). So there is no functional whose potential could
  differ from the single trace. Not a supplier (nothing to test). [E] *31 Oct (Test JOR, `../../untested_corners_2026-10-31/NOTE.md` §5, refereed): under the natural completion the Jordan action is in thm:lock's class (minimum S8, η = 0), and the Jordan analogue of the maximal-commutant datum prefers S8 (17) to D5 (16): NOT-DEFINED as Boyle–Farnsworth stand, CLOSED (tested) under the completion.*
- **Dabrowski-Sitarz, arXiv:1806.07282, JHEP 2019:68** (abstract seen). The Hodge-duality condition is a constraint on D_F's fermionic
  data: the abstract states that neutrino and quark mass-mixing and fermion mass differences are necessary for it. That is M4
  (flavour) material, not a bosonic sign principle. The body was not read, so whether it constrains the Majorana block is UNVERIFIED.
  Not an M1 supplier. [E for the abstract; I for the classification]
- **Grand symmetry, Devastato-Lizzi-Martinetti, arXiv:1304.0415, JHEP 01 (2014) 042** (PDF p. 2 seen): sigma is obtained "by
  fluctuating the Majorana mass term", and "the first order condition imposed by the free Dirac operator reduces the grand algebra to
  the one of the standard model". So the PS-like -> SM reduction is IMPOSED by a condition, not obtained as a minimum.
  **Devastato-Martinetti, arXiv:1411.1320** (abstract seen) twist the first-order condition so that the breaking becomes "a dynamical
  process induced by the spectral action". But the direction of the Majorana term (nu_R only) is an input of D_R, and sigma is a
  singlet along it. So the rank-one versus spread question never arises there: the SM direction is built into D_R. [E for the
  quotes] My inference [I, med-high]: their action is a twisted Tr f(D_A^2)-type trace. The corpus's own Stage G4 theorem (a4 of
  any Laplace-type D^dag D is a single trace; `SR\RESULTS_2026-09-22_krein_sector.md` G4) and the 21 Sep twisted-extension stage then
  predict eta/alpha = -4 for the composite if its full Majorana image were made dynamical. The grand-symmetry twist is not a
  supplier of M1(a). *31 Oct (Test TWR, `../../untested_corners_2026-10-31/NOTE.md` §4, refereed; this answers the first half of VACUUM_PRIORITIES_2026-09-21.md l.153, which stays unchanged, while its grand-representation half stays with ASA L6's inference): the relaxed-first-order grading twist was computed; from the D5 seed its fluctuations reach the composite cone, where the twisted action still prefers the spread, and the ρ-adjoint action is not defined.*

## Item 3. Connes-Lott-Elsner (CLE) with a dynamical Majorana line

Script `stage2\cle\cle_bb.py` (output `cle_bb_output.txt`, numbers `cle_bb_numbers.json`). It uses scratch copies of
`SR\scripts\fst_check*.py`; the copy of fst_check3 has its heavy second-order span and its prints removed, and none of these
affect the definitions used. Helpers are copied from `SR\scripts\cle_action.py`. One change: `null_space` avoids the 30720^2 left
SVD factor that took 7.4 GB in the original. The results are identical by construction.

**Consistency check.** The run reproduces the corpus E4 exactly. dim pi(Omega^1) = 48; the reading-A field space has 24
directions (8 bidoublet + 16 Sigma), with kinetic metric +4 on the bidoublet and -4 on Sigma
(`SR\RESULTS_2026-09-17_connes_lott_elsner.md` E1, E4).

**Finding 3.1 (what Besnard-Brouder actually use) [E: arXiv:2010.04960v3 HTML via fetch summary, eqs. 17, 24, 34, 70, 74].**
- Their finite fundamental symmetry is eta_F = chi_F = diag(1,-1,-1,1), i.e. gamma_F.
- The product Krein form is (phi1 (x) phi2, psi1 (x) psi2) = (phi1,psi1)_1 (phi2, beta psi2)_2, with beta = chi_2 when the first
  factor is odd and the second even. So the effective finite trace form is beta_eff = chi_F eta_F = 1: the finite factor is
  positive definite.
- The singlet sigma(z) = [[0, z* M^dag],[z M, 0]] has kinetic term +8B|D z|^2, and the Higgs has +16A|D H|^2. No ghosts.
- The action is the Lorentzian CLE action, with potentials -8V_0(|H|^2-1)^2 - 8W_0(|z|^2-1)^2 - 16K(...)(...). The minima are at
  the input |H| = |z| = 1.

The same composition rule applied to reading A's eta_F = chi_- gives beta_eff = gamma_F chi_- = chi_+. That is the corpus's
beta_tot = beta_M (x) chi_+, so the corpus and BB differ ONLY in eta_F. Some sign conventions are not visible in the fetch
summary: chi_M^x, the form of the product Dirac operator, and BB's D_F adjointness. Those are UNVERIFIED.

**Finding 3.2 (the kinetic sign table, computed) [established here, high].** On the reading-A CLE field space:

| effective finite trace form beta_eff (eta_F) | bidoublet (8) | Sigma (16) |
|---|---|---|
| chi_+ (reading A, eta_F = chi_-) | +8 (all +4) | -16 (all -4): Sigma ghost |
| 1 (Besnard-Brouder, eta_F = chi_F = gamma_F) | +8 | +16: no ghost |
| chi_- (eta_F = chi_+) | -8: Higgs ghost | +16 |
| gamma_F (eta_F = 1) | -8 | -16 |

The mechanism is one line: <E,E>_beta = +||E||^2 if E commutes with beta_eff and -||E||^2 if it anticommutes. Sigma (16 <-> 16bar,
colour 4bar <-> 4) anticommutes with chi_+ and commutes with chi_-. The bidoublet does the opposite. Both anticommute with gamma_F.
So YES: the ghost depends on the Krein convention. It is exactly the join's kinetic-sign complementarity (JN1(b),
`SR\RESULTS_2026-09-18_join.md` l.9), and it is not a computational slip.

**Finding 3.3 (but BB's structure is not available to reading A's D_F) [established here, high].** A1 of cle_bb.py: the reading-A
finite operator D_L has an anti-Hermitian Dirac block and a Hermitian Majorana block, and is J_+-real. Among
eta in {1, gamma_F, chi_+, chi_-}, only eta_F = chi_- makes it Krein-self-adjoint (eta D^dag eta = D). chi_+ gives -D; 1 and gamma_F
give neither. A uniform-type D_F, as eta_F = gamma_F would need, is impossible with a Majorana mass in reading A. The J-real
anti-Hermitian colour-odd operators form a 112-dimensional space, and it is exactly the ANTISYMMETRIC Lambda^2 part (2 x 28 complex).
An antisymmetric block drops out of psi^T M psi, so no Majorana mass survives. The Hermitian ones (144 = 2 x 36 complex) are the
Sym^2 Majorana blocks.

So "remove the ghost" = give up reading A's finite Wick rotation D_L = chi_- D_E, i.e. `SR\RESULTS_2026-09-18_finite_wick_rotation.md`.
Then work with the Euclidean-type finite D_E (Hermitian, J-real; A1 check: D_E = chi_- D_L is Hermitian, odd and J-real) under
BB's Lorentzian product conventions. That is a READING DECISION, not a free convention: it trades the observer-fixed Wick rotation
(a claimed result) for a healthy Majorana sector.

**Finding 3.4 (DECISIVE: CLE with a healthy, dynamical Majorana line does NOT select the SM orbit) [established here, high].**
Script `stage2\cle\cle_bb3.py`, output `stage2\cle\cle_bb3_output.txt`. Setting:
- the corpus's NEUTRAL input: the Dirac block comes from the Q_em-neutral colour-singlet bidoublet, same construction as
  cle_action.py (my basis draw gives m_d/m_u = 3.75);
- rotated to the Euclidean finite D_E = chi_- D_L. CHECK: D_E is Hermitian, odd and J-real;
- BB-type positive trace form, Hermitian first-order field space, Majorana line unfrozen.

Checks:
- CHECK: the polynomial V equals the direct norm (1.7106787534e+02 both); the analytic gradient has relative error 1e-9.
- INDEPENDENT CHECK: with the Dirac block only, the Euclidean CL spectrum is one massive mode at sqrt2 x 0.25 = 0.354 plus 7
  massless modes. That is the corpus E5 "no Majorana line" row (1.41 in units of 0.25; 7 massless).

Input: the Majorana-R block has a single singular value 1.0 (rank one, the nu_R line) and no Delta_L part. The stabiliser in
u(A_F) has dimension 10 of 22 (SU(3) x U(1)_em plus a trivially acting U(1)).

Results:
- Kinetic metric +4 on all 24 directions (8 bidoublet + 16 Sigma): no ghost.
- Hessian at rho = 0: 19 zero modes and 5 massive. All massive modes are at the Dirac scale (0.377, 0.993, 0.993, 1.575, ... in
  units of 0.25). The gauge-orbit tangent inside the field space has rank 12, so 7 physical directions are flat at quadratic order.
  The Sigma (Majorana-induced) directions get NO quadratic mass: their d rho lies in the junk, as corpus E5 found for the
  colour-odd parts.
- Global minimisation, 24 random starts: 24/24 end at V = 0 (|V| < 1e-13), and NONE is gauge-equivalent to the input. The
  orbit-invariant spectrum of D^2 differs every time. Every zero has:
  - stabiliser dimension 5 instead of 10;
  - |[Q_em, D]|/|D| between 0.24 and 0.59, i.e. ELECTRIC CHARGE BROKEN;
  - a RANK-TWO Majorana-R block (singular values e.g. (0.943, 0.332), (0.861, 0.509), (0.999, 0.048));
  - a deformed Dirac block.
- An earlier run with a non-neutral random bidoublet input (`cle_bb_output_run1.txt`) gives the same picture: 22 Hessian zero modes
  and zeros off the orbit.

So the Connes-Lott potential is exactly degenerate (V = 0) between the SM-preserving input and a continuous family of
charge-breaking, rank-two ("spread") configurations. Tree-level CLE therefore supplies neither M1(a) nor M1(b) on the PS triple. The
selection would be left to loops, and their single-trace fermion part prefers spread (item 1). In Besnard-Brouder's SM + B-L case
the Majorana field space is one complex singlet z, so this degeneracy cannot arise there. It is the PS field space (16 Sigma
directions) that opens it.

Diagnostic caveats:
- The "physical flat 2" line in the output is a script bug: a QR of the rank-deficient gauge matrix returns 22, not 12, columns.
  The correct count is 19 - 12 = 7, from the two ranks printed. The zero-set classification does not use that line.
- The lines "Lorentzian D_L's Dirac block with Euclidean projection" and "full D_L (corpus E5 setting)" are NOT reproductions of
  corpus E5: they force a Hermitian field space on an anti-Hermitian operator. Ignore them. The valid E5 cross-check is the
  Dirac-only line above.

Verdict item 3:
- The Sigma ghost IS convention-dependent (3.2). But the healthy convention is unavailable to reading A's D_L (3.3), so removing
  the ghost is a reading decision that drops the finite Wick rotation.
- Even with the ghost removed, the CLE potential on the PS first-order field space has charge-breaking rank-two zeros degenerate
  with the SM vacuum (3.4).
- CLE is DEAD as an M1 supplier on the PS triple (high confidence for the tree-level degeneracy).
- Separately, Connes-Lott parameter relations are known not to survive quantum corrections: Alvarez, Gracia-Bondia, Martin,
  PLB 306 (1993) 55 (bibliographic record seen via search, paper not read).

## 3. Verdict: does ANY principled NCG-side functional supply M1(a) or M1(b)?

**No.** Of what was tested here, nothing does; the same statement covers the literature items checked. The obstruction is now
sharper than "single trace":

1. Any heat-kernel functional (graded, weighted, Krein, family-graded, twisted, super) is at a4 a SIGNED SUM of single traces
   tr_{H_s}(E_s^2) over its sectors (1.1, 2.2, corpus G4).
2. For the composite cone every fermion-representation single trace has the fixed shape (1,-4,4). A sign flip therefore gives the
   Li direction only together with a negative quartic: eta > 0 <=> alpha < 0, for ANY single trace.
3. For one family the flip is exactly locked to SU(2)_R and Sigma ghosts (1.1). With families it is possible but unbounded
   (1.2), and the exact functional runs away.
4. Bosonic (supertrace) sectors flip the sign legitimately, keeping the gauge kinetic terms positive (2.1). But they again give
   single traces. SUSY cancels the quartic, and its D-term prefers spread: Kuchimanchi-Mohapatra's wall (2.3, 2.4).
5. Li's regime also needs a POSITIVE DOUBLE TRACE. No sector with Yukawa-type (linear) couplings supplies one, except
   adjoint-type fermions, and those work only in a tuned two-sector window (2.5).
6. CLE sidesteps signs by putting the vacuum at the input D_F. On the PS triple, however, it is degenerate with charge-breaking
   rank-two zeros (3.4), and in reading A its Majorana line is a ghost (3.2, 3.3).
7. M1(b): the portal lock (1.1) holds for every weighting. CLE removes the portal (both doublets stay at the Dirac scale, as in
   corpus E6) but brings charge-breaking degeneracy.

What this means for the programme [I]:
- The sec9 EFT's kappa(t^2 - q), eta||S||^2 and rho-terms remain declared inputs; the NCG side offers no principle for these three
  signs.
- The one NCG-side decision these results force is the reading: keep reading A, so the finite Wick rotation stays and the Majorana
  line is frozen or a ghost; or adopt BB's eta_F = gamma_F, so the Majorana line is healthy but CLE is degenerate.
- Neither choice supplies M1.
- If a bosonic principle exists, it lies outside the heat-kernel / curvature-norm class: a genuinely multi-trace (two-body)
  functional, or non-perturbative dynamics. None was found in the NCG literature checked.

## 4. Asked to check and could not / caveats
- Supersymmetric almost-commutative geometries (Beenakker-van den Broek-van Suijlekom): not fetched this session. The statement
  that sfermions carry the fermions' representation with D_F-built masses is my standard-knowledge reading, UNVERIFIED here. The
  supertrace analysis (2.1-2.3) does not depend on it.
- Besnard-Brouder: I relied on a fetch summary of the v3 HTML (eqs. 17, 24, 34, 70, 74). The sign of chi_M^x, BB's D_F adjointness
  and their product Dirac operator were not inspected directly. Finding 3.3 is computed on the corpus's own operators and does not
  depend on BB's internal conventions.
- The vector-antiscreening statement in 2.1 is standard QFT (asymptotic freedom), not re-derived here.
- The Dabrowski-Sitarz body was not read (abstract only).
- The Devastato-Martinetti sigma potential (arXiv:1411.1320) was not read beyond the abstract. The eta/alpha = -4 statement for it
  is my inference from the corpus G4 theorem.
- The CLE test used one family, as in the corpus. Three families were not run. The CLE field space is first order only, so it does
  not reach the full composite cone.

Files: `stage2\p1_graded.py`, `p1_family.py`, `p1_bosonic.py`, `p1_twosector_window.py` (each with `_output.txt`);
`stage2\cle\cle_bb.py` (Part A table; `cle_bb_output_run1.txt`), `stage2\cle\cle_bb3.py` (neutral input, decisive;
`cle_bb3_output.txt`, `cle_bb_numbers.json`); scratch copies `stage2\cle\fst_check*.py`.

