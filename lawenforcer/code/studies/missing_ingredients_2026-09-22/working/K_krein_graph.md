# K -- Krein / one-datum lens (BRIEF3 Q1, and the Krein part of Q2), 2026-09-23

STATUS: FINAL. Scripts and outputs in `scratchpad\missing\stage3\`:
`k_common.py` (P1's definitions copied, no prints; adds J, gamma_F, chi_+, chi_-, D_L = chi_- D_E),
`k1_flip_table.py` (+`_output.txt`), `k2_classical.py` (+`_output.txt`), `k3_graph_checks.py` (+`_output.txt`).
Nothing was written to the repository. Interpreter: Codex Python 3.12 with `SR\scripts\_deps`.
Labels: [E] established in the corpus or a verified reference; [C] computed here (script named); [I] inference; [S] speculation.
SR = `ROOT\spectral_route_2026-09`.

## 0. Reproductions done before trusting anything new [C, `k1_flip_table_output.txt` part A, `k3_graph_checks_output.txt`]
- P1's sector table, exactly: Majorana cone shape (1,-4,4) in pR and aR only, (0,0,0) in pL and aL; gauge kinetic (su4, su2L, su2R) =
  (4,8,0) per L sector and (4,0,8) per R sector; Sigma kinetic 1 per R sector; bidoublet kinetic 4 per sector; up portal (1,3,1,3),
  down 0. eps = 1 gives (2,-8,8), i.e. eta/alpha = -4.
- The corpus CLE sign pattern (`SR\RESULTS_2026-09-17_connes_lott_elsner.md` E3, E4): with the bilinear form beta = chi_+, all
  gauge kinetic terms are equal and positive (16,16,16), the bidoublet is healthy (+16) and Sigma is a ghost (-2 diagonal, -4
  off-diagonal).
- Structure checks, all True:
  - D_E is Hermitian, odd and J-real;
  - D_L = chi_- D_E is Krein-self-adjoint for chi_- and NOT for chi_+ (P1 3.3);
  - D_L has an anti-Hermitian Dirac block and a Hermitian Majorana block;
  - beta_eff = gamma_F chi_- = chi_+;
  - J chi_- J^-1 = chi_- and J chi_+ J^-1 = -chi_+;
  - majorant identity: D_L^dag D_L = D_E^2.
- Casimirs from explicit representations: C(4) = 15/8, C(6) = 5/2, C(10) = 9/2, C(15) = 4, C_SU2(2) = 3/4, C_SU2(3) = 2. These
  reproduce the referee's (10,1,3) = 4.5 + 2 and (6,1,1) = 2.5. P1's family window 2^(1/4) < r3/r < sqrt 2 is also reproduced.

## 1. Headline

1. **Reading A's Krein form IS the "one R-sector sign", and it is the observer's datum.**
   - chi_- = Gamma_6 Gamma_7 Gamma_8 Gamma_9 is the Pin lift of R_n [E, finite_wick_rotation W1].
   - On H_F it is (+,-,+,-) on (pL,pR,aL,aR), i.e. SU(2)_L-positive and SU(2)_R-negative [C].
   - So observer, Wick rotation, finite Krein form and the R-chirality sign are one node of the input graph [E + C].
   - The node enters a bosonic functional in exactly three ways, and they flip different things [C, k1]:
     - **LIN** (linear weight Tr(eps F), eps = (1,s,1,s)): every coefficient is one of four linear forms in the single ratio
       s = w_R/w_L. M1(a) (Li sign) needs s < 0. M1(b) (up doublet lighter) needs s < -1/3. So M1(a) and M1(b) ARE one datum. The
       Higgs bidoublet, gluons, Higgs quartic and induced Newton constant all go as (1+s) and stay healthy for s > -1.
     - **Krein square** (the formal Lorentzian spectral action Tr F(D_L^2), with CLE kinetic signs): only M1(b) flips (portal
       -8, bidoublet a2 sign reversed), plus k_d = 0. M1(a) does NOT flip: the Majorana shape stays (2,-8,8). Under reading A's
       actual Krein structure, M1(a) and M1(b) are separable.
     - **Induced** (Feynman-i-epsilon / Wick-rotated fermion determinant): nothing flips, because D_L^dag D_L = D_E^2.
2. **NEW LOCK (Higgs-mechanism lock) [C, k1 + k2(b) + k3].** The mass term of the PS -> SM vectors is the Sigma kinetic form
   evaluated on gauge directions. Therefore every structure that gives Sigma a negative kinetic term makes the 9 Majorana-scale
   vectors (6 leptoquark, W_R^+-, Z') tachyonic or ghosts, **even with a fundamental Yang-Mills term**:
   - LIN at s = -1/2: 7 tachyonic vectors with positive kinetic term, and W_R^+- are ghosts. Adding a fundamental YM term makes
     all 9 tachyonic.
   - Reading A's CLE form: all 9 tachyonic, M^2 = -1/4 (x8) and -5/4.
   This holds with the Majorana line frozen too, as long as PS is gauged, because [A_mu, D_M] carries the Krein-negative norm.
   A Sigma with zero total kinetic term (a multiplier) leaves the 9 vectors massless.
   So the Li sign cannot come from any Krein/sector sign unless the Sigma kinetic term is supplied independently, and then the
   sign is an ordinary declared EFT coefficient (sec9 / Q9).
3. **Classical reading of the "other side" [C, k2(a)].** On the composite cone, eig(G^-1 Hess V_+) is:
   - at the rank-one nu_R ring: +4 (radial) and -2 (x6, shape), with 9 Goldstones;
   - at the maximally spread point: +4 (x4), with 12 Goldstones.
   What each Krein assignment does to these points:
   - A whole-sector Krein flip (kinetic and potential together) leaves every frequency unchanged. Rank one stays a saddle with 6
     imaginary frequencies, and spread stays the stable point: the flip is classically invisible.
   - A kinetic-only flip (the CLE pattern) makes the rank-one shape stable but the radius imaginary. The only stable point is
     Sigma = 0, where PS is unbroken.
   - A potential-only flip (majorant kinetic, Krein-signed potential) is unbounded along rank one. Because the a2 term flips as
     well, the tree Majorana mass^2 becomes positive (no breaking) even after a double trace is added.
   No Krein assignment makes the SM stratum a stable vacuum.
4. **K2(b): the Krein-negative sector of reading A is the J-image, not new physics [E + I].**
   - beta_eff = chi_+ is the particle/antiparticle grading.
   - For fermions the Gupta-Bleuler-type constraint already exists: Psi = (1+J)Psi_p. The antiparticle half doubles the
     particle Lagrangian, and the physical kinetic metric is definite [E, `SR\RESULTS_2026-09-17_fermionic_action.md` F3].
   - For Sigma no such constraint is possible. Its 9 negative Goldstone directions are eaten, and their norm becomes a tachyonic
     vector mass (headline 2). Its 7 physical directions generate no gauge redundancy.
   - GR's escape (V- = multipliers plus a constraint) would need the identified reading, which is excluded.
   - Ghosts that couple even only gravitationally are excluded with a Lorentz-invariant cutoff [E, Cline-Jeon-Moore,
     hep-ph/0311312].
5. **K2(c): with a fundamental YM term plus a Krein-signed finite functional, something unhealthy remains.** The leftovers are
   the Sigma ghost, the tachyonic PS vectors (headline 2), a negative (unbounded) rank-one quartic and a positive Majorana
   mass^2 [C].
   - Lost: g4 = gL = gR and g^2 = pi^2/(2 f0).
   - Survives if the fundamental term is universal: **2/g4^2 = 1/gL^2 + 1/gR^2 at Lambda**, for any sector weights. This follows
     from the exact per-sector identity su(4) = (su(2)_L + su(2)_R)/2 [C].
6. **K2(d): the Feynman-i-epsilon induced action does NOT give "majorant kinetic, Krein potential" [C + I].**
   - The Wick rotation D_E = chi_- D_L is unitary on fluctuations, so every kinetic term is the majorant Tr(dD_L^dag dD_L) =
     Tr(dD_E^2) > 0.
   - The potential is Tr F(D_L^dag D_L) = Tr F(D_E^2), i.e. the lock.
   - The Krein form weights the potential only in the formal Krein square Tr F(D_L^2). That functional also weights the kinetic
     terms (the CLE ghost), and it is the determinant of the unprojected doubled operator. Its poles are p^2 = -eig(D_L)^2:
     - tachyonic Majorana poles;
     - a Krein collision (exceptional point) at M_R = 2 m_D in the nu block, with a complex pair below it;
     - by contrast, the physical spectrum sing(D_L) = |eig D_E| is smooth.
   - The mixed structure that M1 needs is exactly what sec9/Q9 declare. No reading of the datum produces it.
7. **K3, the dependency graph (section 3).** What the connected-inputs hypothesis finds:
   - Shared origins that are real: observer = Wick = Krein form = R-chirality [E]; M1(a) and M1(b) = one ratio s [C]; M1(b) and
     k_d = 0 [C]; m_R/Lambda, v and Newton's constant share f2 Lambda^2 [E, CCM eqs. 3.46, 3.50].
   - Anti-correlated, i.e. NOT one datum: the (15,2,2)-over-(1,2,2) sign and the sextet-orientation sign. They require opposite
     Casimir orderings (5.5 > 1.5 heavier, but 2.5 > 6.5 heavier), so every Casimir-monotone mechanism gets exactly one of them
     right [C].
   - One conditional theorem: in a family-graded trace, Li sign plus healthy Sigma kinetic term plus healthy PS vectors requires
     at least two positive families and one negative, so N >= 3 with minimal signature (2,1), for ANY Majorana matrix [C].
     Physically this is speculation: it needs a declared double trace, and one family counted with bosonic weight.
8. **Verdict on the author's hypothesis.** Connections exist, and the strongest is real: one observer datum fixes the Krein
   form, the Wick rotation and the R-chirality sign, and as a linear weight that sign flips both M1 signs at once.
   - But it survives only as bookkeeping. Every way of letting that datum act on the bosonic sector makes the Majorana-scale
     vectors tachyonic (or leaves them massless). The physical way (the Wick rotation) cancels it identically.
   - The "other side of the wall" in the Krein sense is the J-image of the physical side. The wall's sign is set on the physical
     side.
   - Net input count after this stage, as it stands:
     - one Majorana-shape sign;
     - one doublet sign, carrying k_d = 0;
     - explicit PQ breaking for m_b;
     - two anti-correlated colour-partner signs on large arenas;
     - the f2 Lambda^2 tunings (m_R, v);
     - N_gen;
     - the Yukawas.
     No input was eliminated. Two pairs were merged: (observer, Wick, Krein) and (M1b, k_d = 0).

## 2. Findings

### K1. What one R-sector sign flips (complete list) [C, `k1_flip_table.py`, output part B/C]

In the LIN structure, every coefficient is one of four linear forms in the sector weights (w_pL = w_aL = w_L, w_pR = w_aR = w_R,
as J forces). Set w_L = 1 and s = w_R. Units are A = B = 1: V = -A Tr(eps D^2) + B Tr(eps D^4).

| quantity | linear form | spectral (s = 1) | healthy / wanted iff |
|---|---|---|---|
| Majorana a2 (coefficient of z^2 in Tr eps D^2) | 2s | +2 (tachyonic mass, breaks PS) | s > 0 for tree breaking |
| Majorana a4 cone shape (alpha,eta,kappa) | 2s(1,-4,4) | spread preferred | Li sign iff s < 0 (and then alpha < 0: unbounded) |
| SU(2)_R kinetic | 16s | 16 | s > 0 |
| Sigma (Majorana) kinetic | 2s (diag), 4s (off-diag) | 2 | s > 0 |
| SU(2)_L kinetic | 16 | 16 | always |
| SU(4) kinetic | 8(1+s) = (L + R)/2 exactly | 16 | s > -1 |
| bidoublet (Higgs) kinetic | 8(1+s) | 16 | s > -1 |
| Higgs quartic / bidoublet a2 | 8(1+s) | 16 | s > -1 |
| induced Newton constant (prop. Tr eps, CCM 3.46) | 16(1+s) | 32 | s > -1 |
| up-doublet portal at nu_R | 2(1+3s) | 8 (up heavy) | M1(b) (up lighter) iff s < -1/3 |
| down-doublet portal | 0 | 0 | never |
| tree m_u^2, m_d^2 at the Majorana stationary point | -(7+5s), -8(1+s) | -12, -16 | up more tachyonic iff s < -1/3 |
| PS -> SM vector M^2 (9 modes) | sign(s) x Sigma form / vector form | all > 0 | s > 0 |

Consequences:
- **One datum.** M1(a) and M1(b) flip together for s in (-1, -1/3), with the Higgs bidoublet, gluons, SU(2)_L and gravity healthy.
  The price in that window:
  - SU(2)_R and Sigma are ghosts;
  - the tree Majorana mass^2 becomes positive, so PS is unbroken at tree level;
  - the Li-shaped quartic is negative;
  - the PS -> SM vectors are tachyonic.
- At the literal eta_F = chi_- insertion (s = -1, P1's Tr(chi_- F)), the Higgs kinetic term, the gluon kinetic term, the Higgs
  quartic and the induced Newton constant all vanish.

Reading A's actual Krein structure. The kinetic form is the bilinear <A,B> = Re Tr(chi_+ A^dag chi_+ B), which reproduces CLE E3/E4.
The potential is the Krein square Tr D_L^{2k}. The identities are:
- Tr D_L^2 = Tr D_M^2 - Tr D_D^2;
- Tr D_L^4 = Tr D_M^4 + Tr D_D^4 - 4 Tr(D_M^2 D_D^2);
- the extra term 2 Tr(D_M D_D D_M D_D) vanishes because the Majorana block lives only on R slots (checked to 1e-10).

Resulting coefficients:
- Majorana shape: (2,-8,8) (unflipped). Majorana a2: +2.
- Bidoublet a2 in Tr D_L^2: -16. In V = -A Tr D_L^2 + ... that is a POSITIVE bidoublet mass^2.
- Higgs quartic: +16. Up portal: -8. Down portal: 0.
- Gauge kinetic: +16 for all three factors. Bidoublet kinetic: +16. Sigma kinetic: -2.
- Vector M^2 at the nu_R vacuum: all 9 negative.

So under reading A's own Krein structure:
- the portal flips (M1(b));
- the down doublet becomes non-tachyonic and heavier: m_u^2 = +12 against m_d^2 = +16, so after the tuning that is needed anyway
  (v << Lambda), k_d = 0;
- the Majorana shape does not flip (M1(a) no).
The two M1 signs are therefore NOT one datum here. They are one datum only under the linear weight.

Physical (induced) structure: identical to eps = 1 in every entry (identity D_L^dag D_L = D_E^2; the kinetic terms are Tr(dD_L^dag
dD_L) = Tr(dD_E^2)). Nothing flips.

Answer to K1:
- Under ONE R-sector datum, M1(a) and M1(b) flip together exactly when the datum is used as a linear weight with s in (-1,-1/3),
  and the Higgs bidoublet stays healthy there.
- Under reading A's actual (bilinear) Krein form only M1(b) flips, and the Higgs stays healthy.
- Under the physical Wick-rotated action nothing flips.
- In every structure where the Majorana shape flips, Sigma and the PS -> SM vectors are unhealthy.
Confidence: high (exact linear algebra; reproductions above).

### K2(a). Classical stability [C, `k2_classical.py` (a)]
Setting: 16 real cone coordinates, pullback metric G = Tr(dD dD) (rank 16 away from X = 0), V_+ = -Tr D^2 + Tr D^4 (A = B = 1).
Stationary points:
- rank one: V = -1/2, eigenvalues of G^-1 Hess V_+ = (+4, -2 x6), 9 zero modes;
- spread: V = -2, eigenvalues (+4 x4), 12 zero modes.
With L = sK K - sV V_+, omega^2 = (sV/sK) eig. Outcomes:
- sK = sV = -1 (the LIN R-flip; the Majorana sector's kinetic and potential terms are both prop. s): the frequencies are
  unchanged. Rank one has 6 imaginary shape frequencies; spread is stable. The brief's statement "stable at the MAXIMA of its
  Euclidean potential" is true of the Krein-signed potential s V_+, and its maxima are the minima of V_+: the charge-breaking
  spread point. So the flip changes the energy bookkeeping, not the classical vacuum.
- sK = -1, sV = +1 (reading A's CLE pattern on Sigma): rank one has omega^2 = (-4 radial, +2 x6). Spread is all imaginary. The only
  stable point is Sigma = 0 (the maximum of V_+), where PS is unbroken.
- sK = +1, sV = -1 (majorant kinetic, Krein potential): the rank-one shape is stable but the radius is not, because -V_+ is
  unbounded. A declared double trace c (Tr D^2)^2 bounds it. But in LIN the a2 term flips too, so the minimum sits at u = 0 for
  every c tested (0.6, 1, 2): no tree breaking. The rank-one condensate needs the a2 sign kept spectral while the a4 single trace
  flips, i.e. a sign-changing cutoff (f2 > 0, f0 < 0). f0 < 0 is the lock (R1-12), plus the Higgs-mechanism lock.
Verdict: no Krein sign assignment makes the rank-one (SM) stratum a classically stable Majorana vacuum. The "other side" (an overall
Krein sign) is classically the same side. This matches the Gate 761B experience: `ROOT\audits\GATE761B_LEPTON_BOUNDARY_SIGN_
CONVENTION_v2.md` l.24-27 makes "every kinetic-type boundary term ... and the Wentzell coefficient alike" carry the chirality sign.
Applied consistently, the R-chirality sign is a convention that removes spurious zeros [E]. Its L/R pattern (W_R = -1/W_L) is the
chi_- pattern [I, pattern match; different operator]. A consistently applied Krein sign is a convention; only a PARTIAL application
(to the potential alone) has physical effect, and that is a declared term. Confidence: high.

### K2(b). Couplings to healthy sectors; Gupta-Bleuler [C + E + I]
- **Higgs-mechanism lock** [C, k1 part C, k2(b), k3]:
  - M_V^2 = (Sigma kinetic form on [T_a, D_M]) / (vector kinetic form).
  - LIN s = -1/2, no fundamental YM: M^2 = -1.0 and -0.5 (x6) with positive kinetic sign (leptoquarks + Z': tachyons), and +0.25
    (x2) with negative kinetic sign (W_R^+-: ghosts).
  - With a fundamental YM term K0 = 32: all 9 negative, (-0.278, -0.083 x2, -0.056 x6).
  - CLE beta = chi_+: all 9 negative (-0.25 x8, -1.25), while W/Z from the bidoublet vev stay positive (0.09 x4, 0.18).
  - beta = chi_- (the other bilinear choice): Sigma healthy, vector M^2 positive at the Majorana vev, but the Higgs is a ghost and
    W/Z are tachyonic (-0.09 x4, -0.18).
  - So exactly one of {Majorana-scale vectors, electroweak vectors} is tachyonic for each non-trivial bilinear Krein form. The
    healthy choice is beta_eff = 1 (Besnard-Brouder), which is the induced / majorant one.
- **Gluons** are shared by L and R. Their kinetic term 8(1+s) stays positive for s > -1, but Sigma is colour-charged (10,1,3), so
  the ghost Sigma couples to healthy gluons, to the bidoublet through the portal (1+3s), and to gravity. These are the
  ingredients of the standard vacuum-decay instability. For a Lorentz-invariant cutoff the theory is excluded [E: Cline, Jeon,
  Moore, PRD 70 (2004) 043543, arXiv:hep-ph/0311312, abstract seen: "theories of ghosts with a Lorentz-conserving cutoff are
  completely excluded"].
- **Gupta-Bleuler analogue.**
  - For fermions it exists and is used: the Krein-negative half of reading A (antiparticles, chi_+ = -1) is not independent. On
    Psi = (1+J)Psi_p it doubles the particle Lagrangian (eps kappa = +1), and the physical kinetic metric is definite [E,
    `SR\RESULTS_2026-09-17_fermionic_action.md` F3, l.17, l.54].
  - For the bosonic Sigma a constraint cannot remove the negative sector without removing the Higgs mechanism:
    - the Goldstone part is gauge, but in unitary gauge its norm becomes the vector mass (tachyonic);
    - making Sigma a multiplier (total Z_Sigma = 0) leaves the 9 vectors massless;
    - the 7 physical Sigma modes (1 radial + 6 shape) generate no redundancy.
  - GR removes its V- directions because they are multipliers of first-class constraints (shifts) or constrained (conformal
    mode). The join puts matter's negative (sextet/Sigma) directions on V- [E, `SR\RESULTS_2026-09-18_join.md` JN1(c) l.9,
    l.33]. Borrowing GR's constraint would need PS to act on the metric's own fibre: the identified reading, excluded by the
    charged graviton and centraliser 0 [E, referee R2].
  Confidence: high for the computed signs; med-high for the "no constraint" statement (an argument, not a theorem).

### K2(c). Fundamental Yang-Mills plus a Krein-signed finite functional [C + I]
- The gauge sector is healthy if 1/g_0^2 exceeds the induced negative part: for SU(2)_R, K0 > 16|s| in P1 units. The lock theorem
  R1-12 then no longer forbids anything, because the gauge kinetic term is no longer the induced one.
- Still unhealthy:
  - (i) Sigma kinetic 2s < 0 (ghost);
  - (ii) the PS -> SM vectors are tachyonic (headline 2; the vector mass comes from the Sigma kinetic term, not the YM term);
  - (iii) the Majorana a2 flips (positive mass^2, no tree breaking);
  - (iv) the Li-shaped quartic is negative (unbounded).
- Removing (i) and (ii) needs a fundamental Sigma kinetic term; removing (iii) and (iv) needs a kept a2 sign and a declared double
  trace. The result is the sec9 / Q9 EFT with nothing derived.
- Lost: g4 = gL = gR and g^2 = pi^2/(2 f0).
- Kept if the fundamental term is PS-universal: 2/g4^2 = 1/gL^2 + 1/gR^2 at Lambda, because su(4) weight = (su(2)_L + su(2)_R)/2 in
  every sector (identity checked True). This is one boundary relation instead of two, and in principle testable by running
  measured couplings up. That run was not done here.
Confidence: high (algebra), med (whether a universal fundamental YM term is natural).

### K2(d). The Lorentzian induced action of reading A's Krein-selfadjoint D_L [C + I]
- Derivation for the finite part:
  - The corpus Wick rotation D_E = chi_- D_L is fixed by the observer [E, finite_wick_rotation W2-W4].
  - chi_- is unitary. Therefore:
    - fluctuations obey dD_E = chi_- dD_L, so every scalar kinetic term in the Euclidean heat kernel is Tr(dD_E^2) =
      Tr(dD_L^dag dD_L): the majorant norm, positive;
    - every potential term is Tr F(D_L^dag D_L) = Tr F(D_E^2);
    - the gauge terms are Tr(T^dag T).
  - The table row "IND" equals the spectral row entry by entry [C].
  - So the Feynman-i-epsilon induced action weights kinetic terms AND potential with the majorant. The Krein form enters only as
    the intertwiner, never as a weight.
- The only functional in which the Krein form weights the potential is the formal Lorentzian spectral action of the Krein-sa
  operator, D_tot^2 = p^2 + D_L^2 for constant fields. Its finite part Tr F(D_L^2):
  - flips the Dirac-Majorana portal and the Dirac a2;
  - its a4 kinetic term is -4 eta Tr(dD_L dD_L) = +4 eta <dD,dD>_K, which is exactly the CLE Krein form (Sigma ghost). So the
    Krein form weights the kinetic terms as well;
  - its propagator poles are p^2 = -eig(D_L)^2.
- In the nu block D_E = [[0,m],[m,M]] (`k2_classical.py` (d)):
  - M = 10m: eig D_L = (-0.101, -9.899); doubled poles p^2 = (-0.0102, -97.99), both TACHYONIC. Physical sing^2 = (0.0098, 101.99).
  - M = 2m: exceptional point (double eigenvalue -1).
  - M = m: complex pair (Lee-Wick-type).
  - M = 0: eig = +-i m, p^2 = m^2 (Dirac, fine).
  - So the Krein square is the determinant of the unprojected doubled space. The physical Weyl/J-projected spectrum
    sing(D_L) = |eig D_E| is smooth through M = 2m.
- Answer: NO. Neither the physical nor the formal Lorentzian functional yields "kinetic by majorant, potential by Krein form".
  Confidence: high for the algebra.
- Caveat [I, med-high]: the corpus never computed the Lorentzian mass shell of reading A's physical fermions. The identification
  "physical masses = sing(D_L)" rests on:
  - F3 (definite kinetic metric on Psi_p);
  - the standard fact that a Weyl fermion with definite kinetic term has mass^2 = M^dag M;
  - the Euclidean construction presupposing it.
  If instead the physical mass shell were -eig(D_L^2), reading A's nu_R would be tachyonic, a much bigger problem than the
  Sigma ghost. Cheap check: compute the dispersion relation of the corpus's sesquilinear physical-state action in the nu sector
  (fermionic_action.py setting) for M >> m_D.

### K3. Input dependency graph (edges with evidence)

(i) PQ and m_b under the flips [C, k1 part B, k3 (i)]:
- Spectral / induced: m_u^2 = -12 and m_d^2 = -16, both tachyonic, with down the lighter. The bidoublet quartic is diagonal in
  (k_u, k_d), with cross term and phase dependence exactly 0. So both vevs are nonzero, the relative phase is flat and PQ is
  spontaneously broken, giving a visible axion (as P2 found).
- LIN (1,s,1,s): up is lighter iff s < -1/3, but both stay tachyonic for s > -1, so k_d != 0 and the axion is still present.
  - tan^2 beta = (7+5s)/(8(1+s)).
  - tan beta = 50 needs s = -0.9999, where the Higgs kinetic weight is 8e-4 and the canonical Higgs quartic is enhanced ~1250x:
    non-perturbative.
  - So k_d = 0 is NOT the same datum as the LIN R-flip.
- Krein square (reading A's own structure): m_u^2 = +12 and m_d^2 = +16, both non-tachyonic, with up lighter. Tuning the up doublet
  light (the v-hierarchy tuning) leaves k_d = 0 and PQ unbroken. So M1(b) and k_d = 0 are one datum here, exactly as in Q9 (referee
  R2-Q9.5).
- m_b always needs a separate explicit PQ-breaking term (m_12^2): an independent input in every structure.

(ii) Flip magnitude and m_R/Lambda [E referee + C]:
- The relation mu* ~ Lambda e^{-0.65/|a|} holds in Q9, where a = alpha(Lambda) is the net rank-one quartic (declared double trace
  minus flipped single trace). It is not a relation between the Krein sign and the scale.
- In LIN, the a2 term flips with the quartic, so the tree Majorana mass^2 is positive. Radiative breaking would need the a2 term to
  be small, i.e. f2 -> 0.
- But f2 Lambda^2 is also the Einstein-Hilbert coefficient [E: CCM, Adv. Theor. Math. Phys. 11 (2007) 991, arXiv:hep-th/0610241,
  eqs. (3.46) (1/pi^2) 4 f2 Lambda^2 R and (3.50) (1/pi^2)(-2a f2 Lambda^2 + e f0)|phi|^2, pages seen].
- In the Krein square the Majorana sector is unflipped, so m_R/Lambda is the spectral a2/a4 ratio: a tuning.
- So the real shared origin is m_R/Lambda, v/Lambda and M_Planck^2 through f2 Lambda^2: one structural node, two tunings. That
  is standard in spectral models, not new.
- *14 Nov (requirements audit, `../../requirements_audit_2026-11-13/NOTE.md` sec. 3.1 and 5, refereed; applied at the
  author's instruction): the previous bullet is withdrawn. With G_N fixing f2 Lambda^2 = pi^2 Mbar_Pl^2/8, the a2 term gives
  every scalar a natural mass of order g Mbar_Pl ~ 1.3e18 GeV whatever Lambda is. m_R and v are declared (reading N) and
  tuned against that scale, by about 1e-9 and 4e-32 in mass^2. f2 Lambda^2 sets a common natural scale; nothing merges
  through it, and it is not a shared node of m_R, v and M_Pl.*

(iii) The (15,2,2)-vs-(1,2,2) sign and the sextet-orientation sign [C, k3 (iii)]:
- Total Casimirs: (15,2,2) 5.5, (1,2,2) 1.5, (10,1,3) 6.5, (6,1,1) 2.5.
- The wanted orderings are opposite: the higher-C2 multiplet must be heavier for the leptoquark sign, the lower-C2 multiplet
  heavier for the sextet sign.
- With a common boundary mass^2, any C2-monotone mechanism gets exactly one right:
  - positive common mass (cutoff gauge loop +C2 g^2 Lambda^2): 15-vs-1 OK, sextet WRONG;
  - tachyonic common mass (MS-bar running, m^2 -> m^2(1 + 6 g^2 C2 |t|/16pi^2)): 15-vs-1 WRONG, sextet OK.
  This is consistent with P2 headlines 3-4 (both scheme signs) and the referee's leptoquark hazard.
- So they are not one "colour-partner ordering" datum. They are anti-correlated under every gauge-Casimir mechanism.
- They coincide only as a statement about the vacuum ("the colour-singlet / lepton direction is preferred"), which is what an
  explicit B-L spurion would say [S].

(iv) N_gen and a family Krein signature [C, k3 (iv); P1 1.2]:
- **Theorem (computed and proved here).** Take W = diag(1_{n+}, -1_{n-}) and P = K K^dag >= 0 arbitrary (not commuting with W).
  - The conditions tr(WP) > 0 (healthy Sigma kinetic term, spectral-sign Majorana a2, tachyon-free PS vectors) and tr(WP^2) < 0
    (Li sign) are compatible iff n+ >= 2 and n- >= 1.
  - Proof: tr(WP^2) = tr(P_++^2) - tr(P_--^2), because the cross blocks cancel. If n+ = 1, then p > tr P_-- implies
    p^2 > (tr P_--)^2 >= tr(P_--^2).
  - Random test, 20000 samples each: (1,1), (1,2), (1,3) give exactly 0; (2,1) 1.5%, (2,2) 0.8%, (3,1) 2.1%, (3,2) 1.9%.
  - So N_gen >= 3, and (2,1) is the minimal signature. It also gives tr W = 1 > 0 (healthy gauge kinetic terms) automatically.
    With a fundamental YM term the bound N >= 3 still holds, because it comes from the Sigma/vector condition, not from the
    gauge condition.
- **The Higgs lock is evaded inside the window.** P1 point W = (+,+,-), K = (1,1,1.3): all 9 PS vectors have M^2 = 0.0775 (x8) and
  0.3875, all positive. Outside the window (r3 = 1.5) all 9 are tachyonic. This is the only in-class structure found that passes
  every kinetic lock at a4.
- Boundedness: the rank-one quartic is 2 tr(WP^2) < 0. An unweighted positive double trace with c > -tr(WP^2)/(2 (tr P)^2)
  (c_min = 0.031 at the P1 point) bounds it with a rank-one global minimum at a4. A fundamental YM term does not help boundedness.
  The exact (untruncated) functional still runs away [E, P1 1.2].
- Majorana mass ratios: with P diagonal, sqrt(a1^2 + a2^2) < b < a1 + a2.
  - Degenerate positive families: M3/M in (1.189, 1.414).
  - Hierarchical positive families: the negative family must be the heaviest and quasi-degenerate with the next,
    M3/M2 - 1 < (M1/M2)^2/2 (for M1/M2 = 0.1: 1.00002-1.005).
- Reading:
  - 3 is the minimal family number for this mechanism [C]. It is not forced physically [I].
  - The induced action counts every family with +1, because all families are fermions. A negative family is a bosonic-weight
    input.
  - A double trace must be declared.
  - The window becomes a quasi-degeneracy condition on the nu_R spectrum, which is phenomenologically unconstrained (it is
    friendly to resonant leptogenesis) [S].
  Label: established arithmetic, speculative physics, low confidence as a supplier.

(v) Observer, lambda = -1/2, Wick rotation and the Krein form chi_- [E + C]:
- chi_- = Gamma_6..9 is the Pin lift of R_n [E W1].
- D_E = chi_- D_L [E W4].
- chi_- is the Krein form of reading A, and its bilinear partner beta_eff = gamma_F chi_- = chi_+ gives the Sigma ghost
  [E: P1 3.2, CLE E4; C].
- chi_- = +1 on SU(2)_L sectors and -1 on SU(2)_R sectors [C; it is the Spin(4)_- volume element, I-high].
- lambda = -1/2 is the value at which the R_n stabiliser is PS [E, Q1 theorem]. In the separated reading this is a statement about
  the gravitational contour, not about matter [E, referee R4.6].
So observer = Wick rotation = Krein form = R-chirality sign is ONE datum. lambda = -1/2 is tied to it through the stabiliser
theorem only in the identified reading.

**The graph** (nodes = inputs; each edge = shared origin, with its status). "Structure" names the functional in which the edge holds.

| edge | shared structure | status |
|---|---|---|
| observer R_n = Wick rotation = finite Krein form chi_- | Pin lift (W1-W4) | ESTABLISHED |
| chi_- = R-chirality sign (1,-1,1,-1) | Spin(4)_- volume element on H_F | COMPUTED |
| observer -- lambda = -1/2 | R_n stabiliser = PS only at -1/2 | ESTABLISHED (math); physical content lost in the separated reading |
| R-sign (as LIN weight s) -- M1(a) | Majorana a4 prop. s | COMPUTED (dead: Sigma/SU(2)_R ghosts, tachyonic PS vectors) |
| R-sign (LIN) -- M1(b) | portal prop. (1+3s) | COMPUTED (same window, s < -1/3; same death) |
| M1(a) -- M1(b) | one ratio s under LIN; separable under the Krein square | COMPUTED (conditional on structure) |
| M1(a) -- gauge kinetic sign | f0 lock (P1, R1-12) | ESTABLISHED (stage 2) |
| M1(a) -- PS-vector health | Higgs-mechanism lock (vector mass = Sigma kinetic) | COMPUTED (new) |
| Krein square -- M1(b) -- k_d = 0 (PQ unbroken) | portal flip + positive Dirac a2 | COMPUTED |
| m_b -- anything | explicit PQ breaking | INDEPENDENT (no edge found) |
| m_R/Lambda -- v/Lambda -- M_Pl^2 | f2 Lambda^2 (CCM 3.46, 3.50) | ESTABLISHED (reference seen); tunings remain. *14 Nov: WITHDRAWN as an edge: f2 Lambda^2 sets a common natural scale g Mbar_Pl, against which m_R and v are tuned; no merge (see (ii) above)* |
| flip magnitude -- m_R/Lambda | Q9 radiative breaking, a = net rank-one quartic | COMPUTED by the referee (two-point fit); only with a declared double trace |
| (15,2,2)-sign -- sextet-sign | gauge Casimir ordering | COMPUTED: ANTI-correlated, not one datum |
| N_gen >= 3 -- M1(a) with healthy Sigma | family Krein signature (2,1) theorem | COMPUTED (theorem); physics CONJECTURAL/speculative |
| N_gen window -- nu_R mass ratios | sqrt(a1^2+a2^2) < b < a1+a2 | COMPUTED; physical relevance SPECULATIVE |
| Gate 761B junction W_R < 0 -- chi_- | same L/R sign pattern; consistent application = convention | INFERENCE (pattern match) |
| Krein-negative sector -- J-image | beta_eff = chi_+ = particle/antiparticle; Psi = (1+J)Psi_p | ESTABLISHED (fermions); COMPUTED/INFERENCE (bosons: no constraint) |

## 3. Asked and not done / caveats
- Q3 (whether monolith boundary terms and the heat-kernel boundary a_k/2 with chi share the Krein sign structure) is not treated
  here beyond the Gate 761B pattern match (another agent's role).
- The Lorentzian mass shell of reading A's physical fermions (K2(d) caveat) was not computed. It needs the corpus's
  fermionic_action construction. This is the single most important cheap follow-up from this lens: if -eig(D_L^2) were
  physical, reading A's nu_R would be tachyonic.
- The Higgs-mechanism lock was computed at tree level, on one family and on the cone's rank-one vacuum, in P1's normalisation.
  The relative normalisation between the F^2 and |D Phi|^2 terms only rescales the positive vector masses; the SIGNS are
  normalisation-independent.
- The family (2,1) construction was not run through the exact functional with a double trace, nor through RG.
- The relation 2/g4^2 = 1/gL^2 + 1/gR^2 was not tested against running data.
- References: Cline-Jeon-Moore (arXiv abstract seen); CCM hep-th/0610241 (pp. 32-33 seen, eqs. 3.46-3.51). Kollar-Miller,
  SIAM Rev. 56 (2014) 73, arXiv:1209.3185, was found by search as a Krein-signature / Krein-collision review but not read: cited
  only as background, UNVERIFIED for any specific statement.
