# R3: stage-3 referee and integrator report (BRIEF3), 2026-09-23

**Status: COMPLETE.** All three lens reports were read in full; none is partial.
- `K_krein_graph.md` (FINAL), `B_boundary.md` (COMPLETE, appendix included) and `O_otherside.md` (COMPLETE), plus BRIEF, BRIEF2 and BRIEF3.

**Referee code.** My own scripts are in `scratchpad\missing\stage3\referee\`, each with an `_output.txt`:
- `r1_galerkin_boundary.py`
- `r2_J_compat.py`
- `r3_locks.py`
- `r4_order_one.py`
- `lit\ccm_0610241.txt` (CCM text extracted to check one definition)

Nothing was written to the repository. Interpreter: Codex Python 3.12 with `SR\scripts\_deps`.

**Labels.**

| label | meaning |
|---|---|
| [E] | established in the corpus, or a reference I actually saw |
| [C] | computed here (the script is named) |
| [I] | inference |
| [S] | speculation |

**Verdict words:** CONFIRMED / WRONG / OVERSTATED.

## 0. Headline

1. **The four load-bearing computations re-derive** [C]. I used independent methods for each:
   - A p-version Legendre-Galerkin replaced B's h-FEM and shooting.
   - An explicit 4D spinor construction checked J-compatibility.
   - Own code covered the cone and Krein algebra.

   The following all hold to 4-6 digits:
   - B's boundary heat trace (1 - e^{-t lam^2} per active pair, concave);
   - B's J-compatibility table;
   - B's chi_- doublet numbers (-0.1137, -0.8668, -3.2128 against B's -0.1137, -0.8667, -3.2124; down exactly 0);
   - O's Morse index (6 negative directions, all (quark, R-down)) and local lock (-int_0^M F);
   - the separability lock;
   - K's Higgs-mechanism lock;
   - K's family (2,1) theorem;
   - h(x) = log 2 - x^2/8 + x^4/64 - ... (O is right, BRIEF3's 1/192 is wrong).
2. **Three interpretive claims are OVERSTATED.**
   - (a) B says "the boundary datum IS reading A's Krein form chi_-". But the other J-compatible chirality, chi_F = 1, gives the same two signs: Li-shaped Majorana quartic, and up-type doublet lighter than down-type (2t e^{-t} < 2t). So the datum is J-compatibility of the boundary, not the observer's chi_- [C, r1].
   - (b) B says the separability lock is "NEW". It is Li's classic single-trace result restated with the cone multiplicities [E + C].
   - (c) O says M1(a) and the bidoublet orientation are "one datum". They share the Schur structure (1-2 delta) but carry different coefficients in every sector-weighted functional, and the pure-spinor constraint on X says nothing about Phi [C + I].
3. **One claimed edge is WRONG: K's "junction W_R < 0 matches chi_-" pattern match.** The chirality sign of a Weyl source on (pL, pR, aL, aR) is gamma_F = (+,-,-,+), because the conjugate of a left-handed field is right-handed. It is not chi_- = (+,-,+,-). B's computation is right [I, high; agrees with B b6].
4. **O's "decisive calculation" is now done (r4). The result is mixed and deflating** [C].
   - On the cone, "order one holds for some conjugate of A_SM" is equivalent to rank one, so the SM stratum is selected set-theoretically.
   - But order one w.r.t. A_SM alone admits a 16-real-dimensional Majorana space: nu_R nu_R, nu_R e_R, u_R nu_R and u_R e_R.
   - It therefore contains, at linear order, exactly the six tachyonic d_R-type slice directions (the u_R e_R entry). The cone escapes only through the y^2 d_R d_R entry, so the defect scales as delta and V_defect ~ y^4.
   - Consequently a soft order-one penalty can never stabilise the SM point. Only a hard constraint can.
   - The transverse version needs CCM's extra "D commutes with C_F" (massless photon) condition [E: CCM hep-th/0610241 Def. 2.20, Remark 2.19, eq. 2.30]. With it, only nu_R nu_R survives [C].
   - So O's route equals "the vacuum is a CCM Dirac operator for some embedding of A_SM". That is the recorded 22-Sep status quo ("vacuum is an input, as in CCvS"), stated as an NCG axiom and made tachyon-free.
5. **Where the author's hypothesis is TRUE [C + E]: in field space and in spacetime, the wall and the boundary are the same object.**
   - The SM is the boundary stratum delta = 0 of the orbit interval: extreme point, pure spinor, Michel-critical.
   - The spacetime-boundary part of the same spectral action is the Schur-concave mirror of the bulk. For the heat-kernel cutoff it is exactly "const minus bulk".
   - In the heavy limit it counts the rank of the active mass matrix, i.e. the purity of the condensate.
   - With a J-compatible boundary it supplies both missing signs at once, M1(a) and M1(b), with bulk gauge kinetic terms untouched. My tangential factorization argument says the boundary F^2 term is also positive.
   - This is the strongest connection found in stage 3.
6. **It still selects nothing, for four independent reasons.**
   - (i) Area suppression: the boundary matters only in cells with Vol/Area < 0.89/Lambda.
   - (ii) The separability lock: any single trace, bulk plus boundary, has its breaking minimum on the spread ray, 4x deeper than on the rank-one ray.
   - (iii) For the all-active heat kernel the boundary is literally a negative volume: it flips a2 together with a4, which is K's "potential-only flip" and gives no tree breaking.
   - (iv) NEW [I, med-high]: the chiral-bag condition exists only on the doubled Hilbert space.
     - Every gauge-invariant chi anticommutes with Gamma.
     - Its "other side" is an infinite Gamma-EVEN mass, which drops out of the physical fermionic action on H^+ (KO-2 total: J maps H^+ to H^-).
     - Physical Weyl fermions admit no local elliptic boundary condition at all (Atiyah-Bott obstruction; APS needed) [E: Falomir et al., arXiv:physics/9705013].
     - So the concave boundary term is a property of the bosonic spectral action's doubled space. It is not a fermion-induced effect: the same Sakharov reading that explains the wall excludes this escape.
7. **What is physically on the other side of a real wall [C + I].** A physical outside must gap the fermions with a Gamma-odd, J-real mass.
   - PS admits no Gamma-odd invariant, because its commutant on H_F is four sector scalars [E: P1 F1].
   - So the outside must be a PS-broken, fully gapped phase.
   - Cone vacua have rank <= 4 on the 8 R-states [C, r3a], so no cone phase can serve as the outside for all R-fermions.
   - A physical wall therefore acts as an alignment term with an outside condensate (vacuum transfer, i.e. orbifold/boundary breaking), not as a selection.
8. **Statistics is the unexamined "other side", and it too is closed [C + E].**
   - The lock is a fermion-loop identity. A bosonic partner sector with mass^2 = D_F^2 flips the single-trace potential while keeping the gauge kinetic term positive (scalars screen).
   - But heavier partners leave the residual Schur-convex (wall side) for every decreasing cutoff [C, r3f].
   - Exact SUSY cancels the single trace and hands the vacuum to D/F-terms. In minimal SUSY left-right models with triplets, the tree global minimum then breaks Q_em unless R-parity breaks [E: Kuchimanchi-Mohapatra, PRD 48 (1993) 4352, hep-ph/9306290, secs. 3-5 as summarised by ar5iv].
9. **Input count after stage 3: no genuinely independent input was eliminated.** Two merges are real but conditional:
   - observer = Wick = Krein = R-chirality (a kinematic node that was already one axiom);
   - "the J-compatible boundary fixes both M1 signs", which costs a new geometric input and keeps the double trace, so the net count is unchanged.

   The remaining structural inputs beyond SM parameters:
   - the Majorana shape (1);
   - the doublet splitting (1);
   - explicit PQ breaking for m_b (1);
   - on the extended arena, 2 more anti-correlated colour-partner signs;
   - two f2 Lambda^2 tunings;
   - N_gen;
   - the Yukawas.
10. **Bottom line in one sentence.** The author is right that the wall and the boundary are one mathematical object, and that its "other side" (the Schur-concave boundary functional) has exactly the missing signs. But every realisation of the other side is either unphysical for chiral fermions (doubled space), too small (area-suppressed), unable to fix the norm (separable), or needs the vacuum on the far side to be supplied (alignment). So the vacuum remains an input, now best declared as the CCM axiom (order one + massless photon) on a hard pure-spinor constraint.

---

## R1. Independent re-derivations

### R1-1. B's exact half-space boundary heat trace and its concavity. CONFIRMED [C, `r1_galerkin_boundary.py`]

**Method.** p-version Legendre-Galerkin (degree 90-230) for the quadratic form ||D psi||^2 on [0, L].
- Operator: D = -i sigma_x d_x + sigma_y (x) D_F. This is my sign convention; B used +i sigma_x.
- Boundary conditions: essential only (Pi_- psi = 0 at both ends). The Robin condition is natural.
- Chiralities: chi(0) = -sigma_z (x) chi_F, chi(L) = +sigma_z (x) chi_F.
- Boundary part: exact bulk subtraction, cross-checked against Tr(L) - Tr(2L)/2.

**Results** (t = 0.3, 1, 3):
- Active pair: Galerkin gives 1 - e^{-t lam^2} to 6 digits (lam = 0.7: 0.136706, 0.387374, 0.770075). This holds for both Np = 90 and Np = 130 and for both subtraction methods.
- Inert pair: 0 to 1e-6.
- Concavity of b(lam^2): all second differences are negative (t = 0.5 and 1).
- Cone shape [C, r3g]: sum sigma^4 = T^4 - 4 T^2 d + 4 d^2, i.e. (1,-4,4). The boundary quartic -(1/2) Tr D^4 therefore has shape (-1, 4, -4): the Li sign.

**Analytic cross-check (mine).** Use the standard half-line Robin trace, -1/4 + (1/2) e^{h^2 t} erfc(h sqrt t). Summed over h = +-lam plus the Dirichlet partner, and using erfc(x) + erfc(-x) = 2, it gives exactly 1 - e^{-t lam^2}. So the result is a theorem for constant fields and a flat boundary, not only a numerical fit.

### R1-2. B's J-compatibility table. CONFIRMED in the load-bearing direction; the "iff" is OVERSTATED [C, `r2_J_compat.py`]

**Setup (mine).**
- Explicit Hermitian 4D gammas; J_M = C o K with J_M^2 = -1 and J_M g^mu J_M^-1 = -g^mu.
- chi_M = i g^n g5, with J_M chi_M J_M^-1 = +chi_M, as in Iochum-Levy for d/2 even.
- Finite part: the nu block with J_F = swap o K.
- All 8 sector-diagonal sign patterns (up to overall sign) were checked in both frames.
- The frame map U = P+ (x) 1 + P- (x) gamma_F carries D_CC to D_g5 and chi_M (x) 1 to chi_M (x) gamma_F, and intertwines the two J's.

**Results.**

| chi_F in the gamma5 frame | J | Dirac block | Majorana block |
|---|---|---|---|
| 1 | commutes | active | active |
| chi_- | commutes | inert | active |
| gamma_F (= CC's published choice) | ANTIcommutes | inert | inert |
| chi_+ | ANTIcommutes | active | inert |
| (+,-,-,-) | neither | mixed | **active** |

So J-compatible implies Majorana active. The converse fails for non-product patterns, e.g. (+,-,-,-): Majorana active, J incompatible.

**CC's own frame.** CC's chi_M (x) 1 anticommutes with J = J_M g5 (x) J_F. The reason is that g5 anticommutes with chi_M. B's reading of CC 1008.3980 is therefore correct under the stated J.

**Why J-compatibility matters physically [I].** Without it, the Pfaffian form <J psi, D phi> is not antisymmetric on dom D. So Majorana fermions have no action on a manifold with that boundary condition.

### R1-3. B's chi_- doublet split. Numbers CONFIRMED; the "Krein datum" interpretation OVERSTATED [C, r1 part C]

**Method.** Own nu block (pL, pR, aL, aR) with Dirac m and Majorana M = 1. The coefficient c(t) = db/d(m^2) comes from a least-squares fit over m = 0 ... 0.25. It is stable under Np (110, 150) and L (8, 12, 16).

| chi_F | J-compatible? | up c(t), t = 0.3, 1, 3 | down c(t) |
|---|---|---|---|
| 1 | yes | +0.4445, +0.7358, +0.3044 (analytic 2t e^{-t}) | +0.6, +2.0, +5.98 (= 2t) |
| chi_- | yes | **-0.1137, -0.8668, -3.2128** | 0 |
| gamma_F | no | 0 | 0 |
| chi_+ | no | +0.4805, +0.9772, +0.8948 | +0.6, +2.0, +5.98 |

**Reading.**
- Every choice with anything active makes the up-type doublet lighter than the down-type at the boundary. That includes the J-compatible chi_F = 1.
- The M1(b) sign from the boundary is therefore generic; it is not a signature of reading A's chi_-.
- Mechanism [I]: the up doublet couples to the heavy active nu_R, whose massless edge mode it lifts.
  - Under chi_-, c ~ -1.07 t at large t: an edge fermion acquiring mass^2 ~ m^2.
  - Its (3D) loop gives the usual negative scalar mass^2. This is the ordinary sign of a fermion loop with a massless fermion, not an exotic sign.

### R1-4. The locks that kill candidates. All CONFIRMED [C, `r3_locks.py`]

**(a) Separability lock.**
- sv(H(X)) = {s1^2, s1 s2, s1 s2, s2^2} to 5 digits on random X.
- A grid search puts the global minimum of any single trace at s1 = s2, 4x deeper, for three test functions.
- A concave boundary-type function has its minimum at the symmetric point.
- "NEW" is OVERSTATED:
  - a single-trace potential is separable in eigenvalues, so it is minimised with all eigenvalues at argmin v;
  - this is Li's classic statement that a lone single-trace quartic breaks to the maximally spread vacuum [E: L.-F. Li, PRD 9 (1974) 1723, as cited in BRIEF2];
  - the cone only adds the multiplicity 4.

**(b) Higgs-mechanism lock.**
- At H = w w^T (w = e_lep (x) e_up) exactly 9 generators are broken, with majorant masses (0.25 x2, 0.5 x6, 2 x1) in my normalisation.
- Flipping the Majorana-block Krein sign flips all 9 M^2 < 0, with the vector kinetic term kept positive.
- This is correct and normalisation-independent. It is the textbook fact that eaten Goldstones carry the scalar's kinetic sign; "NEW" is overstated, the consequence stands.

**(c) Morse index of the SM orbit.**
- Hessian of q = tr(H^dag H)^2 on the unit sphere of X: eigenvalue -8 (x6) and 0 (x9).
- The negative eigenspace has weight 2.0 on each (q_i, down) component and 0 elsewhere: the d_R type, as O says.
- Local lock (slope per weight moved) against -int_0^M F:
  - -0.009950 vs -0.009950;
  - -0.259181 vs -0.259182;
  - -0.632119 vs -0.632121.
- My analytic derivation: m1 = N(1-2 eps), m2 = m3 = N eps, so dV = 2 N eps [G'(0) - G'(N)].

**(d) Family (2,1) theorem.**
- Random test, 20000 samples: (1,1), (1,2), (1,3) give exactly 0; (2,1) 3.5%, (2,2) 1.7%, (3,1) 3.6%.
- Proof checked by hand: tr(W P^2) = tr P_{++}^2 - tr P_{--}^2, and for n+ = 1, p > tr P_{--} gives p^2 > tr P_{--}^2.

**(e) Entropy function.** h = log 2 - x^2/8 + x^4/64 - x^6/576 (sympy). d^2 h(sqrt u)/du^2 > 0, so it is Schur-convex. O is right; BRIEF3 fact 9's 1/192 is a typo.

**(f) Statistics check (NEW, mine).** Per-eigenvalue net function G(m) - G(m+s), with G'' = F:
- convex for s > 0 (boson partners heavier), for both heat-kernel and smooth-step cutoffs;
- concave for s < 0.

Analytic: d^2/dm^2 [G(m) - G(m+s)] = F(m) - F(m+s) > 0 for decreasing F and s > 0.

### R1-5. O's decisive calculation (order one on the vacuum), done here [C, `r4_order_one.py`]

**Setup (own construction).** The CCvS PS finite algebra action:
- pi(a) = 1 (x) diag(qL, qR) on particles and m (x) 1 on antiparticles;
- J = swap o K.
- A_SM embedded as qR = diag(lam, conj lam), qL = q, m = diag(m3, lam).
- Checks: order zero holds; A_PS has real dimension 40, A_SM 24.

**Results.**
1. **Solution space** of [[D, a], J b J^-1] = 0 for a, b in A_SM, over 72 real Majorana + 8 real bidoublet unknowns: real dimension 24.
   - Majorana part (16): nu_R nu_R (2), nu_R e_R (2), u_R^i nu_R (6), u_R^i e_R (6).
   - Bidoublet: all 8.
2. **Adding CCM's [D, C_F] = 0** (C_F = {(lam, lam, 0)}) leaves only nu_R nu_R (2) and the diagonal bidoublet (4). This reproduces CCM's uniqueness of the Majorana term, and shows it needs the photon condition, not order one alone. CCM Def. 2.20 indeed lists both conditions [E, `referee\lit\ccm_0610241.txt` l.564-574].
3. **The slice direction is order-one-compatible.**
   - At a cone point X = e_lep (x) e_up + y e_q1 (x) e_down: H(X) = nu_R nu_R + y (u_R e_R) + y^2 (d_R d_R).
   - The first two terms lie in the order-one space.
   - The violation grows as y^4, i.e. as delta^2. Measured V: 0, 8.0e-4, 0.199, 6.76, 32 at th = 0, 0.05, 0.2, 0.5, pi/4.
4. **On the cone:** order one w.r.t. some conjugate u A_SM u^* holds iff rank X = 1.
   - My proof [C + I]: membership in the 16-dim space forces X_(q, down) = 0 and then X to be a product.
   - So O's first criterion (defect = 0 iff delta = 0) holds.
   - O's second criterion (compatible directions exclude the six slice modes) holds only for the tangent of the constraint SET in X-space, not for the linearised condition.
5. **Soft versus hard constraint.** Soft penalty c ||defect||^2 ~ c y^4 cannot beat the tachyonic -8 y^2 at small y. The SM point remains a saddle for every finite c; only the hard constraint works.
6. **Commutant {a in A_PS : [D_F, a] = 0}**, real dimensions:

   | vacuum | commutant |
   |---|---|
   | nu_R vacuum (SM) | **24** |
   | cone max-spread | 16 |
   | cone generic | 14 |
   | rank-one entangled w w^T | 13 |
   | real sextet (e12 + e34) x eps | 5 |
   | 1_8 | 5 |
   | H = 0 | 40 |

   - Unlike O's Lie-stabiliser ranking (real sextet 16 > SM 12 on the linear arena), the NCG commutant ranks the SM first among nonzero Majorana vacua on both arenas (tested points only).
   - It is the one selection RULE found that is arena-independent. It is still a rule, not dynamics [C for the numbers, I for the reading].

**Verdict on O's route.**
- Its NCG justification is not "order one" but "order one + massless photon", i.e. CCM's Def. 2.20 imposed on the vacuum.
- It is consistent (Michel-critical; removes the six tachyons; f0 and the gauge sector are untouched).
- It is a declaration of the SM Majorana vacuum, not a derivation of it.

---

## R2. Attacks on every claimed connection and "promising" mechanism

| claim (lens) | attack | verdict |
|---|---|---|
| observer = Wick = Krein = R-chirality, one node (K) | none; corpus W1-W4 + K algebra | CONFIRMED [E + C] |
| M1(a) and M1(b) are one datum under the LIN weight s in (-1, -1/3) (K) | the Sigma and SU(2)_R kinetic terms go negative (ghosts); all 9 PS vectors tachyonic (R1-4b); tree a2 flips too, so no breaking; the Li quartic is unbounded | CONFIRMED algebra; DEAD physics (K says so) |
| Higgs-mechanism lock "new" (K) | textbook corollary of the Sigma ghost | CONFIRMED; novelty OVERSTATED |
| whole-sector Krein flip classically invisible (K) | L -> -L | CONFIRMED (trivial) |
| Krein square gives M1(b) + k_d = 0 (K, B) | D_L^2 is not positive: complex eigenvalues, exceptional point at M = 2 m_D, tachyonic doubled poles; it is the unprojected determinant. The physical/induced action sees only D_E^2 | CONFIRMED as algebra of an unphysical functional; not a supplier |
| family (2,1) theorem, N_gen >= 3 (K) | the "negative family" is a Pauli-Villars-type wrong-statistics regulator, required heaviest and quasi-degenerate. It is 2 physical families + 1 regulator, not 3 families; it also needs a declared double trace, and the exact functional runs away | arithmetic CONFIRMED; physics DEAD [I, high] |
| 2/g4^2 = 1/gL^2 + 1/gR^2 with a universal fundamental YM term (K) | holds for any complete-generation fermion-induced part (su(4) weight = (L+R)/2) plus a PS-universal K0. The universality of K0 is an unstated input | CONFIRMED algebra; conditional |
| junction W_R < 0 pattern = chi_- (K edge) | the source chirality on (pL, pR, aL, aR) is gamma_F (conjugate of L is R). gamma_F is odd on the Majorana block, so it cannot sign a Majorana potential | WRONG (B is right) |
| (15,2,2) and sextet signs anti-correlated (K) | assumes a common boundary mass^2 and a Casimir-monotone mechanism. Explicit multiplet-specific terms (declared) can do both | CONFIRMED within its class |
| boundary Schur-concave, supplies the Li sign (B) | re-derived exactly (R1-1) | CONFIRMED |
| J forces the Majorana block active (B) | the direction holds; the "iff" fails for (+,-,-,-) | CONFIRMED / "iff" OVERSTATED |
| boundary datum = reading A's chi_- = "one datum" (B) | chi_F = 1 is also J-compatible and gives both signs; chi_+ also gives up lighter. The datum is J-compatibility, not the observer | OVERSTATED |
| boundary escapes the lock (B) | my argument: for tangential constant fields and a flat boundary, the boundary trace factorises as Tr_3D e^{-t D_3^2} (1 - e^{-t lam^2}), because chi_M commutes with the tangential gammas. The 3D spinor F^2 heat coefficient tr(180 E^2 + 30 Omega^2)/360 = +(1/3) F^2 has the bulk's sign, so the boundary gauge term is positive with a positive weight: no boundary ghost at this order [I, med-high]. Normal components and broken generators not checked | PLAUSIBLE (supports B) |
| boundary as vacuum selector (B) | (i) area suppression ~ 1/(Lambda R); (ii) separability lock; (iii) all-active heat kernel = exactly a negative volume, so a2 flips with a4; (iv) Gamma-doubling: the local chiral bag exists only on the doubled space. Its "outside" is a Gamma-even mass, invisible in the physical Pfaffian on H^+; physical Weyl fermions admit no local elliptic BC (Atiyah-Bott) [E: physics/9705013] | DEAD as a selector; sign structure survives only in the doubled space |
| internal interval M4 x [0, L] x F as the rescue (B's decisive calculation) | a new dimension is a new input. To evade the separability lock the boundary must distinguish eigen-directions of H, i.e. break PS explicitly = Kawamura orbifold breaking (the BC parities are the input) [E: hep-ph/0012125, cited by B]. B's own simplest modulus gives a negative double trace. A physical Gamma-odd outside must break PS (R3-2) | very unlikely; see R4 |
| APS eta / h shape-blind (B) | accepted: eta ~ tr gamma_F = 0; h enters the phase/index | CONFIRMED (not re-run) |
| signature boundary does not hide the Majorana wall (B, O) | [chi_-, D_Maj] = 0 on the cone gives D_L^2 = D_E^2 (trivial); the (9,1) side has no G-compatible J (prop:32) | CONFIRMED |
| orbit interval, Michel-critical ends, six d_R tachyons, local lock (O) | re-derived (R1-4c) | CONFIRMED |
| bidoublet = same datum as the Majorana shape (O-F6) | same Schur function, different coefficients (Majorana prop. w_R, bidoublet quartic prop. w_L + w_R); the X-constraint does not constrain Phi | OVERSTATED (analogy, not one input) |
| GHP / Krein contour on the slice dead (O) | type argument: S in V+ = (6,1,1); Schur on the irreducible (4,1,2) | CONFIRMED (not re-run) |
| pure-spinor / order-one constraint "most promising" (O) | R1-5: order one alone admits the slice at linear order; the transverse version needs C_F (presupposes U(1)_em); soft penalty cannot stabilise; hard constraint = CCM axioms on the vacuum = status quo | OVERSTATED as a supplier; CONFIRMED as the cleanest consistent declaration |
| MaxEnt split (O) | the split is underived; applied to gauge fields it flips their sign (the lock); the soft Jaynes constraint is Q9's free c2 | CONFIRMED as a reading of Q9; not a supplier |
| Legendre, Lee-Wick dead (O) | accepted; Lewis 1996 convexity preservation; LW poles are timelike, while the lock needs Euclidean pi < 0 | CONFIRMED (not re-run) |

**Hidden problems found by the referee** (not flagged by any lens):
- **Gamma-doubling of the boundary term** [I, med-high], above.
- **Heat-kernel identity boundary = -(Area/Vol) x bulk** [C, b3 + r1]: the boundary cannot do anything a negative volume cannot.
- **Soft order-one cannot stabilise** [C].
- **Order one alone admits charge-breaking Majorana entries** (nu_R e_R, u_R nu_R, u_R e_R) [C].

---

## R3. The connected picture

### R3-1. Input dependency graph after stage 3

Nodes:
- N1: observer R_n / lambda = -1/2 / Wick chi_- / reading A's Krein form.
- N2: Majorana shape. Sign plus a positive non-separable term: the double trace, or a hard constraint.
- N3: doublet splitting (light up-type).
- N3': k_d = 0 / PQ.
- N4: explicit PQ breaking for m_b.
- N5 and N6: (15,2,2)-vs-(1,2,2) sign; sextet orientation.
- N7: hierarchy, f2 Lambda^2 (m_R/Lambda, v/Lambda; shared with M_Pl).
- N8: N_gen.
- N9: Yukawas.
- N10: boundary geometry (J-compatible chiral boundary + cutoff-size cells or interval). This is new, and appears only if the boundary route is used.

| edge | structure | status |
|---|---|---|
| N1 internal (observer = Wick = Krein = R-chirality) | Pin lift of R_n; Spin(4)_- volume element | ESTABLISHED [E + C] |
| N1 -- lambda = -1/2 | R_n stabiliser = PS only at -1/2 | ESTABLISHED math; physical content only in the identified reading |
| N2 -- N3 (via LIN weight) | one ratio s | COMPUTED; DEAD (ghosts, tachyonic vectors) |
| N2 -- N3 (via J-compatible boundary) | boundary heat trace; both J-compatible chiralities | COMPUTED; CONDITIONAL on N10 and a declared non-separable term; not through N1 |
| N3 -- N3' (via Krein square) | portal flip + positive Dirac a2 | COMPUTED on an unphysical functional |
| N2 ~ bidoublet orientation | same Schur function 1 - 2 delta | ANALOGY (different coefficients) |
| N2 -- N7 | local lock slope -int_0^{(m_R/Lambda)^2} F | COMPUTED; a sign-changing F is a relabelling |
| N2 -- N8 | family (2,1) Krein theorem | arithmetic COMPUTED; physics DEAD (regulator family) |
| N5 -- N6 | Casimir ordering | ANTI-correlated (COMPUTED by K) |
| N7 internal | f2 Lambda^2 = Einstein-Hilbert and mass terms (CCM 3.46, 3.50) | ESTABLISHED; two tunings remain |
| N2 -- "order one + C_F on the vacuum" | CCM Def. 2.20 | COMPUTED (R1-5): equivalence on the cone with a hard constraint = a declaration |
| wall -- fermion statistics | induced action (Sakharov) | ESTABLISHED + COMPUTED (R1-4f): opposite statistics escapes the lock only with lighter-than-partner bosons; exact SUSY defers to D/F-terms, charge-breaking in minimal SUSY LR [E] |
| m_b (N4) -- anything | none found | INDEPENDENT |

### R3-2. In which precise senses "the wall and the boundary are the same thing" holds

| sense | holds? | precise statement | status |
|---|---|---|---|
| field space | YES | SM = delta = 0 stratum: extreme point of majorisation, pure spinor, product state, Michel-critical, 6 normal (d_R) directions. The wall = Schur-convexity makes it the fixed-norm maximum | [E + C] |
| spacetime (doubled space) | YES as a mechanism | the boundary part of Tr F(D^2) is Schur-concave (B'' = (1/2) int u^{-1/2} F'(u+m) du <= 0); heat kernel: boundary = const - bulk; heavy limit counts rank = purity. So the spacetime boundary IS the field-space wall evaluated from the other side | [C, re-derived] |
| spacetime (physical Weyl fermions) | NO | no local elliptic BC on H^+ (Atiyah-Bott); the chiral-bag "outside" is a Gamma-even mass absent from the physical Pfaffian | [E + I] |
| physical domain wall | NO as selector | a physical outside needs a Gamma-odd J-real mass; PS admits no Gamma-odd invariant (four inequivalent sectors); cone ranks are <= 4 on 8 R-states. So the outside is a PS-broken full-rank phase, and the boundary aligns the inside with it (vacuum transfer) | [C (rank, Schur) + I] |
| signature (monolith Sigma_p, (9,1)) | NO | Majorana wall signature-blind (D_L^2 = D_E^2 on the cone); the (9,1) side has no SM stratum; finite Wick rotation (4 reflections) is not the signature jump (3) | [C + E] |
| junction W_R = -1/W_L (Gate 761B) | NO | Darboux-chart identity; pattern gamma_F; cancels in +- pairs | [C (B) + I] |
| scale (RG boundary at Lambda) | NO identity | the lock ties rank-one preference to pi < 0 below 2 m_R, i.e. to the cutoff function on the UV side; a sign-changing F = relabelling | [E (P4) + C (O)] |
| statistics | YES in principle, closed in practice | bosonic partners flip the potential and keep gauge kinetic terms healthy; physical (heavier) partners leave the wall; exact SUSY -> D/F-terms, charge-breaking in minimal SUSY LR | [C + E] |

**What is on the other side** (one answer per sense):
- In field space: delta < 0, reachable only by an imaginary slice (a ghost).
- In the doubled spacetime: an infinitely massive, Gamma-even, PS-symmetric phase. It is invisible to physical fermions.
- In physical spacetime: a fully gapped, PS-broken, full-rank-condensate phase.
  - Speculation [S]: the spectral action's own preferred vacuum (spread / full rank) is exactly the kind of phase that can be the outside of a chiral bag, while the SM phase (rank one, massless chiral fermions) is an "inside/edge" phase.
  - This is suggestive of the author's picture, but I found no functional that makes the inside choose the SM, rather than inheriting the outside's orientation.
- In statistics: bosons.
- In scale: the cutoff function.

In none of these is the SM selected without supplying something on the far side.

### R3-3. Genuinely independent inputs remaining

| class | inputs | count |
|---|---|---|
| kinematic axioms / decisions | AX-LAMBDA/observer (one node: Wick = Krein = R-chirality); reading (identified vs separated; A vs BB) | 1 axiom + 1 decision |
| vacuum structure, minimal arena | Majorana shape (sign + positive non-separable term, OR one hard pure-spinor/CCM axiom); doublet splitting (light up-type; with k_d = 0 in some structures); explicit PQ breaking for m_b | 3. The Majorana shape counts once either way: as sign + double trace, or as the one CCM axiom that replaces both |
| extended arena | (15,2,2)-vs-(1,2,2) sign; sextet orientation (anti-correlated) | +2 |
| scales | f2 Lambda^2 tunings for m_R/Lambda and v/Lambda (f0, Lambda as in every spectral model) | 2 |
| families / flavour | N_gen; Yukawa and Majorana matrices | 1 + many |

Net change from BRIEF2 (no input was eliminated):
- One conditional merge: the two M1 signs, through the boundary, at the cost of N10.
- One reformulation: the Majorana shape as CCM Def. 2.20 on the vacuum, which removes the need for the double trace but is itself one axiom.

---

## R4. Most promising line, decisive calculation, bottom line

### R4-1. The single most promising line

It is the spacetime-boundary sign structure.
- It is the only mechanism in the whole programme where an axiom already native to NCG supplies both missing signs at once, together with healthy bulk gauge terms and no chirality choice. The axiom is that the real structure must preserve the domain of D (J-compatibility), and the signs are M1(a) and M1(b).
- It is also exactly the author's intuition: the boundary is the wall seen from the other side.

It is "promising" only in this sense. As a vacuum selector it is closed, for the four reasons in Headline 6.

### R4-2. The decisive next calculation

**What to compute.** In the reduced constant-field model (my `r1_galerkin_boundary.py`, which already handles the mixed chiralities), replace the local chiral bag by a physical two-region problem with a PS-broken outside, and compute three things:
1. **The physical-fermion boundary term.** Put a large Gamma-odd, J-real mass M_out P outside, choosing P as:
   - (a) a full-rank Majorana unit (linear arena), or
   - (b) the custodial bidoublet unit.

   Ask whether the inside Majorana shape functional stays Schur-concave. If only the Gamma-even (doubled-space) outside gives concavity, the boundary line closes as a fermion-doubling artefact.
2. **Non-separability.** Is the inside's preferred orientation rank one (the SM), or simply "aligned with P"? Alignment would mean vacuum transfer, i.e. an orbifold-type input, and the line closes.
3. **The boundary tangential gauge form factor** (the boundary analogue of R1-12), from the factorised 3D trace, including the broken generators.

**Cost.** About 1-1.5 days. The code exists, with two-region mass profiles, a transverse-momentum integral, and 16-32 finite states.

**Kill / keep criteria.**
- Keep only if a physical (Gamma-odd) outside yields a Schur-concave, orientation-independent inside functional with a rank-one minimum once a norm is fixed.
- My prior is low (about 10%), because every PS-invariant candidate outside is Gamma-even (Schur).

**If it fails**, adopt O's route in the corrected form and stop searching for M1(a). "The vacuum is a CCM Dirac operator (order one + [D, C_F] = 0) for some embedding A_SM in A_PS", imposed as a hard constraint on the Majorana sector:
- It is consistent (Michel-critical, removes the six d_R tachyons, f0 and the gauge sector untouched).
- It costs one axiom and replaces both the sec9 sign and the double trace.
- Spend the effort instead on whether the constrained theory predicts anything: e.g. the radial Majorana quartic with the boundary relations, run to m_R.

### R4-3. Honest bottom line

1. The author's instinct finds a real structure: the SM vacuum sits on the boundary stratum of field space, and the spacetime-boundary part of the same spectral action is the exact Schur-concave mirror of the bulk. With a J-compatible boundary, that mirror carries both missing signs at once.
2. That is the one genuine connection between inputs found in three stages. It does not come from the observer's Krein form: any J-compatible boundary gives it.
3. It still does not select the vacuum.
   - It is area-suppressed.
   - It is separable, so it cannot fix the norm.
   - For the heat kernel it is literally a negative volume.
   - It exists only in the doubled Hilbert space that physical Weyl fermions do not see.
4. A physical "other side" must be a PS-broken, fully gapped phase, which turns the boundary into vacuum transfer rather than selection.
5. The Krein "other side" is the J-image of this side (ghosts or tachyonic vectors). The statistics other side is SUSY, which has its own charge-breaking wall. The thermodynamic other side flips the gauge sign.
6. The order-one route is, once made precise, CCM's axiom applied to the vacuum: the status quo, now tachyon-free.
7. No independent input was eliminated. Majorana shape, doublet splitting, PQ breaking, the scale tunings, N_gen and the Yukawas remain; two merges are conditional.
8. The honest decision is to declare the vacuum through the CCM axiom on a hard pure-spinor constraint, and look for predictions of the constrained theory. The one remaining cheap test that could reopen the boundary line is the physical two-region calculation above.

---

## Not done / caveats

- **Tangential gauge form factor** (R2, "boundary escapes the lock"). I gave an analytic factorization argument only: flat boundary, constant tangential fields, unbroken generators. Normal field components and broken generators were not computed.
- **Physical two-region (domain-wall) calculation of R4-2.** Not run; the "vacuum transfer" statement is an inference from the Schur/rank facts.
- **Maximal-commutant ranking (R1-5, item 6).** Tested on 7 representative vacua, not proved over all of Sym^2(C^8).
- **Not re-derived:** K's (15,2,2)/sextet anti-correlation table; K's Krein-square portal numbers; B's APS eta/h statements; O's GHP type argument; O's Lee-Wick numbers. These were accepted because they are internally consistent across two lenses where they overlap (K and B agree on the Krein-square flips).
- **Literature.** Seen:
  - CCM hep-th/0610241 Def. 2.20 / Remark 2.19 (text extracted);
  - Arrizabalaga, Le Treust, Mas, Raymond, "The MIT bag model as an infinite mass limit", J. Éc. polytech. Math. 6 (2019) 329, arXiv:1808.09746 (search record);
  - Falomir et al., arXiv:physics/9705013 (search snippet: Atiyah-Bott obstruction for the chiral Dirac operator, APS needed);
  - Kuchimanchi-Mohapatra hep-ph/9306290 (ar5iv summary: Q_em-violating tree minimum without R-parity violation).

  Not seen, cited only through the corpus or other lenses: L.-F. Li PRD 9 (1974) 1723 (via BRIEF2); Kawamura hep-ph/0012125 (via B). Pauli-Villars regulators are cited as textbook, with no specific locator.
