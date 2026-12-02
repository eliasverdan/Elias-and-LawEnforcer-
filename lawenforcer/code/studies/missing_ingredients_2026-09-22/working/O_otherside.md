# O lens: orbit space and "the other side of the wall" (stage 3, BRIEF3 Q2), 2026-09-23

STATUS: COMPLETE. Every script was run, and each output file sits next to its script.
- Scripts: `scratchpad\missing\stage3\o1_orbits.py`, `o2_fibre_constraint.py`, `o3_entropy_lw.py`, `o4_pure_spinor.py`,
  `o5_local_lock.py`.
- Nothing was written to the repository. Interpreter: Codex Python 3.12 with `SR\scripts\_deps`.
- The code is my own. Conventions are copied from the referee's `stage2\referee\r1_cone_casimir.py`: C^8 = C^4 (colour,
  lepton = index 3) x C^2_R (up = 0); H_(Ia),(Jb) = X_(Ja) X_(Ib).
- The form-factor formula is the referee's R1-12 formula, re-implemented.

Labels: [E] = corpus or verified reference; [C] = computed here; [I] = inference; [S] = speculation.

**Known numbers reproduced before any new number was trusted:**
- sec9 prop:spectral-saddle H-part inertia (1,15,56) [C, o1].
- sec9 thm:eft-vacuum H-part (63,9,0) [C, o1].
- corpus prop:pure, dim L = 5 for rank one and 1 for rank two [C, o4].
- the referee's pi(0) = (2/3)F(0), giving (2/3) ln 2 for the CCvS function [C, o3].
- the referee's lock-escaping cutoff has Delta V < 0 [C, o5].

## 1. Headline

1. **The wall is monotonicity across a one-dimensional orbit space whose two ends are both boundary strata.** [C, high]
   - On the unit sphere of the composite cone, the PS orbit space is the interval delta = det(X^dag X)/(tr X^dag X)^2 in
     [0, 1/4].
   - The SM (rank one) sits at delta = 0. Its PS stabiliser has dimension 12 and its orbit dimension 9.
   - The maximally spread orbit sits at delta = 1/4, with stabiliser 9.
   - Generic points have stabiliser 7.
   - Both ends are isolated in their strata. By Michel's theorem each end is therefore critical for EVERY PS-invariant
     function; numerically the tangential gradient is exactly 0 for random invariant functions.
   - The spectral functional is monotone along the interval: (1-2 delta)^2 at a4, and the referee's R1-12 at all orders. So
     the spectral functional picks the other end.
   - "The SM is on the boundary" is literally true. "What is on the other side" has a precise meaning: the continuation to
     delta < 0.
2. **The six wrong-sign directions are exactly identified.** [C, high]
   - At the rank-one orbit the spectral single trace has fixed-norm Morse index 6 on the cone and 56 on the linear arena
     (15 flat directions there). The sec9 EFT has index 0.
   - The 6 negative directions are exactly the (quark, R-down) = d_R-type components of X.
   - These are the unique negative eigenspace of the J_l charge Q_J = 2T3R - (3/2)(B-L), which is proportional to the SU(5)-
     commuting U(1)_chi. Equivalently, they are the Lambda^4 part of the spinor relative to the pure spinor's complex
     structure: the purity-violating normal directions.
   - Local form of the lock: the slice curvature equals -int_0^M F(v) dv exactly, with M = (m_R/Lambda)^2. Any cutoff with
     F ~ f0 > 0 below the Majorana scale therefore gives six Majorana-scale colour-triplet tachyons about the SM point.
3. **Contour rotation (Gibbons-Hawking-Perry, GHP) does not reach the shape direction: DEAD.** [C, high]
   - The fibre is 10 = V+ + V- = (6,1,1) + (1,2,2).
   - The Majorana shape coordinate S (the sextet, the 2x2 minors of X) is V+-type. Hom_PS(composite, V-) = 0.
   - The one direction the programme rotates, the conformal mode Re H, lies in V- = the bidoublet.
   - Rotating the six slice modes instead would need them to be Krein-negative. No PS-invariant Krein form on H_F can do
     this, because (4,1,2) is irreducible (Schur's lemma).
   - The PS-invariant field-space forms G_mu = ||dH||^2 - mu ||P6 dH||^2 do reach them, but only badly:
     - at mu = 2 the slice modes become null (degenerate) at the SM;
     - for mu > 2 they are ghosts;
     - for mu > 1 the linear arena's pure sextets are ghosts.
4. **By-product: the bidoublet has the SAME Schur problem.** [C, high]
   - tr(Phi^dag Phi)^2 / t^2 = 1 - 2 delta_Phi.
   - The spectral-preferred bidoublet Phi ∝ 1 is exactly the conformal (Re H) direction: custodial, m_u = m_d, as sec7
     already states.
   - The SM-needed rank-one Phi = diag(1,0) is a J-eigen, complex-null combination: conformal + i x (shift along the frame
     axis).
   - So M1(a) and the orientation part of M1(b) are one majorization datum. In both sectors the SM is the "pure/null" end,
     and the spectral trace prefers the maximally non-null end.
5. **Constraint / multiplier: the only way past the wall that does not fight the lock.** [C+I, med]
   - The cone metric does not degenerate at rank one: pullback eigenvalues lie in [2,4]|X|^2 everywhere, and degenerate only
     at the vertex. The orbit-space boundary is a polar-coordinate singularity, not a non-propagating field.
   - S = 0 is Cartan's pure-spinor constraint. On psi = (0, X), the SO(6)-vector part of psi^T C Gamma^A psi is an
     invertible linear image of the minors of X, and the SO(4) part vanishes identically.
   - Its multiplier therefore lives in the (6,1,1) = V+ part of the vector 10. GR's multipliers (lapse, shifts) are V-, so
     the GR analogy fails on type.
   - Imposed as a constraint on the vacuum and on its slice, it removes exactly the six tachyonic directions and leaves
     f0 > 0 and the gauge kinetic terms untouched. It is automatically consistent, because the rank-one stratum is Michel-
     critical.
   - It costs one axiom and gives no prediction. It is the sec9 eta -> infinity limit, which is also the corpus's "order-one
     axiom selects the nu_R line" (sec7 l.200-205) promoted to a constraint.
6. **Maximum entropy is the thermodynamic "other side", and it reproduces the lock.** [C+I, high for the computation]
   - CCvS proved that the spectral action with h(x) = log(1+e^-x) + x/(1+e^x) is an entropy.
   - h(sqrt u) is exactly convex: g'(u) = -1/(8 cosh^2(sqrt u/2)). So the SM is the fixed-norm MAXIMUM of the entropy, and
     the spectral-action principle (minimise) picks the spread end.
   - The reversed principles put the SM at the fixed-norm minimum: maximise S, or minimise the normal-ordered fermion free
     energy -T log Z.
   - But their gauge form factor is negative at every Euclidean q: the lock in thermodynamic form.
   - The full free energy including the Dirac sea sides with the spectral action.
   - A split works on paper: MaxEnt for the FINITE vacuum data at fixed Tr D_F^2, independent Yang-Mills for the gauge
     fields. At a4 the split is exactly P2's Q9: -Tr D^4/64 from -S, and the positive double trace is a soft Jaynes
     constraint.
   - But the split is not derived, and it predicts nothing.
7. **Legendre duality flips nothing: DEAD.** [C+E, high]
   - Conjugates of convex (concave) spectral functions are convex (concave) (Lewis 1996; numerical check).
   - The condensate Sigma = D^-1 is spread when D is spread.
8. **Lee-Wick is not the escape: DEAD.** [C+E, high]
   - Lee-Wick gauge form factors are positive in the Euclidean region; the ghost pole is timelike.
   - The lock needs pi < 0 at Euclidean momenta. For the referee's lock-escaping cutoff, pi vanishes at q* = 5.1e-4, i.e.
     p* ≈ 1.3 m_R. That is a spacelike pole: a tachyon, if the spectral term is the whole gauge kinetic term.
   - It is consistent only if an independent Yang-Mills term outweighs the negative spectral piece. That throws away
     g^2 = pi^2/(2 f0), and the cutoff F becomes a declared function tuned at m_R.
9. **The signature boundary matters.** [I, high]
   - G-compatible complex structures, and hence J/pure-spinor SM strata, exist for fibre signature (6,4) and for the
     observer-Euclideanised (10,0).
   - They do not exist for the monolith's Euclidean (9,1) fibre (the parity argument of corpus prop:32).
   - So on the monolith's signature-change side there is no SM stratum at all. The observer's R_n is the only Wick rotation
     compatible with it.
10. **Ranking of the "other sides".**
    1. Constraint (pure spinor / order-one on the vacuum and its slice).
    2. Finite-entropy MaxEnt split.
    3. Krein or contour rotation of the slice (dead).
    4. Lee-Wick (dead).
    5. Legendre (dead).

    None is a derivation. The decisive calculation for (1) is in section O3.

## 2. Findings

### O-F1. Stratification of the composite cone [C, high]
Statement: the cone is the image of the linear representation X in (4,1,2), modulo X ~ -X. SU(4) x SU(2)_R orbits in
M_{4x2}(C) are labelled by the singular values (s1, s2). On the unit sphere the orbit space is delta in [0, 1/4].

| stratum | delta | stab (su4+su2R) | PS stab | orbit dim | fixed normal slice | Michel |
|---|---|---|---|---|---|---|
| rank one X = c r^T (SM, nu_R line) | 0 | 9 | 12 = SU(3)xSU(2)_LxU(1)_Y | 9 | 0 | isolated, so critical for all invariant f |
| generic | (0, 1/4) | 4 | 7 | 14 | 1 | not isolated |
| maximally spread s1 = s2 | 1/4 | 6 | 9 = SU(2)_L x SU(2)_col x SU(2)_diag | 12 | 0 | isolated, so critical for all invariant f |

Rank one is the same object in three languages [C, o1 + o4]:
- the product X = c ⊗ r;
- the highest-weight orbit of (10,1,3): w w^T with w = c ⊗ r, which is the minimal orbit (CP^3 x CP^1 x phase);
- the pure spinor: dim L_psi = 5 for rank one and 1 for rank two, reproducing corpus sec5 prop:pure.

Evidence: `o1_orbits_output.txt` (O1(a)), `o4_pure_spinor_output.txt`.

Why it matters: "the wall" is not a barrier between two basins. It is monotonicity of the functional along a compact
interval whose ends are both critical orbits.
- The spectral functional is (1-2 delta)^2 at a4 (R1-1) and, at all orders, signed by the gauge form factor (R1-12). It
  is extremal at the two ends only, with the SM end the maximum.
- So a "better potential" is not what is needed: the tree functional is already stationary at the SM. What is needed is
  either the opposite sign or the removal of the interval.

Confirm/refute: done.

### O-F2. Stratification of the linear arena Sym^2(C^8) [C, high]

| point | rank | sextet fraction | PS stab | fixed slice | Michel |
|---|---|---|---|---|---|
| rank-one product w w^T (SM) | 1 | 0 | 12 | 0 | isolated, so critical |
| rank-one entangled, s2 = 0.3 | 1 | 0.08 | 7 | 7 | no |
| rank-one maximally entangled | 1 | 0.25 | 9 | 4 | no |
| cone max-spread point H(X_ms) | 4 | 0.25 | 9 | 4 | no (critical only on the cone) |
| pure sextet, null (decomposable) | 4 | 1 | 12 | 2 | no |
| pure sextet, real (e12+e34)⊗eps | 8 | 1 | **16** (Sp(4) x SU(2) x SU(2), colour broken) | 1 (phase of Pf) | no |
| H = 1_8 (eight equal singular values) | 8 | 0 | 10 | 1 | no |
| generic | 8 | -- | 3 | 53 | no |

Statement:
- The SM orbit is Michel-critical on the linear arena too.
- The maximal-stabiliser stratum there is NOT the SM. It is the real sextet, with stabiliser 16 and colour broken to Sp(4).
- So a "maximal unbroken symmetry" selection rule (Michel's maximal little group) picks the SM only on the cone, where the
  sextet is always null (Plücker: S = x1 ∧ x2).

Evidence: `o1_orbits_output.txt` (O1(b)).

Why it matters: any symmetry-based selection principle must be stated on the cone (the programme's actual fluctuation
image), not on the 80-field EFT arena.

### O-F3. Michel's statement verified numerically [C, high]
Test: six random PS-invariant smooth functions built from 14 invariants, including the holomorphic Pf(S) and det H. The
first run, which used only phase-invariant invariants, was blind to the phase directions; that was fixed.

Ratio |grad tangential to the sphere| / |grad|:

| point | ratio |
|---|---|
| rank one (cone and linear) | 0 exactly |
| cone max-spread | ≤ 1e-9 |
| generic, entangled, sextet and 1_8 points (not isolated) | 1e-4 to 1 |

Evidence: `o1_orbits_output.txt` (O1(c)).

### O-F4. Morse index of the SM orbit, and the local lock [C, high]
Inertia (pos, zero, neg) on the unit sphere:

| functional | linear arena S^71 | cone S^15 |
|---|---|---|
| spectral single trace q = tr(H^dag H)^2 | (0, 15, 56): 9 gauge + 6 accidental flat | (0, 9, 6), eigenvalue -8 (x6) |
| double trace | -- | (0, 15, 0) |
| sec9 shape kappa(t^2-q) + eta\|\|S\|\|^2 | (62, 9, 0) | (6, 9, 0) |

Reproductions: the paper's full-space (1,15,56) and (63,9,0) are reproduced.

The six negative cone directions:
- They lie 100% in the (quark, R-down) components of X, the d_R type.
- There Q_J = 2T3R - (3/2)(B-L) = -3/2. The other components have ν_R: +5/2 and e_R, u_R: +1/2.
- Q_J is proportional to 4T3R - 3(B-L), the U(1) commuting with SU(5): the centre of U(3,2) = stab(J_l) in corpus thm:sm(ii).
- The slice is the Lambda^4 part of the spinor relative to J_l, i.e. the directions normal to the pure-spinor cone. The
  Goldstones are the Lambda^2 part.

**Local lock (NEW):** for V = sum G(m_i) with G'' = F,
- [V(y) - V(0)] / (weight moved off the large eigenvalue) = G'(0) - G'(M) = -int_0^M F, with M = (m_R/Lambda)^2.
- Measured against predicted, to 5 digits:
  - e^-u: -2.9995e-4 vs -2.9996e-4;
  - h: -2.0794e-4 exactly;
  - the referee's lock-escaping cutoff: +4.818e-5, the Li sign, consistent with its pi < 0.

Evidence: `o1_orbits_output.txt` (O1(d)); `o5_local_lock_output.txt`.

Why it matters:
- It pins the wall to six specific colour-triplet scalars and to one number, the average of F below the Majorana scale.
- With F ≈ f0 > 0 these scalars are Majorana-scale tachyons of the spectral fluctuation potential at the SM point.
- Any mechanism that "selects" the SM vacuum without also removing or re-signing these six modes leaves tachyons, which is a
  physical failure.

### O-F5. O2(a) contour rotation: the shape direction is not one the programme rotates [C, high; verdict DEAD]
SU(2)_L x SU(2)_R acts on V- = H by q -> a q b^-1.
- The diagonal SU(2) fixes Re H (the conformal mode) and rotates Im H (the shifts) as a vector.
- SU(2)_R alone maps Re H into Im H, so the conformal mode is not an SU(2)_R singlet.

Intertwiner counts:
- Hom_{su2L+su2R}((1,3), V-) = Hom((1,1), V-) = 0.
- Under the diagonal only, both are 1. That is the type-level match "triplet ~ shifts, singlet ~ conformal".
- Since the fibre is 10 = (6,1,1) + (1,2,2) with V+ = (6,1,1) and V- = (1,2,2) [E: BRIEF, RESULTS_2026-09-18_join JN1], the
  Majorana shape coordinate S in (6,1,1) is V+-type: the half gravity propagates healthily.
- The programme's GHP rotation acts on the conformal factor, a V- direction.

GHP [E]: Gibbons-Hawking-Perry, Nucl. Phys. B138 (1978) 141, rotate the conformal-factor contour to the imaginary axis.
- The justification is specific: the conformal factor makes the Euclidean action unbounded below.
- The Majorana sextet is a positive-kinetic physical scalar (O-F6). Rotating it makes it a ghost.

Orbit-space version of "the other side":
- delta < 0 is reached by y -> i y on the six slice modes. There (1-2 delta)^2 > 1 and the SM becomes the fixed-norm minimum.
- A GHP-type justification needs these modes to be Krein-negative.
- Any PS-commuting H_F weight acts as a scalar on the irreducible (4,1,2) (Schur), so it cannot single them out.
- Moreover the composite's slice fluctuation dH = s (u_R ⊙ e_R) y carries only H_F indices with positive J-grading. So even
  the J_l-graded H_F form does not flip them; only a weight on the COORDINATE X would.
- The PS-invariant field-space form G_mu = ||dH||^2 - mu||P6 dH||^2 (P6 is a PS projector) behaves as follows:
  - positive on the cone for mu < 2;
  - at mu = 2 it is P10 - P6 = the colour swap, which maps the crossed composite to w w^T. The slice modes are then exactly
    NULL at the SM while the metric stays ≥ 0 on the cone: a degenerate, strongly coupled point, the analogue of the
    DeWitt lambda = -1/4;
  - for mu > 2 the slice modes are ghosts;
  - for mu > 1 the linear arena's pure sextets are ghosts.

Evidence: `o2_fibre_constraint_output.txt`.

Verdict: DEAD. mu = 2 is a curiosity [S], not a principle: it is non-single-trace, declared, and degenerate.

### O-F6. The bidoublet is the same Schur problem, and its spectral vacuum is the conformal direction [C, high; I for the reading]
- Phi in M_2(C) = V- ⊗ C. The shape is delta_Phi = |det Phi|^2 / (tr Phi^dag Phi)^2 in [0, 1/4], and the single trace is
  1 - 2 delta_Phi exactly (checked on four points).
- The spectral preference Phi ∝ 1 is Re H: the conformal direction, SU(2)_diag, m_u = m_d, as already stated in sec7
  l.190-196 [E].
- The needed rank-one Phi = diag(1,0) = (1 + sigma3)/2 is conformal + i x the longitudinal (frame-axis) shift. It is a
  complex null vector of det and an eigenvector of J_- (right multiplication by the T3R unit quaternion); Phi ∝ 1 is not.
- So the Majorana shape sign (M1a) and the bidoublet-orientation sign (the rank-one / large tan beta part of M1b) are the same
  majorization datum on two 2-index fields. In both the SM is the J_l-compatible (pure / null) end.
- This explains P2/P4's "one flipped trace gives the right sign for three choices on the minimal arena" [E: P4 R1-5, R2-Q9]
  structurally, rather than by coincidence.
- The portal ((k_L + 3k_R)/8 up vs 0 down) and the (15,2,2) leptoquark degeneracy are extra and are not covered by this
  identity.

### O-F7. O2(b) constraint / multiplier [C for the geometry and the purity identity; I for the principle; overall med]
Kinetic metric:
- The pullback metric Re tr(dH^dag dH) on X-space has eigenvalues in [2|X|^2, 4|X|^2] at every tested cone point, including
  rank one and s2/s1 = 1e-3.
- It degenerates only at the vertex X = 0.
- The sextet kinetic form ||P6 dH||^2 has rank 6 at rank one, lives exactly on the d_R slice, and has weight 1/2 of the slice
  metric.
- dS = s dy + O(y). S propagates at the SM stratum. The orbit-space coordinate delta ~ |y|^2/s^2 has induced metric
  ~ s^2 d delta^2 / (4 delta), a polar-coordinate singularity. So "the boundary" of the orbit space is not a place where
  anything stops propagating.

Purity identity:
- For psi = (0, X) in one Weyl block of Spin(10) = Spin(6) x Spin(4), the symmetric bilinear beta^A = psi^T C Gamma^A psi has
  SO(4) components identically 0.
- Its SO(6) components are an invertible linear image (rank 6, residual 3e-15) of the six 2x2 minors of X, i.e. of S.
- dim L_psi = 5 iff rank one.
- So S = 0 is exactly Cartan's pure-spinor constraint.
- A multiplier imposing it transforms in the (6,1,1) ⊂ 10 = V+.

GR analogy:
- GR's multipliers (lapse, shift) are V- = (1,2,2)-type. The spatial (V+) components propagate. The analogy therefore
  fails on type [C + E].
- If anything, GR's structure would make the (1,2,2) (L-R, Dirac-type) bilinear constrained, not the Majorana sextet [I].

The principle as it stands [I]:
- "The Majorana vacuum and its normal slice are restricted to the pure (rank-one) stratum". This is a gauged nonlinear sigma
  model on the Segre cone, X = c ⊗ r.
- It is equivalent to the sec9 eta -> infinity limit.
- Its natural NCG reading is the corpus's claim that the nu_R vacuum is where the first-order condition is restored (sec7
  l.200-205, citing CCvS 2013). That claim is NOT verified here: the CCvS abstracts (arXiv:1304.8050, JHEP 1311 (2013) 132;
  arXiv:1304.7583, J. Geom. Phys. 73 (2013) 222) do not state it, and the body was not read.

Consistency:
- The stratum is PS-invariant and Michel-critical. So the constrained vacuum is also a stationary point of the unconstrained
  spectral action, and the constraint does not fight the dynamics at first order.
- It removes exactly the six Morse-negative (tachyonic) modes of O-F4.
- It keeps f0 > 0, the healthy gauge kinetic terms and g^2 = pi^2/(2 f0).
- It is the only mechanism found that crosses the wall without reversing any sign, so the lock is simply not engaged.

Costs:
- one axiom, replacing the sec9 eta/kappa sign on the cone;
- six real scalars fewer;
- no prediction;
- M1(b) is not covered. In CCM with order one the doublet is quaternionic (delta_Phi = 1/4, custodial), so the PS Yukawa
  and portal issues remain.

### O-F8. O2(c) maximum entropy, free energy, KMS, Legendre [C for all tables; E for CCvS/Lewis; I for the readings]
The entropy function:
- h(x) = log 2 - x^2/8 + x^4/64 - x^6/576 + .... BRIEF3 fact 9 prints x^4/192; the correct coefficient is 1/64.
- h'(x) = -x/(4 cosh^2(x/2)).
- g(u) = h(sqrt u) has g'(u) = -1/(8 cosh^2(sqrt u/2)) and g'' > 0 on [1e-4, 316]. So Tr_{H_F} h(D_F/Lambda) is Schur-convex.
  In 4D, G'' = h > 0 as well.
- CCvS [E: arXiv:1809.02944, Commun. Math. Phys. 373 (2019) 457]: the spectral action with this universal function is the von
  Neumann entropy of the second-quantised state of the spectral triple. The abstract says nothing about maximising or
  minimising.

Cone at fixed ||H||, for ||H||/Lambda = 0.5, 2 and 6 (all three agree):

| functional | SM (rank one) is the fixed-norm | gauge form factor |
|---|---|---|
| S = Tr h (spectral action with h) | MAXIMUM | pi > 0 at all q; pi(0) = (2/3) ln 2 = 0.4621 ✓ |
| -S (maximum-entropy principle) | MINIMUM | pi < 0 at all q |
| F_th = -Tr log(1+e^-\|D\|) (normal-ordered free energy) | MINIMUM | pi < 0 at all q |
| F_full = -Tr log(2 cosh(\|D\|/2)) (with Dirac-sea zero point) | MAXIMUM | (zero point dominates) |
| Gamma_E = -Tr log\|D\| (Grassmann determinant) | MAXIMUM | (lock side) |

Readings [I]:
- The "other side of the wall" has an exact thermodynamic meaning: the spectral-action principle minimises a quantity CCvS
  proved to be an entropy.
- Under the thermodynamic principles the SM is selected: maximise S, or minimise the normal-ordered F.
  - The Dirac sea (zero-point) energy is what puts the physical fermion free energy on the lock side.
  - That is the same fermion-loop Schur-convexity as BRIEF2 item 1.
- Applied to D including gauge fluctuations, both principles flip the gauge kinetic sign. The entropy grows with |F|^2, so
  e^{+S} drives field strengths up. This is the lock (R1-12) with F -> -h.

The split [I]:
- MaxEnt / Jaynes for the finite vacuum data at fixed Tr D_F^2, using the FINITE entropy Tr_{H_F} h(D_F/Lambda), which
  contains no gauge field.
- Independent Yang-Mills and least action for spacetime fields.
- This escapes the lock.
- At a4 it is P2's Q9 exactly: -S_F = const + Tr D^2/(8 Lambda^2) - Tr D^4/(64 Lambda^4), and the positive double trace
  c2 (Tr D^2 - c)^2 is the soft form of the Jaynes constraint. So Q9 has a thermodynamic reading.

Why the split does not become a supplier:
- (i) Nothing in CCvS or in the programme derives the split. Their entropy is of the full D.
- (ii) The fluctuation potential must also be -S_F. Otherwise the vacuum is a Michel-critical MAXIMUM of the spectral
  fluctuation potential, with six tachyons (O-F4).
- (iii) A hard constraint freezes the radial mode, which leaves no physical Higgs boson. A soft constraint makes c2 free, so
  there is no prediction.
- (iv) It inherits Q9's general-arena leptoquark degeneracy (P4 R2-Q9.1) unless the full h breaks it (untested).

KMS / Connes-Rovelli thermal time: this supplies the state given D (the modular flow), not a principle selecting D [I].

Legendre [C+E]:
- The concave conjugate of W = sum log lambda_i is sum(1 + log sigma_i). This was checked numerically to 1e-6, and it is
  again Schur-concave.
- Generally the Fenchel conjugate of a convex spectral function is the convex spectral function of the conjugate (Lewis,
  SIAM J. Optim. 6 (1996) 164).
- Convexity is preserved, not flipped. The dual variable Sigma = D^-1 is spread iff D is.
- Verdict: DEAD.

### O-F9. O2(d) Lee-Wick versus the lock's escape [C + E; verdict DEAD]
- Grinstein-O'Connell-Wise, "The Lee-Wick standard model" [E: arXiv:0704.1845, PRD 77 (2008) 025012]: higher-derivative
  operators, removable by auxiliary fields, with unitarity kept at the cost of the usual analyticity.
- The explicit LW kinetic function 1 - p^2/M^2 is standard and is not verified in the body this session. Its Euclidean form
  1 + p_E^2/M^2 > 0 everywhere, with the ghost pole timelike.
- The lock requires the spectral form factor to be negative at EUCLIDEAN momenta p^2 ≤ 4 M Lambda^2.
- For the referee's lock-escaping cutoff F = (1-u/1e-4) e^{-u/3e-4}:
  - pi(0) = 0.667;
  - pi vanishes at q* = 5.1e-4, i.e. p* ≈ 1.3 m_R for M = 3e-4;
  - pi_min = -0.479.
- If the spectral term is the whole gauge kinetic term, q pi(q) = 0 at a Euclidean point means a pole at spacelike momentum: a
  tachyonic vector. That is worse than LW and is not LW.
- It is consistent only if an independent Yang-Mills term dominates: Z_YM > |pi_min| = 0.479 in these units, i.e. 72% of the
  spectral pi(0) = 0.667.
  - This is allowed in the separated reading, and Delta V is unchanged.
  - But the spectral action then no longer supplies the gauge couplings.
  - F becomes a declared sign-changing function whose structure scale sits at m_R (P4's "relabelling").
- The only physical source of a negative Euclidean vacuum-polarisation contribution is antiscreening gauge-boson loops.
  - Their Coleman-Weinberg shape is Li-directed (P1 2.3: tr M_V^4 = (33,-88,64)).
  - But it is loop-sized, and Stages D-F / P2 find no crossing [E].

Verdict: DEAD as a principle.

### O-F10. Signature boundary: which Wick rotations keep the SM stratum [I, high; E for ingredients]
- Corpus sec5 prop:32: a G-compatible complex structure forces the signature (2r, 2s).
- The monolith's Euclidean sector has fibre signature (9,1) and structure group SO(9,1) [E: monolith l.12371-12388,
  l.15024-15042, l.21380-21424]. It therefore admits NO G-compatible J.
- Hence it has no J-type (pure-spinor, U(3)xU(2)) stratum and no kinematic SM (thm:sm is stab(R) ∩ stab(J_l)).
- The observer's Euclideanisation R_n (D_E = chi_- D_L; Q_E = |G| of signature (10,0)) does admit such J (U(5) ⊃ U(3)xU(2)).
- Reading for Q3: the monolith's signature-change boundary and the observer's finite Wick rotation are not the same boundary.
  - Only the second is compatible with the SM stratum.
  - Any "other side of the wall" reached through the monolith's (9,1) signature change has no SM vacuum to select.

Cheap check: none needed; this is a parity argument on (9,1).

### O-F11. Input dependency graph from the orbit lens (Q1 contribution) [C+I]
Edges found:
- **M1(a) Majorana shape sign = bidoublet orientation sign (rank one / large tan beta).** Same Schur function, and the same
  J_l-null end is the SM end (O-F6) [C].
- **M1(a) = the finite Krein-form choice restricted to the slice.** The sign of the J_l grading is exactly the slice sign
  (O-F4) [C]. The two inputs coincide only through a J-dependent, non-PS-invariant Krein form on the coordinate X, i.e. only if
  J is dynamical. In the separated reading J is a gauge label, so the edge is conditional [I].
- **M1(a) = the observer J_l.** Purity is J-compatibility. The kinematic core already supplies which stratum (thm:sm); the
  dynamical sign is the separate datum [I].
- **M1(a) ↔ m_R/Lambda through the local lock.** The slice curvature is -int_0^{(m_R/Lambda)^2} F (O-F4) [C]. A sign-changing
  F ties the flip to m_R (relabelling, P4).
- **Wick rotation ↔ SM stratum.** Only the observer's (10,0) Euclideanisation keeps it (O-F10) [I].

No edge found to N_gen, to lambda = -1/2 beyond lambda < -1/4 giving (6,4), or to the PQ breaking.

## O3. Verdict and the one deciding calculation

Every candidate "other side" either reverses the sign of the SM's position in the orbit-space interval, or removes the
interval.

**Sign reversals:**
- contour rotation, Krein weighting of the slice, MaxEnt, normal-ordered free energy, a negative-form-factor cutoff.
- Each engages the lock unless the gauge sector is taken out of the same functional. Taking it out costs an underived split, or
  ghosts, or a declared function.
- Legendre duality does not reverse anything.

**Removal:** restricting the vacuum and its normal slice to the pure / rank-one stratum.
- It leaves every sign and f0 as they are, and it is automatically consistent (Michel criticality).
- It removes exactly the six tachyonic d_R-type modes. It is the only mechanism found that does not collide with the lock.

**Ranking:**
1. **Pure-spinor / order-one constraint on the Majorana vacuum and its slice** (O-F7).
   - Most promising.
   - Cost: one axiom (it replaces the sec9 cone sign), six scalars fewer, no prediction, M1(b) not covered.
   - Label: I, confidence med.
2. **Finite-entropy MaxEnt split** (O-F8).
   - Gives a thermodynamic reading of Q9 and covers M1(a) and the bidoublet orientation with one principle and a fixed
     function.
   - Cost: an underived split between finite and spacetime variables, no prediction, and the Q9 leptoquark degeneracy
     untested at full h.
   - Label: I, confidence low-med.
3. Krein or contour rotation of the slice (O-F5): dead.
4. Lee-Wick (O-F9): dead.
5. Legendre duality (O-F8): dead.

**Deciding calculation for (1)** (hours, on the corpus finite-triple machinery, `SR\scripts\fst_check*.py`, copies in
`stage2\cle\`):
- On the corpus's PS finite triple, evaluate the first-order defect
  min over u in U(A_PS) of || [[D_F(X), a], J (u b u^*) J^-1] || for a, b in A_SM,
  as a function of the cone coordinate delta.
- Also evaluate the order-one-compatible fluctuation directions at the SM point.
- It is decisive if the defect vanishes iff delta = 0, and if the compatible directions at the SM point are exactly the
  9 Goldstones + 1 radial (excluding the six d_R-type slice modes). Then "order one on the vacuum stratum and its slice" is a
  PS-covariant restatement of the Majorana-shape sign as an NCG axiom, with the kinetic and gauge sectors untouched.
- If the defect is nonzero on part of the rank-one stratum, or zero on some delta > 0, the constraint route has no NCG
  justification and reduces to declaring eta -> infinity.

**Deciding calculation for (2):**
- -Tr h(D_F/Lambda) at fixed Tr D_F^2 on the (1+15,2,2) + Sym^2 arena, along P4's singlet and leptoquark rays.
- If the full h (not a4) splits them in the singlet's favour, the MaxEnt split beats Q9. If not, it is Q9 with a
  thermodynamic label.

## 3. Not done / caveats
- The first-order-restoration claim (sec7 l.200-205) is not verified against the CCvS body; the abstracts do not state it.
  The deciding calculation above was not run.
- The MaxEnt potential was tested only on the Majorana cone, at the level of the fixed-norm shape. Not tested:
  - the (15,2,2) leptoquark degeneracy;
  - the portal;
  - the RG with a hard constraint.
- The Lee-Wick kinetic function was used in its standard form. The GOW body was not read; the abstract was verified.
- Michel's theorem reference [E: L. Michel, C. R. Acad. Sci. Paris 272 (1971) 433, bibliographic record seen via search]. The
  criterion was applied in its local Lie-algebra form: the fixed normal slice of the identity component. The numerical
  gradient test is the independent check.
- O-F10 uses corpus prop:32 and the monolith's stated (9,1). I did not re-read the monolith text beyond grep hits.
- The J_l-graded Krein form on the coordinate X (O-F4/O-F11) was not built as a gauge-covariant field-dependent metric; its
  existence near rank one is argued, not constructed [S].
- The Krein-sector physics proper (reading A's chi_- Sigma ghost and so on) belongs to the K lens and is not repeated here.
