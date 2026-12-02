# A1 -- Internal lens: results already in hand whose implications were never drawn (2026-09-22)

SR = `<repo>\spectral_route_2026-09`. PA = `SR\paper_reading_A`.
Scratch scripts (this agent, run with the Codex 3.12 interpreter, nothing in the repo touched):
`scratchpad\missing\a1_frame_chain.py` (+`_output.txt`), `a1_lorentz_invariant_forms.py` (+`_output.txt`),
`a1_helicity_patterns.py` (+`_output.txt`). Basis: V = Sym^2(R^{1,3}), eta mostly-minus, G_{-1/2}, adapted
G-orthonormal basis V+ = {h11-h22, h12, h13, h23, axial shear, lapse-like}, V- = {shift_x, shift_y, shift_z, conformal = eta/2}, axis u = e_z.

Labels: [E] established in the corpus (locator given); [C] computed here (script given); [I] my inference; [S] speculation.

## 1. Headline

1. **The hypothesis mostly holds, but only for directions.** [E+C] Every direction the PS -> SM breaking uses comes from frame data. An observer n gives R_n, hence PS, chi_- (the finite Krein form), the finite Wick rotation, and the base Wick-rotation time. An axis u gives J_u, U(3)xU(2), the Majorana S^2 slot, the frame's Q, and the neutral Higgs plane. What is **not** frame data is the one dynamical datum that has failed every test: whether the bidoublet vev and the Majorana line both line up with the same frame. The tree potential and the RG flow both prefer them misaligned.
2. **The internal chain is not the image of SO(1,3) > SO(3) > SO(2).** [C] SO(3)_n sits in PS as the principal SU(2) of SU(4) (4 = spin 3/2; 6 = 5+1) times SU(2)_diag (4 = 3+1). Its commutant is 0 in ps and so(1,1) in so(6,4). The commutant of SO(2)_u in ps is the Cartan 5-torus. The internal groups are the **stabilisers of the polar parts** of the frame data: R_n is a reflection, and J_u is the sign of L_u plus two orientation signs. They are not commutants. With the corpus's positive-helicity convention, SO(2)_u is not even inside the SM: tr_C(L_u) = 4i against tr_C(J_u) = 5i, so the frame rotation acts on the nu_R pure spinor with weight 2.
3. **A missed selection rule.** [C] In every orientation class, including the nu_R sector, exactly 2 of the 8 L_u-invariant compatible J (related by u -> -u) make the frame rotation an SM element (tr_C L_u = 0). For those, L_u = -Q_em + (colour Cartan) on the metric modes. That is the "Q_em + C" formula the corpus first wrote in FO4 and then withdrew. The rule "the vacuum is invariant under the framed observer's residual isotropy" fixes the helicity convention, so it stops being an input.
4. **Vertical Lorentz invariance is a vacuum selection rule the corpus never applied.** [C] In the representation where Lorentz acts on V (the Y^14 / charged-graviton reading):
   - the only Lorentz-invariant 10-direction is the conformal mode. Its stabiliser is SU(4) x SU(2)_diag, so colour and charge are kept.
   - the only Lorentz-invariant directions in Lambda^4 V (210) and Lambda^5 V (one complex line of the 126) break PS down to the image of SO(3)_n. They break colour completely.
   - so an SM vacuum in 10+126 must break the vertical Lorentz group, to Z2 or to SO(2)_u. The framed observer is the order parameter of that breaking, not a convenience.
5. **The Higgs slot is GR's non-propagating sector.** [I] V- is 3 shifts (GR multipliers) plus the conformal mode (constrained, wrong sign). All of GR's physical content (the TT helicity-2 plane) sits in V+. With a vev along the conformal mode (the unique Lorentz-invariant V- direction):
   - the three eaten Goldstones are the three shifts, with frame charges +1, -1, 0 (W+, W-, Z);
   - the physical Higgs boson is the conformal mode.

   "Shifts are gauge in GR" maps onto "Goldstones are eaten". The corpus drew the sign coincidence (join verdict 1), not this.
6. **The ghost-bidoublet problem of design_report 4B is solved by the datum the programme already uses.** [I] The kinetic form Q_E = G(R_n., .) is positive on all ten directions and PS-invariant, and it is exactly the GHP way out that design_report 4B lists. [S] If the potential keeps the SO(6,4)-invariant G(q,q), the bidoublet mass term comes out tachyonic and the sextet mass positive, both fixed by the DeWitt sign.
7. **The observer "no deterministic evolution" and "singular isotropic limit" results belong to one ansatz.** [E] Both come from the shear-map action, which has no observer kinetic term (D2) and normalises s/|s| (D3). They say nothing about a physical observer field. Candidate 4 was parked as "requires a derived action". Gate 603 means no observer action can ever be derived, and the audit already accepts declared functionals. So that reason does not single out candidate 4. The natural declared form is an Einstein-aether-type unit timelike field, and a twisting one: its vorticity supplies the axis u, so a khronon (zero vorticity) cannot supply the SM.
8. **The inputs collapse.** [I] λ = -1/2, beta_F = chi_-, the finite Wick rotation, the base Wick time and the polarisation are one datum: n together with Einstein-Hilbert. J, the Majorana slot, the nu_R sector, the orientation classes, the order-one-selected nu_R direction, rank one, and "neutral bidoublet" are u plus one Z2 convention. Alignment, "which doublet is light" and "neutral bidoublet" are **one** relative-orientation datum, the same quartic term (D1/D2).
9. **The congruence dictionary read literally: expansion is colour-charged.** [C] V+ = 6 of SO(6) = 3 + 3bar has no colour singlet. So shear AND the lapse-like part of expansion break colour. An FRW comoving congruence has SM-stabiliser dimension 4, with SU(3) -> SU(2). Only shifts and the conformal mode are colour-safe. Only S = 0 (Killing congruences) keeps the full SM or PS. This is a clean reductio: in any expanding universe, PS cannot act on the metric's own fibre.
10. **Never followed up:** [E] the (6,2,2) polarisation sigma model (NOTE_2026-09-17 route (i)/rank 4, never computed); Q1's open cubic-vertex question; the Q4 corollary that Euclideanisability cuts the 24-dimensional polarisation target down to the 3-dimensional observer hyperboloid H^3, the aether target.

## 2. Findings

### F1. What actually does the work at each positive step (Q1, first part)
Statement. For each positive result, the load-bearing input:

| Step | What does the work | Locator |
|---|---|---|
| PS at λ = -1/2 | (a) inertia (6,4) (λ < -1/4), so any polarisation has stabiliser so(6)+so(4); (b) the observer n, via Wick rotation w.r.t. n plus the GHP flip; (c) λ = -1/2 is needed only so that this physical Euclideanisation is an involution at all. The (h00, s) block has trace 2+4λ and det 1+4λ, with eigenvalues ±1 only at λ = -1/2 | RESULTS_2026-09-18_qg_tests.md Q1.2-Q1.4 and post-run addendum (l.52-60); PROMOTION_MEMO_2026-09-18.md prop:euclid row |
| type (3,2) complex structure | inertia (6,4) alone (3 = 6/2, 2 = 4/2) | PA\sec5_sm.tex prop:32, l.8-29 |
| weak J_- and the Majorana axis | V- = R.g ⊕ {h_0i} ≅ ℍ (conformal = real part, shifts = imaginary): compatible complex structures on V- = unit imaginary quaternions = oriented spatial axes | RESULTS_2026-09-18_framed_observer.md FO1; PA\sec5_sm.tex prop:framed (i) |
| colour J_+ | the helicity planes of L_u on V+ (2, 1, 0) plus one orientation sign | FO2, FO3; prop:framed (ii)-(iii) |
| nu_R sector | the two zero-helicity-plane signs = the orientation classes | FO3 l.39 |
| SM (12) from U(3)xU(2) (13) | fixing the vector l, i.e. the phase of the pure spinor: SM = s(u(3)+u(2)) = the complex-traceless part | PA\sec5_sm.tex thm:sm(iii), cor:breaking; confirmed by dim 13 / 12 [C] |
| finite Wick rotation | chi_- = Gamma6..Gamma9 = the Pin lift of R_n | RESULTS_2026-09-18_finite_wick_rotation.md W1, W4; PA\sec4_lorentzian.tex prop:wick |
| alignment term | NOT frame data: one tree quartic 2 g_U^2 w^2 (\|d_up\|^2 κ_u^2 + \|d_dn\|^2 κ_d^2) coupling the Majorana amplitude w to the bidoublet vev | RESULTS_2026-09-18_alignment_doublet_identity.md D1/D2; PA\sec7_spectral.tex sec:align l.212-229 |

Label: established (table entries), inference (the "what does the work" reading).
Why it matters. The hypothesis "all PS -> SM breaking data are observer data" is true for every kinematic step. It fails at exactly one step, the alignment term, which is dynamics. So the walls are not scattered. They concentrate on one question: does a single frame orient BOTH condensates?
Confirm/refute cheaply: already confirmed by the listed certificates; the reading is bookkeeping.
Confidence: high.

### F2. The internal chain is a chain of stabilisers of polar parts, not the image of the frame chain (Q1, group theory)
Statement.
- (i) SO(3)_n acts on V+ = 5 + 1 (spin 2 + spin 0) and on V- = 3 + 1 (spin 1 + spin 0) [C, Casimir 6 x5, 0; 2 x3, 0].
  - In SU(4) = Spin(6) it is the principal SU(2): 4 = spin 3/2, since Lambda^2(3/2) = 2 + 0 = 5 + 1.
  - In SU(2)_L x SU(2)_R it is SU(2)_diag.
  - Neither factor lies in SU(3)_c x U(1)_{B-L} or SU(2)_L x U(1)_R.
- (ii) Commutants [C]:
  - of so(3)_n: 0 in ps, 1 in so(6,4) (the so(1,1) boost of the lapse-like/conformal plane, i.e. the one-parameter family of SO(3)-invariant polarisations in Q4.2);
  - of so(1,3) in so(6,4): 0;
  - of L_u in ps: 5 (the Cartan torus).

  So the SM (12) is not the commutant of any frame data.
- (iii) What the SM is: the stabiliser of the polar part of the frame data.
  - PS = Stab(R_n), with R_n the involution attached to n.
  - U(3)xU(2) = Stab(J_u), with J_u = L_u |L_u|^{-1} on the nonzero-helicity planes plus a 90° rotation with an orientation sign on each zero-helicity plane.
  - SM = the complex-traceless part.

  Each polar part forgets magnitudes (helicity 2 vs 1). That is why the internal stabiliser is so much larger than the spacetime stabiliser (21 vs 3, 13 vs 1).
- (iv) Equivariance does give a parallel chain.
  - The frame stabilisers sit inside the internal ones: SO(3)_n ⊂ PS, SO(2)_u ⊂ U(3)xU(2) [C: so3_n ∩ stab(J) = span(L_u)].
  - The last step, SM from U(3)xU(2) (fixing the phase of l), corresponds to one more frame datum. l has L_u-weight 2, so its phase is the choice of a transverse line [e1] mod ±, and the frame chain SO(3) > SO(2) > Z2 maps to PS > U(3)xU(2) > SM [I].
- (v) With the corpus's positive-helicity J, L_u lies in u(3)+u(2) but not in the SM: tr_C(L_u) = 4i, tr_C(J_u) = 5i [C], so L_u = (4/5) J_u + (SM element). This matches the corrected PA\sec5_sm.tex eq:framedcharges, L_u = Q - 2B + C: the -2(B-L) piece is broken by the Majorana condensate.

  Consequence: in any reading where L_u acts on the internal space, the framed-observer nu_R vacuum is not invariant under rotations about its own axis. Only rotation by π survives, and l(x)l has L_u-weight 4.

Label: (i)-(ii), (v) computed; (iii)-(iv) inference.
Why it matters.
- "Is the SM group the image of the observer's residual symmetry?" gets a precise No: it is the stabiliser of a derived object.
- Dimensions are forced by the (6,4) inertia, not by coincidence (prop:32).
- Any dynamics must therefore produce the polar parts (R_n, J_u), not merely a frame. Polar parts are exactly what the Goldstone manifolds SO(6,4)/PS (24) and CP^3 x S^2 (8) parametrise (NOTE_2026-09-17 §2(i)-(ii)).

Confirm/refute: `a1_frame_chain_output.txt`. To make the spin-3/2 claim numerical, run a spinor-level check with the SR Clifford basis.
Confidence: high for the group theory; medium for the [e1] reading of the phase (it assumes a spin frame fixes the spinor phase equivariantly).

### F3. A symmetric-vacuum rule selects a framed J different from the corpus's positive-helicity choice (new)
Statement. [C, `a1_helicity_patterns_output.txt`]
- Of the 32 L_u-invariant compatible complex structures commuting with R_n, each orientation class (hence the nu_R sector) contains 8.
- Exactly two per class have tr_C(L_u) = 0: helicity signs (+,-,-) or (-,+,+) on the (hel-2, hel-1 of V+, hel-1 of V-) planes. The two are related by u -> -u.
- For them L_u lies in s(u(3)+u(2)), the frame rotation is an unbroken SM generator, and the nu_R pure spinor is SO(2)_u-invariant.
- On (V, J') the complex eigenvalues of L_u are (2, -1, 0) on C^3 and (-1, 0) on C^2. So L_u = -Y - T3 + (colour Cartan) = -Q_em + C'.
- The corpus's positive-helicity structure has tr_C(L_u) = 4i in every class, the maximal violation.
- The FO4 frozen block's first draft wrote "L_u = Q_em + C" and "corrected" it because 2+1+0 = 3 (RESULTS_2026-09-18_framed_observer.md l.17). That formula is exactly realised, up to the sign convention of Q, by the isotropy-compatible J'.
- All such J' are PS-conjugate to the corpus's J within the class (PA\sec5_sm.tex cor:breaking), so internal physics is unchanged. Only the frame-to-internal dictionary changes.

Label: computed (existence, uniqueness up to u -> -u); inference (reading as a selection principle).
Why it matters.
- It converts the "helicity convention" input into a consequence of a natural principle: the vacuum is as symmetric as the frame, i.e. the frame's residual isotropy is contained in the unbroken gauge group.
- It restores a charge dictionary (rotation about the axis = minus electric charge plus colour Cartan) of the kind the promotion memo withdrew (PROMOTION_MEMO_2026-09-18.md prop:framed row).

Confirm/refute cheaply: rerun `SR\scripts\framed_observer.py` logic (a copy in the scratchpad) with the (+,-,-) helicity pattern. Check that the pure-spinor stabilisers are (13, 12), that l lies in the nu_R sector, and that ρ(L_u) l = 0 at the spinor level. My check used Pfaffian classes (FO3 identifies zero-plane signs with orientation classes) and the tr_C weight rule, not explicit spinors.
Confidence: medium-high.

### F4. Vertical Lorentz invariance as a vacuum selection rule: the SM vacuum must break it (new)
Statement. [C, `a1_lorentz_invariant_forms_output.txt`] Let Lorentz act on V by congruence (as it does on the vertical tangent of Y^14, and as the join/curvature results use: PA\sec7c_join.tex prop:curv).
- Lambda^1 V (the 10): one Lorentz invariant, the conformal mode. Its ps-stabiliser has dim 18 = so(6)+so(3)_diag, and its SM-stabiliser 9 (colour and Q_frame kept).
- Lambda^4 V (210): one invariant, ps-stabiliser dim 3 (the image of SO(3)_n), SM-stabiliser 0.
- Lambda^5 V: 2 real invariants. The Hodge star squares to -1 on them, so they form one complex line in the 126 and its conjugate. ps-stabiliser dim 3, SM 0.
- Adjoint 45: no invariant (the commutant of so(1,3) is 0).

Hence, if PS acts on the vertical fibre, a Lorentz-invariant condensate in 10+126+210+45 can at most:
- give the custodial conformal 10-vev, and/or
- break PS to the rotation image (colour destroyed).

The SM vacuum (a pure-spinor l(x)l in the 126) is not even SO(2)_u-invariant for the positive-helicity J (F2 v). For J' (F3) it is SO(2)_u-invariant but still boost- and SO(3)-breaking.

Label: computed; inference for the physical reading.
Why it matters.
- This is the charged-graviton fact (design_report Fact 2) turned into a vacuum statement. In the vertical reading, the SM phase IS spontaneous breaking of vertical Lorentz invariance, and the framed observer (n, u) is its order parameter.
- Either the frame is a physical Lorentz-breaking field (then it is candidate 4), or PS lives on a separate bundle (the honest theory). In the second case the frame is only a gauge-slice label and can never select the vacuum.
- The corpus treats the framed observer as "a kinematic datum" (FO verdict l.49) without facing this dichotomy.

Confirm/refute: already computed. Next cheap step: decompose the Lorentz-invariant 126 line under PS and name its components.
Confidence: high (computation); medium (interpretive dichotomy).

### F5. Status of the observer; the D2/D3 walls are ansatz-specific; candidate 4 was set aside for a reason that does not hold (Q2)
Statement.
- (a) The "no deterministic evolution" result [E: RESULTS_2026-09-18_core_and_shear_followup.md D2, l.160-174; PA\sec7c_join.tex l.165-173] is for the action S_EH + λ(y*ω_S4 - vol) + τ(g(n,n)-1). There, "there is no pure observer quadratic kinetic term from this constraint". The underdetermination is the absence of any observer kinetic term, not a property of observer fields.
- (b) The singular isotropic limit [E: D3, l.176-180; PA\sec7c_join.tex l.175-180] comes from normalising y = s/|s|, which is specific to the colour-quantum = unit-shear identification. R_n and J_u are smooth functions of (n, u) everywhere on H^3 x S^2 [I]. A physical observer field has no such singularity; FRW is simply ω = 0, S ∈ span(lapse, conformal).
- (c) Candidate 4 was ranked "requires a derived action -- not calculable now" [E: CANDIDATES_2026-09-22.md l.12].
  - By Gate 603 (brief; "no natural observer" from metric jets) no observer action can be derived from the metric. The requirement can never be met, so it is not a candidate-specific obstruction.
  - The audit's own conclusion already accepts a declared bosonic functional for the vacuum [E: PA\sec8_status.tex l.192-201].
  - So candidate 4 should be re-ranked as "declared action, calculable".
- (d) The declared form suggested by the corpus's own objects.
  - The observer target is the hyperboloid H^3 = SO(1,3)/SO(3) (the Lorentz orbit of R_n, dim 3: Q1.4; Q4.4 kernel = 3 boosts + 2 scalings).
  - That is the target of a unit timelike vector field: Einstein-aether, Jacobson & Mattingly, "Gravity with a dynamical preferred frame", arXiv:gr-qc/0007031, Phys. Rev. D 64, 024028 (2001) [verified].
  - The hypersurface-orthogonal variant is the khronon of Blas, Pujolas & Sibiryakov, arXiv:0909.3525, Phys. Rev. Lett. 104, 181302 (2010) [verified].
- (e) [I] The axis need not be a second field.
  - The vorticity tensor ω_μν of the congruence is an element of so(3)_n. Its fibre image is ρ_V(ω) = |ω| L_{ω̂}, and the polar part of ρ_V(ω) is J_{ω̂}.
  - So a twisting observer field supplies (n, u = ω̂), i.e. PS and J, from one field. The dictionary's "vorticity -> nothing" (JN3) only concerns the symmetric part S.
  - Corollary: a khronon/foliation normal (ω = 0) can supply PS but never the SM complex structure. That is a sharp discriminator between the two literature options.
  - Hedgehogs of the axis field (π_2(S^2) = Z) would be SU(2)_R -> U(1)_R monopole-like defects [S].

Label: (a)-(c) established + inference; (d) literature verified; (e) inference / speculation.
Why it matters. It reopens the one route aimed at the one datum that fails (F1: alignment). If both condensates are built from the same (n, ω̂), alignment becomes kinematic, and the dynamical question moves to the aether sector. That sector has its own, well-studied, constraints.
Confirm/refute cheaply:
- write an aether kinetic term for n plus PS-covariant couplings of the Higgs through Q_{E,n} (F7);
- count modes and check whether the (6,2,2) Goldstones not in the observer orbit are lifted;
- one day of symbolic work.

Confidence: high for (a)-(c); medium for (e).

### F6. Inputs counted more than once: the reduced list (Q3)
Statement. The inventory [E: PA\main.tex l.57-72 \InputInventory, \InputConventions; RESEARCH_HANDOFF_2026-09-21_independent_audit.md l.49-55; PA\sec7_spectral.tex l.192-205 (three vacuum choices)] lists as separate: framework; framed observer + helicity/orientation conventions; CC form of D_F; families; Yukawas; cutoff moments; vacuum prescription (which doublet is light; rank-one neutral bidoublet; the nu_R direction via order-one); Euclidean spacetime spectral action; Assumption A (reading (6,6)); and implicitly AX-LAMBDA and the Majorana sector. Identifications:

| Items | Same datum because | Evidence |
|---|---|---|
| AX-LAMBDA (λ = -1/2), "the polarisation", Einstein-Hilbert | the gauge-fixed linearised EH form is ½k^2 G_{-1/2}; the polarisation is its Euclideanisation, which is an involution only at λ = -1/2 | join JN1(a) l.29; qg_tests Q1 addendum l.60 |
| beta_F = chi_-, finite Wick rotation, base Wick rotation | chi_- = Pin lift of R_n (W1); the base rotation in Q1 is t -> iτ w.r.t. the same n; beta_F = chi_- is also forced by kinetic definiteness | finite_wick_rotation W1/W4; qg_tests Q1 setting l.11; PA\sec4_lorentzian.tex thm:physical(b) |
| framed-observer axis, J_-, Majorana slot (S^2), nu_R vs e_R | J_- ↔ oriented axis; nu_R ↔ +u, e_R ↔ -u | FO1, FO5; PA\sec5_sm.tex remark l.242-253 |
| order-one-selected nu_R direction, rank one, pure spinor l | order-one restores exactly along l; rank one = purity | PA\sec7_spectral.tex l.198-205; prop:pure |
| orientation classes, nu_R sector, helicity convention | zero-plane signs = orientation classes = sector (FO3); helicity choice fixed by the isotropy rule (F3); a residual Z2 is C/P naming | FO3 l.39; F3 [C] |
| alignment (charged vs neutral slot), "which doublet is light", "neutral bidoublet" | one quartic term; "neutral" is defined by the Q of the same l/frame | alignment_doublet_identity D1/D2 l.29; FO5 |

Reduced list of genuinely independent inputs [I]:
1. The NCG framework: almost-commutative direct sum, unimodularity, CC seed/bimodule, Grassmann-bilinear prescription.
2. One binary reading choice, J_F = J_+ (seesaw kept) vs J_-.
3. Einstein-Hilbert gravity (the spectral a2 term). This fixes λ = -1/2 once 4 is declared.
4. An observer n(x) ∈ H^3.
5. An axis u(x) ∈ S^2, possibly = ω̂ of n (F5e).
6. **One** vacuum-alignment datum: bidoublet and Majorana line referenced to the same frame. It is disfavoured by every computed dynamics (tree: three_family_alignment A2; RG: PA\sec8_status.tex l.58-68).
7. Standard parameters: families, Yukawas, f0/f2/f4 with the tuned mass term, scales w and v.
8. Pure conventions: overall C/P naming.

So the geometric input is (n, u) plus EH plus one Z2. The whole dynamical deficit is item 6.
Why it matters. It shows the programme is one datum away, not several. It also shows the D1/D2 identity cuts both ways: forcing the nu_R slot (frame lock) makes the up-type doublet heavy (PA\sec7_spectral.tex; memory spectral-step3). So item 6 carries a built-in conflict with m_t.
Confirm/refute: bookkeeping; a reviewer should check each row against the locators.
Confidence: medium-high.

### F7. V- is GR's non-propagating sector; Higgs boson = conformal mode, eaten Goldstones = shifts (Q4)
Statement.
- [E] V- = 3 shifts h_0i + conformal mode (h ∝ g) (FO setup l.7; qg_tests Q1.4). The join records gravity's wrong sign there as "the conformal-factor problem together with the gauge shifts" (RESULTS_2026-09-18_join.md verdict 1, l.41). The promotion memo withdrew propagation counts (PROMOTION_MEMO prop:signs row).
- [I, textbook linearised GR] The only propagating graviton modes for momentum along u are the helicity ±2 plane (h11-h22, h12), which lies in V+ (FO2 helicity table). All of V- is gauge/multiplier (shifts) or constrained (conformal). So the Higgs half duplicates no gravitational degree of freedom. The kinetic-sign complementarity is really a propagation complementarity.
- [E+C] The conformal mode is the unique rotation-invariant V- direction (PA\sec6_dirac.tex l.34-38), the unique Lorentz-invariant V direction (F4), neutral under Q_frame for every axis (prop:framed iv), and a flat direction of the fibre curvature (prop:curv).
- [I] With the 10-vev along it, SO(4) breaks to SO(3)_diag (custodial). The three Goldstones are the SO(4)-orbit tangents, i.e. the three shifts, with Q_frame charges ±1 (transverse) and 0 (longitudinal): W± and Z. The radial mode, the physical Higgs boson, is the conformal mode.
- [S] "Shifts are GR multipliers" and "Goldstones are eaten" are the same statement of gauge redundancy seen from the two sectors. The Higgs boson is the one fibre direction that is physical in neither GR (constrained) nor the gauge sector (not eaten) until the matter sign is used.

Why it matters.
- It gives the join a concrete dictionary: W±/Z longitudinal modes = transverse/longitudinal shifts; h = conformal factor.
- It suggests the Higgs vev is representation-theoretically a change of the fibre's conformal factor. That is the kind of statement a dilaton/scale-invariant completion would make [S].
- It also explains why the custodial m_u = m_d degeneracy (PA\sec6_dirac.tex l.34-38) is exactly the Lorentz-invariant vacuum.

Confirm/refute cheaply: linearise the fibre-valued Higgs q about ⟨q⟩ ∝ conformal mode with kinetic Q_E; read off the Goldstone directions and their Q_frame charges (half a day).
Confidence: medium (inference); low (speculative reading).

### F8. The 4B ghost is cured by the observer majorant; [S] the Higgs mass sign comes out as the DeWitt sign (Q4)
Statement.
- [E] design_report 4B: the kinetic term G_λ(Dq, Dq) makes the (1,2,2) a ghost relative to the (6,1,1). Way out (i) is the GHP rotation of the negative block (SR\notes\design_report.md l.61). Way out (ii) is declaring a positive target metric, "which abandons the only thing the bundle supplied".
- [E] Q1 showed that the GHP rotation for an observer IS R_n, and Q_E = G(R_n., .) is its Euclideanised positive form (qg_tests Q1.4 l.56; join JN1(c) l.33).
- [I] Q_E is not "a different metric". It is the bundle's G plus the observer, the datum already used for PS. It is positive on all ten directions and PS-invariant. So a fibre-valued Higgs with kinetic term Q_E(Dq, Dq) is ghost-free, at the cost of SO(6,4) -> PS, which is the gauge group anyway. S0-KREIN (no positive majorant without an observer) then says unitarity of fibre-valued matter REQUIRES the observer.
- [S] Keep the potential SO(6,4)-invariant, V = ½ M^2 G(q,q) + κ G(q,q)^2. Then:
  - the (6,1,1) gets +M^2 (stable);
  - the (1,2,2) gets -M^2 (tachyonic): electroweak breaking with the sign fixed by the DeWitt/conformal-factor sign;
  - the vacuum manifold G(q,q) = -M^2/4κ is non-compact, so a PS-invariant term must lift it. That is a test, not a feature.

  The corpus's MAG result is the vector analogue, labelled a pathology: λ < -1/4 makes the Weyl vector a tachyon when its kinetic term is healthy (RESULTS_2026-09-18_mag_dewitt_sign.md M4 l.15, 45). For a scalar bidoublet the same sign pattern is what the Higgs needs.
- Kinetic-sign complementarity (join) then reads: kinetic signs from Q_E (all healthy), mass signs from G (gravity-like), so the weak half is automatically tachyonic.

Why it matters. It is the only place in the corpus where a sign of the Higgs potential could be "derived" rather than chosen, and it uses nothing beyond G and R_n.
Confirm/refute cheaply: a tree-level analysis of q with kinetic Q_E and potential terms {G(q,q), |q_+|^2, |q_-|^2} (the PS invariants). Check for a vacuum along the conformal mode with the sextet heavier, and check what lifts the non-compact flat directions (one day). A kill: the light sextet (colour-triplet scalars at the EW scale) cannot be split without tuning.
Confidence: medium for the ghost cure; low for the tachyon mechanism.

### F9. [I] The up/down splitting sits on the axis direction
Statement.
- [E] The neutral Yukawa directions are E_up = 0.022Γ8 - 0.123Γ9 + 0.123 iΓ8γ_F + 0.022 iΓ9γ_F and E_dn = -0.028Γ8 - 0.122Γ9 - 0.122 iΓ8γ_F + 0.028 iΓ9γ_F (RESULTS_2026-09-18_finite_wick_rotation.md W3 l.35). The basis ordering is Γ6,7,8 = shifts, Γ9 = conformal (qg_tests Q2.1 l.66; W1).
- [I] With u = e3, Γ8 is the longitudinal shift = J_-(conformal) (FO1). Hence E_up + E_dn is mostly real conformal (custodial, m_u = m_d; PA\sec6_dirac.tex l.34-38), and E_up - E_dn is mostly twisted longitudinal shift iΓ(u)γ_F.
- So isospin splitting (m_t ≠ m_b) is "the Higgs vev pointing along the frame axis in the twisted sector". It is Lorentz-breaking to SO(2)_u in the vertical reading (F4).

Why it matters. Beyond the Majorana slot, the axis is also where the most important Yukawa hierarchy (the top) lives. That is one more datum that collapses onto u.
Confirm/refute cheaply: from a scratch copy of finite_wick_rotation.py, print E_up ± E_dn with full-precision coefficients and the index-to-mode map. (The rounded coefficients are flagged as irreproducible in PROMOTION_MEMO A.13.)
Confidence: low-medium (it relies on rounded published coefficients and my reading of the index map).

### F10. Congruence states and their symmetry (Q5)
Statement. [C, `a1_frame_chain_output.txt`] Stabiliser dimensions (ps / u(3)+u(2) / SM) of the fibre vector S = 2∇_(μ n_ν), using the JN3 dictionary (RESULTS_2026-09-18_join.md l.37):
- S = 0 (Killing congruence; vorticity allowed): 21/13/12. PS and the SM are fully preserved.
- FRW comoving (σ = a = ω = 0, θ ≠ 0: S ∝ lapse/√3 - conformal): 13/5/4. ps -> so(5)+so(3)_diag, SU(3) -> SU(2): colour broken.
- lapse-like alone: 16/8/7. Any shear: 16/8/7 (colour broken, since the 6 = 3+3bar has no colour singlet).
- Any acceleration, or the conformal part alone: 18/10/9 (SU(3) x U(1) kept). With u ∥ a the unbroken U(1) is Q_frame (prop:framed iv). With a ⊥ u it is an SU(2)_L-rotated U(1); a single real V- vector cannot break charge.

Consequences [I]:
- If PS acted on the metric's own fibre, every expanding cosmology (θ ≠ 0) and every sheared one would be colour-breaking. So the "shear = colour quantum" and "expansion = 1/4 colour side" readings are only consistent if the congruence lives in the gravity copy and PS in a separate one.
- The only congruences whose kinematics are SM-compatible are rigid (σ = θ = 0), possibly accelerated and rotating: static observers in static spacetimes, and rigidly rotating frames. The rotating ones also supply the axis (F5e).
- FRW supplies no axis (ω = 0), consistent with D3 (FRW outside the normalised-shear domain).

Why it matters. It is the cleanest cosmological reductio of the vertical reading. It also marks out which physical observer fields (rigid, twisting) could carry SM data without breaking colour.
Confirm/refute: computed; extending to Bianchi/Kasner is trivial (same 16/8/7 or 13/5/4 pattern).
Confidence: high (computation); medium (interpretation).

### F11. Positive results whose dynamical consequence was never followed up (Q6)
- (a) **The polarisation sigma model** on SO(6,4)/(SO(6)xSO(4)) (24-dimensional, Goldstones in (6,2,2), positive Killing kinetic form) and its Coleman-Weinberg potential. It is route (i) and recommended step 4 of SR\NOTE_2026-09-17_dynamical_routes.md l.25, 38. "(6,2,2)" appears in no other SR file (grep), so it was never computed. [E]
- (b) **Euclideanisability as a derived constraint on that sigma model.** [I] Q4 shows only the 3-dimensional observer orbit (H^3) of the 24-dimensional polarisation space consists of Euclideanisations (RESULTS_2026-09-18_euclideanisation_uniqueness.md Q4.4-Q4.5 l.43-49; exact rank in core_and_shear_followup K1). So convergence of the gravitational path integral restricts the polarisation field to the aether target. The other 21 directions would be lifted, or else the theory has non-Euclideanisable configurations. This is the missing bridge from "Cartan datum" to "aether field".
  - PS does not preserve the 3-dimensional boost subspace of the tangent (6,2,2) [I: SO(3)_n content (6,2,2) = (5+1)⊗(3+1) contains three spin-1 pieces, and PS mixes them]. So the constraint and PS gauge covariance conflict at the level of fluctuations. This is F4's dichotomy again.
- (c) **Q1's own open question**: does the observer Euclideanisation remain a polarisation at cubic order of EH (RESULTS_2026-09-18_qg_tests.md l.58)? Never run. It is cheap: the cubic vertex under R_n vs a non-observer polarisation. It decides whether PS is a symmetry of the interacting contour.
- (d) **Q2's relative-sign result** (matter Krein form West, DeWitt canonical time East; qg_tests Q2 verdict l.72): its consequence for a WDW-with-matter or Dirac square root was never followed. Low priority.
- (e) **The alignment identity** D1/D2 says "any mechanism that fixes one fixes the other" (alignment_doublet_identity l.29). Nobody asked whether a single frame field referencing both condensates is such a mechanism. That is F5/F6 item 6.
- (f) **FO5's reading** "the potential prefers reversing the axis relative to the Higgs vev" (framed_observer l.19) becomes, with a physical axis field, a coupling between u and the Higgs direction. Its sign is computable from the same quartic. Never done.

Label: established that they were not done; inference on consequences.
Confidence: high that they were not done (grep-based for (a)); medium on consequences.

## 3. Asked to check and could not (or only partly)
- A spinor-level verification of F3 (explicit pure spinor of J', sector, ρ(L_u) l' = 0). I used Pfaffian classes (FO3's identification) and the tr_C weight rule. Not run, to keep within budget and read-only rules.
- The spin-3/2 embedding of SO(3)_n in SU(4) is argued analytically (Lambda^2(3/2) = 2 + 0), not computed on spinors.
- Gate 603 and S0-KREIN were not read in source; I relied on the brief's summary.
- design_report 4B was read only at l.53-65, 116.
- F9's index map (Γ8 = longitudinal shift) is inferred from the ordering χ_- = Γ_sh1Γ_sh2Γ_sh3Γ_conf = Γ6Γ7Γ8Γ9. The published coefficients are rounded (PROMOTION_MEMO A.13).
- Einstein-aether mode content and well-posedness: not verified (UNVERIFIED). Only the existence and form of the theory is cited (gr-qc/0007031, 0909.3525).
- RESULTS_2026-09-18_quanta_on_the_metric.md: read only via targeted grep (B2, B5, C2, summary lines 95-149), not in full.

Sources (verified via web search 2026-09-22):
- Jacobson & Mattingly, arXiv:gr-qc/0007031, PRD 64, 024028 (2001): https://arxiv.org/abs/gr-qc/0007031
- Blas, Pujolas & Sibiryakov, arXiv:0909.3525, PRL 104, 181302 (2010): https://arxiv.org/abs/0909.3525

## Appendix: raw script outputs (abridged)
- a1_frame_chain_output.txt:
  - dim ps 21; rotations in ps, boosts not; Casimir V+ {6 x5, 0}, V- {2 x3, 0};
  - commutants so3_n: so(6,4) 1, ps 0; so(1,3): 0; L_z in ps: 5;
  - four framed J: stab 13, SM 12, tr_C(L_z) = 4i, tr_C(J) = 5i, so3_n ∩ u(3)+u(2) = 1, ∩ SM = 0;
  - stabilisers (ps/u32/SM): FRW 13/5/4, conformal 18/10/9, lapse 16/8/7, any shift 18/10/9, any shear 16/8/7, S=0 21/13/12;
  - invariant k-forms under so(1,3)/so(3)/so(2): k=1: 1/2/4; k=2: 0/1/11; k=3: 0/2/26; k=4: 1/6/44; k=5: 2/8/52.
- a1_lorentz_invariant_forms_output.txt: Lorentz-invariant 1-form ps-stab 18 (SM 9); 4-form ps-stab 3 (SM 0); two 5-forms ps-stab 3 (SM 0), Hodge star^2 = -1 on their span.
- a1_helicity_patterns_output.txt: per orientation class, tr_C(L_z) = 0 exactly for helicity patterns (+,-,·,-,·) and (-,+,·,+,·); the positive-helicity pattern gives 4. For (+,-,+,-,+): L_z eigenvalues/i on C^3 = (-1, 0, 2), on C^2 = (-1, 0).
