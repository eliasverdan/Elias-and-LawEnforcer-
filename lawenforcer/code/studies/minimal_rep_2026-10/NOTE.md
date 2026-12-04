# The ladder: the minimal representation of O(6,4) and the colour-only rule (7–8 Oct 2026)

*Exploratory, not pre-registered. Written on 8 Oct at the user's request, as the record of a chat session of 7–8 Oct
that followed the K(E10) kill test. The work is short algebra and exact checks only. Scripts and their
`*_run1_output.txt` logs sit next to this note; they were run with the Codex 3.12 runtime, with `-I`. Nothing here edits
a paper, canon/, START_HERE.md or PAPERS.md, and nothing is committed.*

Tags:
- **[C]** computed here; the script is named.
- **[A]** short algebra done here.
- **[R]** from a committed record; the record is cited.
- **[L]** literature. "Summary" means it was read only through a search summary.
- **[I]** inference.

## 0. In plain words

**The ladder.**
- Whenever physics was built on the fibre's symmetry group SO(6,4) with finitely many fields, it produced ghosts
  unless an observer was chosen (Trap 1).
- With infinitely many fields it doesn't have to. The smallest such family of states, a "ladder", is known
  mathematics: the minimal representation. Every state on it has positive norm, and every observer gets the same
  norms.
- The bottom rung has exactly the charges of the Higgs bidoublet. It is also the only rung that can couple to two
  families.

**Why it doesn't give dynamics.**
- The ladder does not fix masses. Any mass rule has to break the big symmetry down to Pati–Salam.
- The simplest rules all give mass² = A + B(n + 2)², with n the rung number.
- The observed light Higgs forces A ≈ −4B: the masses come from colour only.
- Nothing enforces that choice, and quantum effects undo it.
- The one known protection, a Higgs that is a Goldstone boson, has two outcomes:
  - built inside the fibre, it breaks colour;
  - in the form the fibre's signs give, it brings the ghost problem back.

**Verdict.** Closed as a source of dynamics. Two facts and one observable are kept (§5).

## 1. Context: the 7 Oct screen of dynamics sources

These results were given in chat on 7 Oct and are recorded here because the ladder came out of them.

**1.1 The constraint [I].** In the separated reading the bundle passes the dynamics only content and group theory.
So three things cannot all hold:
- a dynamical mechanism;
- predictions that test the bundle itself;
- the separated reading.

The identified reading is excluded.

**1.2 The three levers.** Each is a content restriction that a generic left–right-symmetric PS model lacks:
- **spin-PS:** no elementary (4̄,1,2), since its use needs the product global form, an extra input [R: topology/
  cosmology scoping, Prop. S3];
- **KO-6:** the Dirac menu is Sym²(16) = 10 ⊕ 126, with no 120 [R: restatement], so the Dirac Yukawa matrices are
  symmetric [I];
  - **Correction (10 Oct): this inference is wrong for three families, and the record had already shown it.**
    - "No 120" is a one-family rule. At N_f = 3 the finite datum gives
      Sym²(16 ⊗ C³) = (10 ⊕ 126) ⊗ Sym²(C³) ⊕ 120 ⊗ Λ²(C³).
    - So the Dirac channels (1,2,2) and (15,2,2) carry general complex family matrices.
    - Only the Majorana channels' family matrices are forced symmetric, which is automatic.
    - Source: Test DIP inventory §3(a), 28 Sep, `../declared_predictions_2026-09-28/inventory.txt`, with
      `inv_family_menu_check.py`.
    - KO-6 is therefore not a flavour lever. See `../flavour_scoping_2026-10-10/NOTE.md`.
- **the Lorentzian composition:** Majorana–Weyl fermions [R: restatement].

So the bundle's own global form points to the triplet (rank-one cone) content [R + I]:
- BAU, BAU-E and BAU-S passed in that content, and Test LD broke Test M there.
- The doublet-carrier line (Tests M, M-Σ, BAU-L, and the scoped P′) needs the product form.
  - P′ uses Test M's content [R: `../outside_dynamics_2026-09-30/S1_planck_criticality.txt`, C2].
  - The zero-parameter test in the triplet content is Q-Lambda (C3 there, prior 5 %).

**1.3 A correction to BRAINSTORM §4.2(b) [A].**
- Realise SO(6,4) non-linearly, with the majorant as a coset field. By CCWZ, any K-invariant Lagrangian in L⁻¹FL
  is SO(6,4)-invariant.
- So su(4), su(2)_L = su(2)_R and the (6,2,2) part get independent kinetic coefficients.
- "g₄ = g_L = g_R" holds only if the minimal Tr(FMFM) is also chosen.

**1.4 A linear (compact-dual) SO(10) at the spectral unification scale is excluded.**
- (6,2,2) X/Y vectors at 1.35–2.4 × 10¹⁵ GeV give τ(p → e⁺π⁰) ≈ 1.6 × 10³²–2 × 10³³ yr, against Super-K's
  > 2.4 × 10³⁴ yr.
- Passing needs M_X ≳ 4.7 × 10¹⁵ GeV.
- This is a rough estimate: one SU(5)-type operator pair, α_H = 0.0144 GeV³ [C: `screen_quick_checks.py` §5].
- Consequence [I]: no healthy form of the frame algebra gives coupling relations compatible with proton stability at
  this scale. That favours the spectral "unification without X bosons".

**1.5 The unimodular fibre [C: `screen_quick_checks.py` §2].**
- Traceless h has inertia (6,3) for every λ, so the algebra is so(6) ⊕ so(3) = su(4) ⊕ su(2).
- The 16 of Spin(6,3) is (4,2) ⊕ (4̄,2), which is vector-like.
- So the conformal mode supplies SU(2)_R and the chirality.

**1.6 CSDR on N.**
- The compactification scale comes out at m_R, and g₄²/g_L² equals a ratio of embedding indices.
- At one loop the data need α₃/α₂ = 1.12 at m_R = 4.52 × 10¹³ GeV [C: §4]. Simple indices miss by about 12 %, so
  this is accommodation.

**1.7 Reduction of couplings.**
- Its ceiling is the quasi-fixed point, which gave M_t ≈ 67–137 GeV with the leg drag [R:
  `../majorana_mechanisms_2026-09-27/SYNTHESIS.md`, M1].
- Expect an undershoot [I].

**1.8 Where the ladder fits.** Among the gravity-native options, the minimal representation was the one item that
attacks Trap 1 directly.

## 2. The ladder

### 2.1 Construction and checks [L + C]

**The model.** The Kobayashi–Ørsted sphere model [L: KØ I–III; Kobayashi–Mano, summary]:
- Functions live on S⁵ × S³, the slice |x| = |y| = 1 of the null cone of V ≅ ℝ^{6,4}.
- They have homogeneity −(p+q−4)/2 = −3 and solve the Yamabe equation of the (5,3) metric g_{S⁵} − g_{S³}.
- On H^a(ℝ⁶) ⊗ H^b(ℝ⁴) the Yamabe equation reads (a+2)² = (b+1)², so b = a + 1.

**The rungs.**
- Rung n is H^n(ℝ⁶) ⊗ H^{n+1}(ℝ⁴): **(1,2,2), (6,3,3), (20′,4,4), (50,5,5), …**
- In Pati–Salam terms: SU(4) [0,n,0], and SU(2)_L × SU(2)_R spins ((n+1)/2, (n+1)/2).
- The boost action is in `minrep_common.py`, derived in its docstring.

**Invariance and unitarity [C: `minrep_check.py`].**
- C1: the boosts have no component outside the ladder at d = −3.
- C3 (control): at d = −2 they leak.
- C2: every boost is antisymmetric with weights w_n = n + 2, checked in 11 non-trivial exact pairings.
- So Σ (n+2)‖f_n‖² is a positive form invariant under all of SO(6,4), with no majorant. The weight matches KØ's
  a + (p−2)/2 [L, summary].

**The non-compact generators [C: `ladder_mass_rules.py` A/B].**
- Raising and lowering strengths, summed over the 24 non-compact generators:
  R(n) = (n+3)²(n+4)/(n+2) and L(n) = n(n+1)²/(n+2). Both closed forms are confirmed exactly for n ≤ 3.
- C_SO6 + C_SO4 − (R + L) = −15 on every rung, as it must be on an irreducible representation. This is −N(N−4)/4 at
  N = 10.
- Control: the same code on O(4,2) gives −3 = Δ(Δ−4) at Δ = 1, the massless scalar of the 4D conformal group, whose
  minimal representation that is. The general formula is [L, from memory], consistent with both cases.

**Labels and norms.** Labelling the rungs needs a choice of K = SO(6) × SO(4) inside SO(6,4); the norms do not. In the
separated reading the gauge group supplies K.

### 2.2 What it changes about Trap 1 [A]

- Non-compact simple groups have no non-trivial finite-dimensional unitary representations. So finitely many fields
  with an SO(6,4)-covariant positive kinetic form need a majorant. That is the theorem BRAINSTORM §6 asked for.
- Its finite-dimensionality is essential: the ladder is an SO(6,4)-invariant positive structure on infinitely many
  fields.
- **So Trap 1 is a statement about finitely many fields.**
- Restatement §9, class 1 ("The sign that selects Pati–Salam is a sign of general relativity"), could note this
  loophole and its cost (§§3–4). It has not been edited.

### 2.3 The bottom rung [A + C]

- p − q = 2 puts H⁰(ℝ⁶) ⊗ H¹(ℝ⁴) at the bottom: an SU(4) singlet and SO(4) vector, the bidoublet (1,2,2).
- **As a K-module this is V₋**, the three shifts and the conformal mode. That block made the metric-valued Higgs a
  ghost [R: BRAINSTORM §1 table; design_report 4B]. On the ladder it has positive norm (weight 2).
- **Only rung 0 can couple to two families.** 16 ⊗ 16 and 16 ⊗ 16̄ contain no weight with both |T3L| ≥ 1 and
  |T3R| ≥ 1, and every rung n ≥ 1 needs one [C: D]. Higher rungs reach matter only through gauge interactions.
- **No other PS Higgs fields.** The ladder has no (15,2,2), (10,1,3) or (6,1,1). So:
  - the fermion masses are those of the pure-10 Higgs (the T0 relations);
  - there is no Majorana carrier, and the vacuum datum D5 is untouched [A].
- **One bidoublet.** A real field is one doublet, and then M_u = M_d at tree level unless something else contributes.
  A complex field gives two doublets, as in the NCG menu [A].
- **The spinor analogue** (the conformally covariant Dirac equation on the (5,3) product):
  - The Dirac eigenvalues are ±(k + 5/2) on S⁵ and ±(l + 3/2) on S³ [L: standard sphere spectra], so l = k + 1.
  - The bottom K-types are (4,3,2) and (4̄,2,3); the chirality pairing was not worked out. They are not the 16.
  - The same offset p − q = 2 that puts the Higgs at the bottom keeps the family off it [A; not computed].

## 3. Mass rules [A + C]

**Masses must break the symmetry.** An exact SO(6,4) makes every rung degenerate (Schur).

**Nothing lies between K and SO(6,4).** k is maximal: p = (6,2,2) is K-irreducible, so no subalgebra lies strictly
between k and so(6,4) [A].

**The lowest-order rules are quadratic.** k has no centre and p no K-invariant vector, so the lowest K-invariant
operators are the quadratic Casimirs. On the ladder, with λ = n + 2 [C: A, C]:
- C_SO6 = n(n+4) = λ² − 4;
- C_SO4 = (n+1)(n+3) = λ² − 1;
- C_L = C_R = C_SO4/4.

**So every quadratic rule is m² = A + Bλ².** That includes the Laplacian of a Riemannian S⁵ × S³ of any two radii.

**Fixing A.**
- **A = 0:** m ∝ λ, in ratios 2 : 3 : 4 : 5, with the (6,3,3) at 1.5 times the Higgs-rung mass. With that mass at the
  electroweak scale the coloured (6,3,3) would sit near 190 GeV, far below where the LHC excludes pair-produced
  coloured scalars [I; not pinned to a specific search].
- **A light Higgs rung needs A ≈ −4B:** m² = B n(n+4), the masses from colour only. The heavy rungs are then in ratio
  √5 : √12 : √21 : √32 ≈ 2.24 : 3.46 : 4.58 : 5.66, in units of √B.

**Not unique beyond quadratic order.** L(n) also vanishes on rung 0 but differs on the heavy rungs. The robust content
is "the Higgs rung is massless".

**The fibre's curvature cannot be the rule.** Its curvature endomorphisms lie in the Lorentz image [R: restatement
prop:holonomy], so it gives Lorentz-invariant but not PS-invariant mass terms.

*Correction, 20 Nov 2026* (`../fibre_holonomy_2026-11-20/DISPOSITIONS_FH.txt`, Scoping FH, refereed MINOR; that file
takes precedence): the sentence above holds for the metric G_λ without the density, which is the metric of restatement
prop:holonomy. With the density |det g|^s, s ≠ 0 (DeWitt's s = 1/2 included), the holonomy is all of so(6,4). The
record's replacement sentence: "The fibre's curvature is Lorentz-equivariant and nothing more: without the density its
values and holonomy are the Lorentz image; with the density (any s != 0) its holonomy is the whole frame algebra
so(6,4), whose compact type is Pati-Salam, but it commutes with every observer's Cartan involution and so selects no
copy of the 21 directions; a copy appears only with an observer, and then as a composite." The conclusion of this
paragraph (the fibre's curvature gives no PS mass rule) stands, for that reason. The same applies to the echo in §7
("the same obstruction §3 records for the fibre's curvature").

## 4. The colour-only rule examined

**4.1 Equivalent forms [A + C].**
- On the ladder, C_SO6 = C_SO4 − 3.
- −Δ_{S³} − 3 has eigenvalues (l−1)(l+3), so it vanishes exactly at l = 1.
- The l = 1 harmonics of S³ are its conformal-Killing potentials: their gradients generate the conformal,
  non-isometric transformations of the round sphere [L: Obata].
- **So the Higgs rung carries the quantum numbers of the Goldstones of SO(4,1)/SO(4), or of SO(5)/SO(4).**

**4.2 No symmetry enforces it [A].**
- K is maximal (§3).
- K allows a constant term, which is a Higgs mass.
- SO(6,4) forces degeneracy.
- So A = −4B is a tuning.

**4.3 Quantum effects [I].**
- By a spurion argument, loops generate every K-invariant term, the constant included.
- Heavy-rung loops shift the Higgs-rung mass by about a loop factor times the heavy scale squared.
- The top-quark loop is not cancelled: the ladder is bosonic, and its spinor analogue does not contain the family.

**4.4 Goldstone protection [A + C + L].**
- **so(6,4) has no (1,2,2) piece.** Its so(6)-fixed part is so(4), on which the so(4) Casimir is 4 (adjoint), not 3
  (vector) [C: E]. So the Higgs cannot be a Goldstone of SO(6,4) → K breaking.
- **Inside the fibre the Goldstone Higgs costs colour.**
  - An SO(1,4) ⊃ SO(4)_{V₋} inside SO(6,4) needs a fifth direction e ∈ V₊.
  - su(3) ⊂ so(6) fixes no vector of ℝ⁶ [C: E], so any choice of e breaks SU(3)_c.
- **From outside V there are two options.**
  - An extra positive direction gives SO(4,1), a non-compact coset.
  - An extra negative direction gives SO(5), the compact minimal composite Higgs. That is the signature (6,5) of the
    E11 orbit fact [R: BRAINSTORM addendum A2]. Recorded, not proposed.
- **Non-compact cosets** [L: FRU 1202.1532; AJM 1511.00724 and 1602.00706; HEFT primer 2307.14301; all summaries]:
  - they give κ_V > 1, i.e. Higgs couplings to W and Z above the SM;
  - the WW sum rule then needs isospin-2 states;
  - UV completions are restricted to compact cosets or run into ghosts.
- **The ladder cannot supply those states.** Its heavy rungs are all coloured, so none can be the colour-singlet
  isospin-2 state at tree level [A]. **Trap 1 returns in the UV completion.**
- Current κ_V measurements are SM-like within a few percent and do not decide the sign [L, not pinned].

## 5. Verdict

**Closed as a source of dynamics.** The ladder gets positivity without an observer, but:
- the masses need a choice of K, and the light Higgs needs a tuning;
- quantum effects undo the tuning;
- the one protection either breaks colour inside the fibre or brings the ghost problem back in the non-compact form
  the fibre's signs give.

**Kept.**
1. Trap 1 holds for finitely many fields.
2. The Higgs rung is V₋ with positive norm: the Goldstone quantum numbers of the weak sphere's conformal group.
3. An observable: κ_V > 1 would point to a non-compact, fibre-like coset, and κ_V < 1 to the usual compact one.

**Not done.** The restatement sentence (§2.2), and any test.

*16 Oct result, propagated 20 Oct* (`../door_h8_unitary_reps_2026-10/NOTE.md` §0 item 1, §5.1 Proposition 1;
refereed): the failure modes of §4.2 and §4.4 use only g and K, so they hold for every unitary representation carried
by scalars, not only for the ladder. That note also sharpens §4.4: so(6,4) contains no colour-singlet SU(2)_L
doublet, so no breaking of SO(6,4) that keeps SU(3)_c and T₃L has a Higgs-like Goldstone boson. Door H8's first way
is CLOSED (theorem) for scalars and OPEN-GENERIC for fermions.

## 6. Bearing on the search for dynamics [I]

There are three ways to make V₋'s wrong sign physical:
1. **A constraint or gauge symmetry**, GR's way: then nothing in V₋ propagates, but W bosons and the Higgs do.
2. **A choice**, an observer's majorant: as a field it violates Lorentz invariance (GW170817), and otherwise it is a
   declared label.
3. **An infinite tower** (this note): positive without a choice, but the masses need the choice back, and protecting
   the light Higgs brings the ghosts back.

All three have now been examined. On the evidence, the sign that selects Pati–Salam cannot be turned into
propagating, healthy, predictive dynamics without an input from outside the fibre. This is a pattern across the
routes tested, not a theorem.

## 7. Addendum (10 Oct): the route after the gauge characterisation

*At the author's request ("let's try the minimal representation route"), after the 10 Oct gauge characterisation of
the DeWitt metric. That characterisation is restatement Theorem `thm:gauge` and `gauge_metric_paper/`: the forms on V
that give the pure-gauge planes N_k of light-like waves zero norm are the multiples of G₋½. It comes with Corollary
`cor:conformalsign`. Short algebra only; no new scripts.*

**What the characterisation explains [A].**
- In dimension n the fibre has inertia (p, q) = (n(n−3)/2 + n, n). So p − q = n(n−3)/2, the number of graviton
  polarisations.
- The Kobayashi–Ørsted condition b = a + (p−q)/2 (§2.1) therefore puts the bottom rung at SO(q)-degree half the
  graviton count.
- In four dimensions, two polarisations give degree 1, the SO(4) vector: the (1,2,2) bidoublet of §2.3.
- So the Higgs rung sits at the bottom because gravity in four dimensions has two polarisations. It is V₋, the four
  negative directions that, by Corollary `cor:conformalsign`, null gauge planes require.
- This is a kinematic fact. It adds no mass rule.

**Why the characterisation supplies no mass rule [A].**
- A mass rule must break SO(6,4) to the Pati–Salam K (§3).
- The data the characterisation adds are the gauge planes N_k, which come with their graviton planes P_k. Lorentz
  transformations permute them (N_k → N_Λk), so the family is preserved by the fibre's Lorentz image ρ_V(SO(1,3)).
  K does not preserve it: K is fixed by an observer, and only the observer's rotations survive. This is the same
  obstruction §3 records for the fibre's curvature.
- The stabiliser of one gauge plane is a parabolic with Levi factor GL(N_k) × SO(P_k) = GL(4) × SO(2). That is the
  structure group of the metric bundle times the graviton's helicity rotation, again not K.
- Using these data as a rule would make the ladder carry Lorentz quantum numbers. That is the identified reading,
  excluded by Corollary `cor:separate`.

**Verdict unchanged:** closed as a source of dynamics (§5). The failure modes (the choice of K, the light-Higgs tuning,
loop instability, Goldstone protection costing colour or ghosts) do not involve the fibre metric's value, so the
characterisation does not reach them. Kept fact 2 of §5 gains the reason above for the Higgs rung's place at the
bottom.

## Sources

- T. Kobayashi, B. Ørsted, Analysis on the minimal representation of O(p,q):
  - I: arXiv:math/0111083;
  - II: arXiv:math/0111085;
  - III: arXiv:math/0111086 (Adv. Math., 2003).
- T. Kobayashi, G. Mano, The Schrödinger model for the minimal representation of O(p,q), arXiv:0712.1769. The
  weights a + (p−2)/2 were read through a summary.
- S. Fernando, M. Günaydin, the minimal unitary representation of SO*(8) = SO(6,2) as massless 6D conformal fields,
  arXiv:1005.3580. A physics use of minimal representations.
- A. Falkowski, S. Rychkov, A. Urbano, What if the Higgs couplings to W and Z bosons are larger than in the Standard
  Model?, arXiv:1202.1532.
- R. Alonso, E. Jenkins, A. Manohar:
  - A geometric formulation of Higgs effective field theory, arXiv:1511.00724;
  - Sigma models with negative curvature, arXiv:1602.00706.
- A primer on Higgs effective field theory with geometry, arXiv:2307.14301.
- From memory, not checked: B. Binegar, R. Zierau (1991), the unitarisation of a singular representation of SO(p,q);
  Obata's theorem; I. Bars, two-time physics; the Casimir value −N(N−4)/4 of the minimal representation.
