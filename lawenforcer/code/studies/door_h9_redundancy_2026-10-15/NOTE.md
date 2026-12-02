# Door H9: can a gauge redundancy remove matter's negative-norm components and keep the Higgs mechanism? (15 October 2026)

*Exploratory, not pre-registered. Worked in the session that commissioned the blueprint, at the author's request of
15 Oct: "a gauge redundancy that removes matter's negative-norm modes while keeping the Higgs mechanism — lets look at
this now." Refereed the same day (`working/referee.txt`: 4 MUST-FIX, 6 SHOULD-FIX, 12 MINOR, all accepted; §9).
Labels: [R] record, [L] literature, [I] inference, [C] computed in `working/h9_checks.py` (Codex 3.12, numpy). Run 3
is the reference (`working/h9_checks_run3_output.txt`, 11/11); runs 1 and 2 are kept, and §8 says what they got
wrong. The referee's own checks are `working/referee_h9_checks.py` (R1–R8, output 13/13), cited "R#".*

*Aliases: BP = `../dynamics_blueprint_2026-10/NOTE.md`; KG = `../missing_ingredients_2026-09-22/working/K_krein_graph.md`;
P3 = `../missing_ingredients_2026-09-22/working/P3_structure.md`; MR = `../minimal_rep_2026-10/NOTE.md`;
RS = `restatement_paper/restatement.tex`; GM = `gauge_metric_paper/gauge_metric.tex`.*

## 0. Short answer

1. **GR's own mechanism cannot be copied for scalar matter (THEOREM, §2–§4).** In GR the pure-gauge states of a null
   wave form a null plane N_k inside the polarisation space of the one field h_μν, and the redundancy pairs negative-
   and positive-norm modes of that field. For a finite scalar multiplet carrying an so(6,4)-invariant kinetic form
   (BP's H8), no pure-gauge (BRST-exact) state can lie inside the multiplet:
   - the norm sign on its components is σθ, with σ the multiplet's overall sign and θ = diag(1₆, −1₄) the fibre's
     Cartan involution [C3; R3–R4];
   - q = 4 is even, so θ lies in K = SO(6) × SO(4) and is the image of a central element of the gauged Pati–Salam
     group: the SU(2) centre on bosons; on spinors its two lifts ±χ₋ are the centres of the two SU(2) factors, whose
     product is c [C2; R7];
   - so θ commutes with every BRST charge in a covariant gauge, and an exact vector's θ-projections are exact, hence
     null, inside definite subspaces, hence zero (Lemma 2 [C1b]).

   For vector multiplets the Gupta–Bleuler quartets do lie inside the multiplet, but they pair Lorentz components of
   one internal block; at fixed nonzero helicity the same theorem holds, so the internal sign of the transverse modes
   cannot be removed either (§4).

   GR escapes because its involution, the observer's θ_u = τ_u T_g (time reflection with trace reversal), is not a
   symmetry of the BRST complex [C6]. The internal analogue would need neither θ nor −θ in K, that is, p and q both
   odd (not the fibre), or the identified reading (closed by NG-G2).
2. **What remains is deletion with declared structure (§5).** A negative block can be removed only with partner states
   from outside its multiplet:
   - an opposite-sign partner multiplet (a Parisi–Sourlas pair, which decouples and deletes the positive partner too);
   - an enlarged gauge algebra (healthy vectors come out tachyonic, ghost vectors stay ghosts, auxiliary ones delete
     the block, which is P3 C1's MacDowell–Mansouri mechanism);
   - a multiplier, the second-class form of the same deletion;
   - a non-linear so(6,4)-invariant constraint onto SO(6,4)/K, which is BP's H8 second door.

   Each is declared, and none protects an so(6,4) relation among the surviving couplings. Physically the result is the
   separated reading: P3 C1's "consistent but empty".
3. **The two Higgs fields lie on opposite sides of the fibre's sign (§6).** This derives KG's dichotomy from the
   so(6,4) forms.
   - The electroweak bidoublet (1,2,2) ⊂ 10 has one V₋ index: θ-odd.
   - The Pati–Salam-breaking (10,1,3) ⊂ 126 has two: θ-even.
   - KG's Higgs-mechanism lock bites whenever the Higgs whose breaking is wanted lies in a negative block (electroweak
     when σ₁₀ = +1, Pati–Salam when σ₁₂₆ = −1). That is 3 of the 4 sign choices.
   - It is evaded only at (σ₁₀, σ₁₂₆) = (−1, +1): a declared per-multiplet choice of the kind KG K2(c) already
     identifies ("a fundamental Sigma kinetic term … with nothing derived").
   - KG K2(b) already states the uniform-sign dichotomy ("exactly one of {Majorana-scale vectors, electroweak vectors}
     is tachyonic for each non-trivial bilinear Krein form"). The new content here is its derivation from the
     bilinears' θ-parity, and the (−1, +1) bookkeeping.
4. **Verdict: the H9 door, as BP defines it ("a GR-type constraint on matter's V₋"), is CLOSED by theorem.** The
   evidence is stronger than KG's "med-high" argument. KG's argument is not corrected; BP's one-line summary of it is
   made precise, and its field-intrinsic part becomes Theorem 3. A declared sign for each multiplet plus a deletion or
   partner sector gives the separated reading, which BP already counts under H3 and H8: it adds no open ground.
5. **What this leaves for a new framework.** The only way for so(6,4) to act on matter linearly, non-trivially and
   healthily is BP's H8 first door: infinitely many fields, i.e. other unitary representations of SO(6,4). The minimal
   representation is closed (MR); the others are untested. The non-linear way is H8's second door, the SO(6,4)/K sigma
   model, whose dynamics are declared (CCWZ; MR §1.3).

## 1. The question and the record

- **H8 (finite multiplets)** [R: BP §1.3]: finitely many fields carry a non-trivial representation of so(6,4), or of a
  non-compact simple subalgebra of it, and their kinetic form is invariant under it.
- **H9 (no redundancy)** [R: BP §1.3]: no gauge symmetry or constraint removes the components on which that kinetic
  form is negative. BP's door table defines what drops it as "a GR-type constraint on matter's V₋" (§3.1).
- **NG-G3** [R: BP §2.3, a theorem]: under H8 a propagating multiplet has an indefinite (or negative semi-definite)
  kinetic form; under H9 its negative-norm components are physical, so health (H0a) fails.
- **The record's partial precedents** [R].
  - KG K2(b), the Gupta–Bleuler analogue: fermions remove their Krein-negative half by a reality condition,
    Ψ = (1 + J)Ψ_p; for the bosonic Σ "a constraint cannot remove the negative sector without removing the Higgs
    mechanism"; GR's escape would need the identified reading. Rated "med-high … an argument, not a theorem".
  - KG K2(b), the Higgs-mechanism lock and its dichotomy (quoted in §0 item 3).
  - KG K2(c): removing the Σ ghost and the tachyonic vectors "needs a fundamental Sigma kinetic term"; "the result is
    the sec9 / Q9 EFT with nothing derived".
  - P3 C1: a MacDowell–Mansouri compensator makes the coset vectors auxiliary, "consistent but empty".
  - KG headline 1 and K3(v): χ₋ is the Pin lift of the observer's R_n and "the Spin(4)₋ volume element", (+,−,+,−) on
    (pL, pR, aL, aR). The step taken here is to read that sign as a gauge element and draw its BRST consequence.
- The record has no BRST or quartet analysis of matter's negative norms beyond these (searched: Kugo, quartet, BRST,
  Gupta–Bleuler, metric operator, Parisi–Sourlas; the other hits are Bando–Kugo–Yamawaki and an unrelated lattice
  "quartet"). The monolith's `rem:compact-brst` says that gauging only K makes the coset directions Goldstone fields;
  it does not discuss matter's norm signs.

## 2. Two lemmas

**Lemma 1.** Let (H, [·,·]) be a Krein space with fundamental symmetry J (J² = 1, ⟨x, y⟩ := [x, Jy] positive
definite). Let Q be Krein-self-adjoint ([Qx, y] = [x, Qy]) and nilpotent (Q² = 0). If QJ = JQ, then Q = 0.

*Proof.* ⟨Qx, y⟩ = [Qx, Jy] = [x, QJy] = [x, JQy] = ⟨x, Qy⟩, so Q is self-adjoint for the positive inner product;
then ‖Qx‖² = ⟨x, Q²x⟩ = 0. ∎ Quantitatively [C1; R1], every nilpotent Krein-self-adjoint Q satisfies
‖[Q, J]‖_F = √2 ‖Q‖_F: tr Q² = 0 forces its J-even and J-odd parts to have equal norm.

*Literature* [L]. The core step is standard. Nirov–Razumov, Nucl. Phys. B429 (1994) 389, hep-th/9404119, say in their
Introduction that a Hermitian nilpotent operator on a positive-definite space is trivial (located in the full text by
the referee). The co-BRST literature uses the same metric-operator setting: Fülöp–Marnelius, Nucl. Phys. B456 (1995)
442; Batalin–Marnelius, Nucl. Phys. B442 (1995) 669; Azizov–Horuzhy, Teor. Mat. Fiz. 80 (1989) 3 (abstracts only).
Kugo–Ojima, Prog. Theor. Phys. Suppl. 66 (1979) 1, for the quartet mechanism (reference confirmed by search).

**Lemma 2 (the tool).** Let θ be a Krein-unitary involution commuting with Q (nilpotent, Krein-self-adjoint), and W a
θ-invariant subspace whose θ-eigenspaces W± are definite. Then Ran Q ∩ W = 0.

*Proof* (the referee's). If b = Qg lies in W, then b± = (1 ± θ)b/2 = Q((1 ± θ)g/2) are exact, hence null
([Qx, Qx] = [x, Q²x] = 0), and lie in the definite W±. So b± = 0. ∎ [C1b]

In quartet language: a θ-invariant subspace with definite θ-eigenspaces contains no daughter (no null exact vector).
It can contain parents: the SM Higgs doublet is positive definite, and its Goldstones are parents whose daughters lie
in the ghost and Nakanishi–Lautrup sector. So no quartet has both of its ghost-number-zero members in W. Lemma 1, and
its sector form (Q-invariant, θ-invariant W: Q|_W = 0), are the special case Ran Q ⊂ W.

## 3. Proposition 2: the norm sign of fibre-shaped matter is a gauge transformation

- **(a)** θ = diag(1₆, −1₄) has determinant +1 on each block, so θ ∈ SO(6) × SO(4) = K, because q = 4 is even. It is
  central in K [C2a].
- **(b)** On V₋ = (1,2,2) = ℍ, the centre elements (−1, 1) and (1, −1) of SU(2)_L × SU(2)_R both act as −1₄ = θ
  [C2b]. On every tensor (bosonic) representation the two centre elements coincide.
- **(c)** On the 32 spinors of Cl(6,4), χ₋ = Γ₇Γ₈Γ₉Γ₁₀ (KG's Γ₆…Γ₉) squares to 1, commutes with k = so(6) ⊕ so(4),
  anticommutes with the coset, and is a centre element of Spin(4); it is +1 on 8 and −1 on 8 components of each chiral
  half [C2c, C2d]. Both χ₋ and −χ₋ lift θ. They are the centres z_L and z_R of the two SU(2) factors, and z_L z_R = c
  acts as −1 on the 32 [R7; RS `prop:spinps`]. Which factor appears depends on the sign of the lift as well as on the
  labels, so KG's "SU(2)_R-negative" and the script's "centre of SU(2)_L" agree. In
  G_PS = (SU(4) × SU(2)²)/⟨(−1,−1,−1)⟩ both lifts are central.
- **(d)** For every irreducible so(6,4) multiplet the invariant symmetric form is σ⟨R(θ)·, ·⟩, with ⟨·,·⟩ the
  compact-form (unitary-trick) inner product, for which R(k) is antisymmetric and R(p) symmetric. So it is definite
  on each θ-eigenspace, with sign σ times the θ-eigenvalue.
  - The reason that works for every irrep (S1): so(6,4) has equal rank, so every complex irrep is isomorphic to the
    dual of its conjugate, and its invariant Hermitian form is unique up to a real scalar. A real irrep of complex type
    has B(J·,·) antisymmetric, so its symmetric form is still unique. Self-dual tensorial irreps are of real type.
  - The case that matters is the 126. In signature (6,4), ** = −1 on Λ⁵V, so the 126 is complex, and the real field is
    the 252 of complex type. Its commutant is span{1, *}, and it carries exactly one symmetric invariant form [R3a–b,
    R4]. The commutants of the 10, 45 and 54 are one-dimensional [R4].
  - The tensor blocks Λ^aV₊ ⊗ Λ^bV₋ have sign σ(−1)^b, b the number of V₋ indices [C3].
  - Assumption: complex fields carry Hermitian kinetic forms. A complex 10 treated as two real 10s without a U(1)
    admits B ⊗ S for any symmetric 2 × 2 matrix S, and then σ₁₀ is not a single sign.
- **(e)** Let the gauge group G contain Pati–Salam, with a covariant gauge fixing (e.g. Lorenz) invariant under global
  θ. Then Q commutes with θ: θ is a global gauge element. It acts on the gauge fields, ghosts and Nakanishi–Lautrup
  fields of G by the θ-parity of their irrep: trivially on those of Pati–Salam, possibly not on extra generators (§5).
  In the PS → SM phase the (10,1,3) vev is θ-even, and θ = z_R = c z_L lies in G_SM × ℤ₂ (RS `cor:spinps-strings`), so
  θ survives that breaking.

## 4. Theorem 3: no pure-gauge state inside a scalar multiplet

**Theorem 3.** Assume H8 and Proposition 2(e), in a phase in which θ is a symmetry of the gauge fixing: the symmetric
phase, or the PS → SM phase with a (10,1,3) vev. At the level of one-particle asymptotic states, labelled by momentum,
helicity and irreps of the unbroken group:
1. **Scalar multiplets.** For every scalar multiplet W, Ran Q ∩ W = 0. No pure-gauge state lies inside W, so no
   quartet has both ghost-number-zero members in W. A negative block of W can be removed only as a parent whose
   daughter lies outside W (§5).
2. **Vector multiplets.** For a gauge-vector multiplet in a covariant gauge, the one-particle norm on polarisations is
   η ⊗ K, which is indefinite on each θ-eigenspace. Gupta–Bleuler quartets (the daughter k ⊗ e_a, its partner k̄ ⊗ e_a)
   do lie inside the multiplet [R5]. They pair helicity-0 Lorentz components of one internal block. At fixed nonzero
   helicity the norm is σθ-definite, and item 1's argument applies: the internal sign of the transverse modes cannot be
   removed by a redundancy intrinsic to the multiplet.
3. **Spin ½.** There are no quartets in a Pati–Salam gauge theory. The fermions' Krein-negative half is removed by a
   reality condition (KG K2(b)), which is not a BRST redundancy.

*Proof.* Proposition 2(d)–(e) and Lemma 2, at fixed momentum and helicity [I].

**Lower scales** (S3). θ is broken in the electroweak vacuum, where health is judged. At tree level, Sylvester's law of
inertia closes the gap: for scalars with kinetic form S and gauge shift directions v_i, with healthy F² terms, the
number of negative directions of S equals the number of tachyonic or ghost vectors plus the number of negative
physical scalars [R6: 300 random cases]. So negative blocks of the symmetric phase cannot become healthy below it; the
KG lock (C5) is one instance.

**Contrast with GR** [C6; m5, m6]. At λ = −½ the pure-gauge plane N_k of a null wave is 4-dimensional and null (GM's
characterisation). Like any null subspace it meets V₊ and V₋ only in 0; GM says so in the proof of `cor:sign`(i) and
after `prop:structure`: relative to any positive majorant, each gauge plane has positive and negative parts of equal
norm. So the observer's involution θ_u = τ_u T_g does not preserve N_k. GR's quartets come from diffeomorphism
invariance; that θ_u is no symmetry of the BRST complex is a consequence (Lemma 2), not the cause.

**The identified reading, gauge-independently.** If Pati–Salam acted on the metric's own fibre, θ ∈ PS would have to
preserve every gauge plane N_k. The stabiliser of one gauge plane is a parabolic subgroup with Levi factor
GL(4) × SO(2), not K (MR §7). This is close to the zero-centraliser fact (RS `prop:centraliser`). It is not one of the
charged-graviton theorems (BDGH, Weinberg–Witten).

## 5. What a redundancy can still do

A negative block in irrep ρ can be removed only with partners from outside its multiplet. Every route is declared
structure [I]:
- **(a) An opposite-sign partner multiplet.** A positive copy of ρ from a multiplet of the opposite overall sign forms
  a Parisi–Sourlas pair with it. With L = ∂u·∂w, a ghost pair (c, c̄), Qu = c and Qc̄ = w, the Lagrangian
  L = Q(∂c̄·∂u) = ∂w·∂u − ∂c̄·∂c is Q-exact, and the pair decouples [R, the referee's check 10].
  - The pairing needs exact degeneracy and only Q-exact couplings.
  - It deletes the positive partner too. At (σ₁₀, σ₁₂₆) = (−1, +1), pairing the sextets would also delete the 126's
    (6,1,1).
  - Inside the menu 10 ⊕ 126, only the colour sextets can pair, and no sign choice is ghost-free that way [C4(A)].
- **(b) An enlarged gauge algebra with generators in ρ (first-class).** The shift symmetry is δφ_ρ = ε_ρ,
  δA_ρ = Dε_ρ.
  - Dynamical, healthy A_ρ: it eats φ_ρ and its mass² carries φ_ρ's norm, so it is tachyonic (Sylvester; the KG lock;
    C5 shows the 3 broken so(4) vectors at mass² = −1 for a bidoublet vev under +G).
  - Dynamical ghost A_ρ, from a non-compact generator with the wrong-sign Killing form: the massive vector is a ghost.
  - Auxiliary A_ρ, with no kinetic term: the block is deleted. This is P3 C1's MacDowell–Mansouri mechanism applied to
    a scalar block. In a covariant or 't Hooft-type gauge the Kugo–Ojima quartet (φ_ρ, B_ρ, c_ρ, c̄_ρ) carries it; in
    the unitary gauge φ_ρ = 0 there are no φ_ρ states at all (m8).
- **(c) A multiplier (second-class).** It removes the block's dynamics and any breaking the block would cause (KG: Σ
  as a multiplier leaves the vectors massless). With A_ρ auxiliary, (b) and (c) are physically the same; (b) adds only
  the BRST packaging. Unlike (b), (c) does not forbid the surviving blocks from keeping the restriction of an
  so(6,4)-invariant potential (e.g. the 126 quartics on its θ-even blocks). Nothing protects such relations: the
  constraint breaks so(6,4), and Pati–Salam loops regenerate independent terms, as in P3 C5.
- **(d) A non-linear so(6,4)-invariant constraint**, restricting a field to the majorant manifold SO(6,4)/K. It removes
  every negative norm and keeps so(6,4) non-linearly realised. This is BP's H8 second door, with dynamics declared
  (CCWZ; MR §1.3; P3 C1).

In (a)–(c) the removed block has no physical state. The surviving theory has Pati–Salam (or K) symmetry, with no
symmetry protecting any so(6,4) relation among its couplings: the separated reading.

## 6. The Higgs fields: a parity mismatch

[C4; content computed by the referee per θ-block, R3d–e: the 126's θ-even part (dim 66) is (6,1,1) ⊕ (10,1,3) ⊕
(10̄,3,1), its θ-odd part (dim 60) is (15,2,2), and the two 10s have opposite SU(4) chirality. The Hodge pairing
Λ^aV₊Λ^bV₋ ↔ Λ^{6−a}V₊Λ^{4−b}V₋ preserves the parity of b, and with ** = −1 the 126 is the +i eigenspace.]

| block | in | b | θ | sign |
|---|---|---|---|---|
| (6,1,1) | 10 | 0 | + | σ₁₀ |
| (1,2,2), the EW Higgs | 10 | 1 | − | −σ₁₀ |
| (6,1,1) | 126 | 0, 4 | + | σ₁₂₆ |
| (10,1,3), the PS-breaking Higgs (wholly in the self-paired block (3,2)); (10̄,3,1) | 126 | 2 | + | σ₁₂₆ |
| (15,2,2) | 126 | 1, 3 | − | −σ₁₂₆ |

- **KG's lock** bites whenever the Higgs whose breaking is wanted lies in a negative block: the electroweak breaking
  when σ₁₀ = +1, the Pati–Salam breaking when σ₁₂₆ = −1. That is 3 of the 4 sign choices. KG's computed CLE form is
  (σ₁₀, σ₁₂₆) = (−1, −1): Σ is a ghost, all 9 PS → SM vectors are tachyonic, and W, Z are healthy (KG headline 2,
  K2(b)). A uniform sign puts exactly one of the two Higgs fields in a negative block: KG K2(b)'s dichotomy, here
  derived from the bilinears' θ-parity.
- **Both Higgs fields are positive only at (σ₁₀, σ₁₂₆) = (−1, +1).** The negative blocks are then the 10's sextet and
  the 126's (15,2,2). Deleting them leaves (1,2,2), the 126's (6,1,1), (10,1,3) and (10̄,3,1); the menu's two sextets
  become one.
  - Test M-Sigma's fit used a (15,2,2) Σ (its RESULTS file, l.25). Under this choice that block is deleted, or must be
    declared separately.
  - P3 C5 is an earlier use of the same split of the 10: a 10′ with kinetic |G| and potential G puts the sextet and the
    bidoublet on opposite sides, which "looks exactly like doublet-triplet splitting" (DEAD there).
- **In Krein language** [I]: the θ-parity of a bilinear Higgs is the product of the χ₋ signs of the two fermions it
  couples. The Dirac Higgs couples (4,2,1) to (4̄,1,2), signs + and −, so it is θ-odd. The Majorana Higgs couples
  (4̄,1,2) to itself, so it is θ-even. This is consistent with every row of the table (the referee's check 7).

## 7. What this changes

These are applied to BP on 15 Oct, marked "15 Oct (H9)":
- **The H9 row** (§3.1): CLOSED (tested), by KG's argument, becomes **CLOSED (theorem)**. The added sentence: a declared
  sign per multiplet plus a deletion or partner sector removes the negative blocks; physically this is the separated
  reading (P3 C1: consistent but empty) and adds no open ground.
- **The counts:** still 14 closed, now theorem 4 (H1, H2, H6, H9), data 3, tested 7; 8 model-building + 2 open-generic;
  6 untested or unclear [R8].
- **NG-G3's H9 door** (§2.3): the field-intrinsic part is now Theorem 3. KG's lock and dichotomy stand as computed.
- **§5 item 4, third requirement, and §8:** a GR-type redundancy that removes matter's V₋ ghosts while keeping the
  Higgs mechanism does not exist (Theorem 3); declared deletion is the separated reading. This is not a requirement
  met.

## 8. Limits and corrections

- **Run 1's C4 overreached.** It printed "no choice of signs makes the menu 10 + 126 ghost-free under so(6,4)-invariant
  forms, whatever the redundancy". That is true only for partners from inside the menu (C4(A)); a declared deletion
  sector removes any negative block. Run 2 separated the two and added C4(B).
- **Runs 1 and 2's C1 was tautological** (it built Q symmetric, then checked it). Run 3 checks the quantitative Lemma 1
  and adds C1b for Lemma 2.
- **The first draft of this note had four errors the referee found**, all corrected here:
  - (M1) it proved Theorem 3 through a corollary that needs a Q-invariant subspace, and said a definite subspace
    contains no parent. Lemma 2 replaces the corollary; parents can lie in definite subspaces;
  - (M2) it stated Theorem 3 for all multiplets; it is now stated for scalars, with vectors at fixed nonzero helicity;
  - (M3) it said KG's argument fails for σ₁₀ = −1 and called §6's dichotomy new. The relevant sign is σ₁₂₆, KG's
    computed form is (−1, −1), and the dichotomy and the declared escape are KG's (K2(b), K2(c));
  - (M4) it proposed moving the H9 row to MODEL-BUILDING. That conflicts with the row's definition, repeats P3 C1's
    mechanism and double-counts the separated reading.
- The theorem is at tree level, for one-particle asymptotic states; the interacting case rests on the standard
  assumptions of the quartet mechanism.
- **Not settled:** which finite sets of so(6,4) multiplets have a non-negative surplus by opposite-sign pairing alone
  (§5(a)). It does not change the verdict, since paired blocks decouple.
- **Novelty.** Lemma 1 is standard (§2). The use here, that the norm sign of a finite so(6,4) multiplet is a central
  gauge element so that no exact state lies inside it, was not found in the sources checked; the search was limited.

## 9. Referee and dispositions

One independent referee (a fresh subagent) read the note, reran the script, wrote its own checks (R1–R8, 13/13) and
checked the literature; report in `working/referee.txt`. Every finding was checked against the record before it was
applied; the two KG precedents (M3) were confirmed at KG K2(b) l.208 and K2(c) l.237.

| # | finding | disposition |
|---|---|---|
| M1 | Corollary 1 needs a Q-invariant W; "no parent" is false | Accepted. Lemma 2 (the projection argument) is the tool; the false sentence is replaced; C1b added |
| M2 | Theorem 3 fails for vector multiplets (Gupta–Bleuler quartets inside) | Accepted. Stated for scalars; vectors at fixed nonzero helicity; spin ½ separately |
| M3 | the KG "correction" is mis-stated; two KG precedents missed | Accepted. §0 item 3, §0 item 4, §1, §6 and §7 rewritten as the referee proposed |
| M4 | MODEL-BUILDING conflicts with BP | Accepted. CLOSED (theorem), with the separated-reading sentence; counts 14 (4/3/7), 8 + 2, 6 |
| S1 | Prop. 2(d)'s reason not standard for complex-type irreps | Accepted. Equal-rank reason; the 126/252 commutant; Hermitian-form assumption stated |
| S2 | Theorem 3 hypotheses too narrow; Prop. 2(e) phrased for PS only | Accepted. Any G ⊇ PS; θ acts on extra gauge sectors by their parity; unbroken-group labels |
| S3 | "whatever happens at lower scales" unsupported | Accepted. Sylvester's law of inertia (R6) |
| S4 | §0 item 5 contradicts itself; ignores the non-linear route | Accepted. Linear = H8 first door, non-linear = H8 second door; GR analogy dropped |
| S5 | §5 incomplete (non-linear constraint; first/second class; route (c) allows unprotected relations) | Accepted. Route (d) added; (b)/(c) relation and (c)'s couplings stated; (a)'s caveats added |
| S6 | escape criterion and θ_u's name | Accepted. "p and q both odd"; θ_u = τ_u T_g |
| m1–m12 | Corollary hypothesis; C1 tautology; table provenance; C3 docstring; GM citation and causality; identified-reading step; spinor lifts; gauge for route (b); literature; precedents; novelty; menu content | All accepted; run 3 carries the script fixes (C1, C1b, C3 and C6 docstrings) |
