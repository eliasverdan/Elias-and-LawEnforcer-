# Door H8, first way: unitary representations of Spin(6,4) beyond the minimal one (16 October 2026)

*Exploratory, not pre-registered. A scoping note commissioned by the session that keeps the dynamics blueprint, to
answer the question its §3.2 item 5 leaves for door H8's first way. Exact checks only. Refereed the same day
(`working/referee.txt`: 3 MUST-FIX, 11 SHOULD-FIX and 21 MINOR findings, all accepted after checking against the
record and the scripts; §9). Nothing here edits the blueprint, SPEC.md, START_HERE.md, PAPERS.md, a paper or canon/,
and nothing is committed. The wording stays at the record's level: kinematics derived, dynamics declared.*

Labels:
- **[R]** record: file and section, or a restatement label.
- **[L]** literature, located by the two literature reports in `working/` (`L1_small_reps.txt`,
  `L2_general_theory.txt`); each entry there says how the source was read (full text, abstract, or a named
  secondary source). **[L + I]** marks a locator's own specialisation of a located statement.
- **[C]** computed here; the script and its check are named. "Referee R#" cites the referee's own checks.
- **[A]** short algebra done here.
- **[I]** inference.

Aliases (paths from the repo root): BP = `spectral_route_2026-09/notes/dynamics_blueprint_2026-10/NOTE.md`;
SPEC = its `SPEC.md`; MR = `spectral_route_2026-09/notes/minimal_rep_2026-10/NOTE.md`; H9N =
`spectral_route_2026-09/notes/door_h9_redundancy_2026-10-15/NOTE.md`; GBM =
`spectral_route_2026-09/notes/gauge_bundle_mechanisms_2026-10-14/NOTE.md`; RS = `restatement_paper/restatement.tex`;
L1, L2 = the two literature reports.

Scripts, all in `working/`, run with the Store Python 3.11.9 (SymPy 1.14.0). Arithmetic is exact (Python fractions);
SymPy supplies the lattice determinants, Lie-algebra matrices, ranks, nullspaces and symbolic identities. Logs are
the `*_runN_output.txt` files beside each script; the reference run is named.

| script | what it checks | reference log, result |
|---|---|---|
| `h8_common.py` | root data, K-type labels, Casimirs, Freudenthal multiplicities, Racah–Speiser | (helpers) |
| `h8_group_facts.py` | F1–F5: the centre ℤ₄, the classes, k maximal, no colour-singlet doublet in g, parity | run 1, 36/36 |
| `h8_discrete_series.py` | D1–D5: the 20 chambers, lowest K-types, SM exclusion, Blattner multiplicities | run 3, 293/293 (runs 1–2: §8) |
| `h8_aq_modules.py` | Q1–Q4: 256 θ-stable parabolics, bottom layers, SM bottom layers (exact), ladders | run 1, 240/240 |
| `h8_good_range_minima.py` | G1–G2: the smallest good-range bottom layers, exact (no λ-box) | run 1, 3/3 |
| `h8_dirac.py` | S0–S3: spin module, Dirac index of the finite 16, Dirac-inequality bounds | run 1, 25/25 |
| `h8_candidates.py` | C1–C5: the 13 towers with an SM bottom layer, their rungs, dim u, index sizes, r_G | run 3, 59/59 (runs 1–2: §8) |
| `h8_principal.py` | P1–P4: the minimal parabolic, M, Frobenius multiplicities, (S⁺ − S⁻) on M | run 1, 30/30 |
| `referee_h8_checks.py` | the referee's independent checks R1–R14 | 50/50 |

## 0. Short answer

1. **Scalars: CLOSED (theorem for the symmetry statement; the loop instability is [I], as in MR; protection from
   outside G is declared, or excluded by strict K2 with K3), for every unitary representation** (§5.1, Proposition 1).
   - Exact Spin(6,4) symmetry makes the rungs degenerate, so the mass operator breaks G to the gauge group K, and no
     subalgebra lies between k and g [R: MR §3; C: F3].
   - The projection onto the lowest K-type commutes with K, Lorentz transformations and left–right parity, so the
     lowest rung's mass is a free parameter: its vanishing is one real condition that no symmetry imposes [A].
   - g = so(6,4) contains no colour-singlet SU(2)_L doublet, so no breaking of G that keeps SU(3)_c and T3L has a
     Higgs-like Goldstone boson [C: F4]. No tower carries a G-equivariant shift symmetry either, since
     H¹(g,K; X) = 0 for every non-trivial irreducible unitary X [L: VZ Thm 8.1; C: r_G = 4].
   - A G-invariant quartic couples the lowest rung to every heavy rung, so loops shift its mass by a loop factor times
     the heavy scale squared, as MR §4.3 found for the minimal representation [I].
   - The argument is representation-independent almost automatically: once masses are only K-invariant, G enters
     only through the list of K-types and any G-invariant interactions imposed (§1). MR §4.2 and §4.4's arguments
     concern g and K alone, so they already held for every representation; BP §2.3 had read them as specific.
   - "CLOSED" here means that the towers supply no protection beyond what the separated reading already declares,
     and add heavy coloured rungs that worsen the ordinary hierarchy problem.

   This covers the electroweak bidoublet (1,2,2) and the Pati–Salam-breaking (10,1,3).
2. **Fermions: chirally protected, and OPEN-GENERIC (§5.2).**
   - The centre of Spin₀(6,4) is ℤ₄ = ⟨ω⟩ with ω² = c = exp(3πi(B−L)), GBM §2's Spin-ℤ₄ element [R; C: F1]. On a
     fermionic tower ω is +i or −i on every K-type, and conjugation exchanges the two [C: F2]. So a single fermionic
     tower admits no Pati–Salam-invariant bilinear mass at all: the family cannot be lifted by K, without any cost in
     colour and without ghosts.
   - Heavy rungs therefore need partner towers of the opposite class. The massless content is then the chiral excess
     between the towers, an index, and N_f families need that excess to be exactly N_f·16.
   - The towers that carry the index must have the finite 16's infinitesimal character. They are A_q(λ) modules in
     the good range, and none of them contains a family K-type [C: S2, S3; L].
   - The condition can be met for every N_f [L + I]. The heavy masses stay free K-invariant parameters, and nothing
     is derived: a generic left–right Pati–Salam model with vector-like heavy fermions has the same low-energy
     content (the genericity screen, S4). The protection holds against bilinear masses only; symmetric mass
     generation is a further generic channel [R: GBM B3].
3. **Where the Standard-Model K-types live (§2.3, §3, §4)** [C].
   - None occurs in any discrete series, or in any A_q(λ) in the good range. A unitary representation with real
     infinitesimal character Λ that contains (1,2,2), a family K-type or (10,1,3) has |Λ|² ≤ 23, 85/4 or 15
     respectively, all below |ρ|² = 30 (the Dirac inequality).
   - Among the classes examined, they occur as lowest K-types only in representations with small infinitesimal
     character: the minimal representation ((1,2,2); Gelfand–Kirillov dimension 7; closed by MR), the hyperboloid
     π₊,₁ ((6,1,1); GK 8), thirteen fair or weakly fair A_q(λ) (modules of GK dimension at most 14 to 18, listed in
     §3.2), and principal series (GK 20).
   - Each K-type is also the lowest K-type of exactly one irreducible tempered representation with real infinitesimal
     character [L: L2 item 8]; for (1,2,2) it is a constituent of a minimal-parabolic principal series [C: P3].
   - The discrete series' lowest K-types have K-Casimir at least 68 (bosons) and 341/4 (fermions), against 3 to 13
     for the Standard-Model content.
4. **Verdict (§6).** Door H8, first way: **CLOSED (theorem) for scalar matter; the fermion residue is
   OPEN-GENERIC.** BP §8 kept this door as "the one bundle-specific way left for so(6,4) to act on matter linearly
   and healthily". In no unitary representation does it give a light Higgs without an unprotected tuning, and it
   gives a light family only generically. For the table, the recommendation (§7) is to split the H8 row into three
   sub-doors, as was done for H3. Propagating this is a separate turn.
5. **Known and new.**
   - Known: all the representation theory used (§3, with sources); MR's failure modes and their g-and-K arguments
     (MR §4.2, §4.4); the Spin-ℤ₄ element with z² = c (GBM §2); an index argument on a tower (the KK repair's F1,
     `../kk_repair_2026-09-27/SYNTHESIS.md`).
   - New here: the ℤ₄ chirality lemma applied to towers (Proposition 2); the sharpening of MR §4.4 to Standard-Model
     quantum numbers and every colour-preserving breaking (F4); the absence of shift symmetries (H¹ = 0); the map of
     the Standard-Model K-types across the classes; the Dirac-inequality bounds; the index condition and its necessary
     conditions (Proposition 4).

## 1. The question and the record

**The door** [R].
- H8 (BP §1.3): "Finitely many fields carry a non-trivial representation of so(6,4), or of a non-compact simple
  subalgebra of it, and their kinetic form is invariant under it." Dropped, it allows infinitely many fields.
- BP §2.3, "H8 dropped, first way": the minimal representation is CLOSED (tested) as dynamics. "The mass-rule
  step … holds for any unitary representation. But it costs nothing in the separated reading, where the gauge group
  supplies K (MR §2.1). The other failures are specific to the minimal representation. So other unitary
  representations are untested, with no expectation either way [I]."
- BP §3.2 item 5, what would close it: "A representation-independent reason that the lightest K-type needs an
  unprotected tuning would close it."
- BP §8: with H9 closed by theorem (H9N), "the one bundle-specific way left for so(6,4) to act on matter linearly and
  healthily is H8's first door". H9N §0 item 5 says the same.

**Why the minimal representation closed** [R: MR §3–§5, §7].
- A mass rule needs a choice of K, since exact SO(6,4) makes the rungs degenerate.
- The light Higgs rung (1,2,2) needs the tuning A ≈ −4B in m² = A + Bλ², which loops undo.
- Goldstone protection either breaks colour (inside the fibre) or brings the ghosts back (a non-compact coset).
- Only rung 0 can have a Yukawa coupling to two families.

**What the record has on other representations.** Searched: "discrete series", "Blattner", "Zuckerman",
"principal series", "complementary series", "Vogan", "cohomological induc", "unipotent", "Binegar", "Gross–Wallach".
- The hits outside MR are the July–September harmonic analysis of the fibre as a symmetric space:
  - `gates/200-299/D2_PLANCHEREL_MEASURE_THEOREM_v94.md`, `D2_ABSOLUTE_PLANCHEREL_NORMALIZATION_v94.md`,
    `FULL_S9_PLANCHEREL_CARRIER_INVENTORY_v94.md`, `FULL_CARRIER_WEAK_ACTION_THEOREM_v94.md`,
    `UNREDUCED_CARTAN_LICHNEROWICZ_DECISION_v94.md`;
  - `gates/500-599/CURVED_FIBRE_SPINOR_OPERATOR_GATE_v94.md` and its scripts (GL⁺(4,ℝ)/SO⁺(3,1));
  - the monolith, and an external paper in `literature/austermann_2026/`.
- That work concerns GL(4,ℝ)/SO(1,3) and SL(4,ℝ), which have no discrete series because rank SL(4,ℝ) = 3 ≠ 2 =
  rank SO(4). It is a different group acting on a different space.
- The record has no unitary representation of SO(6,4) on matter beyond MR's. It does have the Spin-ℤ₄ element
  z = (i·1₄, 1, −1) with z² = c (GBM §2, survey B), which is this note's ω, and an index on a tower (the KK repair's
  F1: "the tower itself is vectorlike: the Dirac index is 0").

**The setting used here.**
- Matter is a field Φ(x) valued in a unitary representation (H_π, π) of G = Spin₀(6,4) or SO₀(6,4), irreducible or a
  finite sum, either a Lorentz scalar or a Weyl spinor.
- Its kinetic term is the G-invariant positive inner product, so the tower itself has no ghosts (H0a holds for it).
- Its mass operator is K-invariant and self-adjoint. K = (Spin(6) × Spin(4))/ℤ₂ = G_PS is supplied by the gauge
  group, as in the separated reading [R: MR §2.1; SPEC K1]. Left–right parity is kept [R: `prop:parity`].
- Strict K2 holds: (−1)^{2s} c = +1 on every state [R: SPEC K2].
- "Rungs" are K-types, and the light Standard-Model states are to be the lowest ones.
- **What "carries a unitary representation of G" adds** [A, from the referee's S1]. The free kinetic form
  ⟨∂Φ, ∂Φ⟩ is invariant under the whole unitary group of H_π, and any positive K-invariant kinetic form becomes the
  G-invariant one under a K-equivariant field redefinition. So, with K-invariant masses and K gauge couplings, G
  enters only through the list of K-types with their multiplicities and through any G-invariant interactions one
  imposes. This is why the scalar closure (§5.1) is representation-independent.
- **H8's subalgebra clause** [A]. If the kinetic form is invariant under K (gauge invariance) and under a non-compact
  simple g′ ⊂ so(6,4), then g′ ⊄ k, so the algebra generated by k and g′ is g, because k is maximal (§2.2). The matter
  then carries a unitary representation of g, and the note applies.

## 2. Representation-independent facts

### 2.1 K, the centre and the four classes [A + C: F1, F2, F5]

- **K is the Pati–Salam group.** The maximal compact subgroup of Spin₀(6,4) is (Spin(6) × Spin(4))/ℤ₂ =
  (SU(4) × SU(2)_L × SU(2)_R)/⟨(−1,−1,−1)⟩ = G_PS, the group of the global form 𝒦6 [R: `prop:spinps`]. Its weight
  lattice is the D5 weight lattice P (all coordinates integral, or all half-integral); SO₀(6,4) has the integral
  weights.
- **The centre is ℤ₄** [C: F1; referee R2].
  - Z(Spin₀(6,4)) = P/Q = ℤ₄, generated by ω = exp(2πi ϖ₅) with ϖ₅ = (½,…,½). [P : Q] = 4, and the Smith normal form of
    the D5 Cartan matrix is diag(1,1,1,1,4) (referee R2).
  - Z(K) has order 8, and Z(G) is exactly its part that acts trivially on p.
  - ω acts on a weight x by exp(πi Σxᵢ), and ω² = c = exp(3πi(B−L)) holds identically on P.
  - ω is GBM §2's z = (i·1₄, 1, −1), since (i,1,−1) ~ (−i,−1,1) modulo (−1,−1,−1) [R]. In a Cl(6,4) model it is the
    volume element Γ₁⋯Γ₁₀, which squares to −1 and is +i exactly on the 16 (referee R2).
- **Every irreducible representation has one ω-character** [C: F2]. Every root has even coordinate sum, so U(g)
  moves weights within one coset of Q, and Schur's lemma makes ω a scalar. There are four classes:
  - bosons (c = +1): ω = +1 (the adjoint class) or ω = −1 (the vector class);
  - fermions (c = −1, genuine representations of Spin₀(6,4)): ω = +i (the 16's class) or ω = −i (the 16̄'s class).
- **Strict K2 holds tower by tower.** c = ω² is central, so it is constant on an irreducible tower. A fermionic tower
  is genuine, so it has c = −1 on every state and contains no Pati–Salam singlet; a bosonic tower factors through
  SO₀(6,4). Strict K2 therefore costs nothing once fermion towers are genuine [A].
- **Conjugation and parity exchange the fermion classes** [C: F2, F5]. The dual K-type has highest weight −w₀μ
  (x₃ → −x₃ on so(6)); it moves ω = +i to −i. Left–right parity (x₅ → −x₅) also exchanges +i and −i.

| K-type | highest weight (so(6); so(4)) | dim | ω | c | C_SU4 | C_L | C_R | C_K |
|---|---|---|---|---|---|---|---|---|
| (1,2,2) electroweak bidoublet | (0,0,0; 1,0) | 4 | −1 | +1 | 0 | 3/4 | 3/4 | 3 |
| (4,2,1) family, left | (½,½,½; ½,½) | 8 | +i | −1 | 15/4 | 3/4 | 0 | 21/4 |
| (4̄,1,2) family, right | (½,½,−½; ½,−½) | 8 | +i | −1 | 15/4 | 0 | 3/4 | 21/4 |
| (10,1,3) PS-breaking Higgs | (1,1,1; 1,−1) | 30 | −1 | +1 | 9 | 0 | 2 | 13 |
| (10̄,3,1) its partner | (1,1,−1; 1,1) | 30 | −1 | +1 | 9 | 2 | 0 | 13 |
| (6,1,1) colour sextet | (1,0,0; 0,0) | 6 | −1 | +1 | 5 | 0 | 0 | 5 |
| (15,2,2) menu bidoublet | (1,1,0; 1,0) | 60 | −1 | +1 | 8 | 3/4 | 3/4 | 11 |

C_K = C_SO6 + C_SO4 = ⟨μ, μ + 2ρ_c⟩ in MR's units (vector of so(6): 5; vector of so(4): 3), with ρ_c = (2,1,0; 1,0)
and C_SO4 = 2(C_L + C_R). The family 4 is the so(6) spinor (½,½,½).

### 2.2 k is maximal, and g has no colour-singlet weak doublet [C: F3, F4; referee R1, R3]

- p = (6,2,2) is K-irreducible: the K-type with highest weight (1,0,0; 1,0) has dimension 24 and its weights are the
  24 noncompact roots. So if k ⊂ h ⊆ g, then h = k ⊕ (h ∩ p) with h ∩ p a K-submodule of p, and h is k or g [A]. This
  is MR §3's "nothing lies between K and SO(6,4)", checked here.
- Every weight of g with T3L = ±½ lies in p and has a non-zero SU(3)_c projection; the 6 of SU(4) branches to 3 ⊕ 3̄;
  and k = (15,1,1) ⊕ (1,3,1) ⊕ (1,1,3) has no SU(2)_L doublet. So g restricted to SU(3)_c × SU(2)_L × U(1)_Y contains
  no (1,2)_{±½}: the T3L = ±½ weights carry hypercharges ±1/6 and ±5/6, all on colour triplets (referee R3).
- [A] The Goldstone bosons of a breaking G → H lie in g/h. So no breaking of G whose unbroken group contains SU(3)_c
  and T3L (in practice the Standard-Model group) has the Higgs doublet among its Goldstone bosons. This concerns g
  alone, so it holds whatever representation the matter carries. It refines MR §4.4, which showed that so(6,4) has no
  (1,2,2) piece and that SO(1,4) needs a fifth direction that breaks SU(3)_c.

### 2.3 The Dirac inequality as a filter [L + C: S0–S3; referee R4]

- **The tool** [L: L2 item 6a–6b]. For a (g,K)-module X with infinitesimal character Λ, Parthasarathy's Dirac
  operator on X ⊗ S (S the spin module of p) satisfies D² = |γ + ρ_c|² − |Λ|² on the K-type γ. For unitary X, D² ≥ 0:
  the Dirac inequality (Parthasarathy 1972; Vogan–Zuckerman 1984 Lemma 4.2; a K-type form in Huang 2015 Thm 1.5). By
  Huang–Pandžić (2002), a K-type γ of the Dirac cohomology forces Λ to be W-conjugate to γ + ρ_c.
- **The spin module** [C: S1]. S (dimension 2¹² = 4096) restricted to K is the sum of the 20 K-types ρ_n(C) = ρ_C −
  ρ_c, one for each positive system C containing the compact one, each once. Their dimensions add up to 4096, the
  grading S⁺/S⁻ follows the parity of the number of noncompact roots changed, and every K-type of S has ω = +1.
- **The bounds** [C: S3; referee R4 by full weight-multiset decomposition]. For a K-type μ, B(μ) = min |γ + ρ_c|² over
  the K-types γ of μ ⊗ S. A unitary representation with real infinitesimal character Λ that contains μ has
  |Λ|² ≤ B(μ).

| K-type | B(μ) |
|---|---|
| (1,2,2), (6,1,1) | 23 |
| (4,2,1), (4̄,1,2) | 85/4 |
| (10,1,3), (10̄,3,1), (15,2,2) | 15 |
| controls: the minimal representation's rungs (6,3,3), (20′,4,4) | 15 (saturated) |
| control: the trivial K-type | 30 = |ρ|² (saturated by the trivial representation) |

  The minimal representation has infinitesimal character (1,3,2,1,0), so |Λ|² = 15 [L: KØ-I Thm 3.6.1, via L1; R: MR
  §2.1's Casimir −15 = |Λ|² − |ρ|²]. It contains (1,2,2) (B = 23 ≥ 15), and its rungs 1 and 2 saturate the bound. That
  is consistent with the non-zero Dirac cohomology Zhao (2024) reports for these minimal representations
  [L: L1 item 5].
- **Consequence** [A; referee R7].
  - In the good range of an A_q(λ), and for every discrete series, λ + ρ is regular dominant and lies in P. Then
    ⟨λ + ρ, α⟩ ≥ 1 on simple roots, so (λ + ρ) − ρ is dominant and |λ + ρ|² ≥ |ρ|² = 30; for genuine representations,
    |λ + ρ|² ≥ |ρ + ϖ₁₆|² = 165/4. Every bound above is below 30.
  - So **no Standard-Model K-type occurs in any discrete series, in any good-range A_q(λ), or in any unitary
    representation with the finite 16's infinitesimal character.**
  - An SM K-type needs |Λ|² ≤ B(μ) < 30. For integral Λ (Λ in P) this forces Λ to be singular. Non-integral real Λ
    (complementary series, for instance) and non-real Λ are not constrained further; a regular non-integral example
    with |Λ|² = 39/4 exists (referee R7).

## 3. The classes, their lowest K-types and rung spacing

### 3.1 Discrete series [L + C: D1–D5]

- **Theory** [L: L2 items 1–2]. Harish-Chandra's parametrisation: the parameter λ is regular with λ + ρ in the
  torus's weight lattice, and the lowest K-type is Λ = λ + ρ_n − ρ_c, with multiplicity one (Knapp 1986, Thm 9.20,
  read through Hochs's notes and Goette–Semmelmann). Knapp, as those sources render him, puts the other K-types in
  Λ plus sums of all positive roots. The sharper form, sums of positive noncompact roots, is Schmid's and
  Hecht–Schmid's (Vogan's 2013 slides). The multiplicities follow from Blattner's formula (Hecht–Schmid 1975, via
  Miličić–Romanov Thm 6.2).
- **Chambers** [C: D1]. There are |W(D5)|/|W_K| = 1920/96 = 20 positive systems containing the compact one, each with
  12 positive noncompact roots.
- **Minimal parameters** [C: D2]. The bosonic minimum is λ = ρ_C, which gives Λ = 2ρ_n. The two fermionic minima are
  w_C(ρ + ϖ₁₆) and w_C(ρ + ϖ₁₆̄), the infinitesimal characters of the finite 16 and 16̄; an exhaustive search over
  half-integral vectors with |λ|² ≤ 165/4 confirms them. The 16's parameter gives the class +i in every chamber.

| chambers | lowest K-type at λ = ρ_C | C_K | at λ = w_C(ρ + ϖ₁₆) | C_K |
|---|---|---|---|---|
| 0, 5 | ([8,0,0],1,1), ([0,0,8],1,1) | 72 | ([9,0,0],2,1), ([0,0,9],1,2) | 357/4 |
| 1–4, 6–9 | ([6,0,2],3,3), ([4,0,4],5,1), ([4,2,0],5,5), ([2,2,2],7,3) and mirrors | 68 | ([7,0,2],4,3) etc. | 341/4 |
| 10–15 | (105,9,1), (35,7,7), (84,9,5) and mirrors | 72 | ([1,4,0],10,1) etc. | 357/4 |
| 16, 17 | (20′,11,3), (20′,3,11) | 76 | (60,12,3), (60̄,3,12) | 373/4 |
| 18, 19 (quaternionic) | (1,13,1), (1,1,13) | 84 | (4,14,1), (4̄,1,14) | 405/4 |

  SU(4) labels in brackets are Dynkin labels [a₁,a₂,a₃], with the 4 = [1,0,0].
- **The quaternionic chambers** (all positive noncompact roots with T3L = +½, or all with T3R = +½) carry Gross and
  Wallach's quaternionic discrete series [L + I: L2 item 5, via Loke 2000; the d = 6 ranges are L2's specialisation].
  There the lowest K-type is S^{k−2}(ℂ²) ⊗ 1, and the discrete series start at k ≥ 13. On Spin₀(6,4) only even k
  occurs: G_PS needs (−1)^t = (−1)^{2j_L+2j_R}, with t the SU(4) quadrality (the number of boxes, here taken mod 2).
  So the first is k = 14, with S¹² = (1,13,1), which matches the table.
- **Minima over all discrete series** [C: D5, with a certificate]. The lowest K-type has C_K ≥ 68 for ω = +1, ≥ 81 for
  ω = −1, and ≥ 341/4 for ω = ±i.
- **Rung spacing** [C: D4, run 3]. m(Λ) = 1 in all 40 cases checked. The level-one K-types Λ + β (β a positive
  noncompact root) lie 2 to 26 units of C_K above Λ, with Blattner multiplicities from 1 to 12 (the distinct values
  are 1, 2, 3, 4, 5, 6 and 12).
- **Standard-Model content: none** [C: D3; referee R8]. In every chamber, every admissible λ has λ − ρ_C dominant, so
  Λ = 2ρ_n + ν with ⟨ν, ρ_C⟩ ≥ 0. Every K-type is Λ plus positive roots, each with ⟨β, ρ_C⟩ > 0. So a K-type μ needs
  ⟨μ − 2ρ_n(C), ρ_C⟩ ≥ 0. That fails for every Standard-Model K-type in every chamber; the largest value is −24.
  The test holds with either form of the K-type support. §2.3 gives a second, independent proof.

### 3.2 Cohomologically induced modules A_q(λ) [L + C: Q1–Q4, G1–G2, C1–C5]

- **Theory** [L: L2 item 3].
  - Vogan–Zuckerman 1984, Thm 5.3, for λ admissible in their sense (⟨α, λ⟩ ≥ 0 on Δ(u)): A_q(λ) has infinitesimal
    character λ + ρ, the bottom-layer K-type μ₀ = λ + 2ρ(u ∩ p), and every K-type in μ₀ + ℕ·Δ(u ∩ p).
  - Knapp–Vogan 1995: the ranges are good (⟨λ + ρ, α⟩ > 0 on Δ(u)), weakly good (≥ 0), fair (⟨λ + ρ(u), α⟩ > 0) and
    weakly fair (≥ 0) (Defs 0.49, 0.52). For one-dimensional weakly fair data the cohomology vanishes outside degree S
    (Thm 0.53); A_q(λ) is then unitary or zero (Thm 0.54), and may be reducible (remark after Thm 0.53).
  - Beyond the admissible range, the support statement, the multiplicity-one bottom layer (KV §V.6) and the
    generalised Blattner formula come from Oshima's survey, a secondary source (L2 items 3c, 3e).
- **The parabolics** [C: Q1]. There are 256 θ-stable parabolics up to K-conjugacy: 20 Borel (the discrete series), 1
  with u = 0, and 15 maximal. The maximal ones include:
  - so(4,4) ⊕ u(1) and so(6,2) ⊕ u(1), Kobayashi's hyperboloid families;
  - four with Levi u(3,2);
  - the quaternionic su(2) ⊕ su(4) ⊕ u(1).
- **Good range** [C: G1, exact]. The smallest good-range bottom layers have C_K = 32 for ω = +1 ((105,1,1), from
  so(4,4) ⊕ u(1)), 45 for ω = −1 (([0,5,0],1,1), same q), and 261/4 for ω = ±i (([5,0,0],8,1) and mirrors, from u(3,2)).
  No Standard-Model K-type is a good-range bottom layer (G2), as §2.3 requires.
- **Standard-Model bottom layers** [C: Q3, exact for every λ; C1–C3].
  - For each SM K-type μ and each q, λ = μ − 2ρ(u ∩ p) must be a character of l in the weakly fair range. There are
    thirteen solutions (below; the mirror rows hold two each).
  - None is admissible in Vogan–Zuckerman's sense, so their Thm 5.3 does not cover them [C: C3, run 3; referee R9b].
    For these modules the statements rest on Knapp–Vogan and Oshima:
    - each is non-zero: the generalised Blattner formula gives m(μ₀) = 1 [C: C1], and the cohomology vanishes
      outside degree S;
    - each is unitary (Thm 0.54) and of finite length, possibly reducible;
    - the constituent containing μ₀ is an irreducible unitary tower whose K-types lie in μ₀ + ℕ·Δ(u ∩ p).
  - The referee's R14 checks the generalised Blattner formula on windows (three towers, every K-type of the class
    with C_K ≤ 30): non-negative, supported in μ₀ + ℕ·Δ(u ∩ p), with the level-one values below.
  - dim u bounds the Gelfand–Kirillov dimension, since the associated variety lies in K_C·(u ∩ p) [I]; equality holds
    when the module is irreducible.

| bottom | Levi l₀ | H | λ | range | Λ = λ + ρ | |Λ|² | B | dim u | level-one rungs: ΔC_K (K-type × mult) |
|---|---|---|---|---|---|---|---|---|---|
| (1,2,2) | su(1,1)² ⊕ su(2,1) ⊕ u(1) | (1,1,0; 1,0) | (−3,−3,0; −3,0) | weakly fair | (1,0,1; −1,0) | 3 | 23 | 15 | 6: (6,1,3), (6,3,1); 10: (6,3,3) |
| (1,2,2) | su(2,2) ⊕ u(1)² | (2,0,0; 1,0) | (−4,0,0; −3,0) | weakly fair | (0,2,1; 0,0) | 5 | 23 | 14 | 2: (6,1,1); 6: (6,1,3), (6,3,1); 10: (6,3,3)×2 |
| (1,2,2) | su(1,1)² ⊕ u(1)³ | (3,1,0; 2,0) | (−4,−2,0; −3,0) | weakly fair | (0,0,1; 0,0) | 1 | 23 | 18 | 2: (6,1,1); 6: ×2 each; 10: (6,3,3)×5 |
| (4,2,1) | su(2,2) ⊕ u(1)² | (2,1,1; 1,1) | −(7,3,3; 3,3)/2 | weakly fair | (½,3/2,½; −½,−3/2) | 21/4 | 85/4 | 14 | 6: (20,1,2); 10: (20,3,2) |
| (4,2,1) | su(1,1)² ⊕ u(1)³ | (3,2,1; 2,1) | −(7,5,1; 5,1)/2 | weakly fair | (½,½,½; −½,−½) | 5/4 | 85/4 | 18 | 4: (4̄,3,2); 6: (20,1,2); 10: (20,3,2)×3 |
| (4̄,1,2) ×2 | the two mirrors (x₃, x₅ → −x₃, −x₅) | | | weakly fair | | 21/4, 5/4 | 85/4 | 14, 18 | as above, conjugated |
| (10,1,3) | su(2,2) ⊕ u(1)² | (2,1,1; 1,−1) | (−3,−1,−1; −1,1) | fair | (1,2,1; 0,1) | 7 | 15 | 14 | 6: (45,2,2); 12: (45,2,4) |
| (10,1,3) | su(1,1)² ⊕ u(1)³ | (3,2,1; 2,−1) | (−3,−2,0; −2,0) | weakly fair | (1,1,1; 0,0) | 3 | 15 | 18 | 4: (15,2,4); 6: (45,2,2); 12: (45,2,4)×3 |
| (10̄,3,1) ×2 | the two mirrors | | | fair, weakly fair | | 7, 3 | 15 | 14, 18 | as above, mirrored |
| (6,1,1) | so(4,4) ⊕ u(1) | (1,0,0; 0,0) | (−3,0,0; 0,0) | fair | (1,3,2; 1,0) | 15 | 23 | 8 | 10: (20′,2,2) |
| (15,2,2) | su(1,1)³ ⊕ u(1)² | (2,1,0; 1,0) | (−3,−2,0; −2,0) | fair | (1,1,1; 0,0) | 3 | 15 | 17 | 4: (64,1,1); 6: (10,3,3), (10̄,3,3); 8: (64,1,3), (64,3,1) |

  - None is in the good or weakly good range, and every |Λ|² respects its Dirac bound [C: C1].
  - The (6,1,1) entry is Kobayashi's hyperboloid representation π₊,₁. It shares the minimal representation's
    infinitesimal character (1,3,2,1,0), as KØ-II (5.5.5) places it next to the minimal representation
    [L: L1 item 1].
  - A family tower never contains the other family K-type. For the partner K-type ν, ⟨ν − μ₀, ρ(u)⟩ = −3 or −1 < 0,
    while every K-type ν′ of the tower has ⟨ν′ − μ₀, ρ(u)⟩ ≥ 0 [C: C4, given the support statement]; the referee's R14
    finds the partner's multiplicity 0 directly. So the 16 needs two towers, a parity pair. Left–right parity composed
    with conjugation exchanges them [A].
- **The maximal parabolics' ladders** [C: Q4, matching L1 and L2; support only, no multiplicities].
  - so(4,4) ⊕ u(1): bottom layers (1,1,1), (6,1,1), (20′,1,1), (50,1,1), (105,1,1), … These are Kobayashi's π₊,λ with
    lowest K-type H^λ(ℝ⁶) ⊗ 1, λ = 0, 1, 2, … (KØ-II Fact 5.4). The good range starts at λ = 4.
  - so(6,2) ⊕ u(1): (1,3,3), (1,4,4), (1,5,5), …, which are π₋,λ with lowest K-type 1 ⊗ H^{λ+2}(ℝ⁴).
  - Levi u(3,2): (1,1,3) or (1,3,1) at the edge of the weakly fair range, then (4̄,1,4), (10̄,1,5), …
  - Quaternionic: (1,7,1), (1,9,1), …, Gross–Wallach's weakly fair continuations, k ≥ 8 and even.
  - The steps to μ₀ + β along these ladders are 8 to 22 units of C_K. Kobayashi–Ørsted's K-type lists confirm the
    first steps of π₊,₀ and π₊,₁ (8 and 10).

### 3.3 Small and unipotent representations [L: L1 items 1–5]

- **The minimal representation.** Its K-types are H^a(ℝ⁶) ⊗ H^{a+1}(ℝ⁴) and its infinitesimal character is
  (1,3,2,1,0) (KØ-I Thm 3.6.1). It is the theta lift of the trivial representation of SL(2,ℝ) (Huang–Zhu Prop 3.2
  and Remark A; KØ-III §1.2). It is not a weakly fair A_q(λ): KØ-I Thm B(4) places it at the parameter −1 of the π₊
  family, outside the weakly fair range [L + I: L1's reading of the subscripts], and the referee's R10 finds no
  weakly fair λ, for any q, with that infinitesimal character and a rung as bottom layer. CLOSED [R: MR].
- **Hyperboloid discrete series** (KØ-II Fact 5.4; Kobayashi, Mem. AMS 462, Thm 3). These are bosonic, with lowest
  K-types H^λ(ℝ⁶) ⊗ 1 or 1 ⊗ H^{λ+2}(ℝ⁴) and Gelfand–Kirillov dimension 8. The one menu K-type at the bottom is the
  colour sextet (6,1,1), at λ = 1.
- **Other bosonic small representations.**
  - The theta lift of the trivial representation of Sp(4,ℝ) has lowest K-type 1 ⊗ Λ²ℝ⁴ = (1,3,1) ⊕ (1,1,3) and GK
    dimension 10 (Huang–Zhu Prop 2.2).
  - Knapp's π′₀ (Trapa; Paul–Trapa Thm 1.2) has lowest K-type (1,3,1) [L + I: L1's substitution].
  - Gross–Wallach's continuations at k = 4 and 6 have lowest K-types (1,3,1) and (1,5,1) [L + I: L2's
    specialisation].
  - None has a Standard-Model K-type at the bottom.
  - Li's classification: an irreducible unitary representation of rank below r_G is a character times a theta lift
    (Li, Compositio 71 (1989), Thm 4.8). For SO(6,4), L1 specialises this to r_G = 4 and "low rank = characters and
    theta lifts from SL(2,ℝ)" [L + I].
- **Genuine small representations.**
  - The genuine families located (Knapp–Trapa π′_s with s odd; Barbasch–Tsai's six representations, lowest K-types
    (1,4,1), (1,5,2), … by L1's substitution) are genuine only for the universal, four-fold cover. They are spinorial
    on Spin(4) and tensorial on Spin(6), so they are not representations of Spin₀(6,4) (Barbasch–Tsai §6's parity
    rule).
  - For the simply connected group there is exactly one minimal (g,K)-module (Tamori 2019, as cited by Zhao).
  - No genuine small representation of Spin₀(6,4) itself was located in the literature. The weakly fair A_q(λ) of
    §3.2 with bottom layer (4,2,1) are genuine representations with a Standard-Model bottom layer, but their modules
    have GK dimension at most 14 and 18, so they are not shown to be small [C + L].
  - MR §2.3's spinor analogue (bottom K-types (4,3,2), (4̄,2,3)) has no located construction (L1's heuristic agrees),
    and was not needed here.

### 3.4 Principal and complementary series [L + C: P1–P4]

- **The minimal parabolic** [C: P1, P2].
  - a is spanned by four commuting boosts, each pairing one V₊ direction with one V₋ direction; it is maximal abelian
    in p (real rank 4), and its centraliser in k is one-dimensional.
  - M = Z_K(a) ≅ SO(2) × (ℤ₂)³ for SO₀(6,4): the SO(2) rotates the two unpaired V₊ directions, and the finite part
    acts by signs εᵢ, with ∏εᵢ = 1, on the paired directions.
- **Frobenius reciprocity** [L: L2 item 7]. The K-types of Ind_P^G(σ ⊗ e^ν) are those τ with Hom_M(τ, σ) ≠ 0, with that
  multiplicity, for every ν (Vogan's 2013 slides: the restriction to K does not depend on ν).
- **SM content** [C: P3].
  - (1,2,2) restricted to M contains each of the four characters εᵢ ⊗ (charge 0) exactly once. In Ind(ε₁ ⊗ e^ν) it is
    the K-type of smallest C_K, with multiplicity one; the trivial K-type is absent.
  - (6,1,1) occurs once, at ΔC_K = 2 above. There is no ladder: the K-types are closely spaced, with growing
    multiplicities ((15,2,2) × 7 and (6,3,3) × 9 already at C_K ≤ 13).
  - Control: the spherical principal series contains the trivial K-type once.
  - Genuine principal series of Spin₀(6,4) contain (4,2,1) for every genuine σ inside (4,2,1)|_M̃, by Frobenius [A].
  - At ν = 0, the constituent of Ind(εᵢ ⊗ e⁰) that contains (1,2,2) is the irreducible tempered representation with
    lowest K-type (1,2,2) and real infinitesimal character [C + L: the Vogan bijection, L2 item 8].
- **Dirac index zero** [C: P4; L: L2 item 6c]. The character of S⁺ − S⁻ vanishes identically on M, so the Dirac index
  of every minimal-parabolic principal series is zero. In general, a representation induced from a proper parabolic
  is not elliptic (Huang 2015 §7, with his Thm 7.3), and K ∩ M fixes a non-zero vector of a ⊂ p, whose Clifford
  multiplication identifies S⁺ and S⁻ as K ∩ M-modules.

### 3.5 The unitary dual is not classified [L: L1 item 6]

- No located source gives a closed-form unitary dual of SO₀(6,4) or Spin₀(6,4).
  - Salamanca-Riba and Vogan (1998) reduce the problem only conjecturally.
  - Adams, van Leeuwen, Trapa and Vogan (2020) give a finite algorithm, implemented in the atlas software.
- So §3's list of classes is not exhaustive. That is why the closure arguments of §5 are representation-independent,
  and why §2.3's filter matters.

## 4. Standard-Model content on the low rungs, under strict K2

| K-type | class (ω), strict K2 | lowest K-type of (among the classes examined) | never in |
|---|---|---|---|
| (1,2,2) | −1, boson: an SO₀(6,4) tower | the minimal representation (closed); three weakly fair A_q(λ); principal series | discrete series; good-range A_q(λ); unitary representations with real |Λ|² > 23 |
| (4,2,1), (4̄,1,2) | +i, fermion: a genuine tower | two weakly fair A_q(λ) each (one family K-type per tower, so a parity pair of towers); genuine principal series | as above, with |Λ|² > 85/4; in particular any tower with the finite 16's infinitesimal character |
| (10,1,3), (10̄,3,1) | −1, boson | one fair and one weakly fair A_q(λ) each; principal series | as above, with |Λ|² > 15 |
| (6,1,1) | −1, boson | the hyperboloid π₊,₁ (fair) | as above, with |Λ|² > 23 |
| (15,2,2) | −1, boson | one fair A_q(λ) | as above, with |Λ|² > 15 |

| class | lowest K-types (examples) | C_K of the lowest | GK dimension | first rung steps ΔC_K |
|---|---|---|---|---|
| minimal representation [R: MR] | (1,2,2) | 3 | 7 | 10, then 14, 18, … (a ladder) |
| hyperboloid π₊,λ, π₋,λ [C: Q4] | (1,1,1), (6,1,1), (20′,1,1); (1,3,3), (1,4,4) | 0, 5, 12; 8, 15 | 8 | 8, 10, 12; 12, 14 (support) |
| weakly fair A_q(λ) with an SM bottom [C: C1–C3] | (1,2,2), (4,2,1), (10,1,3) | 3, 21/4, 13 | ≤ 14 to 18 | 2 to 12 |
| good-range A_q(λ) [C: G1, exact] | (105,1,1); ([0,5,0],1,1); ([5,0,0],8,1) | 32; 45; 261/4 | — | — |
| discrete series [C: D2–D5] | ([6,0,2],3,3), …; ([7,0,2],4,3), … | ≥ 68, 81, 341/4 | 20 | 2 to 26 |
| principal series [C: P3] | (1,2,2), with (6,1,1) next | 3 | 20 | 2; closely spaced, growing multiplicities |

**Reading.**
- Among the classes examined, the low rungs can hold Standard-Model content under strict K2 only where the
  infinitesimal character is small (|Λ|² ≤ 23): the minimal representation, fair and weakly fair A_q(λ) outside the
  good range, and principal series. Only the first two kinds of representation are small in the GK sense.
- Strict K2 costs nothing at the level of towers (§2.1).
- The Yukawa reach is representation-independent [A]. A renormalisable coupling of a bosonic K-type to two families
  needs it inside 16 ⊗ 16 or 16 ⊗ 16̄ restricted to K. MR §2.3's "only rung 0 can couple to two families" is the
  minimal-representation case: in any tower, the K-types outside that finite list reach the family only through
  gauge interactions.

## 5. The closure criterion, both ways

### 5.1 Scalars: a representation-independent reason exists

**Proposition 1 (no protection for a scalar rung).** Let Φ be a Lorentz-scalar field valued in a unitary
representation π of SO₀(6,4), irreducible or a finite sum, with the G-invariant kinetic term and a K-invariant
self-adjoint mass operator M². Let μ₀ be any K-type of π. Then:
1. if M² commutes with G, its eigenspaces are G-subrepresentations (Schur), so splitting the rungs breaks G, and
   every subalgebra between k and g is k or g (§2.2);
2. M² + ε·P_{μ₀}, with P_{μ₀} the projection onto the μ₀-isotypic subspace (with P_{μ₀} + P_{Pμ₀} if parity pairs μ₀
   with another K-type), commutes with K (which contains the centre), Lorentz transformations and left–right parity.
   So no symmetry of the setting fixes the mass of μ₀;
3. no breaking of G whose unbroken group contains SU(3)_c and T3L has a colour-singlet SU(2)_L doublet among its
   Goldstone bosons (§2.2), whatever π is;
4. no tower carries a G-equivariant shift symmetry Φ → π(g)Φ + b(g): that needs H¹(G, π) ≠ 0, and H^i(g,K; X) = 0 for
   i < r_G and every non-trivial irreducible unitary X (Kumaresan's vanishing, VZ Thm 8.1, via L2 item 3a), with
   r_G = min dim(u ∩ p) over proper q = 4 [C: C5].

So "μ₀ light, the other rungs heavy" is one condition on M² that no symmetry of the setting imposes. ∎ [A; C: F3, F4,
C5]

**What it uses.** Item 2 uses nothing about π beyond its K-types, and items 1, 3 and 4 use g alone. That is why the
proposition is representation-independent, and also why it is close to automatic: K-invariance never forbids a
K-invariant scalar mass, and G leaves no protection behind. (§1: with K-invariant masses, the G-invariant kinetic form
adds nothing at the free level.) Items 1–2 are MR §4.2's argument ("K is maximal; K allows a constant term; SO(6,4)
forces degeneracy"), which never used the minimal representation; items 3–4 extend MR §4.4.

**Remarks.**
- **Loops** [I]. A G-invariant quartic ⟨Φ, Φ⟩² = (Σ_n w_n |φ_n|²)² couples μ₀ to every rung. So, by MR §4.3's spurion
  argument, loops of heavy rungs at a scale M shift m₀² by a loop factor times M², in every representation. The
  Pati–Salam gauge loops alone shift it by a loop factor times g²(C_L + C_R)Λ², non-zero on (1,2,2). This is the
  ordinary hierarchy problem, with the tower supplying the heavy scale.
- **Protection from outside G is declared or excluded.**
  - *Supersymmetry.* A supercharge changes (−1)^{2s}, so strict K2 forces c(Q) = −1, and Pati–Salam-neutral
    supercharges are inadmissible [R: SPEC K2]. A c = −1 representation of G_PS needs odd SU(4) quadrality and, by the
    global form, odd 2j_L + 2j_R; the smallest are (4,2,1), (4,1,2), (4̄,2,1) and (4̄,1,2), of dimension 8. So N ≥ 8,
    that is N = 8, which has no chiral matter and contradicts K3, the chiral 16 [R: SPEC K3]. (In N = 8 supergravity
    with SU(4) × SU(2) inside SU(8)_R the states do obey K2; it is K3 that excludes it.) [A, from the referee's S2]
  - *Cosets outside the fibre.* A compact coset (SO(5)/SO(4)) is generic composite-Higgs model building. A non-compact
    coset outside the fibre is equally a declared outside group. MR §4.4's further point, that the minimal
    representation cannot supply the colour-singlet isospin-2 states a non-compact coset's completion needs, is
    specific to it: other towers do contain (1,3,3), (1,4,4) or (1,5,1) [C: Q4, C2; L].
  - *A composite Higgs from fermion towers.* With K gauged, the free towers' accidental symmetry is the unitary group
    of each multiplicity space, whose Goldstone bosons are K-singlets. A doublet pseudo-Goldstone needs a new strong
    force and a declared coset: model building [I].
  - *Conformal symmetry.* so(6,4) contains so(4,2), but G is internal. Identifying part of it with spacetime symmetry
    violates Coleman–Mandula (H7) or gives the identified reading (NG-G2), and the tower scale breaks scale
    invariance anyway [I].
  - *A Higgs inside vector or higher-spin towers.* In four dimensions a vector field carries no independent Lorentz
    scalar; one arises only from higher-dimensional gauge fields, the Kaluza–Klein route [R: BP NG-G5†].
  - *A "square" mass operator.* M² = D†D, with D Parthasarathy's Dirac operator, would protect zero modes only by
    pairing bosons and fermions in X ⊗ S⁺ and X ⊗ S⁻. Every K-type of S has c = +1 (referee R4), so the two carry the
    same c, which violates strict K2 [I].
- **Status.** The symmetry statement is a theorem (elementary); the loop statement is [I], as in MR; the outside-G
  cases are declared or excluded as listed. It answers BP §3.2 item 5 for scalars. The separated reading has the same
  unprotected Higgs mass and is counted OPEN-GENERIC; "CLOSED" here means that the towers add no protection beyond it
  and add heavy coloured rungs that worsen the hierarchy. The (10,1,3) is covered too, though at m_R it needs no
  tuning if the towers sit near m_R.

### 5.2 Fermions: a protected class exists, and it is generic

**Proposition 2 (ℤ₄ chirality).** Let π be an irreducible representation of Spin₀(6,4) with c = −1. Then ω acts on π as
+i or as −i, and π contains no K-type together with its conjugate. Consider left-handed Weyl fermions valued in a
finite sum of such towers. A K-invariant mass term ψ^T ε M ψ pairs a K-type with its conjugate. It therefore pairs
only K-types of towers of opposite classes. In particular, towers of one class admit no Pati–Salam-invariant
bilinear mass term. ∎ [C: F1, F2]

- This is chiral protection by the gauge group's own centre. It costs no colour and brings no ghosts, since the towers
  are unitary.
- It protects against bilinear masses only. Symmetric mass generation can gap anomaly-free sets without bilinears;
  the record already grades it OPEN-GENERIC (GBM B3), which reinforces the generic reading [R].
- [I] Towers of one class only are not a consistent option as they stand. Each is a chiral set of infinitely many
  Pati–Salam multiplets, whose SU(4)³ coefficient, Witten SU(2) parity and Spin-ℤ₄ ℤ₁₆ count (GBM B2) are infinite
  sums that need regularising and generically do not cancel. And without a partner tower every rung stays massless
  until the Pati–Salam and electroweak breakings, which can give masses up to about y·v_R ~ m_R.

**Corollary 3 (the chiral excess).** Let the towers be π_i (class +i) and π′_j (class −i), with a generic Pati–Salam-
invariant mass matrix. The mass matrix is block-diagonal over K-types, with finite blocks. The massless left-handed
fermions then form the virtual K-character

χ_net = Σ_i π_i|_K − Σ_j conj(π′_j)|_K,

its positive part as left-handed states and its negative part as conjugates. N_f protected families, with every other
rung heavy, require χ_net = N_f · 16|_K exactly. ∎ [A]

**Proposition 4 (necessary conditions).** Suppose χ_net = N_f · 16|_K with N_f ≠ 0. The Dirac index
I(X) = X ⊗ S⁺ − X ⊗ S⁻ depends only on X|_K and is additive [L: L2 item 6c, Mehdi–Pandžić–Vogan Prop 3.2]. Hence
Σ_i I(π_i) − Σ_j I(conj π′_j) = N_f · I(16), and:
1. I(16) is the signed sum of the 20 K-types w_C(ρ + ϖ₁₆) − ρ_c, all at |γ + ρ_c|² = 165/4 [C: S2]. So some towers
   have the finite 16's infinitesimal character (Huang–Pandžić). That infinitesimal character is strongly regular,
   so those towers are A_q(λ) in the good range (Salamanca-Riba 1999, via L2 item 4);
2. principal and complementary series have I = 0 (§3.4), so they cannot carry the index alone;
3. a good-range A_q(λ) carries each of its at most |W(l,t)¹| ≤ 12 index K-types with coefficient ±1 [C: C5;
   L: Huang–Kang–Pandžić], so at least ⌈20·N_f/12⌉ = ⌈5N_f/3⌉ index-carrying towers are needed (5 for N_f = 3);
4. the index-carrying towers contain no family K-type, since B(4,2,1) = 85/4 < 165/4 [C: S3]. So the protected family
   is never the lowest rung of an index-carrying tower: it comes out as a cancellation between towers. ∎

**Remark 5 (sufficiency)** [L + I].
- Zuckerman's identity writes the trivial representation as a finite signed sum of standard modules (Harris–Oshima
  eq. (5.2), citing Vogan's book, pp. 710–711) [L: L2 item 7].
- Translation within the regular chamber to the 16's infinitesimal character gives the same for the finite 16, and it
  keeps ω = +i [I].
- A standard module's restriction to K does not depend on its continuous parameter [L: Vogan 2013], and an imaginary
  parameter makes it unitary and tempered.
- So 16|_K is a finite signed sum of K-characters of unitary, tempered towers, and χ_net = N_f · 16|_K can be met for
  every N_f. The construction should be closed under parity composed with conjugation, as the 16 is; that is
  plausible, since Zuckerman's identity is natural under automorphisms, but it was not checked. Its net content is
  the anomaly-free N_f·16, and its heavy part pairs K-type by K-type, so it is vector-like. All of this was argued,
  not computed.

**What it buys.**
- N_f is free.
- The heavy masses are free K-invariant parameters. A canonical choice such as Parthasarathy's D would fix them by
  Casimirs, but it is a choice, and loops generate the rest.
- The couplings are declared.
- At low energy the content is N_f chiral 16s plus vector-like heavy fermions, which a generic left–right
  Pati–Salam model reproduces. So the genericity screen classes the route as **OPEN-GENERIC** [R: SPEC §3, S4], as
  BP did for H12† [R].
- Costs common to all towers [I]: infinitely many charged states above the tower scale make the gauge couplings run
  with a power law and hit a Landau pole near it, as Kaluza–Klein towers do; and every infinite-dimensional tower has
  Gelfand–Kirillov dimension at least 7 (its associated variety contains a non-zero nilpotent K_C-orbit in p, of
  dimension at least half the minimal orbit's 14), so the theory behaves as a higher-dimensional one above that scale.

### 5.3 The criterion's two halves, in one line each

- *Is there a representation-independent reason that a light lowest K-type with heavy higher rungs needs an
  unprotected tuning?* Yes for scalars (Proposition 1). No for fermions (Proposition 2).
- *Is there a class whose light state is protected without costing colour or bringing ghosts back?* A Goldstone
  Higgs: no class, in any representation (§2.2), and no shift symmetry either (Proposition 1 item 4). Chirally
  protected fermions: every class of genuine towers, by the centre. What remains is an index condition that the
  bundle constrains (Proposition 4) but does not fix.

## 6. Verdict

**Door H8, first way (infinitely many fields): CLOSED (theorem) for scalar matter; the fermion residue is
OPEN-GENERIC.** The scalar grade covers the symmetry statement; the loop instability is [I], as in MR; protection from
outside G is declared, or excluded by strict K2 with K3.
- **Scalars (the Higgs fields).** No unitary representation of SO₀(6,4) gives a light scalar rung protected by
  anything in G, K, Lorentz or parity. No colour-preserving breaking of G gives a Goldstone Higgs, and no tower carries
  a shift symmetry. The closure criterion of BP §3.2 item 5 is met. As in the separated reading, the Higgs mass stays
  unprotected; the towers add nothing but heavy coloured rungs.
- **Fermions (the family).** Every genuine tower is chiral under the centre of the gauge group, so a light family is
  protected against bilinear masses. The condition for exactly N_f light families with heavy rungs is an index
  condition, met for every N_f (argued), with free masses: nothing is derived.
- **Graded against what BP §8 asked of the door.** It is no longer a bundle-specific way to act on matter linearly
  and healthily with light Standard-Model states. The Higgs fields cannot use it without an unprotected tuning, and
  the family can use it only as a generic vector-like completion.
- **What stays open.**
  - An explicit realisation of Remark 5. It bears on OPEN-GENERIC against CLOSED for the fermions, though not on
    "nothing bundle-specific".
  - Two representation-theoretic points that do not bear on the verdict: whether each weakly fair tower of §3.2 is
    irreducible, and the genuine principal series' K-types.

## 7. What this changes (proposed; not applied)

For the propagation turn:
- **BP §3.1, the H8 row. Recommended: split it into three sub-doors, as H3 was split.**
  - "H8, infinite towers, scalars": CLOSED (theorem), with the loop statement [I], as in MR.
  - "H8, infinite towers, fermions": OPEN-GENERIC.
  - "H8, majorant reduction" (coset, soldering): CLOSED (tested), as BP §2.3 already grades the second way.
  - The counts become 32 rows: closed 15 (theorem 5: H1, H2, H6, H9, H8 scalars; data 3: H0b, H5, H18; tested 7: H0a,
    H3 with extra structure, H8 majorant, H14, H15, H20, H24†); MODEL-BUILDING 8; OPEN-GENERIC 4 (H3's independent
    connection, H12†, door 0, H8 fermions); UNTESTED 5.
  - The alternative, on door 0's precedent, keeps one row graded OPEN-GENERIC: 30 rows, closed 13 (theorem 4, data 3,
    tested 6), MODEL-BUILDING 8, OPEN-GENERIC 4, UNTESTED 5.
  - Either way the counts change.
- **BP §2.3, "H8 dropped, first way".** Replace "other unitary representations are untested, with no expectation
  either way [I]" with: every unitary representation is closed for scalar matter by a representation-independent
  argument (this note, Proposition 1, which states MR §4.2 and §4.4 for general π); fermion towers are chirally
  protected by the centre ℤ₄ and OPEN-GENERIC (Propositions 2–4).
- **BP §3.2.** Item 5 is answered (yes for scalars, no for fermions) and leaves the list of untested doors.
- **BP §0 item 3** (the count summary) follows the §3.1 choice.
- **BP §8.**
  - The sentence calling H8's first door "the one bundle-specific way left" should say it is now closed for the
    Higgs fields and generic for the family. With H9 closed (H9N), each way for so(6,4) to act on matter linearly and
    healthily is then closed or generic, and the separated reading stands as the record's answer.
  - The "Still open" bullet "H8 (other unitary representations of SO(6,4)): UNTESTED in the table's sense" goes.
- **SPEC R1** could gain one line: infinitely many fields evade Trap 1's ghosts, but not the tuning for scalars
  (this note); optional.
- **MR §5** could cross-reference §5.1 here: its §4.2 and §4.4 arguments hold for every representation carried by
  scalars; optional.
- START_HERE and PAPERS: a separate turn, as the brief says.

## 8. Limits and corrections

- **Classification.** The unitary dual is not classified (§3.5). Propositions 1, 2 and 4 do not need it; the tables of
  §3–§4 cover the classes listed.
- **Sources.** Several statements rest on secondary sources, named in L1 and L2: Knapp's Thm 9.20, Hecht–Schmid,
  Parthasarathy, Huang–Pandžić, Salamanca-Riba, Gross–Wallach, Zuckerman, Oshima's statements for the weakly fair
  range, and Kumaresan's vanishing (VZ Thm 8.1). Binegar–Zierau was read only as an abstract.
- **Weakly fair modules.** Vogan–Zuckerman's Thm 5.3 does not cover the thirteen SM-bottom modules (none is
  admissible). Their non-vanishing, unitarity, support and multiplicity-one bottom layer rest on the Knapp–Vogan
  Introduction and Oshima's survey, with the referee's R14 as a computational check. Irreducibility is not settled, so
  dim u is only an upper bound on the GK dimension.
- **Not computed.** The loop statement is [I], as in MR. Remark 5 is argued, not computed. The genuine principal
  series' K-types and the composite-Higgs and conformal remarks of §5.1 are [A] or [I].
- **Gauge fields (Tg) are not addressed.** Gauging all of so(6,4) keeps the Killing form's kinetic terms of both
  signs, whatever the matter carries [R: `prop:unitary`]. This note concerns matter.
- **Runs and corrections.**
  - The discrete-series script's run 1 failed one certificate: the bound used for large parameters was too weak (59
    against a minimum of 341/4). Run 2 uses |ρ + ν′|² ≥ 30 + 8ν′₁ + ν′₁² and passes (433/4). Run 3 prints the full
    level-one lists (§9, M1); the checks are the same in all three runs.
  - The first draft of this note said the level-one Blattner multiplicities were "1 or 2". That was read off a log that
    cut each list at 58 characters; the values run from 1 to 12 (§9, M1).
  - The first draft also gave C_K(15,2,2) = 13 instead of 11, counted eleven SM-bottom modules instead of thirteen,
    and called the weakly fair modules and the principal series "small" (§9, M2, m1).
  - The first version of `h8_dirac.py` decomposed full weight multisets and was too slow. It was stopped before
    writing any output and replaced by the Racah–Speiser formula, cross-checked against Freudenthal in S0.
  - `h8_candidates.py`: run 2 added C4–C5 to run 1; run 3 adds the two (10̄,3,1) mirrors, the dim u and admissibility
    outputs, and r_G.
  - `h8_aq_modules.py` Q2's λ-box enumerates λ = Σ t_j B_j over a normalised nullspace basis, which need not reach every
    lattice point. `h8_good_range_minima.py` (exact) supersedes it and agrees.

## 9. Referee and dispositions

One independent referee (a fresh subagent) read the note, the scripts, the logs, L1 and L2, and the record files
named in §1, reran every script (identical totals), wrote its own checks (`working/referee_h8_checks.py`, R1–R14,
50/50) and reported in `working/referee.txt`. Every finding was checked against the record and the scripts before it
was applied: the GBM §2 and B3 precedents, the KK repair's F1, MR §4.2, BP §8's "Still open" bullet and SPEC K3 were
confirmed in the files, and M1 was reproduced (`h8_discrete_series_run3_output.txt`).

| # | finding | disposition |
|---|---|---|
| M1 | Blattner multiplicities "1 or 2" is wrong: {1,2,3,4,5,6,12}; read off truncated log lines | Accepted. §3.1 corrected; D4 run 3 prints the full lists and the distinct values |
| M2 | "only in small representations" overstates: the unitary dual is unclassified; the A_q modules have GK ≤ 14–18, principal series 20 | Accepted. §0 item 3, §3.3 and §4 now say "among the classes examined", "small infinitesimal character", with GK dimensions; the tempered-lowest-K-type bijection added |
| M3 | §7's statuses do not fit BP's vocabulary or the door-0 precedent; "the counts do not change" is false | Accepted. §7 now recommends the H3-style split into three sub-doors, with the new counts, and gives the door-0 alternative; BP §8's "Still open" bullet, §0 item 3 and §3.2 are listed |
| S1 | the scalar "theorem" is close to tautological; say what it proves and why it is representation-independent | Accepted. §1 gains the field-redefinition point; §5.1 "What it uses"; §0 item 1 and §6 carry the scope and the separated-reading comparison |
| S2 | supersymmetry with Pati–Salam-charged supercharges not addressed | Accepted. §5.1: K2 forces c(Q) = −1, so N = 8, which K3 excludes |
| S3 | the non-compact-coset ghost claim over-generalises MR | Accepted. §5.1 rephrased; other towers do carry colour-singlet isospin-2 K-types |
| S4 | missing loopholes: shift symmetries, composite Higgs, conformal symmetry, vector towers | Accepted. Proposition 1 item 4 (H¹ = 0, r_G = 4, computed in C5); the other three as remarks |
| S5 | record precedents (GBM §2's Spin-ℤ₄, MR §4.2 and §4.4, the KK repair's index) | Accepted. §0 item 5, §1, §2.1, §2.2 and §5.1 cite them; the novelty claims narrowed |
| S6 | VZ Thm 5.3 is for admissible λ; none of the 13 modules is admissible | Accepted. §3.2 says so (C3 run 3 checks it) and rests the statements on Knapp–Vogan and Oshima, with R14 |
| S7 | §2.3's "small and singular" needs integrality | Accepted. §2.3 restricted to integral Λ, with the referee's counterexample |
| S8 | gauge anomalies of one-class towers | Accepted. §5.2 bullet and Remark 5 |
| S9 | symmetric mass generation | Accepted. §0 item 2 and §5.2 cite GBM B3 |
| S10 | H8's subalgebra clause | Accepted. §1: k maximal makes g′ and k generate g |
| S11 | two exact scripts uncited | Accepted. Script table, §3.2 (G1–G2), §3.4 (P1–P4), §4 and §8 |
| m1 | C_K(15,2,2) = 11, not 13 | Accepted. §2.1 table corrected |
| m2 | "u(3,2) ⊕ u(1)" has rank 6 | Accepted. "Levi u(3,2)" |
| m3 | ω² = c is an identity on P | Accepted. §2.1 |
| m4 | K is (Spin(6) × Spin(4))/ℤ₂ | Accepted. §1 |
| m5 | (−1)^t undefined | Accepted. §3.1 defines the quadrality |
| m6 | some [L] labels are the locators' own inferences | Accepted. Marked [L + I] (Li's specialisation, Knapp's π′₀, the Gross–Wallach ranges, the minimal representation's place) |
| m7 | GK ≥ 7 for every tower needs the minimal-orbit argument | Accepted. §5.2 |
| m8 | "one family" should read "N_f families" | Accepted. §0 item 2, Corollary 3 |
| m9 | genuine principal series contain (4,2,1) by Frobenius; "dense" | Accepted. §3.4 |
| m10 | Q4's steps are support only | Accepted. §3.2 |
| m11 | at least ⌈5N_f/3⌉ index-carrying towers, not two | Accepted. Proposition 4 item 3 |
| m12 | an explicit Remark 5 bears on OPEN-GENERIC against CLOSED | Accepted. §6 |
| m13 | further record hits; "July–September" | Accepted. §1 |
| m14 | with multiplicities a G-commuting M² acts through multiplicity spaces | Accepted. Proposition 1 item 1 |
| m15 | "K, the centre" is redundant | Accepted. Proposition 1 item 2 |
| m16 | the doublet criterion needs T3L in the unbroken group | Accepted. §2.2, Proposition 1 item 3 |
| m17 | the gauge-loop shift needs a loop factor | Accepted. §5.1 |
| m18 | MR §4.4's argument was already representation-independent | Accepted. §0 item 1, §5.1 |
| m19 | Remark 5 should state closure under parity composed with conjugation | Accepted. Remark 5 |
| m20 | Q2's box parametrisation may miss lattice points | Accepted. Moot after G1; §8 |
| m21 | D4's truncated output | Accepted. Run 3 |

## Sources

Record [R]: BP §0, §1.3, §2.3, §2.5, §3.1, §3.2 item 5, §8; SPEC K1, K2, K3, §3 (S4); MR §2–§5, §7; H9N §0; GBM §2
(survey B: Spin-ℤ₄) and the B2, B3 rows; `spectral_route_2026-09/notes/kk_repair_2026-09-27/SYNTHESIS.md` (F1); RS
`prop:spinps`, `prop:unitary`, `prop:parity`; the gates and monolith sections named in §1.

Literature [L] (how each was read is in L1 and L2):
- T. Kobayashi, B. Ørsted, Analysis on the minimal representation of O(p,q) I–III, Adv. Math. 180 (2003) 486–595,
  arXiv:math/0111083, 0111085, 0111086 (full text; KØ-I Thm 3.6.1 and Thm B, KØ-II Fact 5.4, (5.5.5) and Lemma 4.4).
- T. Kobayashi, Singular unitary representations and discrete series for indefinite Stiefel manifolds, Mem. AMS 462
  (1992), Thm 3 (full text).
- C.-B. Zhu, J.-S. Huang, On certain small unitary representations of indefinite orthogonal groups, PSRT 1996
  (full text); Represent. Theory 1 (1997) 190–206 (abstract).
- J.-S. Li, Compositio Math. 71 (1989) 29–48, Thm 4.8 (full text); Invent. Math. 97 (1989) 237–255 (review only).
- A. Paul, P. Trapa (2007), Thm 1.2; P. Trapa, J. Funct. Anal. 213 (2004) 290–320; A. Knapp, J. Funct. Anal. 209
  (2004) 36–100 (abstract).
- D. Barbasch, W.-Y. Tsai, J. Lie Theory 28 (2018) 987–1042, arXiv:1702.04841, Thm 4.1 and §6.
- X. Zhao, Dirac cohomology of minimal representations, arXiv:2404.17408, citing H. Tamori, Math. Z. 292 (2019).
- B. Binegar, R. Zierau, Comm. Math. Phys. 138 (1991) 245–258 (abstract only).
- S. Salamanca-Riba, D. Vogan, Ann. Math. 148 (1998); J. Adams, M. van Leeuwen, P. Trapa, D. Vogan, Astérisque 417
  (2020) (abstracts).
- A. W. Knapp, Representation Theory of Semisimple Groups (1986), Thm 9.20 (via P. Hochs's notes and Goette–
  Semmelmann, Proc. AMS 130 (2002)); D. Vogan, "Understanding restriction to K" (slides, 2013).
- H. Hecht, W. Schmid, Invent. Math. 31 (1975) 129–154 (via Miličić–Romanov, arXiv:2511.19767, Thm 6.2).
- D. Vogan, G. Zuckerman, Compositio Math. 53 (1984) 51–90, Thm 5.3, Lemma 4.2, Thm 8.1 (Kumaresan's vanishing) (full
  text, OCR).
- A. W. Knapp, D. Vogan, Cohomological Induction and Unitary Representations (1995), Introduction (Defs 0.49, 0.52,
  Thms 0.50–0.54) (full text); §V.6 via citations; Y. Oshima's survey (PSRT 2010), Facts 2.1–2.2.
- S. Salamanca-Riba, Duke Math. J. 96 (1999) 521–546 (via C.-P. Dong, IMRN 2019, Thm 2.3).
- B. Gross, N. Wallach, J. reine angew. Math. 481 (1996) 73–123 (via H. Y. Loke, J. Funct. Anal. 172 (2000), Tables
  1–2).
- R. Parthasarathy, Ann. Math. 96 (1972) 1–30; J.-S. Huang, P. Pandžić, J. AMS 15 (2002) 185–202; J.-S. Huang, Dirac
  cohomology, elliptic representations and endoscopy (2015), Thm 1.5, Thm 7.3, §7; S. Mehdi, P. Pandžić, D. Vogan,
  Amer. J. Math. 139 (2017), Prop 3.2; J.-S. Huang, Y.-F. Kang, P. Pandžić, Transform. Groups 14 (2009) (all via
  the secondary sources in L2 item 6).
- D. Vogan, Representations of Real Reductive Lie Groups (1981), Def 5.4.18, Thm 6.5.12; A. Afgoustidis,
  arXiv:1510.02650, Thm 3.1 (the bijection between tempered representations with real infinitesimal character and
  K-types) (via L2 item 8).
- G. Zuckerman, Ann. Math. 106 (1977) (identity located in B. Harris, Y. Oshima, arXiv:1710.10190, eq. (5.2)).
