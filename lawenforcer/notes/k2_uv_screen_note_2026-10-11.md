# The global-form screen of UV frameworks (11 Oct 2026)

*An exploratory screen using literature and group theory, time-boxed to about a day. It was run on the user's decision of 11 October
("start the screen"), after the outer-theory discussion earlier that day; that discussion is recorded only in chat and
in the memory note "outer-theory spec". Sections 0 and 1 were written before any computation or reading. Scripts and
their `*_run1_output.txt` logs sit next to this note. The three reading agents' reports are the `LIT_*.txt` files.
Nothing here edits a paper, canon/, START_HERE.md or PAPERS.md, and nothing is committed.*

Tags:
- **[C]** computed here; the script is named.
- **[A]** short algebra done here.
- **[R]** from a committed record; the record is cited.
- **[L]** literature. "Summary" means it was read only through an abstract or search summary.
- **[I]** inference.
- **[S]** speculation.

## 0. The question

**Background.**
- The bundle cannot supply its own dynamics. See BRAINSTORM of 28 Sep and the notes of 7–10 Oct.
- On 11 Oct the user decided to look for an outer theory. It would supply the numbers (couplings, the vacuum bit,
  flavour), while the bundle stays the kinematic layer.
- The bundle's sharpest filter on such a theory is its global form.

**K2 (the global form, full-theory version).** The symmetry group of the whole theory is
G_F = (Spin(1,3) × G_PS)/⟨(−1, c)⟩, with c = exp(3πi(B−L)). Equivalently, every state, at every mass, obeys
(−1)^{2s}·c = +1.
- [R] Restatement Prop. `prop:spinps` proves this for the construction's fermions, the Cl(7,7) Majorana–Weyl module.
- [R] Two earlier records extend it to bosons: the topology/cosmology scoping §3.2 (29 Sep) and the cosmology
  brainstorm D1 (10 Oct).
  - The NCG menu complies.
  - An elementary (4̄,1,2) forces the product form Spin × PS, which is an extra input.
  - There is no N = 1 supersymmetry with PS-neutral supercharges.
- **Split used in the screen:**
  - K2f: every fermion has c = −1;
  - K2b: every boson has c = +1.
- **K2′ (with a hidden factor).** A UV theory has more gauge group than PS. There the natural generalisation is
  (−1)^F = c·h, with h central in the rest of the gauge group (hidden, horizontal or Kaluza–Klein).
  - K2 then holds exactly on states that are neutral under the rest.
  - K2′ keeps the bundle's predictions for the visible, hidden-neutral sector only, so it is graded separately.
  - [R] The 29 Sep scoping found that gauging a Z₂ sign gives a group isomorphic to the product form. So K2′ with a
    discrete Z₂ h is no escape; only a continuous hidden group makes K2′ differ from the product form.

**A universal criterion [A].**
- (−1)^F equals a central gauge element on all states if and only if some central element acts as +1 on every
  boson's gauge representation and as −1 on every fermion's.
- A necessary condition follows: no boson and fermion anywhere in the spectrum, at any mass, may share a central
  character.
- The graviton is a gauge-neutral boson. So there must be no gauge-neutral fermion at any mass: no gravitino,
  modulino, dilatino or sterile singlet, massive ones included.

**The questions.**
- **Q1.** Which UV frameworks carry K2 or K2′ exactly?
  - (a) 10D heterotic strings, supersymmetric and not, from their partition functions.
  - (b) 4D heterotic models from the non-supersymmetric strings. In particular, the free-fermionic Pati–Salam
    classes of Faraggi–Matyas–Percival (S-models and S̃-models).
  - (c) Open-string constructions:
    - type II/I orientifolds with intersecting or magnetised branes, supersymmetric or not;
    - brane supersymmetry breaking (Sugimoto-type);
    - type 0/0′ orientifolds.
  - (d) Field theories: non-supersymmetric SO(10) with tensor-only Higgs fields; 5D orbifold GUTs.
- **Q2 (job J2).** Where K2 holds, is there an admissible PS → SM breaking with a 4D PS phase down to
  ~m_R ≈ 4.5e13 GeV?
  - Claim G2 (to be checked in §2): under K2 an elementary breaking Higgs must have SU(2)_R isospin ≥ 1 and
    B−L = ∓2T₃R. So it is the (10,1,3) or larger.
  - In heterotic strings that needs a Kac–Moody level above one.
  - In open strings a single string carries at most two Chan–Paton indices.

**Grades.**
- **K2 axis:**
  - CARRIES: K2 holds exactly on all states, shown by computation or by a quoted source.
  - CARRIES-H: K2′ holds, with a nontrivial continuous hidden factor.
  - COMPATIBLE: no obstruction found, but not shown.
  - EXCLUDED: an explicit state violates the criterion for every choice of central element.
- **J2 axis:**
  - AVAILABLE: an admissible breaking with a 4D PS phase exists.
  - STRING-SCALE: PS can break only at the string or compactification scale.
  - ABSENT.
  - OPEN.
- **Overall, per framework:**
  - SURVIVES: CARRIES or CARRIES-H, with J2 AVAILABLE or OPEN.
  - CONDITIONAL.
  - CLOSED.

**Expectations, written before computing.**
- **E1 (10D).**
  - Supersymmetric heterotic strings: EXCLUDED (certain; gauginos and the gravitino).
  - SO(16)×SO(16): CARRIES (80 %).
  - The tachyonic SO(32) string: CARRIES (70 %).
- **E2 (4D heterotic).**
  - Smooth compactifications of a CARRIES 10D string keep the relation (75 %).
  - Free-fermionic S̃-models: CARRIES-H (50 %).
- **E3 (type II/I orientifolds, intersecting D6, Sugimoto and other brane-supersymmetry-breaking models).** EXCLUDED
  by the closed-string gravitino (90 %).
- **E4 (type 0/0′ orientifolds).** CARRIES-H, structurally (60 %).
  - Bosons come from same-type (ee, mm) strings and fermions from mixed (em) strings, so
    (−1)^F = (−1)^{#magnetic Chan–Paton indices}.
  - J2 is then OPEN: brane splitting plus Stückelberg masses.
- **E5 (level-two non-supersymmetric PS heterotic with a (10,1,3)).** It exists in the literature: 25 %.
- **E6 (field theory).** Non-supersymmetric SO(10) with tensor-only Higgs fields CARRIES (95 %). It is the record's
  SO(10) cousin.

**What would change the outer-theory spec.**
- If every string framework is EXCLUDED, then the bundle's global form is incompatible with every known UV completion
  that has a gravitino. That is a result in itself, and the outer theory must be a field theory or a
  non-supersymmetric string.
- If one framework survives, it is the first UV candidate that carries the bundle's global form. Its J2 status says
  what the first real model-building test is.

## 1. Method

**C1. Group theory** [C, exact; script `k2_group_theory.py`].
- **G1.** Under K2, list which PS irreps up to a size cutoff are admissible for bosons and which for fermions.
  Confirm the menu content and the record's exclusions: the elementary (4̄,1,2) boson; (15,1,1), (6,1,1) and singlet
  fermions.
- **G2, the J2 claim.**
  - Every irrep with c = +1 and trivial PS Z₂ that has an SM-singlet component with B−L ≠ 0 has |T₃R| ≥ 1 on that
    component.
  - List the smallest such irreps. The expectation is that (10,1,3) comes first.
- **G3, Kac–Moody levels.** For each admissible breaking irrep, find:
  - the minimal SU(4) and SU(2) levels, by integrability (k ≥ a₁ + a₂ + a₃ for SU(4), k ≥ 2j for SU(2));
  - the minimal levels at which the irrep can be massless, i.e. with conformal weight
    h = Σ C₂(R)/(k + h^∨) ≤ 1.
- **G4, open strings.** Find which PS irreps a single open string can carry: bifundamentals, adjoints, and the
  symmetric and antisymmetric two-index representations of U(4), U(2)_L and U(2)_R and their images, each with its c.
  Is any of them an admissible breaking boson?

**C2. Ten-dimensional heterotic strings** [C, exact; script `k2_heterotic_10d.py`].
- Encode each partition function as a sum of terms. Each term is a spacetime SO(8) class times the internal classes
  of the gauge lattice. The SO(2n) classes are O, V, S, C, and E8 = O16 + S16.
- For every central element of the simply connected cover of the gauge group, test whether it equals (−1)^F on every
  term.
- Report all solutions, and the subgroup that acts trivially on every state, which is the global form of the gauge
  group itself.
- Cross-check against Basile–Debray–Delgado–Montero: the SO(16)×SO(16) gauge group is Spin(16)²/(diagonal Z₂).
- Partition functions:
  - the supersymmetric E8×E8 and Spin(32)/Z₂ strings, as controls;
  - SO(16)×SO(16);
  - the tachyonic strings whose partition functions the literature writes in SO(2n) characters, with the source
    quoted next to each.

**C3. Literature.** Three reading agents, with reports `LIT_A_heterotic.txt`, `LIT_B_open_strings.txt` and
`LIT_C_levels.txt`.
- **A:** free-fermionic non-supersymmetric PS (FMP 2011.04113, with its predecessors and successors); the spin–gauge
  relation in 4D non-supersymmetric heterotic models; SO(16)² model building.
- **B:** intersecting and magnetised brane PS, supersymmetric or not; brane supersymmetry breaking; type 0/0′
  orientifolds and any chiral model building in them.
- **C:** higher-level Kac–Moody heterotic PS; composite or dynamical PS → SM breaking in string-derived models.

**Synthesis (§8).** A verdict table by framework, the J2 status, and the first real test for each survivor.

## 2. Group theory [C: `k2_group_theory.py`, run 1; G0–G4 PASS]

*(The G4 caption line was corrected before the logged run; the computation is unchanged.)*

- **G1.** The record's admissibility statements are reproduced.
  - Admissible: the menu bosons (1,2,2), (15,2,2), (10,1,3), (10̄,3,1), (6,1,1), and the (1,1,3) triplets of Test J,
    all with c = +1; the matter fermions (4,2,1) and (4̄,1,2), with c = −1.
  - Inadmissible: elementary (4̄,1,2) and (4,1,2) bosons; sfermions; gauginos (15,1,1), (1,3,1) and (1,1,3); singlet
    fermions such as the gravitino; (6,1,1) fermions.
- **G2. Under K2, PS → SM breaking needs the (10,1,3) or larger** [A + C].
  - Proof [A]. Take an SU(3)-singlet component, so n_q = 3m. Then B−L = m − n_l. If c = +1, n_q + n_l is even, so
    m + n_l is even and B−L is even.
  - So Y = T₃R + (B−L)/2 = 0 with B−L ≠ 0 needs T₃R = −(B−L)/2, a nonzero integer, so j_R ≥ 1. An SU(2)_L singlet
    needs j_L = 0.
  - Computed [C]: the smallest admissible irreps are (10,1,3) and (10̄,1,3), of dimension 30. Next come (10,1,5),
    (35,1,5), (70,1,3), and so on. All of them have even B−L and |T₃R| ≥ 1.
  - The c = −1 breaking irreps start with (4,1,2) and (4̄,1,2).
  - **So the record's triplet content is forced by the global form, not chosen.** Under K2, every elementary
    PS → SM Higgs is the 126's Δ_R or larger.
- **G3. Kac–Moody levels** [C].
  - **(10,1,3):** integrable from levels (2,2). Massless only for equal levels k ≥ 4: h = 5/4 at k = 2, 73/70 at
    k = 3, 43/48 at k = 4. The smallest unequal choice is (k₄, k_R) = (3, 4).
  - **Other irreps:** (15,2,2) needs equal level ≥ 3; adjoint scalars (15,1,1) need ≥ 2; the SO(10) 126 needs ≥ 5.
  - **Central charge:** c(SU(4)₄ × SU(2)₄ × SU(2)₄) = 23/2, within the internal budget of 22.
  - **At level one the only PS → SM Higgs is the (4̄,1,2)** (h = 5/8), which K2 forbids. So **K2 and level one
    together allow no elementary PS → SM breaking at all.**
  - *16 Oct result, propagated 20 Oct* (`../heterotic_level4_count_2026-10/NOTE.md` §3–§5, §8 item 4; refereed):
    the primary weights above are lower bounds that orbifold-point realisations do not reach. At the odd levels
    strict K2 allows, those give h(10,1,3) ≥ 9/8 with k_L = k_R; only diagonal breaking gets below 1, by 1/24 to
    1/16 (23/24 at (5; 5, 5)). Strict K2 makes the total SU(4) level odd and, with the G_PS quotient and
    k_L = k_R, all three levels odd, so equal level 4 and (3, 4) are excluded. At level one the quotient makes the
    (6,2,2) vectors massless: the gauge algebra is SO(10)₁, and strict K2 forces a tachyon in its 10.
- **G4. Open strings** [C].
  - No single open string between U(4), U(2)_L, U(2)_R and their images is a K2-admissible boson that can break
    PS → SM.
  - The only breaking-capable two-index representation is the (4,1,2), with c = −1.
  - An open string has two ends, so the K2′ loophole (a hidden-charged (4̄,1,2)) is not available to it.

## 3. Ten-dimensional heterotic strings [C: `k2_heterotic_10d.py`, run 1]

| theory | (−1)^F a central gauge element? | solution z | kernel (the gauge group's global form) |
|---|---|---|---|
| SUSY E8×E8 | NO: bosons and fermions share the class (E8, E8) (gauginos, gravitino) | — | trivial |
| SUSY Spin(32)/Z₂ | NO: classes O and S each carry both bosons and fermions | — | {1, ω}, which reproduces Spin(32)/Z₂ (control) |
| SO(16)×SO(16) | **YES** | (ε, εω) ~ (εω, ε) | {1, (ω,ω)}: Spin(16)²/(diagonal Z₂), as Basile–Debray–Delgado–Montero state |
| SO(16)×E8, tachyonic | **YES** | (ε, 1) | trivial |
| SO(32), tachyonic | **YES** (partition function written from memory, then confirmed: arXiv:2010.10521 / 2301.13702, search summary) | ε | trivial |

Notation: ε = −1 ∈ Spin(16); ω is the chirality element (+1 on S, −1 on V and C).

*(The SO(32) source line in the script was updated after the confirmation; the computation is unchanged.)*

- **Meaning.**
  - In every non-supersymmetric 10D heterotic string checked, (−1)^F is a central gauge element on every state at
    every mass level. This is the heterotic analogue of K2.
  - For SO(16)² the full symmetry group is (Spin(1,9) × Spin(16)²)/⟨(−1, (ε, εω)), (1, (ω, ω))⟩.
  - The partition functions of the SO(8)×SO(24), U(16), (E7×SU(2))² and level-two E8 strings were not available in
    SO(2n) characters, so those strings were not checked.
  - *16 Oct result, propagated 20 Oct* (`../heterotic_level4_count_2026-10/NOTE.md` §3, checks HC C2): in a 10D
    string with central (−1)^F = z, the tachyon is present exactly when the current measuring z has weight 1/2.
    That holds in the five non-supersymmetric strings checked there, SO(8)×SO(24) and (E7×SU(2))² among them; in
    SO(16)×SO(16) the hidden half lifts that current to 3/2, which is the (ε, εω) above. U(16) was not located in
    a usable form, and the level-two E8 string lies outside that note's premise.
- **Restriction to Pati–Salam.**
  - Put PS ⊂ Spin(10) ⊂ Spin(16)₁. Then ε = −1 ∈ Spin(16) is the image of (−1, 1) ∈ Spin(10) × Spin(6), whose kernel
    is generated by (−1, −1). And −1 ∈ Spin(10) restricts to c on PS (restatement `prop:spinps`).
  - So (−1)^F = c·h, with h = εω ∈ Z(Spin(16)₂). This is K2′ with a continuous hidden factor, and it is exact.
  - K2 holds exactly on states neutral under the centre of the second Spin(16), i.e. in its O class.
  - **Grade (10D): CARRIES-H.**

## 4. Descent to four dimensions [A]

- **Smooth compactifications.**
  - (−1)^{F₄} = (−1)^{F₁₀} on every mode, because a 2π rotation in a 4D plane is −1 ∈ Spin(1,9).
  - z is central in the 10D gauge group, so it commutes with any background gauge bundle and lies in the 4D gauge
    group (the commutant).
  - The relation (−1)^F = z therefore survives exactly. Its visible restriction is c whenever PS sits in the factor
    where z = ε.
- **Orbifolds.** Notation: shift vectors and Wilson lines V_i; twist v, with no component along 4D.
  - In the parent theory the relation is a lattice statement: e^{2πi r₁} = e^{2πi λ·P} for every (P, r) in the
    parent lattice, where z = exp(2πi λ·H).
  - A k-twisted state has (P, r) ∈ parent + k(V, v), so the relation holds there iff kλ·V ∈ Z.
  - Representatives λ of z that differ by a dual-lattice vector μ give the same element in the parent, but the
    element exp(2πi μ·H) acts on twisted sectors as the quantum symmetry e^{2πi k μ·V}.
  - So **K2′ holds in all sectors iff some representative λ of z has λ·V_i ∈ Z for every shift and Wilson line.**
    Otherwise the twisted sectors obey (−1)^F = z·q^k, with q a quantum-symmetry phase: the hidden factor then
    includes a discrete symmetry.
  - This is a derivation sketch, to be checked on an explicit model (see §5).
- **Grade (4D): CARRIES-H** for smooth compactifications, and for orbifolds that satisfy the shift condition.

## 5. Four-dimensional heterotic models [L via `LIT_A_heterotic.txt`; one claim checked here]

- **No source states the identity.** None of the papers read says that (−1)^F is a central gauge element in a
  non-supersymmetric heterotic string. The 10D global forms in the literature agree with §3:
  - Basile–Debray–Delgado–Montero: Spin(16)²/(diagonal Z₂);
  - Boyle Smith–Lin–Tachikawa–Zheng: the R sector is extended "by (−1)^F";
  - Fraiman–Graña–Parra De Freitas–Sethi: the charge-lattice classes.

  The element (ε, εω) itself is never written down.
- **S̃-models (Faraggi–Matyas–Percival 2011.04113, §3): CARRIES-H for every choice of GGSO phases.**
  - The agent's derivation [I], checked here [A] against eqs. (3.1) and (3.3):
    - Every basis vector (1, S̃, e_i, b₁, b₂, b₃, z₁, α) satisfies
      periodicity(ψ^μ) = periodicity(ψ̄¹) + periodicity(φ̄⁵) + periodicity(φ̄⁷) (mod 2).
    - ψ̄^{1,2,3} always share boundary conditions, and so do φ̄^{5,6} and φ̄^{7,8}.
  - So in every sector, at every mass, (−1)^F = c·h:
    - c = −1 ∈ SU(4)(ψ̄^{1,2,3}), i.e. exp(3πi(B−L));
    - h = the product of the spinor-sign centre elements of the hidden SO(4)_{φ̄56} × SO(4)_{φ̄78}, which are gauge
      factors in the paper's SO(4)⁴ (eq. 3.6).
  - There is no gauge-neutral fermion at any mass. The massive S̃+B "would-be scalars" carry the matter fermions'
    charges plus a hidden Spin(4)×Spin(4) spinor, with M_R² = +1/2.
- **S̃-models, J2: STRING-SCALE.**
  - FMP state that there is no heavy Higgs, and that SO(10) must break to the SM "directly at the string scale".
  - [A, recounted here] A bosonic (4̄,1,2) needs ψ̄^{1..5} periodic and, by the identity above, a hidden pair periodic.
    Every such sector also carries ȳ/η̄ or more φ̄. That gives at least 20 periodic real right-movers, so
    M_R² ≥ +1/4.
  - So no massless (4̄,1,2) boson exists in this class, whatever its hidden charge: the K2′ loophole is closed here.
  - Massless hidden-charged (4,1,1)-type bosons are possible, for example in the sector S̃ + b₁ + α + z₁. They cannot
    break PS → SM.
- **S-models (§5 of FMP): CLOSED as K2 carriers.**
  - K2′ holds only if some purely gauge vector v has C[S; v] = C[e_i; v] = +1 for all i [I].
  - The published example, model (7.4), fails this, by the agent's reading of its phase matrix.
  - Their PS-breaking heavy Higgs comes from S + B^F (FMP eq. 5.23; likewise Detraux–Faraggi–Percival 2604.07950).
    These are would-be sfermions: hidden-neutral bosons with c = −1, which K2 forbids.
  - Ashfaque–Athanasopoulos–Faraggi–Sonmez (1506.03114) break LR → SM with a would-be slepton from S + b_j.
- **Other compactifications.**
  - Smooth Calabi–Yau compactifications of SO(16)²: consistent with §4. In the standard-embedding table of 1407.6362
    (Blaszczyk, Groot Nibbelink, Loukas, Ramos-Sánchez) the only fully neutral states are bosons.
  - Scherk–Schwarz interpolations bring in the Kaluza–Klein U(1): the massive gravitini carry KK charge [I]. In Z₂×Z₂
    orbifolds h shrinks to a discrete remnant [I].

## 6. Open strings [L via `LIT_B_open_strings.txt`]

- **Type II/I orientifolds with intersecting or magnetised branes, supersymmetric or not: EXCLUDED.**
  - The closed sector keeps a gauge-neutral gravitino, massless at tree level (BCLS hep-th/0502005 §2.8; BKLS
    hep-th/0610327 §2.2; IMR hep-th/0105155 §6).
  - Independently, at every intersection the NS bosons sit in the same bifundamental as the R fermions (IMR §5;
    Kokorelis hep-th/0203187 §4.1).
- **Brane supersymmetry breaking (Sugimoto USp(32); Antoniadis–Dudas–Sagnotti hep-th/9908023): EXCLUDED.**
  - There is a closed-sector N = 1 supergravity multiplet with a massless gravitino.
  - The centre of USp(32) cannot separate the adjoint bosons from the antisymmetric fermions.
- **Type 0 strings.** E4's mechanism is confirmed in its core:
  - closed type 0 strings are purely bosonic;
  - same-type open strings give only bosons, and D–D′ strings only fermions (Klebanov–Tseytlin; Blumenhagen–Font–Lüst
    hep-th/9906101 §2.1);
  - hep-th/9906101 eq. (2.2) puts (−1)^{F_s} on the Chan–Paton factors as diag(1_n, −1_m).

  Two cases:
  - **Type-preserving (Ω-type) orientifolds** have the real (−1)^F = (−1)^{#D′}, which is strict K2 if SU(4) sits on
    D-branes and SU(2)_{L,R} on D′. But they keep the closed tachyon, and J2 is ABSENT perturbatively. **CLOSED.**
  - **Tachyon-free type 0′** (Ω′ = Ω(−1)^{F_R}) exchanges D and D′ and gives only unitary groups. (−1)^F acts as
    i·1 on every U(N_a) [I].
    - In 10D 0′B this is i·1₃₂ ∈ SU(32), a K2-type structure [I].
    - In a 4D U(4)×U(2)×U(2) model, (−1)^F = c·h with h = exp(iπ(Q_a − Q_b − Q_c)/2) in the usually
      Stückelberg-massive U(1)³, so possibly only a discrete remnant survives. **CARRIES-H at best.**
    - Strict K2 fails, because (4,2,1)- and (4,1,2)-type bosons exist at some mass.
    - J2 is available only through the (4̄,1,2) boson from a same-type a–c intersection, which carries h = −1
      (the K2′ sense).
    - No type 0′ Pati–Salam model exists. The closest is BKL hep-th/0202024: a left–right
      U(3)×U(2)×U(2)×U(1)² model with an uncancelled dilaton tadpole, and tadpole-forced (1,A,1) fermions, which
      have c = +1 and so violate even K2′'s visible rule.
    - **CONDITIONAL.**
- **F-theory, M-theory on G₂, supersymmetric heterotic: EXCLUDED** (gravitino).
- **Caveat** (LIT_B open item 6). A gauged discrete R-symmetry (e.g. Z₄^R) charges the gravitino. (−1)^F could then
  be a discrete gauge element, giving a "discrete K2′". The record counts a discrete Z₂ factor as no escape (29 Sep).
  Z₄^R was not examined.

## 7. Levels and breaking [L via `LIT_C_levels.txt`]

- **The G3 numbers match the literature.** Dienes hep-th/9602045 Table 1 gives the SU(4)_k 10 as 3/4, 9/14, 9/16
  and the SU(2)_k triplet as 1/2, 2/5, 1/3, at k = 2, 3, 4.
  - The 126 needs SO(10) level ≥ 5 (Dienes–March-Russell §7.1; Cleaver).
  - Free-field heterotic constructions cannot realise SO(10) above k = 4 (Dienes–March-Russell). So the 126 is
    impossible in every free-field model.
- **Equal levels are exactly what g₄ = g_L = g_R at the string scale requires** (8πG_N/α′ = g_i²k_i).
- **No higher-level PS model exists.**
  - No Pati–Salam or left–right model at any level ≥ 2 has a massless (10,1,3), (10,3,1), (15,2,2) or 126.
  - Every higher-level GUT built is supersymmetric and breaks B−L with 16 + 16̄.
  - At higher level, three chiral families are the documented obstacle.
  - **E5 is not found.**
- **Dynamical breaking.**
  - [I] Under K2 every fermion bilinear has c = +1, so a composite B−L breaker must carry |Δ(B−L)| = 2. That channel
    is repulsive under PS and SO(10) gauge exchange.
  - The NJL composite-triplet model never breaks parity (Akhmedov et al. 1996).
  - The doublet-condensate routes need singlet fermions with c = +1, which K2 forbids.
- **Field theory (C3).**
  - Meloni–Ohlsson–Pernow (two loops) find the PS × D chain at M_I ≈ 4.34e13 GeV. This is the record's
    m_R ≈ 4.5e13 GeV: the same LR-parity matching.
  - Their M_GUT ≈ 7.45e14 GeV and τ_p ≈ 3e31 yr are excluded unless threshold corrections save them.
  - This is consistent with the record's SO(10) cousin, which survives only with two light extras.

## 8. Synthesis

| framework | K2 axis | J2 axis | overall |
|---|---|---|---|
| any N = 1 supersymmetric completion (field theory, SUSY heterotic, F-theory, G₂, type II/I) | EXCLUDED: neutral gravitino, gauginos | — | **CLOSED** (caveat: a gauged discrete R-symmetry) |
| non-SUSY type II/I branes; brane SUSY breaking | EXCLUDED: closed gravitino; NS and R share bifundamentals | — | **CLOSED** |
| type 0B, Ω-type orientifolds | CARRIES at Chan–Paton level | ABSENT | **CLOSED** (closed tachyon) |
| tachyon-free type 0′ orientifolds | CARRIES-H, h ∈ U(1)³, possibly only a discrete remnant | only via an h = −1 (4̄,1,2) | **CONDITIONAL**: no PS model exists; dilaton tadpole |
| non-SUSY heterotic, 10D | CARRIES-H [C] | — | — |
| non-SUSY heterotic, smooth Calabi–Yau | CARRIES-H [A] | none at level 1 [C, G3] | **CONDITIONAL** |
| non-SUSY heterotic, free-fermionic S̃ (FMP) | CARRIES-H for all phases [A, checked] | STRING-SCALE | **CONDITIONAL**: no 4D PS phase |
| non-SUSY heterotic, free-fermionic S-models | phase-dependent; published examples fail | only via K2-forbidden would-be sfermions | **CLOSED** as a K2 carrier |
| higher-level heterotic PS (k ≥ 4) | unknown | would allow the (10,1,3) | **OPEN but empty**: nothing built; families hard |
| 4D field theory, non-SUSY PS or SO(10), tensor-only Higgs | CARRIES [A] | AVAILABLE: the (10,1,3) | **SURVIVES**, but supplies no numbers (the record's completions) |

*16 Oct result, propagated 20 Oct* (`../heterotic_level4_count_2026-10/NOTE.md` §0, §8 item 4; refereed), for the
row "higher-level heterotic PS (k ≥ 4)": the K2 axis is EXCLUDED at even k₄ and allowed at odd total k₄; the J2 axis
is open only via diagonal breaking; overall **OPEN-NARROW, EMPTY**. Q2's "level ≥ 4" and item 4(c) below read
accordingly: level 4 is excluded, and a massless (10,1,3) needs odd levels and diagonal breaking.

**Expectations against outcomes.**
- E1: held, and SO(16)×E8 carries too.
- E2: held, for both the smooth and the S̃ cases.
- E3: held.
- E4: held only in part.
  - The strict form needs the tachyonic Ω-type orientifolds.
  - Tachyon-free 0′ gives K2′ with a U(1) phase.
  - J2 is not the Stückelberg route I guessed: brane splitting leaves B−L massless.
- E5: not found.
- E6: held.

**Answers.**
1. **Q1. The global form is a sharp UV filter.**
   - It excludes every supersymmetric completion and every type II/I brane construction.
   - It is carried, at least as K2′, by exactly the non-supersymmetric string families in which (−1)^F is a gauge
     element: the non-supersymmetric heterotic strings and the type 0′ orientifolds.
   - Positive cases:
     - computed in 10D (§3);
     - shown to survive smooth compactification (§4);
     - shown for every phase choice of the S̃ free-fermionic Pati–Salam class (§5).
   - No source read states this link. Check novelty before claiming it.
2. **Q2 (J2). No K2-carrying string construction known has a 4D PS phase with an admissible breaking.**
   - Heterotic strings need Kac–Moody level ≥ 4 for the (10,1,3), and nothing has been built.
   - The S̃ class breaks PS at the string scale.
   - The S class breaks it with forbidden would-be sfermions.
   - Type 0′ would need a hidden-charged (h = −1) (4̄,1,2), and no such Pati–Salam model has been built.
   - The record's 4D phenomenology (m_R ≈ 4.5e13 from parity matching, the triplet-content leptogenesis results) plus
     K2 is realised cleanly only in 4D field theory. That supplies no numbers.
3. **By-product (G2).** Under K2 every elementary PS → SM Higgs is the (10,1,3) or larger. The triplet content is
   forced by the global form, not chosen. This fits the record's leptogenesis passes and the type-II term.
4. **For the outer-theory search.** A numbers layer that keeps the bundle's global form must be a non-supersymmetric
   string vacuum of a kind nobody has built:
   - (a) S̃-type heterotic with string-scale PS breaking. The record's 4D PS phase and m_R matching then do not
     transfer, and non-supersymmetric string-scale unification of the SM couplings is a known hard problem.
   - (b) A type 0′ Pati–Salam model with an h = −1 breaking boson. This would be a first construction. Its issues are
     the dilaton tadpole, the moduli, and tadpole-forced c = +1 exotics.
   - (c) Higher-level (k ≥ 4) heterotic Pati–Salam. Nothing exists, and three families are hard.

   Each is a model-building programme, not a test.
   - The cheapest concrete first step is (b)'s tadpole and spectrum search: wrapping numbers for
     U(4)×U(2)×U(2) intersecting D6-branes in type 0′ on T⁶. Kill criteria:
     - the RR tadpoles cannot be cancelled without c = +1 exotics;
     - no tachyon-free point;
     - no h = −1 a–c intersection;
     - g_L ≠ g_R forced.
   - The prediction the bundle makes for any such completion: no superpartners and no gravitino at any scale.
5. **Write-up candidate.** "The spin–Pati–Salam global form is a UV filter: it excludes supersymmetric and type II/I
   completions and is carried by the non-supersymmetric heterotic and type 0′ strings." This is a short section
   (restatement §5.2) or a note. It needs a literature check first: Wang–Wen–Witten, Basile–Debray–Delgado–Montero,
   Boyle Smith–Lin–Tachikawa–Zheng, Kaidi–Ohmori–Tachikawa–Yonekura.

**Not verified (collected).**
- The S̃ identity was checked on the basis vectors, not on an explicit spectrum.
- The type 0′ (−1)^F = Π exp(iπQ_a/2) is [I], checked by the agent against published massless spectra only.
- Massive levels in type 0′ were argued from the sector structure.
- The orbifold condition of §4 is a sketch.
- The SO(8)×SO(24), U(16), (E7×SU(2))² and level-two E8 strings were not checked.
- Gauged discrete R-symmetries (Z₄^R) were not examined.
- Several sources were read only through short fragments (listed in each LIT file).

**Citation corrections.**
- 1407.6362 is by Blaszczyk, Groot Nibbelink, Loukas and Ramos-Sánchez; the paper with Ruehle is 1507.06147.
- hep-th/0207234 is Kokorelis's D5-brane Standard Model paper. His Pati–Salam papers are hep-th/0203187 and
  hep-th/0209202, hep-th/0210200, hep-th/0212281.
- hep-th/9512155 is a Kakushadze–Tye proceedings contribution. Their level-3 SO(10) model is hep-th/9605221.

## Addendum (12 Oct): a literature source for the type 0′ structure

[L: Dudas–Mourad, "D-branes in non-tachyonic 0B orientifolds", hep-th/0010179, §3, eqs. (13)–(15); read in full
there.]
- In the 0′B orientifold, spacetime fermion number acts on the Chan–Paton factors as (−1)^{G_cp}(λ) = σ₉λσ₉⁻¹, with
  σ₉² = 1.
- Fermion Chan–Paton matrices are odd and boson matrices even. The action of (−1)^G on the whole state is therefore
  +1 for both.
- This is the type 0′ K2-type structure of §6, stated in the literature. It corrects §8's "no source read states this
  link" for type 0′. The heterotic statement (§3–§5) still has no source.
- The same paper (§5) is the literature source for the closed-tachyon condition used in the type 0′ test (P5): a
  generic compactification of 0′B brings back winding tachyons at small radius. See
  `../type0prime_ps_2026-10/NOTE.md` §3.2.

## Addendum (15 Oct): G2 is prior art (Martin 1992), and what K2′ adds

[L: S. P. Martin, "Some simple criteria for gauged R-parity", Phys. Rev. D 46 (1992) R2769, hep-ph/9207218; read in
full by the 14 Oct survey, `../gauge_bundle_mechanisms_2026-10-14/working/C_uv_k2prime.txt` §C2; title and journal
reference confirmed on the arXiv abstract page on 15 Oct.]
- **G2 (§2) is Martin's criterion in Pati–Salam form.** R-parity, (−1)^{3(B−L)} on matter, survives as a gauged ℤ₂ iff
  every order parameter has even 3(B−L); for Pati–Salam (his SU(4)_PS × SU(2)_L × U(1)_R) that is even SU(4)_PS
  quadrality, with quadrality = 3(B−L) mod 4 (his eq. 6). His list of safe B−L-breaking order parameters starts with
  the (10,1,1), the T₃R = ±1 components of our (10,1,3). G2's table is a fuller enumeration of the same condition with
  SU(2)_R non-abelian. Claiming G2 as new would be wrong.
- **What Martin does not have:** the spin–statistics side. K2 constrains every state at every mass, so it forbids
  superpartners, the gravitino and gauge-neutral fermions outright, and it ties the condition to the spacetime–gauge
  gluing. The gluing Spin ×_ℤ₂ G itself is in Wang–Wen (1809.11171) and García-Etxebarria–Montero (1808.00009 §4.3),
  already in the record (topology note §6.4). What is specific to the programme is the origin of the gluing, the
  Cl(7,7) fermions of the metric fibre. This answers §8 item 1's "check novelty before claiming it" for the Higgs-sector
  consequence.
- **K2′ (14 Oct survey, `C_uv_k2prime.txt` §C1).** The algebra of the 13 Oct options note is correct: in a supersymmetric
  theory R_p = (−1)^F·P_M with P_M = c on every PS-charged state, so K2′ holds iff R_p lies in a gauged R-symmetry or
  a KK/winding U(1) outside PS. As a constraint on content, K2′ with h = R_p is exactly Martin's gauged matter parity,
  which generic supersymmetric GUTs satisfy (14 Oct screen S4). Strict K2 is the only version with bundle-specific
  content; `../dynamics_blueprint_2026-10/SPEC.md` adopts it provisionally, and the author has left the choice open (15 Oct).
- **The restatement cites it** (15 Oct): one sentence after Proposition `prop:spinps-fields` and the bibitem
  `Martin1992` (`restatement_paper/checks/martin_citation_2026-10-15_apply.py`).
