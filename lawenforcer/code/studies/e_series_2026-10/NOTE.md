# The K(E10) chirality kill test (7 Oct 2026)

*Structural kill test, time-boxed to one day (started 2026-10-07 19:22). Run on the user's 7 Oct decision, from a
brief written by the session that started this one. Sections 0 and 1 were written before any computation.
Scripts and their `*_run1_output.txt` logs sit next to this note. Nothing here edits a paper, canon/, START_HERE.md or
PAPERS.md, and nothing is committed.*

## 0. The question

**KILL TEST** (as the user stated it): *does K(E10), defined with the (6,4)-twisted involution, carry a spinor
representation that restricts to (4,2,1) + (4̄,1,2) with the right chirality?*

**What "restricts" means.**
- Take the representation, or a K(E10)-invariant subspace of it.
- Restrict it to the level-zero subalgebra so(6,4) of K_(6,4)(E10).
- Restrict that to the maximal compact subalgebra su(4) + su(2)_L + su(2)_R.

**What a PASS needs.** The result must be exactly the programme's family 16 = {γ_F = +1} = (4,2,1) + (4̄,1,2). The
family plus its mirror {γ_F = −1} = (4,1,2) + (4̄,2,1) does not pass. The full Cl(6,4) module 32 = 16 + 16̄ contains
both halves. So a PASS needs a K(E10)-invariant chirality, or another K(E10)-invariant splitting, whose level-zero
restriction is the 16 alone.

**Why it matters.**
- If PASS: the fibre's kinematic family becomes the level-zero shadow of a structure with its own (BKL) dynamics.
- If not: the E-series line closes, with one paragraph for the restatement.

It follows the 28 Sep brainstorm addendum (`../brainstorm_dynamics_2026-09-28/BRAINSTORM.md`, "Addendum (28 Sep,
later)", A2 and "Next checks"). A2 flagged the spinor claim "E10's 32 restricts to 16 ⊕ 16̄ of Spin(6,4)" as [I], with
"the representation for the twisted involution is to be checked".

## 1. Conventions and decision rule

### 1.1 The programme's Clifford module (to be verified in §2, not trusted)

- Cl(V,G) ≅ Cl(6,4), with v² = +G(v,v), acting on S = C⁸ ⊗ C⁴ = C³².
- Γ_0,…,Γ_5 (V₊) are Hermitian and square to +1. Γ_6,…,Γ_9 (V₋) are anti-Hermitian and square to −1.
- Γ_a = γ_a ⊗ 1 for a ≤ 5, and Γ_a = χ_6 ⊗ γ_a for a ≥ 6, with χ_6 = iγ_0⋯γ_5 and χ_4 = γ_6γ_7γ_8γ_9.
- Block chiralities χ₊ = χ_6 ⊗ 1 and χ₋ = 1 ⊗ χ_4. Fibre chirality γ_F = χ₊χ₋, stated to equal iΓ_0⋯Γ_9.
- Labels:
  - **4** / **4̄** = {χ₊ = ±1};
  - **2_L** / **2_R** = {χ₋ = ±1};
  - {γ_F = +1} = (4,2,1) + (4̄,1,2) and {γ_F = −1} = (4,1,2) + (4̄,2,1).
- Sources:
  - `../../scripts/fst_check2.py`, lines 11–37, read through `../../scripts/core_model_II.py`;
  - Reading A §2.3, eq. (gammas), and App. A.1;
  - restatement `prop:sixteen` and `prop:parity`.
- The scripts import the gamma matrices from `fst_check2.py`'s own declarations and do not retype them.

### 1.2 E10 and the twisted involution

- **Dynkin diagram.** Nodes 1–9 are the A9 chain, α_i = e_i − e_{i+1}, in the basis dual to the ten level-zero
  directions. Node 10 is α_10 = e_8 + e_9 + e_10, attached to node 7.
  - This is the convention of `e_series_check.py`.
  - Damour–Kleinschmidt–Nicolai draw the mirror image (α_10 = e_1 + e_2 + e_3 on node 3), which is the same diagram.
  - The inner product is G^{ab} = δ^{ab} − 1/9. The Cartan matrix is symmetric and simply laced, with det = −1; this
    is verified.
- **Generators.** Chevalley generators e_i, f_i, h_i. The Chevalley (compact) involution is ω(e_i) = −f_i,
  ω(h_i) = −h_i.
- **The twisted involution.** θ = Ad(diag ε) ∘ ω, with ε ∈ {±1}¹⁰ of signature (6,4) (four entries −1).
  - θ(e_i) = −s_i f_i, where s_i is the character of diag ε on α_i: s_i = ε_i ε_{i+1} for i ≤ 9, and
    s_10 = ε_8 ε_9 ε_10.
  - The fixed-point generators are x_i = e_i + θ(e_i) = e_i − s_i f_i.
  - The level-zero fixed algebra is so(η), with η = diag ε ≅ so(6,4).
- **Relations.** The generalised Berman relations, derived in §2 from the Chevalley–Serre relations:
  - [x_i, x_j] = 0 if A_ij = 0;
  - [x_i, [x_i, x_j]] = −s_i x_j if A_ij = −1.
- **Placement of the negative directions.**
  - Primary placement: ε = (−,−,−,−,+,+,+,+,+,+). E10 directions 1–4 go to V₋ (Γ_6…Γ_9) and 5–10 go to V₊ (Γ_0…Γ_5),
    each in order. This is `e_series_check.py`'s choice (t = 4 negatives taken first).
  - Robustness: all C(10,4) = 210 placements.

### 1.3 What is built

1. **The 32 (spin ½).**
   - Level zero acts by Cl(6,4) bivectors: x_i ↦ (ε_{i+1}/2) Γ_{π(i)} Γ_{π(i+1)}, where π maps E10 directions to
     programme gammas.
   - Level one acts by a three-form: x_10 ↦ (1/2) Γ_{π(8)} Γ_{π(9)} Γ_{π(10)}. This is the de Buyl–Henneaux–Paulot /
     DKN construction, transplanted from Cl(10) to Cl(6,4).
2. **The 320 (vector-spinor),** on V ⊗ S.
3. **A systematic search** that does not assume the three-form. For a given level-zero module M, find every operator
   X_10 on M that satisfies all the relations involving x_10: it commutes with the x_i for i ≠ 7, and satisfies the two
   adjacent relations with x_7. This covers Hodge-dual assignments and any other choice. It is run on:
   - M = 16 alone;
   - M = 32;
   - M = 320;
   - if time allows, M = 16 ⊕ 144.

For each representation, the following are computed:
- the relation residuals;
- the commutant of the generated algebra;
- whether γ_F, χ₊ or χ₋ commutes with all generators;
- the level-zero and su(4) + su(2)_L + su(2)_R content of every invariant subspace found.

### 1.4 Decision rule

- **PASS:** a spinor-type representation of K_(6,4)(E10) has a K(E10)-invariant subspace whose level-zero content is
  exactly (4,2,1) + (4̄,1,2), with the fibre's γ_F = +1 chirality.
- **CLOSED:** no such representation among those constructed, with the obstruction identified.
- **INCONCLUSIVE:** the twisted representation could not be constructed or verified.

### 1.5 Expectations, disclosed before computing

- **The brief's author expected CLOSED,** from the odd-generator argument: a three-form is odd in the Clifford algebra,
  anticommutes with the ten-dimensional chirality, and so maps {γ_F = +1} to {γ_F = −1}. The test is therefore not
  blind.
- **This session also expects CLOSED.** Before computing, it sketched a representation-independent version of that
  argument ("level parity"):
  - Lift −1 ∈ SO₀(6,4) to the level-zero group.
  - Ad(−1) acts on E10 as (−1)^level, because a level-ℓ root has Σ_a m_a = 3ℓ.
  - So in every representation, the image Ω of that lift anticommutes with every odd-level generator.
  - On spinorial level-zero modules, Ω is ±i times a chirality of γ_F type.
  - If this holds, no K(E10)-invariant subspace of any representation can carry only one sign of Ω. That would close
    the test for all representations, not only those constructed.
  - This is a hypothesis. §2–§3 test it numerically and §4 states it as a proposition only if it survives.

### 1.6 Secondary items (not part of the label)

- **(S1) Total-space variant.** The programme's physical family is Majorana–Weyl in the total space.
  - In the NCG reading (S, γ_F, J₊), {γ_F = −1} carries the same family's conjugates. The opposite-chirality copy is
    removed by the total grading γ_M ⊗ γ_F, not by γ_F alone.
  - Diagnostic: on C⁴ ⊗ C³² (Cl(1,3) ⊗̂ Cl(6,4)), can a K(E10) action commute with γ_M ⊗ γ_F, and at what price?
  - This is reported as a caveat. It does not change the label, which follows §1.4 exactly as the user stated it.
- **(Q1) Literature.** Is λ = 1/(9−n), or "E11's level-zero invariant form is the de Donder λ = −1/2 DeWitt form",
  already in the literature?
- **(Q3) Observer polarisation.** Is R = τ∘T the level-zero restriction of E11's Cartan involution composed with the
  Englert–Houart temporal involution?
- **Budget.** About two hours for Q1 and Q3 together. Literature reading goes to at most two subagents.

---

*Sections 2–6 were written after the computations.*
- **Tags.** [C] computed here; [L] literature, checked in the reading reports `lit_kE10_spinors.txt` and `lit_Q1_Q3.txt`;
  [I] inference.
- **Scripts and logs.**
  - `ke10_common.py`: shared helpers.
  - `ke10_spinor32.py` → `ke10_spinor32_run1_output.txt`.
  - `ke10_vector_spinor320.py` → `ke10_vector_spinor320_run1_output.txt`.
  - `ke10_total_space.py` → `ke10_total_space_run1_output.txt`.
  - `q3_observer_involution.py` → `q3_observer_involution_run1_output.txt`.
- **Residual notation.** "Residual" means the largest matrix entry of the difference. Generators have entries of
  size ½.

## 2. Construction and verification

### 2.1 The programme's module [C]
- The Clifford relations {Γ_a, Γ_b} = 2G_ab hold with residual 0. Γ_0…Γ_5 are Hermitian and Γ_6…Γ_9 anti-Hermitian
  (residual 0).
- γ_F = χ₊χ₋ = **+i**Γ_0⋯Γ_9, as Reading A states; γ_F² = χ₊² = χ₋² = 1 and [χ₊, χ₋] = 0.
- The matrices agree entry for entry with the exact declarations in `core_model_II.py`, for Γ_a, for γ_F, and for
  the J₊ matrix Γ_0Γ_2Γ_4Γ_7Γ_9 (deviation 0).

### 2.2 E10 and the twisted relations [C]
- The Cartan matrix is symmetric, with det = −1, and node 10 is attached to node 7.
- With x_i = e_i − s_i f_i, three lines from the Chevalley–Serre relations give the generalised Berman relations:
  - [x_i, x_j] = 0 if A_ij = 0;
  - [x_i, [x_i, x_j]] = −s_i x_j if A_ij = −1.
- Checked in sl(3) and sl(2) ⊕ sl(2) for all four sign pairs: residual 0.
- **Over C nothing changes.** Rescaling x_i → c_i x_i with c_i² = s_i maps the compact (Berman) relations onto the
  twisted ones.
  - Equivalently, θ_ε = Ad(t) ∘ ω is conjugate to ω by Ad(t^{1/2}), with t^{1/2} a complex torus element.
  - So K_θ(E10) ⊗ C ≅ K(E10) ⊗ C. Every complex representation of one is a representation of the other, with the
    same invariant subspaces.
  - The twist changes the real form of the image, not the complex representation theory.

### 2.3 The 32 for the primary placement [C]
- **Placement.** ε = (−,−,−,−,+,+,+,+,+,+): E10 directions 1–4 go to Γ_6…Γ_9 and 5–10 to Γ_0…Γ_5.
  - The sign character is s = (+,+,+,−,+,+,+,+,+,+).
  - Only x_4 = e_4 + f_4, the boost between directions 4 ∈ V₋ and 5 ∈ V₊, is non-compact.
- **Generators.** x_i ↦ (ε_{i+1}/2) Γ_{π(i)} Γ_{π(i+1)}. This equals the spin-representation image of x_i (deviation
  0), and the spin map is a homomorphism on level zero (residual 0). The level-one generator is
  x_10 ↦ ½ Γ_{π(8)} Γ_{π(9)} Γ_{π(10)} = ½ Γ_3Γ_4Γ_5 in programme labels.
- **Every relation holds exactly:** adjacent and non-adjacent residuals are both 0.
- **Generated Lie algebra.** Complex dimension 496 and real dimension 496.
  - Its trace form has 256 positive and 240 negative directions, so the image is **so(16,16)**, a real form of
    so(32,C).
  - For the compact involution the image is so(32) [L: DKN06 eq. (2.44)].
- **Irreducible.** The generated associative algebra is all of M₃₂(C) (dimension 1024), so the 32 is irreducible by
  Burnside's theorem.
- **All 210 placements** of the four negative directions:
  - relation residuals 0;
  - commutant dimension 1;
  - x_10 anticommutes with γ_F in every one;
  - the number of non-compact simple generators ranges over 1–9 across placements.

## 3. Commutants, invariant subspaces and content

### 3.1 The 32 [C]
- **Chirality.**
  - γ_F commutes with x_1…x_9 and anticommutes with x_10: |[γ_F, x_10]| = 1 and |{γ_F, x_10}| = 0.
  - χ₊ anticommutes with x_4 and x_10, and χ₋ anticommutes with x_4. As expected, neither is even level-zero
    invariant.
- **Commutants.**
  - Of the K(E10) image: dimension **1**, the scalars. The largest null eigenvalue is 2·10⁻¹⁶, the next 1.0.
  - Of level zero: dimension 2, spanned by 1 and γ_F.
  - Of so(7) ⊕ so(3) (nodes 1–6, 8, 9): dimension 4.
- **Invariant subspaces.** Only 0 and C³².
  - Level-zero content: so(10)_C highest weights (½,½,½,½,−½) on {γ_F = +1} and (½,½,½,½,½) on {γ_F = −1}.
  - Under su(4) + su(2)_L + su(2)_R:
    - {γ_F = +1} = (4,2,1) + (4̄,1,2);
    - {γ_F = −1} = (4,1,2) + (4̄,2,1).
  - This reproduces `prop:sixteen` with the programme's labels (**4** = {χ₊ = +1}, **2_L** = {χ₋ = +1}). The one
    invariant subspace is the family plus its mirror.
- **Real structures.**
  - The K(E10)-invariant antilinear maps J = C ∘ conj form one complex line, spanned by the programme's **J₊** (KO
    dimension six; residual 4·10⁻¹⁶).
  - J₋ = γ_F J₊ commutes with level zero but anticommutes with x_10.
  - J₊ commutes with Ω (below). So on the Majorana spinors S^{J₊} ≅ R³², viewed as C¹⁶ through Ω, the odd generators
    act antilinearly.
- **The level-zero lift of −1.** Let Ω := exp(π(J_12 + J_34 + J_56 + J_78 + J_{9,10})). For this placement the five
  planes are compact and J_78 = x_7.
  - Ω = **−iγ_F** (residual 3·10⁻¹⁶).
  - Ω x_10 Ω⁻¹ = −x_10 (residual 6·10⁻¹⁷).
  - From the relation (ad x_7)² x_10 = −x_10 alone, exp(π ad x_7) x_10 = −x_10 (residual 2·10⁻¹⁶).

### 3.2 The level-one generator, solved for rather than assumed [C]
For a level-zero module M, find every X on M that:
- commutes with x_1…x_6, x_8, x_9;
- satisfies (ad x_7)² X = −s_7 X;
- satisfies [X, [X, x_7]] = −s_10 x_7.

These are all the relations that involve x_10.

| M | so(7)+so(3) commutant | after the linear condition | level-one generators |
|---|---|---|---|
| 16 = {γ_F = +1} | 1 | 0 | none |
| 16̄ = {γ_F = −1} | 1 | 0 | none |
| 16 ⊕ 16 | 4 | 0 | none |
| 32 | 4 | 2 | one conjugacy class (below) |

- **The 16, in any number of copies, carries no level-one generator.**
  - so(7) ⊕ so(3) acts on the 16 as the irreducible (8,2), so the only candidates commuting with it are multiples of
    the identity on each copy.
  - The linear condition kills these.
  - X = 0 then violates [X, [X, x_7]] = −s_10 x_7, since x_7 ≠ 0 on the 16.
- **On the 32**, the linear conditions leave span{T, U}: T = ½Γ^{8 9 10} is the three-form and U = ½Γ^{1⋯7} its
  Hodge dual.
  - For X = aT + bU the quadratic relation reads a² + b² = 1, with q = −𝟙 exactly.
  - Every point of this conic is conjugate to T by exp(φ Γ_vol), which commutes with level zero.
  - Every point anticommutes with γ_F (checked on six points; residual 0).
  - So the Hodge-dual assignment is the same representation, and no level-one assignment on the 32 preserves γ_F.

### 3.3 The vector-spinor V ⊗ S = C³²⁰ [C]
- **Level zero is multiplicity-free:** 16 ⊕ 16̄ ⊕ 144 ⊕ 144̄, with Casimir values 45/4, 45/4, 85/4, 85/4.
  - Every K(E10)-invariant subspace is therefore a union of these four.
  - γ_F-type: the 16 and the 144̄ have γ_F-type +1, the 16̄ and the 144 have γ_F-type −1.
  - Pati–Salam content of the two 144s:
    - 144 = (20,2,1) + (20̄,1,2) + (4,1,2) + (4,3,2) + (4̄,2,1) + (4̄,2,3);
    - 144̄ = the conjugate pattern, which contains (4,2,1) and (4̄,1,2).
- **Solving for x_10 on C³²⁰** (torus method):
  - the so(7)+so(3) commutant has dimension 24 (2560 unknowns; null and next eigenvalues 3·10⁻¹⁴ and 0.75);
  - the linear condition leaves dimension 10;
  - the quadratic relation has 55 monomials of rank 15;
  - 173 of 200 damped random starts converge, and all solutions fall into **one** gauge class (same block pattern and
    same gauge-invariant round trips).
- **That class:**
  - x_10 connects 16↔16̄, 16↔144, 16̄↔144̄ and 144↔144̄, in both directions;
  - relation residuals ≤ 2·10⁻¹²;
  - Ω x_10 Ω⁻¹ = −x_10 (residual 10⁻¹³);
  - the commutant of the K(E10) image on C³²⁰ has dimension **1**;
  - the only invariant union is the whole 320, which carries both γ_F-types.

  So the 320 is irreducible and contains the 16̄ (and both 144s) alongside the 16.
- **It is the published vector-spinor** [L + C]: DKN06 eq. (2.26), also KN06 (8) and dBHP06 (2.8).
  - Compact case: the formula satisfies the relations exactly (residual 10⁻¹⁶).
  - Twisted case: with the (6,4) metric in place of δ (as KN06 §3.4 allows), and our vector index read as DKN's
    lower index, it also satisfies them (residual ≤ 10⁻¹⁶). Read with an upper index, the non-adjacent relations fail:
    that is an index mismatch with our level zero, not a failure of the formula.
  - Its round-trip invariants, in the compact and the twisted form alike, equal those of the solved class to
    2·10⁻¹⁵. So the search reproduces the literature.
- **Every union of the four components:**

| union | γ_F-types | candidates after linear condition | verdict |
|---|---|---|---|
| 16, 16̄, 144, 144̄, 16̄+144, 16+144̄ | one type | 0 | none (no Ω-odd operator) |
| 16 + 16̄ | both | 2 | **the 32** |
| 16 + 144 | both | 2 | none, linear certificate |
| 16̄ + 144̄ | both | 2 | none, linear certificate |
| 144 + 144̄ | both | 4 | none, linear certificate |
| any three components | both | 4 or 6 | none, linear certificate |
| all four | both | 10 | **the 320** |

  - **The linear certificate:** for every X, [X, [X, x_7]] lies in the span of the quadratic-monomial terms, while
    s_10 x_7 lies outside that span (the rank rises by one). So no X solves the relation, whatever the solver does.
  - Within V ⊗ S, then, no K(E10) module contains the 16 without the 16̄. In particular there is none with level-zero
    content 16 ⊕ 144, and the 320 does not split as 32 ⊕ 288.

## 4. The obstruction for every representation

**Proposition (level parity) [C, a proof; the numerics of §3 are instances].** Let ρ be any finite-dimensional
complex representation of K_θ(E10), where θ is the (6,4)-twisted involution. Faithful or not, of any spin, and with
any assignment of the level-one generator compatible with the defining relations, the following hold.
- (a) The level-zero element Ω = exp(π ρ(J_12 + J_34 + J_56 + J_78 + J_{9,10})), which lifts −1 ∈ SO₀(6,4), commutes
  with ρ(x_1)…ρ(x_9) and anticommutes with ρ(x_10).
  - More generally, Ad Ω = (−1)^level on the image of every level.
- (b) On level-zero spinorial modules Ω = ±i, and on the 32 Ω = −iγ_F.
- (c) Let W be a nonzero K(E10)-invariant subspace on which level zero acts spinorially (Ω² = −1). Then both
  eigenspaces W_± = {iΩ = ±1} are nonzero.

  In particular, no K(E10)-invariant subspace of any representation has level-zero content made only of γ_F = +1-type
  irreducibles. A fortiori none restricts to (4,2,1) + (4̄,1,2) alone.

*Proof.*
- **(a), level zero.** Ω lifts −1, which is central in SO(6,4), so Ad Ω is trivial on level zero.
- **(a), x_10.** In the primary placement the planes (12), (34), (56) lie in directions 1–7 and (9,10) in directions
  8–10, so J_12, J_34, J_56 lie in the so(7) generated by x_1…x_6 and J_{9,10} = x_9 lies in the so(3) of x_8, x_9.
  - x_10 commutes with both, by the non-adjacent relations, and J_78 = x_7.
  - Since the five rotations commute, Ω x_10 Ω⁻¹ = exp(π ad x_7) x_10.
  - The adjacent relation (ad x_7)² x_10 = −s_7 x_10 = −x_10 then gives exp(π ad x_7) x_10 = cos π · x_10 = −x_10.
- **(a), all levels.** On E10 itself, Ad(−1_{GL(10)}) multiplies a root space by (−1)^{Σ m_a}. A level-ℓ root has
  Σ m_a = 3ℓ. So Ad(−1) = (−1)^level, and it commutes with θ.
- **(a), only relations used.** The argument uses only relations that hold in K_θ(E10), so it holds in every
  representation. Berman's presentation theorem is not needed, and nor is any Clifford realisation.
- **(b).** On a spinorial irreducible every weight of J_{2k−1,2k} is half-integral, so Ω = exp(iπ Σ_k m_k) = ±i. On
  the 32, Ω = −iγ_F is computed directly (§3.1).
- **(c).**
  - Ω is an exponential of level-zero elements, so it preserves W.
  - By (a), ρ(x_10) maps W_± into W_∓.
  - Suppose W₋ = 0. Then ρ(x_10)|_W = 0, and [x_10, [x_10, x_7]] = −s_10 x_7 forces ρ(x_7)|_W = 0.
  - The adjacent relations along the connected Dynkin diagram then force every ρ(x_i)|_W = 0.
  - So level zero acts trivially on W and Ω|_W = 1, contradicting Ω² = −1. The case W₊ = 0 is the same. ∎

**Scope.**
- **Every sign-type involution, including the compact one.** Over C the statement holds for all of them; the
  complexified algebras coincide (§2.2), and the 210 placements of §2.3 are instances.
- **The tensorial part of a representation.** It (Ω² = +1) is a K(E10)-submodule of its own, since Ω² is central
  (Ad Ω² = 1). So the spinorial part can be treated separately.
- **What the proposition does and does not fix.**
  - It does not say which γ_F = −1-type irreducible must accompany the 16. On the 32 it is the 16̄ itself.
  - Within V ⊗ S, the union atlas of §3.3 shows that the 16̄ is always present.

**The brief's cases, answered.**
- **The vector-spinor:** irreducible, with both halves (§3.3).
- **Hodge-dual level-one assignments:** all conjugate to the three-form, and all odd (§3.2). More generally, *every*
  level-one operator compatible with the relations is Ω-odd by (a).
- **Unfaithful higher-spin realisations:** covered by the proposition, which needs no construction. Examples are the
  spin-5/2 1728 and spin-7/2 7040 [L: KN13 §5; KNV18].
- **Any other invariant structure that might single out the 16:**
  - invariant subspaces, splittings and projectors are excluded by (c);
  - commutant elements give invariant subspaces as (generalised) eigenspaces, and on the 32 and the 320 the commutant
    is the scalars;
  - the unique invariant real structure J₊ exchanges the halves, and the Majorana 32 has no γ_F-chirality at all;
  - γ_F itself, or any operator proportional to Ω on the spinorial part, anticommutes with the odd levels.
  - Only by adjoining operators from outside K(E10) can one split the halves, and then the structure is no longer
    K(E10).

**Consistency with the literature** [L].
- No paper states the obstruction as a theorem; it follows from their equations.
  - Kleinschmidt–Nicolai remark that a chirality operator commuting with the action exists for K(AE3) but "does not
    exist for K(E10)" (KN13, footnote 13).
  - DKN06 and KN16 give the 32 as one real (Majorana) 32 of so(10), and DKN06 gives its quotient so(32).
- Chiral 16s exist only for subalgebras: K(E9) (KNV18, footnote 9) and K(DE10) (KN06 §3.3).
  - For K(E9) the argument indeed fails: its level zero is so(9), and −1 ∉ SO(9).
- Nobody has built spinors of K(E10) for a (6,4)-twisted involution. KN06 §3.4 only remarks that an SO(n−p, p) metric
  may be used in the same formulas, which §3.3 confirms for the 320.

## 5. Secondary items

### S1. The total-space variant (caveat; not part of the label) [C]
`ke10_total_space.py`: Cl(1,3) ⊗̂ Cl(6,4) on C⁴ ⊗ C³². Level zero acts on the fibre factor; the total grading is
Γ = γ₅ ⊗ γ_F.

- **Two Lorentz-invariant assignments fail.** Both x_10 ↦ 1 ⊗ x_10 and x_10 ↦ γ₅ ⊗ x_10 (the latter is the fibre
  three-form inside the graded product) satisfy all relations. Both anticommute with Γ, so they map the programme's
  Majorana–Weyl family into the mirror sector.
- **Dressing with an odd spacetime element works.** x_10 ↦ γ⁰ ⊗ x_10 satisfies all relations (residual 0) and
  commutes with Γ.
  - Its Γ = +1 subspace (dimension 64) = (γ₅ = +1, 16) ⊕ (γ₅ = −1, 16̄) is K(E10)-invariant. This is the family with
    its conjugates.
- **The price.**
  - It breaks boosts while keeping rotations (|[boost, x_10]| = 1). No Lorentz-invariant odd element of Cl(1,3) exists
    (the dimension of that space is 0), so every such dressing needs a preferred spacetime direction.
  - It is generic: it is the graded-tensor-product trick, available to any algebra whose odd part is generated by an
    inner Z₂-grading. So under the 7 Oct screen it says nothing specific about E10.
  - The invariant subspace still contains 2 × 16 ⊕ 2 × 16̄ at level zero: it is two copies of the irreducible 32
    (commutant dimension 4).
  - Compatibility with the total Majorana condition was not checked.
- **Context.** For a Lorentzian base the programme's adopted reading is (J₋, γ_F), and J₋ is odd under K(E10)'s odd
  levels (§3.1). The same obstruction appears there.

### Q1. λ = 1/(9−n) in the literature [L]
- **Known.**
  - The general formula is G^(k) = 𝟙 + Ξ/(9−k) on the level-zero Cartan, with inverse 𝟙 − Ξ/9 (Ξ the all-ones
    matrix), for all k ≤ 11. It is in Englert–Houart–Taormina–West, JHEP 09 (2003) 020, eq. (2.42), and earlier, up to
    normalisation, in Banks–Fischler–Motl, JHEP 01 (1999) 019, App. A, eq. (A.1).
  - The full E11 form on gl(11), tr XY − ½ trX trY, is in Englert–Houart, JHEP 01 (2004) 002, eqs. (2.20)–(2.21),
    and again in later papers (Bossard et al. 2017 (A.21); West 2025 (2.6)).
- **Not general to E11 alone.** EHTW eq. (2.68) gives the same −½ on the gravity line gl(D) of every very-extended
  G⁺⁺⁺. So λ = −½ reflects covariant (very-extended) gravity, not E11 specifically. This corrects the reading of A1
  in the 28 Sep addendum.
- **Partly known.**
  - The λ = −½ kinetic term on Lorentzian metrics is written out in EH (2.25) and in Englert–Henneaux–Houart (2005)
    eq. (2.14), but never named DeWitt or de Donder there. Only E10's λ = −1 is called the DeWitt supermetric (DHN,
    HPS).
  - Pettit–West (2018) find the de Donder condition in an E11-invariant gauge fixing, without linking it to the form.
- **Not found.** The remark that the trace reversal is an involution only for n = 4 appears in no paper read.
- **Citation correction for the record.** Keurentjes, "E11: sign of the times", is Nucl. Phys. B 697 (2004) 302.

### Q3. The observer polarisation and the temporal involution [C + L]
`q3_observer_involution.py`. The answer is **no**.
- **The composite gives T only.** The Englert–Houart temporal involution on gl(4) is θ_EH(X) = −ηXᵀη (EHH 2005 eq.
  (2.6), Ω₁). Composed with the Cartan involution it is Ad(η), and on the coset tangent space V it is exactly
  T: h ↦ ThT (residual 0). It is not R = τ∘T (difference 0.5).
- **τ is a ratio of forms, not of involutions.**
  - E11's level-zero form, pulled back to V, is G_{−1/2}/4 (residual 0), and τ = G⁻¹G₀ (residual 0).
  - Equivalently, R is the Cartan majorant of the plain trace form, written relative to E11's form: its majorant
    −tr(X ω(Y)) equals G(·, R·)/4 and has signature (10,0).
  - E11's own Cartan majorant −(X, ω(Y)) equals G(·, T·)/4 and is indefinite, with signature (9,1): the conformal
    mode is negative.
- **Literature.** No paper relates the composite to a majorant or to the trace reversal [L].

## 6. Result

**Label: CLOSED.**
- No spinor-type representation of K_(6,4)(E10) has a K(E10)-invariant subspace whose level-zero content is the 16
  alone.
- **The obstruction is level parity.**
  - The fibre chirality is the spin lift of −1 ∈ SO₀(6,4) (Ω = −iγ_F), and −1 acts on E10 as (−1)^level.
  - So every odd-level generator anticommutes with γ_F, in every representation (§4).
- The decision rule of §1.4 was applied as written. The expectation of §1.5 was confirmed.

**Key numbers.**
- **The 32.**
  - Twisted relation residuals: 0 (adjacent and non-adjacent; all 210 placements).
  - Image so(16,16): dimension 496, trace form (256, 240). Associative closure M₃₂(C), so irreducible.
  - Commutant dimension 1. Level-zero commutant span{1, γ_F}.
  - Invariant subspaces: C³² only, with content (4,2,1) + (4̄,1,2) + (4,1,2) + (4̄,2,1).
  - |[γ_F, x_10]| = 1 and |{γ_F, x_10}| = 0. Ω = −iγ_F.
  - The unique invariant real structure is J₊.
  - Level-one generators: none on the 16, 16̄ or 16⊕16; on the 32, one conjugacy class (the conic a² + b² = 1), all
    odd.
- **The 320.**
  - Level zero is 16 ⊕ 16̄ ⊕ 144 ⊕ 144̄.
  - The level-one generator is unique up to gauge (173 of 200 starts converge, one class), and is DKN06 (2.26).
  - Relation residuals ≤ 2·10⁻¹²; commutant dimension 1; irreducible; contains both chiralities.
  - The 32 and the 320 are the only K(E10) modules among the 15 unions of its components; the others are excluded by
    linear certificates or carry no candidate.
- **Total space (S1).** The total grading can be preserved only by a boost-breaking dressing, and the invariant
  subspace is then two copies of the 32.
- **Q3.** ω∘θ_EH restricts to T, not R. The forms' Cartan majorants have signatures (9,1) for E11's form and (10,0)
  for the trace form.

**What it means for the programme.**
- **The E-series line closes as a source of the family and its dynamics.**
  - The reason is structural, not a matter of which representation was tried. The programme's chirality γ_F is, up to
    a factor −i, the central element of the level-zero spin group. E10's level grading makes that element act as
    (−1)^level.
  - So K(E10) is chirality-blind by construction. Its odd generators are fibre-odd operators. Its level-zero shadow is
    always the family together with fibre-odd partners: the mirror half on the 32, and the 16̄ and both 144s on the
    320.
  - This is the algebraic counterpart of a familiar fact. Eleven-dimensional supergravity, whose hidden symmetry
    K(E10) is, is not chiral: its ten-dimensional chirality is the eleventh gamma matrix.
- **What survives is small and kinematic.**
  - (i) The A1 fact λ = 1/(9−n), with λ = −½ for E11. It is already in the literature (EHTW 2003; EH 2004) and holds
    for the gravity line of every very-extended algebra, so it is a statement about covariant gravity, not about E11.
  - (ii) K_(6,4)(E10) does act on the programme's own 32: irreducibly, with image so(16,16), and with the programme's
    KO-six J₊ as its unique invariant real structure.
  - (iii) Its odd generators are J₊-real three-forms. By Reading A's menu theorem those are the Λ²(16) = 120 channel,
    the menu of the κ = −1 (m = 2) readings. They are not in the Sym²(16) = 10 ⊕ 126 menu, which carries the
    programme's Higgs and Majorana couplings.
  - None of this gives the family dynamics.
- **The total-space caveat (S1) does not reopen the line.** Preserving the programme's total grading needs the odd
  generators to carry a spacetime direction. That breaks boosts and is generic to any algebra with an inner
  Z₂-grading. The resulting invariant subspace still contains the 16̄ at level zero.
- **Recommendation.** Record the result as one paragraph and do not pursue the E-series further as a dynamics source.

**Paragraph for the restatement, section "What the failed routes have in common".** Unlike the patterns listed there,
this one is a theorem. The citation keys are placeholders to be matched to the bibliography; `\cite{Notes}` stands
for this note.

```latex
\emph{A hidden symmetry of supergravity is not chiral.} The fibre has a Kac--Moody echo:
the invariant form of \(E_{11}\), restricted to its level-zero \(\mathfrak{gl}(4)\), is
\(G_{-1/2}\) \cite{EHTW,EnglertHouart}, and \(E_{10}\) with a \((6,4)\)-twisted involution
has the frame algebra \(\so(6,4)\) at level zero. One may therefore ask whether the
generation is the level-zero shadow of a spinor of the involutory subalgebra
\(K(E_{10})\), whose dynamics would be the cosmological billiard. It is not. The fibre
chirality is, up to a factor \(-i\), the spin lift of \(-1\in\SO_0(V,G)\), and \(-1\)
acts on \(E_{10}\) as \((-1)^{\mathrm{level}}\). So in every representation of
\(K(E_{10})\) the level-one generators anticommute with \(\gF\), and no invariant subspace
carries one fibre chirality \cite{Notes}; the irreducible \(\mathbf{32}\) is
\(\{\gF=+1\}\oplus\{\gF=-1\}\), and the vector-spinor \(\mathbf{320}\) contains both halves
as well (cf.\ \cite{KN13}, who note that no chirality operator commutes with
\(K(E_{10})\)). This is the algebraic counterpart of the familiar fact that
eleven-dimensional supergravity, whose hidden symmetry \(K(E_{10})\) is, is not chiral.
```

*Addendum (7 Oct, later).* On the user's instruction the paragraph was inserted into the restatement's
Section 9, in a revised form with sharper citations:
- EHTW and Englert–Houart for the form;
- Damour–Henneaux–Nicolai for the billiard;
- de Buyl–Henneaux–Paulot and DKN for the 32;
- the record [KE10Test];
- check A26.

The text in `restatement_paper/restatement.tex` is authoritative. Its QA is
`restatement_paper/checks/restatement_delivery_2026-10-07_ke10.py`.

*Time used: about one hour of the one-day box (19:22 to 20:25 on 7 Oct; final logs 20:23). Nothing was committed,
and no paper, canon file, START_HERE.md or PAPERS.md was touched.*
