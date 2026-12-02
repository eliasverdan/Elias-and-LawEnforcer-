# What can a Lorentzian metric generate? Compact gauge connections built from the metric (12 Oct 2026)

*Asked 12 Oct 2026: "do item 1" — a precise replacement for Gate 538's naturality bound, whose use the bridge audit of
9 Sep suspended (`audits/GEOMETRY_DYNAMICS_BRIDGE_AUDIT_2026-09-09.md` l.37–54, four proof problems). Exact checks:
`lorentzian_naturality_checks.py`, log `lorentzian_naturality_checks_run2_output.txt`. Revised the same day after an
independent referee report; the report and its disposition are in `REFEREE_2026-10-12.txt`.*

Throughout, "gauge" for an internal algebra means a principal-bundle connection. Diffeomorphisms are called
diffeomorphisms. Labels: **PROVEN** (proof below), **COMPUTED** (exact check, with its K-number), **PREMISE**
(physical input).

## 0. The question and the answer

Gate 538 claimed that a connection built locally and diffeomorphism-equivariantly from a metric has
dim G ≤ dim so(n) = 6. The audit found four problems with its proof:
- the "generic gauge orbit" premise (N3) is non-standard;
- the diffeomorphism subtraction is unproved;
- the stabiliser count is wrong;
- the saturation by Levi-Civita is asserted, not proved.

Theorem 4.1's five routes compare budgets with all 21 dimensions of the Pati–Salam algebra, so they do not address
smaller factors either (so(4) report, `../so4_soldering_2026-10-12/REPORT.md`).

**The answer is about compactness and signature, not dimension.** For a Lorentzian metric (n ≥ 3), every metric-natural
connection whose structure algebra is of compact type, whatever its dimension:
- **(A)** is trivial on Minkowski space, de Sitter space and universal anti-de Sitter space, and flat on every spacetime
  locally isometric to one of them. This needs only that G has finitely many components, or that the lifted isometries
  act continuously.
- **(B)** if it lives on a bundle associated to the frame bundle, is a composite: the trivial connection plus a
  𝔤-valued 1-form built from the metric's jets.

If the rule is moreover regular ((R), which is Gate 538's N1 made precise), it also:
- **(C)** is trivial on every simply connected FRW spacetime;
- **(D)** has zero field strength at first order around Minkowski: it carries no vector waves. For class B,
  differentiability at the flat metric suffices.

In Euclidean signature A, C and D all fail. The self-dual spin connection is a metric-natural compact connection, and on
S⁴ it is the BPST instanton (E).

Corollary F follows. Take the physical premise that each factor of the Pati–Salam algebra has propagating gauge bosons
with a nonzero linear field strength around Minkowski. Then no factor can come from the Lorentzian metric through any
local, diffeomorphism-natural rule that is regular, or of class B and differentiable at the flat metric.
[Corrected 13 Nov 2026 after the S5 referee read: the corollary needs a no-composites premise, that the gauge bosons
are first-order excitations, not composites or bound states of metric fluctuations (a metric-built connection whose
field strength starts at second order in h is not excluded by Theorem D), and the structure-group hypothesis of
Theorem A (finitely many components or continuous lifts) or of H4/H7 Lemma W; the premise is a reading of data plus
that assumption, not data alone; see standalone_papers/S5_naturality/REFEREE_S5_2026-11-13.txt, M1.]

## 1. Definitions

- **Compact type.** A real Lie algebra 𝔤 admits a positive-definite ad-invariant inner product. Equivalently, it is
  compact semisimple ⊕ abelian. This includes su(4)⊕su(2)⊕su(2), so(4), su(2), u(1)^k, and the Lie algebra of every
  compact group. A connected Lie group with such an algebra is R^a × K_c with K_c compact.
- **Metric-natural connection.** In dimension n ≥ 3 this assigns, to every oriented, time-oriented Lorentzian
  n-manifold (X,g), a principal G-bundle P_g → X with a connection ω_g, and, to every isometric open embedding f that
  preserves orientation and time orientation, a smooth principal-bundle map f̃ covering f with f̃*ω_h = ω_g,
  functorially.
  - This is exactly "built locally and diffeomorphism-equivariantly from the metric".
  - The rule must be defined for every Lorentzian metric, the flat one included (universality, as in Gate 603's
    flat-germ argument).
- **Regularity (R).** The rule has finite order r and depends smoothly on the jets.
  - In normal coordinates it is a smooth SO₀(1,n−1)-equivariant principal G-bundle with connection over the space V_r
    of normal-form r-jets, a finite-dimensional linear representation.
  - So the action of the stabiliser of a jet v on the fibre over v is a homomorphism depending continuously on v, and
    ω is a smooth function of the jets.
- **Frame-associated class (B).** P_g = SO₀(g) ×_ρ G for a homomorphism ρ: SO₀(1,n−1) → G. Here SO₀(g) is the bundle
  of oriented, time-oriented orthonormal frames, and isometries act through their natural lift to frames.
  - The spin version (ρ: Spin₀(1,n−1) → G) needs a spin structure and a chosen lift of each embedding. It is
    gauge-natural rather than natural in g, but ρ is trivial anyway (Lemma 1), so nothing changes.
  - The trivial bundle is the case ρ = 1.

## 2. Statements

**Lemma 1 (no Lorentz algebra in a compact one).** [PROVEN; COMPUTED K1 for n = 3–6]
- For n ≥ 3, every Lie algebra homomorphism so(1,n−1) → 𝔤 with 𝔤 of compact type is zero.
- Every continuous homomorphism, from any connected Lie group with Lie algebra so(1,n−1) to a Lie group with Lie algebra
  of compact type, is trivial. This covers SO₀, Spin₀, and the universal cover of SL(2,R) that appears as the isotropy
  group of universal AdS₃.

**Theorem A (maximally symmetric spacetimes).** [PROVEN; COMPUTED K3a, K3b]
- Hypothesis: ω is metric-natural, Lie G is of compact type, and either G has finitely many components (e.g. G compact)
  or the lifted isometry action is continuous.
- Conclusion: on Minkowski space, de Sitter space and universal anti-de Sitter space (n ≥ 3), P ≅ X × G and ω is the
  product connection. On every spacetime locally isometric to one of them, ω is flat.

**Theorem B (frame-associated constructions).** [PROVEN]
- Statement: in class B with Lie G of compact type:
  - ρ is trivial and P_g = X × G;
  - the connection induced by Levi-Civita is the trivial one;
  - every metric-natural connection on P_g is d + A_g, with A_g a metric-natural 𝔤-valued 1-form, i.e. a natural
    tensor field built from the jets of g.
- Such a connection is a composite of the metric.

**Theorem C (compact isotropy; FRW).** [PROVEN under (R); COMPUTED K4]
- (i) At a point whose isometry isotropy K_x (identity component) is compact, K_x acts trivially on the fibre P_x.
- (ii) On every FRW spacetime the curvature of ω vanishes at every point. If the spacetime is simply connected
  (R × R³, R × S³, R × H³), ω is trivial.

**Theorem D (first order around Minkowski).** [PROVEN under (R), or for class B differentiable at η; COMPUTED K5a–K5d]
- Statement: the first-order perturbation of ω around Minkowski is A⁽¹⁾ = Σᵢ Xᵢ d(cᵢ(□)R_lin), a gradient of the
  linearised scalar curvature. Here Xᵢ ∈ 𝔤 and the cᵢ are polynomials.
- So the linearised field strength vanishes identically. The first nonzero field strength around Minkowski is at least
  quadratic in curvature.

**Proposition E (Euclidean contrast).** [PROVEN; consistency checks K2a–c, K5c]
- For Riemannian n = 4, P₊ = ½(1+∗): so(4) → su(2)₊ is a Lie homomorphism. So the self-dual part of the Levi-Civita
  connection is a metric-natural compact connection (SO(3) on Λ²₊, or SU(2) on S⁺ when the manifold is spin), with
  curvature the self-dual part of the curvature operator.
- On the round S⁴ that operator is a nonzero multiple of 1 on Λ² (the sign is a convention), so F₊ ≠ 0 and is
  self-dual: the BPST instanton (standard, e.g. Eguchi–Gilkey–Hanson).
- Around flat R⁴, F₊⁽¹⁾ = P₊R_lin is generically nonzero. A, C and D all fail.
- In Lorentzian signature ∗∗ = −1 on two-forms (K2b), so the self-dual split is complex. **The obstruction is
  Lorentzian.**

**Corollary F (for the programme).** [PROVEN from D, given the PREMISE]
- **Premise:** each factor of the Pati–Salam algebra (su(4), su(2)_L, su(2)_R, and u(1)_{B−L} inside su(4)) has
  propagating gauge bosons with a nonzero linear field strength around Minkowski.
  [Corrected 13 Nov 2026 after the S5 referee read: the corollary needs a no-composites premise: "nonzero linear field
  strength" is meant at first order in the metric perturbation h, which data on gluons and W bosons (linear in the
  gauge amplitude) give only together with the assumption that they are not composites or bound states of metric
  fluctuations (a field strength starting at O(h²) could carry them only as such). It also needs the structure-group
  hypothesis of Theorem A or of H4/H7 Lemma W, which Theorem D uses. See
  standalone_papers/S5_naturality/REFEREE_S5_2026-11-13.txt, M1.]
- **Then** no factor's connection is produced by the Lorentzian metric through a local, diffeomorphism-natural rule
  that is regular, or of class B and differentiable at the flat metric.
- The physical connection is independent data, in the affine space of connections. This is the audit's "narrower
  statement", made a theorem within that scope.
- A metric-built composite may be added to an independent connection, but it cannot replace it.

## 3. Proofs

**Lemma 1.** Let B be a positive-definite invariant inner product on 𝔤 and φ: so(1,n−1) → 𝔤 a homomorphism. Then φ*B is
an invariant, positive-semidefinite form on so(1,n−1). Its radical {X : φ*B(X,X) = 0} is an ideal: for a semidefinite
form the radical is the null cone, and invariance makes it an ideal.

so(1,n−1) is simple for n ≥ 3, so the radical is 0 or everything.
- If it were 0, φ*B would be positive definite and invariant. Then every ad X would be skew for it and have purely
  imaginary eigenvalues. But ad(boost) has the real eigenvalues ±1.
- So φ*B = 0, hence B(φX, φX) = 0, hence φ = 0.

For a continuous homomorphism of Lie groups the differential is a Lie algebra homomorphism, hence zero; a connected
source group then maps to the identity. K1 confirms the invariant forms for n = 3–6: dimensions 1, 2, 1, 1, every nonzero
one indefinite. (For n = 2, so(1,1) ≅ R does map nontrivially to u(1); hence n ≥ 3.)

**Theorem A.** Let X be Minkowski, de Sitter, or universal anti-de Sitter space, o ∈ X, and H the connected isometry
group (for universal AdS, the universal cover of SO₀(2,n−1)). Its isotropy group K at o is a connected Lie group with
Lie algebra so(1,n−1). By naturality each h ∈ H lifts to a smooth bundle automorphism h̃ covering h and preserving ω.
Fix p ∈ P_o; then k̃p = p·ρ(k) defines a homomorphism ρ: K → G.

**ρ is trivial.**
- *If the lifted action is continuous,* ρ is continuous and Lemma 1 applies.
- *If G/G₀ is finite,* no continuity is needed. Let u be a null rotation in K. A boost along its null direction
  conjugates u to u^m for every m > 0, and u has conjugate m-th roots. So ρ(u) is conjugate to ρ(u)^m for every m. Then:
  - Its image in the finite group G/G₀ is conjugate to its m-th power for every m. Taking m equal to its order, it is
    trivial. Null rotations generate K, so ρ(K) ⊂ G₀, and the conjugating elements ρ(b) lie in G₀.
  - In G₀ ≅ R^a × K_c, conjugation by elements of G₀ fixes the central factor R^a. So the R^a-component x of ρ(u)
    satisfies x = mx, and x = 0.
  - The K_c-component is conjugate in K_c to its m-th powers. In a faithful unitary representation, its multiset of
    eigenvalues is invariant under every power map: a non-root of unity has infinitely many distinct powers, and a
    primitive q-th root becomes 1 at m = q. So every eigenvalue is 1, and the component is the identity.

  So ρ(u) = 1 for every null rotation, and ρ is trivial.

**The curvature vanishes.** Every k̃ (k ∈ K) fixes p and preserves ω. So the curvature F_p is invariant under K acting
on Λ²T*_oX ⊗ 𝔤, with trivial action on 𝔤. Since Λ²T*_o ≅ so(1,n−1) is the adjoint representation, which has no
invariant vector (no centre; K3b), F_p = 0. H acts transitively, so F ≡ 0.

**Triviality.** All three spaces are simply connected, so P ≅ X × G with ω the product connection. With a smooth action
this is also Wang's theorem [Wang 1958] with Λ|_𝔪 = 0, because 𝔪 = R^{1,n−1} has no K-invariant covector (K3a). For a
spacetime locally isometric to one of them, apply this to isometric embeddings of small balls: ω is flat.

**Theorem B.** ρ is trivial by Lemma 1 (continuity is automatic for a homomorphism of Lie groups used to form an
associated bundle), so P_g = X × G canonically. The connection induced by the Levi-Civita frame connection is
dρ(ω_LC) = 0, the trivial one. Two connections differ by a section of T*X ⊗ 𝔤, and both are natural, so A_g is a natural
𝔤-valued 1-form.

**Theorem C.**

(i) Let j be the r-jet of g at x in normal coordinates. Its stabiliser contains K_x, and so does that of t·j for
t ∈ [0,1]. The action is linear, and t·j is the jet of a metric in normal form: the normal-coordinate condition is linear
degree by degree. By (R), ρ_t: K_x → G (the action of K_x on the fibre over t·j) is continuous in t.

ρ_t(K_x) is compact and connected, so it lies in the compact factor K_c of G₀. Let π be a faithful unitary
representation of K_c. The multiplicity of the trivial representation in π∘ρ_t, ∫_{K_x} tr π(ρ_t(k)) dk, is continuous
in t and integer-valued, so it is constant. At t = 0 the jet is flat, its stabiliser is SO₀(1,n−1), and ρ₀ is trivial by
Lemma 1, so the multiplicity is dim π. Hence π∘ρ₁ is trivial, and so is ρ₁.

(ii) An FRW spacetime has isotropy SO(3) at every point, compact, acting trivially on fibres by (i). The curvature F_x
is SO(3)-invariant in Λ²T*_x ⊗ 𝔤, and (Λ²T*_x)^{SO(3)} = 0, since Λ² = 3 ⊕ 3 has no invariant (K4). So F ≡ 0. On a
simply connected FRW spacetime a flat connection is trivial.

**Theorem D.** Assume class B with g ↦ A_g differentiable at η, or (R).
- In class B, A_η = 0 by Theorem A, or directly by Poincaré invariance. Write A_{η+εh} = εA⁽¹⁾(h) + O(ε²).
- Naturality under the flow of εξ gives A⁽¹⁾(h + L_ξη) = A⁽¹⁾(h) + L_ξA_η = A⁽¹⁾(h): invariance under linearised
  diffeomorphisms.
- A⁽¹⁾ is a linear, translation- and Lorentz-equivariant local operator, hence a differential operator (Peetre). In
  Fourier space A⁽¹⁾ = Σ Xᵢ αᵢ(k,h), with αᵢ linear in h, polynomial in k and covariant.
- By the first fundamental theorem of invariant theory for SO(1,n−1) (Weyl, *The Classical Groups*), the covariants are
  built from η, ε, k and h.
  - The parity-even ones are c₁ k_a tr h + c₂ k_a(khk) + c₃(hk)_a, with cⱼ polynomial in k².
  - Parity-odd terms vanish for n ≥ 4: ε with the free index needs n−1 ≥ 3 further antisymmetric vectors, and only k
    and hk are available.
  - For n = 3 the one term ε_abc k^b (hk)^c changes under h → h + k⊙ξ by k²ε_abc k^b ξ^c ≠ 0, so its coefficient
    vanishes (K5d).
- Invariance under h → h + k⊙ξ for all ξ forces c₃ = 0 and c₁ = −k²c₂ (K5b). So α = c₂(k²) k_a(khk − k² tr h), a
  multiple of k_a: i k_a times the linearised scalar curvature, up to normalisation. Then F⁽¹⁾ = k ∧ α = 0.
- Under (R) without class B: the zeroth order is trivial (Theorem A). At first order the equivariant structure is a
  Lie-algebra 1-cocycle of the semisimple so(1,n−1), with values in the finite-dimensional module V_r* ⊗ 𝔤 (𝔤 acts
  trivially, since ρ₀ = 1). By Whitehead's first lemma it is a coboundary, so a first-order gauge transformation brings
  the rule into class B to first order, and the argument applies.

**Proposition E.** P₊ is a homomorphism (K2a). The self-dual part of the curvature of ω_LC is P₊ applied to the
curvature operator, which for constant curvature is a nonzero multiple of 1 on Λ². So F₊ is a nonzero multiple of P₊,
self-dual (K2c checks that P₊ is a rank-3 self-dual projector). The identification with the BPST instanton is standard.
K5c gives a plane wave whose linearised curvature has a nonzero self-dual part.

## 4. Scope

- **Composites exist.** On generic backgrounds there are metric-natural compact connections of every dimension:
  A = Σᵢ Xᵢ dIᵢ for curvature invariants Iᵢ, with F = Σᵢ<ⱼ [Xᵢ,Xⱼ] dIᵢ∧dIⱼ ≠ 0, quadratic in curvature.
  - So dimension is not the obstruction: Gate 538's "excluded" corollaries are false as existence claims.
  - What is obstructed is a compact connection that is nontrivial on the symmetric vacua, or that has a linear field
    strength around Minkowski.
- **Around FRW the linear statement does not hold.** The class-B composite X₁dR + X₂d(R_abR^ab) has
  F⁽¹⁾ = [X₁,X₂] dt∧(R̄′ dδI₂ − Ī₂′ dδR) ≠ 0. That field strength is of gradient type, has no transverse modes, and is
  suppressed by the expansion rate. So Corollary F rests on the Minkowski premise.
- **Noncompact algebras are not obstructed.** The spin connection (so(1,3)) is metric-natural, with the linearised
  Riemann tensor as its linear curvature. Gate 538's "Levi-Civita saturates" intuition belongs to the noncompact case.
- **Outside the scope:**
  - nonlocal or background-dependent rules (*24 Oct: around Minkowski the non-local case is settled at linear order
    by `../door_h3_nonlocal_2026-10/NOTE.md`, Proposition 1: at most two Lie-algebra directions, none static*);
  - observer or aether fields (with an observer u, the so(3)-plus-∇u object of the so(4) report exists);
  - boundary data, preferred foliations, or matter fields;
  - non-regular rules for C and D. *3 Nov: H4 is graded CLOSED (data), given 𝒦 (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`).*

  These are extensions of the ontology, as in Gate 603.
- **Kaluza–Klein.** M⁴×S¹ is flat, so any connection natural in the five-dimensional metric g₅ alone is flat there and
  has no linear field strength (A, D). The KK field A = g₅(∂_y,·)/g₅(∂_y,∂_y) uses the Killing field: it is natural in
  (g₅, ∂_y), not in g₅. The extra structure, not the dimension, is what lets KK supply gauge fields.
- **Regularity.**
  - C and the general form of D use (R); class-B D uses differentiability at η.
  - A (with G having finitely many components) and B use neither.
- **Relation to the reach analysis.** The monolith's reach analysis (order-3 vanishing, order-4 reach) concerns natural
  tensors valued in the fibre's frame algebra so(6,4), on which Lorentz acts nontrivially. The theorems here concern a
  separate internal bundle, on which it does not. The two are different objects and do not conflict.

## 5. What this replaces in the record

- **Gate 538 / overview Theorem 4.2.** Replaced by Lemma 1 with Theorems A–D. The four proof problems the audit listed
  do not arise:
  - no N3 is assumed;
  - no function counting is done;
  - stabilisers are handled through homomorphisms;
  - Levi-Civita's role is the noncompact exception.

  Gate 538's K3 and the overview's thm:naturality also say that KK gauge fields are "natural in the total metric".
  That is wrong (§4): they are natural in the total metric together with the Killing field.
- **Theorem 4.1's "naturality" and "isometry/frame-bundle" routes.** Become Corollary F, for every compact factor, not
  only the full 21, under the stated regularity and premise.
- **The so(4) report.** Its key step (no real homomorphism so(1,3) → so(4)) is Lemma 1 for 𝔤 = so(4).
- **The flat-germ observer argument of Gate 603.** It is the K3a ingredient (no invariant covector).
- **The restatement's Corollary cor:separate.** It rests on the zero Lorentz centraliser in so(6,4) plus physical no-go
  theorems. Corollary F supplies an independent geometric reason why no compact connection comes from the metric.
- The overview and the gate are hash-pinned. The replacement is recorded through START_HERE's trust rules.

## 6. Literature

- **Lemma 1** is standard Lie theory: a noncompact simple Lie algebra has no nonzero real homomorphism into a compact
  one. This is the same fact as "no finite-dimensional unitary representations of the Lorentz group".
- **Wang's theorem.** H.-C. Wang, *On invariant connections over a principal fibre bundle*, Nagoya Math. J. 13 (1958)
  1–19.
- **Peetre's theorem** (local operators are differential operators) and the **first fundamental theorem** (H. Weyl,
  *The Classical Groups*).
- **The BPST instanton** as the self-dual spin connection of S⁴: Eguchi–Gilkey–Hanson, *Gravitation, gauge theories
  and differential geometry*, Phys. Rep. 66 (1980) 213.
- **Graviweak constructions** (Plebański; Nesti–Percacci; Smolin; Lisi–Smolin–Speziale) use the self-dual split in
  Euclidean signature or with complex fields. Proposition E is the reason.
- **Natural and gauge-natural bundles:** Epstein (1975), Stredder (1975), Kolář–Michor–Slovák (1993), Eck (1981),
  Fatibene–Francaviglia (2003).
- **Novelty.** No source was located for the assembled statement. The ingredients are standard and Theorem D's
  computation is elementary. Treat it as a careful statement of folklore, not a discovery.

## 7. Checks (`lorentzian_naturality_checks.py`)

| check | content |
|---|---|
| K1a | invariant forms on so(1,n−1): dimensions 1, 2, 1, 1 for n = 3–6 [exact] |
| K1b | every nonzero invariant form on so(1,n−1) is indefinite [exact; inertia numerical] |
| K1c | control: so(n) has a nondegenerate definite invariant form [exact; inertia numerical] |
| K2a | P₊: so(4) → su(2)₊ is a Lie homomorphism with 3-dimensional image [exact] |
| K2b | ∗∗ = +1 Euclidean, −1 Lorentzian, on two-forms [exact] |
| K2c | consistency: P₊ is a rank-3 self-dual projector on Λ² (the curvature of a constant-curvature space is a multiple of 1 on Λ²) [exact] |
| K3a | SO₀(1,n−1) fixes no nonzero vector or covector, n = 3–6 [exact] |
| K3b | SO₀(1,n−1) fixes no nonzero two-form, n = 3–6 [exact] |
| K4 | FRW: SO(3) fixes exactly dt among covectors and no nonzero two-form [exact] |
| K5a | equivariant linear maps (h, k^d) → covector for n = 4: dimensions 0, 2, 0, 3 for d = 0–3; upper bound by rank mod p, lower bound by the exact ansatz tensors [exact] |
| K5b | n = 4: diffeomorphism invariance forces α ∝ k_a(khk − k² tr h); the linear field strength vanishes [exact] |
| K5c | control: in Euclidean signature the self-dual linearised curvature is nonzero for a sample wave [exact] |
| K5d | n = 3: the parity-odd covariant ε_abc k^b(hk)^c is not invariant, and with it the same conclusion holds [exact] |
