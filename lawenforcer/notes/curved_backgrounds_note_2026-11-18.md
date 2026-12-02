# Scoping CB: Theorem B of S8 beyond a flat point (18 Nov 2026)

Author, 18 Nov, on the external referee's suggestion 5 ("extend Theorem B to curved backgrounds: does the
Feynman-structure uniqueness survive on Einstein spaces?"): "Yes, start it".

**REFEREED 18 Nov (`working/REFEREE_CB.txt`, MAJOR REVISION). `DISPOSITIONS_CB.txt` takes precedence: claim 2 below is
FALSE as stated (a background conformal to Einstein is a counterexample) and true with the homogeneity premise; the
body is as refereed and not corrected.** Originally: scoping, exploratory, not registered, unrefereed. Nothing computed yet; every step below is a hand argument
[H] or a quotation of the record [R] or literature from memory [L].** My hand arguments in this line were corrected
by referees many times this week; this note is written to be attacked. Only the free theory on a fixed background is
treated. The nonlinear and one-loop parts of the suggestion lie on the λ line the author closed on 16 Oct and are not
touched.

## 0. Claim

Theorem B survives on a curved background in three parts.
1. **The selection is pointwise and needs no flatness.** For operators built from the metric alone, the principal
   symbols at each point are Lorentz covariant, and Theorem B applies to them unchanged: the module is Sym²V₁, the
   form is c·G₋½ under the identification, and the gauge transformation has principal symbol ξ ↦ k⊙ξ.
2. **Existence then constrains the background.** A second-order operator with those symbols that is exactly gauge
   invariant exists if and only if the background is Einstein, R_{μν} = κ g_{μν} with κ constant. It is then the
   linearised Einstein operator with Λ = (n−2)κ/2, up to the field redefinition E_β and, where the Weyl tensor
   vanishes, nothing more.
3. **The Feynman gauge keeps the form.** On an Einstein background, in the de Donder gauge, the whole operator is
   G₋½(h, (Δ_L − 2κ)h), not only its symbol [R: gauge-metric paper, Remark "Beyond the principal symbol" (a),
   refereed].

A fourth observation: the rivals' free theories (Maxwell, two-form, scalars) exist on every background. So among the
six modules the space of metrics is the only one whose free theory requires the background to solve an equation, and
the equation is its own.

## 1. Setting

- (X, g) a Lorentzian n-manifold, n ≥ 4 for the uniqueness statements. 𝒯 a bundle associated to the orthonormal frame
  bundle with fibre a Lorentz module T, and B the induced fibre form, parallel for the Levi-Civita connection.
- A **natural gauge theory on 𝒯** [my definition, to be tested]: a second-order linear operator K on sections of 𝒯,
  symmetric for B, and a first-order linear operator D from sections of a bundle 𝒢 of gauge parameters, both built
  from g, its curvature and covariant derivatives by a universal formula (natural operators), with K ∘ D = 0, and such
  that for generic k the kernel of the principal symbol σ₂(K)(k) is the image of σ₁(D)(k).
- A **Feynman gauge with kinetic form B**: a natural operator F, symmetric for B, with σ₂(K + F)(k) = ⟨k,k⟩B and
  rank σ₂(F)(k) = dim im σ₁(D)(k) for generic k.
- Homogeneity [premise]: K has weight two and D weight one under constant rescalings of g, except that K may contain
  constant-coefficient terms of order zero (mass-like terms).

## 2. Part 1: the symbols [H]

At a point x choose an orthonormal frame. Naturality makes σ₂(K)(k), σ₂(F)(k) and σ₁(D)(k) equivariant under the
Lorentz group at x, polynomial and homogeneous in k. The algebra of S8 §4.4 (before Definition 4.10) uses only these
symbols: K + F = ⟨k,k⟩B with F symmetric and of the rank of the gauge directions gives Π = B⁻¹σ₂(F), a Feynman
structure in the sense of Definition 4.10. If it is irreducible, Theorem 4.15 gives T ≅ Sym²V₁, Π = EΠ_dD E⁻¹,
P_k = E(k⊙V₁), B∘E = c·G₋½. The isomorphism E is E_β up to a factor, with β² fixed by B (S8 Remark A.x), so it can be
chosen constant. Nothing in this step uses flatness. The rivals are excluded at each point by the same bounds.

What it uses that the flat theorem did not state: naturality in the metric alone. An operator that depends on a
further background field need not have Lorentz-covariant symbols at a point.

## 3. Part 2: existence forces an Einstein background [H]

After Part 1, absorb E into the field: the field is a symmetric tensor h, B = c·G₋½, and σ₁(D)(k)ξ = k⊙ξ.

- **The gauge generator.** D ξ = ∇⊙ξ + Mξ with M a natural bundle map of weight one from covectors to symmetric
  tensors. Natural tensors built polynomially from the curvature have even weight ≥ 2, so M = 0 and D ξ = L_ξ g.
- **The operator.** Two natural second-order operators of weight two with the same principal symbol differ by
  terms of order zero linear in the curvature: a₁ R_{μανβ}h^{αβ}, a₂ R_{(μ}{}^α h_{ν)α}, a₃ R h_{μν},
  a₄ g_{μν}R^{αβ}h_{αβ}, a₅ R_{μν} tr h, a₆ R g_{μν} tr h (no first-order terms: they would need a coefficient of
  weight one). Mass-like terms: μ₁ h_{μν} + μ₂ g_{μν} tr h. The symbol is that of Fierz–Pauli (Part 1). Take as
  reference the linearisation K₀ of the Einstein tensor G_{μν} at g. So K = K₀ + (curvature terms) + (mass terms).
- **Covariance identity** [L, standard]. For the linearisation K₀ of a natural tensor E(g) = G(g):
  K₀(L_ξ g) = L_ξ(G(g)) for every vector field ξ.
- **Invariance.** K(L_ξ g) = L_ξ(G + μ₁g) + 2μ₂(div ξ) g + (curvature terms applied to the symmetric part s of ∇ξ).
  At a point, ξ, the antisymmetric part ω of ∇ξ and the symmetric part s can be prescribed independently.
  - The terms in ω come only from L_ξ(G + μ₁g): they are the commutator of G with ω. Vanishing for all ω forces
    G_{μν} = f g_{μν} at the point, so the background is Einstein, and f is constant by the Bianchi identity for n ≥ 3.
  - The terms in ξ undifferentiated are ξ·∇G, which then vanish.
  - The terms in s: with R_{μν} = κ g_{μν} the curvature terms reduce to multiples of s and of (tr s) g, except the
    Weyl part of a₁, which acts on the traceless part of s. So a₁ times the Weyl tensor must vanish, and two linear
    relations tie μ₁ and μ₂ to κ and the remaining aᵢ.
- **Conclusion.** K ∘ D = 0 holds if and only if the background is Einstein and K is the linearisation of
  G_{μν} + Λg_{μν} at g with Λ = (n−2)κ/2, where on an Einstein background the terms a₂…a₆ and μ₁, μ₂ are not
  independent of each other and combine into that operator; and a₁ = 0 unless the Weyl tensor vanishes, in which case
  the a₁ term is one of the others. [The exact relations are not worked out here; a referee should.]
- Literature [L, from memory, to be verified]: that a free massless spin-two field propagates consistently only on
  Einstein backgrounds is old (Aragone and Deser 1980; Deser and Nepomechie 1984 for de Sitter; Buchbinder, Gitman,
  Krykhtin and Pershin 2000). What may be added here is only the placement of that fact after a classification of
  the module.

## 4. Part 3: the Feynman gauge [R]

On an Einstein background the de Donder gauge-fixed operator is G₋½(h, (Δ_L − 2κ)h) (gauge-metric paper, refereed;
Christensen–Duff). So K + F = B(∇*∇ + 𝓔) with 𝓔 a curvature endomorphism symmetric for B, and B = c·G₋½ is the
kinetic form of the whole operator. The terms of order κ are not isotropic for G₋½ (same remark, (b)): the
characterisation is of the kinetic form, not of the mass form.

## 5. The rivals [H, L]

Maxwell, a two-form with its reducible symmetry, and scalars with or without shift symmetries have gauge-invariant
free actions on every Lorentzian background, with gauge generators d and constants. Their principal symbols are the
flat ones, so they are excluded pointwise exactly as in flat space (reducibility, or a field absent from the action),
and curvature neither removes nor rescues any of them.

## 6. What a statement in S8 could be (not applied)

> **Proposition (Theorem B on a curved background).** Let K, D, F be a natural gauge theory on 𝒯 in a Feynman gauge
> with kinetic form B, with irreducible symbol, under (A1), (A2), (A4). Then at every point the conclusions of
> Theorem 4.15 hold for the principal symbols. Moreover such a theory exists on (X, g) if and only if g is an
> Einstein metric, and it is then the linearisation of the Einstein equation with cosmological constant at g; in the
> de Donder gauge its operator is G₋½(h, (Δ_L − 2κ)h).

and a remark: the rivals exist on every background; the background of the selected theory must solve that theory's
own nonlinear equation; nothing is said about interactions or loops.

## 7. Open points for the referee

1. Is the definition of §1 the right transcription of S8's Definition 4.10 to a curved background? In particular
   "symmetric for B", the rank condition, and whether D should be allowed order higher than one.
2. The weight premise. Without it, M and first-order terms with non-polynomial or dimensionful coefficients are
   possible. Is the conclusion still true for natural operators of bounded order without homogeneity?
3. Step "ξ, ω and s can be prescribed independently at a point": true for the 1-jet, but K(L_ξg) also involves the
   2-jet and 3-jet of ξ. Those terms cancel by the symbol identity only to leading order; check the full identity.
4. The exact relations among a₂…a₆, μ₁, μ₂ on an Einstein background, and the claim about a₁ and the Weyl tensor.
5. Whether "exists if and only if Einstein" needs n ≥ 4, and what happens in n = 3.
6. Theorem A and the third form (Theorem 4.19) on a curved background: Theorem A's standing hypothesis used a flat
   neighbourhood to kill the zeroth-order term of the Lie derivative. Not examined here.
7. Parity-odd natural operators (with the volume form).
