# A Spin(7,7) gauge theory with a soldered Lorentzian 4-plane: action class, expected spectrum, questions

*Note for a specialist in graviGUTs or metric-affine gravity. L. McCurrach's programme, prepared 5 November 2026,
corrected 6 November after an independent referee read (working/referee_p0_w2.txt). It is a request for judgement, not
a result; the computations behind the numbers are in the accompanying folder. Published copy (private until shared):
https://claude.ai/artifact/SrCKXJVAeqkRRr74Zvpv7y*

## 1. Why Spin(7,7)

In four dimensions the metrics at a point form a ten-dimensional space V. Its DeWitt metric at λ = −½ has signature
(6,4), with six positive and four negative directions. Along a section of the bundle of metrics the tangent space is
TX ⊕ V, of signature (1,3) + (6,4) = (7,7), so its frame group is SO(7,7). We consider gauging Spin(7,7) with an
independent connection and a soldering form e^A_μ whose image is a Lorentzian 4-plane. This is a gravi-GUT in the sense
of Percacci and of Nesti and Percacci (their groups are SO(3,11) and SO(1,13)). SO(7,7) appears in Krasnov
(arXiv:1803.06160), with global symmetry only, and in Maiezza and Nesti (arXiv:2111.11076), who obtain parity from it
and call noncompactness "potentially a serious problem". Nesti and Percacci set it aside in one sentence because of
Yang–Mills ghosts.

## 2. Kinematics (checked; details in the folder)

- The identity component of the stabiliser of a Lorentzian 4-plane is (Spin(1,3) × Spin(6,4))/Z₂, with Lie algebra of
  dimension 6 + 45 = 51 inside the 91 of so(7,7); the full stabiliser has four components. The compact reduction of the
  identity component is (Spin(1,3) × G_PS)/Z₂, with G_PS = (SU(4) × SU(2)_L × SU(2)_R)/Z₂, which is the structure group
  of the fermions in our construction.
- On every Spin(7,7) tensor or spinor field, (−1)^{2s} equals the central element c = exp(3πi(B−L)): the selection
  rule that ties spin to B − L, which we otherwise declare, holds automatically (statistics still comes from the
  spin–statistics theorem).
- The Majorana–Weyl 64 is exactly one family, (4,2,1) ⊕ (4̄,1,2), with uniform Lorentz chirality and no mirror.
- The frame part of spacetime parity, P on the 4-plane together with its action on V, lies in the identity component of
  Spin(7,7) and in a non-identity component of the plane's stabiliser. Its lift is the product of six negative-norm
  gamma matrices. Exact parity therefore reduces to the absence of parity-odd terms: θ-, Holst- and Nieh–Yan-type terms,
  and Φ-dependent terms with an odd number of plane or V₋ volume forms (for example an so(4) θ term with θ_L ≠ θ_R).

## 3. The action class (stated before computing)

Fields:
- the connection ω^{AB}_μ (91 components);
- the soldering form e^A_μ, with vacuum e^a_μ = δ^a_μ and e^Î_μ = 0;
- a symmetric traceless tensor Φ^A_B, constrained to the orbit of Φ₀ = diag(a·1₄, b·1₆, c·1₄), a non-linear σ-model on
  SO(7,7)/(SO(1,3) × SO(6) × SO(4)). Φ₀ is a Lorentz scalar: its plane block a·1₄ commutes with SO(1,3), so no timelike
  vector is introduced;
- the Majorana–Weyl spinor ψ (64).

Terms:
- **(T1) gauge kinetic term with a field-dependent metric:** −¼ K_Φ(F, ⋆F), with
  K_Φ(X,X) = α tr(XX) + β tr(XΦXΦ) + γ tr(XΦ²X) + δ tr(XΦX), all invariant (δ is allowed because −Φ₀ is not on the
  orbit of Φ₀). Relative to tr(XX) the so(6) directions get κ₆ = α + (β+γ)b² + δb, the so(4) directions
  κ₄ = α + (β+γ)c² + δc, and the 24 boosts κ_b = α + βbc + γ(b²+c²)/2 + δ(b+c)/2. Since tr(XX) is negative on compact
  and positive on boost generators, health needs K(X,X) of one sign on all 45: κ₆, κ₄ and −κ_b of one sign. We fix the
  overall sign of T1 so that the compact blocks are healthy for κ > 0; the boosts then need κ_b < 0. With
  γ = δ = 0 this is bc < 0 and −min(b², c²) < α/β < |bc|. Equal couplings g₄ = g_L = g_R need κ₆ = κ₄, that is
  (b − c)[(β+γ)(b+c) + δ] = 0: a relation among coefficients that no symmetry of the class protects (γ = −β gives it for
  any b, c; δ ≠ 0 breaks it at b² = c²). Example checked: a = −½, b = 1, c = −1, α = 0.3, β = 1, γ = δ = 0
  (κ₆ = κ₄ = 1.3, κ_b = −0.7; the plane–V₊ block gets −0.2, so it is not degenerate).
- **(T2) torsion-squared terms built with e:** with the soldering vacuum these give masses to the 40 mixed (plane–V)
  generators (Percacci, arXiv:2003.09486).
- **(T3) an Einstein–Hilbert-like term:** M² e∧e∧F, projected on the plane, plus curvature-squared terms for the Lorentz
  part.
- **(T4) the fermion kinetic term** ψᵀ C₋ J Γ^a Γ₍₄₎ e^μ_a D_μ ψ. Here C₋ is the product of the seven negative-norm
  gammas, J = Γ₀Γ₁Γ₂Γ₃ and Γ₍₄₎ is the V₋ volume element. The invariant term ψᵀC±Γ^a∂ψ vanishes identically, and
  without Γ₍₄₎ the canonical form has signature (32,32). With Γ₍₄₎ it is definite, parity-even, and reduces to our
  fermion action.
- **(T5) the σ-model term for Φ.** The boosts get masses g_b f_Φ, with g_b² = 1/|κ_b| independent of the Pati–Salam
  coupling. The 40 mixed generators are broken by both e and Φ, so 40 of the 80 would-be Goldstones are eaten and 40
  misalignment modes (the relative orientation of the image of e and Φ's a-eigenspace) stay physical, unless the class
  imposes image(e) = a-eigenspace of Φ.

## 4. Expected spectrum around flat soldering, Φ = Φ₀, ω = 0

| sector | count | expectation | status |
|---|---|---|---|
| graviton (from e^a_μ) | 2 dof | massless, healthy if T3 has the right sign | standard |
| SU(4) × SU(2)_L × SU(2)_R vectors | 21 | massless; healthy for κ₆, κ₄ > 0 | shown at quadratic level |
| so(6,4) boosts, (6,2,2), B−L = ±2/3 | 24 | massive, g_b f_Φ; healthy for κ_b < 0 | shown at quadratic level |
| mixed plane–V connection | 40 (×4 Lorentz index) | Planck-mass spin-2/1/0 pieces from T2 | **open**: their YM-type kinetic form has both signs, like any Lorentz-vector-valued field |
| Lorentz connection so(1,3) | 6 (×4) | torsionful Poincaré-gauge sector | **open**: Sezgin–van Nieuwenhuizen-type conditions needed |
| Φ fluctuations | 0 or 40 | none if image(e) is tied to Φ's a-eigenspace; otherwise 40 misalignment modes, ten Lorentz vectors in the 6 + 4 of SO(6) × SO(4); a linear Φ would carry 49 negative-norm components | **open** if untied |
| fermions | 64 real per family | one family, healthy with T4 | shown |

## 5. Scales (computed)

- **Unification of the Workstream 1 content.** With exact left–right parity, one-step breaking at m_R = 4.5×10¹³ GeV,
  and scalars (10,1,3) + (10,3,1) + (1,2,2), g₄ = g_L = g_R at M_U = 9.5×10¹⁴ GeV at one loop and 8.6×10¹⁴ GeV at two
  loops. At M̄_Pl the couplings are far apart (1/α₄ ≈ 47, 1/α_L ≈ 37). So SO(6,4) → PS would have to happen at
  f_Φ ~ M_U/g ~ 1.5×10¹⁵ GeV for a boost coupling equal to the Pati–Salam one, three orders of magnitude below a
  Planckian soldering scale.
- **Cutoff.** For any boost coupling the cutoff stays at or below about 4πM_U/g_U ≈ 2×10¹⁶ GeV: a weaker boost coupling
  induces the operator (κ_b − κ₆) tr([π, F]²) at a lower scale. Naive dimensional analysis with 24 Goldstones,
  4πf_Φ/√24 ≈ 4×10¹⁵ GeV, puts it lower still. Only if the mixed-block couplings are hierarchically small (coefficients
  spread by about 10⁵–10⁶) can the soldering scale come within a factor of a few of that cutoff.
- **Newton's constant.** G and g come from different terms (T3 and T1), so the action does not tie them. With a
  MacDowell–Mansouri form instead, g² ~ GΛ ~ 10⁻¹²⁰, which is excluded.

## 6. Questions

1. **Lorentz and mixed sectors.** Is there an action in this class (T1–T5, any coefficients) whose linearised
   spectrum around flat soldering has no ghosts or tachyons in the Lorentz and mixed (40-generator) sectors? Is a
   ghost-free analysis of the mixed sector of a graviGUT known, in particular when half of the internal directions are
   timelike, as in (6,4)?
2. **Between f_Φ and the soldering scale.** Can the 24 non-compact so(6,4) directions be kept healthy between
   f_Φ ~ 10¹⁵ GeV and a soldering scale ~10¹⁸ GeV? Is there a UV completion of a Stelle–West-type, field-dependent
   kinetic metric with a healthy unbroken phase, or must the internal breaking coincide with soldering (in which case
   the measured couplings do not unify there)? (Our estimate assumes that the 40 mixed generators have couplings of
   order one; a strong hierarchy among the block coefficients would change it.)
3. **Equal couplings.** Equal couplings g₄ = g_L = g_R need κ₆ = κ₄, a relation that no symmetry of the class protects.
   Is there a dynamical or UV reason, in this kind of theory, for the compact blocks of a field-dependent kinetic metric
   to come out equal, or must the relation be imposed?
4. **The mixed generators.** Do torsion-squared terms with the soldering vacuum give all 40 mixed generators positive
   mass squared for both signatures of the internal block (plane–V₊ and plane–V₋), or can the indefinite internal
   metric make some of them tachyonic? If the image of e is not tied to Φ's plane, are the 40 misalignment modes
   healthy?
5. **Parity-odd terms.** Is any principle available that forbids the Spin(7,7) θ-, Holst- and Nieh–Yan-type terms
   here, and the Φ-dependent parity-odd terms, or must they be set to zero by hand, as exact parity requires?

## 7. Update, 6 November: our own answers

At the author's request we carried the analysis further ourselves (protocol `working/W3_PROTOCOL.txt`, refereed with
separate code in `working/referee_w3.txt`). The majorant here is a positive 6-plane on the complement of the soldered
plane, so there are no misalignment modes. What we found, question by question:

1. **Lorentz and mixed sectors.** Without Yang–Mills terms for them, both connections are auxiliary.
   - The Lorentz connection solves to Levi-Civita, and the graviton's form is that of GR.
   - The Palatini term built from the full curvature fixes the mixed connection algebraically. Its form has full rank
     except on a line and a plane of coefficients.
   - The result is GR plus contact terms.
   - With Yang–Mills terms, ghosts and tachyons appear at 0.38–0.75 M/√|κ|. A propagating mixed connection is unhealthy
     in every internal direction, because its Lorentzian index gives the time component the opposite kinetic sign.
2. **Between f_Φ and the soldering scale.** We found no healthy linear completion. Breaking everything near the Planck
   mass avoids the gap: the measured couplings then need block coefficients in the ratio 1.18–1.31, accommodated
   rather than predicted.
3. **Equal couplings.** They are not protected. The involutive majorant gives them at the boost mass,
   8.6 × 10¹⁴ GeV, and its σ-model then becomes strongly coupled near 3 × 10¹⁶ GeV.
4. **The mixed generators.** At leading order they are auxiliary and do not propagate.
5. **Parity-odd terms.** We found no principle that forbids them beyond exact parity itself (no term with an odd
   number of plane and V₋ volume forms).
   - That condition does a second job: every parity-even coupling of the boosts to the Majorana–Weyl fermions vanishes.
   - The (6,2,2) vectors then mediate no proton decay at tree level, unlike the X bosons of a compact SO(10).

A specialist's view would still help on two points: a completion of the majorant σ-model, and healthy
curvature-squared terms for the gravitational blocks. Related work we found: A. Randono and D. Wise, talk "Non-Compact
GUTs", Perimeter Institute, June 2025 (abstract only).

## 8. Update 2, 6 November: naturality

We then asked whether the theory's own quantum corrections undo these choices (protocol `working/W4_PROTOCOL.txt`,
refereed with separate code in `working/referee_w4.txt`).

1. **Curvature-squared terms (questions 1 and 4).**
   - At one loop only the fermions regenerate kinetic terms for the gravitational connection, and only for three kinds
     of mode: the axial torsion vector, one scalar per V₊ direction, and six tensor components per V₋ direction.
   - Combined with the Einstein–Cartan terms, these modes are tachyons (one triplet is healthy), at the reduced Planck
     mass and above.
   - One comes inside the effective theory only if a coefficient cancels the Palatini term to within 3–4.5 % at
     central parameters. With pessimistic allowances for higher loops, the V₊ scalar reaches the edge once the
     majorant scale exceeds about 1.4 M̄_Pl.
   - So the auxiliary connection is radiatively stable, but with little margin.
2. **Parity-odd terms (question 5).**
   - In the identity component of Spin(7,7), only P-type parity can undo a spatial reflection. A term is therefore
     parity-odd exactly when it needs a spatial orientation, and invariance under spatial reflections forbids them all.
     This is Maiezza and Nesti's result (Eur. Phys. J. C 82 (2022) 491).
   - If the gauge group is declared to be the disconnected Spin(7,7), D-parity is also a gauge element, and
     g_L = g_R follows from gauge invariance.
3. **Equal couplings (question 3), corrected.**
   - The boosts, healed by the majorant, screen the gauge couplings instead of anti-screening them as compact SO(10)'s
     X bosons do: the vertex with two boosts flips sign, and their spin coupling cancels.
   - So the couplings separate quickly above the boost mass. Imposing the relation at the σ-model cutoff then has no
     self-consistent solution, and equal couplings hold only as a matching condition at the boost mass.
   - Tree-level unitarity fails at √(2π) f ≈ 2.5 f for the longitudinal boosts, and at about 1.4 f once the
     transverse modes are included: the majorant gives the boosts an anomalous moment. That is far below 4πf, so the
     gap below the Planck mass is several hundred.

Two points are now open for a specialist. One is the completion of the majorant σ-model. The other is the Planck-scale
torsion tachyons: do they signal an instability of the full theory, or are they an artefact of truncating the
effective theory?
