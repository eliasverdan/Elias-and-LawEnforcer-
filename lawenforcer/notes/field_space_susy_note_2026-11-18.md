# Scoping FSS: supersymmetry on the field space as a source of the spinors (18 Nov 2026)

Author, 18 Nov: "where can we go with these results? we are still looking for the fermion spinors and gauge
fields", then "Yes, scope it" (it = supersymmetry on the field space itself as the mechanism that turns the quadratic
form of the bosonic field space into a Clifford algebra acting on states).

**REFEREED 18 Nov (`working/REFEREE_FSS.txt`, MAJOR REVISION). `DISPOSITIONS_FSS.txt` takes precedence. The headline
below, "CLOSED for four independent reasons", is WITHDRAWN: the spacetime-partner form is closed (proved), the
wave-functional form is closed under a premise, and a third form, worldline fermions valued in the bundle of metric
variations, is NOT SCREENED. The body is as refereed and not corrected.** Originally: scoping, unrefereed. One small computation (`working/fss_check.py`, output
`fss_check_output.txt`). Tags: [C] computed here; [H] hand argument; [R] the record; [L] literature from memory, not
re-read; [I] my inference. My hand arguments were corrected by referees many times this week. Internal note; a
characterisation under premises, not a claim about nature.

## 0. Result (my prediction before refereeing: CLOSED, for four independent reasons)

The mechanism is real: in supersymmetric mechanics on a target (M, G) the partners of the coordinates obey the Clifford
algebra of G and the states are spinors of the target [L]. Applied to the field space of gravity it does not give the
premise (A2) of S8, a matter field with an index in the half-spin 16 of (V, G₋½):

1. **In the canonical theory the target is the wrong space** [C]. Only the spatial metric has momenta. Its
   supermetric has signature (5,1) at each point, for the Wheeler–DeWitt value λ = −1 and for the restriction of G₋½
   alike. The Clifford algebra is Cl(5,1), with half-spin modules of dimension 4 and compact group Spin(5). The
   lapse and the shifts, which supply three of the four negative directions and the second SU(2), are multipliers.
2. **In a covariant theory the Clifford algebra of (V, G) cannot be a canonical anticommutator** [C]. There is no
   Lorentz-invariant first-order kinetic term for an anticommuting symmetric tensor, single or in a pair: the space
   of invariant forms k ⊗ ψ ⊗ ψ′ on V₁ ⊗ Sym² ⊗ Sym² is zero (five indices cannot be contracted). The invariant
   kinetic terms are of second order (seven invariant forms k ⊗ k ⊗ ψ̄ ⊗ ψ), as for Faddeev–Popov ghosts.
3. **Second-order partners give forms, not spinors** [H]. A pair (ψ, ψ̄) with second-order kinetics has the algebra of
   V ⊕ V*, neutral of signature (10,10). Its module is the exterior algebra of V, of dimension 1024 = 32 × 32: the
   spinor times its dual. It contains no summand of dimension 16 and is not chiral. This is the structure of
   topological gravity [L], where the partner of the metric is a ghost.
4. **Where a spinor of the field space does arise, it is an index of the wave functional** [H, I]. In supersymmetric
   mechanics the wave function on the target is spinor valued. For a field theory that is the wave functional of the
   metric, not a matter field. At one point the module is the Fock space of five fermionic oscillators, and the
   half-spin 16 is its even part, 1 + 10 + 5: states with zero, two and four quanta of the partner field. Building
   it needs a maximal isotropic subspace of V ⊗ C, a pure spinor, which is the record's declared vacuum datum
   (Scoping EMJ: it "needs a Lorentzian geometric fibre" and "fixes a spatial axis") [R].

Also: an anticommuting symmetric tensor that is neutral under the gauge group has odd fermion number and even
central charge, which strict K2 forbids [R, I]; and under the Lorentz algebra the 16 is (3/2,½) ⊕ (½,3/2), not sixteen
fields of spin ½ (computed 18 Nov, `../referee_suggestions_2026-11-18/`).

So the one mechanism not screened by name lands on rows the record has: the twist (integer spin with Fermi
statistics), the ghost reading, and the vacuum datum.

## 1. What was already in the record [R]

- "The literature's spinor-valued WDW (supersymmetric quantum cosmology) needs gravitini, which strict K2" excludes
  (`../superspace_scoping_2026-10-27/NOTE.md` l.320). That is the supergravity version. The sigma-model version, with
  partners of the metric components themselves, is not there. Searched: topological gravity, target-space spinor,
  Grassmann partner, fermionic oscillator, worldline supersymmetry.
- The frame-associated twists: only the trivial one gives sixteen fields of spin ½ (S8 Prop. 8.4 and the text after).
- The BRST reading of the Clifford module: negative (`../referee_suggestions_2026-11-18/DISPOSITIONS_RS.txt`).

## 2. The computations [C]

- Invariant trilinear forms on V₁ ⊗ Sym²V₁ ⊗ Sym²V₁ under so(1,3): **0**. Controls: V₁³ gives 0, V₁⁴ gives 4 (three
  metric pairings and the volume form), Sym² ⊗ Sym² gives 2.
- Invariant forms on V₁ ⊗ V₁ ⊗ Sym² ⊗ Sym²: 7.
- DeWitt form on Sym²(R³): (5,1) for λ = −1 and for λ = −½; (6,0) for λ > −⅓.
- G₋½ on the ten, split by an observer: spatial block (5,1), shift block (0,3), lapse block (1,0), with the lapse
  mixing with the spatial trace. Total (6,4).

## 3. What the mechanism does give [L, I]

- A known, consistent structure: hidden supersymmetry of minisuperspace quantum cosmology, with the DeWitt metric as
  target and states that are forms or spinors on minisuperspace (Graham 1991; from memory). No gravitini are needed
  there. It concerns the wave function of the universe.
- The oscillator form of the 16 (Mohapatra and Sakita 1980; Wilczek and Zee 1982; from memory): the 16 as the even
  Fock states of five fermionic oscillators. With V ⊗ C = W ⊕ W̄ this is S8's module. It is a restatement of (A2) once
  a pure spinor is chosen, not a mechanism.

## 4. Ways the conclusion could fail (for the referee)

1. A first-order kinetic term that uses an observer u, ψ G (u·∂) ψ, exists and gives the anticommutator G. It breaks
   Lorentz invariance: the aether row (door H0b, CLOSED on data). Is that the whole story, or does a
   reparametrisation-invariant (worldline in field space) formulation give Cl(6,4) without a preferred u?
2. A partner with a spinor index, ψ_{μν α}, has a first-order Dirac term. Its internal index is the vector 10 of
   so(6,4), not the 16, and four directions have negative norm. Not examined.
3. The BV antifield of h is an anticommuting symmetric tensor density with an odd symplectic pairing. That is not a
   Clifford algebra, but is there a canonical way to pass from one to the other?
4. Reason 1 uses the canonical formalism. Is there a covariant canonical formalism (De Donder–Weyl, or light-front)
   whose target is the full ten?
5. Reason 4: is "an index of the wave functional" really different from "a matter field index", or does third
   quantisation (a field on superspace) turn one into the other, and does anything in the literature do so?

## 5. Limits

- Reasons 3 and 4 are by hand. Every literature item is from memory.
- The count in reason 2 is for so(1,3) with the volume form allowed; it is zero either way.
- Nothing here bears on the gauge fields.
