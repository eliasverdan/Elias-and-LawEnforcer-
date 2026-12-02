# The gauge-field problem after 17 November: a screen and one positive statement

Author, 17 Nov: "lets work on the gauge-field problem then", "lets do the gauge fields first". Exploratory, record
check plus one small computation (`working/gs_protect.py`, output `gs_protect_output.txt`).
**REFEREED 18 Nov (§0–6; MAJOR for §0, §2, §3). `DISPOSITIONS_GS.txt` takes precedence over this note: the
positive statement of §2 shrinks to "at least one U(1) in K is gauged", and the §6 lemma is restated and is not
new.** §7 is later and unrefereed. Body revised 18 Nov to match the dispositions.

## 0. Result

**No new origin for the gauge fields.** The record has the origin question closed on every route it examined,
including the three items the 16 Nov re-screen listed as uncovered (checked the same day; "nothing is classed
open", `notes/gauge_origin_rescreen_2026-11-16/NOTE.md` §6). Today's results (Tests WN and RV, the vertical bundle,
the minimal-matter prototype) suggest eight further candidates. Seven reduce to routes the record has closed. The
eighth is not an origin but a conditional consistency statement: if the fermions are light because a local
symmetry forbids their masses, some subgroup of the compact group, possibly a finite one, is gauged; a gauge field
follows only if that symmetry is also assumed continuous (corrected twice by referees). It leaves the field's own degrees of freedom and coupling as inputs, where the record already has them
(SPEC K1: "an elementary compact connection on a separate bundle").

## 1. Screen of the candidates suggested by today's results

| # | Candidate | Verdict | Reason (record source) |
|---|---|---|---|
| 1 | The connection induced by the metric on the vertical bundle | CLOSED | composite, flat on the spacetimes that matter, no gauge waves (S5; BIG Thm 15.4); needs an observer (aether: Test TT scoping) |
| 2 | An independent connection on the geometric bundle, identified with the fibre | CLOSED | soldering: the gauge group acts on the metric variations (BIG Cor. 15.2; `notes/soldering_2026-10/`) |
| 3 | The same, only isomorphic to the fibre | NO CONTENT | the separated reading with a topological type, trivial on globally hyperbolic spacetimes (S8 §8.4, referee 4) |
| 4 | The polarisation (majorant) field on SO(6,4)/(SO(6)×SO(4)) with its composite connection | CLOSED | hidden local symmetry: Test HLS DEAD (needs ≥ 13 vector-like families; `../hls_test_2026-09-28/` per the memory index, path not re-checked) |
| 5 | Kinetic terms induced by the fermions for an auxiliary connection | CLOSED | same test (induced scales 10²³–10⁴¹ GeV, no SU(4) pole) |
| 6 | The de Sitter module Λ¹⊕Λ² as a Cartan connection, so(1,4) ⊂ so(6,4), the other 35 generators as gauge fields | CLOSED | parity incompatible with one family (S8 Prop. 3.5); a non-compact gauge algebra has ghosts (BIG §9.1 (b); door H8) |
| 7 | The Vilkovisky–DeWitt connection of field space pulled back to spacetime | CLOSED | a composite built from the metric (S5) |
| 8 | Chirality needs a gauge symmetry | STATEMENT, not an origin | §2 below |

## 2. The positive statement: what forces a gauge symmetry to exist [I; C for the table; revised after refereeing]

The minimal-matter prototype (`notes/minimal_matter_2026-11-17/`) characterises the fermions as chiral,
anomaly-free matter for the compact group K of the internal space. "Chiral" has content only relative to a
symmetry: with nothing gauged, the sixteen admit all 136 Majorana mass terms.

`gs_protect.py` counts the invariant mass terms on the 16 for subalgebras of so(6) ⊕ so(4):

| gauged subalgebra | mass terms allowed |
|---|---|
| nothing | 136 |
| su(2) ⊕ su(2) alone | 12 |
| su(4) alone | 4 |
| su(4) ⊕ one su(2) | 0 |
| su(3) ⊕ su(2) ⊕ su(2), with or without u(1)_{B−L} | 0 |
| Pati–Salam | 0 |
| su(3) ⊕ su(2) ⊕ u(1) with a generic mixture of T₃ and B−L | 0 |
| su(3) ⊕ su(2) ⊕ u(1)_Y with the observed hypercharge | 1 (the right-handed neutrino's) |
| the same with the flipped hypercharge (b/a = −½), or with b = 0 (pure T₃R) | 1 (referee; §4.3) |
| one generic u(1) in the torus of K (referee: t = (1,2,4,8,16)) | 0 |
| u(1)_{B−L} ⊕ u(1)_{T₃R}; su(2)_L ⊕ u(1)_{B−L} | 0 (referee) |

So:
- Neither colour alone nor the weak factors alone protect the sixteen from masses. But a small symmetry can: one
  generic U(1) in the torus of K forbids every mass term. (An earlier version said at least su(4) ⊕ su(2) or the
  left–right algebra is needed. That was false; the referee's rows above show it.)
- Among the mixtures of T₃R and B−L, three allow exactly one mass term: the Standard Model's hypercharge (the
  Majorana mass of the right-handed neutrino), its flip, and pure T₃R. The first is the record's stabiliser
  theorem (BIG Thm 6.3) seen from the other side.

The statement: *if* the fermions are light because a symmetry forbids their masses, and *if* that symmetry is
local (a global symmetry would do the same job; that exact global symmetries are absent in quantum gravity is a
conjecture, cited in the record only at abstract level, `notes/gauge_bundle_mechanisms_2026-10-14/NOTE.md` l.89),
*then* some subgroup of K is gauged. It may be finite: a discrete gauge symmetry is local and has no gauge
field. The central element ω = γ₁…γ₁₀ lies in Spin(6) × Spin(4), acts on the 16 as i, and the ℤ₄ it generates
forbids all 136 mass terms (second referee, computed; its discrete anomalies were not checked). A gauge field
follows only with a third premise, that the protecting symmetry is continuous: then at least one U(1) inside K
is gauged, with a connection of its own. Nothing larger follows from this argument. By Proposition 5.5 of S8 the
gauged group cannot be larger than K.

What this does not give: the connection's dynamics, its coupling, which subgroup of K is gauged, or where
the field comes from. Those remain declared.

## 3. Assessment

The gauge-field problem, as an origin problem, has no open route in the record and gains none today. What today's
method does produce is characterisation: Test RV for the internal space, the minimal-matter prototype for the
fermions, §2 for the existence of a gauge symmetry. The three fit together as a chain, each conditional:

  free gauge theory with chiral anomaly-free spinor matter, minimal  →  graviton, rank ten, signature (6,4)
  →  compact group Pati–Salam in its geometric global form  →  matter = the 16, uniquely below dimension 32
  →  chirality protected by a local symmetry in that group  →  a subgroup of it, possibly finite, is gauged
  (a U(1) with its gauge field only if the symmetry is continuous).

The chain selects types. It supplies no dynamics, and its links are prototypes (M1, M2) or soft (§2). The step
with the most leverage is M2, which would replace the observed family as an input of S8; it should be registered
and refereed before anything is built on it.

## 4. Added later on 17 Nov: the gluing, and a Clifford identity for the gauge directions

Author: "we tried a soldering/gluing theory before, but perhaps theres a different line of attack now?", then
"Yes, check it". Script `working/gs_clifford.py`, output `gs_clifford_output.txt`. Exploratory; refereed 18 Nov.

**4.1 The gluing is K2 and is already in the record.** The fermion-parity gluing G_F = (Spin(1,3) × G_PS)/⟨(−1,c)⟩
is SPEC's K2 and the 29 Sep topology scoping's Propositions S2–S4 (`../topology_cosmology_2026-09-29/SCOPING.md`
l.296–360; S4 there is a corollary): existence on non-spin manifolds, Hawking–Pope, no fermion-parity element in the Standard Model group,
no (4,1,2) scalar, the triplet forced, ℤ₂ strings, no low-energy prediction. Nothing in this section adds to that.
Correction to a sentence of mine: the spin connection and the gauge field always separate (the Lie algebra is a
direct sum); what does not factor on a non-spin spacetime is the fermion bundle.

**4.2 "Topological soldering" [I, standard argument, not computed]: CLOSED.** Fix the Pati–Salam bundle to the
geometric type (for instance V₄ ≅ E₋) and keep the connection independent. The instanton numbers are then fixed by
the Euler number and signature. In a theory that sums over bundles this has no content (S8 §8.4); with the sector
fixed it violates cluster decomposition. So there is nothing between an isomorphism class and soldering.

**4.3 Hypercharge and the two existence criteria [I, by hand, not scripted].** For SU(3) × SU(2)_L × U(1) with
charge a·T₃R + b·(B−L): a mass term is allowed only at b/a = ±½ (hypercharge and its flip) and at b = 0; an element
acting as −1 on all sixteen exists iff b/a = (2m+1)/(4n) or m/(2n+1), that is, iff b/a in lowest terms has a
denominator that is odd or divisible by 4. Hypercharge fails both. The criteria are
independent; the one implication is that a fermion neutral under the group excludes a fermion-parity element.

**4.4 Clifford identity [C].** With k⊙ξ = kξᵀ + ξkᵀ and γ the Clifford map of (V, G_λ):

  {γ(k⊙ξ), γ(k⊙ζ)} = 4 m(k,k) m(ξ,ζ)   for every k, if and only if λ = −½

(C1: holds to 1e-13 at λ = −½, fails at λ = −1, −0.3, 0, 1). In general
G(k⊙ξ, k⊙ζ) = 2 m(k,k) m(ξ,ζ) + (2 + 4λ) m(k,ξ) m(k,ζ). It is S8's fibre identity read in the Clifford algebra:
(P) is the null-k case, and for all k the statement is that ξ ↦ k⊙ξ is conformal from (T, m) to (V, G).
- Timelike k (C4): N_k is a copy of the tangent space with signature (1,3); its complement has signature (5,1).
- Null k (C2): the four Q_μ = γ(k⊙e_μ) anticommute and square to zero. The spinor module is the exterior algebra
  on the four diffeomorphism gauge directions times a two-dimensional space (images of p-fold products have
  dimensions 32, 30, 22, 10, 2). As an interpretation, not a computation, this resembles a ghost Fock space
  (ghosts with antighosts would need eight generators).
- (C3) The helicity weights of each half-spin module are ±2 (2 each), ±1 (4 each), 0 (4), which is
  2 × (spin 2 ⊕ spin 1) on one axis, as in the vertical-bundle note. The joint kernel of the four Q_μ is
  two-dimensional: one state of helicity ±1 in each half, with opposite signs in the two halves (which half
  carries which sign is a convention).

**Reading.** The part of the fibre spinor that the gauge directions annihilate is one helicity ±1 pair: the spinor
of the graviton's helicity plane. It is a single abelian pair with the Clifford (Fermi) grading, not the 21
Pati–Salam fields, and the Pati–Salam group does not act on it (it is not in the stabiliser of k). So this is not an
origin for the gauge fields. It does explain why the induced-connection reading of S8 §8.4 is unphysical: there the
fibre spinors are integer-spin objects with the algebra of ghosts. Against the double-copy scoping
(`../double_copy_scoping_2026-10/NOTE.md`, CLOSED): no conflict and no new mechanism; that note's closure reasons
(nothing ties the kinematic side to a colour group) apply unchanged. Whether the identity or the ghost-space reading
is in the literature was not searched.

## 5. Added 17 Nov, late: can the gauge bosons' own field space be part of the internal space? (closure check)

Author: "let's also keep looking for the gauge fields". Script `working/gs_closure.py`, output
`gs_closure_output.txt`. Exploratory, not registered; refereed 18 Nov. A first run stopped on a print-format error
before Part 2; the logic was not changed.

**The question.** S8 takes the internal space from the graviton alone, and then has 21 gauge fields that are not
part of it. The symmetric alternative: the internal space is the field space of *all* the theory's gauge bosons,
and the vector fields in it are the ones that gauge the compact group. For a gravitons, b Maxwell fields and c
scalars the signature is (6a+3b+c, 4a+b), in the normalisation where every field's physical components are
positive. Closure asks for a compact H ⊂ K with dim H = b for which the half-spin
module is chiral and anomaly-free. Not found in the record by grep (closure, bootstrap, self-consistent).

**Results.**
- **Full closure is impossible** [H, C]. b = dim K has no solution except the empty theory: p ≥ 3b gives
  dim so(p) > b for every b ≥ 1. A theory cannot gauge the whole compact group of its own field space with its own
  vector fields.
- **Pati–Salam with its 21 vector fields counted is impossible** [H]. The signature is (69 + c, 25). q is odd, so
  the half-spin module is self-dual under K, and b = 21 is odd where a complex module needs b even.
- **Abelian closures exist** [C]. *18 Nov, §6: only with embeddings in which the photons are charged. With the
  natural action no closure is chiral, for any connected group.* With H = U(1)^b embedded in the maximal torus (20 random integer embeddings
  each): the anomalies cancel for every embedding at rank ≥ 10, the range tested (they cancel for every torus embedding
  in so(n), n ≠ 2, 6; the control at rank 6 is anomalous in 18 of 20),
  and the module is chiral for some embeddings and not others (charge coincidences).
  - Smallest: two Maxwell fields and two scalars, signature (8,2), sixteen fermions; chiral in 18 of 20.
  - Smallest with a graviton: one graviton and two Maxwell fields, signature (12,6), 256 fermions; chiral in 2 of 20.
  - One U(1) on the 16 of (6,4) (the Maxwell + Kalb–Ramond reading): chiral in 7 of 20, anomaly-free in 20 of 20.
- **Non-abelian closure** needs b = dim H even, p and q even and p + q ≡ 2 mod 4; the first cases with a simple
  factor are far up (b = 8 for SU(3) needs rank ≥ 34). Not computed.

**Reading** [I]. This is a ninth candidate for §1 and it is CLOSED for the observed family. The gauge fields of
Pati–Salam cannot be fluctuations of the same field space that supplies the group and the matter. The graviton is
on one side and the gauge fields on the other. If the matter is one half-spin module of that space, the
asymmetry is forced, not a choice of S8. It agrees with the
closed unification routes (Kaluza–Klein, Spin(7,7)) and gives them one common arithmetic reason. It does not say
where the gauge fields come from.

**What it suggests for the search** [I]. If the gauge fields are not part of the field space in the regime where
the graviton is a free field, then either they are absent as fields there (and appear with interactions), or S8's
premise that the internal space belongs to an *irreducible* free theory is describing one component of the world
and the gauge fields are a second, unrelated component. The first is a concrete property to look for: gauge fields
that have no free limit of their own. Confining or topological (Chern–Simons, BF) gauge sectors have that
property; ordinary Yang–Mills does not.
**Record check of that suggestion (same evening): it reduces to closed rows.** BF, Cartan and MacDowell–Mansouri
gauge sectors are CLOSED-BY-RECORD (`../creative_round_so10_2026-10-29/NOTE.md` l.358, 608, citing GBM A4 l.59;
the single MacDowell–Mansouri coupling is 1/(GΛ)). A confining sector that induces the Pati–Salam vectors is the
re-screen's U1/U2, MODEL-BUILDING (`../gauge_origin_rescreen_2026-11-16/NOTE.md` §6). So the closure check adds a
reason, not a route.

## 6. Added 18 Nov: the closure check with the natural action (a lemma)

Author, 18 Nov: "2" (keep searching for a gauge-field origin). Script `working/gs_natural.py`, output
`gs_natural_output.txt`. Exploratory, not registered; refereed twice on 18 Nov. Tags: [H] hand, [C] computed, [R] record,
[I] inference.

**What was wrong with §5.** §5 embedded the gauge group H in the compact group of the field space by random torus
generators. That is not how H acts on a field space that contains H's own gauge bosons. There H acts by the
adjoint on the vector fields (times their four polarisations), by their representation on the scalars, and
trivially on the graviton. §5's "abelian closures exist, chiral in 18 of 20" used embeddings in which the photons
are charged.

**Lemma (natural closure) [H; restated after refereeing below the proof].** Let V be a real even-dimensional field space on which a connected compact group H
acts, and suppose the torus of H has a zero weight on V with even multiplicity at least two (one neutral pair).
Then each half-spin module of V is self-conjugate as a representation of H.

Proof. The weights of the spinor are ½ Σ ε_j μ_j over the weight pairs ±μ_j of V, and S⁺ has an even number of
minus signs. Flipping the sign on a neutral pair maps S⁺ to S⁻ and keeps the weight, so S⁺ and S⁻ have the same
weights. Flipping every sign maps w to −w and maps S⁺ to S⁺ or to S⁻. Either way the weights of S⁺ are symmetric
under w → −w, and a representation of a connected compact group with symmetric weights is self-conjugate. ∎

**Restated (referee).** ch S⁺ − ch S⁻ = ∏_j (e^{μ_j/2} − e^{−μ_j/2}), which vanishes iff some μ_j = 0. So for
dim V ≡ 2 mod 4 the module S⁺ is self-conjugate iff the torus has a zero weight on V, and for dim V ≡ 0 mod 4
always. Without connectedness: if H fixes a non-null vector of V, Clifford multiplication by it intertwines S⁺
and S⁻, so S⁺ is self-conjugate. The statement is classical (the equal-rank character formula; the case with H
trivial on a summand is the mirror-family result: Wilczek and Zee, "Families from spinors", Phys. Rev. D 25
(1982) 553–565, who say "conjugate families" and credit Gell-Mann–Ramond–Slansky as well; confirmed and read by
the second referee. Witten's "Fermion quantum numbers in Kaluza–Klein theory" (Princeton preprint 1983; Shelter
Island II, MIT Press 1985, pages not confirmed) is the Kaluza–Klein analogue through the index theorem, not this
algebraic statement).

**Sharp criterion for disconnected groups** (second referee, computed). For any h in H with lift h̃,
|tr_{S⁺}(h̃) − tr_{S⁻}(h̃)|² = det(1 − h). So for dim V ≡ 2 mod 4, S⁺ is self-conjugate if and only if every element
of H has eigenvalue +1 on V. A common fixed vector is sufficient, not necessary; for a connected group the two
agree.

**Where a neutral pair comes from.**
- Every vector field in the field space: the Cartan directions of the adjoint are neutral under the torus, four
  polarisations each.
- The graviton: ten neutral components.
- Any neutral scalar pair.

**Consequence.** For a connected group, a field space that contains its own gauge bosons, with the group acting
as it acts on those fields, never carries chiral matter for that group (matter being one half-spin module of the
space). For any group, connected or not, the same holds for a field space that contains the graviton with the
group acting trivially on it. For a disconnected group without the graviton it fails: U(1) extended by a charge
conjugation r with r² = e^{iπQ}, on a ten-dimensional space (photon, two charge-1 complex scalars, two r-odd
neutral scalars), has no eigenvalue +1 for r, and 8 of the 16 fermions have no mass term (second referee,
computed). This is independent of the signature conditions of §5 and of the number of
scalars.

Checks [C]: SU(3) with a triplet scalar (with and without neutral fields or the graviton), SU(2) × U(1) with a
doublet and with a charged singlet, and U(1)² with two photons and a charged scalar (§5's (8,2) case): the weight
multiset of S⁺ is symmetric in all nine cases. The cubic sums vanish, as they must.

**What it says about the search** [I].
- §5's closure is now closed for every connected group, abelian ones included. The by-product of the gauge-first note §6.3
  (the Standard Model's 12 vectors and 4 Higgs components pass the signature condition) is closed by the same lemma.
- For the matter to be chiral under a gauge group, the group must act with no neutral pair on the space whose
  spinors the matter is. On S8's internal space that means acting on the metric variations themselves. That is the
  soldering row (§1 row 2, CLOSED). The record has this dichotomy in another form: a gauge action on the spinor
  module compatible with the Clifford structure "is induced from spin(6,4) and therefore acts on V itself"
  (doors H4/H7 l.452, citing the 22 Sep curvature-splitting results).
- So the two things S8 has, the chirality of the 16 and a gauge group that leaves the graviton alone, cannot both
  come from one field space, if the matter is one half-spin module of that space. Under that premise and the
  record's soldering closure the separated reading is forced, and with it the identification of the gauge group's
  bundle with the fibre is a declaration. This is a reason for the current state, not a route out of it.

**Candidates thought of today and checked against the record** [R].
| candidate | status |
|---|---|
| non-metricity of an independent affine connection as a one-form in the internal space | in the record as metric-affine: Kaluza–Klein isometries "form gl(4), which gives metric-affine gravity, not Pati–Salam" (dynamics options l.139); a one-form in V is not a connection for so(V) |
| gauging the O(6,4) symmetry of the Feynman-gauge free action | soldering: the group would act on the metric variations (BIG Cor. 15.2); that the interactions break the symmetry is my statement, not the corollary's |
| several gravitons rotated by the gauge group | charged spin two (design critique 14 Sep; door H7; Test FPS) |
| the maximal compact subgroup needs a choice, and the choice field carries the connection | Test HLS, DEAD; the choice is an observer (Test TT) |

None is open.

**Limits (revised).**
- The lemma assumes the natural action; a group acting on the vector fields' polarisation index as well is not
  covered.
- Self-conjugate does not always mean a mass term exists. With exactly one neutral pair there are self-conjugate
  modules with no mass term (referee: SU(2) with ten scalars in spin 1 ⊕ spin 3). With two or more neutral pairs,
  which is the case whenever a vector field or the graviton is in the field space, all multiplicities are even and
  a full mass term exists. So the applications above stand and the general sentence does not.
- It does not cover charged scalars alone (the ten of SO(10) giving the 16), or matter of the form
  S(V₀) ⊗ S⁺(V₁). Both are in §7.

## 7. Added 18 Nov, after refereeing: a further search round

Author, 18 Nov: "1, then 2" (referee the notes, then keep searching). Seeds: the links the Planck-line referee found
unscreened by name, the routes the gauge-first referee found unexamined, and the boundary cases of the §6 lemma
named by this note's referee. Record check and inference only; no new computation. Refereed 18 Nov
(`working/REFEREE2_GS.txt`: MAJOR for rows 5 and 6); corrected below, the corrections not re-read.

**Result: no open origin.** Six candidates; each lands on a record row. One (gauged Weyl symmetry) had its pieces
in the record but had not been put together.

| # | candidate | verdict | reason |
|---|---|---|---|
| 1 | Gauged Weyl symmetry (Ghilencea type): conformal mode, a gauge vector and the Planck mass together | CLOSED as an origin for the Pati–Salam fields; MODEL-BUILDING as a source of the Planck mass | below |
| 2 | Tower / "emergence proposal": gauge kinetic terms induced by a tower of charged states at the species scale | MODEL-BUILDING, generic | it is the induced-vector row with a tower (Test HLS: C-IND EXTENSION-ONLY; re-screen U1/U2). A tower means strings or extra dimensions, which the K2 ultraviolet screen has examined. It fixes a coupling only given the tower's spectrum |
| 3 | Fermions as separate fields beside a connection-only theory | MODEL-BUILDING, and not shown to exist for an enlarged group | known only for SL(2,C) gravity (Capovilla–Dell–Jacobson, reported in gr-qc/9207002; unread here); Krasnov–Percacci 1712.03061 §VI.1 think it unlikely to extend. Espin–Krasnov 1308.1278 (PDF read by the second referee) is not connection-only gravity: no gravity, group and matter taken from the Standard Model, the Higgs as 1/ρ in the kinetic term, "not manifestly renormalizable". The matter and the centraliser would be declared; no input fixed (DISPOSITIONS_GF G15) |
| 4 | Lemma boundary: charged scalars alone. A second field valued in the internal space, charged under K by the vector 10 | in the record | design report §4B (l.62): a sigma-model field with target metric G_λ, charged by 10 = (6,1,1) ⊕ (1,2,2). It brings the sextet, and four of its directions have the wrong sign |
| 5 | Lemma boundary: a module S(V₀) ⊗ S⁺(V₁) with V₀ the neutral part of the field space | MODEL-BUILDING (reduces to row 4) | it is 2^{dim V₀/2} copies of S⁺(V₁): 32 copies of the 16 if V₀ is the graviton. My first version took V₀ to be the tangent space and filed it under the (7,7) total space; that was a misidentification: S(T) ⊗ S⁺(V) is a Dirac fermion in the 16, vector-like, while the half-spin 64 of (7,7) is (2,16) ⊕ (2̄,16̄), one chiral family (second referee) |
| 6 | Lemma boundary: a disconnected gauge group | CLOSED under a stated premise: H is internal, acts through Spin(V), and acts trivially on the graviton | then H fixes ten non-null directions and a full mass term exists (§6). The premise rests on the graviton's coupling to the stress tensor and to itself. My first reason, "every symmetry of the background fixes the metric", was invalid: h → −h fixes the background, reverses the trace vector and lifts to ω (i on S⁺); preserving the line is not enough; and improper elements such as spatial parity (det −1 on V) lift to Pin and exchange S⁺ and S⁻, which is how the record's parity (SPEC l.81) coexists with one chiral family. Without the graviton a disconnected group can give chiral matter (§6) |

**Row 1, gauged Weyl symmetry** [R for the pieces, I for the assembly].
- With local scale symmetry unbroken, the trace direction of the internal space is pure gauge. A Ghilencea-type
  theory is the Diff × Weyl case, for which the record has "no solution"; WTDiff is a different case. Whether
  that result was derived with the Weyl vector in the field space was not checked at source. The record: "Adding
  the Weyl direction g (WTDiff) forces λ = −1/n, the degenerate DeWitt metric with g in its radical. Diff × Weyl
  has no solution" (SPEC l.93–94). The traceless sector has inertia (6,3), compact type su(4) ⊕ su(2), "under which
  the 16 is vector-like" (SPEC l.95–96). Confirmed by the second referee's script: the traceless sector is (6,3)
  for every λ, and the 16 has one symmetric invariant bilinear of rank 16 under so(6) ⊕ so(3) and under so(6,3),
  none under so(6) ⊕ so(4).
- So in the Weyl-symmetric phase S8's structure is absent: no second SU(2), no chiral 16. It appears only below the
  scale where the Weyl vector eats the dilaton; its mass is of order its coupling times the Planck mass and can be
  far below it (arXiv:1904.06596, per the second referee).
- The Weyl vector is one vector field for a non-compact group, and its gauge field is neutral under Pati–Salam.
  (The Weyl direction g in the internal space is not K-invariant: it lies in the (1,2,2).) It is none of the 21, and
  K1 asks for a compact connection. In the metric-affine reading the record finds it "tachyonic for λ < −1/4
  whenever its kinetic term is healthy" (Austermann README l.163; a second-hand quotation of a conditional result,
  and whether it applies to a Stueckelberg-broken Weyl theory is not checked).
- As a source of scales the record has it already: one compensator sets M_Pl, Λ and the Higgs mass term, and "the
  tuning moves; it does not" go away (constraint-sector note l.46).
- The assembly's statement, already at doors H4/H7 l.571–572: Weyl gauging and S8's fourth negative direction
  exclude each other in the symmetric phase. That is a statement about where S8 can hold, not a mechanism.

**After the referees' corrections (DISPOSITIONS_GS S2, S10).** The existence statement of §2 now ends at "a
subgroup of K, possibly finite, is gauged; one U(1) if the symmetry is continuous". The natural next question, whether the internal space picks a U(1) in K, is in the record: a canonical
complex structure "needs a Lorentzian geometric fibre" and "fixes a spatial axis" (Scoping EMJ, 15 Nov, CLOSED).

**Where this leaves the search** [I]. Two days of rounds (eight candidates in §1, the closure in §5–6, the
gauge-first framework, six here) give no origin and, after refereeing, two statements that survive: the Pati–Salam
fields cannot be fluctuations of a field space that also holds the graviton and gives chiral matter as one
half-spin module, the group acting trivially on the graviton (§6, with the premises of DISPOSITIONS_GS S6), and a theory with the gauge fields first exists as kinematics with everything
declared (DISPOSITIONS_GF). Row 6's first hand argument was wrong and is replaced above; the record's parity-gauging notes are consistent
with the corrected version (parity is improper on V).
