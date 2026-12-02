# A second set of referee suggestions for S8, checked against the record (18 Nov 2026)

The author pasted five "concrete suggestions" from the external referee (not stored here). This folder holds:
- `RECORD_CHECK.txt`: suggestions 2 to 5 against the record, with file-and-line evidence (a separate instance; read
  only; no script rerun).
- `working/brst_check.py`, `brst_check_output.txt`: the cheap computation the referee asks for in suggestion 2.
- Suggestion 1 (rebuild on the exchange theorem; rerun the rival analysis on the source side) is Test UE,
  `../ultralocal_extension_2026-11-18/`.

**Status: §1 is a record check by one instance, not refereed. §2 was refereed on 18 Nov
(`working/REFEREE_BRST.txt`, MINOR): `DISPOSITIONS_RS.txt` takes precedence; the verdict of §2 stands but three of
its sentences are corrected there, and the body below is as refereed.** Tags:
[C] computed here; [H] hand; [R] the record; [I] my inference.

**§4, §5 and §6 (side session) were REFEREED on 18 Nov (`working/REFEREE_OSP.txt`; §5.1 MAJOR on its readings).
`DISPOSITIONS_BRST.txt` takes precedence over them; their text below is as refereed and is not corrected. In brief:
the −½ result is proved, holds for one ghost pair only (λ = −1/(2N)), is Siegel's construction and is equivalent to
the Feynman–de Donder gauge; it does not fix the sign of the signature without positivity; one sentence of §4 and one
of §6 are wrong.**

## 1. Where each suggestion lands [R, from RECORD_CHECK.txt]

| # | suggestion | record | what is left |
|---|---|---|---|
| 2 | BRST origin of the spinor module | partly covered: gauge-sector note §4.4, refereed twice | the BRST-side computation: §2 below |
| 3a | twisted Lorentz group | CLOSED (theorem): eight frame-associated structures, only the trivial one gives sixteen spin-½ fields | Spin(3)-associated structures, "not considered" |
| 3b | dynamical observer (aether) | door H0b CLOSED (data); Lemma G with a dynamical frame | the size of Lorentz violation in the fermion sector, "not analysed" |
| 3c | dynamical soldering field | CLOSED: 24 Goldstones eaten, σ kinetic form (60,40), geometric metric tachyonic | nothing |
| 4a | P-type parity | type fixed by the geometry; exactness declared; g_L = g_R and m_R a fit | nothing new |
| 4b | gauged (−1)^F | this is K2: theorem for the fermions, declared for all states; "adds no selection rule for local operators" | nothing new |
| 4c | gravity–gauge coupling relation | CLOSED: "no route found produces a number" | nothing |
| 4d | families from an index | declared; index routes closed or silent | the index twisted by the fibre's spinor bundle, low yield |
| 5a | Theorem B on Einstein backgrounds | the forward statement is in the gauge-metric paper; the classification is not extended | open: S8's own stated gap |
| 5b | nonlinear theory, BV | field-variable dependence and canonical reduction done; no BV statement | not well posed until a definition is fixed |
| 5c | one loop, sign of 1 + 4λ | done at one loop: fixed point at −½, singular point at −¼ | on the λ line the author closed on 16 Oct |

## 2. Suggestion 2: the BRST side [C, H]

Setting: V = Sym²(R^{1,3}), G = G₋½, k null, l null with ⟨k,l⟩ = 1, e₁, e₂ transverse.

- **The field space splits as ghost-type directions and gravitons** [C]. N = k⊙V is null (this is (P)). The plane
  N′ = span(l⊙l, l⊙e₁, l⊙e₂, e₁e₁ + e₂e₂) is also null, and G pairs N with N′ nondegenerately. The two graviton
  polarisations TT are orthogonal to both and positive. So V = N ⊕ N′ ⊕ TT, of signature (4,4) + (2,0). N′ is null
  only at λ = −½.
- **The de Donder condition is the form itself** [C]. F_ξ(h) = (i_k h − ½ tr h · k)(ξ) = ½ G(h, k⊙ξ). So the gauge
  conditions are the G-duals of the gauge directions, and (P) says that at null k the gauge directions satisfy them.
  N′ is the set of directions that violate them.
- **The Clifford algebra factorises as the referee guessed** [C]. The elements c(n), n in N, and c(n′), n′ in N′,
  each anticommute and square to zero, with {c(nᵢ), c(n′ⱼ)} = 2G(nᵢ, n′ⱼ). They generate Cl(4,4), which is the algebra
  of four ghost and antighost pairs. c(TT) generates Cl(2,0). The spinor module is the Fock space Λ(N) ⊗ C², of
  dimension 32, and the half-spin 16 has 1, 4, 6, 4, 1 states at ghost numbers 0 to 4.
- **So the ghost and antighost algebra is the Clifford algebra of the unphysical (4,4) part only.** The remaining
  factor, the C² on which the two graviton polarisations act as Clifford elements, has no ghost counterpart: the
  gravitons are bosonic modes. Ghost bilinears with the field modes do not realise Cl(6,4). [I]
- **The BRST charge is not a Clifford element** [H]. A Clifford element is c(v) for a vector v; the nilpotent ones
  are the c(n) with n null, which are the ghost operators themselves. The BRST charge is bilinear, a ghost times a
  constraint acting on functions of the field.
- **Cohomology does not give the 16.** The joint kernel of the four c(n) is two-dimensional (the record's number,
  reproduced [C]): top ghost number times the C². The BRST cohomology of linearised gravity at ghost number zero is
  the two gravitons.
- **The Fock structure is tied to k and is not a Lorentz statement** [C]. The ghost-number operator commutes with
  the boost along k and the rotation about k and with no other rotation. Under the Lorentz algebra the 16 is
  (3/2,½) ⊕ (½,3/2); the exterior algebra of a Lorentz-vector ghost is 2(0,0) ⊕ 2(½,½) ⊕ (1,0) ⊕ (0,1). They are
  different modules of the same dimension.
- Already in the record: the Pati–Salam group does not preserve N, since it is not in the stabiliser of k; and the
  16 has integer spin under the induced Lorentz action (gauge-sector note §4.4; vertical spinor bundle note).

**Verdict.** The referee's observation is exact and a little stronger than stated: at λ = −½, and only there, the
unphysical part of the field space is a (4,4) space whose Clifford algebra is the ghost–antighost algebra, with the
de Donder conditions as the dual directions. But this does not make the 16 a BRST object. The 16 is half of
(ghost Fock space) ⊗ (spinor of the graviton plane); the second factor has no BRST origin, the identification
depends on k, the Lorentz content differs from that of a ghost Fock space, and cohomology leaves two states. (A2)
stays a free choice. What could go into S8 is one sentence in the Clifford remark, not a mechanism.

## 3. Limits

- §2 is at one null k, at the linear level, with the standard ghost algebra assumed, not derived from a BRST action.
- "No ghost counterpart for the graviton plane" is an inference about statistics, not a theorem.
- RECORD_CHECK.txt took several notes at the grade SPEC or BIG gives them and did not re-read them at source; the
  pre-September archive has BRST hits that were not read.

## 4. Added 18 Nov (a side session): are the surviving states the vacuum datum? [C, R] Unrefereed.

Author: "it seems that the BRST results are some kind of progress?", then "yes" to checking whether the two states
left by the gauge directions are pure spinors of the class of the declared vacuum datum. Script
`working/brst_pure.py`, output `brst_pure_output.txt`.

**Answer: no. They are pure spinors of the null class, and the record already has them (Scoping EMJ, CLOSED).**

- Each surviving state is the pure spinor of the isotropic five-plane N_k ⊕ (one graviton polarisation), one for
  each helicity, of opposite chirality [C].
- Its real index is 4: the five-plane meets its conjugate in N_k. So it defines no orthogonal complex structure at
  all. The vacuum class is defined by a complex structure commuting with the majorant, of real index 0
  (`../emergence_complex_structure_2026-11-15/DISPOSITIONS.txt`, S3) [C, R].
- It has equal weight in the two doublet blocks of Pati–Salam, so it mixes left and right. A vacuum-class pure
  spinor lies in one block [C].
- The stabiliser of its line in Lie(K) has dimension 7. For a vacuum-class pure spinor it is 13, the Standard Model
  algebra with B−L and the phase [C].
- It is the boost eigenvector of top weight. In Lorentz terms it is the extremal vector of (3/2,½), a state built
  from one Weyl spinor χ with k = χχ̄. That is the "Weyl pair" row of Scoping EMJ's table: "pure fibre spinors …
  mixing L and R; null in the Lorentzian region (real index 2 or 4)" (`NOTE.md` there, §1, E2) [R].
- A vacuum-class pure spinor boosted without limit along the axis of k does not tend to it: the overlap tends to
  0.71, because the top boost weight in a half-spin module is two-dimensional [C].

So the gauge-side structure and the vacuum datum are different orbits of pure spinors: the null one, which a
momentum and a helicity supply, and the one of real index 0, which needs the majorant and an internal choice. EMJ's
conclusion stands unchanged: a spacetime structure can supply a null pure spinor or a spatial axis, not the vacuum
choice. This thread is closed by the record.

## 5. Added 18 Nov (side session): digging further [C, R, L] Unrefereed.

Author: "i dont want to drop it just yet - i think there is something to this. lets keep digging". Script
`working/brst_dig.py`, output `brst_dig_output.txt`. Record and literature check by a separate instance:
`working/ANGLES_CHECK.txt` (read only; its literature negatives are thin).

**5.1 The DeWitt form at −½ is the orthosymplectic-invariant form of the ghost-extended graviton [C]. Not in the
record.**
- Take the superspace R^{3,1|2} with metric η ⊕ ε, and the graded-symmetric two-tensors on it: 11 even and 8 odd
  components. The even ones are h^{μν} and one scalar; the odd ones are four ghosts and four antighosts.
- The invariant bilinear forms under osp(3,1|2) are two-dimensional, and there is one invariant linear functional,
  the supertrace. On the supertraceless tensors (10 even, 8 odd) the invariant form is unique up to a factor.
- Restricted to the graviton part it is a·(tr hh′ + λ tr h tr h′) with λ = −0.500000 (fit error 2 × 10⁻¹⁶), of
  signature (6,4).
- By hand, in any dimension: the odd-odd block is φ ε, the supertrace is tr h ± 2φ, and the odd-odd block enters the
  form with −2φφ′. Supertracelessness sets φ = ∓½ tr h, which gives −½ tr h tr h′. The value does not depend on the
  dimension. [H]
- The momentum-space BRST operators Q_α = k_μ Q^{μα}, with Q^{μα} the odd generators, square to zero and anticommute
  exactly when k is null (computed: 10⁻¹⁵ at a null k, 0.6 at a timelike and at a spacelike k), and they map the
  ghosts onto k⊙V. So (P), the nullness of the gauge planes, follows from the algebra.
- Reading [I]. The value −½ and the signature (6,4) are forced by the symmetry of the ghost-extended space together
  with supertracelessness. No nullness premise and no free parameter are used. The cost is the premise itself: the
  orthosymplectic symmetry is that of the gauge-fixed theory in a Feynman-type gauge (Parisi–Sourlas; Siegel's
  OSp(1,1|2)). So this restates "the Feynman gauge" as "the gauge-fixed theory has the full orthosymplectic
  symmetry". It is a characterisation, the same kind as S8's Theorem 2.4 and Theorem 2.8, not a derivation from
  nothing.
- Literature [L, from ANGLES_CHECK.txt, partly through summaries]: the packaging is standard (Parisi–Sourlas 1979;
  Delbourgo–Jarvis–Thompson 1982, a supermetric on R^{4|2}; Siegel hep-th/0107094 §4.1, the spin-two field as a
  graded-symmetric OSp tensor). The statement that the invariant form on the supertraceless tensors is the DeWitt
  form at −½ was not found. That is a thin negative and not a claim of novelty.

**5.2 The part of Pati–Salam that preserves the gauge plane: already in the record [R].**
- Computed here: the stabiliser of N_k in Lie(K) is so(4) ⊕ so(2), compact; it preserves a positive form on N; the
  16 is 2 scalars, 8 vector components and 6 two-form components under the so(4), and 8 + 8 under the so(2); of the
  observer's rotations only the one about the axis of k lies in it.
- The record has the same numbers: `../../RESULTS_2026-09-16_tests.md` l.106–113 ("Report only", "No physical
  conclusion is drawn"), and door H9 cites it as an obstruction ("Levi factor GL(4) × SO(2), not K").
- It is not Catterall's twist [H, from ANGLES_CHECK.txt]: it locks an SO(4) inside colour SO(6) to the weak SO(4),
  both internal; SU(3) colour is not in it; the anomaly statement for sixteen fermions does not transfer.

**5.3 The 16 as a tensor [R, L].** As a Lorentz module the 16 is the traceless hook part of V ⊗ Λ², the symmetry type
of the irreducible part of a Lorentz connection and of the Lanczos potential. Both halves of that statement are in
the specialness audit (l.363–364, l.449–450) and were never put together. A massless hook field in four dimensions
propagates nothing. No link to the Clifford algebra of the DeWitt form was found. Not pursued.

**5.4 What this does not do.**
- It does not give the fermions. The spinor module of the orthosymplectic algebra has the superdimension of an so(2)
  spinor, two (Stoilova–Thierry-Mieg–Van der Jeugt 2017, per ANGLES_CHECK.txt; real forms unchecked). That is the
  two-dimensional joint kernel of §2 again.
- It concerns the linear theory at a flat point.

**5.5 Where this could go.**
1. Referee 5.1, then consider it for S8 beside Theorems 2.4 and 2.8: three characterisations of −½ (null gauge
   planes; the on-shell exchange; orthosymplectic invariance), of which the third also gives the signature without a
   positivity premise.
2. Ask S8's question on the extended space: among graded modules of osp(3,1|2) whose even part is ten-dimensional,
   which carry an invariant form with a family-carrying even part? If only the supertraceless symmetric tensors do,
   the rivals of S8 Theorem 4.3 would be excluded by the extended symmetry, with no irreducibility premise.

## 6. Added 18 Nov (side session): the rivals on the extended space [C, H] Unrefereed.

Author: "Yes, run it" (S8's rival question asked for modules of osp(3,1|2)). Script `working/osp_rivals.py`, output
`osp_rivals_output.txt`. The predictions are in the script's header and were written before the first run.

Computed, at the null covector k = (1,0,0,1), for each module: the invariant even forms, the signature on the even
part, nilpotency of Q = k·Q, and the cohomology of Q with its ghost number, helicity and the sign of the form on it.

| module | field | even \| odd | even part under sp(2) | signature of the even part | cohomology |
|---|---|---|---|---|---|
| U | Maxwell | 4 \| 2 | all singlets | (3,1) | 2 states, helicity 1, positive |
| Sym²₀U | graviton | 10 \| 8 | all singlets | (6,4) | 2 states, helicity 2, positive |
| Λ²U (graded) | two-form | 9 \| 8 | 6 singlets, one triplet | (5,4): two-form (3,3), triplet (2,1) | 1 state, helicity 0, positive |

In each the invariant form is unique up to a factor, Q is nilpotent at null k, and all the cohomology is at ghost
number zero and even. With the sign that makes the physical modes positive, the graviton's even part is (6,4), not
(4,6).

**Result: the extended symmetry does not single out the space of metrics.** One rival passes [C]:
- **The two-form multiplet with one scalar.** Its even part has dimension 9 + 1 = 10 and signature (6,4) with the
  physical modes positive: the two-form (3,3), three even ghosts-for-ghosts (2,1), and the scalar. It has two
  physical modes, both positive. Its Lorentz content is Λ² ⊕ 4·1 with a form of signature (3,1) on the scalars. That
  is the third row of S8 Theorem 4.3. My prediction marked this case uncertain; it passes.
- So that rival of S8 has an identity: it is the even part of the ghost-extended Kalb–Ramond multiplet, plus a
  scalar. Three of its four scalars are ghosts-for-ghosts.

What the extended symmetry does exclude, by hand from the table [H]:
- Maxwell with a two-form: even part 4 + 9 = 13, not ten.
- Maxwell with six scalars: (9,1) with positive scalars, and (6,4) only with three negative physical scalars.
- Two Maxwell fields with two scalars: (6,4) only with a split or wrong-sign pairing of the two, and then the four
  physical vector modes are not positive.
- Scalars with a shift symmetry: no module, since the odd generators carry a vector index.

**What separates gravity from the surviving rival.** In the two-form multiplet three even directions carry ghost
number: they are ghosts-for-ghosts, the mark of a reducible gauge symmetry. So on the extended space S8's
irreducibility premise becomes: the even part of the module has ghost number zero. With that premise the graviton
multiplet is the only one of the modules above with a ten-dimensional even part of signature (6,4) and positive
physical modes. If instead the internal space is taken to be the ghost-number-zero even part, the Maxwell field
with a two-form passes again (6 + 4 = 10, (6,4), three positive modes). Either way irreducibility is restated, not
removed.

**Net of this section.**
- Gained: −½, the signature (6,4) with its sign, nullness of the gauge planes and nilpotency all follow from the
  extended symmetry for the graviton multiplet (§5.1), and each of S8's rivals is either excluded or identified.
- Not gained: uniqueness without an irreducibility-type premise.

Limits: only modules built from the vector, its graded-symmetric and graded-antisymmetric squares and scalars were
examined. A classification of all finite-dimensional modules of osp(3,1|2) with a ten-dimensional even part,
including spinorial and indecomposable ones, was not done. S8's rival M ⊕ M ⊕ 2·1 was not examined. Unrefereed.
