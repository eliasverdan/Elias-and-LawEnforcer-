# The vertical spinor bundle of the space of metrics (17 Nov 2026)

Source: a research note by the external reviewer of S8, "Can the physical fermion bundle be constructed from the
metric geometry?" (pasted by the author on 17 Nov; its text is not stored here). This note checks its claims
against the record and by computation, and adds one fact it does not draw out. Exploratory, not pre-registered.
Script: `working/vsb_check.py`, output `working/vsb_check_output.txt`.

**REFEREED: §1, 2, 6, 7, 8 by Referee 4 of S8 (17 Nov) and the whole note on 18 Nov (`working/REFEREE_VSB.txt`,
MINOR). `DISPOSITIONS_VSB.txt` takes precedence over this note.** The corrections were worked into the text on
18 Nov (text as refereed: `working/NOTE_as_refereed_2026-11-18.md`); the revised text has not been re-read.

**What stands.**
- For X oriented, (E, G) has a canonical Spin₀(6,4)-structure and a rank-16 half-spinor bundle.
- Under the frame-induced rotations the 16 is 2 × (spin 2 ⊕ spin 1); under the Lorentz algebra (3/2,½) ⊕ (½,3/2).
- The two-block flux is zero; the table of eight structures (§6); the flux–spin lemma in its universal form (§6).
- The two half-spin modules have equal content, so the twist gives no index difference.
- §9 is the conclusion: the geometry supplies a topological type, not a connection, and (A2) is not reduced.

## 1. The reviewer's claims, checked

X is an oriented, time-oriented Lorentzian four-manifold, E = Sym²T*X with the DeWitt form of signature (6,4), u a
unit timelike field, W = u^⊥ (oriented, rank 3). The observer's polarisation gives E₊ ≅ Sym²₀W* ⊕ R and
E₋ ≅ W* ⊕ R (BIG §5: five traceless spatial modes and the lapse-like mode; three shifts and the conformal mode).

| Claim | Check | Result |
|---|---|---|
| w₁(E) = w₁(TX), w₂(E) = w₁(TX)² | splitting principle, mod 2 (script (1)) | **confirmed**. For X oriented both blocks are orientable and w₂(E₊) + w₂(E₋) = 0, so (E, G) has a Spin₀(6,4)-structure (the two classes of E alone would not give that) |
| w₂(E₊) = w₂(E₋) = w₂(W) = w₂(TX) | script (1) | **confirmed** |
| the 2π rotation loop has class (1,1) in π₁(SO(6) × SO(4)) | windings 2+1+0 = 3 and 1+0 = 1 (script (2)) | **confirmed**; so SO(3) → SO(6) × SO(4) lifts to G_PS = (Spin(6) × Spin(4))/⟨(−1,−1)⟩ |
| a global vertical half-spinor bundle S_E⁺ of rank 16 exists, with fibre (4,2,1) ⊕ (4̄,1,2) | follows from the lift and BIG Prop. 5.5 | **confirmed** |
| the c-flux of this geometric PS bundle is w₂(E₊) + w₂(E₋) = 0, so a G_F-structure with it exists only if X is spin | BIG Prop. 7.2: G_F exists iff w₂(TX) = w₂(V₆) + w₂(V₄) | **confirmed**: with V₆ = E₊, V₄ = E₋ the condition is w₂(TX) = 0 |

The record already had the G_F condition (BIG Prop. 7.2; `notes/topology_cosmology_2026-09-29/`). It did not have
the vertical construction or the statement that E is spin.

Time orientation is not needed for the spin structure or the 16-bundle: orientation gives w₁(E±) = 0 and
w₂(E₊) = w₂(E₋) = w₂(TX). It is needed for a global u, for E₋ ≅ W* ⊕ R, and for G_F.

## 2. What the reviewer's note does not draw out

The geometric Pati–Salam structure is the image of the rotation group. So the vertical 16, as a bundle over
spacetime, is a bundle of spacetime tensors.

**Computation (script (3)).** Under the observer's SO(3), each half-spin module of Spin(6,4) has integer weights
only, and it is 2 × (spin 2 ⊕ spin 1). So

  S_E⁺ ≅ C² ⊗ (Sym²₀W ⊕ W) ⊗ C   as a bundle associated to the spatial frame bundle.

This agrees with the record's statement that the internal 16 of Sym² is (3/2,½) ⊕ (½,3/2) under the Lorentz group
(`notes/specialness_audit_2026-10-25/`).

**Consequence.** *[18 Nov: superseded by §9; see `DISPOSITIONS_VSB.txt`.]* True only with the induced connection alone, and as a statement about how
sections transform under frame rotations, not about particle content. In this bundle the Pati–Salam labels are not internal. A spatial rotation mixes them: colour and
weak isospin would be components of spatial spin. Tensored with a spacetime spinor, the sections have spins
5/2, 3/2 and 1/2. They are not sixteen spin-½ fields with internal charges. This is the "identified reading", in
which the gauge bundle is the frame bundle of the fibre, and the record has closed it:

- BIG Cor. 15.2: no element of so(6,4) commutes with the Lorentz image; if Pati–Salam acted on the fibre the
  graviton would carry colour, against Boulanger–Damour–Gualtieri–Henneaux, Weinberg–Witten and Coleman–Mandula.
- The soldering as a field theory, `notes/soldering_2026-10/` (CLOSED), and the so(4) soldering,
  `notes/so4_soldering_2026-10-12/` (CLOSED: no real homomorphism so(1,3) → so(4)).
- Weinstein's Geometric Unity is this reading (`notes/gu_audit_2026-10-26/`, uncommitted by the author's choice).

*[18 Nov: superseded by §9; see `DISPOSITIONS_VSB.txt`.]* So the obstruction that matters is not the missing flux on non-spin spacetimes. It is that the bundle the geometry
supplies has the Lorentz group as its structure group. The flux statement is then a secondary fact about the same
bundle: its c-flux vanishes.

## 3. What can be said in S8 (proposal, not applied)

*[18 Nov: superseded by S8 Prop. 8.4 (numbered 8.3 before 18 Nov), which has six items and the Spin₀(6,4) wording.]* A proposition for §8.4,
route "A canonical fermion bundle":

> **Proposition (the vertical spinor bundle).** Let X be oriented and time-oriented. Then (i) w₁(E) = w₂(E) = 0;
> (ii) an observer gives a reduction of the frame bundle of E to SO(3), which lifts to G_PS and so to Spin(6,4),
> and the lift does not depend on the observer up to isomorphism (the observers form a contractible space);
> (iii) the half-spinor bundle S_E⁺ is globally defined, of rank 16, with fibre (4,2,1) ⊕ (4̄,1,2); (iv) as a bundle
> over spacetime S_E⁺ ≅ C² ⊗ (Sym²₀W ⊕ W)_C, so its Pati–Salam structure is induced by the rotation group; (v) its
> c-flux w₂(E₊) + w₂(E₋) vanishes, so with this bundle a G_F-structure exists only on spin manifolds.

*[18 Nov: superseded by §9; see `DISPOSITIONS_VSB.txt`.]* And the reading: the metric geometry does supply a global one-generation spinor bundle, but with the Lorentz group
as structure group. The physical fermion bundle needs a Pati–Salam bundle that is independent of the frame bundle
(BIG Cor. 15.2), and on a non-spin spacetime one with nonzero c-flux. The geometry supplies neither.

## 4. The reviewer's four tasks

1. *Formalise the vertical construction.* Done. Independence of the observer is proved, without an observer:
   π₁(SO₀(1,3)) = π₁(SO(3)), the loop has class (1,1), so SO₀(1,3) → SO₀(6,4) lifts to Spin₀(6,4), uniquely. Only
   the reduction to G_PS uses u. Not unique: spin structures on E form an H¹(X;ℤ₂)-torsor, and on an oriented,
   non-time-orientable X there are two frame-associated lifts.
2. *Which Z₂ class is the Pati–Salam flux.* Settled in the record: BIG Prop. 7.2 and its proof. G_F is the double
   cover of SO₀(1,3) × SO(6) × SO(4) given by (a,b,d) ↦ abd, so the obstruction is w₂(TX) + w₂(V₆) + w₂(V₄). The
   class for the universal cover Spin(6) × Spin(4) → G_PS is a different one, as the reviewer says.
3. *A canonical flux-producing construction.* Answered in §9, which is the one answer of this note: four of the
   eight frame-associated structures carry the flux, so a topological type is supplied and a representative can be
   taken frame-associated; the connection is not supplied. (The earlier sentence here, that a no-go would follow
   from §2, was false and is withdrawn.)
4. *Keep bundle construction separate from identification and dynamics.* Agreed; S8 §8.4 does.

## 5. Limits

The identification S_E⁺ ≅ C² ⊗ (Sym²₀W ⊕ W)_C is at the level of SO(3) characters; the multiplicity space C² is
not worked out. Under the Lorentz algebra the 16 is (3/2,½) ⊕ (½,3/2) (referee's script). Novelty not searched.

## 6. Development (17 Nov, later; author: "lets try and develop it further")

**Where this line sits in the record.** A Pati–Salam bundle built from the frame bundle of the fibre is the
programme's original mechanism (the vertical frame bundle). The 14 Sep design evaluation retired it with the
charged-graviton argument (memory `design-critique-2026-09-14`, Fact 2; now BIG Cor. 15.2), and found that the
time-oriented fibre is simply connected (S³; the fibre GL(4,R)/O(1,3) itself is RP³), so no discrete data come
from it under time orientation (Fact 3). The soldering between a geometric and an
independent bundle was written as a field theory and closed (`notes/soldering_2026-10/`). Austermann withdrew his
K3 generation count (`notes/austermann_gauss_2026-09-26/`). So this line cannot, by itself, supply gauge fields, a
vacuum or a family number. What it can do is make the obstruction exact.

**Classification (script `working/vsb_classify.py`, output `working/vsb_classify_output.txt`).** An observer
reduces the frame bundle to SO(3). An SO(6) × SO(4)-structure (Pati–Salam modulo ⟨c⟩) associated to it is a pair
(R₆, R₄) of real representations of SO(3). There are eight. Let (a, b) be the classes of the 2π rotation in π₁(SO(6)) and π₁(SO(4)).

| R₆ | R₄ | (a,b) | lifts to G_PS | flux w₂(V₆)+w₂(V₄) | G_F on every X | 16 under SO(3) | (spin ½) ⊗ 16 |
|---|---|---|---|---|---|---|---|
| 5+1 | 3+1 | (1,1) | yes | 0 | only if spin | 2×(1 ⊕ 2) | spins ½, 3/2, 5/2 |
| 5+1 | 1⁴ | (1,0) | no | w₂(TX) | yes | 4×(3/2) | spins 1, 2 |
| 3+3 | 3+1 | (0,1) | no | w₂(TX) | yes | 4×(½) ⊕ 2×(3/2) | spins 0, 1, 2 |
| 3+3 | 1⁴ | (0,0) | yes | 0 | only if spin | 4×0 ⊕ 4×1 | spins ½, 3/2 |
| 3+1³ | 3+1 | (1,1) | yes | 0 | only if spin | 4×0 ⊕ 4×1 | spins ½, 3/2 |
| 3+1³ | 1⁴ | (1,0) | no | w₂(TX) | yes | 8×(½) | spins 0, 1 |
| 1⁶ | 3+1 | (0,1) | no | w₂(TX) | yes | 8×(½) | spins 0, 1 |
| 1⁶ | 1⁴ | (0,0) | yes | 0 | only if spin | 16×0 | sixteen spin ½ |

The first row is the DeWitt structure of §1–2. In the four flux rows there is no G_PS bundle and no 16-bundle on
a non-spin X, only an SO(6) × SO(4) bundle and a G_F bundle, and "16 under SO(3)" is a representation of SU(2).

**Lemma (flux and spin).** Let ρ = (R₆, R₄): SO(3) → SO(6) × SO(4), with loop class (a, b). The universal flux
class ρ*(w₂(V₆) + w₂(V₄)) in H²(BSO(3);ℤ₂) is (a+b)·w₂, so on X the flux is (a+b)·w₂(TX); and every spin in the 16
lies in ℤ + (a+b)/2. *Proof.* ρ*w₂ is the class of the 2π loop times w₂, since H²(BSO(3);ℤ₂) = ℤ₂ and ρ*w₂ = 0
iff ρ lifts to Spin. The weights of J₃ on a half-spin module are ½Σεᵢwᵢ, all congruent to ½Σwᵢ mod 1, and
Σwᵢ ≡ a + b mod 2. ∎ The scope is structures that factor through SO(3): on a spin X there are Spin(3)-associated
structures, such as R₄ = H, with mixed spins (8 × 0 ⊕ 4 × ½). (As first written the lemma said "the flux is
w₂(TX) iff …", which fails on a spin X, where w₂(TX) = 0.) So, with only the induced connection and as a statement
about how sections transform under frame rotations:
- with flux, a G_F-structure exists on every oriented, time-oriented spacetime, but the fields (spacetime spinor ⊗
  16) have integer spin: a topological twist. For R₆ trivial, R₄ = 3+1 (V₄ = W* ⊕ R) the fields have spins 0 and
  1, eight of each: differential forms, as for Kähler–Dirac fermions;
- without flux, the fields have half-integer spin, up to 5/2, and only the trivial structure gives sixteen
  spin-½ fields.

So, with only the induced connection, no frame-associated structure gives sixteen fields transforming with spin ½
together with the flux a non-spin spacetime needs. Flux-producing constructions from the metric geometry exist
(four of the eight). Within structures that factor through SO(3), the flux and the half-integer spin of the
internal index are the same ℤ₂. With an independent connection the fields are sixteen spin-½ fields (§9).

**No net chirality.** The two half-spin modules of Spin(6,4) are conjugate (BIG Prop. 5.5) and every
representation of SU(2) is self-conjugate, so their content agrees for every homomorphism, not only the eight. So
S_E⁺ and S_E⁻ are isomorphic as associated bundles and the Dirac operators twisted by them have equal indices: a
family number cannot be counted from their difference. The twisted index itself need not vanish.

**What is new here, and what is not.** New to the record: E is spin; the eight structures; the flux–spin lemma.
Not new: that the frame-associated reading is unphysical (BIG Cor. 15.2), and the G_F condition (BIG Prop. 7.2).
The Kähler–Dirac remark is from memory of the lattice literature (reduced Kähler–Dirac fermions, sixteen Weyl
fermions and Pati–Salam in work of Catterall and collaborators); it has not been checked against sources and is not
used.

**What would be worth doing next.** (1) Done: refereed. (2) The Lorentz-covariant version
(boosts included), to state the lemma without an observer. (3) A literature check of the Kähler–Dirac link: if
twisted fermions on the DeWitt blocks are Kähler–Dirac fields, the known Z₄ anomaly results for them would say
something about the number 16. This is the one thread here that is not already closed in the record, and its
prior is low.

## 7. The Kähler–Dirac check (17 Nov; `working/LITERATURE_KD.txt`, one pass by a separate instance, not refereed)

The link recalled in §6 is real and in print.

- **Known.** One Kähler–Dirac field in flat 4D is four Dirac fermions; the twist identifies the rotation group
  with a flavour SO(4) (Banks–Dothan–Horn 1982). Such fields exist on any manifold, spin or not. A reduced
  Kähler–Dirac field (even or odd forms, 8 complex components) is four Weyl fermions.
- **Known.** Catterall, PRD 107 (2023) 014501 (arXiv 2209.03828), Sec. VII: four reduced Kähler–Dirac fields in
  the 4 of SU(4) are (4,2,1) ⊕ (4̄,1,2), "match those of the Pati–Salam GUT model". The SU(2) × SU(2) there is the
  Kähler–Dirac flavour group, the one the construction twists with Euclidean SO(4); SU(4) is an untwisted label.
- **Known, Euclidean.** The U(1) of Γ = (−1)^p has a gravitational anomaly proportional to the Euler number, and
  the residual Z₄ has a mod-2 't Hooft anomaly that cancels for four reduced fields, i.e. multiples of sixteen
  Weyl fermions (Butt–Catterall–Pradhan–Toga, PRD 104 (2021) 094504). Its relation to the Z₁₆ of
  García-Etxebarria–Montero is stated as agreement, not derived.
- **Known difficulties.** Banks–Dothan–Horn: conflict with the equivalence principle and with Lorentz invariance
  at the Planck scale; gravity changes the internal labels. Catterall–Hubisz, arXiv 2608.19400 (Aug 2026): on a
  Lorentzian signature, on flat spacetime, the Lorentz-invariant form theory is not unitary (flavour group U(2,2)); the unitary
  version is invariant only under spatial rotations.
- **Not found.** The frame-bundle / w₂ formulation, the flux–spin lemma of §6, and any link to the DeWitt metric
  or to Sym²T*X being spin. (A thin negative: two web queries and keyword searches; INSPIRE not searched.)

**What it means here [I].**
- The seventh structure of §6 (R₆ trivial, R₄ = 3+1) has, restricted to the rotation group, the content of four
  reduced Kähler–Dirac fields in the 4 of SU(4) (checked as SO(3) characters only). Its twisted block is V₋, the negative block of the DeWitt form (three shifts and the conformal
  mode), with the rotation action the geometry gives it. So the weak SO(4) of Pati–Salam, soldered to the
  rotations as the geometry solders it, with colour left internal, is Catterall's Pati–Salam reading of
  Kähler–Dirac fermions. The geometry itself also solders colour (R₆ = 5+1), which has no Kähler–Dirac analogue.
- Catterall–Hubisz's two outcomes match the record's own: the Lorentz-covariant action of the frame group on the
  internal index is non-unitary (boosts lie in the non-compact part of so(6,4); S8 Prop. 5.5), and the compact
  reduction keeps only an observer's rotations (no real homomorphism so(1,3) → so(4)).
- The "sixteen" of the Kähler–Dirac anomaly is a Euclidean statement (it needs nonzero Euler number or RP⁴). It
  cannot be quoted as selecting sixteen in the Lorentzian, SO(3)-soldered setting without a further argument.
- This does not resolve the fermion-identification problem. It shows that the route through frame-associated
  bundles ends at a known alternative, Kähler–Dirac fermions, with known difficulties, and it gives that
  alternative a place in the metric geometry that was not found in a thin search of the literature.

## 8. Correction: bundle versus connection (17 Nov, later; author: "lets keep pushing and try to make this work")

**§2, §3 and the "consequence" drawn in §6 conflated a bundle with a connection on it, and are corrected here.**
This section takes precedence over them.

- The statement "S_E⁺ is a bundle of spatial tensors, so its sections are not sixteen spin-½ fields" holds only
  for the connection that the metric induces (the image of Levi-Civita in the rotation group). A principal bundle
  does not determine its connection.
- With an independent Pati–Salam connection A on the same bundle, the internal index is rotated by A alone. The
  fermions are sixteen spin-½ fields. The induced connection is one point of the affine space of connections;
  A − A_induced is an adjoint-valued one-form; in a theory with a Pati–Salam gauge field the induced connection is
  absorbed into that field. So the twist is a choice of reference connection, not a physical choice.
- The flux and the SO(3) content of the 16 belong to the bundle and the representation, whatever the connection;
  only the reading "the fields transform with integer spin" needs the induced connection. (An earlier sentence
  here said the lemma was about the induced connections; withdrawn.) As bundles, the four with flux give a G_F-structure on every oriented, time-oriented spacetime. Two of them use
  one DeWitt block only: (V₆ trivial, V₄ = E₋) and (V₆ = E₊, V₄ trivial).

**Corrected conclusion.** *[18 Nov: items 1 and 3 and the closing paragraph are withdrawn by §9.]*
1. As bundles, the metric geometry (with an observer, and independently of it up to isomorphism) supplies the
   fermion bundle: on spin spacetimes from both DeWitt blocks, on any oriented time-oriented spacetime from one
   block, which carries the flux. This answers the reviewer's third task positively at the level of bundles.
2. With the induced connection, every one of these is unphysical (the record's closed "identified reading";
   Kähler–Dirac fermions for the one-block structure with V₄ = E₋).
3. With an independent connection there is no obstruction left on this route. So the fermion-bundle question
   reduces to the gauge-field question: the metric does not supply an independent Pati–Salam connection (BIG §15;
   S5; a connection has degrees of freedom of its own). It adds no further obstruction.
4. Unchanged: why the fermions of nature are sections of this bundle is not explained; and in a theory that sums
   over gauge bundles the canonical topological type fixes nothing observable.

**Checked against the record and closed, while pushing:**
- Fermions as the Dirac square root of the Wheeler–DeWitt constraint (spinors of the DeWitt metric as in
  supersymmetric quantum cosmology): needs gravitini, which strict K2 excludes
  (`notes/superspace_scoping_2026-10-27/NOTE.md` l.320).
- A dynamical identification of the geometric and the gauge bundle: the soldering, CLOSED
  (`notes/soldering_2026-10/`).
- A Lorentz-covariant (non-compact) action on the internal index: non-unitary (S8 Prop. 5.5; Catterall–Hubisz);
  healthy only with a majorant (door H8).

*[18 Nov: superseded by §9; see `DISPOSITIONS_VSB.txt`.]* **What "making it work" would now need.** One thing: an origin for the independent Pati–Salam connection. On
this route nothing else stands between the selected geometry and the fermion bundle. That is the programme's
oldest open problem, not a new one, but it is now the only one on this route.

## 9. Second correction, after the referee of S8 §8.4 (17 Nov, evening). This section takes precedence over §8.

§8's conclusions 1 and 3, and its closing sentence, overclaim. The referee (S8 folder, `REFEREE4_S8_2026-11-17.txt`)
confirmed the proposition and the table of eight structures and corrected the reading:

- There are three things to keep apart: a bundle, a connection on it, and an **identification** of the bundle with
  the fibre. With an independent connection the Pati–Salam bundle can only be *isomorphic* to the DeWitt blocks.
  A fixed isomorphism is a soldering: the gauge group then acts on the metric variations whatever the connection
  (BIG Cor. 15.2), and the record has that route closed.
- So what the geometry supplies is a topological type. It is trivial on every globally hyperbolic spacetime, the
  two-block structure needs a choice of spin structure, and existence on every oriented four-manifold was already
  BIG Prop. 7.2. The new fact is only that a representative can be taken associated to the frame bundle.
- "The fermion-bundle question reduces to the gauge-field question, and adds no further obstruction" is
  **withdrawn**. What survives: there is no topological obstruction, and the geometry does not supply the
  connection. The physical identification (A2) is not reduced to anything.
- The right reasons why the induced-connection-only theory is unphysical: no gauge field other than gravity;
  curvature acts on the internal labels (Banks–Dothan–Horn); Coleman–Mandula if the group is kept as a symmetry.
  On flat spacetime that theory is sixteen free Weyl fermions; the "spins up to 5/2" describe how sections
  transform under frame rotations, not a particle content.
