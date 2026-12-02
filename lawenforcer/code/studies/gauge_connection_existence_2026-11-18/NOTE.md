# Scoping GP: does anything force the gauge connection to exist? (18 Nov 2026)

Author, 18 Nov: "maybe what's worth working on further is the existence of the gauge field, and it's connection?",
then "Yes, scope it".

**Status: scoping, REFEREED 18 Nov (`working/REFEREE_GP.txt`, MAJOR REVISION). `DISPOSITIONS_GP.txt` takes
precedence over this note. The body below is as refereed and is NOT corrected: section 2 is wrong as written
(steps 1 and 2, premise (E2)), the argument is in print (Norton 2003; Catren 2008, unread), and the S8 sentence
proposed in section 5 is withdrawn. What stands: the gauge principle with its premises named; the four computed
statements; the ℤ₄ alternative is anomaly-free. No origin, no input lowered, S8 unchanged.**
Originally: scoping, exploratory, not registered, unrefereed. One small computation (`working/gp_check.py`, output
`gp_check_output.txt`). Tags: [C] computed here; [H] hand argument; [R] the record, with the file; [L] literature
from memory, not re-read; [I] my inference. My hand arguments in this line were wrong three times on 17–18 Nov
(DISPOSITIONS_GS S10–S13); nothing here should be recorded elsewhere before a referee has read it. Internal note:
this is a characterisation under premises, not a claim about nature.

## 0. Result

- **There is an existence argument for the connection that the record has not screened by name.** It is the
  classical gauge argument, stated with Anderson's "no absolute objects" as the premise. Under two premises it gives
  a connection for the whole compact group K, not for a subgroup, with degrees of freedom the metric does not fix.
- **It is conditional and not new as an idea.** The premises are (E1) K is an exact symmetry of the matter action,
  and (E2) no absolute objects. (E2) is the classical counterpart of "no global symmetries", and it has known
  difficulties as a principle (§4).
- **It does not lower the count of declared inputs.** The couplings, the scale, the global form and the scalar
  sector stay where they are. What changes is the status of one item: "the Pati–Salam connection is declared"
  becomes "the Pati–Salam connection follows from (E1) and (E2); its couplings are declared".
- **Two branches stay open inside the conclusion** (§3): a connection with its own kinetic term, or an auxiliary
  one whose kinetic term is induced. The second is a record row (induced vectors, MODEL-BUILDING).

## 1. What S8 already fixes [R]

- The fermions are sections of (spacetime spinors) ⊗ S, with S associated to a principal bundle P for the compact
  group. P is isomorphic to a frame-associated bundle, not identified with it: a fixed identification is a
  soldering, closed by BIG Cor. 15.2 (S8 §8.4; DISPOSITIONS_VSB).
- Only the compact part of so(6,4) is unitary on S for the positive form (S8 Prop. 5.5).
- The metric supplies no usable connection on P: no natural Yang–Mills connection of compact type with gauge waves
  (S5; BIG Thm 15.4), and the induced connection is unphysical (S8 §8.4).

Checked here [C]:
- Of the 45 generators of spin(6,4) on S⁺, exactly 21 are anti-Hermitian for the positive form, the block-diagonal
  ones, and no further real combination is (script (1)).
- The unitary maps that normalise spin(6,4) acting on S⁺ form K with one overall phase: real dimension 22 (script
  (4)). So "S with its Clifford structure for the real space V and its positive form" has automorphism algebra
  Lie(K) ⊕ u(1), nothing larger. In particular not so(10): the compact so(10) is unitary on S but does not
  preserve the real form (6,4).
- The commutant of K in gl(16) is two-dimensional, the phases of the two irreducibles; every nonzero combination
  has a mixed anomaly with one of the two SU(2) factors (script (2), (3)). So no continuous symmetry of the
  structure beyond K survives the gauging of K.

## 2. The argument [H]

Premises.
- **(E0)** S8's separated reading, as in §1: matter is a section of a bundle associated to an abstract principal
  K-bundle P.
- **(E1)** K is an exact symmetry of the matter action. This holds for the kinetic term and for every coupling
  built from the module's own structures (the Clifford action of V, the positive form, the bilinear pairing). It
  fails if a declared coupling breaks K explicitly.
- **(E2)** No absolute objects, in Anderson's sense [L: Anderson 1967; Friedman 1983]: the theory contains no
  geometric object that is the same, up to the covariance group, in every solution.

Steps.
1. A first-order kinetic operator on sections of an associated bundle of P needs a connection ω on P. Two such
   operators with the same symbol differ by an End-valued zeroth-order term; compatibility with the structure of §1
   makes the difference a one-form with values in the adjoint bundle (and mass-type terms, which K forbids on the
   16). So the kinetic term contains a K-connection as a variable. [H]
2. With (E1), the group of local K-rotations of the frame of S acts on the pair (matter, ω), and ω is a geometric
   object for it. Four cases:
   - (a) ω is built from the metric: closed, §1.
   - (b) ω is fixed and flat (a preferred trivialisation of P, "sixteen component fields"): an absolute object.
     Excluded by (E2).
   - (c) ω is varied but constrained to be flat by a multiplier: still the same in every solution up to gauge, so
     still absolute by Anderson's definition, which looks at solutions and not at what is varied. Excluded by (E2).
     [L: this is the Rosen/Sorkin device; Sorkin 2002; Pitts 2006.]
   - (d) ω differs between solutions and is not a function of the metric: this is the conclusion.
3. So under (E0)–(E2) a K-connection exists whose curvature is not fixed by the metric. It is a connection for the
   whole of K, because it is the whole of K that acts on the frame of S.

What the argument is. It is the internal-space analogue of the step from special to general relativity: special
relativity written covariantly has an absolute flat metric, and (E2) removes it. Here free fermions with a global
symmetry K, written with local frames, have an absolute flat K-connection, and (E2) removes it. Read this way, (E2)
says: every exact continuous symmetry is gauged. That is the classical form of the absence of global symmetries
[L: Banks–Seiberg 2011; Harlow–Ooguri 2018 for a holographic argument; a conjecture in general].

Against the 17 Nov statement (gauge-sector note §2, DISPOSITIONS_GS S10).
- That route: fermion masses forbidden by a local symmetry ⟹ a subgroup of K, possibly finite, is gauged.
- This route: K exact and no absolute objects ⟹ a connection for all of K.
- They are independent. A finite gauged subgroup Γ satisfies the first. It satisfies this one only if the rest of
  K is broken explicitly by declared couplings: otherwise K remains a global symmetry and case (b) applies.

## 3. What follows about the connection, and what does not

- **Two branches.** [I]
  - The connection has its own kinetic term. With locality, Lorentz covariance, at most two derivatives and
    positive energy, the action is Yang–Mills for a compact algebra, one coupling for each simple factor (two for
    Pati–Salam with left–right parity) and the θ-terms. [L: Deser 1970; Wald 1986; Barnich–Brandt–Henneaux 2000,
    uniqueness of consistent interactions of massless vector fields; S8 Prop. 5.5 for compactness.]
  - The connection is auxiliary, with no bare kinetic term; the fermion loops induce one. This is the record's
    induced-vector row: Test HLS, "C-IND EXTENSION-ONLY", scales 10²³–10⁴¹ GeV and no SU(4) pole with the record's
    content; re-screen U1/U2 MODEL-BUILDING [R: DISPOSITIONS_PL P1].
- **Not obtained.** The couplings; the scale; the global form (K2); the scalar sector and the breaking; the family
  number. (E2) applied to the three families would also ask for the family symmetry U(3) of the kinetic term to be
  gauged or explicitly broken; the Yukawa couplings break it, and they are declared. [I]
- **Not an origin.** Nothing here says where the field comes from. It says the field cannot be absent under the
  premises.

## 4. Loopholes and difficulties

| # | loophole or difficulty | where it lands |
|---|---|---|
| 1 | A flat connection, fixed or enforced by a multiplier | excluded by (E2) as a statement about solutions; not excluded by the weaker "every field is varied" [H] |
| 2 | A finite gauged subgroup (the ℤ₄ of DISPOSITIONS_GS S10) | allowed only with K explicitly broken to it by declared couplings, against (E1) [H]. Whether that ℤ₄ is anomaly-free was not checked; from memory its anomaly is ℤ₁₆-valued and cancels for sixteen fermions [L: García-Etxebarria–Montero 2018; the record uses a ℤ₁₆ in `../family_number_bound_2026-11-13/`] |
| 3 | A composite or auxiliary connection | the induced-vector row, MODEL-BUILDING [R] |
| 4 | The metric-induced connection | closed [R: S5; S8 §8.4] |
| 5 | (E2) is not a sharp principle | Anderson's definition has counterexamples: in general relativity itself the volume density counts as absolute; Torretti's and Jones–Geroch's examples [L: Pitts 2006, from memory]. A paper could use (E2) only as a stated premise with this caveat |
| 6 | Kretschmann-type objection | any theory can be written with local K by adding a flat connection; (E2) is what gives that rewriting content. So (E2) carries the whole argument, and the argument is as strong as (E2) [I] |
| 7 | (E1) is a premise | K is a symmetry of the kinetic term and of couplings built from the module's structures. The record's declared scalar sector respects K before breaking [R: SPEC K1, J2], so (E1) holds for the record's own action; it is not derived |
| 8 | Other absolute objects in the record | (E2) would have to hold for the whole theory. The framed observer of the 18 Sep kinematics and any declared background would need checking against it; not done here [I] |
| 9 | Larger groups | (E2) asks for every exact continuous symmetry to be gauged. The free kinetic term has U(16); K's gauge couplings reduce it to K and two phases, and the phases are anomalous [C]. A larger exact symmetry would need a larger structure than S8's |

## 5. Assessment [I]

- The argument is sound as far as I can check, and it is elementary. Its content is the premise (E2).
- What is specific to this programme is small but real: (i) S8 fixes the structure whose automorphism group is K,
  so the group that (E2) asks to be gauged is determined, with nothing larger and no anomaly-free phase left [C];
  (ii) the record's no-go for metric-built connections closes the one alternative that would make (E2) empty here.
- A possible use in S8: one sentence or a short remark in §8.3, replacing "that the compact algebra is gauged is a
  separate physical input" by "follows if K is an exact symmetry and no absolute objects are admitted; otherwise a
  separate input". Not applied. That is the author's decision, after refereeing.
- It does not help with the open inputs. As a result about the search, it is a characterisation, the same kind as
  Tests WN and RV: it names the premise under which the gauge field is not optional.

## 6. Limits

- Unrefereed. Step 1's claim about the form of the zeroth-order difference, and case (c), are by hand.
- Every literature item is from memory; none was re-read for this note.
- The discrete anomaly of the ℤ₄ is not checked.
- Row 8 (other absolute objects in the record) is not checked.
- The search of the record for this argument was by keyword ("absolute object", "gauge principle", "Anderson") in
  SPEC, the gauge-origin re-screen, the gauge-sector note and BIG; BIG uses "gauge principle" for the
  diffeomorphism condition (P), which is a different statement.

## 7. Added 18 Nov, after refereeing: does a declared coupling break Spin(10) to K in the matter action?

Author: "lets check the declared coupling question" (the referee's last unverified item). Record check and one
computation (`working/gp_so10.py`, output `gp_so10_output.txt`). Refereed 18 Nov (`working/REFEREE2_GP.txt`, MINOR,
one MUST); corrected below, the corrections not re-read.

**Answer: yes, by declaration in two places; not by structure.**

What the record declares [R].
- **The Yukawa tensor.** "The (15,2,2) and (10,1,3) couplings are independent in every source", "the (1,2,2) and
  (15,2,2) couplings are independent", and "Spin(10) and Spin(6,4) are not symmetries of D_F"
  (`../flavour_scoping_2026-10-10/NOTE.md` §2–3). The Spin(10)-factorised form, P-Y, is "declared, not derived" and
  "any Pati–Salam model can adopt" it (`../../RESULTS_2026-10-11_testY_declared_yukawa.md` §0.1). So the general
  Yukawa tensor of the record is K-invariant and not Spin(10)-invariant.
- **The scalar masses and content.** The record requires the decuplet-over-sextet ordering inside the 126 and a
  light doublet (SPEC J3), and declares two tuned masses (SPEC J4). The minimal content quoted in SPEC J2 (bidoublet
  and two triplets) is the content below the SU(4) scale, not a Pati–Salam-level one; the declared extensions (15,1,1) and (1,1,3) are incomplete Spin(10) multiplets. Each
  breaks Spin(10) to K before any gauge coupling is switched on.
- The gauge couplings, with only K gauged, are a third source, outside the matter action.

Computed [C].
- (A) Channels. Under K, Sym²(16) has six irreducibles, the sextet twice: (1,2,2), (6,1,1) twice, (15,2,2), (10,3,1)
  and (10-bar,1,3) (Casimir blocks of dimension 4, 12, 60, 60). Under Spin(10) it has two (10, 126). Λ²(16) has six
  under K (blocks 4, 56, 60) and one under Spin(10). So a K-invariant Yukawa tensor has, per family slot, six
  independent symmetric channels with a 2 × 2 mixing of the two sextets, and six antisymmetric ones, against two and
  one.
- (B) The coupling ψᵀCγ(φ)ψ + h.c. to a ten-component scalar, with positive kinetic terms. Its continuous symmetry
  algebra has real dimension:

  | scalar | Clifford algebra | symmetry |
  |---|---|---|
  | real | Cl(10,0) | 45, so(10) |
  | real | Cl(6,4) | **21, Lie(K)** |
  | complex | either | 46, so(10) ⊕ u(1) |

Reading [I].
- For complex scalars, which is what the record's menu has, the factors of i that distinguish (6,4) from (10,0) are
  absorbed, and a Spin(10)-symmetric point of the matter action exists. Nothing in the module's structure removes it.
  The record leaves it by declaring independent couplings and split masses. So DISPOSITIONS_GP D7 stands: in the
  record's matter action, "K and not Spin(10)" is declared, not structural.
- A real scalar gives a case in which the symmetry is K and no Spin(10)-symmetric point is reached by rephasing. A
  real ten-component scalar with kinetic term δ_ab, coupled through the Clifford action of Cl(6,4), has symmetry
  exactly Lie(K): 21 against 45 for Cl(10,0), for O in so(10), in so(6,4) or unrestricted, and no phase is left
  [C, reproduced by the second referee]. **This is not a derivation of K.** The pair (kinetic form, Clifford form of
  signature (6,4)) is a splitting 6 + 4 and so contains K already; a generic K-invariant coupling to a real six and
  a real four also has symmetry K; and the (6,4) coupling is the Cl(10,0) coupling with a relative sign between the
  two sextet channels (invariant y₄²/(y₆L·y₆R) = −1 against +1). The design report §4B
  (`../design_report.md` l.58) had already filed the positive-kinetic version as carrying no bundle content.
- The record does not have such a field as declared matter. The real elements of V are the metric variations, and
  coupling them to the fermions through the Clifford action is the soldering (CLOSED, BIG Cor. 15.2). A second
  V-valued field was considered in the design report (§4B, per the gauge-sector note §7 row 4): it brings the sextet
  and four wrong-sign directions with the DeWitt kinetic form. Here a positive kinetic term was assumed.
- With only K gauged, the Pati–Salam gauge loops weight the channels differently (Screen L120: zero boost weight
  against (1,½,½,1)). That the Spin(10)-symmetric point is therefore not stable under running is my inference, not
  that screen's statement. So "declared" could be weakened to "generated", but only given that K
  alone is gauged, which is the thing in question.

Confirmed by the second referee at source: the record's scalars are complex (BIG: φ in M₂(ℂ), H in Sym²(ℂ⁸);
menu of real dimension 272), and J-reality and the Majorana–Weyl property constrain the fermions and put no reality
condition on the scalars. Not computed: whether the datum (J₋, γ_F) is invariant under compact Spin(10).

Limits: the record statements are quoted from the two files named and SPEC, not from D_F itself; (B)
tests one coupling, not the full menu; the family index was not included.
