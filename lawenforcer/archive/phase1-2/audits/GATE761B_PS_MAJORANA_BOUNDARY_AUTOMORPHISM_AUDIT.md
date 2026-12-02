# Gate 761B Pati--Salam Majorana boundary-automorphism audit

Date: 2026-09-01  
Status: **noncanonical single-involution no-go; general SM boundary remains underived**  
Canonical/frozen files changed: none  
Decision code:
`761B-SINGLE-PS-ORBIFOLD-AUTOMORPHISM-NO-GO__GENERAL-SM-BOUNDARY-PERMITS-NOT-FORCES`

## 1. Question and answer

Can the present Pati--Salam high edge acquire a scalar-free, coefficient-free
boundary condition that simultaneously

1. preserves the complete Standard-Model gauge group carried by the graph;
2. makes the high-wall `N^cN^c` Majorana bilinear gauge invariant; and
3. follows from one ordinary order-two automorphism of
   `SU(4) x SU(2)_L x SU(2)_R`?

The answer is **no**.

The result is deliberately narrower than a no-go for all boundary breaking.
A general Higgsless/Dirichlet boundary whose declared local group is exactly
the Standard Model does make `N^c` a singlet and therefore permits a Majorana
condition.  But that boundary is extra domain data rather than the fixed
algebra of one Pati--Salam orbifold involution, and neither it nor the existing
family deck selects a nonzero Majorana matrix.

Thus the boundary-condition-first route remains possible only as a genuine
successor architecture.  It is not already forced by the current metric
bundle.

## 2. Inner involutions leave the wrong extra charge

Every inner involution of `SU(4)` is conjugate to a sign split `p+(4-p)`.
Its fixed algebra is

\[
 \mathfrak s\bigl(\mathfrak u(p)\oplus\mathfrak u(4-p)\bigr)
\]

and has the full rank three of `SU(4)`.  The only nontrivial split preserving
the desired colour `SU(3)` is `3+1`, whose fixed algebra is

\[
 \mathfrak{su}(3)_c\oplus\mathfrak u(1)_{B-L}.
\]

An inner `SU(2)_R` parity either leaves `SU(2)_R` intact or reduces it to
`U(1)_R`; it does not reduce its rank.  Including the untouched `SU(2)_L`, the
colour-preserving boundary therefore has rank five and contains the two
independent Abelian generators `B-L` and `T^3_R`, not just hypercharge.

For the all-left right-handed neutrino,

\[
  B-L=1,\qquad T^3_R=-\frac12,\qquad
  Y=T^3_R+\frac12(B-L)=0.
\]

Although `N^c` is neutral under hypercharge, its bilinear has charges

\[
  (B-L,T^3_R)(N^cN^c)=(2,-1).
\]

It is therefore forbidden by the extra unbroken Abelian direction.  If
`SU(2)_R` is left intact, the same conclusion appears as
`Sym^2(2)=3`: the identical-field Majorana bilinear is not its antisymmetric
singlet.  If `SU(4)` is left intact, `Sym^2(bar 4)=bar 10`, again with no
singlet.

This is the familiar rank obstruction in a form specific to the present
fermion.  A concrete five-dimensional Pati--Salam orbifold likewise first
breaks to
`SU(3)_c x SU(2)_L x U(1)_R x U(1)_(B-L)` and then uses a singlet scalar to
reach `U(1)_Y`; see
[Abe, Goto and Kawamura](https://arxiv.org/abs/1804.08836).

## 3. Charge-conjugating outer involutions lose colour

`SU(4)` has two inequivalent charge-conjugating involutions.  On its Lie
algebra their fixed subalgebras are

\[
 \mathfrak{so}(4),\qquad \mathfrak{usp}(4),
\]

of dimensions six and ten, respectively.  The executable certificate builds
the fifteen-dimensional real `su(4)` algebra, applies both involutions and
recovers those dimensions directly.

Neither fixed algebra contains the required colour `su(3)`:

- `dim so(4)=6<8=dim su(3)`;
- an embedding `su(3)->usp(4)` would make the defining complex four of
  `USp(4)` a faithful self-dual `SU(3)` representation, but the only
  nontrivial four-dimensional possibilities are `3+1` and `bar 3+1`, neither
  of which is self-dual.

The classification and the two inequivalent charge conjugations for even
`SU(N)` are reviewed by
[Henning, Lu, Melia and Murayama](https://arxiv.org/abs/2111.04728).
Exchanging the two isomorphic `SU(2)` factors is the remaining factor
automorphism, but its fixed algebra is the diagonal `su(2)` and it does not
preserve the programme's chiral `SU(2)_L` factor.

Consequently no single inner or outer Pati--Salam involution both contains the
full Standard-Model algebra and admits an isolated high-wall `N^cN^c` term.
Adding a charge-conjugating fermion condition without the corresponding gauge
automorphism does not evade this result; it is precisely the incompatible
move already excluded by the Gate-759 Real-domain audit.

## 4. What a general Standard-Model boundary would achieve

This result does **not** exclude a more general interval boundary domain.
Dirichlet/Higgsless boundary breaking can be formulated consistently with BRST
symmetry when its full gauge and ghost domain is declared; see
[Ohl and Schwinn](https://arxiv.org/abs/hep-ph/0312263).  If the high wall is
declared to preserve exactly

\[
 H=(SU(3)_c\times SU(2)_L\times U(1)_Y)/\mathbb Z_6,
\]

then `N^c` is an `H` singlet and an `N^c`-only Majorana maximal-isotropic
condition is locally gauge compatible.  It is also locally compatible with
compensated particle triality because `N^c` has triality charge zero.

The cost is conceptual, not a fitted number: this is a new boundary/domain
choice not derived from one Pati--Salam involution.  Its common BFV domain,
fermion Green form, localized anomalies and graph Pfaffian must be rebuilt.
The present endpoint anomaly theorem cannot simply be copied to the changed
wall.

There are two plausible ways such a domain could become structural rather
than chosen by hand:

1. a genuinely factorized or corner geometry carrying two compatible
   involutions whose **intersection** is the Standard Model; or
2. an enlarged parent group in which the Standard-Model wall is itself the
   fixed locus of a geometric involution.

Both are successor theories.  Neither is contained in the current Card.

## 5. Boundary breaking still does not activate Majorana mass

Even after declaring the Standard-Model boundary, permission is not
activation.  Let the existing family `Z3` act in its regular three-dimensional
representation.  A complex-symmetric family tensor obeying

\[
 P^T M P=M
\]

has complex dimension two.  Equivalently, with `P_0` the projector onto the
deck-invariant family vector, the symmetric-unitary boundary matrices include
the continuous two-phase family

\[
 U(\phi_0,\phi_1)
 =e^{i\phi_0}P_0+e^{i\phi_1}(1-P_0).
\]

The certificate verifies symmetry, unitarity and deck equivariance.  The deck
therefore permits both zero and nonzero Majorana data and leaves continuous
phases.  It neither forces a gap nor fixes a family matrix.  Restricting by
hand to `U=-1`, or to a particular rank or texture, would violate the current
no-fit rule unless a further geometric symmetry selects it.

## 6. Consequence for the working-dynamics track

The boundary-condition-first test has now produced a useful fork.

| route | present verdict |
|---|---|
| one ordinary Pati--Salam orbifold involution | **FAIL**: either an extra charge forbids `N^cN^c`, or charge conjugation loses colour |
| explicitly declared SM-preserving high boundary | **STRUCTURALLY POSSIBLE**, but it is new domain data and does not force a nonzero family tensor |
| two-involution corner/factor or enlarged parent group | **WORTHWHILE SUCCESSOR TARGET**; could make the SM wall a fixed/intersection locus, but is unconstructed |
| high scalar/`Delta` defect | still possible, but reopens activation and Higgs-overlap proofs |
| Dirac-neutrino branch | minimal and presently complete at the level of this obstruction, but abandons the seesaw target |

This narrows the next Majorana task.  Searching among more single
Pati--Salam parities is no longer productive.  The derivational target must be
a factorized/enlarged geometry that forces the Standard-Model boundary **and**
its Real family datum, or else the programme should explicitly accept that
datum as matched EFT input.

## 7. Scope and falsifiers

No observed mass, Wilson minimum or Card coefficient enters this result.  The
certificate changes no file used by the canonical programme.  It does not
prove that general Higgsless boundary conditions are selected, construct the
fermion transfer kernel, determine the Majorana scale, recompute localized
anomalies, close the graph Pfaffian, or license Gate 761B re-entry.

The scalar-free successor fails if its proposed factor/corner cannot preserve
the full Standard-Model zero-mode algebra, if its Real boundary datum remains
continuous and unselected, if it breaks compensated triality, or if its
localized anomaly cannot be cancelled without fitted inflow.

Executable check:
`GATE761B_PS_MAJORANA_BOUNDARY_AUTOMORPHISM_CERTIFICATE.py`.
