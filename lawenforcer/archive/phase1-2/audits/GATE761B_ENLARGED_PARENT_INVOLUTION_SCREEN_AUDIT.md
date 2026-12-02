# Gate 761B scalar-free enlarged-parent involution screen

Date: 2026-09-01  
Status: **noncanonical negative single/pair screen; conditional `E6` Real-corner target retained**  
Canonical/frozen files changed: none  
Decision code:
`761B-NEGATIVE-SINGLE-AND-COMMUTING-PAIR-SCREEN__E6-REAL-CORNER-REMAINS-UNPROVED-TARGET`

## 1. Question and short answer

After the ordinary Pati--Salam multi-involution no-go, do the compact simple
parents `Spin(10)`, `E6` or `E8` immediately provide a scalar-free high domain
which

1. has exactly the programme's Standard-Model Lie algebra
   `su(3)_c + su(2)_L + u(1)_Y`;
2. carries a chiral family representation containing `N^c`; and
3. makes an `N^cN^c` boundary datum locally gauge permissible?

For single involutions and for every commuting pair in the cited
classification, **none of the three passes all three tests**.  The stronger
embedding-specific arguments below also exclude every all-inner family in
`E6` that fixes the registered physical SM pointwise, and the corresponding
SM-compatible fixed-locus choices in `Spin(10)`.  They do not classify
higher-rank exceptional parity families in general.

| parent | exact SM fixed/intersection locus | chiral family with `N^c` | scalar-free `N^cN^c` | verdict |
|---|---|---|---|---|
| `Spin(10)` | no in the SM-pointwise adjoint-involution class; its minimal common algebra is `u(3)+u(2)=SM+u(1)_X` | yes, the complex `16` | forbidden by the surviving `X` charge | structural no-go for that stated class |
| `E6` | no single or commuting pair; all-inner SM-pointwise families keep an extra `u(1)_V`, while an outer action sends `27` to `27bar` | yes, the complex `27` | not yet; an outer/Real corner would first have to derive a chiral boundary eigenspace | focused **conditional beyond-class** target, not a construction |
| `E8` | no single or commuting pair; higher-rank commuting families are not screened here | the real `248` has paired `27+27bar` sectors | only at a hypothetical smaller corner | not an immediate route; needs a separate chirality/index mechanism |

The useful outcome is a change of target.  Merely replacing Pati--Salam by a
larger group does not derive the Majorana sector.  Among the three parents
screened here, an `E6` corner that **reconstructs** the SM embedding and has an
explicitly derived anti-linear/Real fermion lift is a focused next falsification
test.  This is a research ranking, not a theorem that `E6` is unique or that the
corner exists.  It already lies beyond the ordinary linear fixed-locus class.
If its chiral eigenspectrum or exact-SM common fixed algebra fails, this specific
`E6` route should be stopped.

## 2. Precise scope

An **ordinary involution** here is a Lie-algebra automorphism `sigma` with
`sigma^2=1`; its wall algebra is the literal fixed algebra `g^sigma`.  An
ordinary factorized corner with two parities uses the common fixed algebra
`g^sigma cap g^tau`; the standard `Z2 x Z2` case has commuting parities.

This audit distinguishes four statements that are often blurred together:

- an **exact fixed locus** is the fixed algebra of one involution;
- an **intersection locus** is smaller only because several complete wall
  conditions are imposed simultaneously;
- **permission** means the residual local gauge algebra regards `N^cN^c` as
  a singlet; and
- **activation** means the geometry actually selects a nonzero Real boundary
  condition, its family tensor and its scale.

Only the first three are screened here.  A fixed algebra does not by itself
activate a Majorana mass.  Global group quotients, exceptional elementary
abelian `2`-subgroups of rank at least three, noncommuting intersections of
three or more parities, non-involutive twists, fluxes, K3 indices, pure-spinor
stabilizers and coincidence constraints between different representation
actions are outside the proved class.

The Standard-Model target has dimension twelve and rank four.  The finite
certificate checks all dimensions and ranks quoted below and explicitly builds
the relevant `so(10)` involutions as exact signed-permutation matrices.

## 3. No group has the SM as one involutive fixed locus

Cartan's compact symmetric-pair classification gives the following connected
fixed Lie algebras.

| parent | involutive fixed algebras | ranks |
|---|---|---|
| `Spin(10)` | `so(p)+so(10-p)`, `1<=p<=5`; `u(5)` | four or five |
| `E6` | `sp(4)`, `su(6)+su(2)`, `so(10)+u(1)`, `f4` | four, six, six, four |
| `E8` | `so(16)`, `e7+su(2)` | eight, eight |

Their smallest dimensions are respectively twenty, thirty-six and 120, so
none is the twelve-dimensional SM algebra.  Rank reduction by itself is not
enough: `Spin(9)`, `Sp(4)` and `F4` have rank four but are much larger than the
SM.

For `E6`, the rank-four types `E I` (`sp(4)`) and `E IV` (`f4`) are outer;
the rank-six types `E II` and `E III` are inner.  `E8` has no diagram outer
automorphism, so both of its involution classes are inner and rank preserving.

The classification and inner/outer labels are recorded in
[Kollross, *Exceptional Z2 x Z2-symmetric spaces*](https://arxiv.org/abs/0808.0306),
especially Tables 1--2 and the involution constructions in Section 3.

## 4. `Spin(10)`: the extra `U(1)` obstruction survives enlargement

This case admits a stronger statement than the single-locus dimension count.
For the registered physical SM embedding, the real vector `10` restricts as the
realifications

`10_R = (3,1)_{-1/3,R} + (1,2)_{1/2,R}`,

of real dimensions six and four.  These are nonisomorphic real irreducibles.
Consequently an orthogonal sign involution whose fixed algebra contains the
original colour and chiral weak algebras can split the vector only as `6+4`.
Its fixed algebra is the Pati--Salam algebra `so(6)+so(4)`, of rank five.
The rank-reducing odd splits cannot contain this physical SM embedding.

For an SM-pointwise order-two adjoint action, the commutant on these two real
summands leaves only the `6+4` sign action or compatible complex structures;
overall signs induce the same adjoint automorphism.  The latter involution type
fixes `u(5)`, not `su(5)`.  The two inequivalent SM-compatible complex
structures differ by reversing the relative colour/weak orientation.
Intersecting them with each other or with the `6+4` parity gives

`u(3)+u(2) = su(3)+su(2)+u(1)_Y+u(1)_X`,

of dimension thirteen.  The certificate constructs the three involutions and
finds fixed dimensions `21`, `25`, `25` and common dimension `13` exactly.

This explains an important apparent loophole.  The familiar group-theory
identity `Pati--Salam cap SU(5)=SM` does not use two involutive fixed groups:
the complex-structure involution fixes `U(5)`.  `U(5)` stabilizes the
projective pure-spinor line, whereas `SU(5)` stabilizes a nonzero pure-spinor
representative (equivalently the additional complex-volume datum).  Supplying
that datum is extra reduction data, not the ordinary scalar-free parity being
tested.  The intersection itself and this distinction are described explicitly
by [Krasnov](https://arxiv.org/abs/2209.05088).

In the standard branching

`16 = 10_{-1} + 5bar_3 + 1_{-5}`

under `SU(5) x U(1)_X`, `N^c` is the charged singlet.  Its bilinear has
`X=-10` and is forbidden.  This is exactly the extra factor found in explicit
orbifold breaking, where two operations leave `SM x U(1)_X`; see
[Hall, Nomura, Okui and Smith](https://arxiv.org/abs/hep-ph/0108071).

There are also non-fixed-locus coincidence constraints that isolate the SM from
three `Spin(10)` representation actions, for example
[Furey](https://arxiv.org/abs/2312.14207).  They are a different successor
datum, not a counterexample to this fixed-algebra result.

**Verdict:** `Spin(10)` contains precisely the desired chiral family, but in
the stated SM-pointwise adjoint-involution class it does not remove the charge
that forbids its Majorana bilinear.

## 5. `E6`: a conditional Real route, not yet built

The complex `27` is attractive because

`27 = 16_1 + 10_{-2} + 1_4`

under `Spin(10) x U(1)_psi`; hence it contains the chiral `16` and `N^c`.
Standard branching rules are tabulated by
[Slansky](https://doi.org/10.1016/0370-1573(81)90092-2),
and an orbifold analysis of `27` zero modes is given by
[Kawamura and Miura](https://arxiv.org/abs/1301.7469).

However, the two rank-reducing involutions are outer.  More precisely, pulling
the `27` representation back by either outer automorphism gives `27bar`; there
is no complex-linear endomorphism of one `27` that implements this action.  At
the highest-weight level, the nontrivial `E6` diagram automorphism exchanges the
two minuscule nodes carrying `27` and `27bar`.
Consistently, on their fixed groups,

- `27|F4 = 26+1`, a self-conjugate representation; and
- `27|Sp(4)` is the self-conjugate 27-dimensional representation.

The registered physical `27|SM` is not self-conjugate: it contains the quark
doublet `(3,2)_{1/6}` without its conjugate `(3bar,2)_{-1/6}`.  Therefore neither
rank-reducing outer fixed algebra can realize that same embedded SM action by
ordinary complex-linear restriction on one chiral `27`.  A boundary use of the
outer involution would need an anti-linear spacetime/charge-conjugation lift, or
a `27+27bar` enlargement.  The former is exactly the Real-domain theorem still
missing; the latter starts from vectorlike parent matter.  Neither option is
validated merely by the fixed-algebra classification.

For completeness, Kollross classifies every pair of commuting exceptional
involutions.  The common fixed algebras for `E6` are

`so(6)+u(1)`, `sp(2)+sp(2)`, `sp(3)+sp(1)`,
`su(3)+su(3)+u(1)^2`, `su(4)+sp(1)^2+u(1)`,
`su(5)+u(1)^2`, `so(8)+u(1)^2`, and `so(9)`.

Their dimensions are `16,20,24,18,22,26,30,36`; none is the SM.  The
inner-only cases retain rank six.  Moreover `N^c` has nonzero `psi` and `chi`
charges before an exact-SM reduction, so `N^cN^c` is not invariant under the
usual rank-preserving remnants.

There is also a rank obstruction for **any number** of inner parities that fix
the registered SM pointwise, whether or not they commute.  Let `T_SM` be its
rank-four torus.  The
adjoint branching has one pair of roots of `E6` with zero `T_SM` weight.  Hence
the torus centralizer has Lie algebra

`c_e6(T_SM) = su(2)_E + u(1)^5`.

If an inner automorphism fixes the SM pointwise, its implementing element lies
in `C_E6(T_SM)` and therefore commutes with the five-dimensional centre of that
centralizer.  Four centre directions are `T_SM`; the fifth is the independent
`u(1)_V` direction described below.  Thus every such parity fixes `u(1)_V`
pointwise, and an arbitrary all-inner intersection cannot be exactly the SM.
This is the `E6` analogue of the `Spin(10)` extra-charge obstruction.  The
zero-root count and identification of `V` are branching inputs, not outputs of
the finite Python check.

That common direction is not harmless for the Majorana term.  In the standard
physical embedding and the useful
chain `E6 superset SU(6) x SU(2)_E`, one has

`27=(15,1)+(6bar,2)`,

and under `SU(6) -> SU(5) x U(1)_V`,

`6bar=5bar_-1+1_5`.

The two SM-singlet candidates (`N^c` and the extra singlet) therefore sit in an
`SU(2)_E` doublet with `V=5`.  The bilinear `N^cN^c` has `V=10` in this
convention and remains forbidden while the common `u(1)_V` survives.  Adding a
multiple of hypercharge to the complementary generator does not change this
conclusion because `Y(N^c)=0`.

Combining this with the outer-representation argument gives a negative
statement for ordinary involutions that preserve the registered physical SM
embedding pointwise and use one `27` with an ordinary complex-linear matter
action:

- inner involutions have a common extra `u(1)`; and
- outer involutions cannot implement that same chiral `27` embedding by
  ordinary complex-linear restriction.

This does **not** classify gauge-only intersections of three or more outer
involutions (commuting or not) with a different SM embedding.  Such a route
would have to derive a chiral zero-mode subspace from a self-conjugate full
restriction by an anti-linear spacetime lift.  It cannot inherit the present
`27` matter assignment by assertion.

**Verdict:** `E6` remains a legitimate but sharply conditional
**beyond-class** target among the three groups screened.  The screen neither
constructs it nor proves it unique.  Its next test is not phenomenology; it is
an explicit common-fixed-algebra plus Real fermion-domain and
chiral-eigenspectrum construction.

## 6. `E8`: gauge room without an ordinary chirality mechanism

The two involution fixed algebras of compact `E8` are `so(16)` and
`e7+su(2)`, both rank eight.  For two commuting involutions, the complete
common-fixed list is

`so(8)+so(8)`, `su(8)+u(1)`, `so(12)+su(2)+su(2)`,
and `e6+u(1)^2`,

of dimensions `56,64,72,80`.  Thus neither a single involution nor an ordinary
commuting pair gives the SM.

No conclusion about three or more commuting involutions follows from that
pair table.  The tempting argument that every finite commuting family lies in
one maximal torus is false for finite abelian subgroups of compact groups.
`E8` has non-toral elementary abelian `2`-subgroups, explicitly classified by
[Yu](https://arxiv.org/abs/1108.2398).  Such higher-rank commuting families,
as well as noncommuting parities, could have smaller common fixed algebras and
remain outside this screen.  No exact-SM example has been supplied.

The familiar branching

`248 = (78,1)+(1,8)+(27,3)+(27bar,3bar)`

under `E6 x SU(3)` contains `N^c`-bearing `27`s, but it contains their
conjugates with equal multiplicity.  More generally `E8` has no complex
irreducible representations.  If bulk matter is taken in the real `248` (or
another real `E8` representation) and a real-linear parity fixes the surviving
SM pointwise, each of its real eigenspaces is a self-conjugate SM
representation.  Intersections of such eigenspaces therefore do not by
themselves produce the complex chiral content of one SM family.  This is the
precise chirality statement used here; it is not a no-go for index or flux
mechanisms.  The self-conjugacy obstruction in attempts to put chiral matter
directly inside `E8` is discussed in a broader setting by
[Distler and Garibaldi](https://arxiv.org/abs/0905.2658).

A flux, index, asymmetric orbifold, singular defect or specified compactification
could change this conclusion.  Those are additional dynamical/topological
ingredients.  In particular, the words "`E8/K3`" do not supply an index,
bundle, chirality count or Majorana boundary condition, and this audit makes
no such claim.

**Verdict:** no single or commuting-pair `E8` route is immediate.  A
higher-rank parity construction remains unscreened, but it would still need an
independently defined chirality-generating geometry.  That makes it a less
direct target for the present two-domain model than the conditional `E6` test;
this last comparison is a programme judgement, not a classification theorem.

## 7. Permission is still not activation

If some future corner really has local algebra exactly

`su(3)_c + su(2)_L + u(1)_Y`,

then `N^c=(1,1)_0`, so `N^cN^c` is locally gauge invariant without a charged
scalar.  This would pass the **permission** gate.  It would not determine

- whether the boundary trace of `N^c` is nonzero;
- which anti-linear/Real maximal-isotropic condition is selected;
- whether its family matrix has rank three;
- its phases, magnitude or high scale; or
- its localized anomaly, inflow and relative Pfaffian orientation.

The existing family `Z3` already permits a continuous two-phase symmetric
boundary family.  Enlarging the gauge parent does not remove that activation
freedom unless a new geometric theorem does so.  A declaration such as
"choose the nonzero Majorana sign" would remain matched boundary data.

## 8. Focused next target and falsifier

Within the present programme priorities, a deliberately small test of the
conditional `E6` route is:

1. specify two or more actual geometric involutions and compute their common
   fixed algebra, requiring an exact SM Lie algebra and explicitly stating
   whether its embedding differs from the current physical one;
2. construct the anti-linear lift on the registered five-dimensional
   fermion/Nambu module and prove its square and Green-form sign;
3. compute the common parity eigenspectrum from scratch and demand one chiral
   SM family plus a nonzero `N^c` trace, with no mirror family;
4. classify all gauge-, triality- and deck-equivariant maximal-isotropic
   `N^c` boundary conditions and ask whether geometry leaves one discrete,
   nontrivial choice; and
5. only then test localized anomalies, the graph Pfaffian and Wilson-Higgs
   insulation.

Any specified candidate is falsified immediately if item 1 or 2 fails.  Passing
items 1--3 would establish permission, not activation.  Failure to make item 4
discrete would mean the Majorana tensor remains an EFT input for that candidate.

No Wilson minimum, observed mass, fitted coefficient or scalar expectation
value enters this screen.  Gate 761B remains closed.

Executable check:
`GATE761B_ENLARGED_PARENT_INVOLUTION_SCREEN_CERTIFICATE.py`.
