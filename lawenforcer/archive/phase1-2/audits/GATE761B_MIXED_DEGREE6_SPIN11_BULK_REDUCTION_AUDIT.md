# Gate 761B mixed degree-six Spin(11) bulk-reduction audit

**Date:** 2026-09-01  
**Status:** noncanonical successor theorem; no canonical or frozen file
changed  
**Rule:** inherited two-edge groups, quotient embeddings, three-family
spectrum and Nambu/Real doubling only; no spectator, counterterm, eta branch,
domain twist or fitted coefficient added  
**Companion certificates:**
`audits/GATE761B_MIXED_DEGREE6_SPIN11_BULK_REDUCTION_CERTIFICATE.py` and
`audits/GATE761B_SPIN11_REAL_STRUCTURE_AND_NAMBU_NONDOUBLING_CERTIFICATE.py`  
**Critical qualification:** the complex branching (32=R\oplus\bar R)
alone would prove only a formal doubled statement.  The companion
Real-structure addendum proves separately that the quaternionic (Spin(11))
spinor, paired with the quaternionic spacetime spinor, is the physical Nambu
Real Pfaffian module.  All conclusions below are restricted to its absolute
(\mathbb Z _2) orientation character, not the full complex eta phase.

## 1. Hard verdict

The mixed closed-bulk \(\mathbb Z _2\) Pfaffian-orientation remainder can be
closed without enumerating each colour, abelian and quotient flux separately.

After the already registered particle/conjugate Nambu presentation, one
family on each edge is the restriction of the same quaternionic
`32`-component spinor of `Spin(11)`:

\[
 \begin{aligned}
  32\downarrow Spin(10)&=16\oplus\overline{16},\\
  32\downarrow{Spin(6)\times Spin(5)\over\mathbb Z_2}
   &=(4,4)\oplus(\bar4,4).
 \end{aligned}                                                 \tag{1}
\]

The high and long group maps into `Spin(11)` agree on the common junction
group `H`.  Therefore every compatible two-edge principal-bundle tuple in the
faithful successor category induces a piecewise `Spin(11)` bundle, including
tuples whose `G_H` or `H` factors do not lift to the displayed product covers.
This is an associated-bundle extension used to compute the fermion character;
it does not enlarge the physical gauge group.

The relevant bordism group vanishes:

\[
 \boxed{\Omega^{\rm Spin}_6(BSpin(11))=0.}                    \tag{2}
\]

The independent particle-triality `Z3` factor is invisible at the prime two,
so

\[
 \Omega^{\rm Spin}_6(B(Spin(11)\times\mathbb Z_3))_{(2)}=0.   \tag{3}
\]

Naturality of the coupled Dirac/Pfaffian character now gives

\[
 \boxed{\text{the constructed absolute closed-bulk degree-six
 }\mathbb Z _2\text{ Pfaffian-orientation character is zero}.}               \tag{4}
\]

This includes the mixed `SU(3)_c`, `U(1)_X`, `Spin(5)`, hypercharge/
endpoint-`H` and non-liftable faithful-quotient sectors left outside the
earlier pure-custodial calculation.  A direct product-cover index-polynomial
calculation independently returns even coefficients.

Equation (4) still does **not** orient the physical graph Pfaffian.  The graph
mapping torus has faces and corners.  Its relative index also depends on the
actual Green/jump domain, Wilson closing section, spectral sections/tamings
and regulator.  Those data remain absent.  The exact disposition is

| target | verdict |
|---|---|
| four-dimensional endpoint `H x Z3` anomaly | **ZERO on every admitted bundle**, prior theorem unchanged |
| long product-cover mixed colour--`X` polynomial/parity contribution | **EVEN, directly** |
| long non-liftable `G_H` absolute Real-Pfaffian mixed sign | **ZERO by Spin(11) naturality** |
| high and endpoint-`H` absolute Real-Pfaffian mixed sign | **ZERO by the same extension** |
| mixed gauge--`Z3` contribution to the Real orientation sign | **ABSENT** |
| absolute closed-bulk Real-Pfaffian sign on every constructed graph bundle loop | **ZERO** |
| topology-general Wilson loop itself | **NOT CONSTRUCTED on every bundle; global Wilson reduction still missing** |
| relative graph-domain/Maslov and face/corner index | **NOT EVALUABLE** |
| full complex graph eta phase, including any two-primary phase beyond its Real orientation sign | **NOT EVALUATED HERE** |
| five-dimensional regulator-induced eta/CS representative | **NOT SELECTED** |

## 2. One common Spin(11) representation

Use `Spin(6)=SU(4)` and `Spin(4)=SU(2)_L x SU(2)_R`.  The two edge groups have
the homomorphisms

\[
 G_w={Spin(6)\times Spin(4)\over\mathbb Z_2}
       \longrightarrow Spin(10)\longrightarrow Spin(11),      \tag{5}
\]

\[
 G_H={SU(3)_c\times Spin(5)\times U(1)_x\over\mathbb Z_6}
       \longrightarrow {Spin(6)\times Spin(5)\over\mathbb Z_2}
       \longrightarrow Spin(11).                              \tag{6}
\]

For (6), embed `SU(3) x U(1)_x` into `SU(4)=Spin(6)` by

\[
 (g_3,e^{i\alpha})\longmapsto
 \operatorname{diag}(e^{i\alpha}g_3,e^{-3i\alpha}).           \tag{7}
\]

At the long quotient generator

\[
 (\omega_3,-1,e^{i\pi/3}),                                   \tag{8}
\]

equation (7) is `-I4`.  Paired with the `-1` centre of `Spin(5)`,
this is precisely the diagonal `Z2` killed in (6).  Thus the homomorphism is
defined on the faithful quotient itself, not only on a chosen cover lift.

The physical particle halves are

\[
 \begin{array}{c|c|c}
 \text{edge}&\text{one-family particle half}&\text{dimension}\\ \hline
 w&(4,2,1)\oplus(\bar4,1,2)=16&16\\
 H&(3,4)_1\oplus(1,4)_{-3}=(4,4)&16.
 \end{array}                                                   \tag{9}
\]

Here the physical right-handed high multiplet is written in all-left form in
the first row.  The canonical Nambu presentation adds the conjugate of each
row, giving exactly (1) as a complex representation.  This dimension equality
alone is not an anomaly argument.  Compact `Spin(11)` has quaternionic spinor
`32`; the critical Real-structure addendum constructs its square-minus-one
intertwiner on both branches and proves that, after tensoring with the
registered square-minus-one spacetime intertwiner, the resulting square-plus-
one Real module is exactly the canonical physical Nambu Realification.  Its
fixed real rank is `128`, equal to the underlying-real rank of the undoubled
`4 x 16` complex particle module, rather than an independent doubled field
content.  Three families give three copies of this Real module; the bordism
result below makes its absolute orientation character zero already for one
family.

The intersection of the two ambient subgroups in `Spin(11)` contains

\[
 {Spin(6)\times Spin(4)\over\mathbb Z_2}.                      \tag{10}
\]

The registered junction maps use the same colour--abelian embedding (7), the
same `SU(2)_L`, and the same `T_R^3` torus inside `Spin(4)`.  Hence their
composites to `Spin(11)` agree.  Extending both edge bundles and their
junction isomorphism along (5)--(6) therefore glues them as an associated
`Spin(11)` bundle over the graph.

This construction is functorial.  It applies to non-liftable `G_H` and `H`
bundles because extension of structure group does not require choosing a
product-cover lift.  It also adds no `Spin(11)` connection or gauge boson as a
physical field; it is an anomaly-extension witness, analogous in role to the
continuous witness used in the faithful endpoint theorem.

## 3. The degree-six Spin(11) AHSS

For `n >= 8`, the low homology of `BSpin(n)` needed here is

\[
 \begin{array}{c|rrrrrrrr}
 p&0&1&2&3&4&5&6&7\\ \hline
 H_p(-;\mathbb Z)&\mathbb Z&0&0&0&\mathbb Z&0&\mathbb Z_2&0\\
 H_p(-;\mathbb Z_2)&\mathbb Z_2&0&0&0&\mathbb Z_2&0&\mathbb Z_2&\mathbb Z_2.
 \end{array}                                                   \tag{11}
\]

Together with

\[
 \Omega_q^{\rm Spin}(pt)=
 (\mathbb Z,\mathbb Z_2,\mathbb Z_2,0,\mathbb Z,0,0),
 \quad0\leq q\leq6,                                          \tag{12}
\]

the only nonzero `E2` terms of total degree six are

\[
 E^2_{6,0}=\mathbb Z_2,
 \qquad E^2_{4,2}=\mathbb Z_2.                                \tag{13}
\]

Let `w4,w6` denote the generators of the corresponding mod-two cohomology.
The spin AHSS differentials are dual to `Sq2`, with reduction modulo two on
the integral row, and

\[
 \operatorname{Sq}^2w_4=w_6.                                 \tag{14}
\]

The reduction `H_6(-;Z)->H_6(-;Z2)` is an isomorphism.  Therefore both

\[
 d_2:E^2_{6,0}\longrightarrow E^2_{4,1},
 \qquad
 d_2:E^2_{6,1}\longrightarrow E^2_{4,2}                      \tag{15}
\]

have rank one.  The first kills `E^2_{6,0}` and the second kills the only
other total-six class `E^2_{4,2}`.  No total-six term survives, proving (2).

The homology table, differential formula and (14) are the same ingredients
used in the `Spin(n)` computation of
[Garcia-Etxebarria--Montero](https://arxiv.org/abs/1808.00009), section 3.6.3.
Their published discussion uses the first differential to obtain the
degree-five anomaly result; applying both displayed `d2` maps to the adjacent
total-degree-six diagonal gives (2).

## 4. Why `Z3` produces no mixed sign

For a finite group of odd order, positive-degree homology with two-local or
`Z2` coefficients vanishes.  Hence

\[
 B(Spin(11)\times\mathbb Z_3)_{(2)}\simeq BSpin(11)_{(2)},     \tag{16}
\]

which proves (3).  In elementary terms, there is no nonzero homomorphism
`Z3 -> Z2`.

This also rules out a hidden **mixed mod-two orientation** class made from
colour or hypercharge flux together with the split finite background: after
extending the gauge bundle to `Spin(11)`, the odd-order factor cannot add a
mod-two AHSS generator.

Equation (16) is deliberately limited to the Real Pfaffian orientation sign.
It does not compute the complex eta phase of a five-dimensional graph
regulator, including a possible order-two or order-three phase.  The
four-dimensional endpoint
gauge--triality character is already zero on all bundles by the faithful-
quotient theorem; the corresponding full graph eta phase still belongs to
the relative calculation.

## 5. Direct mixed product-cover cross-check

The abstract extension can be checked against the explicit long particle
half

\[
 R_H=(3,4)_1\oplus(1,4)_{-3},                                \tag{17}
\]

with integer `x=6X`, `2T(fund)=1` and `A(3)=1`.  The raw
six-dimensional index coefficients for one family are

| invariant | coefficient | mod two |
|---|---:|---:|
| `SU(3)^3` | `4` | `0` |
| `x SU(3)^2` | `4` | `0` |
| `x Spin(5)^2` | `3(1)+1(-3)=0` | `0` |
| `x grav^2` | `12(1)+4(-3)=0` | `0` |
| `x^3` | `12(1)^3+4(-3)^3=-96` | `0` |

`Spin(5)` has no cubic invariant.  Thus every displayed mixed polynomial
coefficient is even already per physical family; combined with the separate
even pure-`Spin(5)` parity count, the product-cover mod-two orientation checks
pass.
For three families, the parity-anomaly half-levels are

\[
 (k_{SU3^3},k_{xSU3^2},k_{xSpin5^2},k_{x\,grav^2},k_{x^3})
 =(6,6,0,0,-144),                                             \tag{18}
\]

exactly reproducing the registered cover ledger.  All are integral, so no
fractional parity obstruction is present.

The cover calculation alone would not control fractional characteristic
classes on non-liftable quotient bundles.  Equations (5)--(15) are what make
the mod-two orientation result quotient-safe: the associated physical
spacetime--internal Real Pfaffian module is the restriction of the
quaternionic `Spin(11)` spinor module, and its degree-six Real orientation
character factors through the zero bordism group.  This sentence does not
assert that the complete complex eta character is zero.

## 6. Endpoint `H` and hypercharge

For completeness, one all-left endpoint family including `N^c` gives

\[
 A_{SU3^3}=A_{ySU3^2}=A_{ySU2^2}
 =A_{y\,grav^2}=A_{y^3}=0,
 \qquad y=6Y.                                                  \tag{19}
\]

The certificate recomputes every sum.  There are four weak doublets per
family and hence twelve for three families.  More globally,

\[
 H\longrightarrow Spin(10)\longrightarrow Spin(11),
 \qquad 16\oplus\bar{16}=32,                                 \tag{20}
\]

so the physical Nambu Real-Pfaffian degree-six orientation restriction on
arbitrary, possibly non-liftable endpoint-`H` bundles is already included in
(4).

This must not be confused with the four-dimensional endpoint anomaly, whose
mapping tori are five-dimensional.  That independent problem was previously
closed by the exact `H x Z3` splitting, the anomaly-free integer `U(1)_q`
witness and `Omega_5=0`.  Equation (20) says that no new degree-six absolute
Real-orientation **bulk** obstruction appears when the endpoint data are
embedded in the graph family.

## 7. What remains relative and cannot be inferred from (4)

The physical mapping torus is not closed and boundaryless.  It contains both
far faces, the shared junction and their products with the Wilson circle.
Once a complete operator is supplied, its sign has the schematic gluing form

\[
 \operatorname{ind}_2(\mathscr B_{\widehat C})
 =\underbrace{\operatorname{ind}_{2,\rm abs}}_{0\text{ by (4)}}
  +\mu_2(\mathcal L_\theta,\widehat C)
  +\kappa_{\partial,\corner,\mathcal R}
 \pmod2.                                                       \tag{21}
\]

The earlier domain-obstruction audit exhibited two endpoint-identical
Lagrangian loops with Maslov parities zero and one.  Thus vanishing of the
absolute term cannot determine the other terms in (21).

The following remain indispensable:

1. the executable doubled first-order graph operator, signed Green traces
   and maximal-isotropic junction/far domain containing every bridge and the
   Majorana contact;
2. a global `Spin(5)/Spin(4)` Wilson direction and `2 pi` closing
   automorphism on every admitted bundle, rather than only the flat liftable
   slice;
3. strong ellipticity/Fredholmness and Riesz continuity;
4. one physical regulator representation and contact limit which induces the
   faithful-quotient eta/Chern--Simons representative;
5. face operators, product collars and regulator-induced spectral sections,
   tamings or kernel Lagrangians, including their corner/Maslov gluing;
6. generators of the resulting relative graph configuration space.

Without item 2 some topology-general Wilson mapping tori are not even
defined.  Without items 1 and 4--5, the last two terms of (21) have no value.
No absolute bordism calculation can supply them.

The five-dimensional complex eta phase is also stricter than the mod-two
sign.  Integral cover half-levels prove that no fractional anomaly forces an
inflow term, but an actual regulator must still select the integer/torsion
representative on the faithful quotient.  The stored zero numbers are
placeholders, not a derivation, and no counterterm has been chosen here.

## 8. Triality, baryon operators and naturalness

The new result removes a genuine possible failure mode: neither a pure nor a
mixed degree-six **absolute Real-orientation** class of the registered
physical Pfaffian module can flip its bulk sign.  In particular, colour,
`U(1)_X`, hypercharge and non-liftable quotient flux do not reopen a hidden
bulk mod-two anomaly.

Full graph particle triality remains conditional on the relative terms in
(21) and on the common complex eta prescription.  Nothing found here
generates a `Delta B=1,2` operator, forces a spectator, or licenses a
triality-restoring invertible phase.  If a completed microscopic domain has a
nonzero relative sign, it must be accepted as a failure or be repaired by a
new independently derived UV sector; it may not be cancelled after the fact.

The theorem is no-fit.  It uses only existing group homomorphisms,
representations and family multiplicities.  `Spin(11)` is not proposed as a
new fitted unification group: it is the smallest already available common
Clifford extension of the physical Nambu Real modules and is used only to
evaluate their absolute orientation character.  No measured mass, mixing
angle, proton
bound, Wilson minimum or continuous matching coordinate enters.

## 9. Machine certificate and provenance

The mixed pure-Python certificate returns
`PASS_CLOSED_BULK_REDUCTION_RELATIVE_OPEN`.  The critical Real-structure
certificate returns
`PASS_REAL_PFAFFIAN_MODULE_NOT_SQUARED_DETERMINANT`.  Together they check:

- the four registered edge representations, three-family multiplicities and
  both `16 + conjugate(16) = 32` complex branchings;
- the quaternionic reality type of the compact-`Spin(11)` spinor, its
  restricted high/long intertwiners, and equality of the resulting full Real
  module with the physical canonical Nambu Realification;
- the real, complex and quaternionic rank ledger and the identity
  `Pf([[0,D],[-D^T,0]]) = +/- det(D)`, including a negative check against
  `det(D) det(conjugate(D))`;
- the undoubled 12-fundamental parity count, without using the formal complex
  Nambu multiplicity 24;
- descent of the high `Z2` and long `Z6` kernels through their diagonal
  centres, plus recovery of the common all-left junction hypercharges;
- the direct mixed colour--`X` index coefficients and the registered
  three-family half-levels;
- the complete one-family endpoint-`H` local anomaly vector and twelve-
  doublet parity;
- both rank-one `d2` maps which prove (2);
- the absence of a mod-two Real-orientation contribution from `Z3`; and
- the still-opaque or absent relative graph, corner and regulator fields in
  Card A.

It does not assign the relative index, construct the topology-general Wilson
loop or choose an eta/CS representative.

| file | SHA-256 |
|---|---|
| `audits/GATE761B_MIXED_DEGREE6_SPIN11_BULK_REDUCTION_CERTIFICATE.py` | `EC4703C19B0DB09383F54CC3B503351F062B23A27BCA6765656930A7DC4EF70D` |
| `audits/GATE761B_SPIN11_REAL_STRUCTURE_AND_NAMBU_NONDOUBLING_CERTIFICATE.py` | `CA00C6A478384569B1F4F3A281220807150384371E309BEE3F10378F65BDF623` |
| `audits/GATE761B_SPIN11_REAL_STRUCTURE_AND_NAMBU_NONDOUBLING_AUDIT.md` | `859120CFD7E7CFFCE4AC5C236F5BB2CFAA53E2EE2F450A125FE6FA0A497F1442` |
| `audits/GATE761B_FAITHFUL_JOINT_QUOTIENT_SPLITTING_AND_ETA_REDUCTION_AUDIT.md` | `1B1E8E4E4EACD71EDBD031D44A028A432B8F64172571AB641B5A98D0D81628D0` |
| `audits/GATE761B_WILSON_CLOSING_AND_GRAPH_PFAFFIAN_MINIMAL_DATA_AUDIT.md` | `D31BE1531BDB0C5EDDCE067129B9386E9E5361528B0637419C1C9D774A7E2342` |
| `audits/GATE761B_GRAPH_PFAFFIAN_BULK_PARITY_AND_DOMAIN_OBSTRUCTION_AUDIT.md` | `F6DF0CA60AA6EEEE1843D2D2DBDA0CCE49EBB051F0F4F07CF1C7E2C6F567D41F` |
