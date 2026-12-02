# Gate 761B minimal `E6` outer/Real-corner falsification

Date: 2026-09-01  
Status: **noncanonical negative result for the minimal `E6` Real corner**  
Canonical/frozen files changed: none  
Decision code:
`761B-E6-MINIMAL-Z2-CORNER-NO-SM__Z4-SM-CORNER-WRONG-27-SPECTRUM-AND-NO-ACTIVATION`

## 1. Question and answer

The enlarged-parent screen left one focused question: can the two inequivalent
outer involutions of compact `E6`, supplemented by the smallest possible corner
operation, simultaneously produce

1. the exact faithful Standard-Model group;
2. one chiral family containing `N^c`;
3. a scalar-free Real/Majorana boundary carrier;
4. nonzero discrete Majorana activation rather than permission; and
5. particle triality?

The minimal route does **not** pass all five tests.

| construction | SM gauge group | chiral family from one `27` | scalar-free neutral Real carrier | activation | triality |
|---|---|---|---|---|---|
| commuting outer pair plus a third `K`-generated involution | **fail**; fixed dimensions are `24`, `16` or `10`, never `12` | not reached | algebraic carrier available only on the Nambu double | not reached | not reached |
| same outer pair plus the minimal order-four twist | **pass**; `(SU(2) x U(3))/Z2`, equivalently the faithful SM `/Z6` quotient | **fail**; the `27` is self-conjugate, has a mirror quark doublet and has no `u^c`, `L` or `e^c` | **permission/carrier pass** for its one neutral singlet; the full Green-form boundary domain is not built | **fail**; zero and nonzero contacts remain allowed and no mass scale is selected; the raw `U(1)^2` lift phases are basis-equivalent absent extra flavour data | local Nambu compatibility passes only after importing the registered neutral triality assignment; the physical/global test is not evaluable after the spectrum failure |

Thus the focused `E6` target has produced a useful falsifier rather than a
completion.  Staying with ordinary involutions fails before the exact-SM gate.
Allowing the smallest non-involutive twist repairs the gauge group, but not the
matter family or Majorana activation.  No fitted coefficient, scalar vacuum
expectation value or phenomenological input enters this conclusion.

## 2. The classified outer pair

Let `sigma_I` and `sigma_IV` be commuting outer involutions of the `E I` and
`E IV` types.  Their product is of inner type `E II`, and the common fixed Lie
algebra is

\[
 \mathfrak k=\mathfrak{sp}(1)\oplus\mathfrak{sp}(3),
 \qquad \dim\mathfrak k=3+21=24,
 \qquad \operatorname{rank}\mathfrak k=4.                 \tag{1}
\]

This is the `E I--E II--E IV: C_3+C_1` entry in the complete commuting-pair
classification of
[Kollross](https://arxiv.org/abs/0808.0306).  At the connected group level the
standard form is

\[
 K={Sp(1)\times Sp(3)\over\mathbb Z _2}.                  \tag{2}
\]

The two outer actions exchange `27` and `27bar`.  Their invariant groups are
respectively `Sp(4)/Z2` and `F4`; the restrictions are real, and under the
common group

\[
 27=(1,14)\oplus(2,6)\oplus(1,1).                         \tag{3}
\]

The two outer classes, their invariant groups, `27|F4=26+1`, and their common
`Sp(1) x Sp(3)` subgroup are described explicitly by
[Henning, Lu, Melia and Murayama](https://arxiv.org/abs/2111.04728), section 5.
Equation (3) is then an elementary restriction of their
`27=Lambda^2_0(8)` description: under the common subgroup,
`8=(2,1)+(1,6)`; expanding the exterior square and removing the one overall
symplectic trace gives `(2,6)+(1,14)+(1,1)`.  Thus the exceptional embedding
and outer classes are classification inputs, while the displayed branching
is derived rather than assumed by the finite script.

## 3. Why a third ordinary involution misses the SM

Take the minimal commuting extension generated inside the common group,

\[
 \eta=\operatorname{Ad}_h,\qquad h\in K.                  \tag{4}
\]

Every such `eta` commutes with both outer involutions because they fix `K`
pointwise.  For `eta` itself to be an involution, `h^2` must be central in
`E6`.  But `K` lies in an outer fixed group, while the nontrivial `Z3` centre
of simply connected `E6` is exchanged with its inverse by the outer action.
Consequently `K` meets that centre trivially.  In a lift to
`Sp(1) x Sp(3)`, the two possible square types are therefore

\[
 (h_1^2,h_3^2)=(+1,+1)\quad\hbox{or}\quad(-1,-1),         \tag{5}
\]

where the second pair is the diagonal `Z2` killed in (2).

The fixed algebras are elementary centralizers:

- in the `(+1,+1)` case, preserving the full weak `Sp(1)` gives
  `sp(1)+sp(p)+sp(3-p)`, of dimension `24` for `p=0,3` or `16` for
  `p=1,2`;
- in the `(-1,-1)` case, both factors carry compatible complex structures,
  so the fixed algebra is `u(1)+u(3)`, of dimension `10`.

None is the twelve-dimensional Standard-Model algebra.  In particular, the
tempting operation that preserves the whole first `Sp(1)` and reduces
`Sp(3)` to `U(3)` has square `(1,-1)`, not one of (5).  It is order four in
`E6`, not a third parity.

This is a no-go only for the minimal `K`-generated commuting third involution.
It is not a classification of every exceptional elementary Abelian
two-subgroup or of noncommuting higher corners.

## 4. The nearest relaxation gives the exact faithful SM group

The failed square condition identifies a coefficient-free nearby test.  Let

\[
 t=(1,J_3),\qquad J_3^2=-1\ \hbox{in }Sp(3).               \tag{6}
\]

Then `Ad_t` has order four in `E6`, commutes with the outer pair and has

\[
 K^{\operatorname{Ad}_t}
 ={Sp(1)\times U(3)\over\mathbb Z _2}.                    \tag{7}
\]

This is not merely the correct Lie algebra.  The pullback map

\[
 SU(3)\times SU(2)\times U(1)
 \longrightarrow {SU(2)\times U(3)\over\mathbb Z _2},
 \qquad (A,B,z)\longmapsto[B,zA],                         \tag{8}
\]

has cyclic kernel generated by

\[
 (\omega I_3,-I_2,e^{i\pi/3}),\qquad \omega=e^{2\pi i/3}. \tag{9}
\]

Hence (7) is

\[
 \boxed{H={SU(3)\times SU(2)\times U(1)\over\mathbb Z _6}}. \tag{10}
\]

The price is structural: the third operation is `Z4`, not the desired
involutive fixed defect.  It is nevertheless worth testing because it is the
smallest relaxation and introduces no adjustable number.

## 5. The `27` eigenspectrum fails the chiral-family gate

Normalize the surviving `U(1)` charge as `y=6Y`, with the triplet in the
fundamental `6` carrying `y=+1`.  The exact branchings are

\[
 6=3_{+1}\oplus\bar3_{-1},
 \qquad
 14=8_0\oplus3_{-2}\oplus\bar3_{+2}.                     \tag{11}
\]

Combining (3) and (11),

\[
\begin{split}
27\downarrow H={}&(8,1)_0\oplus(3,1)_{-2}
 \oplus(\bar3,1)_{+2}\\
&\oplus(3,2)_{+1}\oplus(\bar3,2)_{-1}
 \oplus(1,1)_0 .                                         \tag{12}
\end{split}
\]

Every term descends through the `Z6` kernel (9).  The twist eigenspaces are

| eigenvalue of `t` | `H` content | complex dimension |
|---|---|---:|
| `+1` | `(8,1)_0 + (1,1)_0` | 9 |
| `-1` | `(3,1)_{-2} + (bar3,1)_{+2}` | 6 |
| `+i` | `(3,2)_{+1}` | 6 |
| `-i` | `(bar3,2)_{-1}` | 6 |

This spectrum is self-conjugate.  It contains a quark-doublet candidate and
its mirror with equal multiplicity.  More decisively, the entire `27`
contains no `(bar3,1)_{-4}` up antiquark, no `(1,2)_{-3}` lepton doublet and no
`(1,1)_{+6}` charged antilepton.  No choice of intrinsic twist eigenvalue can
create representations absent from (12).

The neutral `(1,1)_0` can be isolated from the octet by the outer parity and
can serve as an `N^c`-like slot.  Therefore a scalar-free singlet bilinear is
locally gauge permitted.  But the same corner does not derive a Standard-Model
family.  Adding separately phased bulk `27`s would still not supply the absent
lepton doublet for this embedding and would in any event introduce chosen
split-multiplet data.

## 6. The minimal Real lift is the canonical Nambu double

There is no complex-linear action of an outer automorphism on one `27`; it
exchanges `27` and `27bar`.  One may describe its action on a single `27` by
an anti-linear intertwiner `c`.  Because both outer-fixed restrictions of the
`27` are of real type,

\[
 c^2=+1.                                                   \tag{13}
\]

The registered five-dimensional spacetime spin map has square `-1`.
Consequently a single-`27` coefficient would give total square `-1`, not the
`+1` Real involution required for the physical fixed real form.  Three family
copies do not repair this: a quaternionic anti-linear map cannot exist on the
odd complex dimension `27 x 3=81`.

A minimal-rank canonical Real carrier is the Nambu display

\[
 \mathcal N=27\oplus\overline{27},\qquad
 j_{E6}=\begin{pmatrix}0&C\\-C&0\end{pmatrix}K,
 \qquad j_{E6}^2=-1,                                     \tag{14}
\]

in an adapted real basis for either outer intertwiner `C`.  Tensoring (14)
with the spacetime map gives square `+1`.  It does **not** double the physical
fermions:

\[
 \dim_{\mathbb R}\operatorname{Fix}(j_{sp}\widehat\otimes j_{E6})
 =4\cdot54=216
 =\dim_{\mathbb R}(S_{5d}\otimes27).                     \tag{15}
\]

Thus the Real algebra itself is not the fatal step.  It supplies a valid
non-doubled carrier.  On that display the outer operation is the separate
linear exchange of `27` and `27bar`; composing it with (14) gives the
corresponding anti-linear outer lift.  This audit checks the squares and degree
count, not the normal-gamma sign or the maximal-isotropic Green-form domain.
Those would still be required had the spectrum passed.  What the carrier does
not supply is the missing chiral eigenspectrum.

## 7. Permission still does not become activation

Let `P` be the regular three-family deck permutation and let `P0` project onto
its invariant vector.  Once one Real lift is available, all

\[
 U(\phi_0,\phi_1)
 =e^{i\phi_0}P_0+e^{i\phi_1}(1-P_0)                       \tag{16}
\]

are symmetric, unitary, commute with `P`, and obey `U\bar U=1`.  Inserting
any of them in the family factor of (14) preserves every gauge and deck
condition used above.  This is a raw `U(1)^2` family of admissible matrix
representatives, but it is not by itself a physical two-torus of boundary
data.  Indeed the deck-commuting unitary change of family basis

\[
 V=e^{-i\phi_0/2}P_0+e^{-i\phi_1/2}(1-P_0)
\]

sends `U` to `V U V^T=1`.  The phases could become relative data only after
some additional fixed flavour tensor selected a basis; this minimal corner
does not provide one.

The activation failure nevertheless remains decisive.  An automorphism
supplies no dimensionful coefficient, and both a zero Majorana contact and
nonzero contacts remain symmetry compatible.  Selecting a nonzero contact,
rank, texture or mass scale would require new boundary or dynamical data.  The
`E6` outer corner therefore gives **permission**, not nonzero activation.

## 8. Triality and anomalies

Particle triality is independent of the `E6` gauge embedding.  This audit
does not derive its charge assignment; it imports the programme's registered
assignment that the `N^c` slot is triality neutral.  On that neutral slot the
triality matrix is simply the identity.  As a more general algebra check, on
a charged particle/conjugate Nambu pair a triality phase acts as

\[
 T_N=\operatorname{diag}(\omega,\bar\omega).
\]

The Nambu map in (14) satisfies `j_E6 T_N j_E6^{-1}=T_N`.  Together with the
imported neutral assignment, this makes the local Majorana slot compatible
with the registered selection rule.  This is only a local algebraic check,
not an `E6` derivation of particle triality.

The candidate has already failed to furnish the registered chiral family, so
there is no physical full-spectrum triality anomaly to evaluate.  In addition,
the `E6` outer operation itself would require its own fixed-point anomaly and
inflow analysis; the primary outer-automorphism analysis above explicitly
notes that this case was not established there.  No unconditional statement
about the relative graph Pfaffian or localized inflow follows.

## 9. Decision and smallest honest successor

The minimal `E6` route should not be promoted as the working dynamics
completion:

- its involution-only version misses the SM;
- its minimal `Z4` repair obtains the exact faithful SM group but gives the
  wrong `27` matter spectrum;
- the canonical Real/Nambu carrier exists without physical doubling, but its
  full Green-form boundary domain is unbuilt; the raw family phases are basis
  removable, while no nonzero contact or scale is forced; and
- only local triality compatibility is established.

The smallest remaining calculation, if `E6` is pursued at all, is **not** a
Majorana fit.  It is an explicit alternative exact-SM embedding (or a genuinely
index-generating non-involutive geometry) whose restricted representation
contains `Q,u^c,d^c,L,e^c,N^c` with net chiral index one.  Only after that passes
would a localized outer-anomaly/inflow and activation calculation be warranted.
Without such an embedding, the economical conclusion is to abandon this
minimal `E6` corner and retain the Majorana datum as an EFT input or take the
Dirac-neutrino branch.

Executable check:
`GATE761B_E6_REAL_CORNER_MINIMAL_FALSIFICATION_CERTIFICATE.py`.
