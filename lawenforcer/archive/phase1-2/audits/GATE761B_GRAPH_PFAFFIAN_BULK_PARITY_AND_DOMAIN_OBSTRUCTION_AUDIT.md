# Gate 761B graph-Pfaffian bulk-parity and domain-obstruction audit

**Date:** 2026-09-01  
**Status:** noncanonical successor theorem and sharp obstruction; no canonical
or frozen file changed  
**Rule:** inherited three-family doubled graph representation only; no
spectator, eta branch, Chern--Simons counterterm, domain twist or fitted phase
is selected  
**Companion certificate:**
`audits/GATE761B_GRAPH_PFAFFIAN_BULK_PARITY_AND_DOMAIN_OBSTRUCTION_CERTIFICATE.py`

## 1. Hard verdict

There is a genuine additional theorem, but it stops one layer short of the
physical graph Pfaffian.

For a closed six-dimensional **pure custodial** mapping-torus sector,

\[
 \Omega^{\rm Spin}_6\!\left(B(USp(4)\times\mathbb Z_3)\right)_{(2)}
 \cong \mathbb Z_2.                                           \tag{1}
\]

One `USp(4)` fundamental detects its generator.  The declared long-edge
spectrum contains

\[
 3\,[\dim(\mathbf3_c)+\dim(\mathbf1_c)]=3(3+1)=12             \tag{2}
\]

fundamentals, so its character is `12 mod 2 = 0`.  The independent triality
factor cannot change this sign because `BZ3` has no positive-degree
two-primary homology.  The two high-edge weak factors likewise see twelve
doublets each and have zero representation parity.

Thus

\[
 \boxed{\text{the inherited representation has no intrinsic pure-custodial
 closed-bulk mod-two obstruction.}}                            \tag{3}
\]

But (3) does **not** evaluate the relative/cornered graph index.  A graph
domain supplies extra topological information, measured by relative spectral
flow or a Maslov/corner term.  Two Lagrangian domain loops can have identical
endpoint subspaces and identical gauge/triality representations while their
mod-two indices differ.  The present Card contains only opaque domain and
orientation identifiers, so it does not select between them.

The final result is therefore

\[
 \boxed{\text{bulk representation parity: ZERO; full graph Pfaffian sign:
 NOT EVALUABLE.}}                                               \tag{4}
\]

This is stronger than merely saying that an operator has not been written:
the certificate exhibits the precise residual `Z2` datum which endpoint
anomaly cancellation and the twelve-fundamental count cannot determine.

| layer | verdict |
|---|---|
| all-bundle four-dimensional endpoint gauge--triality character | **ZERO**, unchanged from the faithful-quotient theorem |
| pure `Z3` contribution to a Pfaffian sign | **IMPOSSIBLE** |
| closed pure-`USp(4)` six-dimensional bulk character of the twelve long fundamentals | **ZERO** |
| high-edge `SU(2)_L` and `SU(2)_R` representation parities | **ZERO** |
| topology-general closing section on every long quotient bundle | **NOT DEFINED** |
| relative graph-domain/Maslov contribution | **NOT DEFINED and not fixed by representation data** |
| regulator/corner contribution | **NOT DEFINED** |
| complete five-dimensional eta representative | **NOT EVALUABLE** |
| complete graph Pfaffian orientation | **NOT EVALUABLE** |

## 2. The degree-six custodial bordism calculation

Write `Sp(2)=USp(4)=Spin(5)`.  Through degree six its classifying space has

\[
 H_p(BSp(2);\mathbb Z)=
 \begin{cases}\mathbb Z,&p=0,4,\\0,&0<p\leq6,\ p\neq4,
 \end{cases}                                                   \tag{5}
\]

and the same pattern with `Z2` coefficients.  The low spin-bordism
coefficients are

\[
 \Omega_q^{\rm Spin}(pt)=
 (\mathbb Z,\mathbb Z_2,\mathbb Z_2,0,\mathbb Z,0,0),
 \qquad 0\leq q\leq6.                                         \tag{6}
\]

In the homological Atiyah--Hirzebruch spectral sequence

\[
 E^2_{p,q}=H_p(BSp(2);\Omega_q^{\rm Spin}(pt)),               \tag{7}
\]

the sole nonzero term with `p+q=6` is

\[
 E^2_{4,2}=H_4(BSp(2);\mathbb Z_2)=\mathbb Z_2.               \tag{8}
\]

There is no `H_6` source for an incoming `d2`; all possible higher incoming
and outgoing groups vanish in this range.  Hence (8) survives and gives the
two-primary group in (1).  This agrees with the low-dimensional bordism table
in [Garcia-Etxebarria--Montero](https://arxiv.org/abs/1808.00009).

A geometric generator is the product of an Arf-one spin surface with a unit
`Sp(2)` instanton on `S4`.  With `2T(fund)=1`, the four-dimensional fundamental
Dirac index on that instanton is one.  The product formula therefore makes one
fundamental evaluate the generator as one mod two.  Additivity gives

\[
 \operatorname{ind}_2(12\,\mathbf4)=12=0\pmod2.               \tag{9}
\]

This is a statement about the physical undoubled multiplicity already.  The
particle--hole/Nambu completion cannot turn an even character into an odd one.

At the prime two, `BZ3` is homologically invisible.  Equivalently,
`Hom(Z3,Z2)=0`.  Consequently adjoining the split particle-triality bundle
does not alter (8)--(9).  This does not say that an arbitrary complex eta
phase is insensitive to odd-primary data; it says specifically that `Z3`
cannot create the Pfaffian **sign** under investigation.

The same AHSS argument applies to each high-edge `SU(2)`.  Each sees
`3 x 4=12` doublets, so its analogous character is also zero.  These results
complete the **pure simple-factor** representation-parity ledger; no further
such multiplicity sum can decide the graph sign.

## 3. Exact scope of the zero theorem

Equation (9) closes the intrinsic closed-bulk class generated by the
custodial Wilson carrier.  It is the strongest conclusion that is independent
of a graph domain.

Mixed degree-six two-primary classes involving simultaneous `SU(3)_c`,
`U(1)_X` or endpoint-`H` backgrounds were **not** computed by the
pure-custodial AHSS slice above.  Their character remains part of the
topology-general all-bundle graph problem; the twelve-fundamental count must
not be read as a theorem about those mixed classes.

It is not yet an all-bundle Wilson theorem.  The explicit flat closing map

\[
 C_H(y)=\exp[-\pi(y/L)\Gamma_4\Gamma_5]                       \tag{10}
\]

uses one fixed `Spin(5)/Spin(4)` direction.  On a nontrivial principal
`G_H` bundle this must be promoted to a global associated-bundle reduction or
section.  The faithful junction category admits all `H x Z3` bundles, but it
does not supply such a long-edge section on each extension.  Until it does,
some topology-general Wilson mapping tori are not objects on which either
(9) or a graph index can be evaluated.

Nor does a closed-bulk bordism computation include boundary conditions.  The
physical six-dimensional object is obtained from two five-dimensional edge
cylinders meeting at a junction and carrying far faces and corners.  Its
index is a relative/cornered index, not simply the value of the absolute
character (9).

## 4. Why the domain contribution is logically independent

For a first-order operator, its self-adjoint boundary condition is a
Lagrangian subspace of the Green trace space.  Let a minimal real trace plane
have symplectic matrix

\[
 J=\begin{pmatrix}0&-1\\1&0\end{pmatrix}.                     \tag{11}
\]

Consider the two loops

\[
 L_t^{(0)}=\operatorname{span}(1,0),
 \qquad
 L_t^{(1)}=\operatorname{span}(\cos\pi t,\sin\pi t),
 \quad 0\leq t\leq1.                                         \tag{12}
\]

Both are Lagrangian and both have exactly the same endpoint **subspace**,
because the vectors at `t=0` and `t=1` differ only by a sign.  Nevertheless,
the first loop has Maslov parity zero and the second is the generator of
`pi_1(RP1)=Z`, with parity one.

The same distinction has an elementary spectral-flow realization.  For

\[
 D_\alpha=-i{d\over dx},\qquad
 f(1)=e^{i\alpha}f(0),                                        \tag{13}
\]

take `alpha` from a small positive `epsilon` to
`2 pi + epsilon`.  The endpoint domain is identical, but exactly one
eigenvalue `2 pi n + alpha` crosses zero.  The constant-domain loop has zero
crossings.  Thus identical endpoint algebra and representation labels do not
fix mod-two spectral flow.

The witness (12)--(13) is not being proposed as the physical graph domain.
It proves data insufficiency.  It can be embedded in one gauge- and
triality-neutral real trace plane while the orthogonal complement remains
fixed.  The inherited neutral Majorana sector contains such singlet slots,
and its family tensors are general; neither gauge symmetry nor particle
triality forces this residual parity to occur in an even multiplet.

After an actual graph realization is chosen, a gluing theorem schematically
has the form

\[
 \operatorname{ind}_2(\mathscr B_{\widehat C})
 =\operatorname{ind}_{2,\rm bulk}
  +\mu_2(\mathcal L_\theta,\widehat C)
  +\kappa_{\partial,\corner,\mathcal R}
 \pmod2,                                                       \tag{14}
\]

where the precise terms depend on the chosen product collars, boundary
operators and tamings.  Equation (9) sets the first, pure-custodial term to
zero.  It supplies no value for the other two.  Eta invariants on manifolds
with boundary live in determinant lines and depend on boundary data, as in
[Dai--Freed](https://arxiv.org/abs/hep-th/9405012); families with noninvertible
boundary operators require a spectral section/taming
([Prokhorova](https://arxiv.org/abs/2008.04672)), and cornered families carry
additional gluing data ([Bunke](https://arxiv.org/abs/math/0201112)).

## 5. Why three families do not finish the proof

Three families perform two important jobs already:

1. they cancel the refined odd-primary endpoint particle-triality anomaly;
2. together with colour plus the lepton slot they give twelve custodial
   fundamentals and therefore zero pure-custodial mod-two character.

They do not replicate every allowed junction condition three times.  The
Card permits general family kinetic, bridge and symmetric Majorana matrices.
Once those matrices mix and split family directions, there is no exact family
symmetry forcing a relative domain crossing or corner kernel to have
multiplicity three, twelve or any other even number.  Hence the successful
representation count cannot be applied to an undefined Maslov term.

This is also why `det(-I4)=+1`, Nambu-doubled Real covariance, magnitude
periodicity and an eventual punctured-domain determinant gap are necessary
but not sufficient.  They concern finite endpoint algebra or determinant
magnitude.  The relative Pfaffian orientation is a property of the complete
Fredholm family and its gluing.

## 6. The five-dimensional eta representative remains independent

The inherited covering-group half-level sums are integral and every local
fixed-point anomaly polynomial is zero.  Therefore no fractional parity
anomaly or local Chern--Simons inflow is forced.  This is a pass.

It does not select the integer parity/eta representative of the regulated
five-dimensional determinant.  The current Card stores regulator mass signs,
zero numerical Chern--Simons entries and zero branch integers, but it does not
store the regulator fields and representations which induce those entries or
the faithful-quotient quantization lattice.  A finite-contact smoothing can
also change face/corner eta data unless its gauge-covariant profile and limit
order are fixed.

Consequently the zero representative remains a candidate, not a theorem.  A
nonzero counterterm must not be chosen after seeing the desired baryon result;
the microscopic action and one common regulator must determine it.

## 7. Minimal indispensable completion

The remaining input is not another anomaly charge table.  Before the sign can
be computed, the successor theory must provide:

1. a doubled Hilbert bundle and explicit first-order operators on both edges;
2. signed Green trace maps and one executable maximal-isotropic junction/far
   relation containing every kinetic contact, charged bridge and neutral
   Majorana block;
3. a global Wilson reduction and `2 pi` closing automorphism on every admitted
   bundle object;
4. strong ellipticity/Fredholmness and Riesz continuity of that family;
5. one gauge-, Real- and triality-covariant regulator, including its actual
   representations, multiplicities, mass signs, contact limit and induced
   faithful-quotient eta/CS class;
6. face operators, product collars and regulator-induced spectral
   sections/tamings or kernel Lagrangians at every noninvertible face/corner;
7. generators of the resulting relative graph configuration space on which
   (14) is evaluated.

These data are logically indispensable: the witness (12) gives different
answers when item 2 is changed while all endpoint representation information
is held fixed.

## 8. Consequence for triality and naturalness

The faithful endpoint particle-triality symmetry remains anomaly-free on all
admitted `H x Z3` junction bundles.  Nothing in this audit generates a baryon
operator or calls for a spectator.  But the statement that the complete
five-dimensional graph measure preserves triality, and hence that the
`Delta B=1,2` zero ideal survives the full threshold map, remains conditional
on (14) and the complex eta calculation.

This remainder is structural rather than phenomenological.  No observed
mass, mixing angle, proton bound or Wilson minimum was used, and no new
continuous matching coordinate was introduced.  A domain, global bundle
section and regulator are nevertheless real pieces of a UV theory; calling
them “synthetic” does not derive them.  Retaining a physical contact thickness
would introduce a new continuous UV length and remains disallowed under the
present no-fit route; a controlled zero-thickness regulator limit does not.

## 9. Machine certificate

The companion pure-Python certificate returns
`PASS_SHARP_OBSTRUCTION_CERTIFIED`.  It checks:

- the four declared three-family bulk representations and the three twelve-
  fold parity counts;
- the degree-six `BSp(2)` AHSS ledger and the fundamental product generator;
- the absence of a `Z3 -> Z2` character;
- two Lagrangian loops with identical endpoints and opposite Maslov parity;
- an equivalent `0` versus `1` quasi-periodic spectral-flow witness; and
- the opaque or absent Card fields which prevent selection of the physical
  relative/cornered completion.

It does not compute the physical graph index, choose a domain or select an
eta/Chern--Simons representative.

| file | SHA-256 |
|---|---|
| `audits/GATE761B_GRAPH_PFAFFIAN_BULK_PARITY_AND_DOMAIN_OBSTRUCTION_CERTIFICATE.py` | `70FE7B12B53DAA54C4CECF5682BBE588F3A6E9262FE84FD50833C1C6F7EB5446` |
