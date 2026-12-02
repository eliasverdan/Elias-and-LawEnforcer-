# Gate 761A broken-sector \(F_{\mu5}\) boundary-cohomology audit

**Date:** 2026-09-01  
**Scope:** broken-generator sectors of the two-domain gauge card, including
the long \(Spin(5)/Spin(4)\) Wilson-Higgs four and the charged/neutral
singlets  
**Canonical effect:** none

## Decision

The normal ledger admits a large reduction, but **not wholesale deletion**.

For a broken generator, \(A_\mu\) is Dirichlet while \(A_5\) has the
complementary boundary condition.  The boundary combination

\[
 {\cal F}_\mu^{\hat a}
 :=F_{\mu5}^{\hat a}|_J
 =D_\mu(A_5^{\hat a}|_J)-\partial_5A_\mu^{\hat a}|_J+\cdots
\]

is a genuine background-BRST covariant.  Neither term on the right is
separately invariant.  Consequently an \(H\)-invariant quadratic form
\({\cal F}^\dagger Z{\cal F}\) is an allowed boundary-cohomology class.

The decisive consequences are:

1. the two long-edge Higgs entries, one at \(J\) and one at \(b_H\),
   contribute to the Wilson-Higgs wave-function residue; for the constant
   zero mode only their sum with the bulk normalization appears;
2. the charged and broken-neutral singlet matrices affect only massive
   towers, but they are threshold/mixing data rather than equations-of-motion
   zeros in a full KK engine;
3. at leading light-field EFT order those heavy blocks may be integrated out
   and replaced by ordinary local threshold operators;
4. the separation of \({\cal F}\) into an \(A_5\) kinetic piece and a normal
   \(A_\mu\) jet is field-redefinition/gauge-scheme data; only the complete
   covariant or its matched physical response is meaningful; and
5. the nonzero charged and neutral off-diagonal edge entries are genuine
   junction bridges.  They do not couple directly to the Higgs four at
   quadratic order, but every finite-width gauge-covariant realization uses
   extra transport/phase-space data and can become Higgs sensitive.

Thus the simple verdict is

\[
 \boxed{\text{BROKEN }F_{\mu5}\text{ LEDGER: PARTIAL REDUCTION ONLY}.}
\]

A light 4D card needs one matched Wilson-Higgs kinetic combination.  A full
five-dimensional pole/residue engine needs additional heavy-sector response
data or a UV defect.  Calling every broken-sector coefficient redundant
would remove a physical Higgs residue and is not licensed.

## 1. Broken-sector inventory

Gate 758 gives, at \(J\),

\[
 A_\mu^{\mathfrak h^\perp}=D,\qquad
 A_5^{\mathfrak h^\perp}=N.
\]

The short broken algebra has real dimension nine: one complex leptoquark
triplet, one complex charged singlet and one real neutral singlet.  The long
broken algebra at \(J\) has one complex charged singlet, one real neutral
singlet and the four real \(Spin(5)/Spin(4)\) components, equivalently one
complex Standard-Model Higgs doublet.

| Card sector | boundary multiplicity | \(A_5\) zero mode? | quadratic status |
|---|---:|---:|---|
| short leptoquark \((3,1)_{2/3}\) | 1 complex short copy | no: \(DN\) for \(A_5\) in far-to-\(J\) order | heavy response |
| charged singlet \((1,1)_1\) | short + long | no on either edge | Hermitian \(2\times2\) heavy response |
| broken neutral singlet | short + long | no on either edge | real-symmetric \(2\times2\) heavy response |
| long Higgs \((1,2)_{1/2}\) at \(J\) | 1 long copy | yes: \(NN\) | Wilson-Higgs kinetic residue |
| long Higgs at \(b_H\) | the same long copy | yes | Wilson-Higgs kinetic residue |

At \(b_w\) the full Pati--Salam algebra is preserved, and at \(b_H\) the
\(SU(3)_c\times Spin(4)\times U(1)_X\) algebra is preserved.  Their seven
preserved-generator \(F_{\mu5}\) entries have the opposite orbifold parity
and vanish on the strict separated Neumann/Dirichlet domain.  In a
perturbative thin-brane scheme they are odd--odd/regulator data, not broken
\(A_5\) wave-function coefficients.  The sole far-end broken entry is the
long Higgs coefficient.

## 2. Linearized background BRST calculation

Let \(c^{\hat a}\) be the ghost for a broken generator.  The compatible
boundary conditions give

\[
 c^{\hat a}|_J=0,\qquad
 \eta^{\hat a}:=\partial_5c^{\hat a}|_J\ \text{unconstrained}.
\]

Define

\[
 \phi^{\hat a}=A_5^{\hat a}|_J,qquad
 b_\mu^{\hat a}=\partial_5A_\mu^{\hat a}|_J .
\]

Around an \(H\)-background, the linearized differential is

\[
 s_0\phi=\eta,\qquad
 s_0b_\mu=D_\mu\eta,
\]

and hence

\[
 s_0(D_\mu\phi-b_\mu)=0.
\]

Under the unbroken background group this combination transforms in the
corresponding \(H\)-representation.  Schur's lemma therefore gives exactly
the multiplicity-space forms serialized by Card A:

- one real coefficient for the short leptoquark norm;
- one Hermitian \(2\times2\) form for the two charged-singlet copies;
- one real-symmetric form on the broken neutral copies; and
- one real coefficient for each support of the irreducible Higgs four.

These are nontrivial off-shell classes in the minimal local BRST algebra.
The pieces \((D_\mu\phi)^\dagger Z(D^\mu\phi)\),
\(b_\mu^\dagger Zb^\mu\), and their cross term are not separately classes.
Dropping the normal jet while retaining a local \(A_5\) kinetic term violates
the remnant shift symmetry.

## 3. The physical Wilson-Higgs combination

The long \(Spin(5)/Spin(4)\) field has \(A_5=NN\), so its flat mode is
constant on \([0,L]\).  On that smooth zero-mode configuration
\(A_\mu=0\) and

\[
 F_{\mu5}^{\mathfrak m_4}=D_\mu H_0 .
\]

Consequently its two-derivative four-dimensional normalization begins as

\[
 Z_H^{(0)}=
 {L\over g_{H5,5}^{,2}}
 +z_{H,J}^{\perp}+z_{H,L}^{\perp}
 +\Delta Z_H^{\rm threshold}.
\]

Conventions may redistribute common factors, but the invariant statement is
that the bulk integral and both endpoint insertions add to one zero-mode
residue.  Canonical normalization replaces \(H_0\) by
\(H_c=\sqrt{Z_H^{(0)}}H_0\).  The same factor then changes its gauge and
fermion couplings and the conversion of the Wilson potential into a Higgs
mass.  It cannot be erased from all observables by a field redefinition.

At the leading light-field level only the sum
\(z_{H,J}^{\perp}+z_{H,L}^{\perp}\) is separately unresolvable from the bulk
normalization.  The difference between the two supports affects massive
profiles and higher-derivative observables, so a full KK engine can
distinguish the two coefficients.

This is consistent with explicit orbifold calculations: local Higgs mass
counterterms vanish, while Higgs wave-function terms survive
([hep-th/0204223](https://arxiv.org/abs/hep-th/0204223)).  The boundary
kinetic class is therefore safe for the shift-protected mass, but it is not
absent.

## 4. Charged, neutral and leptoquark sectors

The short broken fields are \(DN\) for \(A_5\) when ordered from the far
endpoint to \(J\).  The long \(\mathfrak k\ominus\mathfrak h\) fields are
\(ND\) from \(J\) to \(b_H\).  Neither set has a scalar zero mode.

Their boundary forms therefore do not add independent light-particle
wave-function constants.  They do, however, change massive pole locations,
residues and mixing at first order in a renormalized derivative expansion.
They are physical matching data for the Gate-761 full response engine.  If
the EFT is instead defined below the first such KK pole, those fields may be
integrated out and the same information appears in higher-dimensional local
operators involving the surviving Standard-Model and Wilson fields.

This distinction is important.  "No light zero mode" means "threshold
data", not "equations-of-motion zero".

### 4.1 Neutral projection

The Card uses the unprojected basis

\[
 (X_w,T^3_{Rw},T^3_{RH},X_H).
\]

After the bulk kinetic metric and generator normalization are fixed, each
edge has one hypercharge direction \(Y=T_R^3+X\) and one orthogonal broken
direction \(\chi_e\).  A congruence to the ordered basis

\[
 (Y_w,Y_H;\chi_w,\chi_H)
\]

splits the real-symmetric \(4\times4\) form as

\[
 Z_N=
 \begin{pmatrix}
 Z_{YY}&Z_{Y\chi}\\
 Z_{Y\chi}^{T}&Z_{\chi\chi}
 \end{pmatrix},
\]

with respectively \(3+4+3=10\) real coordinates.

- \(Z_{YY}\) is the shared unbroken normal-flux block rejected by the strict
  graph audit.
- \(Z_{\chi\chi}\) is the genuine two-copy broken-neutral response.
- \(Z_{Y\chi}\) is background-BRST allowed because every entry is an
  Standard-Model singlet, but it couples an unbroken conormal flux to a
  broken boundary jet.  It is not a closed strict-graph form and needs an
  explicit phase-space/UV realization or an order-by-order matching
  prescription.

Thus the full ten-coordinate neutral matrix is not one irreducible physical
object.  The minimal strict broken block has three raw real coordinates;
four further mixed coordinates are UV/response data, and the remaining
three belong to the already-adjudicated unbroken graph sector.

## 5. What field redefinitions can and cannot do

The boundary value of \(\partial_5A_\mu\) is not continuous on the ordinary
\(H^1\) gauge form domain.  A literal finite point coefficient therefore
still fails to define a closed quadratic operator.  There are two consistent
uses of the term.

### 5.1 Fixed-order renormalized EFT

At a stated order in \(1/\Lambda\), singular field redefinitions, integration
by parts and the lower-order bulk equations can trade orthogonal-derivative
representatives for parallel/contact operators plus a correlated
counterterm tower.  This makes the presentation of \(b_\mu\), and some
location-by-location coefficients, scheme dependent.

It does **not** make every coefficient physically null.  A systematic
thin-brane analysis retains \(F_{\mu5}F^{\mu5}\) in the general renormalized
gauge Lagrangian and shows that parity-even insertions can affect KK data;
see del Aguila, Perez-Victoria and Santiago,
[*Effective description of brane terms in extra dimensions*](https://arxiv.org/abs/hep-ph/0601222).
Any eliminated coefficient reappears in a physical parallel response,
boundary condition or threshold Wilson coefficient.  For the Higgs zero
mode, that response is \(Z_H^{(0)}\).

### 5.2 Exact finite coefficient

Resumming a nonzero normal contact requires products of singular
distributions and is not justified by the fixed-order field redefinition.
It needs a smooth defect, deconstruction, point splitting, or an auxiliary
boundary jet with a declared BV measure.  Orthogonal brane terms are known
to generate \(\delta(0)\) singularities beyond first order
([hep-th/0302023](https://arxiv.org/abs/hep-th/0302023)).

Therefore the distinction is:

- **redundant:** the choice of normal-jet representative and all terms proved
  proportional to lower-order equations in a specified truncation;
- **physical:** the resulting Wilson-Higgs residue, heavy pole/residue
  response and threshold coefficients; and
- **UV data:** any exact, resummed point interaction before such matching.

## 6. Cross-edge terms and the Higgs firewall

The charged-singlet off-diagonal coefficient and the broken-neutral
off-diagonal coefficient pair short and long field strengths at \(J\).  At
the exact point this is algebraically allowed: both restrictions transform
under the same \(H\) value, and an \(H\)-equivariant intertwiner makes the
pairing background-BRST invariant.  With the Card's charged and neutral
fermion bridges present, such gauge-response mixing is not generically an RG
zero ideal.

These off-diagonal entries are nevertheless genuine **spanning junction
operators**: they correlate normal jets belonging to two different bulk
domains.  A full Hermitian charged block has four raw real coordinates; in
the pure quadratic gauge sector one relative phase can be changed by edge
generator conventions, but fermion and Chern--Simons data can fix that
convention.  The broken-neutral block has three raw real coordinates.  Their
off-diagonal pieces cannot be diagonalized away without mixing edge support
and all associated bulk couplings.

There is an exact representation-theory protection at quadratic order:

\[
 (1,2)_{1/2}\quad\text{occurs only on the long edge}.
\]

Hence no short--long \(F_{\mu5}\) bilinear contains the Wilson-Higgs four,
and the charged/neutral cross terms do not directly generate
\(w^2H^\dagger H\) or a cross-edge Higgs kinetic coefficient.

The limitation is nonlinear and regulatory.  Away from the exact point the
two edge gauge transformations are independent.  A finite collar pairing
must use an identified collar group or parallel transport both field
strengths back to \(J\).  The long transporter contains the full long
\(A_5\), including the Higgs directions, and its expansion generates an
infinite tower of Higgs insertions.  Such a completion is a
Higgs-sensitive spanning operator and reopens the firewall audit.  The
linearized point-cohomology calculation does not prove its safety.

## 7. Minimal-card consequence

Of the original thirty normal coordinates, the strict two-derivative
classification gives the following useful reduction:

- seven far-end preserved-generator entries are odd--odd/regulator data;
- the shared octet, weak and hypercharge-flux blocks belong to the strict
  graph reduction of the previous audit;
- the broken--broken junction forms contain nine raw real coordinates:
  charged \(4\), broken neutral \(3\), leptoquark \(1\), Higgs \(1\);
- the far-long Higgs adds one more; and
- the four neutral \(Y\)--\(\chi\) coordinates remain mixed
  phase-space/UV-response data rather than strict graph coefficients.

Thus a full KK card cannot honestly be reduced below ten raw broken-sector
response coordinates without integrating out massive towers or adding a
matching theorem.  A light 4D card below those towers reduces the two Higgs
support coefficients to one Wilson-Higgs normalization combination and
absorbs the other broken blocks into threshold Wilson coefficients.

The no-fit lesson is sharp: choosing the light EFT is a principled change of
resolution, but its Higgs normalization and threshold coefficients must be
derived from a UV defect or accepted as matched inputs.  The metric graph and
BRST symmetry determine their allowed form; they do not determine their
values.

## 8. Simple verdict

The broken-sector normal ledger is not empty.  Its raw point-jet
serialization is overcomplete and regulator dependent, but it contains one
unavoidable light datum--the Wilson-Higgs kinetic residue--and genuine heavy
threshold/mixing responses.  Cross-edge charged and neutral entries are
spanning contacts, though representation theory excludes a direct
quadratic Higgs bridge.  Any finite-width realization of those contacts is
new Higgs-sensitive UV structure.

Accordingly:

\[
 \boxed{
 \begin{array}{c}
 \text{minimal light card: conditionally viable with one matched Higgs residue;}\\
 \text{full regulator-free five-dimensional card: still not defined.}
 \end{array}}
\]
