# Gate 761 finite matched-EFT manifest audit

**Date:** 2026-08-31  
**Dependencies:** Gates 758--760 and the prospective Gates 761--762 workplan  
**Scope:** coefficient closure at fixed background, leading loop order  
**Status:** **EXIT X / 761-FINITE-CARD-NOT-YET-CLOSED**

## 1. Executive result

A finite card can be written for a narrower calculation: the exact KK
spectrum and one-loop holonomy determinant of the most general **quadratic**
two-derivative action on the frozen graph.  It is not a small card.  Besides
the two lengths and six bulk gauge couplings, it contains all endpoint
tangential gauge kinetics, matrix-valued normal-field-strength kinetics at
the junction, four bulk fermion mass matrices, all allowed boundary fermion
kinetics, six charged/Dirac bridge blocks, and a general neutral boundary
quadratic form.

The card frozen in Gates 758--760 and the Gate-761 workplan is not yet that
closed card.  Three omissions are decisive.

1. The long-edge neutral boundary field at the junction is an
   Standard-Model singlet.  The compensated triality that permits its
   \(\lambda_N\) bridge to neutral \(N^c\) also permits a long--long
   Majorana block.  The most general neutral boundary mass is therefore a
   complex symmetric \(6\times6\) matrix, not only the advertised high-side
   \(3\times3\) matrix plus an off-diagonal bridge.
2. Locality at the shared junction permits cross-edge quadratic forms made
   from gauge-covariant normal field strengths in every common
   Standard-Model representation.  Declaring all such coefficients zero is
   not protected by the no-spanning-field rule: these are local junction
   operators, just as the fermion bridge is.
3. “At most two derivatives” is not by itself a finite phenomenological EFT
   truncation.  Boundary dipoles, Pauli terms, current--field-strength
   operators and four-fermion operators are symmetry-allowed and have at most
   two derivatives.  They do not enter the Gaussian one-loop determinant,
   but they do enter the Gate-761 EDM, flavour and precision holdouts.  A
   canonical-dimension/loop/power-counting order must also be declared.

Consequently there are two different statements.

\[
 \boxed{\text{finite exact-in-KK one-loop spectral card: constructible}},
\]

\[
 \boxed{\text{finite closed full Gate-761 phenomenology card: not yet
 specified}}.
\]

No new field is needed to repair the first problem: the missing quadratic
coefficients can be admitted.  But retaining only one \(3\times3\) Majorana
matrix or diagonal endpoint kinetics requires a new symmetry or an arbitrary
zero.  The present gate therefore remains `NOT EVALUABLE` rather than
licensing a reduced-chart `EXIT V`.

## 2. Meaning of “exact continuum”

The five-dimensional theory is nonrenormalizable.  No finite manifest makes
it an exact UV continuum theory.  The strongest meaningful calculation is:

- exact in the two interval lengths and in the complete KK towers;
- exact in the retained quadratic boundary matrices;
- one loop in the holonomy-dependent determinant;
- leading order in a declared \(E/\Lambda_5\) and derivative expansion; and
- followed by a declared finite-order four-dimensional RG evolution.

The finite difference \(V(\theta)-V(0)\) can be regulator independent under
the Ward identity.  The individual local bulk and boundary coefficients are
Wilsonian matching data and remain cutoff- and scheme-dependent.  “Exact
continuum Gate 761” below always has this restricted meaning.

## 3. Frozen fields and support

No field content is changed.

| support | gauge group | fields |
|---|---|---|
| \(I_w=[-\ell_w,0]\) | \((\operatorname{Spin}(6)\times\operatorname{Spin}(4))/\mathbb Z_2\) | gauge connection and three 5D Dirac copies each of \(\Psi_L=(4,2,1)\), \(\Psi_R=(4,1,2)\) |
| \(I_H=[0,L]\) | \(SU(3)_c\times\operatorname{Spin}(5)\times U(1)_X\) | gauge connection and three 5D Dirac copies each of \(Q=(3,4)_{1/6}\), \(L_m=(1,4)_{-1/2}\) |
| junction \(J\) | \(G_{\rm SM}\) | boundary values of the preceding fields and the identified SM connection; no independent brane field |

Here \(L_m\) labels the long lepton mediator and is not the interval length.
The projectors, zero-mode census and support category are those of Gates 758
and 759.

## 4. Closed quadratic bulk action

At leading quadratic/one-loop order, five-dimensional Lorentz invariance in
each open edge and the product gauge symmetry permit

\[
 S_{g,{\rm bulk}}=-\frac14\sum_{A=4,L,R}{1\over g_{w5,A}^2}
 \int_{I_w}\!\operatorname{tr}F_A^2
 -\frac14\sum_{B=3,5,X}{1\over g_{H5,B}^2}
 \int_{I_H}\!\operatorname{tr}F_B^2 .
\]

The six positive bulk coefficients are independent.  There is no admissible
cross-factor kinetic term in either open edge: the non-Abelian factors are
non-isomorphic and each edge has at most one Abelian factor.

For each of the four fermion multiplet types \(a\in
\{\Psi_L,\Psi_R,Q,L_m\}\), begin with

\[
 \int_{I_e}\bar\Psi_a
 \left(iK_a\Gamma^MD_M-\mathsf M_a\right)\Psi_a,
 \qquad K_a=K_a^\dagger>0,quad
 \mathsf M_a=\mathsf M_a^\dagger .
\]

A constant flavour transformation whitens \(K_a\) and a residual unitary
transformation diagonalizes the whitened mass.  The physical bulk coordinates
may therefore be taken as the twelve ordered real eigenvalues

\[
 c_{\Psi_L,i}=\ell_w M_{\Psi_L,i},\quad
 c_{\Psi_R,i}=\ell_w M_{\Psi_R,i},\quad
 c_{Q,i}=L M_{Q,i},\quad
 c_{L,i}=L M_{L_m,i},qquad i=1,2,3.
\]

The unitary transformations used here must also act on every endpoint matrix;
they do not remove its relative orientation.

The bulk topological ledger must additionally fix the quantized
Chern--Simons/eta representative.  On the long edge the allowed covering-
group structures include the \(SU(3)\) level and the
\(X^3\), \(XSU(3)^2\), \(X\operatorname{Spin}(5)^2\), and
\(X\,\mathrm{grav}^2\) levels; on the short edge the \(SU(4)\) level must be
fixed.  Gate 759 selects no anomaly-forced nonzero inflow, but an integer
representative and all regulator mass signs remain discrete input data.

## 5. Boundary gauge manifest

For a boundary preserving a group \(H_b\), the most general CP-even quadratic
gauge action contains an invariant form on tangential field strengths and an
invariant form on the boundary values of normal field strengths:

\[
 S_{g,b}=-\frac14\int_b F_{\mu\nu}Z_{\parallel,b}F^{\mu\nu}
 -\frac12\int_b F_{\mu5}Z_{\perp,b}F^{\mu5}.
\]

The second term is to be defined as a boundary quadratic form or as the
zero-thickness limit of a named smooth regulator.  A bare delta-function
normal-derivative term is not a complete self-adjoint-domain prescription.

### 5.1 Tangential coefficients

There is one coefficient per simple or Abelian factor preserved at an
endpoint:

| boundary | preserved group | independent CP-even \(F_{\mu\nu}^2\) coefficients |
|---|---|---:|
| \(-\ell_w\) | \(SU(4)\times SU(2)_L\times SU(2)_R\) | 3 |
| \(J\) | \(SU(3)_c\times SU(2)_L\times U(1)_Y\) | 3 |
| \(L\) | \(SU(3)_c\times SU(2)_L\times SU(2)_R\times U(1)_X\) | 4 |

Thus the general leading card has ten tangential boundary coefficients, not
only \((z_3,z_2,z_1)_J\).  At the junction the two edge values of the SM
connection are identified, so side-labelled tangential coefficients collapse
to their physical sum.

With the exact Gate-758 projector, hypercharge is the only nonvanishing
tangential Abelian boundary connection at \(J\).  A conventional second-
\(U(1)\) tangential kinetic-mixing coefficient therefore has no independent
field to multiply.  Mixing between the hypercharge and orthogonal neutral
directions instead appears in the neutral normal-field-strength block below.
If a proposed boundary regulator leaves a second tangential Abelian value
nonzero, its full symmetric \(2\times2\) kinetic matrix must be added; that
would be a different regulated domain, not a coefficient that can be silently
switched on or off.

There is also one CP-odd \(F\widetilde F\) angle for every line of this table
before anomalous chiral rotations and bulk eta shifts are quotiented.  These
angles do not enter the perturbative Gaussian determinant, but their physical
invariants enter EDM physics.  In particular, no symmetry declared in Gates
758--760 forces the QCD \(\bar\theta\) invariant to vanish.

### 5.2 Normal-field-strength coefficients

At the junction the short adjoint restricted to the Standard Model is

\[
 (8,1)_0\oplus(1,3)_0\oplus2(1,1)_0
 \oplus[(3,1)_{2/3}+\mathrm{c.c.}]
 \oplus[(1,1)_1+\mathrm{c.c.}],
\]

while the long adjoint is

\[
 (8,1)_0\oplus(1,3)_0\oplus2(1,1)_0
 \oplus[(1,1)_1+\mathrm{c.c.}]
 \oplus[(1,2)_{1/2}+\mathrm{c.c.}].
\]

Therefore the invariant junction form on
\(F_{\mu5,w}\oplus F_{\mu5,H}\) has the following real coefficient blocks:

| Standard-Model representation | multiplicity across both edges | invariant block | real coordinates |
|---|---:|---|---:|
| \((8,1)_0\) | 2 | real symmetric \(2\times2\) | 3 |
| \((1,3)_0\) | 2 | real symmetric \(2\times2\) | 3 |
| \((1,1)_0\) | 4 | real symmetric \(4\times4\) | 10 |
| charged singlet plus conjugate | 2 | Hermitian \(2\times2\) | 4 |
| leptoquark plus conjugate | 1 | one real coefficient | 1 |
| Higgs doublet plus conjugate | 1 | one real coefficient | 1 |

This is a 22-real-coordinate junction normal-kinetic block.  Its off-diagonal
entries are local cross-edge operators.  They do not introduce a field with
support on both interiors and are not forbidden by the locality axiom.

At \(-\ell_w\), invariance under full Pati--Salam gives three further normal
coefficients.  At \(L\), the decomposition under
\(SU(3)\times\operatorname{Spin}(4)\times U(1)_X\) gives five: one for each
unbroken adjoint factor and one for the coset four.  The general quadratic
normal ledger therefore contains

\[
 3+22+5=30
\]

real coefficients.  The two Wilson-Higgs endpoint kinetic coefficients are
already included as the long Higgs entries at \(J\) and \(L\); they must not
be counted again.

If a thin-boundary regulator or an additional parity rule removes any of
these traces identically, that rule and its BRST domain must be declared and
proved before deleting the corresponding coordinate.

## 6. Boundary fermion manifest

### 6.1 Kinetic matrices

Every surviving boundary chirality admits a Hermitian family kinetic matrix.
Before quotienting family bases, the blocks are:

| boundary/side | gauge multiplets distinguished there | Hermitian \(3\times3\) blocks |
|---|---|---:|
| \(-\ell_w\) | \(\Psi_L,\Psi_R\) under Pati--Salam | 2 |
| \(J\), high side | \(q,u,d,\ell,e,N^c\) | 6 |
| \(J\), long side | \(q,u,d,\ell,e,N\) boundary values | 6 |
| \(L\) | \(Q_{(2,1)},Q_{(1,2)},L_{m,(2,1)},L_{m,(1,2)}\) under \(K\) | 4 |

These eighteen blocks contain 162 real raw coefficients.  At the neutral
junction, after all fields are written as left Weyl singlets, a further
Hermitian high--long kinetic block is gauge- and triality-invariant.  The most
general neutral kinetic form is therefore one Hermitian \(6\times6\) matrix,
not two unrelated \(3\times3\) diagonal blocks.  Replacing the latter pair by
the former adds eighteen real cross coordinates, for 180 raw boundary-kinetic
coordinates in this explicit quadratic basis.

Some of these coordinates can be moved between a boundary kinetic matrix and
a junction mass by a non-unitary boundary redefinition.  Such a redefinition
does not remove physics: it changes the bulk-to-boundary response and the
canonical bridge.  The invariant datum is the complete positive boundary
quadratic form together with the bulk Dirichlet-to-Neumann map.

### 6.2 Junction mass and Majorana blocks

The five charged-channel bridges

\[
 \lambda_q,\lambda_u,\lambda_d,\lambda_\ell,\lambda_e
\]

are arbitrary complex \(3\times3\) matrices, contributing 90 real
coordinates.

For the neutral channel, collect the high all-left singlets \(N^c_i\) and the
long all-left neutral boundary values \(N_i\) into

\[
 \mathcal N=(N^c_1,N^c_2,N^c_3,N_1,N_2,N_3)^T.
\]

The most general local Lorentz scalar is

\[
 {1\over2}\mathcal N^TC
 \begin{pmatrix}
 M_{hh}&\lambda_N^T\\
 \lambda_N&M_{\ell\ell}
 \end{pmatrix}
 \mathcal N+\mathrm{h.c.},
\]

where both \(M_{hh}\) and \(M_{\ell\ell}\) are complex symmetric
\(3\times3\) matrices.  The full symmetric \(6\times6\) block has 42 real
coordinates.  Its off-diagonal 18 are the usual \(\lambda_N\); the
long--long diagonal block supplies twelve coordinates omitted by the frozen
three-family Majorana description.

The reason is structural.  The long boundary neutral is an SM singlet.  Its
Dirac bridge to the compensated-triality-neutral \(N^c\) is invariant only
when its own compensated phase is neutral.  Hence the same declared symmetry
does not forbid \(NN\).  Setting \(M_{\ell\ell}=0\) requires an additional
lepton-number assignment that is then broken by \(M_{hh}\), a new boundary
selection rule, or an arbitrary zero.

The complete junction mass ledger is therefore 132 real coordinates before
family-basis quotienting, not merely six unconstrained complex matrices plus
one high-side symmetric matrix counted independently.

### 6.3 Endpoint masses

No other nonderivative bilinear is admitted by the frozen projectors and
endpoint groups:

- the full Pati--Salam endpoint does not make a component of
  \((4,1,2)\) a gauge singlet;
- the far long endpoint retains \(SU(2)_R\), so its neutral and charged
  components cannot receive an isolated Majorana term; and
- the surviving chiralities and inequivalent endpoint representations forbid
  ordinary same-edge Dirac masses without an additional scalar.

Normal-derivative boundary bilinears are removed from the chosen basis using
the bulk equations of motion only after the regulated boundary variational
problem is fixed.  If that reduction fails for a singular brane kinetic
matrix, those terms must be reinstated and the card is not the present one.

## 7. Physical family quotient

Raw matrix entries are not scan coordinates.  The bulk action has the family
basis group

\[
 \mathcal G_F=U(3)_{\Psi_L}\times U(3)_{\Psi_R}
 \times U(3)_Q\times U(3)_{L_m}.
\]

For example,

\[
 \lambda_q\mapsto U_{\Psi_L}^\dagger\lambda_qU_Q,
 \qquad
 \lambda_{u,d}\mapsto U_Q^\dagger\lambda_{u,d}U_{\Psi_R},
\]

with the analogous lepton maps, while Hermitian endpoint matrices transform
by conjugation and symmetric neutral blocks by congruence.

A concrete quotient chart is:

1. whiten each of the four positive bulk kinetic matrices;
2. diagonalize and order each whitened bulk mass matrix;
3. represent every positive boundary matrix by its three eigenvalues and its
   flag-manifold orientation relative to the corresponding bulk-mass basis;
4. represent each nonsingular complex bridge by singular values and left/right
   flag orientations in those same bases;
5. represent the neutral symmetric form by Takagi singular values and its
   relative unitary orientation; and
6. quotient the residual diagonal rephasings simultaneously across all
   blocks.  At eigenvalue degeneracies use the orbit-space invariant form
   rather than this local chart.

This construction leaves twelve explicit bulk-mass eigenvalues and the
eigenvalue/orientation/phase invariants of the boundary forms.  It avoids a
false Jacobian null space from basis rotations.  For implementation, it is
equally valid to retain raw matrices, impose the four canonical bulk gauges,
and project all derivatives orthogonally to the \(\mathcal G_F\) orbit.

The quadratic fermion sector alone contains more than three hundred real
physical coordinates after the evident basis quotient.  An exact final count
depends on stabilizers at degenerate spectra and on whether the regulated
neutral kinetic cross block is admitted, so a single global Euclidean chart
does not exist.  This is a reason to serialize orbit invariants, not to set
matrices diagonal.

## 8. Calibration inputs and remaining coordinates

All coefficients are declared at the common matching scale

\[
 \mu_*=L^{-1}.
\]

Calibration removes directions; it does not derive them.

| calibration data | coefficient directions fixed | what remains a test |
|---|---|---|
| \(g_3,g_2,g_Y\) in a named scheme | three combinations of bulk and all endpoint tangential gauge kinetics | orthogonal gauge-localization fractions, threshold spectrum and vertex corrections |
| \(G_F\) | \(L\), after a stable nonzero Wilson minimum exists | Higgs curvature, pole ratios, KK gaps and coupling deviations |
| charged Yukawa matrices and CKM invariants | a predeclared set of bridge coordinates, using the exact spectral matching map | FCNCs, nonunitarity and heavy-pole couplings |
| light-neutrino matrix entries declared by the data card | a predeclared high-neutral block conditional on sampled Dirac/long-neutral data | unused Majorana phases/mass, \(0\nu\beta\beta\), nonunitarity and heavy thresholds |
| one physical strong-CP datum, if admitted as matching | the invariant \(\bar\theta\) combination | no strong-CP prediction; its smallness is an explicit tuning |

The first gauge row must include the far-end tangential coefficients; the
Gate-758 expression with only \(z_a^J\) is the minimal-action slice, not the
general leading matching equation.

The neutral calibration is underdetermined if both \(M_{hh}\) and
\(M_{\ell\ell}\) are retained.  One block and the neutral Dirac orientation
must remain independent matched inputs while the other is solved.  Choosing
\(M_{\ell\ell}=0\) to recover a square type-I seesaw map is not licensed by
the frozen symmetries.

The ratio \(r=wL=\pi L/(2\ell_w)\), every normal gauge-kinetic invariant,
bulk-mass eigenvalue, unmatched boundary-kinetic invariant, topological
branch and unmatched flavour orientation remains an external coordinate.

## 9. Renormalization, regulator and extraction card

A reproducible spectral implementation should freeze the following scheme.

1. Use background-field gauge with a BRST-compatible ghost domain and a
   fixed gauge parameter, conventionally \(\xi=1\), for the determinant.
2. Treat the bulk as a Wilsonian 5D EFT with a declared cutoff \(\Lambda_5\).
   Absorb local power-sensitive terms into the matched bulk and boundary
   coefficients; do not interpret dimensional regularization's missing power
   terms as predictions.
3. Renormalize four-dimensional boundary logarithms in
   \(\overline{\mathrm{MS}}\) at \(\mu_*=1/L\).  Every matrix coefficient in
   Sections 5 and 6 requires its own beta function or a declared matching
   uncertainty.
4. Define the Wilson functional by the common regulator subtraction
   \(V(\theta)-V(0)\) and a contour/spectral prescription that is uniform
   across mass and eta-branch crossings.
5. Implement all boundary derivative terms through one named self-adjoint
   quadratic-form or smooth-thickness prescription.  The same prescription
   must define the fermion jump conditions and the Green boundary form.
6. Extract pole masses from zeros of the complete coupled spectral function,
   residues from its differentiated inverse response, and the Higgs mass from
   the canonically normalized Wilson Hessian.
7. Match to a stated 4D EFT at the first pole and run with a fixed loop order.
   Smooth spectral thresholds, not step-function proxy beta coefficients, are
   used near \(L^{-1}\).
8. Estimate the first omitted order by matching-scale variation and NDA with
   a frozen rule.  A point fails control if this enclosure reaches an
   observational or vacuum boundary.

No such coefficient-resolved beta system or regulated matrix spectral engine
currently exists in the repository.  Thus the manifest is a construction
specification, not an executed calculation.

## 10. Why a two-derivative full phenomenology card is not closed

The preceding sections close the Gaussian operator needed for a one-loop
Hosotani determinant.  They do not close all observables in the Gate-761
workplan.  The frozen gauge and triality symmetries also allow, schematically,

\[
 {c_D\over\Lambda}\bar\psi\sigma^{\mu\nu}F_{\mu\nu}\psi,
 \qquad
 {c_P\over\Lambda_5^{3/2}}\bar\Psi\Gamma^{MN}F_{MN}\Psi,
\]

\[
 {c_J\over\Lambda^2}F_{\mu5}\,\bar\psi\gamma^\mu\psi,
 \qquad
 {c_{4f}\over\Lambda^2}(\bar\psi\Gamma\psi)
 (\bar\chi\Gamma'\chi),
\]

with independent family tensors wherever the endpoint group permits them.
They contain zero or one derivative.  Boundary four-fermion terms can
contribute directly to \(\Delta F=2\), rare decays and lepton-flavour
violation; dipoles contribute directly to radiative decays and EDMs.  Generic
boundary theta angles contribute to CP observables.

These coefficients need not alter the Gaussian Wilson determinant, but they
prevent the determinant alone from predicting the full holdout ledger.  The
phrase “two derivative” does not suppress them.  A finite full card requires
an additional rule such as

\[
 \text{quadratic action through two derivatives}
 \quad+\quad
 \text{interactions through canonical dimension six}
 \quad+\quad
 O(E^3/\Lambda^3)\text{ error},
\]

followed by an explicit Warsaw-like boundary/operator census.  That is a
valid matched-EFT choice, but it introduces many more independent Wilson
coefficients.  Setting them all to zero is not technically natural under the
currently declared symmetries.  Allowing an unconstrained NDA interval for
each also turns strong precision exclusions into nuisance-dependent results
rather than exact predictions.

## 11. Unavoidable omissions and their consequence

Even the maximal quadratic card leaves:

- the full faithful-quotient eta invariant and its relation to physical CP
  angles;
- gravity, radion dynamics, boundary tensions and the response \(L(w)\);
- higher-canonical-dimension bulk and boundary operators;
- two-loop and nonperturbative five-dimensional effects;
- a UV matching rule for the hundreds of independent leading boundary
  matrices;
- a symmetry or geometry selecting the long-neutral Majorana block; and
- a derivation of the cutoff and the absolute short/long scale relation.

Gravity may consistently be excluded from a fixed-background particle
calculation, but then no statement about stabilization or the gravitational
Higgs firewall follows.  The eta omission makes the result conditional.
Higher operators can be error-bounded for Higgs/spectrum questions only in a
controlled \(E/\Lambda_5\) regime; they cannot be ignored in a claimed exact
flavour/EDM calculation when they contribute at the retained order.

## 12. Minimal executable cards and decision

### Card A: exact-in-KK Gaussian feasibility

This card is selectable without new fields if it includes:

- two lengths;
- six bulk gauge coefficients;
- ten tangential and thirty normal boundary gauge coefficients;
- the complete discrete CS/eta and boundary-theta ledger;
- twelve bulk fermion mass eigenvalues plus all relative boundary data;
- the eighteen boundary fermion kinetic blocks, including the full neutral
  \(6\times6\) junction kinetic form;
- five charged bridges and the symmetric \(6\times6\) neutral mass form;
- a self-adjoint thin-boundary prescription, cutoff and subtraction scheme.

It can compute the exact retained spectral determinant, Wilson minimum,
canonical Higgs curvature and KK poles at one loop.  It has no flavour
predictive surplus after the declared matching and is conditional on the eta
branch and truncation.

### Card B: full Gate-761 held-out phenomenology

This card is not selected by “two derivatives.”  It additionally needs a
canonical-dimension and loop truncation and every allowed coefficient at that
order, including dipoles and four-fermion tensors.  Gates 758--760 provide no
symmetry setting those coefficients to zero and no UV rule matching them.

### Decision

The reduced Wilson chart, the pure mixed-projector gap calculation and the
algebraic \(3\times3\) seesaw witness may be run as diagnostics.  They cannot
establish `EXIT V` because they do not evaluate Card A, and Card A itself
cannot establish the complete holdout ledger of Card B.

There is no symmetry-selected **minimal** nonzero subset of Card A.  Field
redefinitions choose coordinates on its quotient, but do not turn allowed
coefficients into zero.  The only non-arbitrary quadratic choice is the
maximal symmetry-allowed form together with specified numerical matching
data.  Different thin-boundary prescriptions or canonical-dimension
truncations then give different matched EFTs unless a UV completion relates
them.

\[
 \boxed{\text{EXIT X / 761-FINITE-CARD-NOT-YET-CLOSED}.}
\]

The shortest honest next implementation step is to build Card A's regulated
quadratic boundary-response engine and to amend the frozen neutral ledger to
the allowed \(6\times6\) form.  In parallel, the programme must either:

1. narrow Gate 761 explicitly to Higgs/vacuum/spectral feasibility, leaving
   flavour and EDM Wilson coefficients untested; or
2. preregister a canonical-dimension-six boundary EFT and accept all of its
   Wilson coefficients as additional matched inputs.

Neither choice derives dynamics.  The second substantially increases the
coefficient budget and makes clear why a successor symmetry or geometry would
be valuable.

**VERDICT: a finite maximal Gaussian card exists, but the currently declared
three-family Majorana and boundary-kinetic ledger is not closed, and no finite
full Gate-761 phenomenology card follows from a two-derivative restriction
alone.**
