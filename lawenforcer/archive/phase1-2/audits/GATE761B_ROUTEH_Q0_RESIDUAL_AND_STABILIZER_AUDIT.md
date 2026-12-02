# Gate 761B Route-H q=0 residual and stabilizer audit

Date: 2026-09-01  
Status: **noncanonical exact rank ledger; scalar residual pushforward open**  
Canonical/frozen files changed: none  
Decision code:
`761B-Q0-RANK-LEDGER-PASS__STRATIFIED-RESIDUAL-SCALAR-OPEN`

## 1. Hard result

The q=0 kernel problem of the two-edge Route-H complex can be separated
cleanly from the still-open functional determinant.  On the healthy
Wentzell cone `Z>=0`, `K>=0`, its ranks are forced by the boundary subspaces
and do not depend on any Card coefficient.

For a generic Wilson angle,

\[
 \mathfrak h_{\rm reg}
 =\mathfrak{su}(3)_c\oplus\mathfrak u(1)_Q,
 \qquad (h^0,h^1)=(9,1).
\]

At every enhancement point `theta in pi Z`,

\[
 \mathfrak h_{\rm enh}
 \simeq\mathfrak{su}(3)_c\oplus\mathfrak{su}(2)
  \oplus\mathfrak u(1),
 \qquad (h^0,h^1)=(12,4).
\]

Here `h^0` counts ghost/stabilizer zero modes and `h^1` counts harmonic
`A5` modes.  Thus three stabilizer ghosts and three angular Higgs modes
appear together at an enhancement point.  The index

\[
 h^0-h^1=8
\]

is constant.  The always-present eight are the colour stabilizer modes.  At
even multiples of `pi` the enhanced electroweak embedding is the original
`su(2)_L+u(1)_Y`; at odd multiples it is its Wilson-conjugate embedding on
the long edge.  The short-side labels are unchanged, but the full global
closing map is not inferred from this Lie-algebra rank calculation.

This is a genuine advance over the former `NOT EVALUATED` zero-mode line:

| target | verdict |
|---|---|
| q=0 kernel ranks on every Wilson stratum | **PASS** |
| generic unbroken Lie algebra | **PASS**, `su(3)c+u(1)Q` |
| enhanced Lie algebra | **PASS abstractly**, `su(3)c+su(2)+u(1)`; long embedding alternates by Wilson conjugation |
| Wilson-Higgs harmonic multiplicity | **PASS**, one generic and four enhanced |
| nonzero exact/ghost spectral pairing in a common finite cochain regulator | **PASS** |
| frozen Gate-695 `xi`, `mu_B` cancellation | **PASS** |
| residual `B0` compensation on both ranks | **PASS** |
| Wilson-orbit Jacobian shape | **PASS**, `C |sin theta|^3` |
| generator-coordinate contribution to `C` | **RESOLVED for the successor sidecar** |
| absolute coefficient `C` | **NOT EVALUABLE** until the continuum field/Haar measure is fixed |
| global faithful stabilizer group and its volume | **NOT EVALUATED** |
| scalar residual BV/collective-coordinate pushforward through the rank jump | **NOT EVALUATED** |
| physical `C!=0` coexact Wentzell determinant | **RETAINED**, not cancelled |

Gate 761 is not reopened.  What is now missing is not another list of zero
modes; it is the measure that evaluates their stratified determinant line.

## 2. Scope and inherited data

The calculation uses only:

1. the two-edge Route-H graph-Hodge domains of
   `GATE761B_GRAPH_HODGE_UNIQUENESS_AUDIT.md`;
2. the positive Wentzell kernel identity of
   `GATE761B_FULL_WENTZELL_BFV_OPERATOR_AUDIT.md`;
3. the explicit long-edge Wilson adjoint rotation and junction/far
   subspaces of
   `GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY_AUDIT.md`; and
4. Gate 695's fixed retained-`B` contour and measure, plus Gate 700's rule
   that a primed ghost determinant is not a substitute for a stabilizer
   volume.

No observed datum, Higgs minimum, length, gauge coupling or boundary
coefficient is used.  The later
`GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json` resolves the generator
Gram matrices for the successor fixture.  Those metrics affect the finite
normalization, but not ranks, kernels or the order-three stabilizer jump.

The result is conditional on the Route-H health cone.  At q=0 the transverse
Rayleigh identity becomes

\[
 \langle A,\mathbb L_{T,0}A\rangle
 =\int_X |D_5A|^2+\sum_v\langle E_v,Z_vE_v\rangle .          \tag{1}
\]

Hence a zero mode has `D5 A=0` and therefore `E=0`.  The Wentzell shear
`Q=q+ZE` and every tangential `q^2 K` term disappear from the kernel
equations.  Boundary-state variables `eta` add no spurious kernel because
the embeddings `j` are injective.  The zero-mode count is therefore a pure
boundary-subspace calculation.

## 3. The one matrix that controls both jumps

At the junction, write the common electroweak coefficient in the raw
template basis

\[
 u=(L_1,L_2,L_3,Y),\qquad Y=R_3+X.
\]

At the long far endpoint, the allowed connection is `Spin(4)+X`; its
orthogonal complement is the four-dimensional coset

\[
 \mathcal H=\langle H_1,H_2,H_3,H_4\rangle .
\]

Projecting the Wilson-rotated long junction plane onto this coset gives

\[
 M(\theta)
 ={\sin\theta\over\sqrt2}
 \begin{pmatrix}
 -1&0&0&0\\
 0&-1&0&0\\
 0&0&-1&1\\
 0&0&0&0
 \end{pmatrix}.                                               \tag{2}
\]

Its squared singular values are

\[
 \left\{\sin^2\theta,{\sin^2\theta\over2},
 {\sin^2\theta\over2},0\right\}.                            \tag{3}
\]

When `sin theta != 0`,

\[
 \ker M=\langle L_3+Y\rangle=\mathfrak u(1)_Q,
 \qquad
 \ker M^\dagger=\langle H_4\rangle .                        \tag{4}
\]

When `sin theta=0`, `M=0`, and both kernels are four-dimensional.

The adjoint gauge-sector rank pattern is therefore `pi`-periodic.  This does
not prove that the complete theory has period `pi`: faithful fermion bundles,
the joint global quotient and the large-gauge closing map can retain the
larger `2 pi` period.  Only the stabilizer enhancement locus is asserted
here.

Equation (2) is stable under every nonsingular generator-coordinate change.
Such a change alters norms and the overall determinant coefficient, but not
the rank, the enhancement locus or the cubic order of its determinant.

## 4. Ghost/stabilizer zero modes

A q=0 ghost harmonic is constant on each connected edge.  Let `u` be its
common junction coefficient.  The short far endpoint allows all seven
short electroweak directions.  The long far endpoint removes precisely the
coset projection, so the remaining equation is

\[
 M(\theta)u=0.                                                \tag{5}
\]

Therefore the electroweak stabilizer has dimension four at `theta in pi Z`
and dimension one elsewhere.  Adding the always-unbroken colour octet and
the zero-free short leptoquark block gives

\[
 h^0(\theta)=
 \begin{cases}
 12,&\theta\in\pi\mathbb Z,\\
 9,&\theta\notin\pi\mathbb Z.
 \end{cases}                                                  \tag{6}
\]

These are Lie-algebra statements.  Identifying the exact global groups and
their finite central quotients belongs to the faithful joint-quotient
problem and is not inferred from dimensions.

For nonzero four-momentum, the constant-in-the-fifth-direction ghost is the
ordinary residual four-dimensional gauge parameter.  It pairs with the
four-dimensional exact connection mode.  At four-momentum zero that map
vanishes, and the constant ghost is a stabilizer mode: it must be removed
from the Gaussian and replaced by division by the residual four-dimensional
gauge-group volume.  A prime on the determinant alone does not supply that
volume.

## 5. Wilson-Higgs harmonic modes

For a harmonic `A5` one-form, the short far dual condition forces its short
constant to zero.  The long far dual condition permits only the four coset
directions.  Junction anti-Kirchhoff orthogonality then gives

\[
 M(\theta)^\dagger h=0,
 \qquad h\in\mathcal H.                                      \tag{7}
\]

Thus

\[
 h^1(\theta)=
 \begin{cases}
 4,&\theta\in\pi\mathbb Z,\\
 1,&\theta\notin\pi\mathbb Z.
 \end{cases}                                                  \tag{8}
\]

The generic vector is `H4`, the direction of the Wilson background itself.
It is the single radial Wilson-Higgs collective coordinate.  At an enhanced
point `H1,H2,H3` also become harmonic.  These three are the angular Higgs
directions which, away from the enhanced point, supply the longitudinal
polarizations of the three massive electroweak vectors.  They are physical
mode flow, not three modes that may be deleted globally.

The sector ledger is therefore

| sector | `h0` generic/enhanced | `h1` generic/enhanced | meaning |
|---|---:|---:|---|
| colour octet | `8 / 8` | `0 / 0` | residual QCD gauge group |
| electroweak block | `1 / 4` | `1 / 4` | photon/radial mode plus a three-by-three enhancement jump |
| short leptoquark | `0 / 0` | `0 / 0` | mixed Dirichlet/Neumann interval has no harmonic |
| total | `9 / 12` | `1 / 4` | constant index eight |

### 5.1 Complete free q=0 field ledger

At total four-momentum zero, the background-flat quadratic ledger is:

| field or block | generic stratum | enhanced stratum | correct disposition |
|---|---:|---:|---|
| stabilizer ghost `c0` | `9` odd | `12` odd | remove from the Gaussian; divide by the residual 4D gauge group |
| residual antighost `bar c0` | `9` odd | `12` odd | prime with `B0`, or retain as the contractible nonminimal pair |
| residual auxiliary `B0` | `9` even | `12` even | frozen Gaussian plus `N_res`; no physical mode |
| exact bosonic image `D c0` | `0` | `0` | the derivative of a constant stabilizer ghost vanishes |
| fifth-direction-constant `A_mu` coefficients | `4 x 9` | `4 x 12` | residual massless 4D gauge fields before the 4D BV quotient; not a product of ordinary zero-mode Gaussians |
| coexact/harmonic `A5` | `1` even | `4` even | physical Wilson-Higgs collective directions |
| Wentzell boundary state `eta` | `0` independent | `0` independent | fixed by the shifted trace; not a new boundary particle |
| BV antifields/duals | matching graded duals | matching graded duals | make the result a residual Berezinian semidensity line, not an automatic number |

The `4 h0` entry is only the free quadratic coordinate count on a finite
four-dimensional box.  At nonlinear order the non-Abelian constant modes
are acted on by the stabilizer and acquire commutator interactions.  They
must therefore be handled by the residual four-dimensional BV integral;
calling them `4 h0` independent physical particles would be incorrect.

## 6. Common finite lattice regulator

The certificate constructs the actual two-edge cochain differential rather
than merely counting endpoint columns.  With `Ns` short and `Nl` long
segments, the electroweak zero-cochain coordinates are

```text
common junction coefficient                         4
nonjunction short nodes                         7 Ns
interior long nodes                         11(Nl-1)
long-far Spin(4)+X coefficient                       7
```

and hence

\[
 \dim C^0_{\rm EW}=7N_s+11N_l=\dim C^1_{\rm EW}.             \tag{9}
\]

The colour complex has `dim C0-dim C1=8`; the leptoquark complex has index
zero.  For every tested refinement, the full finite differential has

\[
 (\dim\ker D_\theta,\dim\ker D_\theta^\dagger)
 =\begin{cases}(9,1),&\sin\theta\ne0,\\(12,4),&\sin\theta=0.
 \end{cases}                                                  \tag{10}
\]

This proves that the equal three-by-three jump is not a continuum endpoint
counting accident.  It persists for arbitrary graph refinement.

For any positive cochain metrics, whitening gives a finite matrix
`D_w`.  The positive spectra of

\[
 D_w^\dagger D_w\quad\hbox{and}\quad D_wD_w^\dagger          \tag{11}
\]

are exactly the squared nonzero singular values of the same matrix.  This is
the correct common-regulator meaning of exact/ghost Hodge pairing.  The
certificate checks it for 36 lattice/stratum cases and independent positive
diagonal metrics; the maximum numerical discrepancy is
`5.684341886080802e-14`.

This identity does **not** delete the physical Route-H coexact factor.  With
nonzero compressed shear `C=P_W ZP_W`, its Wentzell operator is not simply
`D_wD_w^dagger`; it remains the physical scalar response already isolated
in the coexact audit.  Only at `C=0` does the additional positive
ghost/coexact determinant ratio reduce to one after harmonic modes are
separated.

## 7. Exact retained-B ledger

For every positive ghost eigenvalue `lambda`, Gate 695's frozen contour and
measure give

\[
 \mu_B(\mu_B^2\lambda)^{-1/2}\lambda=\lambda^{1/2}.          \tag{12}
\]

Thus the nonzero exact/ghost/`B` block is independent of `xi` and `mu_B` at
the common finite cutoff.  It may be paired before continuation; an isolated
order-zero `B` determinant must not be added later.

The q=0 fields require a separate ledger:

| item | treatment |
|---|---|
| stabilizer ghost `c0` | remove from the Gaussian and quotient the residual 4D gauge group |
| antighost/auxiliary pair `(bar c0,B0)` | contractible residual pair; prime together, or retain together with the frozen compensation |
| one retained `B0` Gaussian | gives `xi^(-1/2)`; `mu_B` cancels with its measure |
| endpoint residual compensation | `N_res(theta,xi)=xi^(h0(theta)/2)` |
| product of all `B0` factors and compensation | exactly one on both `h0=9` and `h0=12` strata |
| exact bosonic image of `c0` at four-momentum zero | zero; there is no bosonic mode available to cancel the stabilizer ghost |
| constant four-dimensional gauge fields | belong to the residual 4D gauge theory; their transverse/flat zero modes are not auxiliary fields |
| harmonic `A5` | physical Wilson-Higgs collective coordinate(s); never cancelled by a ghost |

Consequently the stabilizer jump cannot generate a gauge-parameter
dependence.  For example, comparing enhanced to generic strata, the naive
three-extra-`B0` factor is `xi^(-3/2)` and the residual compensation is
`xi^(+3/2)`.  Their product is one.

## 8. The rank-changing triplet and its Jacobian

Choose the broken gauge directions

\[
 L_1,\quad L_2,\quad {L_3-Y\over\sqrt2}
\]

and the angular Higgs directions `H1,H2,H3`.  The restriction of (2) is

\[
 D_{\rm orb}(\theta)
 =\operatorname{diag}\left(-{\sin\theta\over\sqrt2},
 -{\sin\theta\over\sqrt2},-\sin\theta\right).              \tag{13}
\]

Therefore the raw-template orbit Jacobian is

\[
 J_{\rm orb}^{\rm raw}(\theta)
 =|\det D_{\rm orb}(\theta)|
 ={1\over2}|\sin\theta|^3.                                  \tag{14}
\]

With the eventual physical generator and field metrics this becomes

\[
 \boxed{J_{\rm orb}(\theta)=C\,|\sin\theta|^3},\qquad C>0.   \tag{15}
\]

The cubic zero is invariant; only `C` changes.  This is the finite-complex
mechanism behind the simultaneous three-ghost/three-Higgs jump.  Away from
the enhancement points it is an acyclic three-dimensional orbit complex.
At an enhancement point its torsion section vanishes and is replaced by
three `H0` plus three `H1` residual directions.

This improves the old residual diagnosis: the virtual index does not jump.
But equal ranks are not the same thing as a normalized scalar integral.

## 9. Precise remaining obstruction

The remaining object is a **stratified residual BV pushforward**, not another
bulk determinant.  It must do all of the following in one construction:

1. choose the cochain/field metrics from the resolved generator Gram data;
2. relate the induced continuum gauge measure to Haar measure on the exact
   faithful stabilizer group;
3. pair that quotient measure with the Wilson-Higgs collective-coordinate
   measure so that (15) is obtained with a fixed normalization;
4. give a residual polarization and determinant-line trivialization that is
   continuous through `theta in pi Z`; and
5. retain the interacting four-dimensional residual gauge theory rather
   than replacing it by a dimension count.

The present Card omits the generator Gram/realification package, while the
no-fit successor sidecar now supplies it.  Even with that sidecar, the finite
coefficient `C` in (15) is not numerically determined because the continuum
field measure, faithful stabilizer Haar normalization and collective-
coordinate measure have not yet been related.  A finite lattice metric does
not by itself prove that its scalar is the physical continuum BV measure.
This is the same kind of normalization issue isolated by Gate 700, now with
the important extra fact that the Wilson family has a compensating `H1`
jump.

A single rule such as "prime every zero eigenvalue" fails: it changes rank
at the enhancement points and silently discards the angular Higgs modes.  A
single rule such as "keep every zero eigenvalue" also fails: the stabilizer
ghost integral vanishes and the bosonic collective-coordinate integral is
undefined before quotienting.  The determinant line is well defined; its
scalar evaluation is the open step.

For an intensive Wilson potential on noncompact four-dimensional space, a
finite residual group-volume constant may drop after division by spacetime
volume.  That observation does not authorize deleting the rank-changing
triplet in a determinant normalized at `theta=0`: its near-zero modes produce
the physical massless threshold and the orbit Jacobian (15).  The safe route
is to keep a common finite regulator, perform the equivariant residual
pushforward, and only then take the infinite-volume/potential-density limit.

## 10. Certificate

`GATE761B_ROUTEH_Q0_RESIDUAL_LEDGER_CERTIFICATE.py` verifies:

- the exact matrix form (2) and spectrum (3);
- the electromagnetic kernel and radial-Higgs cokernel (4);
- the generic/enhanced ranks for 36 independent lattice/refinement cases;
- the invariant index eight;
- equality of positive `D^dagger D` and `D D^dagger` spectra under arbitrary
  tested positive cochain metrics;
- the cubic orbit determinant (14);
- Gate 695's nonzero retained-`B` identity; and
- exact residual-`B0` compensation for both `h0=9` and `h0=12`.

Certificate SHA-256:
`0DF4634E198A578DFC86547A85BF3CF9B275F383BDAD86ADBBDCA36A522F48DC`.

No canonical file and no coefficient was changed.
