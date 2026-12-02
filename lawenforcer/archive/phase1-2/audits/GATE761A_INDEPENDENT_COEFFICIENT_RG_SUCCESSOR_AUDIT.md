# Gate 761A independent-coefficient RG successor audit

**Date:** 2026-09-01  
**Status:** noncanonical successor audit; no physical point and no coefficient
fit  
**Scope:** maximal Gaussian Card A, amended by the strict-graph BFV shear and
broken-sector `F_(mu5)` cohomology audits  
**Hard verdict:** **EXIT X / 761A-RG-NOT-EVALUABLE -- THE LIGHT
FOUR-DIMENSIONAL GAUGE/YUKAWA/MAJORANA SUBSYSTEM AND TWO CONDITIONAL ZERO
IDEALS ARE KNOWN, BUT THE FULL CARD-A ANOMALOUS-DIMENSION MATRIX, BFV QUARTET
DOMAIN AND KK THRESHOLD MAP ARE NOT DEFINED**

## 1. Decision

The maximal Card-A list can now be separated much more sharply than at Gate
761.  Its `370+2` continuous serialized coordinates are not `372` light
couplings.  They contain four different kinds of data:

1. three combinations become the light Standard-Model gauge couplings, while
   the matched Wilson functional supplies the light Higgs potential and the
   bridge/neutral Schur complements supply light Yukawa, Majorana or Weinberg
   matrices;
2. many coefficients affect only KK poles, residues and threshold matching;
3. some kinetic and family coordinates are removable normalization or
   stabilizer directions, although their scale-dependent removal contributes
   anomalous dimensions to canonical couplings; and
4. finite normal contacts, the full gauge quartet and several threshold
   responses are not operators with defined beta functions until a regulator
   and BFV domain are selected.

The strongest exact RG conclusions are:

\[
 \boxed{c_{w^nA_5^2}=0\ \Longrightarrow\
        \beta_{c_{w^nA_5^2}}=0\quad(n\geq0)}                 \tag{1}
\]

for every **local undifferentiated** Wilson-Higgs potential operator in a
local Ward-preserving five-dimensional scheme, and

\[
 \boxed{C_{\Delta B=1,2}=0\ \Longrightarrow\
        \beta_{C_{\Delta B=1,2}}=0}                          \tag{2}
\]

on the anomaly-free compensated-particle-triality subspace with
triality-equivariant threshold matching.

Equation (1) does not set the allowed `F_(mu5)` Higgs wave-function
coefficient to zero, and it does not set the finite nonlocal Wilson potential
to zero.  A later faithful-quotient splitting/bordism theorem upgrades
equation (2): the complete four-dimensional endpoint gauge--triality
Dai--Freed character vanishes on every admitted `H x Z3` bundle, including
non-liftable `H` sectors.  The remaining qualification is the actual
five-dimensional graph regulator/domain and its six-dimensional
relative/cornered Pfaffian holonomy.  Thus the endpoint RG ideal is exact,
while its use in the complete graph quantum theory remains conditional on
operator-level equivariant regularization.

The new strict point BFV shear preserves the graph-local support premise at
the transverse bosonic level.  A finite collar that transports a short-edge
normal field strength into the long edge does not: the long transporter
contains the Wilson `A_5`, generates infinitely many Higgs insertions and
reopens the firewall.  The point shear therefore strengthens the local
argument, but it does not supply the missing `A_5,c,bar c,B` domains or the
one-loop determinant.

No numerical Card-A beta trajectory is presently licensed.  This is an
evaluability stop, not evidence that the two protected ideals fail.

## 2. Scale separation and classification rule

The word “running” refers to three distinct operations which must not be
identified.

### 2.1 Five-dimensional Wilsonian running

Above compactification, each edge is a nonrenormalizable five-dimensional
EFT.  Bulk power counterterms and boundary logarithms are scheme- and
regulator-dependent.  The six bulk inverse couplings, local boundary
kinetics, bulk masses and junction matrices are Wilsonian matching
coordinates.  Their beta functions cannot be replaced by one four-dimensional
KK-layer coefficient.

### 2.2 Spectral threshold response

Around `1/L`, `1/ell_w` and each coupled pole, the complete determinant must
be matched onto a lower-dimensional EFT.  A Card-A coefficient may change a
pole or residue while disappearing from the light action.  It is then a
genuine heavy response, not a light running coupling and not a redundant
zero.

### 2.3 Light four-dimensional running

Below the first retained KK pole, canonical light fields have the ordinary
four-dimensional local couplings

\[
 g_1,g_2,g_3;\quad Y_u,Y_d,Y_e,Y_\nu;\quad M_R;
 \quad m^2,\lambda;\quad \kappa\ \hbox{below singlet thresholds},          \tag{3}
\]

with the appropriate members removed in each threshold phase.  Kinetic
matrices can be set to the identity at each scale; their information then
appears in anomalous dimensions.  The boundary coordinates are inputs to the
matching map for (3), not extra light particles.

The classification below uses:

- **light:** an independent coupling of the local EFT below the first KK
  threshold;
- **threshold:** a coefficient distinguishable through heavy spectra,
  residues or matching, but absent as an independent dimension-four light
  coupling;
- **redundant/stabilizer:** removable by a declared field/basis change or
  invisible on a specified boundary plane; induced counterterms and
  anomalous dimensions must still be retained; and
- **undefined:** no closed operator/domain, regulator or finite-order basis
  currently exists on which a beta function could be assigned.

These labels can overlap by resolution.  For example, a raw boundary Higgs
coefficient is a five-dimensional threshold datum, while one combination of
it becomes the light Higgs residue and is then a removable kinetic
normalization with a non-removable anomalous dimension.

## 3. Maximal Card-A coefficient ledger after the new audits

| Card-A block | serialized size | light four-dimensional image | threshold/heavy content | redundant, stabilizer or undefined content |
|---|---:|---|---|---|
| lengths | 2 | set matching scales only | all KK masses and propagation | fixed backgrounds, not beta-function couplings; radion evolution undefined |
| bulk gauge | 6 real | contributes to three `g_3,g_2,g_1` combinations | orthogonal combinations determine profiles and KK thresholds | five-dimensional beta functions regulator-dependent and uncomputed |
| tangential boundary gauge | 10 real | contributes to the same three light gauge combinations | endpoint-dependent pole/residue data | no equality or zero is protected; full boundary beta block missing |
| normal boundary gauge | 30 real | one Wilson-Higgs residue combination | broken-vector and generic-momentum graph response | raw point-jet basis is overcomplete; full BFV/Wentzell operator undefined |
| bulk fermion masses | 12 ordered eigenvalues | enter matched light residues and Yukawas, not light masses directly | localization, quasi-zero alarms and every fermion KK threshold | eigenvalue chart alone is not RG closed at degeneracies; moving family frame required |
| boundary fermion kinetics | 17 matrices, 180 real | produces effective light residue matrices, then canonical anomalous dimensions | all long/far and orthogonal Schur-response directions | light kinetic matrices are coordinate redundancies; full 17-block beta system absent |
| charged bridges | five complex `3 x 3`, 90 real | helps match `Y_u,Y_d,Y_e,Y_nu` | coupled heavy poles and residues | raw bridges are not equal to effective Yukawas; vertex anomalous dimensions absent |
| neutral mass | symmetric `6 x 6`, 42 real | matches an effective `M_R` or `kappa` after Schur/threshold reduction | high--long and long--long neutral poles, phases and Pfaffian response | `M_ll=0` is an allowed, unprotected slice; Nambu anomalous dimension and source term absent |
| CS/eta/regulator signs | discrete lattice and branches | only matched topological phases survive | quantized jumps at mass-sign crossings | no continuous beta; faithful-quotient eta domain remains undefined |
| boundary theta representatives | 10 angles before quotient | matched low theta invariants, especially `bar theta_QCD` | finite chiral rotations and heavy thresholds | CP-even Card A cannot quotient them; no ordinary perturbative continuous flow is claimed |
| Wilson functional | derived, not counted | matches `m^2`, `lambda` and higher Higgs vertices | finite full-KK determinant | not a local five-dimensional counterterm; currently uncomputed for the coupled card |

The continuous subtotal `6+10+30+12+180+132=370`, plus two lengths, is a
serialization count.  It is not the dimension of the light coupling space or
of a global physical quotient.

## 4. Gauge sector: the precise Card-A reduction

### 4.1 Six bulk plus ten tangential coordinates

At zero-mode order the bulk and tangential data enter three matched
combinations schematically as

\[
 {1\over g_a^2(\mu_*)}=
 {\ell_w\over g_{w5,a}^2}+{L\over g_{H5,a}^2}
 +\sum_b z_{a,b}+\Delta_a^{\rm th}(\mu_*),
 \qquad a=3,2,Y,                                                \tag{4}
\]

with the appropriate subgroup projections and kinetic whitening in the
hypercharge row.  The abstract equation `Y=T_R^3+X` does not itself fix that
canonical projection.

Thus the generic zero-mode map from the sixteen raw gauge-kinetic
coordinates has rank three.  Its thirteen zero-mode-orthogonal directions
are not globally redundant: KK profiles, heavy vector residues and threshold
corrections distinguish them.  The three light combinations have a known
one-loop flow; the sixteen separate five-dimensional/boundary flows do not.

Gauge invariance gives structural mixing rules even before diagrams are
computed:

- non-isomorphic simple factors do not mix in an open edge;
- each tangential non-Abelian boundary coefficient is an independent allowed
  counterterm and can be additively generated;
- the Card-A junction has only one tangential Abelian connection, so there is
  no second independent tangential `U(1)` kinetic-mixing coefficient in this
  domain; and
- normal neutral singlets can mix because they occupy a common
  Standard-Model representation.

### 4.2 The thirty normal coordinates and the BFV quotient

For one momentum-zero bare projector/gluing plane, the strict point shear

\[
 T_Z(q,E)=(q+ZE,E)                                             \tag{5}
\]

is symplectic when `Z=Z^dagger`.  Only the compression

\[
 C=P_WZP_W                                                     \tag{6}
\]

changes that plane.  The exact count is:

| normal block | raw count | distinguishable shear count at `p=0` |
|---|---:|---:|
| short far preserved generators | 3 | 0 |
| junction octet | 3 | 1 |
| junction weak triplet | 3 | 1 |
| junction neutral singlets | 10 | 6 |
| junction charged singlets | 4 | 4 |
| junction leptoquark | 1 | 1 |
| junction Higgs | 1 | 1 |
| long far preserved generators | 4 | 0 |
| far-long Higgs/coset | 1 | 1 |
| **total** | **30** | **15** |

The remaining fifteen directions satisfy `P_W D P_W=0` and are stabilizers
of this one plane.  They must not be called fifteen exact EFT redundancies.
Once tangential Wentzell response is retained, 23 coordinates can be
distinguished at generic momentum; with all endpoint tangential responses,
all 30 can be distinguishable.  The physical compression also runs when the
kinetic metric and hypercharge projector run:

\[
 D C=(DP_W)ZP_W+P_W\beta_ZP_W+P_WZ(DP_W).                     \tag{7}
\]

No beta function for `C` can therefore be obtained by merely projecting a
fixed raw matrix after the fact.

There are two coherent schemes:

1. retain (5), call `Q=q+ZE` the physical trace and build the complete BFV
   theory around the new domain; or
2. keep literal Gate-758 continuity of the raw trace `q` and eliminate normal
   jets order by order, retaining every induced tangential/contact operator.

Nonzero compressed shear data change the literal Gate-758 boundary plane.
Conversely, setting them to zero in the second scheme is not an exact
cohomological zero: allowed divergences are moved into the induced operator
basis.  No finite exact `Z` beta system exists until one of these schemes and
its full quartet domain is chosen.

### 4.3 Broken `F_(mu5)` response

For a broken generator,

\[
 {\cal F}_\mu=F_{\mu5}|_J=D_\mu(A_5|_J)-\partial_5A_\mu|_J+\cdots          \tag{8}
\]

is background-BRST covariant.  Its pieces are not separately invariant.
Consequently `cal F^dagger Z cal F` is an allowed local cohomology class, not
an equation-of-motion zero.

The strict broken-sector ledger contains ten raw responses:

- a charged-singlet Hermitian `2 x 2` form: four real coordinates;
- a broken-neutral real-symmetric `2 x 2` form: three;
- the short leptoquark norm: one;
- the junction Higgs norm: one; and
- the far-long Higgs norm: one.

At light-field order, only

\[
 Z_H^{(0)}={L\over g_{H5,5}^2}
 +z_{H,J}^{\perp}+z_{H,L}^{\perp}
 +\Delta Z_H^{\rm th}                                      \tag{9}
\]

survives as the Wilson-Higgs zero-mode residue.  Its scale derivative is
schematically

\[
 D Z_H^{(0)}=D\!\left({L\over g_{H5,5}^2}\right)
 +\beta_{z_{H,J}^{\perp}}+\beta_{z_{H,L}^{\perp}}
 +D\Delta Z_H^{\rm th}.                                     \tag{10}
\]

The two support coefficients become one light combination; their difference
and the other eight broken entries remain heavy profile/threshold data.  The
four neutral `Y--chi` coordinates are additionally mixed
phase-space/UV-response data, not closed strict-graph coefficients.  Seven
far-end preserved-generator entries vanish on the strict separated domain
and are regulator or order-by-order redundant data.

Canonicalizing `H_c=sqrt(Z_H^(0)) H_0` removes the residue as a raw light
coordinate, but `D log Z_H^(0)` enters every canonical Higgs, gauge and
Yukawa beta function.  Calling the whole `F_(mu5)` block zero would therefore
discard physical information.

## 5. The light four-dimensional one-loop subsystem that is known

The Card-A boundary matrices are general.  The special family-deck textures
`(alpha,beta,a,b,c)` of Gate 741 are **not** imported.  Only its general
covariance and threshold principles, together with the generic SM(+3N)
matrix equations already registered at Gate 341, apply.

Use `g_1=sqrt(5/3) g_Y`, `t=log(mu)`, left-handed family index on the left,
and `H_f=Y_fY_f^dagger`.  Below the first KK pole, while all three singlet
neutrinos are active and no additional light operator is retained,

\[
 16\pi^2 D g_i=b_i g_i^3,
 \qquad (b_1,b_2,b_3)=\left({41\over10},-{19\over6},-7\right). \tag{11}
\]

Gauge-singlet right-handed neutrinos do not change (11).  Defining

\[
 T=\operatorname{tr}(3H_u+3H_d+H_\nu+H_e),                   \tag{12}
\]

the known weak-basis-covariant Yukawa block is

\[
\begin{aligned}
16\pi^2 D Y_u&={3\over2}(H_u-H_d)Y_u+(T-G_u)Y_u,\\
16\pi^2 D Y_d&={3\over2}(H_d-H_u)Y_d+(T-G_d)Y_d,\\
16\pi^2 D Y_\nu&={3\over2}(H_\nu-H_e)Y_\nu+(T-G_\nu)Y_\nu,\\
16\pi^2 D Y_e&={3\over2}(H_e-H_\nu)Y_e+(T-G_e)Y_e,
\end{aligned}                                                  \tag{13}
\]

where

\[
\begin{aligned}
G_u&={17\over20}g_1^2+{9\over4}g_2^2+8g_3^2,&
G_d&={1\over4}g_1^2+{9\over4}g_2^2+8g_3^2,\\
G_\nu&={9\over20}g_1^2+{9\over4}g_2^2,&
G_e&={9\over4}g_1^2+{9\over4}g_2^2.
\end{aligned}                                                  \tag{14}
\]

For a supplied canonical symmetric singlet mass,

\[
 16\pi^2 D M_R=(Y_\nu^\dagger Y_\nu)^T M_R
               +M_R(Y_\nu^\dagger Y_\nu),                    \tag{15}
\]

and below all singlet thresholds,

\[
 16\pi^2D\kappa=-{3\over2}(H_e\kappa+\kappa H_e^T)
 +(2T_\kappa-3g_2^2+\lambda)\kappa,                            \tag{16}
\]

with `T_kappa=tr(3H_u+3H_d+H_e)`.  Equations (11)--(16) preserve matrix
symmetry and are phase-specific.  Between unequal Majorana thresholds, a
hybrid active-singlet-plus-Weinberg EFT is required.

The kinetic-normalization identity is general.  If a Wilsonian coefficient
`Chat_I` has field incidences `N_IF`, then

\[
 C_I^{\rm can}=\widehat C_I\prod_FK_F^{-N_{IF}/2},\qquad
 D\log C_I^{\rm can}=D\log\widehat C_I
 -{1\over2}\sum_FN_{IF}D\log K_F.                              \tag{17}
\]

This is why the 180 boundary kinetic coordinates cannot be compared or set
equal before the complete Schur response is canonicalized.

The light Higgs mass and quartic are genuine couplings after the nonlocal
Wilson functional is matched, but Card A has not produced their boundary
values, wave-function normalization or threshold corrections.  The
dimension-four equations (11)--(16) are therefore not yet a complete light
trajectory, and they cannot be continued upward through the KK region.

## 6. The Higgs firewall: three statements that must remain separate

### 6.1 Exact local zero ideal

For a broken generator, the boundary ghost satisfies

\[
 c^{\hat a}|_\partial=0,\qquad
 \partial_5c^{\hat a}|_\partial\ \hbox{arbitrary},\qquad
 sA_5^{\hat a}|_\partial=\partial_5c^{\hat a}|_\partial+\cdots .          \tag{18}
\]

An undifferentiated local `A_5` polynomial is not in `H^0(s|d)`.  Multiplying
it by the high scale does not change its cohomology class.  Therefore every
local `w^n A_5^2`, including `w^2 H^dagger H`, remains an exact zero ideal
at all loop orders **provided** the full domain and regulator preserve the
five-dimensional Ward identity.

This is the narrow, rigorous answer to the first requested question: **yes
for the local counterterm coefficient**.

### 6.2 Allowed Higgs wave-function running

Equation (8) is gauge covariant, so `F_(mu5)^2` is allowed and generally
runs.  The Higgs entries in (9) alter canonical normalization, gauge and
fermion couplings, and the conversion of Wilson curvature into a physical
mass.  Their zeros are not protected.  A singular or rapidly varying kinetic
Schur complement can invalidate an inference about the canonical mass even
while the local potential ideal (1) remains true.

Thus “no local `w^2 H^dagger H`” does not mean “no high-scale dependence in
all Higgs observables.”  The full physical insulation theorem additionally
needs a positive uniformly nonsingular residue.

### 6.3 Finite nonlocal Wilson functional and short-edge response

Finite propagation gives

\[
 \Delta V(\theta,w)=L^{-4}\left[
 F_\infty(\theta)+O((wL)^{-1})+O(e^{-c wL})\right]              \tag{19}
\]

under the Gate-758 locality, positivity, gap and fixed-`L` premises.  This is
not a local beta function: the Fourier coefficients of `F(theta)` are finite
threshold outputs of the complete spectrum.  The short edge either decouples
as a Neumann stub or saturates to a Dirichlet wall, so (19) contains no
positive power of `w`; logarithms can enter through running dimensionless
couplings.

The full coupled Card A has not yet proved the positive domain, uniform gap,
kinetic Schur bound or complete determinant needed for (19).  Gravity may
also make `L=L(w)`.  Hence the stronger claim that the **canonically
normalized physical Higgs mass** has no positive-power-`w` channel remains
conditional, even though the local ideal is exact.

### 6.4 Strict point shear versus a finite collar

At the exact graph vertex, (5) is an `H=G_SM`-equivariant local canonical
map.  Both edge restrictions see the same ghost, so cross-edge point blocks
are background-BRST closed.  The map introduces no field spanning the two
open interiors.  It therefore preserves the strict support and microscopic
point-locality premises at the transverse bosonic level.

A finite collar is different.  The edge gauge transformations are
independent away from the vertex, so a cross-edge pairing requires a common
collar group or parallel transport.  The long transporter contains the full
long `A_5`, including the Higgs four.  Expanding it produces an infinite
tower of Higgs insertions.  Such a collar is new Higgs-sensitive spanning UV
structure; equation (19) cannot simply be inherited.

Even for the point shear, the firewall is not fully discharged: the map acts
only on `(A_mu,E)`, not the independent gauge-fixed `A_5` conormal, ghosts,
antighosts, auxiliary field or their determinant.  A full BFV lift is the
minimal missing domain theorem.

## 7. Particle triality and baryon operators

All serialized Card-A quadratic coefficients are neutral under compensated
particle triality when the Gate-759 boundary action is used:

- gauge and kinetic forms are bosonic neutral operators;
- same-representation charged bridges carry matching phases;
- both high and long neutral singlets are neutral, so the entire symmetric
  `6 x 6` neutral mass form is allowed; and
- the point BFV shear is an `H`-intertwiner and introduces no charged field or
  spurion.

On gauge-invariant light operators the action is

\[
 {\cal O}\longmapsto\omega^{4B({\cal O})}{\cal O}.             \tag{20}
\]

Equivariance of the RG vector field gives, for any triality charge `q`,

\[
 \beta^A(\omega^{q_B}g^B)=\omega^{q_A}\beta^A(g).              \tag{21}
\]

When every charged spurion/coefficient vanishes, a neutral loop cannot source
a charged operator.  Since `4 Delta B` is nonzero modulo three for
`Delta B=1,2`, equation (2) follows to all perturbative orders.  It also
applies to mixing: the anomalous-dimension matrix is block diagonal in
triality charge, though it can be completely general within one charge
block.

The theorem survives a threshold if and only if the matching map is
triality-equivariant.  Complete symmetry multiplets and degenerate
symmetry-covariant blocks must be removed together; an arbitrary sequential
projection need not preserve the Ward identity.  Quantized ordinary gauge
Chern--Simons terms are triality neutral and cannot cancel a nontrivial
discrete character.

The answer to the second requested question is therefore:

\[
 \boxed{\Delta B=1,2\text{ is a conditional exact RG zero ideal}.}        \tag{22}
\]

It is established for the ordinary Gate-759 domain and every computed
localized continuous, Witten, refined-triality and covering parity sector.
It is not yet an unconditional global theorem because the non-liftable
faithful-quotient bundles, full eta/Pfaffian branch and regulator domain are
not defined.  A finite-collar UV completion or any added mediator must be
re-audited; its endpoint parities and regulator signs cannot be assumed
harmless.

## 8. Structural beta forms for the remaining allowed coefficients

Symmetry fixes covariance but not numerical anomalous dimensions.

### 8.1 Family kinetic and bridge matrices

In common bulk family frames, the most general scale derivatives have the
covariant form

\[
 D K_s=\Gamma_s^\dagger K_s+K_s\Gamma_s+\Pi_s^{\rm div},       \tag{23}
\]

and

\[
 D\lambda_a=\Gamma_{h,a}\lambda_a+lambda_a\Gamma_{l,a}
 +V_a,                                                         \tag{24}
\]

where `V_a` is the genuine vertex counterterm in the chosen convention.
Equations (23)--(24) preserve Hermiticity and basis covariance but do not
determine `Gamma`, `Pi` or `V`.  No family symmetry of Card A sets individual
entries equal or zero.

The full bridge-zero subspace may acquire an enhanced separate-edge fermion
number only after every other high--long fermion mixing is also removed.
That stronger symmetry has not been registered as a Card-A zero ideal.  In
particular, charged and neutral off-diagonal gauge responses are not
generically zero under RG once fermion bridges are present.

### 8.2 Neutral mass matrix

For the general symmetric neutral block, covariance permits

\[
 D{\cal M}_N=\Gamma_N^T{\cal M}_N+{\cal M}_N\Gamma_N+S_{\not L}.            \tag{25}
\]

The source vanishes only if the remainder of the declared theory has an
exact lepton number.  Card A allows lepton-number violation, so a zero
long--long block or a special rank/texture is not protected.  After the long
states are eliminated, (25) must be converted through the neutral Schur
complement and canonical residues before applying the light equation (15).

### 8.3 Bulk mass eigenvalues and moving frames

The twelve ordered numbers serialize four whitened Hermitian mass matrices.
A one-loop counterterm is a matrix before rediagonalization.  Away from
degeneracy, its diagonal part runs the eigenvalues and its off-diagonal part
rotates every boundary matrix.  At degeneracy the eigenvector frame is a
stabilizer coordinate and an orbit-covariant matrix beta function is
mandatory.  Twelve scalar beta functions alone cannot close the Card-A
family quotient.

### 8.4 Topological coordinates

The quantized CS/eta entries have no continuous beta between spectral
mass-sign crossings.  They can jump only by their quantized parity-anomaly
increments.  Boundary theta representatives and fermion phases must be
matched in a common anomalous-rotation convention.  None enters the CP-even
determinant magnitude, but omitting them prevents an EDM or global-triality
claim.

## 9. Minimal missing anomalous-dimension data

A numerical independent-coefficient RG evolution needs the following data;
each item is currently absent.

1. **Full gauge BFV heat-kernel block.** A background-field gauge-fixing
   fermion and common domains for transverse/longitudinal `A_mu`, independent
   `A_5`, `c,bar c,B`, followed by the divergent two-point functions for the
   six bulk and ten tangential coefficients.
2. **Normal-response beta block.** In a frozen scheme, the matrix
   `beta_Z` or `beta_C` for every retained shear/cohomology block, including
   the two Higgs supports, their mixing with the bulk `Spin(5)` normalization,
   and all induced counterterms if normal jets are eliminated.
3. **Fermion two-point functions.** Four bulk Hermitian mass-matrix beta
   functions and the seventeen boundary kinetic-matrix divergences, with the
   anti-Hermitian connection that transports the common family frame.
4. **Boundary vertex and neutral Nambu block.** Five complex `3 x 3` bridge
   vertex counterterms, the Hermitian neutral kinetic anomalous dimension and
   the symmetric `6 x 6` mass beta/source in one Pfaffian convention.
5. **Spectral matching Jacobian.** Threshold maps from all Card-A coordinates
   to `g_i`, canonical residues, `Y_f`, `M_R/kappa`, Wilson Fourier
   coefficients and higher-dimensional light operators, with smooth
   decoupling through each coupled pole.
6. **Light Higgs and omitted-operator closure.** The matched `m^2,lambda`,
   Higgs anomalous dimension and a declared canonical-dimension/loop basis.
   Card A alone is insufficient for EDM, flavour and precision holdouts.
7. **Topological threshold map.** The now-anomaly-free faithful endpoint
   representation still needs the five-dimensional graph eta/Pfaffian branch,
   regulator representation and mass signs, and quantized CS/theta shifts at
   every crossing.
8. **Error and domain control.** A cutoff/subtraction prescription, numerical
   and truncation errors, positivity of the kinetic Schur complement, a
   uniform unwanted-pole gap and fixed-`L` or radion dynamics.

The truly minimal calculation for the two requested ideals is smaller but
   still unfinished: items 1--2 are needed to turn the point shear into a full
   Ward-preserving gauge theorem, and item 7 is needed to transport the now-
   closed topology-general endpoint triality character through the regulated
   graph determinant.  Items 3--6 are additionally required for an actual
   Card-A trajectory or Gate-761 re-entry.

## 10. Evaluability and no-fit verdict

| question | answer |
|---|---|
| Are the three light gauge beta coefficients known? | yes, below the first KK threshold |
| Are generic light Yukawa, active-`N` Majorana and below-`N` Weinberg matrix equations known? | yes, phase by phase |
| Are raw Card-A coordinates the light couplings? | no |
| Is the full `370+2` one-loop beta vector known? | no |
| Is `w^2 H^dagger H` an exact local zero ideal? | yes, conditionally on the complete local Ward-preserving domain/regulator |
| Does `F_(mu5)` vanish with it? | no; one Higgs-residue combination is unavoidable and running |
| Is the finite Wilson potential zero? | no; it is a nonlocal spectral threshold functional |
| Does strict point BFV shear preserve point locality/support? | yes for the transverse bosonic map; the full quartet remains open |
| Does a finite transported collar inherit the firewall? | no; it is new Higgs-sensitive spanning UV structure requiring a fresh proof |
| Do `Delta B=1,2` coefficients form an RG zero ideal? | yes for the anomaly-free endpoint theory; the complete graph threshold map must still be equivariant |
| Is the topology-general four-dimensional faithful-quotient endpoint anomaly closed? | yes |
| Is the five-/six-dimensional graph eta/Pfaffian transport closed? | no |
| Was any coefficient fitted? | no |

The hard result is

\[
 \boxed{\text{EXIT X / 761A-RG-NOT-EVALUABLE}.}                \tag{26}
\]

This audit does not license a numerical Card-A flow, Gate-761 re-entry or
Gate 762.  It does identify a viable change of course: calculate the full
point-BFV gauge anomalous-dimension block first.  That single calculation
would simultaneously decide the normal-coordinate quotient, the running
Higgs residue and the regulator-level local firewall.  The fermion/Nambu and
spectral threshold blocks would then be the remaining ingredients of a full
matched trajectory.

## 11. Provenance and primary-source boundary

The local inputs are frozen by SHA-256:

| input | SHA-256 |
|---|---|
| maximal Card-A specification | `67276aa712c5eb9c49ae5c35d3d72ed07c066a763ab9d749f0c9975b02aaa1f3` |
| minimal graph-basis audit | `13114f5014ce3ed6e54fc1c5d750c7854c9007246c1a887db2561951f02b1509` |
| strict-graph BFV shear audit | `70d1d18b6572babbe2dc57faead7b2db02b695ac6fd8dbf2e2cb9770d1de3978` |
| broken `F_(mu5)` cohomology audit | `af1fa943cb34269eeb4351cf0dd0d26cc90c9da6f9cbb4b2a33129e2ff108442` |
| Gate 741 independent-coefficient RG | `5759a76bd948cf98a2edd2cae2e3b0acf4aa6ed83792699cd2fc54bc70b69c85` |
| Gate 755 boundary RG/eta | `5de5f1a87e4937ae8a708af3a0dfc85415be52a28b0257167e6f74c0d0a93623` |
| Gate 758 two-domain dynamics | `dd387713e3316bd37daa8f2ada9da236ca6c5b04b1764f1f259906f15f8d2328` |
| Gate 759 fermion/triality | `225f56deba513460c42139cc4e39da063103213b6c465631d44e8449c6ad1855` |
| Gate 341 light one-loop EFT | `25eb9ec8f57b6868d22b912cf4ce8e889d073566eb466b1fea122bd4b75008dd` |

The boundary self-adjointness framework is from Kostrykin and Schrader,
[*Kirchhoff's Rule for Quantum Wires*](https://arxiv.org/abs/math-ph/9806013).
The singular/thin-brane limitations and order-by-order EFT treatment are
documented in [hep-th/0302023](https://arxiv.org/abs/hep-th/0302023) and
[hep-ph/0601222](https://arxiv.org/abs/hep-ph/0601222).  The local orbifold
Higgs-mass zero and surviving wave-function terms are supported by
[hep-ph/0206029](https://arxiv.org/abs/hep-ph/0206029) and
[hep-th/0204223](https://arxiv.org/abs/hep-th/0204223).  Generic seesaw
matrix running and sequential thresholds are treated in
[hep-ph/0501272](https://arxiv.org/abs/hep-ph/0501272).  The present
coefficient classification, BFV quotient and Card-A application are local
derivations rather than claims copied from those sources.

## Machine-readable summary

~~~json
{"decision":{"code":"761A-RG-NOT-EVALUABLE","exit":"X","gate761_reentry_licensed":false,"gate762_licensed":false,"numeric_cardA_flow_licensed":false},"cardA":{"continuous_coordinates_before_lengths":370,"lengths":2,"light_gauge_combinations":3,"normal_raw_coordinates":30,"normal_distinct_shears_at_p0":15,"normal_p0_stabilizer_dimension":15,"boundary_fermion_serialized_matrices":17,"boundary_fermion_raw_real_coordinates":180,"junction_mass_real_coordinates":132},"higgs":{"allowed_Fmu5_wavefunction_running":true,"finite_nonlocal_Wilson_functional_can_be_nonzero":true,"full_canonical_positive_power_w_theorem_closed":false,"local_undifferentiated_w_power_A5_potential_zero_ideal":true,"light_Higgs_residue_combinations":1,"point_BFV_shear_preserves_strict_support_at_transverse_level":true,"short_edge_asymptotic":"saturation plus inverse-wL/exponential corrections","transported_finite_collar_reopens_firewall":true},"triality":{"DeltaB_1_2_zero_ideal_conditional_exact":true,"full_faithful_quotient_eta_closed":false,"point_shear_adds_charged_spurion":false,"threshold_maps_must_be_equivariant":true},"known_one_loop":{"generic_light_Yukawa_matrices":true,"light_gauge_coefficients":["41/10","-19/6","-7"],"Majorana_matrix_above_thresholds":true,"Weinberg_matrix_below_thresholds":true},"missing":{"full_BFV_quartet_heat_kernel":true,"normal_response_anomalous_dimension":true,"fermion_bulk_and_boundary_two_point_blocks":true,"bridge_and_neutral_Nambu_vertex_blocks":true,"spectral_threshold_matching_Jacobian":true,"light_Higgs_and_operator_basis_closure":true,"faithful_quotient_eta_threshold_map":true,"error_gap_and_radion_control":true},"scope":{"coefficient_fit_performed":false,"family_deck_texture_imported":false,"physical_mass_or_lifetime_predicted":false}}
~~~

**VERDICT: EXIT X / 761A-RG-NOT-EVALUABLE.**
