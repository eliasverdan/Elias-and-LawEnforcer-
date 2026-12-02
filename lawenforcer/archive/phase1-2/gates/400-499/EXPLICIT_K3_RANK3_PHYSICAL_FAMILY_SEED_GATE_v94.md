# Explicit marked-K3 / generic rank-three E6 family seed (Script 490)

## 0. Registration and admission boundary

This gate is registered before the canonical Script-490 artifact run.  Script
489 was already consumed by an independent publication build, so the family
construction advances to 490.

The user authorized the next move identified by Script 488: supply a concrete
model-family seed rather than run another invariant scan.  This is explicit
authorization to admit a **new benchmark model datum**.  It is not a theorem
that the original action dynamically selects that datum, and it creates no
new prediction by itself.

The positive deliverable is an exact marked-period/hyperkahler seed and a
fully specified numerical-solve contract.  The following claims remain
forbidden at this gate:

- an action-selected vacuum;
- a numerical Ricci-flat K3 metric;
- a global wall Dirac/APS/Calderon operator or eigensection;
- a Gate-465 physical family;
- matched degree-11/12 coefficients; or
- a programme-wide quotient-Hessian isolation theorem.

All precursor files are written outside `family_data/`.  Atomic promotion to
the Gate-465 eight-file package is allowed only after every common-ID,
two-refinement metric/operator/profile/action/determinant/quotient object has
passed together.

## 1. Central algebraic anchor and root marking

Freeze as the marked wall origin the minimal resolution of

\[
 y^2=x^3+s^4z^4x+z^5(s^7+z^7),
\]

with the (U\oplus E_8(-1)) marking and the published curves
(C_1,\ldots,C_8).  The affine residue convention

\[
 \Omega_{\rm alg}=\frac{ds\wedge dx}{2y}
\]

fixes the phase and orientation of the algebraic holomorphic two-form in the
displayed coordinates.

The finite-(E_6) Cartan order used by Gates 467/474 is not the displayed
(C_1,\ldots,C_6) order.  Script 490 freezes and verifies

\[
 (\alpha_1,\ldots,\alpha_6)=(C_2,C_6,C_1,C_5,C_3,C_4).
\]

Consequently the Gate-467 Weyl vector
(ho=(8,15,21,15,8,11)) corresponds to

\[
 \eta_\rho=-(21C_1+8C_2+8C_3+11C_4+15C_5+15C_6),
\]

for which (eta_\rho\cdot C_j=1) and
(eta_\rho^2=-78).  Serializing (ho) directly against the published
curve order is forbidden.

For the algebraic anchor choose the explicit model value

\[
 H_0=6(S+3F)+\omega_7+\omega_8,
 \qquad H_0^2=130.
\]

Inside a Neron--Severi lattice exactly equal to
(U\oplus E_8(-1)), the registered Cauchy argument must show that the roots
orthogonal to (H_0) are precisely the (E_6) subsystem.  Exact equality of
the displayed polynomial's Neron--Severi lattice and global ample-cone
membership remain numerical/algebraic promotion checks; they are not assumed
proved merely by choosing (N=6).

The Weierstrass equation is the wall origin, not an equation for the generic
rank-three family.  Nonzero complex FI columns leave its Noether--Lefschetz
locus.

## 2. Frozen generic FI datum

Use the 32 SHA-256-generated integer targets already frozen by Script 474.
No target depends on an effective coefficient or empirical observable.  For
each generic target define the exact clearance

\[
 c(Z)=\min_{\alpha\in\Phi(E_6)}
 \|\alpha^TAZ\|_2^2.
\]

Choose the unique maximizer of (c), with the scale/anisotropy score

\[
 s(Z)=\frac{c(Z)}{\lambda_{\max}(Z^TAZ)}
\]

as an independent ordering audit.  The read-only readiness audit found the
same unique target by both rules; this is disclosed because the task is an
explicit construction, not a blind statistical test.

The frozen target is Script-474 index 29,

\[
 Z_{\rm raw}=\begin{pmatrix}
 -1&-1&-2\\
 -2& 1& 1\\
  2& 3&-3\\
  1& 3& 1\\
 -2& 3&-2\\
  0&-3&-3
 \end{pmatrix},
 \qquad
 \widehat Z=Z_{\rm raw}/12.
\]

The canonical run must independently verify:

- exact rank three, with all 20 row (3\times3) minors nonzero;
- (operatorname{tr}(Z_{\rm raw}^TAZ_{\rm raw})=144), so
  (|\widehat Z|_A=1);
- (c(Z_{\rm raw})=9), hence normalized root-wall margin (1/4);
- all 72 root triplets are nonzero;
- mixed (W(E_6)\times SO(3)) stabilizer order one; and
- both degree-11 invariant directions are nonzero at the seed.

The outer diagram involution remains discrete and is not gauged on the
current pointed/Wilson-framed branch, as proved by Script 478.

## 3. Kähler-axis and frame convention

In the registry triplet frame choose

\[
 e_K=\frac{(1,2,4)}{\sqrt{21}},\qquad
 e_2=\frac{(2,-1,0)}{\sqrt5},\qquad
 e_3=\frac{(4,8,-5)}{\sqrt{105}},
\]

which is a right-handed orthonormal frame.  Apply the unique stored Weyl
element putting the (e_K) periods into the fundamental marked chamber, with
lexicographic group index 8783.  Freeze

\[
 Z_0=\frac1{12}\,w_{8783}Z_{\rm raw}(e_K,e_2,e_3).
\]

Column one is the Kähler-period direction and columns two and three are the
real and imaginary holomorphic-period directions.  The run must verify the
six simple-root Kähler pairings are proportional to
((4,3,3,5,3,8)>0).  It must also record that no (E_6) root has zero
complex period at (Z_0): this is a generic smooth hyperkahler deformation,
not the original algebraic complex structure with holomorphic exceptional
curves.

## 4. Exact period-plane completion and two-jets

Let (P=(p_1,p_2,p_3)) be the normalized oriented positive frame at the
marked wall origin, orthogonal to the (E_6(-1)) root basis (C).  In the
abstract basis (P\oplus C), use intersection metric

\[
 \eta=I_3\oplus(-A).
\]

For any FI matrix (Z) in the registered chart define

\[
 B(Z)=Z^TA^{-1}Z,\qquad
 R(Z)=(I_3+B(Z))^{1/2},\qquad
 N(Z)=-A^{-1}Z,
\]

and the frame coefficient matrix

\[
 V(Z)=\binom{R(Z)}{N(Z)}.
\]

Then

\[
 V(Z)^T\eta V(Z)=I_3,
 \qquad C_i\cdot V_\alpha(Z)=Z_{i\alpha}.
\]

This supplies an exact oriented positive-three-plane completion in the marked
(P\oplus E_6(-1)) subspace.  First and second derivatives of (R) are fixed
by the Sylvester equations

\[
 R R_i+R_iR=B_i,
\]

\[
 R R_{ij}+R_{ij}R=B_{ij}-R_iR_j-R_jR_i.
\]

Script 490 must serialize (V,DV,D^2V) for all 18 ambient FI coordinates and
verify the zeroth-, first- and second-derivative orthonormality identities.

This period construction does not itself produce coordinate charts, a
Ricci-flat metric array, or global discriminant clearance in all of the K3
lattice.  Those are separate numerical promotion conditions.

## 5. Physical quotient chart and derivative stencil

Use the (A)-metric

\[
 \langle H,K\rangle_A=\operatorname{tr}(H^TAK)
\]

on the 18-dimensional FI space.  The three continuous frame-orbit directions
are (Z_0J_a).  The horizontal space is

\[
 \mathcal H_{Z_0}=\{H:\operatorname{skew}(Z_0^TAH)=0\},
\]

of dimension 15.  Construct its deterministic (A)-orthonormal basis by
lexicographic projection and Gram--Schmidt, with the radial direction first.
Require

\[
 G^TgU=0,\qquad U^TgU=I_{15}.
\]

Freeze the chart ball (|y|_2\le1/16) in
(Z(y)=Z_0+\operatorname{unvec}(Uy)).  Since every root has
(alpha^TA\alpha=2), the full ball has certified root clearance

\[
 \|\alpha^TAZ(y)\|_2
 \ge \frac14-\frac{\sqrt2}{16}>0.
\]

Rank three must likewise remain error-separated throughout the ball.

### 5.1 Local coefficient-probe design

**Pre-evaluation strengthening.**  Reuse the 39 exact Script-474 evaluation
fixtures (F_f) and freeze two nested local probe sets

\[
 Z_f^{(D)}=\frac{Z_{\rm raw}}{12}+\frac{F_f}{D},
 \qquad D=192,384.
\]

Their integer representatives are

\[
 P_f^{(D)}=(D/12)Z_{\rm raw}+F_f.
\]

At both denominators require all 39 probes to be rank three, off every one of
the 72 (E_6) root walls and in the marked positive Kähler chamber.  Evaluate
the frozen unnormalised Reynolds bases on the integer representatives and
require, at both Script-474 certificate primes,

\[
 \operatorname{rank}E_{11}=2,
 \qquad \operatorname{rank}E_{12}=39.
\]

This is a local **probe sufficiency** certificate only.  It supplies an
invertible design once the microscopic homogeneous action values are
computed; it does not supply those values or any coefficient.

For (n=15), store the complete central value/gradient/Hessian stencils at

\[
 h=2^{-6},\qquad h/2=2^{-7}.
\]

Each level has

\[
 1+2n+4\binom n2=451
\]

nodes; the shared center gives 901 unique nodes.  Every node must be checked
for rank, root-wall clearance and chart inclusion.  These are physical FI
coordinates, not regulator or spatial mesh coordinates.

## 6. Full-moduli and numerical-solve boundary

The fixed-volume K3 metric moduli space has 57 real directions.  The
15-dimensional FI quotient slice therefore leaves 42 fixed-volume K3
directions frozen by this benchmark model.  Any Hessian obtained only on the
stored slice is conditional on that freezing; it is not programme-wide
isolation.  Add volume separately if it is active, and add every profile and
amplitude direction required by Gate 465.

The next numerical construction must use a reproducible locked environment
and two nested spatial refinements.  Before promotion it must:

1. realize the resolved algebraic anchor and the generic period family in a
   compatible atlas/mesh and certify the full marking, Kähler interval and
   global discriminant clearance;
2. solve the Ricci-flat/definite-triple equations and all 15 first plus 120
   symmetric second variational equations;
3. solve the harmonic/Hermitian--Yang--Mills line connections and jets;
4. build the collar, cap, Dirac, tangential, APS and independent Calderon
   matrices;
5. solve and normalize the wall eigensections and scalar/Delta/Higgs profiles;
6. evaluate the seven complex overlaps and physical two-jets; and
7. only later add determinant/action/counterterm derivatives through radial
   order 12 for the Script-488 coefficient match.

Registered fine-level targets include: atlas/cocycle (\le10^{-10}), volume
and (E_6)-period error (\le10^{-8}), Monge--Ampere RMS (\le10^{-4}),
Ricci RMS (\le10^{-3}), fine residuals at most (0.6) of coarse,
hyperkahler algebra defect (\le10^{-6}), first/second-jet finite-difference
disagreement (\le10^{-3}/10^{-2}), HYM/Hodge residual (\le10^{-6}),
projector/Green/Hermiticity residual (\le10^{-9}), Dirac and boundary-trace
residual (\le10^{-8}), error-separated gaps, and overlap refinement closure
within 1 percent in magnitude and 0.01 radian in invariant phase.

Script 490 audits the local runtime.  Absence of a credible K3 PDE/mesh/
eigensolver stack fires the admitted-seed/numerics-blocked exit; it is not
cured with a finite-dimensional surrogate.

## 7. Registered exits

1. **A -- seed admitted and numerics ready:** every exact seed/chart/stencil
   test passes and the locked numerical environment is present.
2. **B -- seed admitted, numerical realization blocked:** every exact
   seed/chart/stencil test passes, but the real K3 metric/operator stack or
   atlas realization is absent.  This licenses construction of that stack,
   not `family_data/` promotion.
3. **C -- FI seed invalid:** rank, root clearance, stabilizer, quotient or
   derivative identities fail.
4. **D -- marking/anchor inconsistency:** the published curve order,
   Cartan order, algebraic origin or generic-period interpretation conflict.
5. **E -- global completion obstruction:** the local period seed is valid but
   no smooth marked K3 completion can satisfy the global lattice/Kähler data.
6. **F -- provenance inconsistency:** parent hashes, package IDs, frozen
   registry, quotient or no-fit claims disagree.

## 8. Registered artifacts

Script 490 writes only under
`model_family_seed_data/sc490_marked_k3_rank3/`:

1. `manifest.json`;
2. `algebraic_origin.json`;
3. `generic_fi_seed.npz`;
4. `period_frame_family.npz`;
5. `quotient_chart.npz`;
6. `c2_stencil.npz`;
7. `local_coefficient_probe_design.npz`;
8. `two_refinement_solver_contract.json`;
9. `dependency_census.json`;
10. `promotion_gap.json`;
11. `source_provenance.json`; and
12. `hashes.json`.

All files carry one common ID, are timestamp-free and reproduce byte-for-byte.
Required manifest flags are

```text
model_seed_admitted=true
new_model_datum_admitted=true
action_selected=false
physical_family=false
full_k3_moduli_isolation=false
family_data_written=false
empirical_targets_used=[]
```

## 9. Evaluation result

**Script 490: 112/112, Exit B -- seed admitted; numerical realization
blocked.**  The final unchanged rerun reproduces package
`sc490-f7f555287ac2d5d577d6` byte-for-byte.

### 9.1 Exact admitted model seed

The admitted datum is a concrete marked-K3 / generic-rank-three FI model
seed, not an action-selected vacuum and not a fit.  Its algebraic origin is
the minimal resolution of

\[
 y^2=x^3+s^4z^4x+z^5(s^7+z^7),
 \qquad \Omega_{\rm alg}=\frac{ds\wedge dx}{2y},
\]

with the registered \(U\oplus E_8(-1)\) marking and \(N=6\) wall anchor.
The audit corrects and freezes the curve order used by Gate 467,

\[
 (\alpha_1,\ldots,\alpha_6)=(C_2,C_6,C_1,C_5,C_3,C_4),
\]

so the Weyl-vector class has pairings \(+1\) with all six simple curves and
square \(-78\).  Exact enumeration finds all 240 \(E_8\) roots and exactly
72 roots in the \(E_6\) complement.  The \(N=6\) anchor has square 130 and
the registered lattice inequality excludes every unintended orthogonal
root, conditional on the stated Neron--Severi marking.

Gate-474 candidate 29, normalized by \(1/12\), is the unique maximum-root-
clearance member of the frozen 32-candidate registry.  It has rank three,
all twenty row minors nonzero, all 72 root-period triplets nonzero, trivial
mixed Weyl--\(SO(3)\) stabilizer, nonzero values in both degree-11 Reynolds
directions and normalized root-wall margin \(1/4\).  The unique positive-
chamber representative has Weyl index 8783 and simple-root Kahler
numerators \((4,3,3,5,3,8)\).  No \(E_6\) root remains holomorphic in the
selected complex structure; the generic seed therefore leaves the fixed
Weierstrass Noether--Lefschetz locus, as required by its interpretation.

### 9.2 Completed exact family geometry

The abstract hyperkahler period frame is completed explicitly and is
\(C^2\) in all 18 ambient FI coordinates.  Its frame, 18 first jets and 324
ordered second jets satisfy the differentiated orthonormality equations at
residuals below \(4.1\times10^{-14}\).  Quotienting the three continuous
hyperkahler rotations gives a deterministic 15-dimensional horizontal
chart; its basis is orthonormal, horizontal and begins with the unit radial
direction.

The complete centered second-derivative design is serialized at
\(h=2^{-6}\) and \(2^{-7}\): 451 nodes at each refinement, 901 distinct nodes
after sharing the center.  Every node remains rank three and off all 72 root
walls.  The registered chart retains positive certified root-wall and rank
margins.

The 39 local Script-474 fixtures are also realized at the two nested safe
denominators 192 and 384.  All 78 probes remain rank three, root-wall-free
and inside the positive marked Kahler chamber.  The resulting degree-11 and
degree-12 designs have ranks \(2/2\) and \(39/39\), respectively, at both
certificate primes and at both refinements.  Therefore neither the chosen
generic FI geometry nor local probe identifiability is any longer the
coefficient-matching obstruction.

### 9.3 Promotion boundary and next construction

The result does **not** populate `family_data/`.  The physical Gate-465
package remains \(0/8\), microscopic homogeneous action values remain
absent and the matched coefficient count remains \(0/41\).  The 15-dimensional
FI quotient chart freezes 42 of the 57 fixed-volume K3 moduli directions, so
this is not a full-K3-moduli isolation theorem.  The exact surface's full
Neron--Severi/ample-cone certification and a global period-to-atlas
realization are also still open.

The local runtime has NumPy but no complete desingularization, mesh,
PETSc/PDE or SLEPc stack.  The next licensed construction is therefore the
locked period-to-atlas / crepant-resolution realization followed by a
two-refinement Ricci-flat metric solve.  Only after that can one construct
the harmonic connections, common-domain Dirac/APS/Calderon family,
normalized modes and profiles, seven complex overlap two-jets, and the
scheme-fixed action/determinant/counterterm data through radial order 12.
Those data, evaluated on the already full-rank probe design, are what can
turn the exact \(2+39\) basis into 41 matched coefficients and a physical
quotient-normal Hessian.

No empirical target was used, no coefficient was fitted, no prediction was
upgraded, and `family_data/` was unchanged.

### 9.4 Process record

The registration preceded artifact evaluation.  The first launch stopped
on an indentation error before writing any artifact.  After repair, the
first complete evaluation was 111/112 because provenance check P11 searched
for a shorthand (`0/41`) not literally present in the Gate-488 prose; every
mathematical and artifact check passed.  P11 was strengthened to test the
actual committed Gate-488 anchors: Exit 4, family census \(0/8\), physical
design rank zero and nullity 41.  The first source-changed rerun then passed
111/112 solely because byte identity with the pre-repair package was
correctly false.  The required second unchanged rerun passed all 112 checks
and established the final package ID above.  No scientific threshold,
candidate, normalization or verdict was changed during these repairs.
A later post-propagation regression was terminated by the command wrapper at
124 seconds before it returned any check result.  It was relaunched unchanged
with a larger execution window and passed 112/112 at the same package ID; the
timeout was operational, not a certificate failure.
