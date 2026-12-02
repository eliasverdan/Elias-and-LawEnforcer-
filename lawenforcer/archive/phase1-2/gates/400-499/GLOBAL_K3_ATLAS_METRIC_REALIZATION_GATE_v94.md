# Global K3 atlas and metric realization gate (v94)

**Script:** `scripts/491_global_k3_atlas_metric_realization.py`

**Registration fixed on 2026-08-05 before the first Script-491 evaluation or
artifact-writing run.**  Everything through the registered exits and artifact
contract below is fixed before evaluation.  The evaluation result is pending.

This gate consumes the admitted Script-490 benchmark package
`sc490-f7f555287ac2d5d577d6`.  The benchmark remains new model data, not an
action-selected vacuum and not an empirical fit.  Script 491 is an acquisition
and realization gate: it must either construct the missing marked global K3
objects at physical grade or identify the first stage at which their
construction is not presently defined.  No exit is preferred in advance.

All Script-491 artifacts must be written under
`k3_realization_data/sc491_global_k3_atlas_metric/`.  The script may neither
create nor modify `family_data/` or `operator_data/`.

## 1. Question and stage boundary

Does the admitted rank-three \(E_6\) coefficient-space datum extend to a
specified root-clear marked positive three-plane in the full marked K3 lattice,
and can that period datum be realized by a common resolved atlas, two nested
meshes, two convergent Ricci-flat metrics, and their complete physical
first/second jets?

The stages are deliberately ordered:

1. correct the Script-490 vector/covector convention and revalidate the local
   \(E_6\) coefficient-space data;
2. certify the global Weierstrass model, its singular-fibre census and an
   explicit crepant/minimal resolution of the \(\mathrm{II}^*\) fibre;
3. certify the partial-\(E_6\) contraction chamber and an ample off-wall
   interval where the committed lattice data support one;
4. construct a marked \(22\)-dimensional K3-lattice period lift and certify
   global root clearance;
5. invert the periods to a common resolved/smoothed atlas and nested meshes;
6. solve the Ricci-flat/definite-triple equations and all registered metric
   variational equations at two refinements.

An existence theorem at one stage is not a numerical or analytic realization
of the next stage.  In particular, global Torelli and Yau uniqueness do not by
themselves provide an atlas, mesh, metric array, connection, operator matrix or
quadrature value.

## 2. Frozen provenance and the Script-490 convention audit

The immediate parent package is

```text
sc490-f7f555287ac2d5d577d6
```

Its transitive package identifiers are frozen as

```text
sc467-796ea99ec436c2fb485d
sc468-5f7e415ba4b9ed531021
sc474-33c0679973ef56c96e6d
sc478-2ed56bad27d51da10239
sc488-b14dc1e78929e28cf39d
```

Script 491 must verify every consumed hash ledger, the Gate-465 family schema,
the selected spatial-operator schema, the Script-490 gate and source, the
root-divisor calculation and the relevant Script-400 source.  Script 400 has no
common-ID artifact package and therefore enters as source-hash provenance only.

Let \(A=A_{E_6}\) be the positive Cartan matrix and let
\(Z\in\mathbb R^{6\times3}\) denote **simple-root coefficient coordinates**.
The physical simple-root period matrix is not \(Z\), but

\[
 P=A Z.
\]

In the abstract basis with intersection matrix

\[
 \eta=I_3\oplus(-A),
\]

the negative-block coefficient matrix, its Gram contribution and the positive
block are therefore

\[
 N=-Z,
 \qquad B=Z^T A Z,
 \qquad R=(I_3+B)^{1/2},
 \qquad V(Z)=\binom{R}{N}.
\]

They obey

\[
 V^T\eta V=I_3,
 \qquad -A N=P=A Z.
\]

The Script-490 formulas

\[
 B=Z^TA^{-1}Z,
 \qquad N=-A^{-1}Z
\]

treated coefficient coordinates as period covectors.  Their internal
orthonormality test was self-consistent, but it reconstructed \(Z\), not the
physical root-period matrix \(P=AZ\).  Script 491 must recompute
\(V,DV,D^2V\)
with the corrected convention and must not inherit the old period arrays as
physical data.

### 2.1 Script-490 content retained before evaluation

The following exact coefficient-space/algebraic results do not depend on the
incorrect inverse-Cartan period lift and remain parent inputs, subject to
independent revalidation:

- the marked Weierstrass equation and holomorphic-form convention;
- the corrected Gate-467 root order
  \((C_2,C_6,C_1,C_5,C_3,C_4)\);
- the \(E_8\) and \(E_6\) root enumerations and the conditional \(N=6\)
  \(H_0\)-root census;
- Gate-474 candidate 29, its raw \(6\times3\) matrix and normalization \(1/12\);
- rank three, all twenty nonzero row minors, trivial mixed stabilizer and
  nonzero values in both degree-11 directions;
- the physical root pairings computed as \(AZ\), including clearance of all
  72 \(E_6\) roots, the chamber pairings and the normalized \(1/4\) local
  \(E_6\)-root margin;
- the exact degree-11 and degree-12 local-probe design ranks \(2\) and \(39\).

No claim in this list supplies a global K3 period lift or pointwise metric.

### 2.2 Script-490 content under audit

The following claims are suspended pending Script 491:

- `period_frame_family.npz`, including its \(V,DV,D^2V\), \(B\), \(R\) and
  \(N\) arrays;
- the statement that the stored \(Z_0\) itself is a root-period matrix rather
  than a coefficient matrix;
- the period-reconstruction residual and the claimed physical interpretation
  of the nine-dimensional \(P\oplus E_6(-1)\) completion;
- the serialized 15-dimensional horizontal basis, chart margins and 901-node
  stencil as a **physical K3-moduli** chart.

The \(18-3=15\) count survives only for an isolated ALE FI tensor modulo an
external simultaneous \(SO(3)_{\rm HK}\) rotation, and for the already
registered invariant-polynomial matching algebra.  It is **not** the marked
compact-K3 metric chart.  The symmetric graph gauge
\(R=(I+Z^TAZ)^{1/2}\) already fixes the Stiefel-frame freedom; the restricted
positive-plane Grassmannian has dimension
\(\dim\operatorname{Gr}^+_3(\mathbb R^{3,6})=18\).  A tangent \(H=ZJ\)
generally changes that plane when the complementary marked periods are held
fixed.  Therefore Script 491 must construct an 18-dimensional compact-K3
slice, with 18 first and 171 symmetric second directions, and must regenerate
the two-level central stencil with 649 nodes per level and 1297 unique nodes.
The 15-dimensional/901-node package may be retained only as a local-ALE or
invariant-observable quotient, not as the global metric Hessian.  The
18-dimensional slice freezes \(57-18=39\), not 42, fixed-volume K3 metric
directions.

## 3. Exact global Weierstrass and singular-fibre checks

The frozen homogeneous model is

\[
 y^2=x^3+s^4z^4x+z^5(s^7+z^7)
\]

over \([s:z]\in\mathbb P^1\), with \(x\) and \(y\) carrying the standard
\(\mathcal O(4)\) and \(\mathcal O(6)\) weights.  In the two base
trivializations \(t=s/z\) and \(u=z/s\), Script 491 must verify

\[
 U_z:\quad y^2=x^3+t^4x+t^7+1,
\]

\[
 U_s:\quad y'^2=x'^3+u^4x'+u^5(1+u^7),
\]

with overlap maps

\[
 u=t^{-1},\qquad x'=u^4x,\qquad y'=u^6y.
\]

The homogeneous discriminant is

\[
 \Delta=-16z^{10}
 \left(4s^{12}z^2+27(s^7+z^7)^2\right).
\]

Equivalently, away from \(z=0\), the residual polynomial is

\[
 p(t)=27t^{14}+4t^{12}+54t^7+27.
\]

The run must prove over \(\mathbb Q\) that

\[
 \gcd(p,p')=1.
\]

It must then certify

\[
 \operatorname{ord}_{z=0}(f,g,\Delta)=(4,5,10),
\]

so the fibre at \(z=0\) is \(\mathrm{II}^*\), while the residual factor gives
14 simple \(I_1\) fibres.  The Euler check is

\[
 e(\mathrm{II}^*)+14e(I_1)=10+14=24.
\]

The \(\mathcal O(8)/\mathcal O(12)\) degrees and the section must independently
certify the elliptic K3 canonical-class condition.

These two base-trivialized Weierstrass equations are not a resolved surface
atlas.  A positive resolution stage must also provide explicit local charts,
exceptional divisors, transition maps and incidence/intersection checks for
the minimal crepant resolution of the \(\mathrm{II}^*\) total-space
singularity.  Its eight non-identity components must reproduce the negative
\(E_8\) Cartan matrix.  Quoting Kodaira type or drawing the Dynkin graph is not
an explicit resolution.

Freeze the following resolution tree before evaluation.  On the singular
base chart \(u=z/s\),

\[
 F_0=y^2-x^3-u^4x-u^5-u^{12}.
\]

Three ordinary blowups at the unique successive singular points must produce

\[
 F_1=y_1^2-u x_1^3-u^3x_1-u^3-u^{10},
\]

\[
 F_2=y_2^2-x^2v-x^2v^3-xv^3-x^8v^{10},
\]

and the two non-smooth third-blowup charts

\[
 G_A=y^2-xv-x^2v^3-x^3v^3-x^{16}v^{10},
\]

\[
 G_D=y^2-\tau a^2-\tau^2a-\tau^3a^2-\tau^{16}a^8.
\]

The run must verify directly from the substitutions that \(G_A\) is an
\(A_1\) point and \(G_D\) is a \(D_4\) point.  Blowing up \(G_A\) once must
give smooth charts.  Blowing up \(G_D\) once must give exactly three distinct
\(A_1\) points, each resolved by one further blowup.  Every strict transform
must be checked by an exact identity of the form
`parent_pullback = exceptional_parameter^2 * child`; smooth companion charts
and the residue two-form must also be checked.  The resulting count is
\(3+1+1+3=8\) exceptional projective lines.  Their incidence tree must map to
the published curves as

```text
D0=C1; Bv=C6; E3=C2; A=C8; E1=C7;
Bu=C5; E2=C3; Bd=C4
```

and reproduce the published \(E_8\) adjacency and self-intersection \(-2\).
Composing every monomial blowup map back to \((u,x,y)\), together with the two
base transitions and the smooth projective-fibre chart containing the zero
section, is the registered exact atlas/cocycle certificate for the resolved
central K3.

The full \(\mathrm{II}^*\) resolution must not be conflated with the separate
partial-\(E_6\) contraction produced by the polarization \(H_0\).  The latter
requires its own contraction/smoothing atlas or an equivalent analytic
realization.

## 4. \(H_0\), the \(E_6\) wall and the registered ample-direction check

Use

\[
 H_{E_8}=S+3F,
 \qquad H_0=6H_{E_8}+\omega_7+\omega_8,
 \qquad H_0^2=130.
\]

Script 491 must prove this geometrically on the resolved elliptic surface,
without assuming that its Neron--Severi lattice is exactly
\(U\oplus E_8(-1)\).  In the published curve order the \(\mathrm{II}^*\) marks and
fundamental-weight sum are

\[
 m=(6,4,2,3,4,5,2,3),
 \qquad
 \omega_7+\omega_8
 =-(18C_1+12C_2+6C_3+9C_4+12C_5+15C_6+5C_7+9C_8).
\]

The identity component attaches to \(C_7\).  The run must verify that \(H_0\)
has intersections zero with \(C_1,\ldots,C_6\), one with \(C_7,C_8\) and the
identity component, and six with both \(F\) and the section \(S\).  For every
horizontal irreducible curve \(D\ne S\), with \(d=D\cdot F\ge1\), the
componentwise bound on the displayed coefficients must give

\[
 (\omega_7+\omega_8)\cdot D\ge-3d,
 \qquad H_0\cdot D\ge 15d+6S\cdot D>0.
\]

Together with \(H_0^2=130\), this proves that \(H_0\) is big and nef and that
its geometric null locus is exactly the six \(E_6\) curves.  The K3
base-point-free theorem then contracts precisely that configuration.  If an
integral K3 root is orthogonal to the complete algebraic central period plane,
Riemann--Roch makes one sign effective; the null-locus theorem forces it into
the \(E_6\) configuration.  Thus the **full K3 root wall at the central plane
is exactly the 72-root \(E_6\) system**, independently of exact NS equality.

The off-wall direction is

\[
 \eta_\rho
 =-(21C_1+8C_2+8C_3+11C_4+15C_5+15C_6),
\]

with

\[
 \eta_\rho^2=-78,
 \qquad \eta_\rho\cdot C_i=1\quad(1\le i\le6),
\]

and pairings with the displayed \(E_8\) simple system

\[
 (1,1,1,1,1,1,0,-8).
\]

For

\[
 H_\epsilon=H_0+\epsilon\eta_\rho,
\]

the exact curve-intersection proof must verify that

\[
 0<\epsilon<\frac18
\]

is the sharp global ample interval along this ray.  The proof must include
\(H_\epsilon^2=130-78\epsilon^2>0\), positivity on every vertical component,
the horizontal bound
\(\eta_\rho\cdot D\ge-4D\cdot F\), and the section separately.  The lower
endpoint fails on the \(E_6\) curves and \(C_8\) furnishes the sharp
\(1/8\) upper endpoint.  Exact NS equality remains an arithmetic question,
but is no longer required for this contraction and ample-ray theorem.

## 5. Full marked K3-lattice lift and global discriminant clearance

The marked K3 lattice is

\[
 \Lambda_{K3}=3U\oplus2E_8(-1),
 \qquad \operatorname{sign}(\Lambda_{K3})=(3,19).
\]

A positive period result requires a concrete marked matrix

\[
 \widetilde V_0\in\mathbb R^{22\times3}
\]

and its first and symmetric second derivatives in every accepted physical
coordinate.  The run must verify:

1. the exact integral K3-lattice Gram matrix is even, unimodular and has
   signature \((3,19)\);
2. the corrected \(E_6\) embedding is primitive and has Gram matrix \(-A\);
3. \(\widetilde V_0^TQ_{K3}\widetilde V_0=I_3\), with the differentiated
   identities holding for all first and second jets;
4. the six simple-root periods equal \(P=AZ\), not \(Z\);
5. the orientation, volume and marked Kähler-axis conventions agree with the
   algebraic anchor;
6. the lift fixes, with provenance, all directions complementary to the
   18-dimensional compact-K3 \(E_6\)-deformation slice; any later
   15-dimensional local-ALE quotient must be separately scoped.

The omitted directions may not be set to zero without an all-root test.  As a
mandatory negative control, Script 491 must embed the nine-dimensional
Script-490 model by the standard zero lift, placing the three positive vectors
in the positive lines of \(3U\).  It must reproduce exactly 252 immediately
orthogonal roots:

\[
 6\quad\text{from }3A_1,
 \qquad6\quad\text{from the }A_2\text{ complement of }E_6\subset E_8,
 \qquad240\quad\text{from the second }E_8.
\]

This control proves that zero padding is not a physical completion; it does
not prove that every full-lattice lift is obstructed.

For the actual candidate lift and its certified neighbourhood, global
discriminant clearance means

\[
 \nexists\,\delta\in\Lambda_{K3}:
 \quad \delta^2=-2,
 \quad \delta^TQ_{K3}\widetilde V(y)=0.
\]

The root search must be exhaustive by an exact lattice-kernel argument or by a
rigorous finite enumeration with a proved bound and interval error enclosure.
A cutoff search, floating-point nonzero test, or audit of only the 72 \(E_6\)
roots does not pass.  Clearance must hold on the complete registered physical
chart, not only at its centre.

## 6. Period-to-atlas, mesh and Ricci-flat realization

A positive atlas stage must construct the partial-\(E_6\) contraction and its
generic smoothing/resolution on one common differentiable K3, with explicit
coordinate charts and transition maps.  The local \(E_6\) model must reproduce
the Jacobi-algebra basis

\[
 1,z,z^2,y,yz,yz^2
\]

of \(x^2+y^3+z^4\), hence six complex deformation parameters.  The
period-to-deformation map must match those 12 real directions to the complex
two columns of \(P=AZ\), while the six real Kähler periods supply the third
column.  Dimension agreement \(12+6=18\) is only a check; it is not an inverse
period map.

The atlas payload must include:

- every coordinate patch and overlap/cocycle map;
- the contraction, exceptional and smoothed loci;
- a marked cycle basis and period quadrature with error enclosures;
- a locally invertible period Jacobian and its first/second physical jets;
- the full K3 topological and intersection-form checks;
- two nested meshes or an equivalent convergent analytic discretization;
- common quadrature, field and domain trivializations;
- explicit separation of physical coordinates from collar, cutoff, gluing and
  mesh-refinement regulators.

The fine atlas/cocycle residual must be at most \(10^{-10}\), and the volume
and \(E_6\)-period relative errors at most \(10^{-8}\).

At each of two nested spatial refinements, the metric stage must supply a
pointwise positive metric, inverse, volume form, orthonormal frame, spin
connection and hyperkahler/definite triple.  It must solve the base Ricci-flat
problem and all 18 first plus 171 symmetric second compact-K3 variational
equations in one common gauge/trivialization.  Independent central finite
differences at steps \(2^{-6}\) and \(2^{-7}\) must validate the stored jets
on the registered 649+649-node design (1297 unique nodes).

The frozen Script-490 thresholds are retained:

- fine Monge--Ampere RMS at most \(10^{-4}\);
- fine Ricci RMS at most \(10^{-3}\);
- fine residual at most \(0.6\) of the coarse residual;
- hyperkahler algebra defect at most \(10^{-6}\);
- first-jet relative disagreement at most \(10^{-3}\);
- second-jet relative disagreement at most \(10^{-2}\).

Residual norms must include discretization and quadrature errors.  A
finite-dimensional normal form, graph Laplacian, flat cone, local ALE metric,
Fubini--Study ansatz or arbitrary positive matrix is forbidden as a physical
K3 metric substitute.

Harmonic/HYM connections, completed-wall Dirac/APS/Calderon operators,
normalized modes/profiles, overlaps, determinants and action coefficients are
downstream stages.  Script 491 must not fabricate them or count a metric-only
result as a complete Gate-465 file.

## 7. Runtime and acquisition audit

Before any numerical claim, Script 491 must record a reproducible environment
identity: interpreter, platform, exact module versions, executable paths,
dependency lock and, if applicable, container/image digest.  It must separately
audit availability of:

1. exact algebraic/desingularization capability;
2. atlas and mesh generation;
3. sparse nonlinear PDE and PETSc-class linear solvers;
4. interval/error-enclosure support;
5. eigensolver support required by later operator stages.

The Script-490 runtime census found no complete desingularization, mesh,
PDE/PETSc or SLEPc stack.  Script 491 must re-audit the live runtime rather
than assume that result.  Missing software is not repaired by a surrogate and
is not a mathematical no-go.  If an external realization package is supplied,
its common ID, environment lock, raw hashes and independent residuals are
mandatory.

## 8. Deterministic certificate checks

The script must, at minimum, implement the following check tiers.

### R -- registration and scope

- registration prefix predates evaluation;
- Script 491 is uniquely claimed in the script-number ledger;
- all six exits and all thirteen artifacts are fixed;
- no empirical target or action-selected claim is admitted;
- `family_data/` and `operator_data/` are protected by before/after snapshots.

### P -- provenance

- immediate and transitive package IDs match the frozen values;
- every consumed parent hash ledger verifies;
- all normative source hashes are stable throughout the run;
- Script-490 surviving and suspended claims are classified exactly as above.

### C -- coordinate correction

- \(P=AZ\), \(N=-Z\), \(B=Z^TAZ\);
- corrected \(V,DV,D^2V\) obey all differentiated Gram identities;
- root-period reconstruction returns \(AZ\);
- the coefficient-space candidate, root margin, chamber and probe ranks are
  independently reproduced;
- the 18-dimensional compact-K3 basis and 1297-node stencil are regenerated;
- the 15-dimensional local-ALE quotient is retained only with that scope.

### W -- Weierstrass/resolution

- chart equations and overlap identities;
- discriminant factorization and exact squarefreeness;
- \(\mathrm{II}^*+14I_1\) and Euler-24 census;
- explicit eight-component \(E_8\) resolution atlas and intersection matrix;
- full-resolution versus partial-\(E_6\)-contraction distinction.

### K -- chamber and full lattice

- \(H_0^2=130\), unconditional big-nef/null-\(E_6\) curve and 72-root census;
- \(\eta_\rho\) square and all simple-root pairings;
- exact global ample interval \(0<\epsilon<1/8\) with horizontal-curve proof;
- K3 lattice, primitive \(E_6\) embedding and full marked period lift;
- exact 252-wall zero-lift control;
- exhaustive global root-clearance certificate on the physical chart.

### A -- atlas and mesh

- partial-\(E_6\) local model and six-complex-dimensional deformation basis;
- common atlas, cocycles, marked period inverse and error bounds;
- nested meshes, topology/intersection checks and common trivialization;
- physical versus auxiliary-coordinate separation.

### M -- metric and jets

- two Ricci-flat metric refinements with the registered residuals;
- positive metrics, volume and hyperkahler checks;
- all 18 first and 171 symmetric second compact-K3 metric jets;
- independent two-step finite-difference validation;
- refinement convergence and complete error budget.

### D -- deterministic artifact discipline

- exact registered artifact set and one common package ID;
- sorted canonical JSON and deterministic NPZ members with fixed ZIP metadata;
- finite, shape-consistent defined arrays and explicit masks for undefined data;
- hash ledger validation and source stability;
- byte identity to a prior complete unchanged run when one exists;
- no writes to either protected physical-data directory.

## 9. Six stage-ordered exits

1. **Full global realization:** the corrected coefficient family, explicit
   \(\mathrm{II}^*\) resolution, partial-\(E_6\) atlas, full marked root-clear
   K3 period lift, nested meshes, two Ricci-flat refinements and all metric
   first/second jets pass with error bounds.
2. **Metric-acquisition obstruction:** the full marked lift and resolved
   period-to-atlas/mesh realization pass, but no credible locked metric solver
   is available.  This licenses acquisition of the numerical environment; it
   is not a geometric no-go.
3. **Period-to-atlas obstruction:** a corrected full marked root-clear period
   lift passes, but the partial-\(E_6\) period inverse, resolved atlas or nested
   mesh is absent or undefined.
4. **Full-lattice period-lift obstruction:** the local coefficient-space datum
   passes, but no concrete \(22\times3\) marked lift with exhaustive global
   root clearance is supplied.  The 252-wall zero-lift control may establish
   why naive padding fails, but is not a no-go to a generic lift.
5. **Realization failure:** a supplied full-lattice lift, atlas, mesh or metric
   candidate fails a registered marking, cocycle, root-clearance, positivity,
   residual, jet or refinement test.
6. **Provenance inconsistency:** registration, package IDs, hashes,
   conventions, coordinates, protected-directory state or source claims do
   not compose.

Exit selection is ordered by provenance validity and then by the deepest
successfully completed physical stage.  Undefined data are not zero data.

## 10. Thirteen registered artifacts

Script 491 writes exactly these timestamp-free files under
`k3_realization_data/sc491_global_k3_atlas_metric/`:

1. `manifest.json`;
2. `weierstrass_fiber_census.json`;
3. `partial_e6_resolution_contract.json`;
4. `corrected_e6_period_family.npz`;
5. `full_k3_period_lift.npz`;
6. `global_root_clearance.npz`;
7. `period_atlas_map.npz`;
8. `nested_mesh_family.npz`;
9. `ricci_flat_metric_family.npz`;
10. `metric_variational_jets.npz`;
11. `solver_environment.json`;
12. `promotion_gap.json`;
13. `hashes.json`.

`manifest.json`, every JSON payload and every NPZ payload must carry one common
Script-491 package ID.  `hashes.json` hashes the other twelve artifacts.
Source hashes and parent package records belong in the manifest and promotion
gap so that no fourteenth artifact is silently added.

When a stage is absent, its registered NPZ contains only the common ID, schema,
explicit `defined=false`/missing-input masks and correctly shaped empty arrays.
It may not contain zero-filled physical fields, eigenvalues or residuals.

## 11. Promotion boundary

No Script-491 exit writes to `family_data/`.  Even Exit 1 supplies only the
global geometry/metric precursor: Gate 465's
`geometry_connection_family.npz` also requires harmonic connections,
collar/cap/gluing fields and all their jets in the common family.  Atomic
promotion requires all eight Gate-465 files with one composed package ID,
compatible refinements, common field/domain trivialization, matched action and
determinant branches and a complete quotient/error enclosure.

Accordingly Script 491 cannot by itself:

- promote a Gate-465 physical family;
- produce any of the 41 selector coefficients;
- prove a stationary or isolated vacuum;
- produce the five or seven physical complex overlaps;
- change solar flavour, mass ordering or any prediction-ledger row.

The existing coefficient-space probe ranks remain useful downstream, but
values remain \(0/41\) until microscopic action data are evaluated on a fully
admitted physical family.

## 12. Evaluation result

**Script 491: 94/94, Exit 4 -- full-lattice period-lift obstruction.**
The final unchanged rerun reproduces package
`sc491-82fea7f27c03485990f0` byte-for-byte.

### 12.1 Corrected local period family

The Gate-474 candidate and its coefficient-space results survive, but the
physical period interpretation in Script 490 does not.  Script 491 verifies
that (Z) is a simple-root **vector-coefficient** matrix and therefore

\[
 P=AZ,\qquad N=-Z,\qquad B=Z^TAZ.
\]

The superseded Script-490 frame reconstructs (Z), not (AZ); its measured
physical mismatch is (1.545710055838).  The corrected frame, all 18 first
jets and all ordered second jets satisfy the differentiated Gram and period
identities.  The compact-K3 (E_6) slice is 18-dimensional: the old
15-dimensional quotient remains valid only for local-ALE/invariant
observables.  Accordingly the physical central (C^2) design has 649 nodes
at each of (h=2^{-6}) and (2^{-7}), 1297 unique nodes, and 171 symmetric
second directions.  Every node remains rank three and clears all 72
(E_6) walls.  The degree-11 and degree-12 probe ranks remain exactly 2 and
39.  Thus the candidate algebra survives while its former global-period
promotion is withdrawn.

### 12.2 Exact algebraic K3 result

The global Weierstrass calculation is now exact.  The residual degree-14
discriminant polynomial is square-free over (mathbb Q), giving precisely
one (mathrm{II}^*) fibre and fourteen (I_1) fibres, with Euler number
(10+14=24).  Fifteen affine strict-transform charts verify every blow-up
pullback identity.  The residual singularities are (A_1) and (D_4); the
(D_4) blow-up produces exactly three further (A_1) points, and the final
charts are smooth.  The eight crepant exceptional curves reproduce the
negative (E_8) Cartan incidence.

The polarization theorem is also strengthened beyond the conditional
Script-490 statement.  Without assuming exact Neron--Severi equality,
(H_0^2=130), (H_0) is big and nef, and its geometric null locus is
exactly (C_1,ldots,C_6).  K3 Riemann--Roch then makes the central full-K3
root wall exactly the 72-root (E_6) system.  Along the registered ray,
(eta_ho^2=-78) and the sharp global ample interval is
(0<epsilon<1/8), with (C_8) furnishing the upper endpoint.

### 12.3 First missing physical object

The integral lattice (3Uoplus2E_8(-1)) is verified even, unimodular and of
signature ((3,19)), and the (E_6) embedding is primitive.  The standard
zero-padded 22-dimensional lift is an exact isometry, but it is not a
physical completion: it has exactly 252 exhibited orthogonal roots,

\[
 6\;(3A_1)+6\;(A_2\subset E_8)+240\;(E_8)=252.
\]

This is a decisive failure of naive padding, not a no-go theorem for generic
full lifts.  No nonzero-complement marked (22\times3) period plane compatible
with the algebraic anchor and no exhaustive full-lattice root-clearance
certificate is presently supplied.  That is the first missing stage and
therefore fixes Exit 4 before period inversion, generic smoothing atlas,
nested meshes or Ricci-flat solves can be evaluated.

The absent atlas, mesh, metric and metric-jet artifacts contain explicit
`defined=false` masks and empty arrays, never zero-filled physical data.  The
live environment also lacks a complete mesh/PETSc/PDE/error-enclosure stack.
`family_data/` and `operator_data/` are unchanged, Gate 465 remains 0/8,
matched coefficients remain 0/41, and no prediction is promoted.

### 12.4 Process and next construction

The first complete launch exposed assertion defects in two literal
registration searches, an incorrect expected affine-chart count, and a
structural rather than expanded comparison of the registered (D_4)
principal part.  The exact equations and verdict did not change.  After
repair, the lifecycle-stable provenance rule was fixed and two unchanged
runs passed all 94 checks with the common package ID above.

The next licensed construction is a **nonzero-complement full marked-period
lift gate**.  It must build an algebraic-anchor-compatible positive
three-plane in (3Uoplus2E_8(-1)), fix the complementary marking and
orientation, and prove exhaustive ((-2))-root clearance on the complete
18-dimensional chart.  Period-to-atlas and metric acquisition should not be
attempted until that object passes.
