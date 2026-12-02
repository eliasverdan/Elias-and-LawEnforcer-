# Matched physical-family selector coefficients and full quotient Hessian (Script 488)

## 0. Registration before evaluation

This gate is registered before Script 488 evaluates the live workspace.  It is
the positive successor to Scripts 465, 474 and 478: obtain the effective
degree-11 and degree-12 selector coefficients on an **actual** Gate-465
completed-wall family and then test the complete quotient-normal Hessian.

The word *actual* is restrictive.  A normal-form fixture, an arbitrarily
chosen FI ray, coefficients selected to manufacture a minimum, a neutrino fit,
or a renaming of the Script-466 regulator family is not a positive result.
Script 488 may write diagnostics outside `family_data/`, but it may neither
create nor modify `family_data/` unless all eight files in the registered
Gate-465 schema are independently supplied by a common physical construction.

Parents and fixed normalizations:

1. `DIFFERENTIABLE_COMPLETED_WALL_FAMILY_SCHEMA_v94.md` fixes the eight-file
   family, its common physical chart and its (C^2) quotient-Hessian contract.
2. Script 474 fixes the Weyl-**average** Reynolds normalization, the two
   independent degree-11 invariants and the 39 independent degree-12
   invariants.  Unnormalised Weyl sums may not be mixed into the match.
3. Script 478 proves that the outer diagram involution is not a gauge quotient
   of the selected pointed/Wilson-framed theory.  The two degree-11 odd
   coefficients therefore survive the physical quotient.

No oscillation target or other empirical selector datum is admitted.

## 1. Required physical input

The physical source directory is `family_data/`.  A positive evaluation
requires all of the following common-ID files, with at least two compatible
refinements:

1. `family_manifest.json`;
2. `geometry_connection_family.npz`;
3. `mode_profile_family.npz`;
4. `operator_domain_family.npz`;
5. `overlap_activation_family.npz`;
6. `matching_counterterms.json`;
7. `determinant_eta_family.npz`; and
8. `quotient_constraints.npz`.

The minimum contents, shapes, residuals, common-domain conditions and branch
requirements are exactly those of the Gate-465 schema.  Auxiliary gluing,
collar, cutoff and ADHM coordinates remain regulators; they are not physical
coordinates without an independent promotion theorem.

## 2. Registered coefficient match

Write the real renormalized effective action, after subtracting every lower
homogeneous order in the same declared scheme, as

\[
 \Gamma_R(x,Z)=\cdots+\sum_{a=1}^{2}c^{(11)}_a(x)J_a(Z)
 +\sum_{r=1}^{39}c^{(12)}_r(x)K_r(Z)+R_{>12}(x,Z).
\]

There are exactly (2+39=41) coefficients.  The radial coercive term (q^6)
is a linear combination in the 39-dimensional degree-12 space and is not a
fortieth degree-12 coefficient.

For every frozen Script-474 evaluation fixture (Z_f), extract

\[
 b^{(d)}_f(x)=\gamma_d(x;Z_f)
 =\left.\frac1{d!}\frac{\partial^d}{\partial s^d}
 \Gamma_R(x,sZ_f)\right|_{s=0},\qquad d=11,12.
\]

The match is the pair of exact/interval linear systems

\[
 E_{11}c^{(11)}=b^{(11)},\qquad
 E_{12}c^{(12)}=b^{(12)},
\]

where the fixed (2\times2) and (39\times39) evaluation matrices have
nonzero determinants modulo both Script-474 certificate primes.  Values and
first and second physical-coordinate derivatives must be solved.  For an
(x)-dependent evaluation frame,

\[
 c_i=E^{-1}(b_i-E_i c),
\]

\[
 c_{ij}=E^{-1}(b_{ij}-E_{ij}c-E_i c_j-E_j c_i);
\]

for the frozen frame, the same constant (E^{-1}) acts on every jet.

A Gate-465 (C^2) family by itself is not enough to extract homogeneous
orders 11 and 12.  The microscopic payload must additionally provide the
mixed action/operator/counterterm jets (D_x^pD_s^k), (p\le2),
(k\le12), or an equivalent symbolic matching theorem with a controlled
higher-order remainder.  Primed determinants require common-domain and Riesz
transport, a fixed finite-part trace prescription, a gapped determinant
branch, and two-refinement errors.  Eta/Pfaffian phase data are audited
separately from positivity.

## 3. Exact restriction-rank controls

Before accepting any coefficient vector, Script 488 must reproduce:

- both degree-11 invariants vanish identically on rank-(\le2) FI tensors;
- the 39-dimensional degree-12 space restricts to exactly six dimensions on
  rank-one tensors, with classes
  (I_2^6,I_2^3I_6,I_6^2,I_2^2I_8,I_2I_5^2,I_{12});
- a rank-one family therefore leaves a 33-dimensional degree-12 kernel and
  cannot identify either degree-11 coefficient;
- the complete degree-12 basis has rank 39 modulo both registered primes.

A positive physical match consequently needs the ambient radial functional
jets above or sufficiently rich generic rank-three probes.  Missing probes
are undefined data, not zero coefficients.

## 4. Registered full quotient-normal Hessian

At every stationary branch solve

\[
 \nabla_y\Gamma_R+DC^T\ell=0,
\]

construct (U) in the complete physical chart (y) so that

\[
 DC\,U=0,\qquad G^Tg_yU=0,\qquad U^Tg_yU=I,
\]

and evaluate

\[
 H_{\rm phys}=U^T\left[
 D_y^2\Gamma_R+\sum_a\ell_aD_y^2C_a
 \right]U.
\]

For a generic rank-three (6\times3) FI tensor the continuous
(SO(3)_{\rm HK}) orbit removes three of 18 ambient directions, leaving a
15-dimensional FI quotient-normal sector.  The 14-dimensional fixed-radius
angular block from Script 474 is not the full test.  Radial--angular mixing
and mixing with every other physical modulus must be included directly or by
a certified positive Schur complement.  Weyl transformations and the
non-gauged outer involution are discrete and remove no tangent direction.

For each (c_A(x)I_A(Z(x))), the composite Hessian must include coefficient,
overlap and mixed jets:

\[
 \partial_{ij}[c_AI_A(Z)] = c_{A,ij}I_A
 +c_{A,i}DI_A[Z_j]+c_{A,j}DI_A[Z_i]
 +c_A\{D^2I_A[Z_i,Z_j]+DI_A[Z_{ij}]\}.
\]

The determinant, explicit-(x), lower/higher-order and constraint-curvature
terms and their certified errors are then added.  Isolation requires

\[
 \lambda_{\min}(H_{\rm phys})-\epsilon_H>0
\]

through refinement and the declared finite-counterterm/scheme uncertainty.

## 5. Mutually exclusive exits

1. **Matched and isolated:** all 41 coefficients and their physical two-jets
   are derived, a gapped generic stationary root is enclosed, and the complete
   quotient-normal Hessian is positive after errors.
2. **Matched but non-isolated:** the coefficients are derived, but a certified
   negative or unresolved null physical mode remains.
3. **Restriction-rank obstruction:** a complete physical family is present,
   but its admitted probes are confined to a stratum that cannot identify the
   41-vector.
4. **Physical acquisition/matching obstruction:** one or more required
   family, operator, homogeneous-action or counterterm jets are absent.  No
   numerical coefficient or physical Hessian may be reported.
5. **Scheme obstruction:** the finite-counterterm uncertainty leaves the
   coefficient vector or Hessian sign scheme-dependent.
6. **Spectral obstruction:** a determinant gap closes, a projector rank
   changes, or eta/Pfaffian spectral flow invalidates a smooth branch.
7. **Provenance inconsistency:** common IDs, hashes, refinements, coordinates
   or source claims disagree.

Exit 4 is an acquisition result, not a selector no-go.  Failure of the finite
Script-474 capability search is likewise not a no-go.

## 6. Registered deterministic artifacts

Script 488 writes only under
`physical_family_matching_data/sc488_gate465_selector/`:

1. `manifest.json`;
2. `physical_family_census.json`;
3. `coefficient_matching_rank.npz`;
4. `degree12_stabilizer_basis.npz`;
5. `quotient_normal_hessian.npz`;
6. `source_provenance.json`; and
7. `hashes.json`.

Every artifact is timestamp-free, carries one common package ID and is
byte-identical on rerun.  If Exit 4 fires, the coefficient vectors and Hessian
spectra are serialized as empty/undefined with explicit missing-input masks;
zero-filled physical results are forbidden.

## 7. Evaluation result

**Script 488: 95/95, Exit 4 -- physical acquisition/matching
obstruction.**  Package `sc488-b14dc1e78929e28cf39d` reproduces
byte-for-byte on an unchanged rerun.

### 7.1 Physical-family result

The exhaustive live census is exactly

\[
 0/8.
\]

`family_data/` and `operator_data/` are absent, and none of the eight exact
Gate-465 filenames occurs anywhere in the repository as a file.  The later
packages do not fill a slot:

- Script 466 is an auxiliary local quiver/ADHM regulator with no physical
  coordinate or global completed-wall operator;
- Script 467 supplies an algebraic K3 existence representative and exact
  (W(E_6)) data, but no selected numerical Ricci-flat
  metric/connection/operator realization;
- Script 474 supplies invariant bases, not action coefficients or a physical
  family; and
- Script 478 resolves the discrete quotient only.

No existing artifact can be renamed or composed into the physical package:
their coordinates, domains, package IDs and physical-status flags differ.

### 7.2 Coefficient result

The reusable algebra is complete and independently re-certified:

- degree 11: rank (2/2) modulo both certificate primes;
- degree 12: rank (39/39) modulo both certificate primes;
- rank-one degree-12 restriction: rank (6), hence kernel dimension (33);
- rank-(le2) degree-11 restriction: identically zero.

Thus the requested coefficient vector has 41 independent components.  The
actual physical matching design has

\[
 \operatorname{rank}B_{\rm phys}=0,
 \qquad \operatorname{nullity}B_{\rm phys}=41.
\]

Even a collinear/rank-one family would expose at most six directions and
leave a 35-dimensional total kernel: the two invisible degree-11 directions
plus 33 degree-12 directions.  The Script-474 radial (q^6) term is already
one of the 39 degree-12 directions and is not double-counted.

Accordingly, the exact 39-direction **stabilizer basis** has been obtained and
serialized, but its 39 physical coefficients have not.  Both degree-11
coefficients, all degree-12 coefficients and their physical two-jets remain
undefined.  Empty coefficient arrays in the package mean *undefined*, not
zero.

### 7.3 Hessian result

The correct FI quotient-normal sector at a generic rank-three point has
dimension (18-3=15).  The fixed-radius 14-dimensional angular block is
insufficient.  Because the physical chart, tangent metric, constraints,
gauge generators, stationary multipliers, overlap two-jets, matched
coefficient two-jets, determinant two-jets, branch gap and refinement error
enclosure are absent, the complete constrained Lagrangian Hessian is not
defined.  Script 488 serializes empty Hessian/eigenvalue arrays with an
explicit missing-component mask; it does not substitute a zero matrix.

This is not a proof that a selector vacuum does not exist.  It proves that no
matched coefficient or isolation sign can be extracted from the committed
record.

### 7.4 Shortest legitimate positive route

The next positive construction must supply, as one integrated two-refinement
package:

1. an action-selected marked polarized K3 base point, hyperkahler frame and
   generic rank-three signed (E_6) FI triplet (or equivalent ambient radial
   functional probes);
2. the global numerical metric, harmonic connections, completed-wall
   operator/domain, normalized eigensections and scalar/(Delta)/Higgs
   profiles;
3. the seven complex overlaps and their physical two-jets;
4. scheme-fixed classical, determinant and counterterm derivatives through
   radial order 12 and physical order 2; and
5. the complete physical constraints, gauge generators, stationary branch
   and error-enclosed quotient Hessian.

Only then can the already invertible Script-474 matrices produce the 41
coefficient values and their two-jets.  Another invariant scan, rank-one FI
path or single-point K3 solve cannot do so.

### 7.5 Process disclosure and artifacts

The pre-canonical runs scored 91/95 and 93/95 because four prose-anchor
checks crossed Markdown numbering or line breaks; after those controls were
repaired, intermediate source-finalization runs correctly made the
prior-package comparison the sole failure (94/95).  The final unchanged rerun
passed 95/95.  None of these
repairs altered a family count, invariant rank, coefficient rank or verdict.

The seven deterministic artifacts are under
`physical_family_matching_data/sc488_gate465_selector/`:

1. `manifest.json`;
2. `physical_family_census.json`;
3. `coefficient_matching_rank.npz`;
4. `degree12_stabilizer_basis.npz`;
5. `quotient_normal_hessian.npz`;
6. `source_provenance.json`; and
7. `hashes.json`.

The output is outside `family_data/`; the physical directory was unchanged.
