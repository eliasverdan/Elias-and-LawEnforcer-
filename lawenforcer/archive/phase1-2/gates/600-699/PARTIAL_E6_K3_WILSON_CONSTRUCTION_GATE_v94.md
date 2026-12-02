# Gate 607: fixed partial-E6 K3 and Wilson-complement construction (v94)

**Script:** `scripts/607_partial_e6_k3_wilson_construction.py`

**Registration frozen on 2026-08-15 before the script or output directory
existed.**  This gate constructs one fixed compact algebraic K3 and its
six-curve E6 Wilson complement.  It is not a scan over K3 moduli and it does
not inherit the incompatible Script-500 marked period family.

All generated artifacts belong under
`k3_realization_data/sc607_partial_e6_wilson/`.  The gate must not write to
`family_data/`, `operator_data/`, or any publication package.

## 1. Question and typed deliverable

Can the exact Weierstrass and blow-up data already proved at Gate 491 be
promoted from a fibre census into one machine-readable resolved K3, together
with:

1. explicit affine resolution charts, transition maps, and crepant residue
   checks;
2. a fixed integral ample class strictly inside the partial-E6 chamber;
3. the E6 plumbing and Wilson-complement topology;
4. the three holomorphic divisor lines and their boundary characters; and
5. an unambiguous metric/connection/operator specification that states
   honestly which fields have and have not been evaluated numerically?

The required type distinction is

\[
\text{exact algebraic/topological construction}
\;\neq\;
\text{sampled Yau metric/HYM connection/APS matrix}.
\]

The first may pass while the second remains unavailable.  Empty arrays and
formal zero fields are forbidden substitutes for unevaluated numerical data.

## 2. Fixed compact K3

Let \(X\) be the minimal crepant resolution of the Weierstrass surface in
\(\mathbb P_{\mathbb P^1}(\mathcal O\oplus\mathcal O(4)\oplus\mathcal O(6))\)

\[
Y^2Z=X^3+s^4z^4XZ^2+z^5(s^7+z^7)Z^3,
\]

with zero section \([X:Y:Z]=[0:1:0]\).  On the two base charts,

\[
U_z:\ y^2=x^3+t^4x+t^7+1,
\qquad
U_s:\ y'^2=x'^3+u^4x'+u^5(1+u^7),
\]

and

\[
u=t^{-1},\qquad x'=u^4x,\qquad y'=u^6y.
\]

The discriminant must be recomputed exactly:

\[
\Delta=-16z^{10}\{4s^{12}z^2+27(s^7+z^7)^2\},
\]

with square-free affine residual polynomial
\(27t^{14}+4t^{12}+54t^7+27\), hence one II* fibre and fourteen I1 fibres,
of Euler number \(10+14=24\).

The resolution tree is regenerated from
`scripts/sc491_k3_atlas_helpers.py`, not copied as an asserted Dynkin graph.
It consists of the five three-chart blow-ups B1, B2, B3, B4A, B4D and the
three final three-chart A1 blow-ups Bu, Bd, Bv.  Every chart must satisfy

\[
F_{\rm parent}\circ m_i=e_i^2F_i,
\qquad
\det Dm_i=\pm e_i^2.
\]

The second identity is the executable local discrepancy check: the factor in
the ambient holomorphic three-form cancels the strict-transform factor on
that blow-up chart.  The script also records a scoped parent/centre DAG,
attaches the helper's central coordinate to the correct \(U_s\) coordinate
(the helper's `t` is the global `u=z/s`), composes every chart back to the
central equation, and records which later centres are deleted from each
retained chart.  For each three-chart blow-up it derives both directions of
every sibling transition through the common parent and verifies inverse and
triple-cocycle identities on the corresponding nonzero-coordinate overlaps.
The artifact is an exact iterated-atlas presentation; it deliberately records
that all terminal pairwise transition maps have not been materialized as a
flat table.

The local exceptional labels and published curves are frozen as

```text
D0=C1, E3=C2, E2=C3, Bd=C4,
Bu=C5, Bv=C6, E1=C7, A=C8.
```

The eight curves have self-intersection -2 and edges

```text
C1-C4, C1-C5, C5-C3, C1-C6,
C6-C2, C2-C8, C8-C7.
```

The contracted E6 configuration is exactly \(C_1,\ldots,C_6\).

## 3. One resolved chamber point

Use the Gate-491 wall and off-wall classes

\[
H_0=6(S+3F)+\omega_7+\omega_8,
\]

\[
\eta_\rho
=-(21C_1+8C_2+8C_3+11C_4+15C_5+15C_6).
\]

Their exact data are

\[
H_0^2=130,\quad H_0\cdot C=(0,0,0,0,0,0,1,1),
\]

\[
\eta_\rho^2=-78,\quad
\eta_\rho\cdot C=(1,1,1,1,1,1,0,-8),
\quad H_0\cdot\eta_\rho=0.
\]

The ample ray is exactly \(H_0+\epsilon\eta_\rho\),
\(0<\epsilon<1/8\).  Freeze

\[
\epsilon=\frac19,
\qquad
L=9H_0+\eta_\rho.
\]

Then

\[
L^2=10452,
\qquad
L\cdot C=(1,1,1,1,1,1,9,1).
\]

This is one integral ample polarization on the fixed resolved K3.  It is not
the Script-500 rank-three period plane: Gate 501 proves that plane is not the
period plane of this fixed Weierstrass surface.

## 4. Plumbing and Wilson complement

Let \(P_{E_6}\) be a regular plumbing neighbourhood of
\(C_1\cup\cdots\cup C_6\) and

\[
W=X\setminus\operatorname{int}P_{E_6},
\qquad
M=\partial W=-\partial P_{E_6}.
\]

The executable topology certificate must obtain

\[
Q_{P_{E_6}}=-A_{E_6},\quad
\det A_{E_6}=3,\quad
\chi(P_{E_6})=7,\quad
\sigma(P_{E_6})=-6,
\]

\[
M\cong S^3/T^*,\qquad H_1(M;\mathbb Z)\cong\mathbb Z_3,
\]

and, using the established primitive embedding and \(H_1(W)=0\),

\[
b_2(W)=16,\quad \chi(W)=17,\quad \sigma(W)=-10,
\]

with free intersection lattice

\[
3U\oplus A_2(-1)\oplus E_8(-1),
\]

of signature \((3,13)\) and determinant \(3\).  The gate must not upgrade
\(H_1(W)=0\) to an unproved assertion \(\pi_1(W)=0\).

## 5. Three coefficient lines and exact kernel theorem

Freeze

\[
D_0=C_7,
\]

\[
D_1=C_7+C_8,
\]

\[
D_2=2C_1+2C_2+C_4+C_5+2C_6+C_7+2C_8,
\]

and \(E_a=\mathcal O_X(D_a)\).  The script must verify

\[
D_a^2=-2,
\]

the E6 degree vectors \(0,e_2,e_3\) in the registered root convention, and
boundary characters \(1,\chi,\bar\chi\), up to the single global inversion
\(\chi\leftrightarrow\bar\chi\).

The existing rigidity theorem supplies

\[
h^0(E_a)=1,\qquad h^1(E_a)=0,
\qquad h^0(E_a^{-1})=0.
\]

Consequently, for any smooth Kahler representative in \(2\pi c_1(L)\), the
Kahler spin-Dolbeault operator has

\[
(\dim\ker D_a^+,\dim\operatorname{coker}D_a^+)=(1,0).
\]

Restriction and cap Poisson extension give the same result for the exact
cap-transmission domain.  This is not a theorem for the distinct outward
spectral APS domain; equal index alone does not identify its kernel.

## 6. Metric, connections, and collar: fully specified versus evaluated

Two different metrics are frozen and must never be conflated.

### 6.1 Graph--Fubini--Study globalization template

The projective bundle has the global scroll embedding associated to
\(\mathcal O_P(1)\otimes\pi^*\mathcal O_{\mathbb P^1}(7)\).  In the
\(z=1\) chart,

\[
\Phi_0(t,[Z:X:Y])=
[Zt^7,Zt^6,\ldots,Z;Xt^3,Xt^2,Xt,X;Yt,Y]\in\mathbb P^{13}.
\]

In the \(s=1\) chart the coordinates
\(u=t^{-1},X'=u^4X,Y'=u^6Y\) give

\[
[Z,Zu,\ldots,Zu^7;X',X'u,X'u^2,X'u^3;Y',Y'u],
\]

which differs from the first list by the common projective factor \(u^7\).
The script must verify this exactly.

For the \(j\)-th point blow-up
\(\beta_j:P_j\to P_{j-1}\), let \(q_j\) be the projective graph map of the
 maximal ideal of its registered rational centre.  The candidate recursion is

\[
\Omega_j=\beta_j^*\Omega_{j-1}+2^{-j}q_j^*\omega_{\rm FS},
\qquad \Omega_0=\Phi_0^*\omega_{\rm FS},
\]

and

\[
\omega_{\rm bench}=\Omega_8|_X.
\]

If concrete ordered homogeneous generators, graph equations, and FS
normalizations are supplied at every stage, every \((\beta_j,q_j)\) is a
closed graph embedding and \(\Omega_j\) is Kahler.  Gate 607 presently stores
only the local maximal-ideal germs.  It does **not** yet fix those global Rees
embeddings, so this is a globalization template rather than a specific
pointwise-evaluable metric.  Any completion is deliberately not the Yau
metric, need not represent \(c_1(L)\), and cannot be used to claim a physical
Ricci-flat or hyperkahler result.

### 6.2 Chamber-selected Yau/HYM target

The chamber-selected mathematical target is fixed as follows.

1. \(\omega_{\rm CY}\) is the unique Ricci-flat Kahler form in
   \(2\pi c_1(L)\), with its volume fixed by \(L^2\).
2. On each \(E_a\), \(A_a^{\rm HYM}\) is the unique unitary Chern/Hermitian--
   Yang--Mills connection with harmonic curvature representative of
   \(2\pi i c_1(E_a)\), after the constant Hermitian normalization is fixed.
3. The regular neighbourhood of the intersecting six-curve configuration is
   fixed topologically only up to isotopy.  A numerical representative still
   requires Hermitian normal disk-bundle metrics, crossing plumbing maps, one
   regular radius, and a collar diffeomorphism.
4. Once those regulator data are supplied, use the C-infinity flat step
   \(\rho(s)=0\) for \(s\le0\), \(\rho(s)=e^{-1/s}\) for \(s>0\), and
   \(q(s)=\rho(s)/(\rho(s)+\rho(1-s))\) to productize the metric and
   connections.  This productized collar is an auxiliary APS realization and
   is not Ricci-flat on the interpolation band.

The fixed complex K3, ample class, Yau metric, and HYM connections select one
closed mathematical target.  The plumbing/collar regulators and graph--FS
globalization do not yet select numerical representatives.  A numerical positive exit
requires samples of the CY metric, spin connection, HYM connections, tubular
radius, boundary metric, and nested discretizations with error estimates.

For the unmodified Kahler Chern--Dirac operator on closed \(X\), the kernel
basis is \((s_a,0)\), where \(\operatorname{div}(s_a)=D_a\).  Restriction to
\(W\) gives the same basis only in the intrinsic Calderon transmission domain
using the same metric and connection on \(W\) and \(P\).  It is not a kernel
theorem for the productized collar or outward APS operator.

The four overlaps are presently undefined, not merely waiting for a metric.
They additionally require normalized Wilson restrictions, verified cap
Poisson extensions, scalar bundle maps \(\Phi_{AB},\Phi_{CA},\Phi_{BC}\),
Clebsches, and common connection/quadrature data.  Values on the freely frozen
pair \((X,L)\) are benchmark/model outputs, not programme predictions without
an independent action-selection theorem.

## 7. Generated artifacts

The script writes exactly these timestamp-free files:

1. `manifest.json`;
2. `resolved_k3_atlas.json`;
3. `transition_cocycle_certificate.json`;
4. `partial_e6_wilson_topology.json`;
5. `coefficient_lines.json`;
6. `metric_connection_specification.json`;
7. `numerical_realization_status.npz`;
8. `hashes.json`.

`numerical_realization_status.npz` may contain only schemas, booleans, and
correctly shaped empty arrays for unavailable numerical fields.  It must not
contain zero-filled metrics, connections, modes, or spectra.

## 8. Acceptance tests

### Exact construction

- base overlap, discriminant squarefreeness, II*+14I1 and Euler 24;
- all 24 strict-transform identities;
- all 24 crepant Jacobian/residue identities;
- pairwise inverse and triple-cocycle checks for all eight three-chart
  blow-ups;
- smoothness and E8 incidence checks inherited from the exact helper;
- exact chamber arithmetic for \(L\);
- E6 plumbing, boundary and Wilson topology/lattice checks;
- exact divisor squares, boundary character data and algebraic
  kernel/cokernel certificate.

### Numerical realization

A later numerical upgrade must additionally pass, on two refinements:

- chart/metric/line/spin cocycle defect at most \(10^{-8}\);
- positive metric and volume at every quadrature point;
- represented Kahler periods within one percent;
- reported Monge--Ampere and Ricci residuals;
- collar product defect at most \(10^{-8}\);
- discrete Green-identity defect at most \(10^{-8}\);
- stable one-dimensional kernel, zero adjoint kernel, and a resolved gap;
- transmission/Poisson residuals and normalized profile convergence.

No numerical threshold is counted as passed by an algebraic existence
theorem.

## 9. Registered exits

1. **EXIT FULL:** exact construction and a two-refinement numerical
   CY/HYM/collar/transmission realization all pass.
2. **EXIT A:** exact resolved K3/Wilson construction passes; the unique
   CY/HYM mathematical object is fixed, but no numerical metric/connection
   realization is available.  This is an acquisition/implementation boundary,
   not a geometric no-go.
3. **EXIT C:** the exact chart/cocycle/plumbing/divisor construction fails.
4. **EXIT N:** numerical arrays are supplied but fail positivity, residual,
   topology, domain, adjoint, or refinement tests.
5. **EXIT P:** provenance or artifact-scope rules fail.

The expected exit is not fixed in advance.  In every exit, the outward APS
kernel and the four charged overlaps remain separate claims unless their own
operator/domain and numerical tests pass.

## 10. Evaluation result

**53/53 computed/static checks passed, with eight separately sourced
mathematical assertions.  EXIT A: exact algebraic K3/Wilson presentation
complete; numerical metric/connection/mesh/operator realization absent.**

The certificate regenerated the fixed compact Weierstrass model, its one
II* plus fourteen I1 fibre census, and all 24 strict-transform charts.  All
24 strict-transform and residue-Jacobian identities passed.  Every chart now
has a scoped parent/centre record, retained-domain exclusions, the correct
global \(U_s\) attachment, and an exact composed map to the central equation.
The script derived 48 directed sibling transitions and verified 24 inverse
identities and 48 ordered triple cocycles.  The E8 incidence was recomputed
from the published curve vectors rather than accepted only from the helper's
stored edge list.

The chamber point is the integral ample class

\[
L=9H_0+\eta_\rho,
\qquad L^2=10452,
\qquad L\cdot C=(1,1,1,1,1,1,9,1).
\]

The exact E6 plumbing and complement certificate gives

\[
\chi(P_{E_6})=7,\quad \sigma(P_{E_6})=-6,
\quad H_1(\partial P_{E_6})=\mathbb Z_3,
\]

\[
b_2(W)=16,\quad \chi(W)=17,\quad \sigma(W)=-10,
\]

and complement lattice
\(3U\oplus A_2(-1)\oplus E_8(-1)\).  The three divisor squares and degree
vectors passed exactly; their primitive boundary classes were derived in the
E6 discriminant group, including the determinant-line rule \(2a=-a\pmod3\).
Their algebraic spin-Dolbeault/intrinsic-transmission ranks are \((1,0)\); no
productized-collar or outward-APS rank was inferred.

The first run passed every scientific check and stopped only because the
artifact serializer requested the helper key `residual_affine_polynomial`
instead of its actual key `residual_affine`.  The one-key serializer repair
changed no equation, threshold, object, or verdict.  Adversarial review then
replaced a tautological boundary-character assertion, derived the actual
22-dimensional orthogonal complement, scoped the nested atlas, and narrowed
the graph--FS and collar claims.  One interim static source needle failed on
the source's literal `det(E6)=3`; accepting that exact spelling was a
provenance-only repair.  The final unchanged rerun passed 53/53 and wrote
exactly the eight registered timestamp-free artifacts.  Unavailable numerical
metrics, connections, meshes, modes, spectra, and overlaps are stored as empty
arrays with explicit false status flags, never as zero physical fields.

The final hardening rerun replaced the last composed-root identity with a
non-circular recursive exceptional-factor calculation, added Gate 491's sharp
ample-ray theorem to hashed provenance, serialized the Python/NumPy/SymPy/zlib
runtime, and made the write-scope assertion enforceable.  These changes did
not alter the constructed surface, topology, bundles, or exit.

The result is an exact compact Weierstrass model, scoped iterated crepant-
resolution presentation, partial-E6 plumbing/Wilson topology, integral ample
chamber point, and coefficient-line/transmission theorem.  The unique
chamber-selected Yau/HYM target is mathematically fixed.  The graph--FS object
is only a globalization template until global Rees generators and
normalizations are supplied; the plumbing/collar representative also retains
explicit regulator data.  The current hard boundary therefore occurs before
meshing: there is no global benchmark metric/connection evaluator, sampled
Yau/HYM field, fixed plumbing/collar geometry, certified four-dimensional
Wilson mesh, spin connection, collar operator, or Poisson extension.
