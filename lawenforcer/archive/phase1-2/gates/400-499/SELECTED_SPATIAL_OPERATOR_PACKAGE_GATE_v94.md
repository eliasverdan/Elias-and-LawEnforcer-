# Selected spatial-operator package gate (v94)

**Script:** `scripts/462_selected_spatial_operator_package.py`

**Consumes:** scripts 458--460; the canonical orbifold/completed-wall operator
theorems; the selected-vacuum, period, marking/Riesz, and root-divisor audits.

## 1. Physical target registered before execution

This gate attempts the positive spatial tier deliberately excluded from script
460.  A completed package must contain a definite representative

\[
 (X_0,g_0,\mathcal E_{a,0},A_{a,0},T,B_a,P_{{\rm APS},a},
 P_{{\rm Cal},a})
\]

together with normalized scalar, (Delta), and Higgs profiles.  The package
must be numerical or analytic at a level from which matrix entries and
quadrature values can actually be evaluated.  An existence theorem for the
Ricci-flat metric, a lattice period plane, or a rank-one spectral projector is
not a spatial discretization.

The five requested complex outputs are ordered as

\[
 z=(m_{12}^2,d_1,d_2,b_1,b_2).
\]

They may be called physical overlaps only after the following tests pass.

## 2. Preregistered positive tests

### G — selected geometry and connections

1. record a specific partial-(E_6) orbifold K3 representative, volume and
   collar/truncation;
2. provide a mesh/quadrature or an equivalent analytic coordinate atlas;
3. provide the Ricci-flat metric, frame and spin connection at quadrature
   points with a stated field-equation residual;
4. provide the three harmonic unitary connections in the committed Chern
   classes, with curvature/Hodge and boundary-character residuals.

### D — Dirac and boundary operators

1. assemble the three coupled chiral Dirac matrices with their mass matrices;
2. assemble the trace map and tangential operators;
3. construct APS and Calderon projectors independently;
4. verify Hermiticity/Green identity, the boundary gap, projector
   idempotence, and APS--Calderon compatibility.

### K — eigensections

For every character sector, solve for one normalized section (psi_a(w)) and
verify

\[
 \|\psi_a\|_{L^2}=1,
 \qquad \|A_a\psi_a\|<\tau_D,
 \qquad \|(1-P_{{\rm APS},a})T\psi_a\|<\tau_\partial,
 \qquad \|(1-P_{{\rm Cal},a})T\psi_a\|<\tau_\partial .
\]

The numerical nullity must be one and the adjoint cokernel zero in each
sector.

### O — normalized profiles and overlaps

Provide normalized scalar/(Delta)/Higgs profiles, combine them with script
460's normalized internal Clebsches, and evaluate all five complex quadratures
with convergence under at least one refinement.  Report magnitudes, phases,
the rephasing invariant

\[
 \Phi_{\rm inv}=\arg\!\left({d_2b_1^2\over d_1b_2^2}\right),
\]

and the rank of the resulting one-normalization map.

## 3. Input discipline

The record currently names an explicit Weierstrass **example** and proves
existence of compatible K3 representatives.  Freezing that example as the
physical vacuum would introduce a new continuous representative choice.  It
would still not provide the Ricci-flat metric coefficients: Yau's theorem is
an existence/uniqueness theorem in a fixed Kahler class, not a numerical
Monge--Ampere solution.

Accordingly this gate may not:

- substitute the lattice Gram matrix for the pointwise Riemannian metric;
- substitute the flat cone metric on (\mathbb C^2/T^*) for the global wall
  complement;
- substitute script 460's (e_a\in\mathbb C^3) for (L^2) sections;
- invent a graph, interval, Fubini--Study, or finite-matrix proxy and label it
  the selected K3 operator;
- quote overlaps from a surrogate as physical predictions.

If the physical package is absent, the script must instead test
non-identifiability: construct two finite-dimensional completions satisfying
the already-certified rank, gap, APS/Calderon, normalization, and charge
constraints but giving inequivalent normalized five-overlap vectors.  Such
completions are obstruction witnesses only.

## 4. Preregistered exits

- **Exit 1 — full spatial package:** G, D, K and O pass on the physical
  representative; Priority 1 is evaluated and Priority 2 can be rerun on the
  derived complex vector.
- **Exit 2 — package present but failed:** a supplied physical package fails a
  geometric, operator, boundary, kernel, or convergence residual.
- **Exit 3 — resolved input obstruction:** the physical package is absent and
  two exact completions prove that the committed abstract data do not select
  the five overlaps.  This closes the claim of derivability from the current
  record; a new selected numerical representative/profile package is required.
- **Exit 4 — inconsistent abstract record:** even the certified rank/gap/domain
  normal form cannot be realized.

Software checks for an Exit-3 certificate are graded separately from physical
deliverables.  A successful non-uniqueness witness is not a spatial eigensolve.

*(Everything above this line was written before the spatial-package script was
run; the certificate was preregistered as 461 and renumbered 462 when a
concurrent workspace update claimed 461.)*

---

## 5. Result (run of 2026-08-04)

**Exit 3 — resolved input obstruction.**  The obstruction certificate passes
**38/38** checks: input audit 8/8, exact normal-form realization 14/14,
overlap non-uniqueness 12/12, and verdict propagation 4/4.  Physical package
deliverables remain **0/5 present**.

### 5.1 Why the requested physical eigensolve cannot be run

The record fixes the topological/character class of the completed-wall
problem and proves its index, kernel rank and domain properties.  It does not
display a numerical point in the retained ten-complex-dimensional period
domain.  The Weierstrass equation in the rigidity calculation is introduced
as an example and is not selected by the vacuum theorem.  Even declaring that
example would not supply the Ricci-flat metric: the Calabi--Yau theorem selects
one abstractly only after a Kahler class is fixed and does not output the
metric, frame, spin connection or quadrature arrays.

Consequently none of the following exists on disk: metric/mesh, harmonic
connection fields, Dirac matrices/eigensections, boundary trace and projector
matrices, or scalar/(Delta)/Higgs profiles.  There is therefore no legitimate
matrix to diagonalize and no physical integral to evaluate.

### 5.2 Exact non-uniqueness theorem

To determine whether the already-certified abstract data nevertheless force
the answer, the script constructs three finite-dimensional obstruction
sectors.  Each has

\[
 A_a:\mathbb C^8\longrightarrow\mathbb C^7,
 \qquad \dim\ker A_a=1,
 \qquad \dim\operatorname{coker}A_a=0,
\]

with normalized kernel vector, zero Dirac residual, nonzero singular gap one,
a Hermitian doubled Dirac matrix, tangential gap (3/2), and exact APS and
rank-one Calderon trace conditions.  The Green-identity residual is
(1.14\times10^{-13}).  These matrices are not claimed as a K3
discretization; they are exact realizations of every finite constraint the
current record exposes.

Hold those operators and script 460's nonzero internal Clebsch fixed.  Two
normalized direct-sum spatial-profile completions with the same cap norm
(0.51) and the same unordered component magnitudes give:

| slot | completion A | completion B |
|---|---:|---:|
| (m_{12}^2) | (+0.37721635) | (+0.34743927+0.14689497i) |
| (d_1) | (+0.15161429) | (+0.18574012+0.03765139i) |
| (d_2) | (+0.18951786) | (+0.14484266-0.04480509i) |
| (b_1) | (-0.15161429) | (+0.11596100+0.09767261i) |
| (b_2) | (-0.18951786) | (+0.18857106-0.01892022i) |

These numbers are **obstruction witnesses, not physical predictions**.  Both
five-vectors have Euclidean norm (0.51), but

\[
 \Phi_{\rm inv}^{A}=0,
 \qquad
 \Phi_{\rm inv}^{B}=1.1\ {m rad}.
\]

Since (Phi_{\rm inv}) is invariant under all three family rephasings, the
two completions are physically inequivalent at the compressed phase level.
They satisfy the same one-normalization ansatz and all current operator
constraints.  Therefore:

> **Non-identifiability theorem.**  The completed-wall index, rank, gap,
> APS/Calderon domain data, aggregate cap normalization, and normalized
> internal (10\cdot16\cdot16) Clebsch tensor do not determine the five
> complex spatial overlaps.  A selected numerical K3 metric/connection and
> normalized profile package is a genuinely new input, not a computation
> recoverable from the committed record.

### 5.3 Consequence

Priority 1 is terminally negative **at the current input level**: the proposed
(8\to4) reduction is not executed.  Priority 2 remains open because its
physical solar pattern and ordering depend on the missing Priority-1 vector.
The schema in `SELECTED_SPATIAL_OPERATOR_PACKAGE_SCHEMA_v94.md` records the
minimum data needed for a future positive rerun.
