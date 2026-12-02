# Gate 761A maximal Gaussian Card A specification

**Date:** 2026-09-01  
**Status:** implementation contract; no physical point is selected here  
**Parent workplan:**
`workplans/GATE761A_MAXIMAL_GAUSSIAN_BOUNDARY_RESPONSE_WORKPLAN.md`, SHA-256
`fb17b8e1988c48a087bfad82ad04d4505d06926933e6762962a947e7d90b62f4`  
**Source audit:** `audits/GATE761_FINITE_MATCHED_EFT_MANIFEST_AUDIT.md`,
SHA-256
`a61bb6b01eb2a44cac0fa76c43d7d088610053727fa6f8ce347da8e2621397d2`  
**Machine contract:**
`audits/GATE761A_MAXIMAL_GAUSSIAN_CARD.schema.json`  
**Validator:** `audits/validate_gate761a_card.py`

## 1. Purpose and boundary of the card

Card A is the finite coefficient manifest for the exact-in-KK, one-loop,
quadratic boundary-response problem of the frozen two-edge theory.  It is a
serialization format for matched EFT coordinates.  It does not assign any
of those coordinates a physical value, select a benchmark, or turn a matched
coordinate into a metric-bundle prediction.

The retained calculation is exact in both interval lengths, in the complete
KK towers, and in every serialized quadratic matrix.  It is only one loop in
the Wilson functional and leading order in a declared Wilsonian expansion.
It is not a UV-complete five-dimensional continuum theory and is not Card B,
the larger canonical-dimension-six ledger needed for complete flavour, EDM
and precision phenomenology.

The Wilson line remains the Higgs order parameter.  Junction matrices may
change its quantum potential, but no junction scalar or substitute Higgs is
admitted.

## 2. Frozen support and domain identifiers

A conforming card has the following literal identifiers.  Changing any of
them defines a different theory and must not be accepted by this validator.

| JSON field | required value | meaning |
|---|---|---|
| `frozen_theory.graph_id` | `gate758-two-edge-graph-v94` | \(I_w=[-\ell_w,0]\), \(I_H=[0,L]\), common junction \(J\) |
| `frozen_theory.field_content_id` | `gate759-branch-a-fields-v94` | three \(\Psi_L,\Psi_R,Q,L_m\) 5D Dirac families and no other field |
| `frozen_theory.gauge_domain_id` | `gate758-gauge-projectors-v94` | Pati--Salam/SM short edge and \(SO(5)/SO(4)\) Wilson edge |
| `frozen_theory.fermion_domain_id` | `gate759-branch-a-opposite-long-projectors-v94` | high families, zero-mode-free long mediators |
| `frozen_theory.support_rule` | `bulk-fields-live-on-one-edge-only;junction-operators-are-local` | cross-edge junction forms are local, but no field spans both interiors |
| `frozen_theory.wilson_order_parameter` | `Spin(5)/Spin(4) A5 holonomy` | the sole Higgs/order parameter |

The gauge support is

\[
 G_w=(\operatorname{Spin}(6)\times\operatorname{Spin}(4))/\mathbb Z_2,
 \qquad
 G_H=SU(3)_c\times\operatorname{Spin}(5)\times U(1)_X,
\]

with only \(G_{\rm SM}\) identified at \(J\).  The high fermion projectors
are `L,L` for \(\Psi_L\) and `R,R` for \(\Psi_R\).  The long projector at
the junction is \((1+\Omega_4\gamma^5)\Psi=0\), with
\(\Omega_4=+1\) on \((2,1)\) and \(-1\) on \((1,2)\); its sign is reversed
at \(L\).  This eliminates long-edge chiral zero modes.

## 3. Coordinate and matrix conventions

### 3.1 Dimensionless coordinates

The card supplies two positive lengths in one declared unit.  All other
continuous coordinates use these conventions:

- a bulk gauge entry is \(\ell_e/g_{e5}^2\), with \(\ell_e=\ell_w\) on
  `I_w` and \(\ell_e=L\) on `I_H`;
- bulk masses are \(c=M\ell_e\);
- tangential and normal boundary gauge coefficients use the action
  normalization written in the finite-manifest audit;
- a boundary fermion kinetic coefficient is divided by `L` before
  serialization; and
- junction bridge and Majorana entries are the dimensionless boundary
  coefficients.  The engine, not the card schema, performs canonical
  normalization.

The matching rule is exactly `mu_star=1/L`.  Generator normalizations and the
charge convention \(X=(B-L)/2\), \(Y=T_R^3+X\), are recorded explicitly.
The canonically normalized hypercharge direction must be derived from the
bulk and boundary kinetic forms.  It is not an extra freely chosen embedding
angle.

### 3.2 Complex matrices

A complex matrix is encoded as

```json
{"real": [[0.0]], "imag": [[0.0]]}
```

with equal real and imaginary shapes.  This display illustrates encoding
only; it is not a Card-A value assignment.

- `complex_matrix_3` is an arbitrary \(3\times3\) complex matrix;
- `hermitian_matrix_n` obeys \(K=K^\dagger\);
- `symmetric_matrix_6` obeys \({\cal M}={\cal M}^T\), not
  \({\cal M}={\cal M}^\dagger\); and
- `real_symmetric_matrix_n` is real and transpose-symmetric.

Every number must be finite.  The validator uses a declared absolute
tolerance only for checking a serialized floating-point representative; the
mathematical constraints are exact.

### 3.3 Positivity has two levels

The six bulk gauge coefficients and both lengths are strictly positive.  All
seventeen serialized boundary fermion kinetic contact matrices are Hermitian
positive semidefinite.  This permits the exact zero-contact decoupling anchor.
The complete bulk-plus-boundary Euclidean kinetic operator must nevertheless
be strictly positive on physical modes; that stronger statement is checked
by engine test 7.

Individual boundary gauge coefficients need not be positive in every valid
Wilsonian parametrization.  Their necessary condition is stronger and
nonlocal: after the named thin-boundary regulator is applied, the complete
gauge/ghost Euclidean quadratic form must be positive on the BRST domain and
the physical residue matrix must contain no ghost.  Positive-semidefinite
boundary gauge blocks are a sufficient subchart, not the definition of the
maximal card.  Consequently the structural validator checks their reality
and symmetry, while engine test 7 supplies the required full-operator
positivity certificate.

## 4. Exact coefficient manifest

### 4.1 Geometry and bulk gauge sector

`geometry` contains exactly `short_length`, `long_length`, `length_unit` and
the matching-scale rule.  `bulk_gauge` contains the following six positive
coordinates:

| support | JSON coefficient keys | count |
|---|---|---:|
| `I_w` | `SU4`, `SU2L`, `SU2R` | 3 |
| `I_H` | `SU3c`, `Spin5`, `U1X` | 3 |

No open-edge cross-factor kinetic term is present.  Such a term is forbidden
by the product gauge symmetry, not set to zero numerically.

### 4.2 Boundary tangential gauge sector

The ten real tangential coefficients are serialized at
`boundary_gauge.tangential`:

| support label | preserved factors | count |
|---|---|---:|
| `b_w= {-ell_w}` | `SU4`, `SU2L`, `SU2R` | 3 |
| `J` | `SU3c`, `SU2L`, `U1Y` | 3 |
| `b_H= {L}` | `SU3c`, `SU2L`, `SU2R`, `U1X` | 4 |

At `J` the two tangential SM connections are identified, so side-labelled
terms are represented only by their physical sum.  No second tangential
Abelian connection is present in this domain.  If a regulator retains one,
the regulator has changed the domain and the card is rejected rather than
silently enlarged.

### 4.3 Boundary normal gauge sector

There are thirty real normal-field-strength coordinates.  The endpoint
scalars give three at `b_w` and five at `b_H`.  The junction gives twenty-two:

| JSON path below `boundary_gauge.normal.junction` | ordered multiplicity basis | mathematical type | real coordinates |
|---|---|---|---:|
| `octet_8_1_0` | `short`, `long` | real symmetric \(2\times2\) | 3 |
| `weak_triplet_1_3_0` | `short`, `long` | real symmetric \(2\times2\) | 3 |
| `neutral_singlet_1_1_0` | `short.X_PS`, `short.T_R3`, `long.T_R3`, `long.X` | real symmetric \(4\times4\) | 10 |
| `charged_singlet_1_1_1` | `short`, `long` | Hermitian \(2\times2\) | 4 |
| `leptoquark_3_1_2over3` | `short` | one real scalar | 1 |
| `higgs_doublet_1_2_1over2` | `long` | one real scalar | 1 |

The off-diagonal elements of the first four blocks are the required local
cross-edge normal kinetics.  They may not be dropped under the
no-spanning-field axiom: their support is the shared point `J`, not either
edge interior.  Conjugate complex representations are already incorporated
by the Hermitian convention and are not independently counted.

The far-long five entries are `SU3c`, `SU2L`, `SU2R`, `U1X` and
`Spin5_over_Spin4_coset4`.  The last is the far-end Wilson-Higgs kinetic
entry.  Its junction partner is the single long Higgs-doublet coordinate in
the table, so neither is counted a second time.

### 4.4 Bulk fermion sector

The family kinetic matrices of each bulk multiplet are whitened and the
whitened Hermitian masses are diagonalized and ordered.  A card therefore
serializes twelve real eigenvalues:

| key | support | representation | coordinate |
|---|---|---|---|
| `Psi_L` | `I_w` | `(4,2,1)` | \(\ell_w M_{\Psi_L,i}\) |
| `Psi_R` | `I_w` | `(4,1,2)` | \(\ell_w M_{\Psi_R,i}\) |
| `Q` | `I_H` | `(3,4)_(1/6)` | \(L M_{Q,i}\) |
| `L_m` | `I_H` | `(1,4)_(-1/2)` | \(L M_{L_m,i}\) |

Each list has length three and is nondecreasing.  Negative bulk masses are
allowed.  Relative orientations have not disappeared: every boundary matrix
is expressed in these four common bulk frames.

### 4.5 Boundary fermion kinetics

There are eighteen boundary species slots in the representation census but
seventeen serialized matrices.  The two neutral junction slots are replaced,
not supplemented, by one coupled \(6\times6\) matrix:

| support | serialized matrices | count | raw real coordinates |
|---|---|---:|---:|
| `b_w` | `Psi_L`, `Psi_R`, Hermitian \(3\times3\) | 2 | 18 |
| `J`, high nonneutral | `q`, `u`, `d`, `ell`, `e`, Hermitian \(3\times3\) | 5 | 45 |
| `J`, long nonneutral | `q`, `u`, `d`, `ell`, `e`, Hermitian \(3\times3\) | 5 | 45 |
| `J`, neutral | basis `(N^c_h[1:3],N_l[1:3])`, Hermitian \(6\times6\) | 1 | 36 |
| `b_H` | `Q_2_1`, `Q_1_2`, `L_m_2_1`, `L_m_1_2`, Hermitian \(3\times3\) | 4 | 36 |
| **total** |  | **17** | **180** |

Writing the neutral form in blocks,

\[
 K_N=\begin{pmatrix}K_{hh}&K_{h\ell}\\
 K_{h\ell}^\dagger&K_{\ell\ell}\end{pmatrix}>0,
\]

the diagonal blocks are Hermitian \(3\times3\), while the high--long block
is a completely general complex \(3\times3\).  The validator checks the
Hermiticity and positive semidefiniteness of the full \(6\times6\) contact
form; checking only its diagonal blocks is insufficient.  Strict positivity
of the complete response is deferred to engine test 7.

### 4.6 Junction bridge and neutral mass sector

The charged ledger contains five arbitrary complex \(3\times3\) matrices,
`lambda_q`, `lambda_u`, `lambda_d`, `lambda_ell`, and `lambda_e`: ninety real
coordinates.  The serialization convention gives every charged bridge
high-family row indices and long-mediator column indices.

For the neutral channel define the all-left ordered vector

\[
 {cal N}=(N^c_{h1},N^c_{h2},N^c_{h3},N_{\ell1},N_{\ell2},N_{\ell3})^T.
\]

The card contains one general complex symmetric matrix

\[
 {cal M}_N=\begin{pmatrix}
 M_{hh}&M_{h\ell}\\M_{h\ell}^T&M_{\ell\ell}
 \end{pmatrix}={\cal M}_N^T.
\]

It has twenty-one complex or forty-two real coordinates.  Both \(M_{hh}\)
and \(M_{\ell\ell}\) are complex symmetric \(3\times3\) matrices and
\(M_{h\ell}\) is arbitrary complex \(3\times3\).  In the convention of the
finite-manifest audit, `lambda_N = M_hl^T`.  The complete junction mass ledger
therefore has `90 + 42 = 132` real coordinates.

The long--long block is not a dispensable extension.  The long neutral is an
SM and compensated-triality singlet, so every symmetry that admits the
neutral bridge also admits \(NN\).  A zero \(M_{\ell\ell}\) is a numerical
slice unless an additional selection rule is separately derived.  Engine
test 8 must exercise nonzero high--high and long--long blocks, a relative
complex phase and the associated eta/Pfaffian branch.

No other endpoint mass is present.  This absence follows from the frozen
endpoint representations and chiral projectors.  Normal-derivative fermion
bilinears are reduced with the bulk equations only after the regulator has
proved that the boundary variational problem is nonsingular.

## 5. Family-basis quotient and covariance

The bulk family group is

\[
 U(3)_{\Psi_L}\times U(3)_{\Psi_R}\times U(3)_Q\times U(3)_{L_m}.
\]

The serialized card is one representative of its orbit:

1. whiten each positive bulk family kinetic matrix;
2. diagonalize and order each whitened bulk mass;
3. express every endpoint and junction matrix in those same four frames;
4. retain a representative for residual rephasings and degenerate-subspace
   rotations; and
5. require the engine to prove invariance under those transformations.

With the serialized high-row/long-column convention, the charged bridge
representatives transform as

\[
\begin{aligned}
 \lambda_q&\mapsto U_{\Psi_L}^\dagger\lambda_qU_Q,&
 \lambda_\ell&\mapsto U_{\Psi_L}^\dagger\lambda_\ell U_{L_m},\\
 \lambda_{u,d}&\mapsto U_{\Psi_R}^\dagger\lambda_{u,d}U_Q,&
 \lambda_e&\mapsto U_{\Psi_R}^\dagger\lambda_eU_{L_m}.
\end{aligned}
\]

Hermitian forms transform by conjugation.  If
`U_N=diag(U_h,U_l)` is the induced all-left neutral transformation, then

\[
 K_N\mapsto U_N^\dagger K_NU_N,
 \qquad {cal M}_N\mapsto U_N^T{cal M}_NU_N.
\]

At a bulk-mass degeneracy a canonical eigenvector frame is not unique.  The
card must name either an explicit degenerate-subspace frame or an
orbit-invariant encoding.  The validator flags an undeclared degeneracy.
No boundary kinetic matrix may be whitened independently while leaving the
bulk Dirichlet-to-Neumann map and bridge fixed; that would be a physical
change, not removal of a redundant parameter.

## 6. Topological, CP and regulator ledger

### 6.1 Chern--Simons, eta and theta data

The card fixes integer lattice coordinates for

- short-edge `SU4`;
- long-edge `SU3`, `X3`, `X_SU3_sq`, `X_Spin5_sq`, and `X_grav_sq`;
- twelve regulator mass signs, one for each family copy of
  `Psi_L`, `Psi_R`, `Q`, and `L_m`; and
- an eta/Pfaffian branch integer for each declared sector, a spectral cut,
  a faithful-quotient lift and a Pfaffian orientation.

The integer entries are meaningful only with the named normalization-lattice
identifier; the schema does not pretend that an arbitrary covering-group
integer is already the faithful-quotient quantization theorem.

Ten boundary theta representatives, in the same factor order as the
tangential kinetic entries, are required in the canonical interval
`[-pi,pi)`.  A named anomalous-chiral-rotation quotient and a physical
strong-CP invariant representative are also required.  These angles do not
enter a CP-even determinant magnitude, but omitting them would make the eta
and EDM bookkeeping incomplete.

### 6.2 Self-adjoint thin-boundary prescription

`regulator.boundary_realization.mode` is either:

- `closed_quadratic_form`, with named trace map, Green boundary form, jump
  map and BRST/ghost domain; or
- `smooth_thickness`, with the same data plus a positive thickness, profile
  identifier and a declared zero-thickness order of limits.

A bare delta-function coefficient multiplying \(F_{\mu5}^2\) is not a
complete prescription.  The same realization must define gauge, ghost,
charged-fermion and neutral Nambu/Pfaffian kernels.  `regulator` also records
background-field gauge, positive gauge parameter, a Wilsonian cutoff,
matching/subtraction schemes, the common `V(theta)-V(0)` regulator and smooth
spectral threshold rule.

Gaussian integration of an edge with its junction source held fixed also
produces a fixed-source determinant (the edge **cap**).  The cap is derived
from the bulk transfer and far relation, so it is not another matched
coefficient and is not separately counted.  It must nevertheless be included
in every spectral ratio unless its theta ratio is proved to be one.  At a
Dirichlet-to-Neumann chart pole the engine must use the unreduced matching
matrix or a continuous Darboux chart.  The neutral Pfaffian must Nambu-double
the entire connected electric-neutral sector, including the neutral part of
`lambda_ell`, rather than only the six singlets.

## 7. Validation rules

The Python validator has two levels.

- `structural` checks exact keys and supports, dimensions, finite numbers,
  representation labels, matrix symmetry/Hermiticity, fermion contact
  semidefiniteness, ordered masses, discrete signs and branches, regulator
  completeness, count identities and stop-rule consistency.
- `engine-ready` additionally requires all eight workplan tests to carry
  `pass` status, evidence path and SHA-256, and to meet their registered
  numerical thresholds.

The eight records under `validation` are fixed:

| ID | machine requirement |
|---|---|
| `T1_manifest_closure` | validator count report equals `6/10/30/12/180/132`; every block has its support and transformation law |
| `T2_decoupling` | zero bridges reproduce the Gate-761 determinant to relative error at most `1e-10` and its \(\theta=0\) sign result |
| `T3_analytic_anchors` | scalar/one-family Dirichlet-to-Neumann responses agree to relative error at most `1e-10`, and shifted roots to at most `1e-9` |
| `T4_basis_covariance` | maximum determinant-ratio change is at most `1e-10` |
| `T5_large_gauge` | evenness and \(2\pi\)-periodicity errors are each at most `1e-10` |
| `T6_ultraviolet_control` | predicted high-momentum falloff is recorded and two-cutoff quadrature stability passes a declared tolerance no looser than `1e-7` |
| `T7_domain_stability` | positive Euclidean form, no contour zero and a strictly positive first unwanted pole |
| `T8_neutral_completeness` | nonzero \(M_{hh}\), nonzero \(M_{\ell\ell}\), real and imaginary mass data, a relative phase and eta branch are all exercised; the validator directly checks the first three necessary matrix conditions |

Passing structural serialization is not `ENGINE PASS`.  In particular, the
validator cannot infer positivity of the regulated gauge operator merely
from its boundary matrices; that belongs to `T7_domain_stability`.

## 8. Open-region and stop-rule records

Only an engine-passed card may carry an `open_breaking` pass.  Such a record
must provide a positive radius in a named dimensionless norm, an interior
angle \(0<\theta_*<\pi\), positive curvature, positive kernel and pole
margins, two distinct quadrature resolutions, and two distinct UV cutoffs.
Its centre must be selected without observed electroweak, Higgs, flavour,
neutrino or precision data.

The only Card-761A outcomes are:

- `not_evaluable`: a required block, domain/eta convention or determinant is
  absent; Gate-761 re-entry is false;
- `engine_pass`: all eight tests pass; Gate 761 may be reassessed, but no
  physical viability is implied;
- `open_breaking_witness`: all eight tests and the open-ball certificate
  pass; this establishes only structurally open matched-EFT Wilson breaking;
  or
- `structural_no_breaking`: an exact proof covers the complete allowed
  quadratic card.

`gate762_licensed` is always false in this subordinate card.  Gate 762 can be
licensed only by a later full Gate-761 pass including RG, pole/residue and
controlled-error extraction.

## 9. Exact raw-coordinate count

The validator reports, but does not interpret as a naturalness measure,

| block | raw real coordinates |
|---|---:|
| bulk gauge | 6 |
| boundary tangential gauge | 10 |
| boundary normal gauge | 30 |
| bulk fermion mass eigenvalues | 12 |
| boundary fermion kinetics | 180 |
| charged plus neutral junction masses | 132 |
| **continuous subtotal before lengths and CP/topological data** | **370** |
| lengths | 2 |

The count is a serialization count in the canonical bulk representative.  It
is not the dimension of one global physical quotient chart: residual family
orbits and enhanced stabilizers at degeneracies change local quotient
coordinates.  Conversely, field redefinitions never justify deleting an
allowed matrix block.

## 10. Validator use

```text
python audits/validate_gate761a_card.py CARD.json
python audits/validate_gate761a_card.py CARD.json --level engine-ready
python audits/validate_gate761a_card.py --print-contract
```

Successful structural validation means only that `CARD.json` is a complete,
algebraically consistent Card-A representative.  The validator deliberately
contains no benchmark values, optimizer, likelihood, observed target or
default long--long Majorana zero.

**CONTRACT RESULT: the maximal Gaussian card is finite and serializable.  It
requires the cross-edge normal gauge forms and the coupled neutral Hermitian
kinetic and complex-symmetric mass forms.  Serialization alone does not cure
Gate 761; the full response engine must still pass all eight registered
tests.**
