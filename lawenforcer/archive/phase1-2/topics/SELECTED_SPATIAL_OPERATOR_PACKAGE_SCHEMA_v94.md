# Machine-readable selected spatial-operator package: required schema (v94)

Script 462 looks for the following five files under `operator_data/`.  This
document defines the minimum contents needed for a future positive rerun.

| File | Required arrays / metadata |
|---|---|
| `completed_wall_metric.npz` | coordinates, cells/atlas, boundary entities, quadrature nodes and weights, metric and inverse metric, orthonormal frame, spin connection, volume/collar/truncation metadata, Ricci-flat residual |
| `harmonic_connections.npz` | three connection one-forms/link variables, curvature, Chern-class representatives, Hodge residuals, boundary holonomies/characters, gauge convention |
| `kernel_representatives.npz` | three chiral Dirac matrices and mass matrices, eigensections, eigenvalues/singular values, Dirac and Green-identity residuals, refinement identifier |
| `boundary_projectors.npz` | trace matrices, three tangential operators, APS and independently constructed Calderon projectors, boundary spectra/gaps and compatibility residuals |
| `scalar_delta_higgs_modes.npz` | normalized spatial scalar, Delta and Higgs profiles, their mass/operator residuals, the five vertex insertions, complex quadrature outputs and a refinement comparison |

All arrays must share a package identifier and discretization version.  The
metadata must identify the selected algebraic/period point, Kahler class,
volume, collar convention, cap radius, line representatives, and unitary gauge.
At minimum the following tolerances must be declared rather than inferred:

- Ricci-flat/Hodge residual tolerance;
- Dirac-kernel and Green-identity tolerance;
- projector idempotence and boundary compatibility tolerance;
- normalization tolerance;
- overlap refinement tolerance.

A partial collection is diagnostic only.  In particular, the explicit
Weierstrass equation in the rigidity calculation is not this package until a
metric, connection, operator and quadrature realization are supplied.
