# Differentiable completed-wall family package: required schema (v94)

Script 465 audits a physical \(C^2\) completed-wall family stored under
family_data/. A single representative is insufficient. Every item must use
one common real physical coordinate chart \(x=(q,u)\) around the same base
point \(x_0\), one explicitly separate set \(r\) of auxiliary
regulator/domain coordinates, one common field/domain trivialization, and one
declared renormalization scheme and determinant branch. The physical chart
must include every active period, dynamical Kahler/ALE, profile, amplitude,
and matter direction. Product collars, truncations, pregluing scales and a
chosen FI ray remain in \(r\) unless an independent action or deformation
theorem promotes them to, or removes them from, the physical configuration
space. A physical direction may not be hidden by relabeling it as gauge or
regulator.

## Required eight-file package

| File | Minimum contents |
|---|---|
| family_manifest.json | package/refinement IDs and hashes; physical-coordinate and auxiliary-regulator names, units and provenance; base point; marking, chamber, volume, FI/gluing and boundary-link metadata; activation route (source, instability, or constraint); scheme, scale and determinant branch |
| geometry_connection_family.npz | metric, frame, spin connection, harmonic-line connections and collar/cap/gluing fields at \(x_0\), with first and symmetric second physical-coordinate derivatives; auxiliary-regulator convergence/invariance data; Ricci-flat, Hodge, ASD/primitivity, boundary and gauge-fixing residuals for every jet |
| mode_profile_family.npz | normalized wall eigensections and scalar/\(\Delta\)/Higgs profiles, with first and second covariant derivatives in the declared projector/Berry gauge; eigenvalue, normalization, Dirac, Green, APS/Calderon and boundary-trace residuals |
| operator_domain_family.npz | bosonic/fermionic primed operators or certified discretizations; common-domain trivializations; zero-mode/Riesz projectors and first/second derivatives; gaps, Green identities, boundary projectors and refinement IDs |
| overlap_activation_family.npz | the seven complex overlaps \(Z=(m_{12}^2,A,P,d_1,d_2,b_1,b_2)\), their real-coordinate Jacobian and symmetric Hessian, phase convention and direct-quadrature reconstruction; the complete activation/coefficient jet \((c,\mu_i,\lambda_{ij},\kappa_r,\mathcal S_{{\rm cap},i})\), including provenance, dimensions and symmetry class |
| matching_counterterms.json | local matching basis, renormalized coefficients, finite counterterm conditions, scale/scheme transformation rules and allowed uncertainty set; no fitted neutrino target |
| determinant_eta_family.npz | separately itemized determinant modulus and eta/Pfaffian phase; value/gradient/Hessian data on a declared branch; gap, crossing, spectral-flow and recomposition diagnostics |
| quotient_constraints.npz | positive tangent metric, constraints \(C(x_0)\), \(DC\), \(D^2C\); genuine gauge/diffeomorphism/rephasing generators; Lagrange multipliers; physical tangent basis; at least two-refinement gradient, Hessian, projector and residual error bounds |

All eight files must carry one common package ID and compatible refinement
IDs. JSON and NPZ members must be finite, shape-consistent and independently
hashable. At least two numerical refinements are required.

## Shape and consistency rules

Let \(n_x=\dim x\), \(n_z=14\) for the real and imaginary parts of the seven
complex overlaps, \(n_c\) constraints, and \(n_g\) genuine gauge generators.
At minimum,

\[
 DZ\in\mathbb R^{n_z\times n_x},\qquad
 D^2Z\in\mathbb R^{n_z\times n_x\times n_x},\qquad
 DC\in\mathbb R^{n_c\times n_x},\qquad
 G\in\mathbb R^{n_x\times n_g}.
\]

The final two indices of every second derivative must be symmetric within its
declared error. Constraint normals and gauge generators must be independent
after the tangent metric is applied. A direction changing a normalized
overlap or a rephasing-invariant phase may not be placed in \(G\). Discrete
symmetries are audited as separate branches, not removed from the tangent
space. Auxiliary \(r\)-directions do not enter \(H_{\rm phys}\); the result
must instead be invariant under their certified refinement/removal limit.

For \(V=V(x,Z(x))\), the package must reproduce

\[
\begin{aligned}
 D_xV &= V_x+(DZ)^T V_Z,\\
 D_x^2V &= V_{xx}+V_{xZ}DZ+(DZ)^TV_{Zx}
 +(DZ)^TV_{ZZ}DZ+\sum_i V_{Z_i}D^2Z_i .
\end{aligned}
\]

The constrained physical tangent basis \(U\) must obey

\[
 DC\,U=0,\qquad G^Tg_xU=0,\qquad U^Tg_xU=I.
\]

Stationarity and isolation are tested only on the real part of the effective
action and on the constrained Lagrangian Hessian,

\[
 \nabla\Gamma_R+DC^T\ell=0,\qquad
 H_{\rm phys}=U^T\nabla^2(\Gamma_R+\ell\!\cdot C)U .
\]

The eta/Pfaffian phase is audited separately. A branch crossing or a
vanishing spectral gap invalidates a naive real-Hessian certificate.

## Acceptance conditions

1. Provenance is complete and one activation route is fixed before seeing the
   result.
2. The family is genuinely \(C^2\) in a common trivialization; stored
   derivatives agree with independent finite differences/direct quadrature
   within declared refinement bounds.
3. All eight files are present with common package/refinement identifiers and
   every required value, first derivative and second derivative is finite and
   shape-consistent.
4. Constraint, gauge, normalization, domain, projector, Green-identity and
   action-recomposition residuals pass their declared tolerances.
5. The determinant branch is gapped and the eta/Pfaffian ledger is consistent
   throughout the certified neighbourhood.
6. A stationary root is enclosed. Isolation requires a validated lower bound
   \(\lambda_{\min}(H_{\rm phys})-\epsilon_H>0\), stable under the declared
   finite-counterterm/scheme uncertainty and auxiliary-regulator refinement.

Synthetic fixtures may validate the Script-465 algebra and software, but must
never be placed under family_data/ or reported as a K3 discretization.
