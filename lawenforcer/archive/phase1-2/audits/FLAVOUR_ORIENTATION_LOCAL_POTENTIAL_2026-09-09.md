# A bounded local competition selecting partial flavour overlap

9 September 2026. New declared action modules; no earlier file or Card is changed. The main result is a bounded renormalizable potential for the two **existing short-far Hermitian kinetic fields**, with a stable partially noncommuting local minimum. Its connection to the actual graph vacuum is stated conditionally. The checker/result under this prefix contain 35 exact-algebra and numerical controls; numerical stationary-point data are explicitly not interval certificates.

## 1. The additional symmetry and why placement matters

The main candidate replaces independent family groups by a common global U(3), together with a relative chiral U(1). The two short-far Hermitian fields transform by the same conjugation; the junction bridge transforms as `Y -> exp(i beta) U Y U^dagger`. These are new full-action assignments, not symmetries discovered in old S2. Every other coefficient field, fixed bulk datum, coupling and scalar potential must respect the proposed assignments. The quantum anomaly and regulator status of the relative U(1) remains a separate requirement.

A rank-one bridge can have the target-free extra potential `xi |Tr Y|²`, xi>0. Combined with the preceding rank-one selector, it selects

    Y = s a b^dagger,   ||a||=||b||=1,   a^dagger b=0.

Thus Y is rank-one nilpotent. No desired numerical flavour angle is inserted; orthogonality follows from minimizing a nonnegative invariant. Common conjugation is crucial: `Tr Y` is not an invariant of two independently acting U(3) groups. The relative chiral phase preserves its modulus squared.

At the short far vertex, Psi_L and Psi_R are different Pati–Salam representations. Their Hermitian coefficient fields are gauge-singlet family matrices, so a local conjugation-invariant scalar interaction between them is allowed, while a local fermion LR mass still is not. Their flavour tensors are not moved into the junction. Graph locality must continue to forbid independent flavour-sensitive bilocal matching. Installing both left and right orientation tensors at the junction instead would permit a local `C_A Y C_B` bridge correction and lose the previous separation argument.

## 2. Rank-two far fields and a globally bounded polynomial

Let `Phi_a=M_F H_F,a` be the canonical Hermitian fields, with kinetic metric `Tr(dPhi_a²)/2`. Choose

\[
 V_0=\sum_{a=A,B}\left\{\lambda_a\operatorname{Tr}(\Phi_a^2-h_a\Phi_a)^2
 +\eta_a(\operatorname{Tr}\Phi_a^2-2h_a^2)^2\right\},\qquad \lambda_a,\eta_a,h_a>0. \tag{1}
\]

Each zero is `Phi_a=h_a C_a`, where C_a is an orthogonal rank-two projector. The trace-square equation makes every eigenvalue either zero or h_a, and the norm equation fixes the number of nonzero eigenvalues to two. This is a rank selection with one scale per field, not a list of three target eigenvalues.

Add the local mixed quartic

\[
 V_{\rm mix}=\rho\operatorname{Tr}(\Phi_A^2)\operatorname{Tr}(\Phi_B^2)
 -\gamma\|[\Phi_A,\Phi_B]\|_F^2,\qquad \rho>2\gamma>0. \tag{2}
\]

The negative commutator term rewards noncommutation. Equation (2) is nevertheless nonnegative on **all** Hermitian matrices. To prove the required bound, diagonalize A: each off-diagonal coefficient in `||[A,B]||²` is `(a_i-a_j)²|B_ij|²`, and `(a_i-a_j)²<=2 sum_k a_k²`. Summing gives `||[A,B]||²<=2 Tr A² Tr B²`. Hence (1)+(2) is bounded below and coercive. Merely adding a negative commutator term without a bounded quartic completion would not suffice.

Write `C_A=I-u u^dagger`, `C_B=I-v v^dagger`, and `t=|u^dagger v|²`. On the rank-two orbit,

\[
 V_{\rm mix}=4\rho h_A^2h_B^2-2\gamma h_A^2h_B^2t(1-t). \tag{3}
\]

It has its unique relative-overlap minimum at t=1/2, with positive curvature `4 gamma h_A²h_B²`. The value one half follows from the invariant commutator maximum; it is not specified as a target angle in the potential. The absolute common orientation remains a global symmetry orbit.

## 3. Actual radial stability, not an exact-projector assumption

For each rank-two zero of (1), the nine-coordinate Hessian has four orbit zeros, four eigenvalues `2 lambda_a h_a²`, and one radial eigenvalue

\[
 m_{{\rm rad},a}^2=2(\lambda_a+8\eta_a)h_a^2. \tag{4}
\]

The unit radial matrix is `C_a/sqrt(2)`. Reusing the rank-one normalization `C_a` would give a wrong scalar mass and mixed covariance.

At nonzero rho and gamma the minimum is generally **near** these projectors. Mixed gradients shift radial and other normal directions; it is incorrect to claim exact rank-two Phi eigenvalues without solving those equations. For rho=r gamma with fixed r>2 and sufficiently small gamma, the normal Hessian of (1) is invertible. Solve the normal equations first: their displacements are O(gamma). The remaining relative-angle potential is gamma times (3), plus O(gamma²), so its strict interior minimum persists. This supplies an open local-stability result on the quotient by common conjugation. Seven common-orbit directions remain massless in the scalar subsystem.

A reproducible full eighteen-real-coordinate minimization uses `lambda_a=eta_a=h_a=1`, `rho=0.003`, and `gamma=0.001`. Analytic gradients and the analytic full Hessian give:

| diagnostic | value |
|---|---:|
| gradient norm | 6.80e-12 |
| null-eigenvector overlap t | 0.500000000000 |
| eigenvalues of either Phi | approximately (-0.000498977, 0.999110792, 0.999612434) |
| smallest positive normal Hessian eigenvalue | 0.00400089134 |
| normal/orbit dimensions | 11 positive / 7 zero |

The tiny signed eigenvalues of the numerical orbit Hessian are rounding residuals, not a proof of stability by themselves. The analytic small-coupling construction gives the stability mechanism; the numerical witness is a diagnostic of its full-field implementation. No measured masses are used. These numerical scalar parameters are not asserted to be the final graph-vacuum registration.

### 3.1 Separate full-field check at the registered scalar coefficients

The earlier comparison is preserved unchanged. A **second** eighteen-coordinate calculation now uses the registered `lambda_A=lambda_B=eta_A=eta_B=0.1`, `h_A=h_B=1`, `rho=3e-6`, and `gamma=1e-6`. The helper performs no file IO and does not import an unguarded historical checker. It solves the equivalent base-one potential with rho=3e-5 and gamma=1e-5, then multiplies its energy, gradient, and Hessian by 0.1. The field coordinates and eigenvectors do not rescale.

| registered-coefficient local scalar diagnostic | value |
|---|---:|
| potential value | 1.14998455574684e-5 |
| gradient norm | 2.6638e-13 |
| null-direction overlap t | 0.500000000000 |
| eigenvalues of Phi_A | (-4.999897295e-6, 0.999991111079411, 0.999996111243308) |
| eigenvalues of Phi_B | (-4.999897295e-6, 0.999991111079315, 0.999996111243212) |
| smallest positive normal Hessian eigenvalue | 4.00000880177473e-6 |
| remaining ten positive normal eigenvalues | eight near 0.2, two near 1.8 |
| seven orbit eigenvalue residuals | absolute value below 1.75e-13 |
| largest absolute eigenvalue displacement from (0,1,1) | 8.88892068485e-6 |
| largest Frobenius distance to the nearest rank-two projector | 1.09148666164e-5 |

Thus the numerical scalar checks retain eleven positive normal modes and seven common-orbit zero modes; each eigenvalue displacement is below 1e-5 and each nearest-projector Frobenius distance is below 1.2e-5. These are reproducible numerical thresholds for this stationary point, **not directed error enclosures**. They quantify the finite-coefficient deformation that an exact-projector calculation omits.

This second calculation is still only the local short-far scalar potential. Its t=1/2 stationary point omits the graph determinant and variations of Y and other coefficient fields. The separately selected graph-orbit minimum can have a different t. The two Hessians must not be combined verbally into a proof that the complete unrestricted coupled vacuum has been solved; that requires evaluating one common full Hessian at one common stationary point.

## 4. Competition with orthogonal left/right junction axes

For the nilpotent Y above, define its overlaps with the far kinetic projectors:

    x = a^dagger C_A a = 1-|u^dagger a|²,
    z = b^dagger C_B b = 1-|v^dagger b|².

The isolated positive far-kinetic graph effect prefers x=z=0 in the minimal determinant calculation. Since a and b are orthogonal, that choice forces u=a, v=b and t=0. It now competes with the local preference t=1/2 rather than sharing its minimum.

At fixed t, the exact geometric bound is

\[
 x+z\ge1-\sqrt{1-t}. \tag{5}
\]

For a proof, `|u^dagger a|²+|v^dagger b|² <= 1+a^dagger(uu^dagger-vv^dagger)a`, since a and b are orthogonal. The largest eigenvalue of the projector difference is `sqrt(1-t)`. Equality is achieved by a symmetric rotation in the a,b plane. Then both overlaps equal `(1-sqrt(1-t))/2`, so both are nonzero whenever 0<t<1.

As a transparent **leading-force model**, suppose the actual graph contribution is `w(x+z)` with w>0. Combining (3) and (5) gives

\[
 V_{\rm rel}(t)=w(1-\sqrt{1-t})-2\gamma h_A^2h_B^2t(1-t)+\mathrm{const}. \tag{6}
\]

Its second derivative is strictly positive. An interior minimum exists when `gamma h_A²h_B²>w/4`, and lies between zero and one half. Thus a finite open competition region can force **both** sides away from the graph-decoupling orientation without inserting the resulting angle. This is a sufficient mechanism in the displayed force approximation. Unequal or nonlinear graph forces, the finite-M_F corrections and all scalar normal equations must be computed for the actual candidate; (6) is not substituted for that calculation.

At an interior orientation the projected collective tensor `P_A C_A Y C_B P_B` can be nonzero, where `P_A=I-aa^dagger` and `P_B=I-bb^dagger`. The previous far-graph mass mechanism can then operate. Its old rank-one radial-only covariance must **not** be reused: (2) mixes normal and angular scalar directions, and the new loop needs the full scalar Hessian/covariance and the Frechet derivatives of the two exponential kinetic maps. The leading `1/M_F` derivative is the corresponding canonical matrix direction; a special commuting radial formula is not a substitute for the angular vertices.

Concretely, at the projector limit `Phi=hC`, set Q=I-C and let E be a unit Frobenius canonical direction. The exact derivative needed by the symmetrized vertex is

\[
 K'[E]=L_0\left[\frac{e^{h/M_F}}{M_F}CEC+\frac1{M_F}QEQ
 +\frac{e^{h/M_F}-1}{h}(CEQ+QEC)\right]. \tag{7}
\]

For an actual shifted minimum use the divided difference `(exp(lambda_i/M_F)-exp(lambda_j/M_F))/(lambda_i-lambda_j)`, with its continuous diagonal limit. In a canonical matrix basis E_I the scalar propagator is `D(q)=(q² I+Hessian V)^(-1)`, restricted or extended to all fields participating in the chosen coupled Hessian. The mixed mass diagram contains the sum over `D_(AI,BJ) K'_A[E_I] G_AB K'_B[E_J]`; it is not obtained by multiplying the old radial scalar covariance by a new projector factor. The scalar-subsystem orbit modes and their mixing with the dynamical junction Y must be included when constructing the full vacuum Hessian. Equation (7) tends to `L0 E/M_F` in every direction, fixing the leading large-M_F normalization.

## 5. All allowed terms and what is actually protected

Common U(3) admits further invariants, including `Tr(Phi_A Phi_B)` at dimension two, cubic `Tr(Phi_A² Phi_B)` and `Tr(Phi_A Phi_B²)`, quartic `Tr(Phi_A² Phi_B²)`, `Tr(Phi_A Phi_B Phi_A Phi_B)`, and products of traces. Their coefficients are independent action data. At fixed projector ranks and scales, every renormalizable invariant restricts to a constant plus `A t+B t²`. A robust interior minimum requires `B>0` and `-2B<A<0`. This is an open inequality, not a symmetry-fixed exact angle. Small allowed perturbations preserve an interior local minimum when its normal and angular gaps remain positive; arbitrarily large lower-degree terms need not.

No full-action sign or exchange symmetry is silently imposed to delete those terms. A bare sign flip of a logarithmic kinetic field does not preserve its `exp H` matter coupling. The short left and right Pati–Salam source representations likewise do not automatically provide an exchange symmetry. An exact choice of the simple coefficients in (2) is not radiatively closed merely because every term is family-invariant. The appropriate claim is a bounded **open region** of scalar couplings supporting partial overlap, with matching and radiative corrections still to be controlled.

The relative chiral U(1), anomaly conditions, scalar scale hierarchy, and common-family identification are newly declared premises requiring their full-action checks. If an allowed bilocal flavour coefficient is retained, the finite mass prediction again acquires arbitrary matching data. This construction supplies a local competing orientation force; it does not yet prove a global coupled quantum vacuum or calculate a new physical mass.

## 6. Why two other tempting local modules are insufficient

With only one Hermitian matrix H and a rank-one bifundamental Y, the mixed invariants `Tr(H YY^dagger)` and `Tr(H² YY^dagger)` are linear in projector overlap. The first squared-overlap invariant is `Tr(H YY^dagger H YY^dagger)` of dimension six. A sextic angle preference can be imposed in an EFT, but an allowed cubic or quartic term can dominate it; no protection follows from a rank-one ansatz alone.

Three existing traceless Hermitian fields at one common-family vertex admit a useful renormalizable comparison:

    V_frame = sum_i lambda_i(Tr H_i²-2h_i²)²
              + gamma sum_(i<j)||{H_i,H_j}||².

All terms are nonnegative. Its zero configurations are a Pauli frame `H_i=h_i sigma_i` on a common two-dimensional plane, with a common one-dimensional kernel. To see this, diagonalize nonzero traceless H1. A nonzero traceless H2 anticommuting with it requires the spectrum `(h,-h,0)`; H2 then acts off-diagonally on that plane. H3 anticommuting with both supplies the remaining Pauli direction. At unit coefficients/scales the exact twenty-four-coordinate Hessian has eigenvalues 16 (six times), 6 (eight), 16/3 (three), and zero (seven). It is a stable noncommuting frame, with physical global orbit modes.

This comparison does **not** solve the required graph orientation: rank-one Y can align with the common kernel and avoid all three matrices. If the fields instead occupy different A/B family spaces, their commutators are not invariant under independent family groups. If both A/B frames and Y are placed at the junction, local flavour mass matching becomes allowed. Those placement and common-kernel obstructions are why the two short-far rank-two construction, with its explicit new common symmetry and competing nilpotent axes, is the main candidate here.

Run `python audits/FLAVOUR_ORIENTATION_LOCAL_POTENTIAL_2026-09-09_CHECKS.py`. The checks distinguish exact identities from the full-field numerical witness. The actual graph orientation minimization, new scalar covariance mass integral, anomaly-compatible action and empirical holdout remain separate deliverables.
