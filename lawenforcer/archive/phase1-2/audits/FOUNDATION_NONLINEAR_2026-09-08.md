# Nonlinear classical existence: analytic closure and the remaining smooth theorem

Date: 2026-09-08. Foundation step 6. This continues the [coupled construction](FOUNDATION_COUPLED_2026-09-08.md) without changing its selected action or physical field content. Exact evolution and solution claims concern the selected leading two-derivative action S2. The historical higher-curvature coefficients remain perturbative EFT inputs; their literal fourth-order equations are outside these theorems.

**The full selected equations now have a local existence and uniqueness theorem for admissible analytic initial data, including a fixed finite Grassmann algebra.** The proof uses a convergent analytic evolution construction and the complete initial boundary compatibility hierarchy. It does not establish the desired general smooth-data theorem.

There is also a new ordinary, nonstationary colour-flux/gravity solution of the same action. Its stress is real and nonzero. This extends the explicit solution set beyond the preceding stationary-body Grassmann example, while remaining a specified invariant sector.

For the smooth problem, the remaining obligation is narrower than the previous formulation suggested. True classical odd fermions can be solved degree by degree once the evolving bosonic body and its common forced tangent problem are available. A generic nonlinear theorem for a commuting spinor with a nonzero body is unnecessary for that finite-odd category.

The companion proofs are [analytic existence](FOUNDATION_NONLINEAR_ANALYTIC_2026-09-08.md), [boundary comparison and gauge](FOUNDATION_NONLINEAR_BOUNDARY_2026-09-08.md), [forced fermions](FOUNDATION_NONLINEAR_FERMION_2026-09-08.md), and [nonlinear constraints and flux solution](FOUNDATION_NONLINEAR_CONSTRAINTS_2026-09-08.md). The [registration](FOUNDATION_NONLINEAR_2026-09-08_REGISTRATION.md) fixes the scope.

The working monolith is rebuilt at **466 pages**, with this pass in section 3.10, pages 27–29. The [build record](../paper/MONOLITH_NONLINEAR_BUILD_2026-09-08.json) records source/PDF hashes and rendered-page review. The [validation manifest](FOUNDATION_NONLINEAR_2026-09-08_VALIDATION.json) pins this pass and verifies preservation of the earlier audit artifacts; its finite checks are not a machine verification of the PDE proofs.

## 1. The analytic theorem is a genuine but narrower closure

Fix an analytically presented admissible graph/bundle and spin structure on a compact initial base, positive b and K, fixed source ranks and the supplied analytic action coefficients. Require analytic initial fields with a common complex neighbourhood of the closed graph intervals and base. In addition to the physical Einstein, Gauss and defining constraints, require every equation-generated boundary corner condition.

Use harmonic metric coordinates and temporal internal gauge, retaining the independent sigma field. The complete equations can be expressed in first-order variables for the metric, scalars, gauge curvatures, messenger, sigma, and augmented bulk/endpoint fermions. Endpoint coordinates are temporarily independent in the ambient equation space. The physical trace and conormal relations are kept as identities to be established, not discarded.

In analytic tube norms, multiplication and fixed interval integration are bounded, endpoint evaluation has no loss of analytic width, and one spatial derivative costs one inverse width. Wilson transport is analytic with a locally bounded ordered-integral derivative. With finitely many Grassmann generators, the nilpotent part of an invertible kinetic operator has a finite inverse series. The complete vector field therefore satisfies

\[
 \|\mathscr F(U)-\mathscr F(V)\|_{s'}
      \le \frac{C_R}{s-s'}\|U-V\|_s,\qquad s'<s .
 \tag{1}
\]

The complex-time abstract Cauchy–Kowalevski theorem supplies a convergent solution on a smaller tube and a nonzero time interval. Every boundary residual is analytic in time. All its initial Taylor coefficients vanish by the full compatibility hierarchy, so the residual itself vanishes. The action's complete Ward identities then propagate the physical constraints. This includes the actual sigma/current relations, sourced messenger boundaries and fermion source traces.

The proof applies to the simultaneous finite-Grassmann system, not merely one formal perturbation order. Its analytic initial-data hypotheses are substantive. They neither characterize an open set of all smooth compatible data nor yield a uniform Sobolev lifespan as an analyticity radius tends to zero. The smooth function exp(-1/t²), zero at t<=0, shows why vanishing Taylor coefficients cannot prove boundary preservation in a merely smooth construction.

Thus a full classical local solution theorem is established in a stated regularity category. The general smooth Hadamard theorem and the corresponding source-dependent tangent estimates remain separate.

## 2. Why finite odd fields remove an unnecessary nonlinear task

Write the even variables and odd fermions over a finite Grassmann algebra as

\[
 B=B_0+\sum_{|I|\ge2,\ {\rm even}}\theta^I B_I,\qquad
 \Psi=\sum_{|I|\ {\rm odd}}\theta^I\Psi_I .
 \tag{2}
\]

The body of Psi is zero. At each new even degree, the unknown enters through the **complete bosonic body-linearized operator**. Every fermionic stress or current is known from lower odd degrees. At each new odd degree, the unknown obeys the Dirac equation on B0; changes of b,K,X and their derivatives multiply previously solved odd coefficients and are known forcing.

For example, the higher-degree trace defect in v-X(B) gamma psi=0 contains products X_J gamma psi_K with positive even |J| and smaller odd |K|. It is an affine source for the current odd equation. Treating all derivatives as independently obeying the homogeneous original trace would still be wrong, but their corrections no longer require a simultaneous nonlinear fermion iteration.

The new forced fermion theorem works on an arbitrary admitted smooth positive bosonic body. Full carrier transport makes its trace domain fixed, and the lift (0,h) in the maximal augmented space removes the known affine defect. The common-domain propagator, a variable-resolvent argument for inhomogeneous forcing, and the forced time/tangential jet hierarchy give smooth evolution and recover normal derivatives. The result retains the true endpoint kinetic matrices, source/complement maps and neutral Real condition.

The exact remaining smooth input is:

> On an evolving bosonic body, solve the common linearized gravity/gauge/sigma/scalar/PQ equations with arbitrary admitted smooth bulk and boundary forcing, their complete initial constraints and corner hierarchy, with continuous dependence and constraint propagation.

This is the forced tangent problem, denoted BT in the fermion companion. A homogeneous body existence theorem alone does not imply it. On a nonstationary body, fermion stress is also not separately conserved: the scalar, gauge and sigma forces enter its Ward identity. Independent gravity and matter solves would miss that coupling.

Once BT and the smooth body theorem are proved, finite induction gives the full smooth finite-odd solution. There is no additional generic commuting-spinor theorem hidden in that statement. An infinite Grassmann completion, quantum expectations and quantum brackets do not follow from the finite induction.

## 3. What the boundary analysis repairs

The previous ordinary difference estimate had a moving-current coefficient multiplying the highest electric trace. A variation transported with the sigma frame removes this coefficient variation from the linearized conormal equation. Its connection and collar terms must be retained throughout the bulk equations; changing only the endpoint current is insufficient.

Two gauge choices have different analytic consequences. Setting sigma to its unitary-gauge reference spends its broken endpoint gauge values. Imposing an additional zero normal connection condition there overdetermines the Lorenz gauge transformation. With the legitimate remaining conditions, the longitudinal boundary principal estimate degenerates: curl/div plus the boundary mass energy alone does not uniformly control an ordinary bulk H1 potential norm. A fixed current matrix is therefore not by itself a proof of a good nonlinear gauge.

The reference augmented Coulomb/Hodge presentation retains sigma. Its normal relation is

\[
 P_{\rm allow}(n\rho A_r+C_0^\dagger q)=0 ,
 \tag{3}
\]

with the actual Goldstone coordinate q. It has the paired Robin ghost d†d and the corresponding product Hodge estimate. The local nonlinear gauge slice can be constructed near the reference modulo its finite stabilizer, in the regularity and chart stated in the boundary companion. This supplies the potential regularity that the unitary-gauge shortcut lacked.

The transported or variational difference energy must be combined with that actual gauge estimate. It is not legitimate to combine the ghost boundary conditions of one gauge with the evolution equations of another. The companion separates these comparison/gauge results from the uncompleted time-dependent approximation and forced tangent proof.

## 4. Ordinary nonlinear constraints need not be trapped at the stationary obstruction

The old flat stationary torus has a linearized gravitational cokernel and unbroken Gauss zero modes. Those results remain correct. They do not prohibit every ordinary nonlinear constraint family.

The positive coefficient target supplies an explicit gravitational constraint right inverse away from that stationary degeneracy. Choose six small coefficient components in three sine/cosine pairs on T3, so the three spatial-gradient vectors are linearly independent everywhere. A seventh coefficient has zero spatial gradient. Decompose its target-space velocity into the span of those three gradients, a seventh orthogonal direction and remaining free directions.

The three momentum constraints determine the velocity in the gradient span through the positive 3-by-3 Gram inverse. The Hamiltonian constraint determines the magnitude of the seventh velocity by a square root. A nonzero constant mean curvature can be chosen so the radicand is strictly positive, and the construction persists on the resulting open positive patch. All source, gradient and potential energies enter that radicand.

This is a constructive solution of the full **Einstein initial constraints**, relative to supplied graph data satisfying their own Gauss and boundary requirements. It does not automatically solve the graph's infinite corner hierarchy. No physical coefficient or new scalar species is added: these are already present coefficient fields.

## 5. An exact ordinary colour-flux/gravity solution

There is a fully compatible nonstationary example. Keep b=1, the target coefficients, the selected weak Wilson configuration, covariantly constant sigma, zero PQ connection and the actual sourced messenger profile. Use the same colour connection on the colour factors of the two graph edges, with no internal colour curvature.

Choose commuting orthogonal Cartans

\[
 T_e=\operatorname{diag}(1,1,-2),\qquad
 T_m=\operatorname{diag}(1,-1,0).
 \tag{4}
\]

The magnetic generator is an integral cocharacter. Its flux has the allowed line-bundle presentation L plus L inverse plus 1. Choose a homogeneous electric field in Te and magnetic flux in Tm, both along the first spatial direction, in a Bianchi-I metric

\[
 ds^2=-dt^2+a_1^2dx_1^2+a_2^2dx_2^2+a_3^2dx_3^2 .
 \tag{5}
\]

Their conserved amplitudes can be chosen so the trace-weighted electric and magnetic squares agree. With the unnormalized matrices (4), q_e²=q_m²/3. Both orthonormal fields scale as 1/(a2 a3), so their balance is preserved.

It follows that Tr F_MN F^MN=0 and the colour Pontryagin character vanishes. The radion and PQ equations therefore acquire no gauge source. The gauge stress nevertheless has

\[
 (T_{\hat0\hat0},T_{\hat1\hat1},T_{\hat2\hat2},T_{\hat3\hat3})
       =(\rho,-\rho,\rho,\rho),\qquad
 \rho=\frac{\rho_*}{a_2^2a_3^2}>0 .
 \tag{6}
\]

The positive constant rho_* contains the actual sum of reference edge gauge normalizations and the flux amplitudes. The Einstein equations reduce to a regular ODE:

\[
 \dot a_i=H_i a_i,\qquad
 \dot H_i=p_i/M^2-H_i(H_1+H_2+H_3),\qquad
 \dot\rho=-2(H_2+H_3)\rho .
 \tag{7}
\]

The Hamiltonian constraint is H1H2+H1H3+H2H3=rho/M², and its residual satisfies dot C=-2(H1+H2+H3)C. Thus constraint-satisfying positive initial scale factors give a local analytic, nonstationary ordinary solution. A local analytic time change puts it in harmonic coordinates for comparison with section 1.

All graph endpoint conditions hold: the paired colour connection is in the diagonal stabilizer, its conormal is zero, sigma has no covariant current, and the sourced messenger keeps its true profile and endpoints. The complete selected potential has the same vanishing value and first variation, while the radiation stress is traceless. The mixed PQ term vanishes through the actual colour character, not by deleting its coefficient.

This is an embedded Abelian sector of the existing non-Abelian colour group. It is an ordinary full-action solution, not an open unrestricted nonlinear stability theorem or a prediction of a cosmological colour field.

## 6. What remains to finish the smooth construction

The unresolved theorem should now be stated as a **bosonic** problem with its forced tangent extension:

1. Construct a common time-dependent gauge and approximation preserving the actual augmented normal/sigma conditions, Gauss and the defining constraints.
2. Prove uniform high-order bounds, a lower-order contraction/difference estimate and the forced tangent solver with all natural boundary sources.
3. Couple the harmonic Einstein and scalar variables into those same estimates and propagate their subsidiaries.
4. Apply the already established smooth forced fermion theorem degree by degree.

Analytic existence settles a definite classical category. The ordinary flux solution and matter-assisted initial constraints show that nonstationary bodies are not empty. Neither result supplies the uniform estimates still missing for arbitrary admitted smooth data. The next proof must establish those estimates explicitly; another formal gauge declaration or an isolated energy cancellation would not do so.

The [41-check suite](FOUNDATION_NONLINEAR_2026-09-08_CHECKS.py) and [result](FOUNDATION_NONLINEAR_2026-09-08_RESULT.json) verify finite Grassmann, transported-current, initial-constraint, colour and Bianchi-I identities. These checks are separate from the analytic existence proof and the unresolved smooth theorem. No new physical observable, quantum regulator, total PQ quality result or derivation of the action from metric geometry is claimed.
