# Off-shell classical inverse, fixed-loss advances and the next estimate

Date: 2026-09-08. Foundation step 9, following [moving tangent regularity](FOUNDATION_REGULARITY_2026-09-08.md). This pass concerns the same selected leading two-derivative action S2, physical graph, independent sigma, source messenger and Einstein/scalar system. It advances the general smooth classical construction; it does not derive the selected action from the metric fibre.

The actual reduced evolution map and its smooth linear inverse are now defined away from solutions. The finite gauge constraints and physical Einstein equations can be recovered at a source-free zero. The moving time-form inverse is tame, the actual stationary coupled inverse has a fixed source loss of two derivatives, and a total-order reconstruction removes the earlier growing-loss derivative count. One causal smoother works at every grade, including the highest-time spatial H0 component. The general moving spatial high-low estimate and nonlinear convergence remain open.

## 1. The off-shell problem is now an actual equation map

The [reduction proof](FOUNDATION_INVERSE_REDUCTION_2026-09-08.md) begins with the full action, using one pointwise coordinate chart Phi and one fixed reference Coulomb slice. Split the temporal gauge variable into the reference-complement part alpha and the retained finite stabilizer multiplier a(t). In complementary alpha the Lagrangian is exactly quadratic:

\[
 \mathcal L=\mathcal L_0+\tfrac12\langle\alpha,L_U\alpha\rangle
                  -\langle\mathcal B_U,\alpha\rangle,
 \quad \alpha_*=L_U^{-1}\mathcal B_U,
 \quad \widehat{\mathcal L}=\mathcal L_0
                  -\tfrac12\langle\mathcal B_U,L_U^{-1}\mathcal B_U\rangle.
 \tag{1}
\]

L_U is the actual positive complementary gauge-orbit operator; B_U includes the topological current, shift and independent boundary pairings. It is affine in velocities, and L_U has no velocity dependence, so elimination preserves second order in time. The construction does not invert the changing full stabilizer or propagate a new temporal gauge degree of freedom.

The reduced graph equation is the unrestricted coordinate Euler residual minus R0 p, with its actual natural conormal and independent sigma equations. Here p is a normalized complementary pressure. The raw source tuple contains arbitrary smooth flat bulk, sigma and natural forces; it has no homogeneous on-shell Ward restriction and no independent pressure Neumann datum. Fixed value/divergence rows are built into the unknown space. The Einstein output is the harmonic reduced Einstein equation, retaining its complete metric-dependent stress and gauge-reduction terms.

Every derivative of the eliminated inverse is retained. In particular,

\[
 (\alpha_*)_h=L_U^{-1}((\mathcal B_U)_h-(L_U)_h\alpha_*),
 \qquad (L_U^{-1})_h=-L_U^{-1}(L_U)_hL_U^{-1}.
 \tag{2}
\]

The Hessian also contains the chart correction E(Phi(U)) contracted with Phi'' and the exact Schur contribution −S_Ualpha L_U^-1 S_alphaU. These are present at intermediate fields. The harmonic vector likewise contributes its nonzero off-shell variation. The existing smooth form and augmented elliptic construction applies to this complete derivative in the declared positive principal chart; source-free equations were not needed for its principal estimates. It gives a smooth zero-past, temporally causal linear inverse for every smooth flat raw source tuple. Spatial light-cone support of the Coulomb coordinates is not asserted. This is more than an on-shell physical tangent theorem, but smooth existence of these inverses does not by itself give a tame bound for their dependence on U.

## 2. Finite Gauss and harmonic constraints are recovered at zero residual

The [constraint proof](FOUNDATION_INVERSE_CONSTRAINTS_2026-09-08.md) retains the reference stabilizer K0 before choosing its temporal gauge. Its generic Lie algebra has dimension nine; the relative PQ factor contributes no constant ghost. K0 preserves the reference slice and the chosen sigma chart. If T_q is its actual induced infinitesimal action and mu is the residual Gauss component, the action identity is

\[
 \dot\mu-\operatorname{ad}_a^*\mu=T_q^*E_q,
 \qquad a=0\ \Longrightarrow\ \dot\mu=T_q^*E_q.
 \tag{3}
\]

Thus a forced reduced equation can drive the finite Gauss residual. Its entire time history is not an independently prescribable output. At a zero of the reduced evolution, compatible mu(0)=0 implies mu=0. Combined with the already solved complementary temporal Gauss equation, the full gauge identity gives C* p=0, where C=R0*R is the actual coordinate cross operator. Its complementary inverse gives p=0. All spatial gauge equations then hold as well.

At that final zero the complete integrated matter stress is conserved. The divergence of the reduced Einstein equation gives the homogeneous wave equation Box_g H_nu+R_nu_rho H^rho=0. Initial harmonic data and the full initial Einstein constraints give its zero solution. This recovers the physical equations from a reduced zero. Intermediate iterates may have both matter and harmonic residuals; the homogeneous subsidiary equation is not imposed on them. All initial constraints and corner compatibility remain premises.

## 3. The fixed-loss results and the corrected derivative count

The [tame-estimate proof](FOUNDATION_INVERSE_TAME_2026-09-08.md) retains ordinary bulk and independent sigma Sobolev scales. Natural forces have H^(s+1/2), compatible value lifts H^(s+3/2) and divergence lifts H^(s+1). Pressure is one spatial order below q; the stiffness auxiliary eta is at the same order as q and is distinct from both pressure and temporal alpha.

For the moving form equation M u_tt+(M_t+D+B)u_t+Ku+T1u=F, corrected time energies cancel the rough differentiated K terms. Each remaining term has a conserved sum of coefficient-derivative weight and lower solution level. Iterating the resulting finite recursion and interpolating its coefficient/data factors gives

\[
 N_k(u)\le C_k(A_0)\{F^*_{k+2}+A_kF^*_2\}.
 \tag{4}
\]

N_k controls time jets through k in V and velocities through k+1 in H; F*_k is the C^k_t V* source norm. A_k uses the operator coefficient C^(k+3)_t norm. All high coefficient time norms occur linearly outside the low-norm energy constant. The fixed two-source-derivative loss comes from the explicit V* to V source lift, including its mass, gyro and lower-position compensation. This is a moving **time/operator-scale** theorem, not yet a full moving spacetime/body tame theorem.

Set

\[
 \mathcal U_m(u)=\sum_{j=0}^m\|u^{(j)}\|_{C_tX^{m+1-j}}
                    +\|u^{(m+1)}\|_{C_tH},
 \qquad
 \mathcal F_m=\sum_{j=0}^m\|F^{(j)}\|_{C_tY^{m-j}}.
 \tag{5}
\]

The improved reconstruction proves u^(j) in X^(r+1) whenever j+r<=m. The X2 step uses the already controlled u^(m+1) in H. Thereafter the two spatial derivatives of an elliptic step trade for two total time/tangential derivatives; ascending the lower time index handles the actual differentiated natural rows. The data order does not have to increase by two extra times at every one-space gain.

For the actual fixed stationary coupled graph this gives the tame linear inverse

\[
 \mathcal U_m(u)\le C_m\mathcal F_{m+2}(F)
                         \quad\hbox{for every }m\ge0.
 \tag{6}
\]

For moving fields the same total-order reconstruction gives a finite-seminorm bound with this source offset, but its coefficient constants have not yet been proved tame. It is incorrect to infer growing derivative loss from the older nonsharp bootstrap, or to infer moving tame dependence merely from (6).

## 4. One smoothing family works at every grade

The [iteration proof](FOUNDATION_INVERSE_ITERATION_2026-09-08.md) constructs a signed Schwartz kernel supported in the entire past half-line with every positive moment zero. An explicit entire product p(z)=P_infinity^-1 product_(j>=1)(1-z/2^j) gives coefficients a_k decaying like 2^(-k(k+1)/2). Dyadic rescalings of a bump in (1,2) then give rho with integral s^n rho(s) ds=delta_n0. The causal convolution

\[
 J_\theta u(t)=\int_1^\infty\rho(s)u(t-s/\theta)\,ds
 \tag{7}
\]

preserves flat initial data and vanishes identically before time 1/theta. All-order moment cancellation and the differentiated kernel rho+s rho' prove gain, approximation and parameter-derivative bounds at every grade. Unbounded past support is essential to evade the compact-support all-moment obstruction.

The same coefficient sequence gives a single spatial Seeley-type extension. A new correction is necessary at spatial H0: a fixed-width boundary trace lift is not bounded there. The correct forbidden-value lift has thickness theta^-1. Its H^b norm costs theta^(b-1/2), which cancels the raw boundary trace cost theta^(1/2-a). Apply the fixed reference Coulomb projection afterwards; it restores the joint normal/sigma row. The resulting scale is bounded even for the highest pure-time H0 derivative. Independent sigma remains independent, and moving natural conormal rows stay in the equation map.

On ordinary total-order mixed time/spatial flat completions, both unknown and full source scales therefore have gain, approximation and theta-derivative estimates with exponents (beta-alpha)_+, beta-alpha, and beta-alpha-1 respectively. This closes the earlier finite-grade smoothing limitation. It does not prove the nonlinear inverse estimate.

## 5. The next central task is now a specific estimate

The missing estimate is a **joint moving spatial high-low estimate** for the actual local pressure/stiffness-Gauss saddle and its parameter derivatives. At every order m, high derivatives of U must multiply only a fixed low norm of (q,p,eta); the high solution norm must have constants controlled by a fixed low norm of U. The estimate must retain bulk, independent sigma, natural conormal and pressure rows at the half-order offsets above. A smooth dependence theorem with unrestricted high-norm constants is insufficient.

The next continuation should do the following in order:

1. Prove that high-low saddle estimate and its first/second parameter versions on the fixed positive principal chart, including the ordinary Robin/cross Green maps.
2. Combine it with (4) and the total-order reconstruction to specify fixed losses in the full moving off-shell right inverse and the actual residual map's second derivative.
3. Establish low-grade constants on a common short interval and meet one finite smallness threshold for the fixed Borel residual. Then run the now-specified iteration and prove uniqueness/direct dependence in the intended class.

The verified primary framework is [Secchi's theorem 2.4](https://iris.unibs.it/bitstream/11379/483535/1/Nash-Moser-Secchi2.pdf). Its neighborhood-wide tame second-derivative and right-inverse hypotheses have not all been verified here. Its higher-regularity argument upgrades the same solution on one interval. A flat residual is smaller than every fixed power of T, but cannot automatically beat an unspecified threshold epsilon(T). This uniform-time point remains part of the application proof.

Once that analytic construction yields a reduced zero, section 2 supplies physical recovery. Compatible initial-data realization beyond the existing full-corner class remains a separate question. The finite-Grassmann theorem still applies to admitted smooth bodies; no new arbitrary nonlinear body is claimed before the missing estimate and convergence are supplied.

## 6. Evidence and manuscript synchronization

Companion derivations were independently reviewed across the reduction, time-energy, elliptic-counting, smoothing and subsidiary arguments. The [public finite checker](FOUNDATION_INVERSE_2026-09-08_CHECKS.py), [result](FOUNDATION_INVERSE_2026-09-08_RESULT.json) and [validation manifest](FOUNDATION_INVERSE_2026-09-08_VALIDATION.json) record finite algebra controls and artifact integrity separately from continuum proof claims. The [build record](../paper/MONOLITH_INVERSE_BUILD_2026-09-08.json) synchronizes the working source and delivery PDF. Earlier audit artifacts, numbered gates and frozen deposits are retained.

This advances classical formulation of one supplied S2 model. Metric selection of its action, observed matching/vacuum, total interacting PQ quality, unrestricted higher-curvature dynamics and the quantum construction remain unresolved.
