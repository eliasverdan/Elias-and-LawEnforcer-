# Odd fermions on an evolving bosonic body: forced domains and finite-Grassmann closure

8 September 2026. Registered scope: the physical classical odd category over a fixed finite Grassmann algebra; the selected common graph action and its full carriers; smooth positive evolving bodies and actual moving source traces. This note owns only this new file. It does not change a Card, action input, earlier proof, canon or manuscript.

**Result and remaining hypothesis.** Smooth inhomogeneous fermion propagation, with moving endpoint kinetic matrices and affine source traces, is proved on any admitted smooth positive bosonic body, locally in a suitable time coordinate. The finite-Grassmann equations are then exactly triangular. No generic nonlinear theorem for a commuting spinor with nonzero ordinary body is needed in this category. The remaining common input is a smooth *forced tangent solver for the bosonic body equations and domains*, not an additional nonlinear fermion estimate. Existence/uniqueness of the homogeneous body alone does not imply that tangent solver; the distinction is explicit below.

This extends [FOUNDATION_EVOLUTION_FERMION](FOUNDATION_EVOLUTION_FERMION_2026-09-07.md) and [FOUNDATION_COUPLED_SPIN_GRAVITY](FOUNDATION_COUPLED_SPIN_GRAVITY_2026-09-08.md). The bosonic common-domain problem remains subject to the current [FOUNDATION_COUPLED_BOUNDARY](FOUNDATION_COUPLED_BOUNDARY_2026-09-08.md) scope.

## 1. The category and the body

Let \(\Lambda_N\) be the exterior algebra on \(N<\infty\) real odd generators, with the physical adjoint reversing their order. Expand even variables \(B\), including metric, radius, coefficients, connections, sigma and PQ fields, and odd variables \(\Psi\) as
\[
 B=B_0+\sum_{\substack{I\ne\varnothing\\ |I|\ {\rm even}}}\theta^I B_I,
 \qquad
 \Psi=\sum_{|I|\ {\rm odd}}\theta^I\Psi_I .
 \tag{1}
\]
Here \(I\) is ordered. Adjoint/reality signs on the coefficients are imposed, not replaced by treating all coefficients as independent complex species. The neutral sector retains its complete Real/Clifford relations. The body of every odd field is zero by definition.

Fix a smooth solution \(B_0\) of the selected bosonic equations on a compact slab over a closed spin three-manifold. Its admitted bundle topology, source ranks and full-carrier transport class are fixed. Require
\[
 b_0\ge b_->0,\qquad
 \ell_{e,0}\ge\ell_->0,\qquad
 K_{v,0}\ge k_-I>0 ,
 \tag{2}
\]
with finite upper bounds and smooth coefficient/geometry bounds on the slab. Positive even matrices over \(\Lambda_N\) mean that their ordinary bodies are positive; their inverses and square roots have finite nilpotent Taylor expansions. Nilpotent coefficients do not change a real causal cone or remove a zero of a body kinetic matrix.

The propagation action is the selected two-derivative classical module with its declared gauge Chern-character interaction. Curvature-squared matching inputs retain their perturbative EFT status; no exact fourth-order evolution theorem is asserted here. The body is allowed to be spatially dependent and time dependent, with nonzero bosonic gradients and currents. It need not be the earlier stationary vacuum or a small-amplitude perturbation of it. The result is local in time and on the positive fixed-rank stratum.

For the Hamiltonian-domain proof choose a smooth time coordinate whose coordinate time vector is timelike, for example a sufficiently short Gaussian-normal slab of the given body. Equivalently one may use the prior lapse/shift condition \(|\beta|_h\le(1-\epsilon)N\). Every smooth spacelike compact initial slice admits such a local normal-flow presentation before caustics. The equations and solution can then be transported back to the original coordinates. This is a coordinate choice on a given body, not a claim that the elliptic graph estimate works in arbitrary ADM coordinates or that a permanent Gaussian gauge solves the gravitational constraints.

## 2. The forced fermion problem, including its trace data

In the action's unnormalized variables let
\[
 \mathcal H_*=\bigoplus_eL^2(\Sigma\times I_e;E_e)
          \oplus\bigoplus_vL^2(\Sigma;F_v),\qquad
 G_0(t)=\operatorname{diag}(\ell_{e,0},K_{v,0}),
 \tag{3}
\]
with the smooth positive base density and spin current identification included. Write \(u=(\psi,v)\). The actual source maps are \(x=X_0(t)\gamma\psi\), \(y=Y_0(t)\gamma\psi\). The homogeneous domain is
\[
 \mathcal Y_t=\{(\psi,v):
     \psi\in H^1_xL^2_r\cap L^2_xH^1_r,\quad
     v\in H^1_x,\quad v=X_0(t)\gamma\psi\}.
 \tag{4}
\]
The endpoint coordinate is independent in the Hilbert completion and constrained by (4) on the strong domain.

The body equation is linear in fermions. On a fixed smooth spin/density presentation write its evolution and inhomogeneous trace as
\[
 \partial_tu=A_{\max}(t)u+F(t),\qquad
 v-X_0(t)\gamma\psi=h(t,x).
 \tag{5}
\]
The maximal expression acts on the ambient bulk/endpoint first-order regularity without the trace equation. In the stationary product notation of the action,
\(iK_0\dot v=B_0v+y-K_0\chi D_\Sigma v+\eta\)
gives endpoint forcing \(-iK_0^{-1}\eta\). General lapse/spin factors are inverted from the actual temporal kinetic matrix; neither an endpoint weight nor a neutral action half-weight is dropped.

All quantities \(F,h\) in the theorem are smooth prescribed sections satisfying the physical Real relations. They need not themselves lie in the homogeneous graph domain. The initial datum satisfies the affine trace at the initial time and the corner hierarchy in section 4.

## 3. Full transport, an explicit lift and strong nonautonomous solvability

Transport the full compatible source projectors by the finite-dimensional ODE
\[
 \dot W_v=[\dot P_v,P_v]W_v .
\]
Extend its anti-Hermitian generator into disjoint edge collars and solve on the entire bulk carrier, with the induced endpoint transport. This is the construction in the preceding fermion note; it acts on both chiral components and transports \(K,B,X,Y\), gradings and Real structure together. It is not endpoint-only whitening and not an extra physical gauge freedom. It produces
\[
 \mathscr W(t)\mathcal Y_*=\mathcal Y_t,\qquad
 \widetilde A=\mathscr W^{-1}A\mathscr W-\mathscr W^{-1}\dot{\mathscr W},
 \quad
 \widetilde G=\mathscr W^\dagger G_0\mathscr W.
 \tag{6}
\]
For a fixed bundle the time transport is global relative to its initial bundle even when no global constant frame exists. For parameter dependence use a common local full-carrier chart near the reference family.

After this transport the affine trace is
\(\widetilde v-X_*\gamma\widetilde\psi=\widetilde h\).
Choose the explicit lift
\[
 \ell_{\widetilde h}=(0,\widetilde h),\qquad
 z=\widetilde u-\ell_{\widetilde h},\qquad
 \dot z=\widetilde A(t)z+f,\quad z\in\mathcal Y_*,
 \quad
 f=\widetilde F+\widetilde A_{\max}\ell_{\widetilde h}
                         -\dot\ell_{\widetilde h}.
 \tag{7}
\]
The lift is deliberately in the maximal ambient domain, not in \(\mathcal Y_*\). Its endpoint equation has well-defined smooth tangential derivatives. It is local in the base position and costs derivatives of \(h\); no rough-data trace estimate is asserted.

The preceding localized resolvent proof applies to every body time: \(\widetilde A(t)\) has the same dense domain \(\mathcal Y_*\), uniformly equivalent graph norms, and smooth dependence \(\mathcal Y_*\to\mathcal H_*\). The physical metrics give a stable family by the telescoping norm estimate, including the temporal kinetic connection. Hence the common-domain evolution \(U_0(t,s)\) exists, is strongly continuous on the domain and on the Hilbert space, and preserves physical current/reality. The external functional-analytic input is [Kato, sections 6–7](https://ilorentz.org/beenakker/MO/Kato_1970.pdf); the spatial resolvent and dynamic endpoint hypotheses are supplied by the earlier local proof.

For completeness, the inhomogeneous strong-domain step can be established directly. Let \(A=\widetilde A\), choose a common resolvent
\(R(t)=(\lambda-A(t))^{-1}:\mathcal H_*\to\mathcal Y_*\), and suppose \(f\in C^1_t\mathcal H_*\). Then
\[
 R'=RA'R,\qquad v=Rf,\qquad
 g=v'-\lambda v\in C_t\mathcal Y_* .
\]
Since \(f=v'-Av-g\),
\[
 \int_{t_0}^t U_0(t,s)f(s)\,ds
   =v(t)-U_0(t,t_0)v(t_0)
        -\int_{t_0}^tU_0(t,s)g(s)\,ds .
 \tag{8}
\]
Every term on the right is continuous in \(\mathcal Y_*\). Differentiating in the Hilbert space proves the equation. Thus for \(z_0\in\mathcal Y_*\),
\[
 z(t)=U_0(t,t_0)z_0+\int_{t_0}^t U_0(t,s)f(s)\,ds
          \in C_t\mathcal Y_*\cap C^1_t\mathcal H_* .
 \tag{9}
\]
This proves the forced problem, rather than assuming a homogeneous propagator accepts arbitrary nonsmooth boundary forcing. Uniqueness follows from homogeneous uniqueness after subtracting two lifts; different admissible lifts produce the same physical solution.

## 4. Smoothness, the forced jet system and corners

After the full transport choose a time-independent domain connection preserving \(X_*\). In local notation the bulk equation is
\[
 \partial_t\psi=A^r\partial_r\psi+A^a\nabla^D_a\psi+A^0\psi+f_{\rm bulk},
 \qquad (A^r)^{-1}\ {\rm bounded}.
\]
For \(w_0=\partial_tu,w_a=\nabla^D_au\), it gives
\[
 \partial_r\psi=(A^r)^{-1}
  \big((w_0)_{\rm bulk}-A^a(w_a)_{\rm bulk}
                         -A^0\psi-f_{\rm bulk}\big).
 \tag{10}
\]
Insert this identity into
\[
 \gamma_0\psi=\int_0^1\psi\,dr-\int_0^1(1-r)\partial_r\psi\,dr,\qquad
 \gamma_1\psi=\int_0^1\psi\,dr+\int_0^1r\partial_r\psi\,dr .
 \tag{11}
\]
The unselected response trace is therefore a bounded map of the finite Hilbert jet vector and the smooth bulk forcing. There is no illicit \(L^2\) trace.

Differentiate the equations in time and by domain-preserving base derivatives. Coefficient derivatives multiply normal derivatives and response traces; use (10)–(11) to replace them. The order-\(m\) system has the form
\[
 \partial_t\mathbf J_m
  =(\operatorname{diag}A+\mathcal B_m(t))\mathbf J_m+\mathbf f_m,
 \qquad \mathcal B_m\in\mathcal B(\mathcal H_*^{n_m}).
 \tag{12}
\]
Its coefficients are smooth prescribed body jets; \(\mathbf f_m\) consists of finitely many forcing derivatives and bounded interval integrals. At each finite order it is \(C^1\) in the Hilbert space when the original forcing is smooth. A bounded perturbation preserves the common-domain theorem, so (8)–(9) apply again. Weak uniqueness against the backward adjoint domain evolution identifies these jet variables with the actual derivatives. This is the same identification argument as in the homogeneous note, with the known terms from \(f_{\rm bulk}\) retained.

The required initial jets are not optional:
\[
 z^{[0]}_0=z_0,\qquad
 z^{[p+1]}_0=
   \sum_{j=0}^p {p\choose j}(\partial_t^j A)(t_0)z^{[p-j]}_0
                       +\partial_t^p f(t_0),
 \qquad z^{[p]}_0\in\mathcal Y_* .
 \tag{13}
\]
Require their tangential derivatives through the corresponding order to satisfy the same trace relation. Before the lift/transport this is the full differentiated affine trace, including \(h\), \(X_0\), and their time derivatives. It cannot be replaced by the power-domain condition for one frozen Hamiltonian.

Equations (10)–(11) recover all normal derivatives after the time/base hierarchy. Smooth compatible initial data and forcing therefore give a unique solution smooth in the bulk up to each endpoint, with smooth augmented boundary fields. In particular the integrated derivative stress and all endpoint bilinears are smooth.

At each fixed order one has a finite estimate
\[
 E_m(t)\le C_m e^{C_m|t-t_0|}
    \left(E_m(t_0)+\int_{t_0}^t\|\mathbf f_m(s)\|\,ds\right).
 \tag{14}
\]
The constants depend on finitely many smooth body derivatives, the fixed order, positive bounds and transport charts. This proves a smooth theorem. It does not assert a derivative-free Sobolev estimate uniform in order or in \(N\).

## 5. Dependence and base support

In a common transported chart, solutions for two bodies/operators satisfy
\[
 (\partial_t-A)(z-\widehat z)
       =(A-\widehat A)\widehat z+(f-\widehat f).
 \tag{15}
\]
The coefficient difference is bounded \(\mathcal Y_*\to\mathcal H_*\). Duhamel and (14), with the finite jets needed at each order, give continuous dependence in the smooth compatible topology. A smooth parameter derivative obeys the same forced equation with source \((\partial_\alpha A)z+\partial_\alpha f\); induction gives smooth parameter dependence for smooth compatible families. This does not claim differentiability of an unrelated rough-data solution map.

Base cutoff multiplication preserves the source domain. The current identity and Dirac principal symbol give propagation inside the light cone of \(g_0\), including the endpoint probability. The lift (7) is base-local, so retarded/advanced forced solutions have base-causal support. This agrees with the causal-energy interpretation of [Bär's Green-hyperbolic analysis](https://arxiv.org/abs/1310.0738); the dynamic-domain estimate itself is the one above. No locality in the internal coordinate is asserted for a Wilson interaction connecting points of one edge.

Solving an initial elliptic Gauss/Einstein constraint may already give data with broad base support. The support statement concerns the evolution of the admissible data actually supplied; it does not make that initial constraint solve local.

## 6. Exact triangularity: why the coupled trace is known forcing

The selected action is even. Its fermion equation is odd; its bosonic equation is even. At the body \(\Psi_0=0\), so its first variation has no mixed even/odd block. Smooth nonlinear functions of even matrices and radii admit finite Taylor expansions around their invertible bodies.

Consequently at each nonempty multi-index \(I\),
\[
 \begin{array}{ll}
 |I|\ {\rm odd}:&
    \mathcal D_{B_0}\Psi_I=F_I,\quad
    v_I-X_0\gamma\psi_I=h_I,\\[2mm]
 |I|\ {\rm even}:&
    \mathcal L_{B_0} B_I=S_I,\quad
    \mathcal C'_{B_0}B_I=j_I .
 \end{array}
 \tag{16}
\]
Here \(\mathcal L_{B_0}\) is the **full** bosonic body-linearized equation, including gravity and all graph/sigma/PQ couplings, and \(\mathcal C'_{B_0}\) is its linearized essential/natural domain operator. All right sides involve only proper lower Grassmann degrees, with the usual ordered-product signs.

For example the exact coefficient of \(v-X(B)\gamma\psi=0\) is
\[
 h_I=\sum_{\substack{J\sqcup K=I\\
                    |J|\ge2\ {\rm even},\ |K|\ {\rm odd}}}
       \epsilon(J,K)\,X_J\,\gamma\psi_K .
 \tag{17}
\]
Every \(X_J\) is known before degree \(I\). At degree three the source contains the variation of the Dirac operator and source map in \(B_{ij}\), acting on \(\Psi_k\); it does not contain an unknown degree-three scalar or an unknown derivative of a future boson.

The same statement holds for \(K(B)\), its kinetic connection, spin/density identifications and normal coefficients. A time derivative of \(B_{ij}\) multiplying \(\Psi_k\) is known smooth forcing. In Einstein variables, the earlier coupled trace
\[
 \xi_\mu=X_0\gamma Z_\mu+
       \tfrac12K_{E,0}^{-1}(D_\mu K_{E,0})\zeta
                           +(D_\mu X_0)\gamma\chi
 \tag{18}
\]
is a prescribed-coefficient domain at each odd step. Its higher-degree corrections are included in (17) and the forcing. The generic coupled-domain issue from a simultaneous commuting-field iteration does not recur as an unknown top-degree coefficient here.

Fermion derivative stress is likewise a known source at an even degree: every product has two positive odd degrees, each strictly below that even degree. Higher odd interactions, if declared as part of an action, have the same triangular property. They may not be silently added to the present selected action.

Thus the odd problem in (16) is fully covered by sections 2–5. It is unnecessary to prove a nonlinear c-number spinor theorem merely to evolve this finite odd category.

## 7. The even domain data: explicit smooth lifts and their limit

Triangularity does not permit one to ignore the second line of (16). The natural boundary rows can be lifted smoothly when their normal principal coefficients have the actual fixed rank.

For a scalar Robin row
\[
 \epsilon\rho_0 D_rq+S_0q+C_0z_{\rm boundary}=j
\]
choose a disjoint collar function with \(q(v)=0\),
\(\epsilon\rho_0D_rq(v)=j\), and all other lifted variables zero. Positivity of \(\rho_0\) supplies the prescribed first normal jet. Essential values are lifted by their zero jet. Such lifts are smooth in the base and body parameters.

For the actual PQ row \(\epsilon\ell^{-1}D_rQ=\bar J\), with \(D=\partial-iB\), its variation is
\[
 \epsilon\ell_0^{-1}D_r q
  -i\epsilon\ell_0^{-1}\beta_r Q_0
  -(\delta\ell/\ell_0)\bar J=j_Q .
 \tag{19}
\]
The terms involving the unknown radius/gauge perturbations belong to the coupled homogeneous tangent operator, not the prescribed forcing. To lift only \(j_Q\), set those other lifted fields and \(q(v)\) to zero and assign the displayed first derivative.

For the gauge/sigma covariant conormal
\(\epsilon\rho_0 P_{\mathfrak k}F_{r\mu}
     +\operatorname{Ad}_{U_0}\mathcal B\eta_\mu=0\),
linearization gives
\[
 \epsilon\rho_0P_{\mathfrak k}(D_ra_\mu-D_\mu a_r)
  +\epsilon(\delta\rho)P_{\mathfrak k}F^0_{r\mu}
  +\delta(\operatorname{Ad}_U\mathcal B\eta_\mu)=j_\mu .
 \tag{20}
\]
This includes the temporal charge row. Choose lifted \(a_\mu(v)=a_r(v)=0\),
sigma/radius lift zero, and
\(\epsilon\rho_0P_{\mathfrak k}D_ra_\mu(v)=j_\mu\).
The remaining value/normal-derivative jets can satisfy complementary geometric essential/gauge rows where those rows have the specified rank. A nonzero essential normal-value lift adds the known \(D_\mu a_r(v)\) to the assigned derivative. The finite sigma equation remains part of the augmented forcing; it is never deleted.

Equations (19)–(20) prove local smooth right inverses for the indicated trace rows. They do **not** prove maximality or hyperbolicity of an arbitrarily chosen full gauge-fixed tangent domain. In particular a unitary-gauge longitudinal degeneracy is not repaired by writing a Robin lift. The actual common gauge, its complementary boundary rows, Ward subsidiary and high-order estimate must be established together.

After any verified lift \(L_j(t)\), a second-order tangent equation acquires the smooth interior forcing \(-\mathcal L_{\max}L_j\), including two time derivatives of the lift. The same procedure handles prescribed affine finite sigma coordinates. No arbitrary-order loss-free estimate follows solely from this construction.

## 8. The precise bosonic hypothesis and the conditional completion theorem

Use the following explicitly bosonic input on the given body.

**BT (forced tangent wellposedness).** In a specified common gravitational/gauge choice, the full body-linearized bosonic equation and its linearized physical boundary rows have unique smooth solutions on the body slab for smooth forcing and initial data satisfying the complete linearized initial constraints and corner hierarchy. Sources satisfy the full weak linearized Ward identities, including all bulk, endpoint and sigma pairings. The solver is continuous in the smooth compatible topology; where support is claimed it is base-causal. The homogeneous subsidiary equations preserve the imposed constraints.

A smooth source-dependent bosonic local solution map supplies BT by differentiating **provided** its allowed source/data family realizes the forcing tangent in question and the differentiation includes moving domains. Conversely, homogeneous body existence/uniqueness or an a priori estimate alone does not establish BT. This distinction is the remaining proof obligation identified in the current boundary audit. No additional fermion body or commuting-spinor theorem is hidden in BT.

**Finite-odd completion theorem.** Assume a smooth positive body \(B_0\), BT, and a complete finite collection of initial Grassmann coefficients satisfying the full formal superconstraints and all equation-generated corner conditions through the required smooth orders. Then the selected classical equations have a unique smooth \(\Lambda_N\)-valued solution with that body on each compact subslab where these body hypotheses hold. Uniqueness is in the stated gauge and transported carrier class. Physical gauge equivalence follows only with its established gauge reconstruction.

**Proof.** Solve degree one using sections 2–5. At even degree \(k\), all fermion bilinears, lower bosonic nonlinear terms and affine boundary defects are already smooth. Apply BT to the even equation in (16). At odd degree \(k\), (17) and every operator correction use already solved even/odd coefficients; apply the proved forced fermion theorem. Induct to \(N\). Finite Taylor expansion of the exact action equations shows that no uncomputed remainder remains. Reality is preserved coefficientwise by uniqueness. Initial compatibility is imposed at each step, not inferred from the value trace alone.

The full expanded Noether identity gives the forcing compatibility at each step once lower equations hold. On a **nonstationary** body, the known fermion stress source is generally not separately divergence-free: its divergence is linked to the scalar, gauge and sigma forces contracted with their body gradients. Therefore BT must be the coupled gravity–matter tangent system. The special stationary decoupling of the previous note cannot be transported to an arbitrary body.

The theorem uses the covariant graded action or its correctly reduced fermionic second-class system, with physical endpoint pairing. It does not require a strong symplectic inverse on every Sobolev dual or an endpoint delta-product prescription. Local Lorentz, Einstein and Gauss constraints and their boundary counterparts are part of the complete initial/BT conditions, not consequences of formal degree counting.

For fixed \(N\), all positive-degree equations are linear with coefficients determined by the smooth body and smooth lower sources. Large nilpotent coefficients do not change body positivity, and no separate nonlinear spinor lifespan is imposed. Constants may grow with order and \(N\). There is no uniform-\(N\) limit, low-regularity threshold, quantum-state interpretation or quantum master equation here.

Smooth dependence follows degreewise from (15) and BT. If BT and the fermion solver are base-causal, the nilpotent response has body-causal support for the supplied admissible initial/source support, since finite products and derivatives do not enlarge it.

## 9. Nonemptiness and explicit negative controls

The prior same-positive-KK-mass two-mode construction remains an unconditional example **within its stationary selected-body category**; [FOUNDATION_COUPLED_CONSTRAINTS, sections 6–7](FOUNDATION_COUPLED_CONSTRAINTS_2026-09-08.md) constructs its compatible corners via a strictly spacelike resolvent. It embeds into any larger finite Grassmann algebra by setting unused generators to zero. It is not evidence that BT holds on every evolving body. The separate [analytic completion](FOUNDATION_NONLINEAR_ANALYTIC_2026-09-08.md) uses holomorphic extension across the marked endpoints and the full analytic corner tower. That convergent analytic result does not establish BT for arbitrary smooth forcing/data.

Four distinctions prevent an overclaim.

1. Replacing the odd field by a commuting amplitude with nonzero body destroys triangularity: variation of its stress contains unknown first spinor derivatives at the same order as the even perturbation. The present proof then does not apply.
2. Setting the affine trace defect to zero at higher degree generally violates (17). Moving source-map and kinetic-metric derivatives must remain in the known source.
3. Requiring the forcing itself to lie in every frozen Hamiltonian power domain is unnecessarily restrictive; (8), (10)–(13) use its smooth derivatives and the actual forced corner hierarchy instead.
4. A smooth conormal lift does not prove the full gauge-fixed boundary operator has a wellposed tangent evolution. That is exactly the unclosed bosonic input BT.

The current advance is therefore an actual smooth forced fermion theorem and an exact reduction of the full finite-odd completion to the bosonic forced tangent problem. It removes the generic commuting-spinor iteration as a necessary task for the selected classical odd category, while preserving the remaining common bosonic and constraint obligations.

## 10. Verification

The direct identities checked for this note are the variable-resolvent derivative and forcing reduction in (8), ordered exterior-algebra triangularity, inversion about a positive even body, and the source-map residual (17). These are algebraic negative/positive controls, not continuum numerical certifications. The continuum result rests on the explicit common-domain, forced-jet and induction arguments above. No old proof is upgraded by a sampled check. The inline exact-rational verification finished with **74 positive checks passed, two expected negative controls detected, and zero failures**. It used the ordered exterior algebra on six generators to check all odd/even top-degree coefficients, a nonzero degree-three trace defect, inversion about a positive body, and a noncommuting nilpotent two-by-two operator inverse. Three exact rational body matrices checked the variable-resolvent derivative and forcing reduction. The negative controls detected dropping the source-map defect and truncating the nilpotent inverse after its linear term. Only this note was written; the finite checks did not discretize a PDE.




