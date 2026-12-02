# Coupled spinor–gravity equations, boundary jets and stationary forced response

8 September 2026. This note uses the selected R-independent action, signature \((-+++)\), fixed \(L_0,s>0\), and the complete physical graph carriers. It changes no action input, Card, earlier proof, canonical status or manuscript. It does not claim the generic commuting-spinor nonlinear initial-boundary problem is solved.

The action and prescribed-background results are [FOUNDATION_ACTION_GRAVITY](FOUNDATION_ACTION_GRAVITY_2026-09-07.md), [FOUNDATION_ACTION_GRAPH](FOUNDATION_ACTION_GRAPH_2026-09-07.md), [FOUNDATION_EVOLUTION_FERMION](FOUNDATION_EVOLUTION_FERMION_2026-09-07.md), and [FOUNDATION_EVOLUTION_GRAVITY](FOUNDATION_EVOLUTION_GRAVITY_2026-09-07.md).

**Results.** The selected \(F=M^2b\) equations cancel the uncontracted radion Hessian from the Ricci tensor of the five-dimensional *matter metric*. An exact four-dimensional Einstein normalization also gives bulk and boundary Dirac differential expressions whose covariant first jets contain no radion Hessian. Their trace domains remain coupled to scalar gradients; the generic tame boundary estimate is a separate obligation. At the exact stationary body, a smooth forced fermion problem with affine trace data is solved explicitly on the actual augmented domain. Together with the forced even blocks, this supplies the response used in a constrained finite-Grassmann hierarchy and in the two-generator family constructed in the main coupled note.

## 1. Equations and conventions

On edge \(e\), put
\[
 G_e=g_J+\lambda_e^2 b^2\,dr^2,\qquad
 \lambda_l=L_0,\quad \lambda_s=sL_0/4,\qquad \partial_r b=\partial_r g_J=0.
 \tag{1}
\]
The Jordan gravitational Lagrangian is \(M^2bR_J/2\), with \(Z_{bb}=0\). Define \(T_{\mu\nu}\) to be the **total** Jordan matter stress: it includes the declared potential \(-g_{J\mu\nu}V_J\), coefficient kinetic terms, all graph bulk integrals and physical boundary/source terms, each once. Set
\[
 J_b=\frac{1}{\sqrt{-g_J}}\frac{\delta S_{\rm graph}}{\delta b},
 \qquad
 M^2bG^J_{\mu\nu}
   =T_{\mu\nu}+M^2(\nabla_\mu\nabla_\nu b-g_{J\mu\nu}\Box_Jb),
 \qquad
 \frac{M^2}{2}R_J-V_{J,b}+J_b=0.
 \tag{2}
\]
The definition of \(J_b\) holds other fundamental fields fixed. A term allocated to \(V_J\) is not also included in \(J_b\). These conventions are those of the selected reduced action, not five-dimensional Einstein equations.

Use \(\{\Gamma^A,\Gamma^B\}=-2G^{AB}\) and \(\mathcal D=i\Gamma^A\nabla_A\). The spin curvature convention is fixed by
\[
 \Gamma^B[\nabla^S_B,\nabla^S_A]
       =\frac12\operatorname{Ric}_{AB}\Gamma^B.
 \tag{3}
\]
It corresponds to positive Ricci curvature on the unit sphere. Twisting curvature is written separately as \(\mathcal F_{BA}\). This choice makes all signs in the prolongation below explicit.

## 2. Exact Ricci cancellation in the bulk

Taking the trace and trace reversal of (2) gives
\[
 \begin{split}
 3M^2\Box_Jb&=T+2b(V_{J,b}-J_b),\\
 \operatorname{Ric}^J_{\mu\nu}
  &=\frac{T_{\mu\nu}-\frac12g_{J\mu\nu}T}{M^2b}
    +b^{-1}\nabla_\mu\nabla_\nu b
    +\frac{g_{J\mu\nu}}{2b}\Box_Jb .
 \end{split}
 \tag{4}
\]
The warped-product connection of (1) can be computed directly:
\(\Gamma^r_{\mu r}=\partial_\mu\log b\) and
\(\Gamma^\mu_{rr}=-\lambda_e^2b\,\nabla^\mu b\), with no other mixed contribution. Consequently
\[
 \begin{split}
 \operatorname{Ric}^{G_e}_{\mu\nu}
   &=\operatorname{Ric}^J_{\mu\nu}-b^{-1}\nabla_\mu\nabla_\nu b\\
   &=\frac{T_{\mu\nu}-\frac12g_{J\mu\nu}T}{M^2b}
           +\frac{g_{J\mu\nu}}{2b}\Box_Jb,\\
 \operatorname{Ric}^{G_e}_{rr}
   &=-\lambda_e^2b\,\Box_Jb,\qquad
 \operatorname{Ric}^{G_e}_{\mu r}=0 .
 \end{split}
 \tag{5}
\]
Substituting the first line of (4) removes the remaining second derivative. The cancellation uses exactly \(F=M^2b\) and \(Z_{bb}=0\); an arbitrary scalar–tensor action need not have it.

Equation (5) computes the Ricci tensor of the metric used by graph matter. It does **not** impose the missing five-dimensional Einstein equations, imply a consistent five-dimensional truncation, or make the graph gauge/scalar stress isotropic in the fifth direction.

Let \(\mathcal M\) be a Lorentz-scalar mass endomorphism, commuting with Clifford multiplication, and let
\((\mathcal D-\mathcal M)\psi=0\). For the covector-spinor
\(Z_A=\nabla_A\psi\), including the connection on its covector index,
\[
 (\mathcal D-\mathcal M)Z_A
  =(\nabla_A\mathcal M)\psi
     +\frac i2\operatorname{Ric}^{G_e}_{AB}\Gamma^B\psi
     +i\Gamma^B\mathcal F_{BA}\psi.
 \tag{6}
\]
Indeed, commute \(\nabla_A\) through \(i\Gamma^B\nabla_B\) and use (3). The Clifford contraction removes Weyl curvature at this first-jet step. A spacetime-dependent mass contributes \(\nabla_A\mathcal M\); it cannot silently be treated as constant.

With (4)–(5), the curvature term is algebraic in first-order gravitational/scalar variables and in matter fields and first matter derivatives. In particular the fermion stress is algebraic in \(\psi,Z\). Thus there is a **formal bulk first-order closure**: adjoining spinor jets does not force independent second derivatives of \(g_J\) or \(b\) into their source.

A positive Dirac symmetrizer can be used for each jet component on a spacelike slice; a positive auxiliary norm on the finite covector index is permissible and does not replace the Lorentzian spacetime metric. This is a principal-structure statement. It does not prove the full boundary energy estimate, the prolongation subsidiary system, or nonlinear iteration.

The derivative-stress mechanism and the contraction of commuted Dirac curvature to Ricci are also discussed in Friedrich and Rendall, section 4.4 of [The Cauchy Problem for the Einstein Equations](https://arxiv.org/pdf/gr-qc/0002074). That discussion and boundary-free Einstein–Dirac results are not substitutes for the graph domain analysis here.

## 3. The boundary Hessian issue is real in Jordan variables

The endpoint spacetime has induced metric \(g_J\). Since \(\partial_rg_J=0\), it is totally geodesic inside (1). Its intrinsic Weyl/Dirac commutator therefore contains \(\operatorname{Ric}^J\), not the bulk combination in (5). A direct Jordan commutation retains
\[
 \frac{i}{2b}(\nabla_\mu\nabla_\nu b)\,s_J^\nu x.
 \tag{7}
\]
No extrinsic-curvature cancellation has been established, and the totally geodesic condition supplies none.

There is a related coefficient issue. In a parallel source chart, write the actual symmetrized source equation as
\[
 \mathscr L(x,y)
   :=y+Bx-iKs^\nu D_\nu x-\frac i2(D_\nu K)s^\nu x=0 .
\]
For \(x_\mu=D_\mu x,\ y_\mu=D_\mu y\), with all tensor-index connections retained,
\[
 \begin{split}
 \mathscr L(x_\mu,y_\mu)
  ={}&-(D_\mu B)x+i(D_\mu K)s^\nu D_\nu x
      +iKs^\nu[D_\mu,D_\nu]x\\
     &+\frac i2(D_\mu D_\nu K)s^\nu x .
 \end{split}
 \tag{8}
\]
The last term contains coefficient Hessians. Differentiating a moving source map adds \(D_\mu X,D_\mu Y\) terms as well. Assigning every ordinary derivative the original homogeneous domain would discard these terms and is incorrect.

## 4. An exact Einstein normalization and the remaining jet domain

There is a useful exact reformulation, rather than an assumed cancellation of (7). Set
\[
 g_E=b\,g_J,\qquad \Psi_J=b^{1/4}\chi .
 \tag{9}
\]
The spin-bundle identification is the **four-dimensional** conformal one on each slice, extended along the graph. The power in (9) is chosen for the bulk graph action; it is not the five-dimensional conformal spinor weight.

The contracted bulk expression before the change is
\[
 \Gamma_J^\mu(\nabla^J_\mu+\tfrac12\partial_\mu\log b)
      +(\lambda_e b)^{-1}\Gamma^rD_r .
\]
The four-dimensional identity
\(\slashed D_J=b^{5/4}\slashed D_Eb^{-3/4}\) gives, upon acting on \(b^{1/4}\chi\), a derivative term
\(-\frac12\Gamma_E^\mu\partial_\mu\log b\). It cancels the displayed half-volume term. The exact bulk equation becomes
\[
 \left[
  i\Gamma_E^\mu\nabla^E_\mu
  +i\lambda_e^{-1}b^{-3/2}\Gamma^rD_r
  -b^{-1/2}\mathcal M_e
 \right]\chi=0 .
 \tag{10}
\]
Its base kinetic measure is \(\lambda_e\sqrt{-g_E}\), independent of \(b\).

Let \(\zeta=X\gamma\chi\) be the selected trace and \(Y\gamma\chi\) the complement in a fixed parallel source chart. Pulling back the **same** boundary action, including its polarization/Green term, yields
\[
 K_{\rm eff}=b^{-1}K,\qquad
 B_{\rm eff}=b^{-3/2}B,\qquad
 y_{\rm eff}=b^{-3/2}Y\gamma\chi,
 \tag{11}
\]
and
\[
 iK_{\rm eff}s_E^\mu D_\mu\zeta+
      \frac i2(D_\mu K_{\rm eff})s_E^\mu\zeta
       =y_{\rm eff}+B_{\rm eff}\zeta .
 \tag{12}
\]
These factors follow from \(\sqrt{-g_J}=b^{-2}\sqrt{-g_E}\),
\(\Gamma_J^\mu=b^{1/2}\Gamma_E^\mu\), and the two spinor factors \(b^{1/4}\).
The bulk normal flux has coefficient
\(\lambda_e(\lambda_e^{-1}b^{-3/2})=b^{-3/2}\), precisely the factor in \(y_{\rm eff}\). This is a check on the action and domain, not only on the differential equation. The alternative intrinsic boundary variable \(x_E=b^{-3/4}x_J=b^{-1/2}\zeta\) keeps \(K\) unchanged, but moves the \(b^{-1/2}\) factor into its bulk trace relation.

Use only base jets \(Z_\mu=\nabla^E_\mu\chi\) in (10). Its normal coefficient is invertible on the positive patch, so \(D_r\chi\) is reconstructed algebraically from \(Z_\mu,\chi\). Commutation adds
\(\partial_\mu(b^{-3/2})D_r\chi\), the first mass derivative, gauge curvature and the Einstein Ricci contraction. In the Einstein frame, the scalar target metric is positive and the Einstein equation replaces this Ricci tensor by algebraic first-order matter variables. There is no radion Hessian in this bulk jet expression.

For the boundary, put
\[
 \begin{split}
 \Omega_\mu&=\tfrac12K_{\rm eff}^{-1}D_\mu K_{\rm eff}
  =-\tfrac12\partial_\mu\log b\,I+\tfrac12K^{-1}D_\mu K,\\
 \mathfrak D_\mu&=D_\mu+\Omega_\mu,\qquad
 \xi_\mu=\mathfrak D_\mu\zeta .
 \end{split}
 \tag{13}
\]
The connection is compatible with the positive \(K_{\rm eff}\) pairing. It need not be anti-Hermitian in an unweighted coordinate pairing. Equation (12) is
\(is_E^\mu\mathfrak D_\mu\zeta=K_{\rm eff}^{-1}(y_{\rm eff}+B_{\rm eff}\zeta)\).
Its covariant jet equation contains the curvature of \(\mathfrak D\), the Einstein Ricci contraction and the first covariant derivative of its right side. The radius part of \(\Omega\) is a scalar exact one-form, so it has zero curvature and no cross commutator. More generally the curvature of the pulled-back coefficient connection contains first coefficient gradients and gauge curvature, not symmetric scalar Hessians.

The price is an explicit **coupled affine jet trace**:
\[
 \boxed{\quad
 \xi_\mu=X\gamma Z_\mu+\Omega_\mu\zeta
                    +(D_\mu X)\gamma\chi .
 \quad}
 \tag{14}
\]
Here the last term vanishes only in a genuine parallel source chart; a moving projector must be transported by a smooth full-carrier collar map. The unknown scalar and sigma gradients occur in (14). Differentiating it in time brings their first-order evolution into the domain condition. A prescribed-coefficient common-domain theorem permits these as known smooth functions. A self-consistent nonlinear theorem must estimate them jointly with the scalar and spinor energy and prove preservation of (14). Treating \(\xi_\mu\) as an independent copy of the original domain is not valid.

Thus (9)–(14) remove the putative intrinsic boundary-Hessian obstruction at the differential-expression level, but do not conceal its coupled-domain content. No independent spinor or endpoint degree of freedom is added by introducing jets.

## 5. Local Lorentz gauge and subsidiary equations

Metric-dependent spinors require an identification of nearby spin bundles or a tetrad presentation with local Lorentz gauge. The conventions here use a smooth local spin-frame identification and a spacelike positive current pairing. The universal-spinor construction in Müller and Nowaczyk, [A universal spinor bundle and the Einstein–Dirac–Maxwell equation](https://arxiv.org/abs/1504.01034), supplies a boundary-free setting for this distinction; the actual endpoint reductions still have to be transported.

The jet constraint is \(Z_\mu-\nabla_\mu\chi=0\), together with (14), the normal reconstruction, gauge curvature/defining constraints and harmonic metric constraint. Curvature substitution through the **reduced** Einstein equation agrees with (6) only modulo the harmonic constraint and its derivatives. A complete prolonged formulation must show a homogeneous subsidiary system for these constraints and appropriate homogeneous boundary data. The action's local Lorentz identity also relates the antisymmetric tetrad equation to the spinor equations; it is not an additional propagating Lorentz gauge field.

For anticommuting spinors, the first-order kinetic form has second-class fermion constraints. One must either retain the graded covariant variational formulation or perform the compatible Dirac-bracket reduction including the endpoint pairing and field-dependent kinetic connection. Canonical scalar momenta contain the corresponding connection current; declaring shifted kinetic momenta mutually canonical would lose its curvature. These are already explicit in the action/symplectic notes.

For commuting classical spinors, a positive current norm is a PDE energy, not a claim that the ordinary Dirac Hamiltonian spectrum is bounded below. For true odd fields, positivity applies to the ordinary coefficient equations in a finite Grassmann expansion. Nilpotent stress is not a positive real energy density or a quantum expectation value.

## 6. A smooth forced fermion theorem at the stationary body

Fix the exact selected stationary body on \(\mathbb R\times\mathbb T^3\): \(b=1\), \(c=c_*\), the chosen generic Wilson/sigma configuration, the positive sourced real messenger profile, zero odd field and zero matched total cosmological stress. Retain all actual graph and endpoint components, including the completed neutral Real condition.

Let \(\mathcal H\) be its positive augmented Hilbert space, \(H_0\) its self-adjoint Hamiltonian, and
\[
 \mathcal Y_0=
 \{(\psi,v):\psi\in H^1_xL^2_r\cap L^2_xH^1_r,\ 
                 v\in H^1_x,\ v=X_0\gamma\psi\},
 \qquad A_0=-iH_0 .
 \tag{15}
\]
The previously proved stationary estimate controls both normal bulk derivatives and tangential endpoint derivatives. Denote by \(A_{\max}\) the same differential expression on the ambient product regularity space, with the trace relation omitted.

**Forced theorem.** Given smooth equation forcing \(F(t)\) and smooth affine trace data
\[
 v-X_0\gamma\psi=h(t,x),
 \tag{16}
\]
there is a unique smooth solution on every finite stationary time slab provided its initial data satisfy the equation-generated corner compatibility tower. For finite regularity, require the corresponding finite tower and the indicated forcing derivatives. Smooth means all bulk and endpoint derivatives, not membership of the forcing in every power domain of \(H_0\).

An explicit lift is
\[
 \ell_h=(0,h),\qquad z=u-\ell_h,\qquad
 \dot z=A_0z+\widetilde F,\qquad
 \widetilde F=F+A_{\max}\ell_h-\dot\ell_h .
 \tag{17}
\]
The lift is in the ambient maximal differential domain and generally **not** in \(\mathcal Y_0\); this is intentional. The endpoint differential expression acts on its smooth \(h\), and its trace defect is exactly \(h\). A collar lift with zero endpoint coordinate and selected bulk trace \(-h\) is equivalent.

The solution is
\[
 z(t)=e^{(t-t_0)A_0}z(t_0)
        +\int_{t_0}^{t}e^{(t-\tau)A_0}\widetilde F(\tau)\,d\tau .
 \tag{18}
\]
For example, in the convention
\(iK_0\dot v=B_0v+y-K_0\chi_vD_\Sigma v+\eta\),
the endpoint evolution forcing is \(-iK_0^{-1}\eta\). This fixes its sign and physical normalization.

Here is the domain regularity argument. For a \(C^1(\mathcal H)\) forcing and initial data in \(\mathcal Y_0\), integration by parts using \((\lambda-A_0)^{-1}\) gives a solution in \(C(\mathcal Y_0)\cap C^1(\mathcal H)\). This is also the constant-generator case of the inhomogeneous common-domain result in [Kato, Linear evolution equations of “hyperbolic” type](https://ilorentz.org/beenakker/MO/Kato_1970.pdf), section 7. Inductively define the formal initial jets
\[
 z^{[j+1]}_0=A_0z^{[j]}_0+\partial_t^j\widetilde F(t_0).
 \tag{19}
\]
Require each needed \(z^{[j]}_0\) to lie in \(\mathcal Y_0\). Solve the differentiated forced equation and identify it with the actual derivative by uniqueness. This proves all time jets in \(C(\mathcal Y_0)\), without requiring \(\widetilde F\in\mathcal Y_0\). On the stationary product, tangential derivatives commute the coefficients and trace domain, so the same argument applies to mixed time/base jets. The bulk equation solves the normal derivative from these jets and the bulk forcing; repeated differentiation recovers higher normal derivatives. The trace estimate then controls all endpoint complements. This proves the stated smooth theorem.

The lift costs derivatives of \(h\). This is not a derivative-free estimate on arbitrary Sobolev dual data. Neutral reality is preserved when the forcing, initial data and lift obey the same completed Real relation. A projection onto Real-compatible lift data is allowed because those relations commute with the stationary operator.

## 7. Linear harmonic gravity and the finite odd hierarchy

The stationary messenger has a nonconstant internal profile, so one cannot justify linear metric decoupling merely by saying all fields are constant. The correct argument is variational.

All **base** bosonic derivatives and curvatures vanish at the selected body. Its integrated four-dimensional stress is \(-g_{\mu\nu}V_{\rm total}\). The internal profile is critical for its bulk action **and natural source boundary condition**; the finite matching makes the total potential and its \(b,c,w\) first variations vanish. Therefore
\[
 V_{\rm total}(Z_0)=0,\qquad
 \delta V_{\rm total}(Z_0)=0,\qquad
 \delta T^{\rm bos}_{\mu\nu}(Z_0)=0 .
 \tag{20}
\]
The last equality includes the messenger gradient, source and counterterm contributions together. There is no linear stress from base kinetic terms, which are quadratic about zero base gradient. Conversely a base metric perturbation does not source a stationary base-independent profile at this order. In Einstein variables the linear metric block decouples from the even matter blocks.

For the trace-reversed perturbation \(\bar h\), the degree-two equation is consequently
\[
 \Box_\eta\bar h_{\mu\nu}=-\frac{2}{M^2}T^{(2)}_{\mu\nu},
 \qquad C_\nu=\partial^\mu\bar h_{\mu\nu}.
 \tag{21}
\]
The full diffeomorphism Noether identity, evaluated on the degree-one Dirac solution and its natural endpoint equation, gives
\(\partial^\mu T^{(2)}_{\mu\nu}=0\). Normal exchange and endpoint stress are included; retaining only bulk Dirac stress would not justify this identity. Hence \(\Box_\eta C_\nu=0\). Initial harmonic data and the gravitational constraints make both subsidiary Cauchy data zero. Gauge constraints require the analogous full Ward identity, including sigma/coefficient torque and boundary current exchange.

Let \(\Lambda_N\) be a finite real Grassmann algebra with the chosen adjoint and physical Real conditions. The odd body vanishes. Expanding the *full* selected equations about \(Z_0\), every positive homogeneous Grassmann degree has the same stationary linear operator; all nonlinear coefficients at that degree are smooth sources made from lower degrees. Variation of a source map produces precisely affine data of type (16). Thus (17)–(19) supply the missing odd forced response, and the independently constructed forced even blocks supply the even response.

This is a **conditional general hierarchy theorem**: at each required degree impose the complete initial Einstein, Gauss, local-Lorentz/fermion and trace/corner constraints, and use the corresponding forced even-domain solver. Under these premises induction terminates after degree \(N\). It is not a proof that arbitrary odd initial data admit solutions to the compact-base superconstraints.

The explicit construction in sections 6–7 of [FOUNDATION_COUPLED_CONSTRAINTS](FOUNDATION_COUPLED_CONSTRAINTS_2026-09-08.md) removes the range and corner qualifications for one nonempty family. Choose a complete charged quark Dirac sector with no Majorana bilinear, a strictly positive actual KK mass \(\mu\), and two positive-energy states of that **same** mass at distinct admissible base momenta \(k\ne l\). Their adjoints are the actual charged conjugates. All quadratic sources then have only difference frequencies
\[
 (\Omega,\xi)=(\sqrt{\mu^2+|l|^2}-\sqrt{\mu^2+|k|^2},\,l-k)
 \quad\hbox{and}\quad(-\Omega,-\xi).
\]
There are no same-generator terms and no independent charged Majorana source. The massive dispersion has gradient norm strictly below one, so
\(\delta=|\xi|^2-\Omega^2>0\). This is stronger than mere nonzero spatial momentum.

Each stationary physical even block has a nonnegative internal operator. Its forced mode is therefore obtained from
\((A_{\rm int}+\delta)^{-1}\), with norm at most \(\delta^{-1}\), including the actual Robin/augmented trace lifts and the coupled radion–messenger form. Gravity is explicit:
\(\bar h_{\mu\nu,\xi}=2T_{\mu\nu,\xi}/(M^2\delta)\).
The full Ward identity makes the gauge and harmonic subsidiary modes vanish, since their operators have the same positive spacelike shift. These smooth particular solutions provide the initial data and every corner jet by restriction; an arbitrary prior corner assignment is unnecessary.

Writing the resulting real even response as \(Z_2\), one has
\[
 \Psi=\theta_1u_k(r)e^{ik\cdot x-iE_kt}
       +\theta_2u_l(r)e^{il\cdot x-iE_lt},
 \qquad Z=Z_0+i\theta_1\theta_2 Z_2 .
 \tag{22}
\]
Since \((\theta_1\theta_2)^2=0\) and
\(\theta_1\theta_2\Psi=0\), this solves the full selected classical action and natural boundary equations exactly. The overlap formula in the constraint note gives a nonzero local electromagnetic density for suitable aligned states, so the solution has nonzero local response. All omitted higher interaction contributions vanish by Grassmann degree, not by deleting their couplings. This is an actual stationary-body Grassmann family, not a generic commuting-spinor solution or a nonstationary ordinary-body theorem. The broader finite hierarchy above retains its stated initial range and corner conditions.
## 8. What is and is not needed for a classical bracket

A bounded symplectic inverse on every Sobolev dual is stronger than what regular classical observables require. On admissible smooth compactly supported bulk-plus-endpoint forcing, the stationary forced response supplies causal Green operators. Around a finite-Grassmann solution, write the gauge-fixed linearized **equation and boundary-data operator** as \(P=P_0+\mathcal N\), where \(\mathcal N\) raises Grassmann degree. After incorporating affine trace lifts, its retarded inverse is the finite series
\[
 G^R=G_0^R\sum_{j=0}^{N}(-\mathcal N G_0^R)^j ,
 \tag{23}
\]
and similarly for the advanced inverse. The products act on the combined equation/boundary forcing space; dropping perturbed trace conditions would invalidate (23).

This yields a candidate classical Peierls construction on regular smeared observables when the gauge-fixed forced blocks and the boundary Ward/ghost intertwinings are established. Gauge independence requires those intertwinings and Ward-compatible observable gradients; it does not follow from self-adjointness alone. Nothing here supplies arbitrary endpoint delta-function products, a strong inverse on all trace duals, a full microcausal quantum algebra, a determinant phase, or a quantum master equation.

## 9. Checks and precise remaining task

The algebraic checks for this note are: the signed Clifford contraction in five dimensions; the rational trace-reversal/cancellation coefficients in (4)–(5); all conformal density exponents and the normal-flux equality in (9)–(12); and the cancellation of the scalar radius part of the boundary connection curvature. These check identities, not nonlinear existence. The inline Python check completed with **50 passed, 0 failed**: 25 Clifford anticommutators, 15 signed Ricci contractions (five components at each of three exact dyadic curvatures), six exact rational conformal exponents, three trace/cancellation coefficients, and one noncommuting positive-matrix radius-connection check. The Clifford arithmetic used Gaussian-dyadic matrices, so the zero comparisons were exact; no tolerance was used. No additional checker file or previous artifact was written.

The sharp remaining generic issue is a joint tame energy and difference estimate for the prolonged bulk–boundary system with (14), together with harmonic/Lorentz/gauge/prolongation subsidiaries and compatible nonlinear iteration. The prescribed smooth theorem does not itself bound its constants by the sought nonlinear energy. The stationary forced theorem does remove this issue from each fixed linear step of the constrained finite-Grassmann construction. It does not remove it for an arbitrary commuting-spinor or ordinary nonstationary bosonic body.



