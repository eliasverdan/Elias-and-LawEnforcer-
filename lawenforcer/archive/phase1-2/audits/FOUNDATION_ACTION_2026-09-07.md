# Foundation step 3: one selected Lorentzian action, boundary variation and gravity

7 September 2026. Continuation of [the propagation construction](FOUNDATION_PROPAGATION_2026-09-07.md), following [the registered scope](FOUNDATION_ACTION_2026-09-07_REGISTRATION.md). These notes postdate the current monolith build. This is a reduced classical graph EFT with explicit physical selections. It is not a derivation of a unique action from metric geometry, Gate 762, an unrestricted five-dimensional gravitational reduction, or a quantum completion.

**Result.** The R-independent branch now has a definite leading Lorentzian action family, a common dimensional convention, action-derived boundary equations, an explicit scalar–gravity Legendre inverse and constraints, and a wider prescribed-background fermion propagation theorem. The chosen radion/coefficient kinetic target and its curvature contributions can be computed exactly. A sourced PQ radius instability is exposed and repaired in the displayed tree potential; finite reference matching gives a stationary reduced classical configuration with positive scalar static blocks under the conditions below. This reference is selected and tuned, not the observed vacuum.

The supporting derivations are [graph action and domains](FOUNDATION_ACTION_GRAPH_2026-09-07.md), [scalar–gravity and ADM](FOUNDATION_ACTION_GRAVITY_2026-09-07.md), and [PQ, radius and Wilson variation](FOUNDATION_ACTION_VARIATION_2026-09-07.md). They retain the limitations of the fully moving interacting boundary and fermionic constraint problems.

## 1. Freeze the physical model and units

Use the previous carrier-compatible groupoid C_0: the dynamical spin metric g on a globally hyperbolic X, actual short/long graph bundles and gauge arrows, junction sigma, the 312 coefficient coordinates c, one positive radius b, the selected relative PQ connection B and messenger Q, and the existing odd fermions. No R, Bott module, independent elementary Higgs, additional family gauge field or duplicate boundary species is included.

Use g of signature (−,+,+,+). Put both marked edges on unit coordinate intervals r in [0,1], with

\[
 \ell_s=\frac{sL_0b}{4},\quad \ell_l=L_0b,\quad
 G_e=g+\ell_e^2dr^2,\qquad 0<s\leq1,\quad b>0.             \tag{1}
\]

This is a definition of the matter kinetic coefficients of a four-dimensional graph-valued theory. Only g and b are gravitational variables; there is no independently varied five-dimensional metric on each edge.

At the reference b=1 select the literal Card normalization alpha=1. Hold the physical five-dimensional masses and gauge couplings fixed when b varies. More precisely, use 1/g_5,e²=rho_e,Card/L0, the actual fixed dimensionless normal matrix B_g to give the physical sigma metric h_Sigma=B_g/L0², boundary kinetic lengths K_phys=L0 exp H(c), and dimensionless supported bridge matrices B_F(c). The bulk masses are their reference dimensionless values divided by L0. PQ m, g_5P and endpoint sources are fixed dimensional parameters too. The full actual coefficient maps and their 23 matrix supports remain those of [the field inventory](FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md).

This prescription reproduces the reference graph normalization. Away from b=1 it is a newly specified family, not the old family with every dimensionless parameter fixed. For example the long-edge normalized boundary kinetic matrix is K_phys/ell_l=exp H/b; the short-edge version is 4 exp H/(sb). Radius derivatives must retain these factors after changing field normalization. In particular the earlier special K proportional to L and M proportional to L^-1 propagator cannot simply be reused for this action.

With hbar=c=1, the mass dimensions are:

| Quantity | Mass dimension |
|---|---:|
| x, L0, ell_e, K_phys, g_5² | −1 |
| r, b, c, B_F, s, kappa | 0 |
| A_mu, bulk masses, M, M_F, m_C, m_r, Lambda_B | 1 |
| A_r | 0 |
| Five-dimensional fermion; messenger Q | 2; 3/2 |
| Sigma metric h_Sigma; source J_v | 2; 5/2 |
| Four-dimensional potential or vacuum density | 4 |

The dimensionless r component is a connection one-form component, not an orthonormal fifth gauge component. These dimensions make the bulk, boundary and source actions below dimensionless. A source/field normalization change must transform all its terms together.

## 2. The leading action and its explicit potential

Let M=M4>0. The selected leading action is

\[
 S_2=\int_X\sqrt{-g}\left[
 \frac{M^2b}{2}R(g)-\frac{M_F^2}{2}\sum_{A=1}^{312}
                    \partial c^A\cdot\partial c^A-V_J(b,c,w)\right]
 +S_{\rm YM}+S_\Sigma+S_F+S_{\rm PQ}+S_{\rm mixed}+S_{\rm GHY}.
                                                               \tag{2}
\]

Here R(g) is scalar curvature. The compact reduction eliminated previously does not reappear. The graph terms are fully specified in the companions:

\[
 S_{\rm YM}=-\sum_e\frac1{4g_{5,e}^2}
           \int_{X\times[0,1]}\sqrt{-G_e}\,|F_e|_{G_e}^2,
 \qquad
 S_\Sigma=-\frac12\int_X\sqrt{-g}\,h_\Sigma(D\Sigma,D\Sigma),
                                                               \tag{3}
\]

with the invariant gauge and quotient metrics of the actual Card. S_F is the covariant symmetrized bulk Dirac action, its normal polarization term, and the symmetrized boundary kinetic/bridge action on the actual charged and completed neutral source maps. All matrices are dressed by the genuine moving sigma representations. Its explicit Clifford calibration and boundary variation are given in the graph note. Majorana fields use the Real/Pfaffian action or a redundant Nambu action with one half factor, once.

On the same long edge,

\[
 S_{\rm PQ}=\int\sqrt{-G_l}\left[-\frac1{4g_{5P}^2}|dB|^2
                 -|D_BQ|^2-m^2|Q|^2\right]
       +\sum_{v=0,L}\int_X\sqrt{-g}\,(J_vQ_v+\text{conjugate}),
 \qquad D_B=d-iB.                                            \tag{4}
\]

The relative endpoint trivializations, B_mu=0 there, and endpoint-identity gauge group are retained. S_mixed is the previously selected integral colour-character coupling with C3=c1(E_l)^2−3c2(E_l); its differential-character meaning and all local variation factors are specified in the PQ note. The bare strong-angle/phase normalization remains the previous matching datum; this action does not select it. S_GHY is the nonminimal spacetime boundary term for M²bR/2 with the chosen fixed boundary data.

Choose the potential functions, with no unspecified scalar function hidden in (2), as

\[
 V_J=b^2\left[\rho_\Lambda+\frac34M^2m_r^2(\log b)^2\right]
       +V_C(c)+\frac{\kappa}{L_0^4b^4}(w-w_*)^2
       +V_{\rm ct,Q}(b)+\Lambda_B^4\frac{(b-1)^4}{b^2},       \tag{5}
\]

where m_r²,kappa,Lambda_B>0 and −1<w_*<1. The invariant w is the actual transported Wilson contraction, not an additional field. For the finite deck/CP orbit of the supplied Card coefficient target, remove repeated points and write

\[
 V_C(c)=\frac{m_C^2M_F^2}{2D_*}\prod_g\|c-c_g\|^2,
 \qquad D_* =\prod_{g\ne *}\|c_*-c_g\|^2,\quad m_C,M_F>0.  \tag{6}
\]

The empty product is one. The orthonormal Frobenius coordinates and allowed intertwiners are fixed by the earlier construction. At every orbit target V_C and its gradient vanish and its Hessian is m_C² M_F² times the identity. The complete action need not have a deck/CP symmetry merely because this one term does: its PQ and remaining parameters must obey the corresponding transformations for such a symmetry to hold.

For a concrete reference branch take J0,JL real and positive, m,g_5P>0, and relative holonomy zero. Put x=mL0 b and define the explicit function

\[
 E_Q(b)=-\frac{(J_0^2+J_L^2)\coth x+2J_0J_L\operatorname{csch}x}{m},
 \qquad
 V_{\rm ct,Q}(b)=-E_Q(1)-E_Q'(1)(b-1)-\frac12E_Q''(1)(b-1)^2.
                                                               \tag{7}
\]

E_Q is the on-shell Gaussian messenger energy including the source self energies. The derivatives and source profile are evaluated explicitly in the PQ note. In the fundamental action only the three constants in V_ct,Q are inserted. The dynamical Q action (4) is still present; do not also add E_Q(b) to (2). E_Q enters only after minimizing that action in the static calculation below. Thus the reference matching is concrete and contains no double integration of Q.

Equations (1)–(7), the Card matrices/maps, and the listed positive parameters specify a classical action family. The target c_*, w_*, L0, M, M_F, m_C, m_r, kappa, Lambda_B, m, g_5P, J0,JL and rho_Lambda are inputs or matching data. They are not numbers derived from the metric. This is the explicit physical-selection route to an action.

The two-derivative reference sets extra scalar nonminimal terms, direct portals and independently added boundary gauge terms to zero. At a declared matching scale mu_* one may also specify c_C=c_R=c_E=0 for the finite curvature-squared coefficients. These are matching conditions; divergent terms and running are not zero. Higher-derivative terms are perturbative EFT corrections with an operator basis and matching still required at that order. An exact four-derivative graviton propagator is not part of the positivity claim. The full old graph determinant is not appended to (2) while its same fields are retained.

## 3. Equations and boundary currents follow from the action

The fixed geometric endpoint reductions impose the essential fourteen gauge trace restrictions. All other endpoint conditions arise by variation. In particular the first-order fermion normal Green form is −x†y+y†x. The explicit polarization term is

\[
 S_{\rm pol}=-\frac12\int_{\partial\Gamma\times X}
                       \sqrt{-g}\,(x^\dagger y+y^\dagger x).
                                                               \tag{8}
\]

Together with the symmetrized bulk action it leaves normal variation −delta x† y−y† delta x. Adding the boundary kinetic/bridge term gives, in the companion's covariant source notation,

\[
 y+B_Fx=iK s^\mu D_\mu x+\frac i2D_\mu(Ks^\mu)x.         \tag{9}
\]

The sign and factor in (9) reproduce the positive augmented endpoint current. It includes derivatives of K and the moving source frame. Squaring this equation or replacing derivatives by eigenvalues does not define the nonlinear off-shell configuration space. Positive boundary states remain traces of the same fermions.

Gauge variation gives the allowed conormal electric/magnetic flux equal to the actual boundary current. If j_boundary is defined as the derivative of the boundary action with respect to the endpoint A_mu, its sign is fixed by

\[
 P_{\rm allow}\left(g_{5,e}^{-2}n_MF_e^{M\mu}
                          -j_{e,\partial}^{\mu}\right)=0. \tag{10}
\]

The junction currents include sigma and fermions with their independent K_s and K_l parameters. Varying sigma also varies the dressed matrices and source projectors; its equation is the sigma tension equation with those fermion sources. Freezing the projectors during this variation loses a current required by gauge invariance. The reference diagonal SM stabilizer cannot replace the full junction gauge group.

Similarly, Q obeys its covariant bulk equation and sourced normal boundary equation; varying B and the colour connection retains the mixed topological current. Gauge-fixed Neumann/Robin conditions for the fifth component are properties of the chosen gauge-fixed Hessian, not extra restrictions on the physical relative gauge group. Varying the Wilson functional gives its distributed internal gauge current from the holonomy variation, not a separate elementary-Higgs equation. The PQ/Wilson note derives these variations explicitly.

With T_graph defined by metric variation of all terms outside the first integral in (2), the base metric equation has the form

\[
 M^2b\,G_{\mu\nu}(g)=T^c_{\mu\nu}-g_{\mu\nu}V_J+T^{\rm graph}_{\mu\nu}
                +M^2(\nabla_\mu\nabla_\nu b-g_{\mu\nu}\Box b).
                                                               \tag{11}
\]

The radius equation is M²R/2−partial_b V_J plus the full explicit radius variation of the graph action. The coefficient equations contain M_F² Box c^A−partial_A V_C and the derivatives of their boundary insertions. Implicit motion of a solved messenger profile must not be added twice: its static radius force is the explicit variation of its full action on that solution, by the envelope identity. Keeping only a relative or holonomy-dependent energy would miss the self-energy force in (7).

## 4. The coupled kinetic geometry and classical constraints

The selected Jordan scalar metric has Z_bb=0, Z_AB=M_F² delta_AB and F=M²b. The Einstein transformation g_E=bg gives

\[
 ds^2_E=\frac{3M^2}{2b^2}db^2+\frac{M_F^2}{b}\sum_A(dc^A)^2,
 \qquad U=V_J/b^2.                                         \tag{12}
\]

The radion is dynamical and positive through scalar–metric mixing. Set a=sqrt(3/2)M, r_c=a log b, z=sqrt b and x^A=M_F c^A/(sqrt6 M). Then

\[
 ds_E^2=dr_c^2+M_F^2e^{-r_c/a}\sum_A(dc^A)^2
       =6M^2\frac{dz^2+\sum_A(dx^A)^2}{z^2}.                \tag{13}
\]

Thus the unrestricted radion/coefficient chart is hyperbolic 313-space: sectional curvature k=−1/(6M²), Ricci tensor −52 G_E/M², scalar curvature −16276/M². This is derived from the chosen action and differs from the original metric-fibre curvature. The graph, sigma and PQ fields add further positive kinetic blocks; the entire infinite-dimensional target is not claimed to be this one hyperbolic space.

The direct Jordan ADM inversion uses

\[
 \Delta_{IJ}=Z_{IJ}+\frac{3F_IF_J}{2F},\quad
 \Delta_{bb}=\frac{3M^2}{2b}>0,\quad
 \Delta_{AB}=M_F^2\delta_{AB},\quad
 \widetilde p_I=p_I-(F_I/F)\pi.                            \tag{14}
\]

For example p_b=−sqrt(gamma)M² K_trace and v_b=2b(p_b−pi/b)/(3M² sqrt(gamma)). The gravity note writes every metric/scalar velocity and both constraints. In particular the Hamiltonian constraint contains the indispensable spatial term +sqrt(gamma)M² D²b, as well as the trace-shifted radion momentum square. It cannot be discarded as a divergence under a varying lapse. Lapse and shift retain their primary constraints; the physical two-derivative scalar–metric count is two graviton polarizations and 313 scalars, before adding graph fields.

The constraint algebra is the four-dimensional hypersurface algebra with the actual graph Gauss generator and internal boundary charges. With delta A=D epsilon, delta psi=−epsilon psi and G[epsilon]=integral E D epsilon plus matter charges, the consistent convention is {G[epsilon],G[eta]}=−G[[epsilon,eta]]. The ordinary and covariant spatial generators obey D_cov[v]=D_true[v]−G[v^i A_i]. These signs were independently checked. A naive Weyl transformation of the extended canonical variables is also insufficient: N_E=sqrt b N adds −N p_N/(2b) to the transformed b momentum in addition to −pi/b. No quantum frame equivalence follows.

There is a further canonical consequence of the kinetic connection found in step 2. In canonically normalized fermion coordinates chi with {chi,chi†}_D=−i, the anti-Hermitian coefficient connection Omega_I contributes

\[
 J_I=i\chi^\dagger\Omega_I\chi,\quad \Pi_I=p_I-J_I,
 \qquad\{\Pi_I,\Pi_J\}_D=i\chi^\dagger\mathcal F_{IJ}\chi.
                                                               \tag{15}
\]

The scalar kinetic block uses Pi_I−(F_I/F)pi with its curvature and mixed brackets, or equivalently canonical p with all connection terms retained. Treating the kinetic momenta as mutually commuting drops a real interaction. This connection is not a new flavour gauge field. The scalar–gravity inversion is exact on the bosonic subspace. Extending it to every fermionic moving trace constraint still requires the actual graded boundary symplectic reduction and local Lorentz constraints; the displayed finite current algebra is not that full inversion.

## 5. A scalar Hessian and trace block is now determined

The positive target can still affect stability of time-dependent backgrounds. For one coefficient fluctuation along a homogeneous pure-radion trajectory, write q=M_F e^{-r_c/(2a)} delta c and let U0 be the potential of that restricted background. With no turning or other sector mixing, its canonical equation contains

\[
 m_{\rm eff}^2=\frac{m_C^2}{b}-\frac{U_0'(r_c)}{2a}
                         -\frac{(\dot r_c)^2}{4a^2}.    \tag{16}
\]

This follows directly from delta c double-dot−(r_c dot/a)delta c dot+(m_C²/b)delta c=0 and the background radion equation; the same effective mass follows with the corresponding homogeneous Hubble friction. The last term is the negative-curvature contribution. It need not cause instability, but a positive static Hessian alone cannot exclude one on every rolling trajectory. The general mechanism is studied in [Renaux-Petel and Turzynski](https://arxiv.org/abs/1510.01281); (16) is the derivation for this selected kinetic block.

For the standalone (b,c) kinetic/potential sector on a fixed metric, let n=313, k=−1/(6M²), Q^I_J=(covariant Hessian U)^I_J, S^I_J=D_mu phi^I D^mu phi_J and T=tr S. Use the local Euclidean Laplace convention P=−D²+E for heat coefficients; this is not an absolute Lorentzian trace construction. Target curvature gives

\[
 E=Q-k(TI-S),\qquad \operatorname{tr}E=\operatorname{tr}Q-k(n-1)T,
\]
\[
 \operatorname{tr}E^2=\operatorname{tr}Q^2
       -2k(T\operatorname{tr}Q-\operatorname{tr}(QS))
       +k^2[(n-2)T^2+\operatorname{tr}S^2],
\]
\[
 \operatorname{tr}\Omega_{\mu\nu}\Omega^{\mu\nu}
                      =2k^2(\operatorname{tr}S^2-T^2).      \tag{17}
\]

The raw a4 combination −R tr E/6+tr E²/2+tr Omega²/12 consequently has pure-gradient terms (233 T²+tr S²)/(54M⁴) and mixed curvature term −26 R T/(3M²), in addition to the explicitly Q-dependent terms and the usual n-component geometric coefficient. The overall heat factor is (4pi)^−2, and a real-boson determinant has a separate one half weight. These coefficients specify a previously undetermined sector. Nonzero graph/PQ backgrounds can contribute even to the phi–phi Hessian entries, as well as cross blocks; those contributions must be included before tracing the full operator. This is not the full mixed scalar/graviton, boundary, PQ and ghost supertrace, which requires the complete gauge-fixed Hessian and common subtraction.

## 6. An explicit stationary reference and the radius failure it repairs

The aligned Gaussian source profile has E_Q in (7). At small b,

\[
 E_Q(b)=-\frac{(J_0+J_L)^2}{m^2L_0 b}+O(b),\qquad
 U_Q=E_Q/b^2\sim-\frac{(J_0+J_L)^2}{m^2L_0b^3}.          \tag{18}
\]

The logarithmic radion well alone does not stop this collapse. Neither does the finite matching polynomial in (7): it cancels only three reference jets. The last term in (5) supplies the positive Einstein potential Lambda_B⁴(b−1)^4/b^4. It has zero value, gradient and Hessian at b=1, dominates (18) at zero, and is compatible with the logarithmic growth at infinity. Thus the displayed static aligned-source tree radius potential is bounded below for Lambda_B>0 and m_r>0. This does not by itself prove a unique global minimum. A later negative graph contribution proportional to b^-6 in the Einstein frame would outrun this b^-4 barrier; radiative/global stability still requires its actual bound on the EFT domain.

After static minimization over Q, the total potential is V_J+E_Q. The counterterm makes the source contribution and its first two b derivatives vanish at b=1. Choose rho_Lambda=0 for a reference Minkowski solution. On X=R×T3 take b=1, c=c_* at one selected orbit point, constant generic Wilson w=w_*, sigma at its compatible reference, vanishing base gauge strengths and odd fermions, B=0, and the real sourced Q profile. All graph currents vanish at this reference except those already balanced by the natural source conditions. Equations (7), (11) and the scalar equations then give a stationary configuration of the selected reduced action.

The coefficient block has its supplied positive m_C², and the generic Wilson direction has supplied positive curvature 2kappa L0^-4 sin²(theta_*). The aligned (B_5,phase Q) scalar block is strictly positive by the previous sum-of-squares proof. The real Q amplitude Hessian is the positive massive Neumann operator. In the coupled radius/amplitude static Hessian, eliminating that positive heavy block gives the second derivative of the on-shell potential, which is positive by the reference matching and m_r²>0. Completing the square therefore proves positivity of that coupled static block. Gauge directions and genuinely massless modes remain; no strict positivity of all unconstrained field coordinates or global uniqueness is asserted.

The supplied m_r is not automatically a physical pole. On the fixed unit long interval, substituting the slowly varying real profile Q0=v(b,r)/sqrt2 adds

\[
 \mathcal G^{E,\rm profile}_{bb}
                         =L_0\int_0^1(\partial_bv)^2dr\geq0. \tag{19}
\]

The factor ell_l/b=L0 fixes this normalization. This kinetic response and the full momentum-dependent heavy Schur block affect the pole; (19) must not be added while Q remains independently retained. The reference establishes a classically matched local vacuum in the displayed reduced theory, not an observed mass spectrum, natural flavour/PQ alignment, a solution of the cosmological-constant problem or radiative stability.

## 7. Propagation and the remaining central boundary

The graph companion proves an extension for prescribed C2 time paths of b and the allowed c matrices, with fixed geometric source polarizations on a compact ultrastatic base. Compatible sigma motion and internal connection paths are included only when the full grading and Real-carrier hypotheses remain satisfied. Lengths and kinetic eigenvalues must stay uniformly positive and bounded on the time slab.

In fixed unit coordinates the unnormalized trace domain is a common set, even though its Hilbert metric G(t)=diag(ell_e I,K_v) varies. The action gives evolution generator A(t)=−iH(t)−G(t)^-1 Gdot(t)/2. Uniform graph estimates, differentiability on that common domain and stability through smoothly varying norms verify the assumptions of [Kato's evolution theorem](https://ilorentz.org/beenakker/MO/Kato_1970.pdf). The resulting unique propagator satisfies U(t,s)†G(t)U(t,s)=G(s), preserves the domain and the completed neutral reality, and has base causal support. This genuinely covers the present fixed-physical-parameter action, beyond the old exact scaling family.

It is a prescribed-background theorem. General spatially varying c,b,sigma and gauge fields, coupled to the gravitational equations and the full fermionic boundary symplectic system, still require a complete nonlinear initial-boundary value theorem. Classical covariance and pointwise self-adjoint frozen operators are insufficient substitutes.

There is a concrete obstruction to identifying this reduced model with unrestricted five-dimensional Einstein dynamics. For G=g+L0²b²dr², the unvaried off-diagonal Einstein tensor is G_mu r=0, whereas a moving sourced profile gives T_mu r=(partial_b v)(partial_r v)partial_mu b, generally nonzero. Even fixed b has r-dependent source stress and endpoint junction conditions that the restricted metric need not satisfy. The gravity and PQ notes exhibit the missing equations. The action (2) is a legitimate supplied four-dimensional graph theory; this calculation does not derive it as an exact five-dimensional truncation.

The [28 exact checks](FOUNDATION_ACTION_2026-09-07_RESULT.json) verify the Legendre inversion, all 256 Riemann components in a representative target slice, the dimension-independent trace identities, reference matching jets and positive Schur examples. General action, constraint, boundary and vacuum statements use the written proofs and their scope. The [checker](FOUNDATION_ACTION_2026-09-07_CHECKS.py) records its own hash. Independent reviews checked the ADM/gauge signs, source energy and missing radius terms.

The next unresolved work is no longer naming an action: it is the full interacting boundary/fermionic constraint reduction and well-posedness, followed by a common regulated quantum EFT and matched mixed traces. The metric-selection and ultraviolet-completion questions remain separate. Every reference target and finite repair above is explicit, so later work can test this one candidate without silently importing a different radius scaling, polarization or action.
