# Freely varying gravity and scalar tangents: physical currents and coupled forms

8 September 2026. New derivation for the selected leading action \(S_2\), including its actual graph, independent sigma, relative PQ/source and gauge Chern-character terms. Higher-curvature matching inputs retain their perturbative EFT status. Only this new note is written; historical audits and action inputs are unchanged.

**Results.** The correct normal-current variables make the actual gauge/sigma and PQ boundary conditions independent of the freely varying base metric and radius. Their full tangents have the same leading boundary flux cancellation as the prescribed-geometry problem. All metric/scalar cross terms in the bosonic quadratic action have lower differential order and satisfy explicit bulk/boundary form bounds. These fit the constructive moving-form solver with a positive auxiliary harmonic-wave energy; no positive gravitational action Hessian is asserted. A full smooth tangent claim still requires the specified actual augmented spatial elliptic and reduced-mass regularity, not merely the time-form construction.

The selected action is [FOUNDATION_ACTION](FOUNDATION_ACTION_2026-09-07.md). The companion form construction is [FOUNDATION_SMOOTH_BOUNDARY](FOUNDATION_SMOOTH_BOUNDARY_2026-09-08.md). The current prescribed-geometry comparison is [FOUNDATION_NONLINEAR_BOUNDARY](FOUNDATION_NONLINEAR_BOUNDARY_2026-09-08.md). This note addresses the additional freely varying \(g,b,c\) terms.

## 1. Einstein variables and actual dimensional weights

Put \(g_E=b g_J\), \(\lambda_l=L_0\), \(\lambda_s=sL_0/4\), and \(\ell_e=\lambda_e b\). All \(g_{5,e}\), dimensional source/mass parameters and \(L_0,s\) are fixed. Write
\[
 c_e=(g_{5,e}^2\lambda_e)^{-1},\quad
 u_e=\lambda_e b/g_{5,e}^2,\quad
 v_e=c_e b^{-2},\quad
 \mathcal B=B_g/L_0^2 .
 \tag{1}
\]
Here \(c_e\) is an edge weight, not one of the 312 coefficient coordinates \(c^A\).

The exact Einstein-frame bosonic graph terms include
\[
 \begin{split}
 S_{\rm YM}&=-\frac14\sum_e\int\sqrt{-g_E}\,
       [u_e\langle F_{\mu\nu},F^{\mu\nu}\rangle
                   +2v_e\langle F_{r\mu},F_r{}^\mu\rangle],\\
 S_\Sigma&=-\frac12\int\sqrt{-g_E}\,b^{-1}
                       \langle\mathcal B\eta_\mu,\eta^\mu\rangle,\\
 S_Q&=-\int\sqrt{-g_E}
       [\lambda_l|D_\mu Q|^2+\lambda_l^{-1}b^{-3}|D_rQ|^2
                         +\lambda_lm^2b^{-1}|Q|^2]\\
   &\hspace{8mm}+2\sum_v\int_X\sqrt{-g_E}\,b^{-2}
                                      \operatorname{Re}(J_v Q_v).
 \end{split}
 \tag{2}
\]
Source orientation/complex conjugation is the one fixed in the action. The relative PQ gauge kinetic term has the same edge-weight transformation as the Abelian case of \(S_{\rm YM}\).

The base scalar metric is
\[
 \mathcal G_{IJ}d\phi^I d\phi^J
       =\frac{3M^2}{2b^2}db^2+\frac{M_F^2}{b}\sum_A(dc^A)^2,
 \qquad U=V_J/b^2 .
 \tag{3}
\]
It is positive on the stated patch. The coefficient coordinates do not acquire an extra bosonic graph kinetic insertion: their source-supported matrix dependence in \(S_2\) is fermionic, and the ordinary fermion body is zero. Their scalar target and declared potential are retained.

Fix a smooth bosonic body, near the admitted stationary reference when invoking the local augmented Coulomb slice, on a compact time slab. Assume \(b,\ell,K\) uniformly positive, smooth bounded body coefficients at every finite derivative order used, fixed endpoint ranks and actual gauge topology. A short body Gaussian-normal chart may be used for the energy calculation. The perturbation metric is allowed all harmonic-gauge components; the body need not remain stationary or spatially homogeneous.

## 2. Metric/radius-independent boundary identities

Define the *physical covariant normal current*
\[
 p_{e,\mu}=\frac{c_e}{b}F_{r\mu},\qquad
 S=(\lambda_l b)^{-1}D_rQ .
 \tag{4}
\]
The common base metric lowers the free spacetime index in both sides of the natural equation. Varying the base metric therefore does not insert a new tensor in that equation. The factor \(b^{-1}\) multiplying both the Einstein gauge conormal and sigma kinetic current cancels. The exact boundary conditions are
\[
 \epsilon_v P_{\mathfrak k}p_\mu
        =-\operatorname{Ad}_U\mathcal B\eta_\mu,\qquad
 \epsilon_v S_v=\bar J_v .
 \tag{5}
\]
The temporal component is the physical charge row, not an optional extra condition. Equation (5) has no explicit \(g_E\) or \(b\). It is also exactly the original Jordan lower-index conormal. Geometric essential restrictions and the endpoint-identity relative PQ gauge convention remain imposed.

Let \(\beta=\delta b\). Align the two sigma frames by the allowed full-carrier collar transformation of the preceding boundary note. Write \(f_{\mu\nu}\) for the aligned curvature variation, \(\nu_\mu\) for the homogeneous sigma-derivative variation, and
\[
 \pi_\mu=\delta p_\mu\big|_{\rm aligned}
       =\frac{c_e}{b_0}f_{r\mu}-\frac{\beta}{b_0}p_{0,\mu},
 \qquad s=\delta S .
 \tag{6}
\]
The full tangent boundary rows become
\[
 \epsilon_vP_{\mathfrak k}\pi_\mu
       =-\operatorname{Ad}_{U_0}\mathcal B\nu_\mu,\qquad
 \epsilon_v s_v=0 ,
 \tag{7}
\]
for fixed physical sources. External source variations would appear explicitly on the right.

Thus the apparent radius conormal source is absorbed into the variation of the actual current. Freezing the weight in \(p\) and calling \(c_e f_{r\mu}/b_0\) its variation is wrong: it leaves a nonzero \(-\beta p_0/b_0\) term. No radion or graph coordinate is removed by (6).

The underlying normal-definition constraints remain essential. For \(D=\partial-iB\),
\[
 D_r q-i a_{P,r}Q_0
        =\lambda_l b_0\,s+\lambda_l\beta\,S_0 ,
 \tag{8}
\]
where \(q=\delta Q\), \(a_P=\delta B\). This ties the current to the actual potential/profile perturbation. Treating \(s\) or \(\pi\) as unrelated new matter fields would change the theory.

## 3. Positive flux and normal recovery

In a body orthonormal base frame, the Einstein Yang–Mills energy in (4) has weights
\[
 \frac12 u_e(|E_i|^2+\tfrac12|H_{ij}|^2)
                 +\frac12 c_e^{-1}(|p_0|^2+|p_i|^2).
 \tag{9}
\]
The normal-current weight is independent of \(b\); the radial flux is
\(b^{-1}\langle p_i,E_i\rangle\).
For the tangent, its leading flux is
\(b_0^{-1}\langle\pi_i,e_i\rangle\). The sigma energy has weight
\(b_0^{-1}\mathcal B\), and (7) gives the exact top-order cancellation
\[
 \sum_v\epsilon_v b_0^{-1}\langle\pi_{I,i},e_{I,i}\rangle
 +b_0^{-1}\langle\mathcal B\nu_{I,i},
                   P_{\mathfrak m}e_{I,i}^{U_0}\rangle=0 .
 \tag{10}
\]
Here \(I\) is an ordered body-covariant time/base jet and the adapted sigma connection is used. Its current-map parallelism is the one already proved; differentiating the common \(b_0^{-1}\) weight gives bounded body coefficients, not a new top trace.

For the messenger, the derivative energy weights are
\(\lambda_l\) on \(P=D_tQ,R_i=D_iQ\) and
\(\lambda_l b_0^{-1}\) on \(S\). Its radial tangent flux is
\[
 2b_0^{-2}\operatorname{Re}(P_{\rm tan}^\dagger s).
 \tag{11}
\]
The factor two corresponds to using complex \(Q\); it is absent after choosing \(Q=v/\sqrt2\) real-amplitude normalization. Equation (7) makes (11) zero. Fixed source terms and their radius variation are still included in the scalar equation and the lower quadratic source energy.

Variations of \(b,g_E\) in the first-order *bulk* equations multiply body first-order fields or their prescribed derivatives. A derivative of a perturbation metric/scalar is a component of its own first-order wave state. There is no new derivative of a first-order unknown introduced by the coefficient variation. This statement uses that \(b,g_E\) are base fields independent of \(r\).

The zero-speed normal components must still be recovered from the full tangent Gauss and Bianchi equations. Their coefficient variations add known body tensors times the metric/scalar first-order perturbations. They do not justify dividing by a zero normal characteristic eigenvalue. The normal-definition equation (8) and the messenger wave equation supply its analogous recovery.

One must derive the radius force from the action at fixed fundamental fields **before** rewriting it in \(p,S\). Although the energy weight \(c_e^{-1}p^2\) is independent of \(b\), the physical normal force is not zero: at fixed \(F_{r\mu}\),
\(\partial_b(v_e F_{r\mu}F_r{}^\mu)=-2v_eF_{r\mu}F_r{}^\mu/b\).
The currents are derivative coordinates for the equations, not independently varied action variables.

## 4. Stress and source bounds at the common energy level

Let \(z=(h_{\mu\nu},\beta,\delta c^A)\) denote the base perturbations. Use a positive componentwise auxiliary norm for the harmonic metric wave and the positive scalar target metric for the scalar waves. Let \(q_{\rm gr}\) denote all retained graph/sigma/PQ *position* perturbations in the actual augmented Coulomb form space \(V_{\rm gr}\), with velocities in \(H_{\rm gr}\). The phase retains its defining and Gauss constraints.

Every linearized bosonic metric stress is a sum of body coefficients times graph first-order variations, integrated in \(r\), plus the finite sigma/source terms. For example
\[
 \left\|\int_I F_0\cdot f\,dr\right\|_{L^2_x}
   \le \|F_0\|_{L^\infty_{x,r}}|I|^{1/2}\|f\|_{L^2_{x,r}} .
 \tag{12}
\]
The same estimate applies to the scalar radius force and coefficient variations of the actual kinetic weights.

The potentially delicate source value \(q_v\) is controlled without an \(L^2\)-trace fiction. Integrate (8) and use the exact endpoint fundamental-theorem identity:
\[
 \|q_v\|_{L^2_x}\le C\big(
 \|q\|_{L^2_{x,r}}+\|s\|_{L^2_{x,r}}
       +\|\beta\|_{L^2_x}+\|a_{P,r}\|_{L^2_{x,r}}\big).
 \tag{13}
\]
Body coefficients, including \(Q_0,S_0,B_{0,r}\), are bounded. The potential \(a_P\) belongs to its physical relative-gauge form space. Gauge potential traces entering Wilson/sigma forces are controlled by the local augmented Hodge estimate; when using \(p\), its normal curvature datum is
\(f_{r\mu}=(b_0/c_e)\pi_\mu+(\beta/c_e)p_{0,\mu}\).
The extra scalar term is lower order and is controlled by the base scalar position norm.

Consequently
\[
 \|\delta T_{\mu\nu}\|_{H_{\rm base}}
   +\|\delta J_b\|_{H_{\rm base}}
 \le C(B_0)\big(\|z\|_{V_{\rm base}}+\|\dot z\|_{H_{\rm base}}
             +\|q_{\rm gr}\|_{V_{\rm gr}}
             +\|\dot q_{\rm gr}\|_{H_{\rm gr}}\big),
 \tag{14}
\]
with the corresponding finite higher-order bounds when the actual augmented Sobolev/potential estimates are available. Endpoint sigma derivatives are genuine components of its augmented energy, not traces of an unconstrained bulk \(L^2\) variable.

For a nonstationary body these sources cannot be split into a separately conserved fermion or graph stress and an unrelated scalar force. The full action Ward identity couples their divergences to the body gradients and boundary exchanges.

## 5. The cross-form structure and harmonic gravity

The reduced harmonic Einstein equation has principal part
\(-M^2\Box_{g_0}\bar h/2\). Its remaining metric terms are body curvature/connection coefficients times \(h,\nabla h\); its matter source is (14). A positive auxiliary wave energy is legitimate for this gauge-reduced PDE. It is not the indefinite metric-field action Hessian made positive by assertion.

Expand the actual bosonic matter action to quadratic order about \(B_0\). Since its kinetic weights depend algebraically on \(g,b,c\), every base–graph cross term has one of the forms
\[
 \int_{\Sigma\times I} z\,C_0\,\partial q_{\rm gr},
 \qquad
 \int_\Sigma z\,C_{0,\partial}\,\gamma q_{\rm gr},
 \qquad
 \int_\Sigma z\,C_{0,\Sigma}\,\partial q_\Sigma ,
 \tag{15}
\]
or an undifferentiated version. Coefficients are smooth body fields. There is no \(z_t q_{{\rm gr},t}\) principal mass block in the original bosonic action: variation of a coefficient gives \(z\,q_{0,t}\,q_{{\rm gr},t}\), with a body velocity. Its time derivative in the equation is a bounded velocity coupling. Base derivatives on \(z\) can be moved to the other factor on the closed base slice; the resulting body-coefficient derivatives are retained.

Write the spatial part as
\[
 B(t):H_{\rm base}\longrightarrow V_{\rm gr}^*,\qquad
 |\langle B(t)z,q\rangle|
       \le C_t\|z\|_{H_{\rm base}}\|q\|_{V_{\rm gr}} .
 \tag{16}
\]
The adjoint therefore maps \(V_{\rm gr}\to H_{\rm base}\). Trace terms in (15) obey (16) by the actual augmented form trace estimate. Time-kinetic cross terms are bounded maps between the base and graph \(H\) spaces. The Coulomb/Gauss reduction must preserve these order bounds through its verified elliptic mass/projection maps; that verification is a stated application condition, not a consequence of writing a formal inverse.

The rough graph work \(-\langle Bz,\dot q\rangle\) is cancelled by adding \(\langle Bz,q\rangle\) to an energy. Its remaining derivative is
\[
 \langle B\dot z,q\rangle+\langle\dot Bz,q\rangle ,
 \tag{17}
\]
controlled by the base kinetic \(H\) norm and graph \(V\) norm. This identifies the exact derivative count even when a boundary trace of \(\dot q\) is unavailable.

Equivalently use the auxiliary symmetric stiffness
\[
 a_{\rm aux}((z,q),(\tilde z,\tilde q))
 =a_{\rm wave}(z,\tilde z)+a_{\rm gr}(q,\tilde q)
       +\langle Bz,\tilde q\rangle+\langle B\tilde z,q\rangle .
 \tag{18}
\]
Its cross term is infinitesimally form-bounded modulo the base \(H\) norm:
\[
 2|\langle Bz,q\rangle|
     \le\epsilon\|q\|_{V_{\rm gr}}^2
                      +C_\epsilon\|z\|_{H_{\rm base}}^2 .
\]
A sufficiently large common \(L^2\) shift makes (18) coercive on the fixed product form space. Any difference between \(B^*q\) and the **actual** harmonic Einstein/scalar source is a bounded position map \(T:V\to H\), by (14). Adding and subtracting it is analytic bookkeeping. It does not impose reciprocity with a fictitious positive gravitational action.

This is the precise setting for the harmless \(T u\) extension of the companion moving-form theorem. It is stronger than calling every cross term an \(H\)-forcing: the conormal part of \(Bz\) really belongs to \(V_{\rm gr}^*\).

## 6. Constructive form evolution and what its application requires

The companion theorem uses a fixed compact dense \(V\subset H\), smooth positive \(M(t)\in\mathcal B(H)\), a smooth symmetric form \(a(t)\in\mathcal B(V,V^*)\) coercive after a uniform \(L^2\) shift, a skew \(D(t):V\to H\), bounded damping and the additional position map \(T(t):V\to H\). Its equation is
\[
 M u''+(M'+D+C)u'+K(t)u+T(t)u=F .
 \tag{19}
\]
Finite spectral Galerkin approximation, corrected time-jet energies and a flat-residual lift provide the construction; an energy inequality for already existing solutions is not its only input.

At time order \(k\), terms \(K^{(j)}u^{(k-j)}\) are only \(V^*\)-valued. The corrections
\(\sum_{j=1}^k {k\choose j}a^{(j)}(u^{(k-j)},u^{(k)})\)
cancel their bad velocity pairings. Weighted lower energies restore coercivity. The extra \(T^{(j)}u^{(k-j)}\) terms are in \(H\) and require no new correction. The same calculation covers the cross form (18).

For complete compatible formal initial jets in \(V\), choose a \(V\)-valued Borel curve realizing them. Its equation residual is flat in \(V^*\). The elliptic lift
\((K+\lambda I)^{-1}r\) is smooth and flat in \(V\); subtracting it leaves a flat \(H\)-forcing because \(D,T:V\to H\). All zero-initial Galerkin time jets then admit the uniform corrected estimates. The companion separately proves dependence by a direct forcing lift, not by pretending a chosen Borel extension is continuous in arbitrary jet data.

For the actual moving coupled action, this argument gives a **constructive form-level tangent result once** the following operator realization is verified:

- the reduced augmented Coulomb mass \(M(t)\) is uniformly positive on its fixed reference-complement \(H\) space and smooth there; the finite residual gauge constraints are retained;
- its fixed \(V\) includes the true normal/sigma adjoint-domain relation, not separate ordinary Robin/Neumann guesses;
- the graph spatial form and its reduced elliptic maps have the stated smooth form bounds, and the topological magnetic operator has the actual skew \(V\to H\) realization;
- the freely varying gravity/scalar cross maps obey (16) after the same reduction.

Equations (1)–(18) verify the extra *unreduced* weight, flux, derivative and cross-form requirements introduced by moving gravity/scalars. They identify why a further independent commuting-spinor or bulk metric-Hessian estimate is not the issue. They do not replace verification of the actual reduced graph maps.

A smooth-in-time \(V/H\) construction must still be promoted to smooth spatial solutions. The required statement is an augmented elliptic estimate, at every used order, for the actual coupled stiffness with smooth bulk and boundary forcing, together with Sobolev boundedness of the reduced mass and gauge projectors. The zeroth form estimate (18), or an ordinary bulk elliptic theorem omitting the finite sigma equation, does not prove that statement. Once such estimates hold, the equation and all time-jet equations bootstrap spatial regularity; no independent endpoint trace is then invented.

## 7. Constraints and the stationary case

The linearized diffeomorphism and gauge identities are those of the **whole** selected action, including source boundary terms and the mixed momentum improvement. In invariant notation the body gauge generator satisfies
\(\mathcal R_0^\dagger \mathbb L_0=0\) on the physical equation/boundary pairing. Forced data must satisfy the corresponding weak source identity. Initial Einstein/Gauss, local gauge and defining constraints and the full corner tower remain necessary.

In a generalized harmonic presentation relative to the body, imposing the full matter equations reduces the metric subsidiary to the homogeneous harmonic-constraint wave system. Its zero initial data then remain zero. This argument requires the actual graph gauge/constraint reconstruction; Coulomb elliptic solving and a positive metric wave energy alone do not supply it. A gauge-fixed nonlocal Coulomb propagator is not automatically a causal Peierls operator.

At the selected stationary body the result is sharper. All base gradients vanish. The sourced profile is critical for its full internal action and natural source boundary terms, and the common finite matching gives
\[
 U_{\rm total}=0,\qquad \delta U_{\rm total}=0,\qquad
 \delta T^{\rm bos}_{\mu\nu}=0 .
 \tag{20}
\]
This is an integrated four-dimensional metric source statement; it does not require the pointwise radial messenger stress to vanish. Hence the linear harmonic graviton decouples. After the specified two-jet subtraction, the real radion/amplitude static Hessian is
\[
 a_Q(q-\beta\,\partial_bv_b,q-\beta\,\partial_bv_b)
                        +\frac32M^2m_r^2\beta^2 ,
 \tag{21}
\]
with the true mixed natural domain. The coefficient and Wilson blocks add their declared nonnegative Hessians. Physical zero modes are retained: they are harmless for finite-time forced wave evolution, but forbid an unqualified static inverse. These are the hypotheses used by the independently constructed stationary \(BT\) result, not an argument that every moving body has the same diagonal operator.

## 8. Exact scope of the remaining smooth task

The freely varying coefficient conormal term is now resolved by the current definitions (4)–(7). Its omission is no longer a plausible shortcut or an unexplained loss. The moving metric/scalar bulk principal structure and the lower cross-form bound are also explicit.

What remains for a full moving smooth bosonic tangent theorem is the actual reduced augmented spatial/mass realization and its all-order elliptic reconstruction, source/constraint compatibility, and their body-dependent estimates. The constructive time-form theorem can be applied after those conditions are established. It does not by itself construct a nonlinear bosonic body, a uniform nonlinear regularization or a tame iteration.

A nonlinear smooth existence theorem needs those estimates uniformly along the approximating bodies, with convergence preserving the boundary, Gauss and corner equations. The exact current identities and the mixed-form construction are useful ingredients in that task, not a claim that it is already complete. The independently closed stationary forced theorem, finite-Grassmann continuation with stationary body and special nonstationary physical sectors retain their stronger, separate scopes.

The harmonic reduction is consistent with the boundary-free mechanisms reviewed in [Friedrich and Rendall](https://arxiv.org/pdf/gr-qc/0002074). The actual graph flux and form arguments above are supplied because that literature does not prove this augmented boundary realization.

## 9. Verification scope

The finite controls for this note test exact Einstein weight exponents, the current/conormal tangent including its radius term, the shared flux factor, the action-before-current force distinction and the auxiliary cross-form decomposition. They do not discretize or certify an unconstructed PDE operator. The continuum claims are the identities, bounds and explicitly conditional operator application written above. Inline exact-rational controls completed with **45 positive checks passed, 12 expected negative detections, and zero failures**. They cover eleven weight/flux exponents, both endpoint orientations at three positive radii, the complex messenger normal variation in its real two-component representation, the fixed-field radius force, and a symmetric auxiliary stiffness with a nonreciprocal actual gravitational position map. The negative controls detect freezing the normal-current radius weight and falsely declaring its physical radius force zero. No checker file or previous artifact was written.



