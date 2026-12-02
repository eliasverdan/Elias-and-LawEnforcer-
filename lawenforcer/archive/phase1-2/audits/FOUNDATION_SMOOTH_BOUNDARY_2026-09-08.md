# Moving variational boundary evolution and compatible time-jet approximation

Date: 2026-09-08. New successor; no historical artifact is edited. All statements concern the selected leading two-derivative classical action S2, with its declared Wilson and topological terms. Independent higher-curvature EFT coefficients are not promoted to exact higher-order evolution equations.

**New result.** Section 3 proves a constructive smooth-in-time evolution theorem for a moving symmetric form on the actual fixed augmented Coulomb form space. The proof supplies spectral Galerkin approximations, uniform corrected time-jet estimates, an affine-source lift and an all-order compatible-data construction. It does not assume that a spectral projection preserves the moving Robin operator domain. Section 4 identifies the remaining spatial regularity and nonlinear tame-estimate requirements. Smoothness in time with values in H1 is expressly distinguished from a general smooth spacetime nonlinear theorem.

The configuration slice and transported boundary difference are those of [FOUNDATION_NONLINEAR_BOUNDARY_2026-09-08.md](FOUNDATION_NONLINEAR_BOUNDARY_2026-09-08.md). The physical currents and their normal recovery are those of [FOUNDATION_COUPLED_BOUNDARY_2026-09-08.md](FOUNDATION_COUPLED_BOUNDARY_2026-09-08.md). The independent sigma, relative PQ source messenger and fixed dimensional branch are those of [FOUNDATION_ACTION_GRAPH_2026-09-07.md](FOUNDATION_ACTION_GRAPH_2026-09-07.md). No additional endpoint field is introduced.

## 1. The Hilbert space stays fixed; the natural operator domain does not

Work near the compact stationary product reference, in the local sigma chart, with fixed geometric endpoint reductions. Fix the background spatial gauge differential R0 and its reference kinetic inner product. The nine generic reference stabilizers are retained as finite residual gauge directions. Let H be the closed weak Coulomb subspace of the bulk-plus-independent-boundary L2 space, together with the physical relative PQ and messenger components under consideration. The weak condition is `R0* q=0`; it includes the endpoint pairing. Its H1 form space V has the geometric essential restrictions and

\[
 P_{allow}(n\rho a_r+C_0^*\chi)=0\quad\text{at J},
 \qquad P_{allow}n\rho a_r=0\quad\text{at a far end}.
 \tag{1}
\]

The boundary sigma coordinate chi is independent. In particular V includes its own tangential H1 norm. It is not replaced by a trace of an independently counted bulk scalar. The PQ gauge parameter has zero endpoint values; its gauge block is the corresponding relative Coulomb block, not another copy of the junction Robin ghost.

V is dense in H by the definition of H as the closure of the smooth slice, and its embedding in H is compact. The reference Hodge identity makes the positive shifted reference form an equivalent V norm. Its eigenvectors therefore provide finite-dimensional spaces Vn whose union is dense in V; the spectral projections are uniformly bounded in V. These are form approximations. They impose (1) and the geometric essential conditions, not every natural conormal condition for a time-dependent background.

For a smooth prescribed body in this chart, let K(t):V to V* be the symmetric stiffness form of the reduced quadratic action. Its associated H operator is

\[
 D(K_H(t))=\{u\in V:K(t)u\in H\}.
 \tag{2}
\]

Membership in (2) contains the natural conormal equation after integration by parts, including the independent sigma equation in the augmented component. This operator domain generally moves with the body. A common V does not imply a common D(K_H(t)), nor that multiplication by a smooth coefficient preserves that operator domain.

## 2. What eliminating Gauss actually does

Let R(t) be the infinitesimal gauge differential restricted to the fixed reference-stabilizer complement, and let Mfull(t) be the positive mechanical kinetic metric. In weak spaces, R maps the allowed H1 gauge parameters W into the full augmented L2 space. Define

\[
 L(t)=R(t)^*M_{full}(t)R(t):W\longrightarrow W^*,
 \qquad
 \Pi(t)=I-R(t)L(t)^{-1}R(t)^*M_{full}(t).
 \tag{3}
\]

The reference spectral gap and sufficiently small chart give a uniformly coercive L on this complement. The inverse in (3) includes the actual Robin/relative boundary conditions through its weak definition. It does not assign an inverse to the nine zero modes of the reference operator.

If J denotes inclusion of the fixed slice, the velocity Hessian after eliminating the complementary temporal potential is

\[
 M(t)=J^*M_{full}(t)\Pi(t)J.
 \tag{4}
\]

It is symmetric and uniformly positive on H near the reference: the fixed slice is transverse to the complementary gauge orbit, and this angle stays bounded away from zero. Its operator norm and inverse norm are uniform on a compact positive chart. Smooth time dependence in L(H) follows directly by differentiating the weak inverse, for example `(L^−1)'=−L^−1 L' L^−1`. This only uses R:W to L2 and coercivity; it does not differentiate an unbounded boundary trace on L2 data.

Equations (3)–(4) are spatially nonlocal. In an interior symbol they have the usual order-zero elliptic projection structure, but on the graph they also contain Robin Poisson/Green boundary terms. Calling them a differential projection, or replacing them by an interior Fourier multiplier, would omit those terms. Uniform H boundedness follows from the weak projection argument. A high-order Sobolev estimate for them requires the corresponding elliptic boundary estimate; it is not a consequence of order counting alone.

The first H1 mapping needed for reduced shift transport can be checked separately. For v in the augmented H1 space, the bulk divergence in `R* Mfull v` is L2, its normal trace is H^(1/2), and its independent sigma contribution is H1, hence admissible H^(1/2) Robin data. The smooth fixed-rank ordinary gauge Robin/Dirichlet realization with its complement gap therefore gives `epsilon=L^−1 R* Mfull v in H2`. Consequently R epsilon has bulk H1 regularity and sigma trace H^(3/2), and Pi preserves the augmented H1 component scale. Its adjoint and the fixed reference slice projection have the same property. This uses the ordinary gauge elliptic problem, with no independent elliptic boundary unknown; it is not the still-outstanding full reduced stiffness estimate (17). It justifies retaining the V-to-H bound when a base shift transport and its adjoint are compressed to the slice.

The true positive Gauss operator (3) remains distinct from `R0* R(t)`, which reconstructs the temporal potential from a known physical velocity while keeping the background slice fixed. The finite residual Gauss equations are retained after complementary elimination.

After integrating the symmetric part of a velocity–position cross term once in time, write the reduced linearized equation as

\[
 M\ddot u+(\dot M+D+B)\dot u+K u=F.
 \tag{5}
\]

Here K is a symmetric form; D is the skew gyroscopic part; B is a bounded H lower-order part if present. The theorem below requires D:V to H with `Re(Dv,v)_H=0` for v in V. This mapping is a hypothesis to check on the reduced action, not a consequence of formal skew notation. Ordinary smooth first-order transport with its actual zero boundary skew flux satisfies it. The declared mixed colour/PQ term has a first-order Euler–Lagrange variation; its quadratic gyroscopic part must be retained. Its colour boundary variation vanishes because the tangential pullback of the relative PQ connection is zero. Thus it does not add an omitted independent colour conormal datum.

The reduced gyroscopic bound can be checked before assigning an interior symbol. The linearized non-velocity Gauss source J1u is a bounded map H to W*: the ordinary gauge and matter pieces are products with smooth background fields; the mixed topological pieces can be integrated by parts to put their one derivative on the gauge test parameter. The resulting endpoint term vanishes by the relative PQ endpoint conditions (and the zero value of its own gauge parameter). Thus the extra cross operator from elimination is a composition of `J1:H to W*`, `L^−1:W* to W` and `R:W to H`, and is H-bounded. Its skew part is H-bounded as well. The unreduced mixed topological Euler–Lagrange equation is first order, so its gyroscopic part has smooth zeroth-order coefficients; apparent mixed second derivatives cancel before this estimate. Base shift transport is first order from V to H, with no base boundary, and its symmetric integration-by-parts part is H-bounded. This gives the required D and B decomposition in the prescribed smooth graph sector; treating a boundary distribution as a coefficient was not needed.

The diagonal leading spatial form consists of the positive gauge curvature and sigma/PQ gradient squares. Require a uniformly timelike time coordinate, for example zero shift, or `|beta|_h <= (1−delta) N` for a fixed positive delta. With that material restriction, the reference product Hodge estimate, small chart perturbations and a sufficiently large H shift give a uniform Garding estimate for K. The nonlocal quadratic term from J1 and Gauss elimination is H-bounded by the same weak estimate. Background curvature, target curvature, Wilson terms and the source profile give lower forms. This checks the form hypotheses in the prescribed-geometry gauge–sigma/PQ sector on that branch. No Einstein conformal kinetic direction is silently inserted into the positive Hilbert norm.

## 3. A constructive moving-form theorem

The following result is independent of any unproved smooth nonlinear solution map.

**Theorem.** Let `V subset H subset V*` be the fixed compact dense Hilbert triple above, over the reals or with real parts understood. On a compact time interval assume:

1. M is C-infinity in L(H), self-adjoint, with `m0 I <= M(t) <= m1 I`.
2. K is C-infinity in L(V,V*), symmetric, and `a(t;v,v)+lambda||v||H^2 >= alpha||v||V^2` uniformly, where `a(t;u,v)=<K(t)u,v>`.
3. D is C-infinity in L(V,H) and skew in the H pairing on V. B is C-infinity in L(H).
4. F is C-infinity in time with values in V*. The specified formal initial jets uj belong to V and satisfy the differentiated equation (5) at t=0, to every order, as identities in V*.

Then (5) has a unique solution `u in C-infinity([0,T];V)` with those initial jets, interpreted as a V* equation. The construction uses only fixed V-spectral subspaces, weak coercive elliptic lifts and the estimates below. It is linear and unique in this regularity class. This is a smooth-in-time form theorem, not yet an identification of its solution with every classical spatial Sobolev domain.

### 3.1 Flat H forcing: finite equations and a uniform hierarchy

First take F smooth with values in H and all its initial time derivatives zero, with zero initial data. In Vn solve the finite variational equations

\[
 (M\ddot u_n,v)+( (\dot M+D+B)\dot u_n,v)
                   +a(t;u_n,v)=(F,v),\qquad v\in V_n.
 \tag{6}
\]

The finite mass matrix is uniformly positive. The finite ODE therefore exists on the full interval. Repeated differentiation of that ODE shows that **all** initial jets of un vanish. No moving-domain projection assertion is used.

At order k put `w=partial_t^k u_n`. Differentiating (6), move the term `k M' w'` to the left. The only terms not immediately bounded in the H energy pairing are

\[
 -\sum_{j=1}^k {k\choose j}
                  a^{(j)}(t;u_n^{(k-j)},\dot w).
 \tag{7}
\]

The coefficient derivatives in (7) are at fixed arguments. Add to the kth energy the cross correction

\[
 C_k(t)=\sum_{j=1}^k {k\choose j}
                 a^{(j)}(t;u_n^{(k-j)},w).
 \tag{8}
\]

Its derivative cancels (7) exactly. Its other terms are

\[
 \sum_{j=1}^k {k\choose j}
 \big[a^{(j+1)}(u_n^{(k-j)},w)
             +a^{(j)}(u_n^{(k-j+1)},w)\big].
 \tag{9}
\]

For j=1 the second term is `k a'(w,w)`, controlled by the kth V energy. Every other argument in (9) has lower time order. Thus no V* source is paired with an uncontrolled H velocity after this integration by parts.

Let `E_k=one half[(M w',w')+a(w,w)+lambda||w||H^2]`, increasing the fixed shift if necessary. Young's inequality gives

\[
 |C_k|\leq\varepsilon\|w\|_V^2
       +C_{k,\varepsilon}\sum_{j<k}\|u_n^{(j)}\|_V^2.
 \tag{10}
\]

Choose recursively sufficiently large positive weights on the lower energies. The resulting corrected energy Ek-tilde is uniformly equivalent to

\[
 \sum_{j=0}^k\big(\|u_n^{(j)}\|_V^2
                              +\|u_n^{(j+1)}\|_H^2\big),
 \qquad
 \frac d{dt}\widetilde E_k
       \leq C_k\widetilde E_k
                   +C_k\sum_{j=0}^k\|F^{(j)}\|_H^2.
 \tag{11}
\]

All constants are independent of n. For completeness, the highest mass derivative multiplies w' with an H-bounded coefficient. The remaining mass terms have lower time order. The leading D w' pairs to zero; a differentiated D term has the form `D^(j) u_n^(k-j+1)` and is in H, including j=1 where its argument is w in V. B and its derivatives are H-bounded. The artificial energy shift contributes only `(w,w')`, an H lower term. This accounts for all differentiated terms in (6).

For a finite order k the construction uses at most k+1 time derivatives of the stiffness form and the corresponding finite coefficient norms. It does not establish a tame estimate with dependence only on a fixed number of low background derivatives.

### 3.2 Passing to an actual solution

The hierarchy (11) bounds every time derivative in V on the compact interval. A diagonal weak subsequence satisfies the variational equation on the dense union of the Vn and hence on V. Distributional time derivatives agree with the limits because the bounds hold one order higher as well. In particular every derivative is locally Lipschitz with values in V after taking one further bound; the limit is C-infinity in time with values in V. The initial jets remain zero by these time bounds. No uncontrolled spatial projection commutator occurs in this passage.

The solution is unique in this class. Its time derivative lies in V, so it is a legitimate test in the difference equation. The uncorrected zeroth energy obeys the usual Gronwall estimate; the skew term cancels and all remaining coefficients have the stated bounds. The zero-data difference therefore vanishes. Uniqueness removes the subsequence ambiguity.

### 3.3 Affine conormal forcing belongs in V*, and has an exact lift

For example a prescribed spatial conormal source h contributes

\[
 \mathcal H_h(v)=\sum_J\int_{\Sigma}h_i\,\gamma v_i.
 \tag{12}
\]

The trace theorem makes (12) a V* functional for `h in H^(−1/2)(Sigma)`. An independent sigma force in boundary L2 is already an H component. These are different source types. Writing h as an ordinary augmented L2 volume vector would lose half a trace derivative.

The shifted coercive form `K_lambda=K+lambda I_H` is an isomorphism V to V*. If r is smooth in time with values in V*, set

\[
 \ell(t)=K_\lambda(t)^{-1}r(t)\in V.
 \tag{13}
\]

The weak inverse is C-infinity in these spaces. If r is flat at t=0, so is ell. Moreover, with P denoting the left side of (5),

\[
 P\ell=r+M\ddot\ell+(\dot M+D+B)\dot\ell-\lambda\ell.
 \tag{14}
\]

Every term following r is a smooth H-valued function: ell and all its time derivatives are in V, M and B are H-bounded, and D maps V into H. Thus (13) transforms the rough affine form source exactly into a smooth H source. This is a variational elliptic lift of the **joint** boundary problem. It does not lift each conormal component independently while ignoring the sigma or Coulomb conditions.

### 3.4 General all-order compatible data

The compatibility premise is substantive. For each j, the differentiated right side must equal M(0)u_(j+2) as an identity in V*, with u_(j+2) in V. It includes the time derivatives of the natural conormal equation. Arbitrary smooth-looking bulk and boundary initial functions need not satisfy it.

Choose a V-valued smooth Borel curve U(t) with `U^(j)(0)=uj` for every j. One direct construction sums `chi(t/epsilon_j) t^j uj/j!`, choosing epsilon_j successively small so that the tails converge in every lower derivative norm. This construction takes place in the Banach space V; it does not require a Borel theorem for an unspecified moving operator domain.

By compatibility the residual

\[
 r=F-PU\in C^\infty([0,T];V^*)
 \tag{15}
\]

has every initial jet zero. Set ell as in (13), and solve the flat H-forced problem for z with

\[
 Pz=-M\ddot\ell-(\dot M+D+B)\dot\ell+\lambda\ell,
 \qquad z(0)=\dot z(0)=0.
 \tag{16}
\]

Section 3.1 applies, including all zero initial jets. Then `u=U+ell+z` solves (5), has the specified initial jets, and is smooth in time with values in V. The final solution is independent of the Borel curve by uniqueness. This proves the theorem for general compatible data, including sources active at the initial slice. Zero-past forcing was a useful construction stage, not the final restriction.

The noncanonical Borel construction is not used to claim continuity. For estimates instead take the particular lift `p=K_lambda^−1 F`. Then u−p has an H-valued force `lambda p−M p''−(M'+D+B)p'`. Apply the time-jet energy directly to the already constructed smooth solution, with its actual compatible initial jets. For each k this gives a bound of the form

\[
 \sup_{0\leq t\leq T}\sum_{j=0}^k
  \big(\|u^{(j)}(t)\|_V+\|u^{(j+1)}(t)\|_H\big)
 \leq C_k\left[\sum_{j=0}^{k+1}\|u_j\|_V
          +\sum_{j=0}^{k+2}\sup_t\|F^{(j)}(t)\|_{V^*}\right].
 \tag{16a}
\]

The constants depend on finitely many body/form derivatives at each order. This proves continuity in the compatible smooth time-jet topology, with a displayed finite source derivative loss, without requiring continuity of a chosen Borel map. The abstract proof needs M and its derivatives bounded on H; an automorphism estimate on V or higher spatial scales is an additional requirement for the spatial reconstruction below.

### 3.5 Nonsymmetric lower position maps and a coupled base-wave extension

The theorem also permits an additional term T(t)u on the left of (5), where T is C-infinity in L(V,H), without symmetry. After k differentiations its terms `T^(j)u^(k−j)` are in H and pair with the top H velocity with no derivative loss. In (14) add T ell, also in H. All other parts of the proof and estimate are unchanged.

This gives a precise interface for a base harmonic/scalar wave block. Write `H=H_graph direct-sum H_base` and `V=V_graph direct-sum H1_base`. Suppose its graph-to-base coupling is bounded V_graph to H_base and its rough opposite coupling is B0:H_base to V_graph*. Add to the symmetric stiffness the form

\[
 a_{cross}((q,z),(v,w))
       =\langle B_0z,v\rangle+\langle B_0w,q\rangle.
 \tag{16b}
\]

The bound `|<B0 z,q>| <= C||z||H_base ||q||V_graph` makes this infinitesimally V-bounded modulo an H shift. Its adjoint B0* maps V_graph to H_base. The difference between the actual reciprocal base-wave source and B0* is therefore a permitted T:V to H term. Thus one does not need to assert positivity of the Einstein action's conformal Hessian: a positive auxiliary harmonic-wave energy, the true positive graph kinetic form and the stated lower source maps are enough for this evolution theorem. Mixed velocity–position maps with H-bounded adjoints give the already permitted gyroscopic and lower terms. This is a proved block-extension lemma; checking those physical maps and constraints is still required when applying it to a chosen coupled body.

## 4. What this theorem does and does not say about spatial smoothness

For an H-valued force and a homogeneous form domain, (5) and the theorem imply `K(t)u(t) in H`: u'', u' belong to V and D u' belongs to H. Thus u(t) belongs to the actual moving operator domain (2). With an affine source, the corresponding statement holds after the lift (13), and its weak conormal is precisely the specified source.

This is already a constructed forced moving-domain evolution. It does not follow solely from the earlier comparison energy. It also does not automatically identify `D(K_H(t))` with a componentwise H2 Robin domain or prove all spatial derivatives are smooth. The latter assertion requires a joint elliptic estimate for the reduced operator and its moving affine source map, of the form

\[
 \|u\|_{\mathcal X^{r+2}}
 \leq C_r\big(\|K(t)u\|_{\mathcal X^r}
       +\|h\|_{H^{r+1/2}_{\partial}}+\|u\|_H\big),
 \tag{17}
\]

with the exact augmented scale and the pressure/Gauss boundary variables specified. One must also establish the corresponding mapping of M(t), D(t) and coefficient derivatives. Here Xr denotes the proposed bulk-plus-independent-boundary Sobolev scale, not a scale silently defined to make (17) true.

The preceding Hodge identity supplies the one-derivative potential estimate. It is strong evidence for the principal structure in (17), but it is not by itself a proof of this entire mixed elliptic regularity theorem. In particular, eliminating Gauss adds the boundary Green operators in (3); treating them as local zeroth-order coefficients is invalid. If (17) and its parameter-differentiated versions are established, the spatial upgrade is a precise triangular induction: first use (5) to gain two spatial derivatives for u, then differentiate in time and use the already controlled lower time derivatives in the affine conormal terms; iterate spatial order. This paragraph states an implication, not an assumed completion of that estimate.

The theorem also does not give the tame no-loss dependence needed for arbitrary nonlinear iteration. Its constants in (11) depend on progressively higher time derivatives of the body. A nonlinear contraction or Nash–Moser argument needs an explicitly quantified dependence in a common spatial scale and compatible approximation of its data and sources.

## 5. Ward constraints must be imposed on the full force

Let Rbody epsilon denote the full spacetime infinitesimal gauge variation, including its temporal derivative, sigma component and relative PQ/messenger action. A physical tangent force with affine boundary terms must satisfy

\[
 \langle\mathcal J,R_{body}\varepsilon\rangle_{space\,time}=0
 \quad\text{for every allowed compact-time gauge parameter }\varepsilon.
 \tag{18}
\]

The pairing in (18) includes volume, independent sigma and affine conormal sources. In local notation it contains the boundary identity `n dot J_bulk−D_alpha J_Gamma^alpha+R_Sigma* J_Sigma=0`, in addition to the bulk identity. Projecting an arbitrary force onto the Coulomb slice does not prove (18).

Once the complementary temporal potential is reconstructed, the weak action identities give the subsidiary equations for the residual finite Gauss projections. Their homogeneous initial values propagate for a Ward-compatible force. The nine reference directions need not be the stabilizer of the moving body; their components can mix, so they must not simply be called nine conserved scalar constants without the actual subsidiary system.

The lift (13) is an analytical construction, not a new physical force. In applying it to a Ward-compatible full force, retain the bulk and boundary residuals it generates. The final solution must be tested against the full identity (18). Deleting the lift's compensating source terms would break the argument.

For the nonlinear reduced variational approximation there is one useful exact finite-dimensional fact. Choose complete reference spectral eigenspaces invariant under the compact reference stabilizer, eliminate the complementary temporal potential equivariantly, and retain the pulled-back topological one-form. The restricted Lagrangian then has the exact finite residual Noether identity. This can preserve the residual momentum map for invariant forcing. It neither makes the finite projection commute with moving natural conormals nor proves the required nonlinear high-order bounds.

For joint Einstein forcing a diffeomorphism Ward identity is needed as well. A spacetime function inserted into a gauge-invariant source need not supply a diffeomorphism-compatible source unless its external transformation and associated forces are also specified.

## 6. Two negative controls prevent false upgrades

First, on an interval let a reference scalar operator have Robin condition `u'(0)=beta0 u(0)`. A reference eigenfunction with nonzero endpoint value obeys this condition. If the actual condition becomes `u'(0)=beta(t)u(0)`, the same projected function has defect `(beta0−beta(t))u(0)`. Thus a fixed spectral subspace generally fails the moving operator condition even though all its members belong to the common H1 form domain. The proof above avoids this exact error by using the variational equation and time-jet corrections.

Second, an affine conormal functional h times trace(v) is not uniformly bounded in the bulk L2 norm. A collar test with unit boundary value and support width epsilon has L2 norm of order sqrt(epsilon). Therefore there is no uniform estimate of that functional by the bulk L2 norm. The V* lift, rather than a claimed H source bound, is essential.

These counterexamples refute shortcuts in a construction; they do not prove ill-posedness of the correctly augmented physical problem.

## 7. Relation to varying geometry and the remaining closure question

In the fixed-dimensional Einstein branch the physical normal variables

\[
 p_\mu=(g_5^2\lambda_e b)^{-1}F_{r\mu},
 \qquad S=(\lambda_e b)^{-1}D_rQ
 \tag{19}
\]

are favorable for the joint tangent equations. With the actual conormal equation differentiated before changing variables, its sigma-transported form is `epsilon delta p_mu=−Ad_U B_Sigma delta eta_mu`; the fixed messenger source gives `epsilon delta S=0`. No spurious delta-b conormal source remains. The unit Einstein energy flux has the common b^−1 weight with the sigma flux. These observations explain how a coupled gravity/scalar first-order energy may retain the same junction domain. They do not replace the positive-energy/gauge analysis of the gravitational sector or the spatial mapping checks in (17).

The present pass therefore closes a specific missing construction: a moving symmetric-form solver with actual compatible Galerkin time jets and a joint affine-source lift. Its hypotheses, rather than a generic appeal to self-adjointness, are the interface to the coupled tangent problem. What remains for a general smooth spacetime nonlinear theorem is the actual augmented elliptic/tame reconstruction and a nonlinear compatible approximation estimate in that scale, together with the full initial constraints. The separate stationary tangent and analytic-body results retain their own stronger or different scopes.

For context, [Dier and Ouhabaz, *Maximal Regularity for Non-Autonomous Second Order Cauchy Problems*](https://arxiv.org/abs/1311.1902), treats wave equations from time-dependent forms and applications to Robin conditions. Its hypotheses are not substituted for the proof above, especially the gyroscopic map and independent boundary components. [Kreiss, Reula, Sarbach and Winicour](https://arxiv.org/abs/0807.3207) establish a quasilinear boundary theorem for a specified symmetric-hyperbolic reduction; that theorem cannot be invoked here before checking its exact boundary class.
