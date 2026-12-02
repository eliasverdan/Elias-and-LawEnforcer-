# Full smooth tangent evolution at the stationary body

Date: 2026-09-08. This note assembles the stationary bosonic blocks proved in [FOUNDATION_EVOLUTION_BOSON](FOUNDATION_EVOLUTION_BOSON_2026-09-07.md), the complete gravitational/source calculation of [FOUNDATION_COUPLED_CONSTRAINTS](FOUNDATION_COUPLED_CONSTRAINTS_2026-09-08.md), and the smooth forced fermion theorem of [FOUNDATION_NONLINEAR_FERMION](FOUNDATION_NONLINEAR_FERMION_2026-09-08.md). The action is the selected leading two-derivative S2. The new point is to close the named full bosonic tangent hypothesis at this particular body and state the resulting smooth finite-Grassmann theorem, with all constraints retained. It is not a new proof that arbitrary moving-body graph evolution exists.

## 1. The fixed body and quadratic decoupling

Use the selected reference on R times T3: Einstein metric eta, b=1, c=c_star, a compatible constant sigma, flat graph connection with the selected generic Wilson value, relative PQ connection zero, the actual real sourced messenger profile Q_star(r), and zero odd body. No source self energy or endpoint action is omitted.

The static matter functional at each base point includes the radial energy, masses, endpoint sources, Wilson potential and the declared scalar counterterm. It has

\[
 U_{\rm tot}(Q_\star,b_\star,c_\star,A_\star,\Sigma_\star)=0,
 \qquad dU_{\rm tot}|_\star=0 .
 \tag{1}
\]

The second equality is a full functional variation on the admitted graph form domain. The messenger normal terms cancel its actual endpoint sources. It is not a pointwise assertion that the five-dimensional stress vanishes.

All body base derivatives and base curvatures vanish. Therefore, after varying the complete reduced action and then evaluating at the body, its integrated four-dimensional bosonic stress has

\[
 \delta T_{\mu\nu}^{\rm bos}
    =-\delta g_{\mu\nu}U_{\rm tot}
       -\eta_{\mu\nu}\delta U_{\rm tot}=0 .
 \tag{2}
\]

The Einstein-frame kinetic terms likewise have no quadratic metric–matter mixing at a background with zero base derivatives. Hence the first-order harmonic metric equation is the free linearized Einstein equation with its supplied external stress. The matter tangent operator retains all its internal and boundary mixing but has prescribed flat base metric. This decoupling fails on a general evolving body and is not used there.

The mixed PQ–colour term begins at cubic fluctuation order because both B_star and the colour curvature vanish. It contributes known higher-degree sources; it has no quadratic kinetic or stiffness term at this body.

## 2. One actual matter operator

Retain the completed stationary R_xi gauge with its original full sigma variables and actual graph ghost domains. The Hilbert space is the finite sum of the physical weighted bulk spaces and independent finite boundary coordinates over T3. A covariant gauge has unphysical coordinates; a positive auxiliary component norm used for its linear evolution is not a claim that the unreduced gravitational or gauge action is positive in every coordinate.

The gauge/normal/sigma part is built from the actual closed graph differential d and its adjoint: d†d and dd† carry the coupled Robin and joint normal–sigma conditions. The fourteen geometric restrictions and eighteen sigma coordinates have their existing counts. No extra normal condition from unitary sigma gauge is added.

The relative PQ vector/ghost sector has its Dirichlet operator; its physical normal/phase block has the sourced profile-dependent factorization. In the real messenger/radion sector the full static Hessian is the already derived form

\[
 \mathfrak q(\beta,q)
  =a(q-\beta v'_b,q-\beta v'_b)
                +\tfrac32M^2m_r^2\beta^2,\qquad
 a(z,z)=\int_0^1
       \left(L_0^{-1}|z_r|^2+L_0m^2|z|^2\right)dr .
 \tag{3}
\]

Its kinetic metric is diag(3M²/2,L0 I). The coupled natural normal equation follows from this form; q is not assigned a separate false Neumann condition. The coefficient Hessian and the Wilson Hessian add their supplied nonnegative blocks. The Wilson Hessian is an interval-integral operator with smooth kernel at the stationary connection, local in the base.

These form realizations give a fixed nonnegative self-adjoint spatial matter operator A on the weighted Hilbert space H. It includes the positive base Laplacian. Fixed massless modes are retained. On smooth data its elliptic graph regularity has the form

\[
 \|u\|_{\mathcal H^{k+2}}
 \le C_k\left(\|A_{\max}u\|_{\mathcal H^k}
       +\|u\|_{\mathcal H^0}
       +\|\mathcal C u\|_{\mathcal B_k}\right).
 \tag{4}
\]

Here H-caligraphic denotes ordinary bulk and augmented boundary Sobolev regularity in the actual product system. The trace norm B_k contains the prescribed essential/normal row regularities; it is not a bulk delta norm. To obtain (4), apply the base Fourier decomposition, the interval equations for d†d and dd† with their paired endpoint rows, and the scalar Robin equations. The finite boundary equation has the same base principal Laplacian. The fixed smooth profile couplings and Wilson integral are lower-order or finite-rank internal maps. Iterating the interval equations recovers normal derivatives. This argument is specific to the stated stationary operators.

## 3. A convergent wave solver and the smooth corner hierarchy

For the homogeneous domain the solution is the spectral formula

\[
 u(t)=C_A(t)u_0+S_A(t)u_1+
                   \int_0^t S_A(t-s)f(s)\,ds,
 \quad C_A(t)=\cos(t\sqrt A),\quad
 S_A(t)=\frac{\sin(t\sqrt A)}{\sqrt A}.
 \tag{5}
\]

At spectral value zero, S_A(t)=t. Thus no inverse of a physical zero eigenvalue is required for time evolution. The formula gives an energy solution in C(V) with velocity in C(H), where V=D((A+1)^{1/2}). The underlying abstract wave construction is also treated in [Gesztesy, Goldstein, Holden and Teschl](https://arxiv.org/abs/1012.4927); the actual graph operator and domain above come from this programme.

Smooth forcing does not have to lie in every power domain D(A^j). Instead impose the correct initial recursion, after subtracting the boundary lift below:

\[
 u_{j+2}=f^{(j)}(0)-A_{\max}u_j,\qquad
                         \mathcal C u_j=0,\qquad j\ge0 .
 \tag{6}
\]

The initial fields and forcing are smooth in their physical bulk/boundary variables, and every recursively obtained u_j is smooth with the actual homogeneous rows. In particular u_j is in D(A). For each j, apply (5) to the forcing f^{(j)} with initial pair (u_j,u_{j+1}). Difference quotients, (6) and uniqueness identify these solutions as the successive time derivatives of u. Consequently u is C-infinity in time with values in V and all its time derivatives have H-valued derivatives.

The equation Au=f-u_tt then gives C-infinity time dependence in D(A). Repeated use of (4), first on u and then its time derivatives, gives arbitrary spatial and boundary regularity. At each step the right side is controlled by the already obtained regularity of u_tt and the smooth physical forcing. This is a smooth proof; it uses no analyticity or time-Taylor identity theorem.

Smooth dependence holds in the compatible Frechet topology: each output seminorm is bounded by finitely many input and source seminorms on a finite time interval. This does not assert a uniform no-loss estimate for arbitrary rough boundary forcing.

## 4. Natural source rows and the physical source conditions

For an affine essential or normal source use the smooth collar lift of the actual stationary row system. Disjoint endpoint collars prescribe its zero and first jets. The joint normal–sigma row is handled with its finite sigma coordinate retained. The coupled radion/amplitude form (3) is handled jointly. After a lift L_j of the prescribed boundary rows, the homogeneous-domain equation has forcing

\[
 f_{\rm hom}=f-\partial_t^2 L_j-A_{\max}L_j .
 \tag{7}
\]

All known metric/scalar or lower-Grassmann terms in an affine row belong in its supplied source, with the actual kinetic factors. Two time derivatives of a lift are included in (7). One cannot infer an arbitrary-order no-loss boundary norm from the existence of a smooth lift.

Use all components of the gauge, messenger and sigma source tuple in the weak linearized Ward identity. Boundary source pairings are tested with the genuine allowed gauge parameters. With compatible initial gauge and Gauss constraints, this identity makes the gauge subsidiary equation homogeneous on the actual ghost domain. Its zero data imply that the auxiliary gauge solution is a physical forced solution.

For gravity, use the full integrated stress source. At this stationary body the diffeomorphism Ward identity reduces to ordinary conservation of that total source, because the ordinary scalar and covariant base field gradients vanish. In harmonic gauge,

\[
 \Box\overline h_{\mu\nu}=-2M^{-2}T_{\mu\nu}^{\rm source},
 \qquad
 \Box(\partial^\mu\overline h_{\mu\nu})=0 .
 \tag{8}
\]

Initial harmonic and linearized Einstein constraints give zero subsidiary data. A componentwise positive wave energy for h is an estimate for the harmonic PDE, not a positive-definite physical DeWitt kinetic metric.

The compact constraints remain substantive. At generic Wilson angle the actual Gauss complement inverse has nine constant-base kernel projections; the relative PQ factor has none. The flat T3 Einstein constraint range has the four previously displayed mean conditions. Sources and initial coefficients must satisfy these range tests. Spectral value zero in (5) is harmless for propagation but cannot be assigned an inverse in an elliptic initial constraint solve.

## 5. Closed stationary-body BT and finite odd completion

**Stationary BT theorem.** On the exact body of section 1, the full bosonic body-linearized S2 equations in the specified harmonic/completed stationary gauge have a unique smooth solution for smooth initial data and bulk, sigma and natural boundary sources satisfying the full linearized initial constraints, weak source Ward identities and every equation-generated initial corner. The solution depends continuously in the smooth compatible topology on those data on every finite body time slab. Gauge constraints propagate as above.

This theorem combines actual fixed graph operators, a convergent solver, smooth affine lifts and subsidiaries. It is stronger than a conditional comparison between assumed solutions. It specializes the named BT requirement from the preceding pass; it does not establish BT at every admitted evolving body.

Apply the finite-odd induction from the preceding fermion note with this now supplied BT. For any fixed finite Grassmann algebra, every new even degree uses the stationary bosonic tangent operator and every new odd degree uses the stationary body Dirac operator. All corrections to coefficients, source maps and conormals are known lower-degree forcing. The full expanded Ward identity supplies the source identities once lower equations hold.

**Smooth finite-Grassmann consequence.** Complete smooth initial Grassmann coefficients with this stationary ordinary body, satisfying the full initial superconstraints and corner hierarchy, have a unique smooth S2 solution in the stated gauge. No analytic extension is required. The ordinary body remains stationary, although its nilpotent fields may depend on space and time. This does not permit arbitrary untested odd data on a compact slice or assert that every formal coefficient jet is realizable. The earlier two-generator solution remains an explicit nonempty example in every larger finite algebra.

The existence of an infinite-dimensional ordinary smooth sector is a separate result in the companion constraint note. A theorem in that invariant sector and stationary BT still do not produce the common smooth nonlinear graph solution map or its tangent solver along an arbitrary moving body.
