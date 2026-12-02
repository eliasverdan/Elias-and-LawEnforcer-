# Spinor localization and the coupled vacuum

7 September 2026. Registered in SPINOR_COUPLED_VACUUM_2026-09-07_REGISTRATION. This note supplies a complete positive twisted-spinor realization on the previously chosen metric chart, derives its retained graph operator and multiplicities, and identifies which vacuum data cannot follow from the old Card. It does not identify this new realization with the original indefinite geometric Dirac operator.

## 1. A principal-symbol obstruction precedes the spectral calculation

The determinant-one Lorentzian metric shape space has DeWitt signature (6,3); adding the determinant direction at lambda=-1/2 gives (6,4), as recorded in Gate 587. A geometric Dirac square has scalar principal symbol G^{AB}xi_A xi_B I. On a coordinate patch choose a covector with negative norm and compactly supported sections psi_n=chi exp(i n xi.z)s. Its quadratic form has leading term n^2 integral |chi|^2 G^{-1}(xi,xi)|s|^2, which is negative for a sufficiently small patch and large n. Smooth bounded-on-that-patch zeroth-order potentials and changes of positive density cannot change this conclusion.

Consequently this same square cannot be the nonnegative square of a Hilbert-self-adjoint Dirac operator on a domain containing the compactly supported core. A similarity transformation cannot change its scalar principal symbol. Even replacing it by D-dagger D does not produce a strongly elliptic Dirac square: at a nonzero null covector, c(xi)^2=0 and c(xi) is singular, so c(xi)-dagger c(xi) is singular. This is a local obstruction, independent of a conjecture about the global spinor Plancherel spectrum.

It leaves a Krein/hyperbolic propagation problem possible, but rules out importing positive elliptic heat estimates into that problem unchanged. A positive physical localization therefore requires a changed principal symbol or a constrained propagation construction. The following explicitly selects the former on the foliation chart of COUPLED_ACTION_REDUCTION. It is not a proof that this selection follows from SL(4,R) symmetry.

## 2. An explicit twisted-spinor operator with one retained state

Use the nine real metric coordinates z=(S,beta), the supplied Euclidean coordinate metric, and normalized density

w(z)=pi^(-9/2) exp(-|z|^2).

Let E=Lambda* C^9, of complex rank 512. Exterior multiplication e_i and contraction i_i obey {e_i,i_j}=delta_ij and {e_i,e_j}={i_i,i_j}=0. Write N_E=sum e_i i_i and Gamma_E=(-1)^N_E. On polynomial forms in L2(w dz,E) set

B_w=sum_i [e_i partial_i+i_i(-partial_i+2z_i)].              (1)

Here partial_i-dagger=-partial_i+2z_i in the chosen measure. Multiplication by u0=sqrt(w) maps this Hilbert space unitarily to flat L2 and sends (1) to

B=sum_i [(e_i-i_i)partial_i+(e_i+i_i)z_i].
B^2=-Delta+|z|^2-9+2N_E,
B_w^2=L_w+2N_E,  L_w=-Delta+2z.partial.                    (2)

This is the finite-dimensional Bott-Dirac construction; the underlying index-one elliptic operator is discussed by [Higson, Kasparov and Trout](https://doi.org/10.1006/aima.1997.1706). Equations (1)-(2) fix all conventions here and give a direct proof using the ordinary Hermite basis.

The finite Hermite/form span decomposes into finite invariant energy shells indexed by k=|n|+p, where p is form degree. On shell k, B^2=2k. Taking the direct sum of these finite Hermitian blocks proves essential self-adjointness on this core, compact resolvent, and

ker B_w=span{1 tensor vacuum_form},  gap(B_w^2)=2.           (3)

The zero mode has Gamma_E=+1 and norm one. This is a spinor calculation, not a scalar kernel assigned to sixteen spin components. The Clifford matrices alpha_i=i(e_i-i_i) and beta_i=e_i+i_i are Hermitian and generate complex Cl_18. Thus the standard linear oscillator ansatz with nine anticommuting momentum and nine anticommuting mass matrices requires dimension at least 2^9=512. In particular that ansatz cannot fit into one untwisted rank-16 Spin(9) module. Under the physical nine-dimensional Clifford action, E is a reducible twisted module with 32 rank-16 summands. All its components are Grassmann fields when used for physical spacetime fermions; form degree is not particle statistics.

This minimal-rank statement concerns this anticommuting linear oscillator ansatz. It is not an exclusion of every other localized Dirac operator, topology or boundary condition. The new twists, foliation, Euclidean principal symbol and confining mass profile are supplied physical choices.

## 3. Exact product domain, Real structure and interactions

Let D_G be a selected self-adjoint graph Dirac operator, including its augmented positive endpoint Hilbert spaces. For the current neutral completion its grading and Real involution are explicitly constructed in NEUTRAL_DOMAIN_COMPLETION. On the tensor product define

D_epsilon=D_G tensor Gamma_E+epsilon^-1 I tensor B_w.       (4)

The domain is the closure of the tensor core in the first-order graph norm, equivalently the form domain of A=D_G^2 tensor I+epsilon^-2 I tensor B_w^2, or Dom(A^(1/2)). In a joint spectral expansion it requires sum (lambda_G^2+2k/epsilon^2)|c_(G,k)|^2<infinity. Dom(D_epsilon^2) instead requires the square of that weight. Confusing these domains would incorrectly restrict the self-adjoint first-order realization. Boundary source/complement relations and their positive kinetic states are tensored with E; the transverse operator acts identically on those endpoint states. The grading Gamma_E preserves these relations. Dropping E from boundary states would spoil (4).

The two terms in (4) anticommute, and

D_epsilon^2=D_G^2 tensor I+epsilon^-2 I tensor B_w^2.
J psi=psi tensor 1 tensor vacuum_form,
D_epsilon J=J D_G.                                        (5)

Thus every physical graph state is retained exactly once. At positive regulator mu,

||(D_epsilon^2+mu^2)^-1-J(D_G^2+mu^2)^-1 J-dagger||
 <= (2/epsilon^2+mu^2)^-1.                                (6)

The corresponding first-order resolvent error at i mu is at most (2/epsilon^2+mu^2)^(-1/2). These follow by direct diagonalization of B_w^2 and include all omitted states, not a transverse mesh.

Complex conjugation K_E commutes with B_w and Gamma_E. If the graph antiunitary obeys J_G D_G=s D_G J_G, s=+1 or -1, use J_total=J_G tensor Gamma_E^((1-s)/2) K_E. It then has the same sign s with D_epsilon and the same square as J_G. If the graph is graded, Gamma_total=Gamma_G tensor Gamma_E anticommutes with (4). Domain invariance, including the conjugate cap, is required; these formulas do not supply missing global graph representations.

Attach (1) to the common weighted scalar/gauge action of the preceding pass, with all gauge, Yukawa and boundary coefficients independent of z and acting as the identity on E. Constant retained bosonic profiles and psi_G tensor vacuum_form then close the classical matter equations. A bilinear source carries the constant profile, and e_i/i_i change form degree, giving zero transverse current between two vacuum_form states. Hence the discarded gauge components are not sourced by retained fermions in this specified action. With flat measure and Gaussian physical fields that source would instead carry u0^2 and closure would fail. Nonconstant twists, general E-valued Yukawas, a dynamical weight, or graph boundary data that depend on z reopen the heavy Schur terms.

The transverse zero is stable under bounded self-adjoint Gamma_E-odd perturbations V with ||V||<sqrt(2)/2: spectral isolation leaves exactly one state in the central gap, and odd symmetry pins its eigenvalue to zero. The remaining spectrum has distance at least sqrt(2)-||V|| from zero. Adding a small scalar multiple of I, which is not odd, moves the zero immediately. A microscopic rule forcing only the odd class has not been derived from the old graph symmetries.

## 4. Ordinary heat multiplicities and an omitted-mode bound

The exact ordinary trace is

K_B(u)=Tr exp(-u B_w^2)=coth(u)^9,
g_k=sum_(j=0,min(9,k)) binomial(9,j) binomial(k-j+8,8),
K_B(u)=sum_(k>=0) g_k exp(-2ku).                           (7)

The graded trace is one, but it is an index and cannot replace (7) in a physical fermion determinant. Each positive shell has equal Gamma_E-even and odd dimensions and B eigenvalues +/-sqrt(2k), with total multiplicity g_k. The physical ordinary heat remains order u^-9; combined with graph and base it has the previously identified total growth t^-23/2. At low energy K_B tends to one. Confinement has not restored the compact fourteen-dimensional ultraviolet trace.

A full weighted gauge-field extension has further heavy fields as well. In the weighted de Rham complex on R9, the scalar operator is L_w and the one-form operator is L_w+2 on each of nine components. Thus K_N,0=(1-exp(-2u))^-9 and K_N,1=9 exp(-2u)K_N,0. The nine transverse gauge components have no zero mode; their lowest squared mass is 2/epsilon^2. In a product gauge complex the base/graph gauge determinant is multiplied by K_N,0 and these nine additional scalar-type gauge components contribute K_N,1 times the base/graph zero-form trace. Boundary Goldstones are tensored with the scalar transverse space. This follows directly from the degree-one part of (2) and the product de Rham differential. Omitting these fields while claiming a complete higher-dimensional Yang-Mills action would be an error. They decouple from the retained classical equations but contribute heavy local gravitational/gauge matching above their threshold. The operator choices here are not supersymmetric: the fermion ordinary trace coth(u)^9 does not cancel these bosonic traces by an index identity.

For a circle benchmark with the same Dirac normalization as METRIC_GRAPH_MATCHING, let b=L/epsilon and a=b sqrt(2). The omitted relative Wilson potential has the rigorous bound

|Delta V_omitted| <= 9/[8pi^2 L^4(1-exp(-a))]
                         sum_(k>=1) g_k exp(-a sqrt(k)).     (8)

It follows from that note's exact winding formula, the polynomial/exponential estimate, and the spectral masses m_k L=a sqrt(k). For a>=16,

sum_(k>=1) g_k exp(-a sqrt(k))
 <= C9 [exp(-a)+2 a^-18 Gamma(18,a)],
C9=512*9^8/8!.                                           (9)

Indeed g_k<=512(k+8)^8/8!<=C9 k^8, and x^8 exp(-a sqrt(x)) is decreasing on x>=1. The integral test gives (9). The incomplete gamma is the exact finite positive expression 17! exp(-a) sum_(j=0,17) a^j/j!. This conservative bound controls all transverse states. Equation (8) is a circle matching diagnostic; it is not a new determinant identity for the noncommuting Card. For the Card itself (6) applies, and the full matching action must carry its own vertices and local thresholds.

If confinement coordinates vary on spacetime, in a fixed flat Hilbert representation use u_(tau,a)=(tau/pi)^(9/4) exp[-tau|z-a|^2/2]. Its Berry connection vanishes in this real frame, but its complement norm is

<partial_mu u,Q partial^mu u>
 = tau |partial a|^2/2+9(partial tau)^2/(8tau^2).             (10)

This is the Born-Huang contribution of the ordinary base kinetic quadratic form. It does not disappear because the eigenvalue is zero. A first-order or moving-weight formulation must transform the horizontal connection and heavy Schur terms consistently; (10) alone is not the full squared varying Dirac operator. A potential for a and tau, and its gravitational stress, remain required to make confinement dynamical.

## 5. Radius dynamics and an explicit stationary vacuum

A mass-independent graph Card gives a dimensionless function W of its dimensionless couplings and Wilson angles. In a scale-free radius family with all these couplings held fixed, the Jordan-frame nonlocal energy is L^-4 W. This scaling assumption excludes independent fixed bulk masses and dimensional boundary coefficients; their L dependence must otherwise be differentiated explicitly.

For a five-dimensional Einstein term and interval radius L=L0 b, set M4^2=M5^3 L0. The four-dimensional Jordan coupling is F=M4^2 b. Transforming g_E=b g_J gives canonical radion

sigma=sqrt(3/2) M4 log b,
V_E,graph=L0^-4 b^-6 W(theta,c).                           (11)

With this term alone, a finite stationary radius requires W=0 as well as the angular/coefficient stationary equations. The radial curvature is then zero. A nonzero scale-free Casimir energy alone therefore cannot produce a strictly stable radius. A selected L in a determinant certificate is not a solved radion vacuum.

Local bulk cosmological and boundary-tension terms are additional allowed data. In Einstein frame they give A b^-1+B b^-2. For a stationary angular point theta0 with C=L0^-4 W(theta0)>0 and zero mixed angular derivative there, prescribe a vacuum density rho. The exact choices

A=2rho+4C,  B=-rho-5C                                    (12)

give b=1, V_E=rho and d V_E/d sigma=0. The physical radial mass is

m_sigma^2=(40C-4rho)/(3M4^2).                              (13)

It is positive for C>rho/10. The angular Hessian must independently be positive in its physical kinetic metric. This solves the radius/Einstein stationary equations for specified C, rho and tensions; it does not derive C's sign or the cosmological density from the graph.

For a general actual contribution V_g(r,theta), r=log b, put C=V_g(0,theta0), D=partial_r V_g and E=partial_r^2 V_g at the chosen angular stationary point. The matched tensions are A=2rho-2C-D and B=D-rho+C. The radial Hessian in r is -2rho+2C+3D+E. A mixed r/theta derivative remains, and the stability condition is the positive Schur complement of the full angular/radion Hessian. Treating a PQ transfer mass as radius-independent in one term and holding mL fixed in another would give incorrect D and E.

There is an explicit controlled scale-free vacuum example. A massless circle with periodic fields has real-boson Casimir coefficient -kappa f(theta), where kappa=3/(4pi^2 L0^4) and f(theta)=sum_(n>=1) cos(n theta)/n^5. Two neutral Dirac fields, one charge-two Dirac field and two charge-one complex scalars give

C(theta)=4kappa [2 zeta(5)-f(theta)+f(2theta)].              (14)

All Fourier harmonics are retained. The nontrivial interior minimum is theta=1.286564317909686, with C/(4kappa)=0.992727442349121 and C''/(4kappa)=3.32215796736. The checker uses convergent derivative series with omitted derivative and Hessian bounds below 1.82e-12 and 3.73e-8, respectively, and an independent polylogarithm evaluation. Equations (12)-(13) then give a locally stable constant-radius Minkowski example when rho=0. Its scalar zero modes and gauge fields are retained in the low-energy theory, and their infrared nonlocal terms are not discarded.

The spectrum in (14) is an explicitly chosen solvable benchmark, not the Card spectrum or a proposed extra PQ sector. It demonstrates that a stable coupled stationary solution can be calculated once physical input is fixed. Its fields must not be added to the unified graph particle count. The actual graph requires its own full W, kinetic metric, portal data and radius derivatives; no observed Higgs mass or flavour fit follows from (14).

The stationary solution is for the displayed four-dimensional radion-Einstein action. It is not a solution of all higher-dimensional warp/brane equations with the circle stress tensor: those require the spatial stress, junction conditions and the discarded metric fluctuations, as does the dynamical confining weight. The bulk and localized vacuum terms in (12) are specified coefficients of this reduced action. A fully backreacted metric-fibre or interval solution is not established by the reduced stationary equations alone.

## 6. Why the physical vacuum is not determined by the available data

First, adding any allowed finite boundary tension changes B without changing the flat graph operator or its determinant ratios at a fixed L. It changes radius stationarity and the Einstein curvature. A finite cosmological matching condition is independent of anomaly cancellation, PQ protection and graph spectra. This elementary freedom is consistent with the longstanding vacuum-adjustment problem discussed by [Weinberg](https://doi.org/10.1103/RevModPhys.61.1); no solution of that problem is asserted here.

Second, even the actual coefficient selector's prescribed masses and tadpoles do not determine its global vacuum. Let t(c)=product_g ||c-c_g||^2 and let V_C=A_C t, A_C>0, with the normalization of the preceding pass. The equally invariant and coercive potential

V_new=A_C t-a t^2+b t^3,  a,b>0,                          (15)

has the same value, gradient and Hessian at every Card target: t vanishes quadratically there, so t^2 starts at fourth order. If a^2>4 A_C b, it has a lower minimum at

t_+=(a+sqrt(a^2-3A_C b))/(3b),
V_new(t_+)=t_+^2(a-2b t_+)<0.                             (16)

The continuous coercive t takes every nonnegative value, so these lower configurations exist. Coefficients can put them in an arbitrarily small chosen positive t range while increasing higher interactions. This is an exact counterexample to inferring a global vacuum from matched quadratic jets. It is a freedom of the already admitted coefficient-scalar potential; it does not add a forbidden local five-dimensional Wilson potential.

Finally, the physical stationary equations in the two-derivative gravity theory are V_,I F-2V F_,I=0, and the positive Einstein-frame field metric is

G_E,IJ=M4^2 G_IJ/F+3M4^2 F_,I F_,J/(2F^2).               (17)

At a stationary point the physical scalar mass matrix is G_E^-1 Hess(M4^4 V/F^2). Light-field nonlocal determinants and all mixed blocks remain in the common matching prescription. Field-dependent curvature-squared terms add further scalar equations at order R^2. Constant R^2 and Euler coefficients do not change a four-dimensional maximally symmetric Einstein solution, but neither determine the missing vacuum terms. The displayed benchmark is flat, so those terms vanish in its stationary equations.

The new positive spinor realization and the explicit coupled-vacuum example close their stated construction problems. They also prove that the unchanged indefinite operator and the old finite Card do not, by themselves, select that realization or an observed coupled vacuum. A unique physical answer would require the missing propagation choice, localization dynamics, finite bulk/boundary gravity data and complete matched potential; assigning convenient values is a new model specification.
