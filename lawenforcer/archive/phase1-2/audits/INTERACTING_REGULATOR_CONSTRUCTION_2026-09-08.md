# A paired BV heat construction and a necessary interacting counterterm

8 September 2026. New successor to [the common auxiliary regulator](QUANTUM_REGULATOR_NEXT_2026-09-08.md), preserving all previous files and the selected S2. [Checker](INTERACTING_REGULATOR_CONSTRUCTION_2026-09-08_CHECKS.py); [result](INTERACTING_REGULATOR_CONSTRUCTION_2026-09-08_RESULT.json).

**Results.** The stationary SM gauge/sigma sector admits an explicit closed minimal free BV complex, a compatible odd pairing and a full-tower heat propagator homotopy with the correct positive Euclidean boson covariance. This supplies a conditional scale-transport identity for interacting master-equation defects, rather than another background Ward identity. Separately, an actual interacting one-loop calculation in the retained 312-coefficient sector forces a new degree-twenty potential counterterm. The original degree-twelve selector and existing finite S2 parameters cannot absorb it while retaining the selected flat coefficient metric. These results construct useful parts of an interacting regulator and identify one required extension, but do not constitute the complete anomaly-free quantum theory or a UV completion.

## 1. Actual reference complex and physical propagators

Use the existing flat stationary reference on the auxiliary compact Euclidean base S1_beta times T3. Keep positive b=1, fixed s=alpha=1, actual independent junction gauge values, sigma target and source/trace domains. The construction is local around this reference, not around an arbitrary off-shell background. At the reference the full action is stationary and its internal SM gauge Hessian has the Noether kernel needed below.

Let d=d_theta be the actual closed graph map from [INTERACTING_DOMAIN_RESIDUE](INTERACTING_DOMAIN_RESIDUE_2026-09-07.md), equations (8)-(9):

    d f=(D_r f,C gamma_J f),
    Dom d: the geometric endpoint reductions only,
    Dom d^dagger: P_allow(n rho v+C^dagger eta)=0 at J,
                 P_allow(n rho v)=0 at far endpoints.

No independent zero-normal/zero-sigma row is substituted. Set A0=d^dagger d, A1=d d^dagger. For a base covector p the actual linearized gauge map and Feynman operators are

    R c=(i p_mu c,d c),          L0=p^2+A0,
    L1=diag_mu(p^2+A0) direct_sum (p^2+A1+V_h),                 (1)

where V_h=m_h^2 Pi_h is the primitive selector's mass on the neutral harmonic Wilson scalar, m_h^2=kappa sin^2(theta*)/L0_length^2. Here L0_length denotes the physical long length; the operator named L0 in (1) is the ghost Laplacian. The neutral harmonic projector obeys Pi_h d=0. Thus

    R^dagger R=L0,       L1 R=R L0,
    E=L1-RR^dagger,      E R=0,      R^dagger E=0.              (2)

E is the physical gauge-invariant quadratic Hessian in this sector, including the neutral selector mass. It is not the positive auxiliary regulator of the preceding note. The source of (2) is the actual stationary action and joint domain, not a formal replacement of every interacting derivative by a nilpotent de Rham differential.

The closed realization can be verified by the complete singular decomposition of d and the Fourier basis on the compact base. Each positive graph singular value sigma gives R=(p,sigma) in a real orthonormal gradient basis, after isolating the three independent transverse base-vector directions. On its two-component plane, E=(p^2+sigma^2)I-RR^T. The remaining transverse components are scalar positive blocks. The graph kernels and harmonic base modes are retained explicitly. This decomposition proves operator/domain identities, not just their sampled matrix approximations. It also shows where the Wilson mass may be added without violating (2).

As an immediate physical check, the Feynman propagators G_i,epsilon=L_i^-1 exp(-epsilon L_i) on complementary spaces satisfy

    G1,epsilon R=R G0,epsilon,
    R^dagger G1,epsilon R=exp(-epsilon L0)(1-Pi0).             (3)

These are linear **quantum contraction** identities with fixed background. They are stronger than transporting a background and cutoff simultaneously, but remain linearized identities. Scalar and gauge zero modes are not assigned fake inverses. The finite checker verifies the graph partner version of (3), including the physical Wilson mass, using the actual Card form and sigma rows.

## 2. Minimal BV differential, pairing and the heat homotopy

Use real field coordinates (c,a,a*,c*) of parities (1,0,1,0), where a comprises the base gauge field and augmented normal/sigma fluctuation. In units of the supplied L0_length, and with dual coordinates rescaled by the corresponding fixed units, define the minimal free cochain operator

    Q(c,a,a*,c*)=(0,Rc,Ea,-R^dagger a*).                      (4)

Equation (2) gives Q^2=0. Close this complex using the spectral domain just described. Its odd cotangent pairing has nonzero blocks

    Omega(c,c*)=-I,       Omega(a,a*)=+I,
    Omega(c*,c)=+I,       Omega(a*,a)=-I.                     (5)

Pairing integration uses the physical bulk weights and sigma metric, and dual fields have their dual weights. These signs are specified, rather than identifying an arbitrary Hilbert homotopy with a BV propagator. With Ppar the diagonal parity sign, direct block multiplication gives

    Q^T Omega+Ppar Omega Q=0.                                (6)

The transpose here is the real bilinear transpose, including integration by parts with the actual paired domains. A complex Fourier presentation pairs p with -p; it must not silently replace this pairing by a same-p Hermitian pairing. The real singular basis used in the checker avoids that ambiguity.

Take the compatible Hilbert adjoint Q^dagger and

    H=QQ^dagger+Q^dagger Q
     =diag(L0, E^2+RR^dagger, E^2+RR^dagger, L0),
    K_t=exp(-t H),
    h_(epsilon,T)=Q^dagger integral_epsilon^T K_t dt.           (7)

These formulas use dimensionless operators after the stated fixed-unit rescaling. In particular H is a **mixed-order auxiliary BV Laplacian**: transverse E^2 is fourth order, while longitudinal/ghost blocks are second order. H is not the physical Hessian E, and it is not asserted to equal the earlier all-sector auxiliary P. It is a new correlated regulator on this specified minimal BV sector. Both antifield blocks have the same operators as their paired fields, so H J=J H^T, where J=Omega^-1. Consequently the two paired heat kernels intertwine the odd pairing; K_t is not a symplectic change of field variables.

The spectral theorem now proves the exact full-tower homotopy

    Q h_(epsilon,T)+h_(epsilon,T) Q=K_epsilon-K_T.             (8)

For T tending to infinity, K_T tends to the finite harmonic projector Pi; the residual fields are retained in Pi. On compact smooth parameter charts the original counting bound N_A(E)<=C(1+E)^(1/2), combined with base Fourier counting, implies N_H(E)<=C'(1+E)^(5/2). Fourth-order transverse directions have a smaller exponent; they do not invalidate this upper bound. Every K_t and every fixed differential-order heat insertion is trace class for t>0. Propagator kernels between strictly positive heat times smooth the actual bulk and finite sigma components together.

The BV contraction tensor is

    P_(epsilon,T)=h_(epsilon,T) J.                            (9)

It is graded symmetric. This follows directly from the blocks: the ghost-antifield entries have opposite real transposes, while the physical a-a block is symmetric. The checker verifies this identity as well as (6) and (8). Its sign has a physical test: on a transverse E=e>0 line,

    P_aa=(exp(-epsilon e^2)-exp(-T e^2))/e,

which is positive and tends to +e^-1 when the cutoffs are removed. Using the opposite overall sign in (5) without changing the contraction convention would instead give a negative Euclidean covariance. That convention is rejected here. For the unpaired scalar BV blocks the same test applies. The gauge-fixed bosonic inverse supplied by this minimal homotopy is the transverse/Landau complementary inverse; it is not secretly the longitudinal Feynman inverse in (3). Their free Ward structures agree, but a change of gauge in a physical amplitude still requires the full quantum identities.

## 3. What the interacting scale identity does and does not construct

The classical internal SM differential is the actual one:

    s A=D_A c,   s c=-[c,c]/2,   s U=-c_J U,
    s Psi=-rho(c)Psi,

with independent allowed junction values and sigma dressing. The coefficient coordinates and b are SM singlets. The source maps, dressed K/B and the complete fermion trace transform together, so this differential preserves the actual kinematic trace and geometric reduction constraints. The nonlinear Noether identity is S_,ij R^j+S_,j R^j_,i=0. Its second term must be retained off shell. Gauge fixing does not make every nonlinear transformation preserve an independently frozen strong Robin row; propagators use the reference domain and the action supplies the nonlinear boundary vertices.

With the cotangent antifield terms generated by these transformations, gauge invariance of S2 and the Jacobi identity give the **formal classical** internal SM master equation. This statement includes boundary currents because it uses invariance of the whole action. It is neither a determinant/Pfaffian measure theorem nor a replacement for the PQ/diffeomorphism/Lorentz sectors. Nonminimal antighost/multiplier pairs may be added as the usual contractible pairs, with compatible dual heat blocks; they do not add physical carriers.

Let partial_P denote the graded contraction operator associated with (9), including one-half for a symmetric boson pair. Let Delta_t be the odd contraction associated with K_t J, and take the Euclidean interaction convention I=-S_int. The induced free cochain differential on functionals is denoted Q_fun. With these conventions,

    [Q_fun,partial_P]=Delta_epsilon-Delta_T,
    (Q_fun+hbar Delta_T) exp(hbar partial_P)
       =exp(hbar partial_P)(Q_fun+hbar Delta_epsilon).         (10)

This is an algebraic consequence of (8), cyclicity and the graded-symmetric kernel; it is not inferred just from Hilbert self-adjointness. The sign is visible already in one scalar BV pair: Q_fun=e a partial_a*, Delta_t=-k_t partial_a partial_a*, and partial_P=P_aa partial_a^2/2 give exactly the first identity in (10). Define finite-scale effective interactions by

    exp(I_T/hbar)=exp(hbar partial_P) exp(I_epsilon/hbar).     (11)

Then (10) transports a vanishing master-equation defect at epsilon to a vanishing defect at T. Equally, it transports a nonzero defect; it does not make one disappear. At positive cutoffs these are well-defined finite-order contraction identities for smooth polynomial/test-function insertions in the constructed sector, and then formal power series in the analytic interactions near a bounded reference chart. Compactness and smoothing control individual finite diagrams. No convergence of the all-order perturbation series is asserted.

This is the heat/BV scale relation used in [Costello, sections 10.2-10.3](https://arxiv.org/pdf/0706.1533). That paper's general renormalization construction is formulated for smooth bundles over a compact manifold and local functionals. S2 has augmented graph-boundary states, source traces and graph-nonlocal Wilson interactions. Its general existence/anomaly conclusions therefore cannot simply be imported. Equations (1)-(10) supply the needed fixed-reference graph facts for the named sector; they do not verify the full all-sector cyclic elliptic complex, interacting counterterms and phases assumed by a completed quantum theory.

## 4. A necessary one-loop counterterm from the actual 312 fields

The coefficient sector already retained in S2 supplies a decisive interacting calculation without a speculative graviton contour. At constant b=1 its canonical coordinates are phi=M_F c, with flat dimension d=312, and its selected potential is

    V_C(c)=m_C^2 M_F^2 P(c)/(2 D_*),
    P(c)=product_(g=1)^6 ||c-c_g||^2,
    D_*=product_(g!=*) ||c_*-c_g||^2.                         (12)

The accepted target overrides are retained, not the raw quark Card. There are exactly six distinct deck/CP targets. An exact witness is the accepted lambda_d matrix: its real nonzero (1,2) entry picks the deck phase omega^k, while its imaginary nonzero (1,3) entry distinguishes CP at each fixed phase. Thus no two of the six points coincide. The checker reconstructs all 23 matrices in orthonormal real Frobenius coordinates, including logarithmic kinetic coordinates, and confirms dimension 312 and six separated targets. Its floating D_*=161.0536539750191 is a diagnostic; the symbolic result below uses the exact specified target.

For a constant background c, the physical scalar fluctuation mass matrix is

    X(c)=M_F^-2 Hess_c V_C
        =m_C^2 Hess_c P/(2D_*).                              (13)

It equals m_C^2 I_312 at c_*. The Euclidean one-loop bosonic determinant has logarithmic divergence

    Gamma_c,log/V4
       =-Tr[X(c)^2] log(Lambda_phys^2/mu^2)/(64 pi^2).          (14)

This follows directly by expanding exp(-tX)=I-tX+t^2 X^2/2+... in the four-dimensional heat integral -Tr integral dt exp(-tP)/(2t). It agrees with the flat scalar coefficient in [Vassilevich, section 4](https://arxiv.org/pdf/hep-th/0306138). These coefficient fields live on the four-dimensional base itself and have no internal graph tower; the base is closed, so this use of the ordinary scalar heat coefficient has no unverified graph-boundary hypothesis.

Equation (14) is also the logarithmic coefficient with the compatible fourth-order BV heat cutoff: its physical scalar propagator has high-momentum multiplier exp[-epsilon L0_length^4 p^4]. Consequently Lambda_phys=epsilon^-1/4/L0_length for this scalar block. The universal logarithm follows from the two-insertion bubble integral; changing a smooth cutoff profile changes powers and finite parts, not the coefficient of integral dp/p. One must not identify epsilon^-1/2/L0_length with this scalar momentum cutoff. The ghost/longitudinal blocks in (7) have a different, correlated momentum profile. There is one common heat parameter, not an unsupported assertion that every block has the same differential order.

Write r=||c||. Since P=r^12+lower degrees, its leading Hessian has radial eigenvalue 132 r^10 and 311 transverse eigenvalues 12 r^10. Therefore

    Tr X^2 = (m_C^4/(4D_*^2)) [132^2+311*12^2] r^20
                 +lower degrees
           =15552 m_C^4 r^20/D_*^2+lower degrees,             (15)

and the leading term in (14) is

    -243 m_C^4 r^20 log(Lambda_phys^2/mu^2)/(pi^2 D_*^2).      (16)

At the target, (14) instead gives the familiar retained 312-real-field term -312 m_C^4 log(Lambda_phys^2/mu^2)/(64 pi^2). It must not be confused with a second graph tower or counted again as fermion endpoint species.

This calculation isolates the m_C^4 contribution at leading order in inverse Planck mass. Other SM fields have no m_C in their quadratic operators on vanishing fermion and gauge backgrounds; scalar-radion/metric mixing enters the inverse-Planck expansion and does not remove this necessary leading coefficient. It is not a claim that the complete quantum vacuum has been evaluated on a flat off-shell background. It is a required local ultraviolet subtraction in its perturbative effective action.

## 5. Explicit prescription and precise obstruction

An allowed counterterm canceling (14) is

    U_ct,c = +Tr X(c)^2 log(Lambda_phys^2/mu^2)/(64 pi^2)
                   +a_c(mu) Tr X(c)^2.                      (17)

For a constant general b, replace X by X/b, since the Einstein coefficient metric is M_F^2/b and its potential is V_C/b^2. The potential counterterm therefore scales as b^-2. Its Jordan counterpart is a base scalar potential and preserves every graph natural row. It is invariant under the actual gauge group, and under the finite selector orbit; it is BRST closed. With this normalization its leading one-loop running is mu d a_c/dmu=1/(32 pi^2), treating the running of X itself at higher loop order. The finite value a_c(mu) is additional matching input, not determined by canceling the divergence.

No adjustment of m_C,M_F, the six targets or the existing finite S2 coefficients can cancel the degree-twenty term while preserving the fixed flat coefficient metric: variations of the original product potential have degree at most twelve. A nonlinear field redefinition can move some high-degree potential terms into derivative interactions by using the equations of motion, but then it generates a non-flat field-dependent scalar kinetic metric and further interactions outside the same finite S2 list. Thus the obstruction is to closure of that finite action/metric ansatz, not a basis-independent assertion that this particular monomial must appear in every parametrization. It is not a gauge anomaly and does not rule out an EFT or microscopic completion.

The concrete conditional continuation is to retain (17), choose its finite part by an explicit matching condition, and include it in both the coupled vacuum equations and the interacting BV calculation. Matching the potential value, gradient and Hessian at the reference can be done with corresponding finite lower-jet counterterms; it does not determine the remaining degree-twenty interactions. At the next orders the counterterm basis must be enlarged systematically. A minimal-subtraction value zero is a possible computational convention, not a physical UV boundary condition established here.

## 6. What is now constructed and what remains

Constructed here: the actual stationary SM gauge/sigma free BV differential; its closed domain, compatible odd pairing, graded-symmetric heat propagator and positive physical Gaussian sign; exact full-tower finite-scale homotopy and conditional master-defect transport; the first explicit coefficient-sector interacting counterterm outside the finite S2 potential ansatz. The checker passes **23** finite/exact controls. Its mesh verifies transcription of the actual d domain; the continuum and polynomial arguments above do the mathematical work.

Still necessary for a **complete interacting regulator**: extend the cyclic BV construction to the coupled PQ/profile/radion and gravitational constraints, fix a physical gravitational contour, supply all nonlinear vertices and measure terms on common domains, solve the interacting master equation including boundary counterterms, and determine the complete neutral Real/Pfaffian phase and large-transformation consistency. A positive Laplacian fixes no such phase. For a coupled quantum vacuum, (17) and its finite data must occur alongside all other sectors and finite-volume stress. For a UV completion, cutoff removal and microscopic selection remain separate questions. The construction of a kernel and transport identity is not a proof that those interacting solutions exist.
