# Fixed-action selector vacuum tadpole with the complete coupled scalar resolvent

8 September 2026. New successor to [the corrected primitive-selector soft photon calculation](SCALAR_PHOTON_COMPLETION_2026-09-08.md). Same selected S2, physical -Tr5 metric, joint scalar/sigma domain and fixed theta*=1 reference. No previous result or selected input is changed.

**[THM/COND]** The missing primitive-selector vacuum insertion is calculated for all charged and neutral massive electroweak scalar/sigma modes at all Euclidean momenta with every graph mode retained. Its actual coupled propagator produces a quadratic potential divergence; after one explicitly declared power subtraction its finite angular tadpole is

    L0⁴ V_selector,theta^ren = -0.002581970196 kappa.             (1)

This differs from the earlier soft-photon trace and depends on the physical sigma stiffness at nonzero momentum. A separate unpaired neutral Wilson-mode loop is also calculated below. A rigorous coefficient-box theorem and a numerical minimum give a strong stationarity-failure diagnostic for varying kappa alone in the specified retained one-loop subclass; a certified enclosure of all inherited coefficient integrals is still needed to turn that diagnostic into an exact-S2 numerical exclusion. These results do not select independent finite coefficients or exclude compensation by omitted sectors. Sections 1-4 derive the charged part first; section 5 completes the neutral massive part and removes the harmonic pole.

## 1. Actual fields and regulated insertion

Use b=alpha=s=1, c=c*, the stationary target w*=cos(theta*) and the local R4/zero-base-Poisson-image prescription. Keep L0 and kappa positive and free. The source, coefficient and PQ parameters remain those of the selected model. The physical generator norm gives h=sqrt(2) delta_theta/L0. The primitive potential is kappa L0^-4(w-w*)². In the three-complex-dimensional charged long frame, its ordered Hessian is

    H_w(r,t)=K for r>t, K† for r<t,
    K=(1/2)[[0,0,0],[0,0,-sin(theta*)],[0,0,-cos(theta*)]].       (2)

This Hilbert-Schmidt Volterra operator is not replaced by a finite-rank endpoint mass. Its scalar-mass insertion is T_theta=-2 kappa sin(theta*) L0^-2 H_w. Let A1 be the actual positive charged d d† operator including finite sigma states. For p=p_E L0 and the dimensionless A1,

    T(p)=Tr_complex[(p²+A1)^-1 H_w],
    V_selector,theta = -kappa sin(theta*)/(4pi² L0⁴)
                           integral_0^infinity dp p³ T(p).        (3)

The complex charged scalar has weight one; no extra real doubling is made. The minimally paired scalar determinant was already included in the gauge result. Equation (3) adds only its missing selector derivative, rather than another whole scalar determinant. The physical selector Hessian vanishes in this charged block at the target, but its fixed-action derivative does not. The external scalar momentum is zero because this is a vacuum tadpole, not a decay amplitude.

For clarity, first perform the convergent full graph trace at fixed p and regulate the remaining base momentum integral by p<=Lambda. This specifies the power-divergence coefficient quoted below. A different complete covariant regulator must be matched to the same renormalized local coefficient; power-divergence coefficients alone are not universal observables. The finite subtracted integral below is defined directly and has a proven absolute tail. No claim that this sector calculation establishes every nonlinear quantum gauge identity is needed or made.

## 2. Positive full-momentum Green function retaining sigma

Let J=(J_s,J_l)^T be the actual five-by-four charged junction embedding in the bulk isometric frame, with two short and three long components. It obeys J†J=I. Let B_c be the same positive rank-three four-dimensional sigma form as before. Let F be the rotated three-by-two allowed long far frame, P=FF† and N=I-P. On the long scalar fields, the far row is P v(1)=0, N v'(1)=0. At the near end write v'_s(0)=J_s a, v'_l(0)=J_l a. Eliminating the finite sigma component from the eigenvalue equation gives the exact joint row

    J_s† 4 v_s(0)+J_l† v_l(0)=B_c a/p².                       (4)

The finite state itself is determined by its own equation; it has not been set to zero. The forbidden near derivative is zero, as required by d†v belonging to the ghost form domain. The short far scalar value is zero. The factor 4 in (4) is the actual short density.

Define

    D_p(r)=sinh[p(1-r)] P/(p cosh p)
                       +cosh[p(1-r)] N/(p sinh p),
    M_p=4 tanh(p/4) J_s†J_s/p + J_l†D_p(0)J_l+B_c/p²,
    C_p=J_l M_p^-1 J_l†.                                      (5)

M_p is positive for every p>0. The long-long bulk block of the full resolvent is

    G_p(r,t)=cosh[p min(r,t)] D_p(max(r,t))
                                      -D_p(r) C_p D_p(t).       (6)

To derive it, take the first term as the near-Neumann, mixed-far Green function. A prescribed near derivative J_l a adds -D_p(r)J_l a; the short homogeneous solution gives v_s(0)=-tanh(p/4)J_s a/p. Substituting into (4) yields a=M_p^-1 J_l†D_p(t)f for a point source f, and hence (6). The derivative jump is -I, giving the correct positive -partial_r² inverse.

Unlike the zero-energy simplification, (5) retains the positive eigenvalues of B_c explicitly. It incorporates all the coupled bulk/sigma modes through an exact boundary-value solve. The checker independently solves the seven-variable hyperbolic ODE boundary system and agrees with (6), checks the mixed far rows and Hermitian reciprocity, and recovers the earlier zero-energy trace as p tends to zero. These are checks of the physical operator, not of an auxiliary regulator's natural boundary rows.

## 3. Exact trace and cancellation of all subleading power divergences

Write I_ab=integral_(r>t) d_a(r)d_b(t) dr dt, where D_p=d_P P+d_N N. Elementary hyperbolic integration gives

    I_PP=(1-sech p)²/(2p⁴),        I_NN=1/(2p⁴),
    I_PN=[1/2-sech p+p/(2cosh p sinh p)]/p⁴,
    I_NP=[1/2-p/(2cosh p sinh p)]/p⁴.                         (7)

The triangular integral of the first term in (6) yields

    T(p)=Re tr{[(1-tanh(p)/p)P+N]K†}/p²
              -2 Re tr{sum_ab I_ab P_a C_p P_b K†}.           (8)

In the actual geometry tr K=-cos(theta*)/2 and tr(PK†)=0. Moreover C_p has support only on the allowed long junction plane, whereas K's only nonzero column is the forbidden long-junction coset direction. Thus tr(C_p K†)=0 at **every** p, with the actual B_c, not merely asymptotically. Subtracting 1/(2p⁴) from all four I_ab therefore leaves (8) unchanged. Consequently

    T(p)=-cos(theta*)/(2p²)+R(p),                             (9)
    R(p)=-2 Re tr{sum_ab delta I_ab P_a C_p P_b K†},
    p⁴(delta I_PP,delta I_PN,delta I_NP,delta I_NN)
       =(-sech p+sech²p/2, -sech p+q, -q, 0),
    q=p/(2cosh p sinh p).

R decays exponentially. There are no p^-3 or p^-4 terms: this charged insertion has no additional linear or logarithmic divergence in the declared full-graph-first base-momentum prescription. Its UV behavior cannot be inferred from T(0), which was sufficient for the photon threshold but not for (3).

The regulated angular tadpole therefore contains

    V_selector,theta^div
          =kappa sin(theta*)cos(theta*) Lambda²/(16pi² L0⁴).  (10)

A local-on-the-base invariant potential counterterm that cancels this jet is

    delta U=+kappa w(w-w*) Lambda²/(16pi² L0⁴).                (11)

Its derivative at the target is the opposite of (10). Its value at w=w* is zero; canceling vacuum energy alone would not detect the needed tadpole subtraction. Locally, w(w-w*)=(w-w*)²+w*(w-w*), so this divergent jet can be represented by kappa and target-parameter counterterms, with delta kappa=kappa Lambda²/(16pi²) and delta w*=-w*Lambda²/(32pi²). This is a bookkeeping statement about the required counterterms, not an empirical assignment to their finite parts. Away from the target other insertions and higher powers of the Hessian must also be renormalized; (11) is not asserted to exhaust the full off-shell effective potential.

## 4. Finite subtraction, analytic tail and calculation

Define the finite contribution by subtracting exactly the power term in (9):

    I_R=integral_0^infinity dp p³ [T(p)+cos(theta*)/(2p²)],
    V_selector,theta^ren=-kappa sin(theta*) I_R/(4pi² L0⁴).     (12)

The massless subtraction is integrable at p=0: p³R(p) is O(p), while the charged A1 gap makes T(0) finite. No finite potential coefficient is set by this mathematical definition; choosing a different finite subtraction shifts that independent coefficient.

A conservative analytic tail follows from ||K||=1/2, the three-dimensional long frame and positivity. Equations (5) imply 0<=C_p<=p I/tanh p. Therefore, for P0>0,

    |integral_(P0)^infinity dp p³ R(p)|
       <=12/tanh(P0) [exp(-P0)
          +(P0/2+1/4)exp(-2P0)/(1-exp(-4P0))].               (13)

To see this, bound the absolute sum of the delta I coefficients by [2 sech p+p/(cosh p sinh p)]/p⁴, use |tr X|<=3||X||, and integrate the resulting exponentials. This deliberately loose bound does not rely on the observed faster decay of this numerical reference. At P0=30 it is 1.123e-12, hence the omitted tadpole is less than 2.394e-14 kappa L0^-4. The bound excludes floating arithmetic errors, which are separately checked by quadrature comparisons.

At the declared theta*=1 and unchanged B_c, segmented orders 24,48,96 give

    I_R approximately 0.0761849778293,
    L0⁴ V_selector,theta^ren/kappa approximately -0.0016238606361,
    L0⁴ V_selector,theta^div/(kappa Lambda²) approximately 0.0028790966115.

The quadrature changes are below 3e-16. The full graph trace at p=1 is approximately -0.231599774, whereas its zero-energy limit is -2 cos(1)/sin²(1), approximately -1.5261. Differentiating the finite integral under the diagnostic replacement B_c by t B_c at t=1 gives about -0.01483346: the nonzero result confirms that the coupled sigma response was retained. This parameter perturbation is a sensitivity check, not a new fitted input. The [checker](COUPLED_QUANTUM_VACUUM_2026-09-08_CHECKS.py) and [result](COUPLED_QUANTUM_VACUUM_2026-09-08_RESULT.json) contain **36** passing controls, including the neutral extension, exact harmonic projection and stationary-subclass test below.

## 5. Completing the neutral massive insertion and projecting the harmonic mode

The charged result alone would miss the neutral M35 coset fluctuation, which is acted on by the same primitive Hessian. Use the full real eighteen-component electroweak frame, with R the eighteen-by-fourteen allowed junction frame. Set J_s=R_short, J_l=R_long, replace B_c by the actual real B14 and replace the short factor 4 J_s†J_s in (5) by J_s^T rho_s J_s. Here rho_s=diag(4,4,4,4,4,4,8/3). The long frame has eleven real components; its far projector is the rotated Spin(4)+X seven-plane. Equations (4)-(8) and their direct boundary derivation apply unchanged in these dimensions.

The real ordered Hessian is K_AB=e5^T exp(-theta M45) E_A E_B e5/2 in the ten auxiliary so(5) directions, with zero X row and column. There are now four coset diagonal entries, so tr K=-2 cos(theta). The exact identities tr(PK^T)=0 and tr(C_p K^T)=0 still hold. Thus the full real trace is

    T_all(p)=-2 cos(theta*)/p²+R_all(p).                       (13a)

There is one physical harmonic Wilson direction, the constant unit M45 profile. It is in ker A1, has no sigma component, and H_w restricted to it is -cos(theta*)/2 times its rank-one projector. All its other Hessian matrix elements vanish. Subtracting its exact pole gives

    T_massive(p)=T_all(p)+cos(theta*)/(2p²)
               =-3 cos(theta*)/(2p²)+R_all(p).                (13b)

No numerical small eigenvalue is divided out. The unpaired physical mode receives its actual selector mass in the next section. Its free harmonic contribution to R_all is identically zero, so using R_all for the massive finite part introduces no double counting.

The all-massive sector is real and therefore has vacuum weight one-half:

    V_selector,massive,theta^ren
        =-kappa sin(theta*)/(8pi² L0⁴) integral dp p³ R_all(p).

At theta*=1 the integral is 0.2422712119318. The charged contribution is -0.001623860636 kappa/L0⁴, the neutral massive contribution is -0.0009581095601 kappa/L0⁴, and their sum is (1). The neutral answer is obtained from the full real actual operator minus twice the complex charged trace; no charged-spectrum degeneracy is assumed for the neutral sigma block. The full real matrix is independently checked against its 25-variable ODE boundary solve.

The same proof as (13) applies with coefficient 44 in place of 12, because the long frame now has eleven components and ||K||<=1/2. At P0=30 the omitted all-massive tadpole is less than 4.389e-14 kappa L0^-4. The 24/48/96 quadrature differences are below 3e-16. Its divergent target jet is

    V_selector,massive,theta^div
         =3 kappa sin(theta*)cos(theta*) Lambda²/(32pi² L0⁴). (13c)

Multiply the charged counterterm (11) by 3/2 to cancel this complete massive jet. This conclusion concerns the primitive selector insertion only; other potential/kinetic interactions have their own insertions and counterterms.

## 6. The unpaired physical Wilson mode is a separate loop

The minimal paired gauge determinant does not count the physical harmonic Wilson scalar. At the target the primitive selector gives it

    m_h²=kappa sin²(theta*)/L0²,
    partial_theta m_h²=3 kappa sin(theta*)cos(theta*)/L0².       (14)

The factor three is a fixed-action result: first differentiate the off-shell harmonic Hessian kappa[sin²theta-(cos theta-w*)cos theta]/L0², then set w*=cos(theta*). Differentiating only the target formula while moving w* would give the wrong factor two. The harmonic field has the physical normalization h=sqrt(2)delta_theta/L0, and its tree Hessian has no cross term with b at the target because U_W and its first theta derivative vanish there. It is not an extra Higgs field.

This one real positive mode supplies the ordinary four-dimensional scalar determinant. In MS-bar its contribution and derivative are

    V_h=m_h⁴[log(m_h²/mu²)-3/2]/(64pi²),
    V_h,theta=3 kappa² sin³(theta*)cos(theta*)/(32pi² L0⁴)
                  *[log(kappa sin²(theta*)/(mu L0)²)-1].     (15)

The general scalar determinant and its derivative are independently checked against [Camargo-Molina et al., equations (3.1)-(3.2) and (3.13)](https://arxiv.org/pdf/1606.07069). The physical S2 mass and fixed-action derivative in (14) are derived here. The scalar mass fourth-power divergence requires its own potential renormalization; (15) is its explicitly stated finite prescription. At theta*=1, mu L0=1, it equals

    L0⁴ V_h,theta=kappa²[0.003057917669 log kappa-0.004113533760]. (16)

Kappa has not been set to one. MS-bar for this scalar factor and the complete massive power subtraction above are specified choices of finite bookkeeping; the renormalized local potential carries the compensating scheme dependence. The neutral massive primitive insertion is included in section 5, not in (15). At the target, trace differentiation of a block-diagonal Hessian only sees its diagonal insertions; off-diagonal derivatives do not license deleting other interaction blocks.

## 7. Renormalized stationary equation and a precise retained-subclass exclusion

At b=1, theta*=1, the earlier charged fermion plus minimal all-electroweak angular derivative was approximately 0.1185509 L0^-4. The newly completed charged and neutral massive selector term and unpaired harmonic scalar now give the following explicit part of the fixed-action zero-image equation at mu L0=1:

    0=L0⁴ U_finite,theta +0.1185509-0.002581970196 kappa
          +kappa²[0.003057917669 log kappa-0.004113533760]
          +L0⁴ T_remaining.                                (17)

U_finite,theta is an independent renormalized potential jet, not the electromagnetic F² normalization. T_remaining includes neutral Real-fermion blocks, other scalar/mixed/metric/PQ interactions, and finite-volume state-dependent contributions. The complete primitive massive selector and harmonic scalar must not be counted twice in that remainder. Equation (17) can be used to solve for a displacement or to define a measured renormalized tadpole once sufficient physical data are supplied; silently choosing U_finite,theta to cancel the calculated number would be a new matching assumption.

There is a falsifiable result even before those missing data are supplied. Set only the extra finite angular jet and the named omitted-sector tadpoles to zero as a **declared comparison subclass**, without changing kappa. Write the displayed retained function as f(kappa)=c+d kappa+kappa²(A log kappa+B), where c>0, d<0, A>0 have the values above. Its derivative is d+2A kappa(log kappa+q), q=(A+2B)/(2A). The derivative first decreases and then increases, starts at d<0 and tends to infinity. It therefore has exactly one zero, giving the global minimum. Explicitly,

    kappa_min=exp{W0[(-d/(2A)) exp(q)]-q},
    kappa_min approximately 2.719501,
    min_(kappa>0) f(kappa) approximately 0.1037323>0.          (18)

W0 is the positive real Lambert branch; its argument is positive. The analytic minimization is exact for supplied coefficients. There is also a rigorous robust statement: if c>=.11, -.003<=d<=0, .003<=A<=.0031, and -.0042<=B<=-.004, then f(kappa)>.0665 for every kappa>0. For kappa<=10, c+d kappa>=.08. If 1<=kappa<=10, the lower comparison kappa²(.003 log kappa-.0042) has minimum -.0015 exp(1.8)>-.0135, since exp(.9)<3. If kappa<1, use kappa² log kappa>=-1/(2e) and kappa²<=1 to obtain the stronger lower bound -.00575. For kappa>=10, log kappa>2 gives kappa(.003 log kappa-.0042)-.003>.015, making f positive with still larger margin. These inequalities prove the coefficient-box theorem without trusting the computed minimum's last digits.

The current ordinary estimates lie well inside that box, and their convergence diagnostics support the stationarity-failure conclusion. However, the inherited fermion/minimal-gauge angular tadpole has no directed complete numerical enclosure. Membership of the exact S2 coefficients in this box is therefore not yet certified. Equation (18) is a numerical exclusion diagnostic, not a rigorous numerical certificate for the exact S2. A complete error enclosure could close this specific gap. It is also not a universal nonperturbative exclusion at arbitrary large kappa, where a one-loop approximation requires separate control, nor a no-go for the full theory with its independent finite matching and omitted contributions.

The radial and metric equations must accompany (17). In a local constant-field derivative expansion they are partial_a(U/F²)=0 and FR=4U; on the actual static finite T³ they also require each period-stress equation. The independent [coupled radion/real-messenger Casimir calculation](COUPLED_SCALAR_CASIMIR_2026-09-08.md) supplies part of those equations. Our zero-image calculation supplies no finite-torus pressure by itself. Coordinate/gauge-identity restoration, physical propagator/contour choices and complete renormalized finite data remain necessary for a full interacting quantum vacuum.
