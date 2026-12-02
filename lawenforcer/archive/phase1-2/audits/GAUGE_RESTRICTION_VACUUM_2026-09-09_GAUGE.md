# Gauge restrictions, contrast bounds and the Wilson-vacuum obstruction

9 September 2026. New analytic supplement. It changes no preceding model, registration or result. The object is the same minimal protected H hard-weld gauge operator, with positive independent densities on each simple factor of each edge. Fermions have positive boundary kinetics and arbitrary real constant bulk masses M_s,M_l multiplying the identity on the parent and common-family carrier. The uniform 24-pair chord bound in [the fermion determinant note](PROTECTED_PARENT_VACUUM_2026-09-09_FERMIONS.md), section 7, extends to these masses by its section 8. No numerical vacuum scan is performed in this analytic note. A few displayed decimals evaluate constants of analytic bounds, not selected fermion parameter points. The separately completed numerical contrast grid remains massless.

**Conclusions.** A single representation trace with a uniform local Spin(5) density cannot evade the preceding obstruction: a sharper bound proves the no-go for any two positive SU(4) densities, including unequal ones. A finite neighborhood of equal Spin(5) edge densities is also excluded. A different restriction, equal integrated gauge strengths on the two edges combined with the same single trace, fixes the relative densities to (4,4;1,1) at the selected length ratio. It weakens the gauge force and falls outside the proved global obstruction. The present analytic bounds do not establish a stable interior vacuum for that restriction. They still exclude its midpoint from being a global minimum, while leaving an interior region nearer an endpoint unsettled.

## 1. General factors and notation

Use the weighted Dirichlet-to-Neumann construction and real gauge/normal/ghost counting in [the exact gauge note](PROTECTED_PARENT_VACUUM_2026-09-09_GAUGE.md). Set

    T=L_s+L_l,   t=pT,
    x=sin^2(theta/2),   v=x(1-x),   sin^2 theta=4v,
    r=rho_s,5/rho_l,5>0,
    q_s=rho_s,4/rho_s,5>0,   q_l=rho_l,4/rho_l,5>0,
    nu=||X_PS||^2/||T_R^3||^2=2/3.

Here r is a gauge-density contrast, not the angular variable v. The four densities use the fixed invariant forms 2 Tr_SU4 and -Tr_SO5. For a_e=coth(pL_e)-tanh(pL_e), the exact charged factor is

    F_W=rho_s,5 rho_l,5 a_s a_l
       /{2[rho_s,5 coth(pL_s)+rho_l,5 coth(pL_l)]
           [rho_s,5 tanh(pL_s)+rho_l,5 tanh(pL_l)]}.          (1)

The neutral factor is F_Z=kappa(p)F_W, with 1<kappa(p)<2. These enter

    V_G(x)-V_G(0)=3/(16pi^2) integral dp p^3
                  {2log(1+4vF_W)+log(1+4vF_Z)}.             (2)

This is the full paired real gauge contribution and has equal endpoint energies. No sigma factor, additional Higgs determinant or extra realification multiplicity is appended.

## 2. Exact contrast suppression and sharp pointwise bounds

Define

    chi(r)=4r/(1+r)^2,           0<chi<=1,
    d=(L_l-L_s)/T,              |d|<1,
    F0(p)=1/[2sinh^2(pT)].

Hyperbolic addition in (1) gives the exact useful form

    F_W(p;r)=chi/{2[sinh^2(pT)-(1-chi)sinh^2(p(L_l-L_s))]},
    F_W/F0=chi/{1-(1-chi)[sinh(dt)/sinh(t)]^2}.              (3)

The contrast enters only through chi, so r and 1/r have the same charged factor. Equation (3) also makes the exchange of the two lengths harmless. Since sinh(|d|t)/sinh(t) decreases from |d| to zero for t>0,

    chi F0 <= F_W <= chi/[1-(1-chi)d^2] F0.                 (4)

The lower factor is the high-momentum limit of F_W/F0 and the upper factor its p->0 limit. They are sharp uniform bounds for fixed lengths and contrast. For unequal positive lengths and r!=1 the inequalities are strict at finite p. At equal densities chi=1 they coincide. At equal lengths d=0 the factor is exactly chi F0 at every momentum.

Equivalently, if Z=tanh(pL_l)/tanh(pL_s)+tanh(pL_s)/tanh(pL_l),

    F_W/F0=(2+Z)/(r+r^(-1)+Z).

The suppression comes from the actual density discontinuity at the weld. It cannot be represented by an arbitrary angular counterterm. An overall common rescaling of all four densities cancels from the one-loop angular factors; changing that common scale alone cannot evade a gauge/fermion competition theorem for these fixed quadratic operators.

## 3. Bounds from the two simple-factor ratios

Put a=r tanh(pL_s), u=tanh(pL_l), w=coth(pL_l), so 0<u<w. The exact neutral multiplier can be written

    kappa(p)=1+1/[1+nu Q(p)],
    Q=q_l [(q_s a+q_l u)(a+w)]/[(a+u)(q_s a+q_l w)].        (5)

The weighted hypercharge projection is already included. The simplification

    Q=q_l+(q_s-q_l) omega,
    omega=q_l a(w-u)/[(a+u)(q_s a+q_l w)],
    0<omega<1                                               (6)

shows that Q is a convex interpolation between the two edge ideal ratios. To check omega<1, subtract its numerator from its positive denominator; the remainder is q_s a^2+(q_s+q_l)au+q_l uw>0. Consequently

    kappa_min=1+1/[1+nu max(q_s,q_l)]
       <=kappa(p)<=1+1/[1+nu min(q_s,q_l)]=kappa_max.         (7)

If q_s=q_l=q, kappa is exactly constant:

    kappa=(nu q+2)/(nu q+1).                                (8)

Its infrared value for general ratios is 1+E5/(nu E4+E5), where E_a=rho_s,a L_s+rho_l,a L_l; its ultraviolet value is 1+1/(nu q_l). No monotonicity of Q(p) beyond the bounds above is needed.

A single trace in R=(4,4) gives q_s=q_l=1 when used at both edges in the stated standard forms: Tr_R restricts to 4Tr_4 on either factor, hence the same multiple of 2Tr on each. It therefore gives kappa=8/5. A single trace fixes the relative simple-factor weights; it does not, by itself, fix the relative coefficients multiplying the two edge integrals.

## 4. Uniform fermion bound retained without refitting inputs

For each physical pair the full angular characteristic is affine in x, D(x)=(1-x)A+xB. With all ten positive fermion kinetic lengths arbitrary, a finite common bridge, and arbitrary real constant identity bulk masses, its endpoint ratio obeys

    tanh^2(pT)<=B/A<=coth^2(pT).

The 24 physical pairs, including the correct two-Pauli-spin Dirac weight, therefore obey

    V_F(x)-[(1-x)V_F(0)+xV_F(1)]
       >=-6C v/(pi^2 T^4),
    C=(3/2)zeta(3)-(93/64)zeta(5)>0.                       (9)

This is the previous analytic inequality, not a numerical statement about a finite coefficient grid. For a real constant mass M, the off-diagonal transfer magnitude is [p/sqrt(p^2+M^2)]sinh[L sqrt(p^2+M^2)]>=sinh(pL). The two source responses therefore have a condition-number envelope no larger than the massless one. Their affine angular determinant, cap cancellation and pair count persist. This is why every ensuing inequality using (9) or (11) also covers those constant masses. Nonconstant or noncommuting mass structures are not covered. The factor 6 is 24/(4pi^2) after the common pi^2 is displayed: no additional spin or Majorana multiplicity is appropriate.

For sharper angle-dependent comparisons define

    h(z)=integral_0^infinity dt t^3 log[1+z csch^2(t)],
    h1=h(1)=(93/64)zeta(5),
    hhalf=h(1/2)=(1581/2048)zeta(5).                        (10)

The exact endpoint-ratio envelope also gives, with u_x=min(x,1-x),

    V_F(x)-[(1-x)V_F(0)+xV_F(1)]
        >=-6[h(u_x)-u_x h1]/(pi^2 T^4).                    (11)

Equation (9) follows by bounding the bracket in (11) by C v. Neither envelope says that one fixed set of boundary coefficients can saturate it at every momentum.

The function h is increasing and concave. For 0<=z<=1 it may also be evaluated without momentum quadrature:

    h(z)=(3/4){zeta(5)-Re Li_5[exp(i acos(1-2z))]}.         (12)

This follows by expanding the logarithm in e^(-2t) and integrating its absolutely summable positive angular series. The half-value in (10) uses Re Li_5(i)=-(15/512)zeta(5).

## 5. Stronger no-go at equal Spin(5) edge density

If r=1, then F_W=F0 regardless of the SU(4) densities, while F_Z>F_W by positivity. Since 2v<=1/2, concavity on [0,1/2], rather than the looser chord on [0,1], yields

    h(2v)>=4v hhalf,
    V_G(x)-V_G(0)>=9hhalf v/(4pi^2 T^4).                    (13)

Combining with (9),

    V(x)-[(1-x)V(0)+xV(1)]
      >=v/(pi^2T^4)[(85653/8192)zeta(5)-9zeta(3)].          (14)

The bracket is strictly positive. For a proof using rational numbers alone, take

    zeta(5)>sum_(n=1)^5 n^(-5),
    zeta(3)<sum_(n=1)^10 n^(-3)+1/200.

Substitution gives

    (85653/8192)zeta(5)-9zeta(3)
       >11816795318351/728314675200000>0.                   (15)

Its actual value is approximately 0.0232814520; the rational lower bound is approximately 0.0162248486. Thus every interior angle lies strictly above its endpoint chord for **any** two positive SU(4) densities when the Spin(5) density is equal on the two edges. This includes arbitrary homogeneous SU(4)/Spin(5) normalization ratios, single-trace choices, and unequal SU(4) edge weights. Changing only that part of the gauge restriction, or either constant real identity bulk mass, cannot produce a globally preferred interior vacuum in this 24-pair module.

The theorem excludes global interior minima, not metastable local extrema above an endpoint. Its other inherited hypotheses—constant real identity bulk masses, no localized gauge kinetic terms, three common families, and the fixed real Gaussian approximation—remain substantive.

## 6. Finite contrast neighborhoods still excluded

Using (4),(7) in (2) and concavity on the actual argument intervals gives

    V_G(x)-V_G(0)
      >=[3/(4pi^2T^4)]
          [2h(chi/2)+h(kappa_min chi/2)]v.                  (16)

The arguments lie in [0,1], since chi<=1 and kappa_min<=2. A sufficient no-go condition for all positive fermion coefficients is therefore

    (3/4)[2h(chi/2)+h(kappa_min chi/2)]>6C.                 (17)

This test is a proved sufficient condition, not a necessary boundary of the set of models admitting broken vacua. Where it fails, a new vacuum calculation or a sharper theorem is required.

For a simple universally valid neighborhood, use kappa_min>=1 and h(chi/2)>=chi hhalf. Then

    chi>8C/(3hhalf)                                        (18)

is sufficient for arbitrary positive SU(4) densities. The threshold is approximately 0.987073614, corresponding to

    0.795825 < rho_s,5/rho_l,5 < 1.256558.

These decimals illustrate the exact condition (18); they are not interval-certified endpoints. Solving the stronger exact inequality (17) in terms of the analytic h function gives the following illustrative sufficient regions:

| Assumed lower neutral multiplier | Critical chi in (17) | Upper density contrast r; lower is its reciprocal |
|---|---:|---:|
| kappa_min=1, valid for all ideal ratios | 0.986060458 | 1.267742974 |
| kappa=8/5, same single trace on both edges | 0.824233934 | 2.443790841 |
| limiting kappa=2 | 0.744608848 | 3.043364249 |

The last line is a limiting comparison, not a finite positive q=0 model. No angular vacuum scan enters these constants. They come from the monotone scalar equation 2h(chi/2)+h(kappa_min chi/2)=8C. The exact inequality (17), rather than the rounded table, is the scientific statement.

## 7. Equal integrated strengths: a restrictive new test

The separate condition

    rho_s,a L_s=rho_l,a L_l   for a=4,5                    (19)

sets equal contributions from each edge to the corresponding zero-mode inverse gauge coupling at aligned transport. At L_s=1/4,L_l=1 it fixes r=4 on both ideals. Combined with the same R=(4,4) trace on both edges, it gives

    (rho_s,4,rho_s,5;rho_l,4,rho_l,5)
                     =c(4,4;1,1),       c>0,              (20)

and kappa=8/5. It reduces four independent positive densities to one common scale, which cancels from these angular factors. It selects no Wilson angle. With the graph shape fixed, the gauge part of this candidate has no remaining relative-density fit parameter.

However, (19) is an additional matching postulate, not a consequence of H irreducibility or of the single trace. The asymmetric far reductions supply no edge-exchange symmetry forcing it. A uniform local parent density would instead give rho_s,a=rho_l,a, which belongs to the no-go class above. Equation (19) creates an actual invariant density step at the hard weld and hence changes propagation/reflection. It is compatible with the hard-weld variational domain but is not a defect-free smooth interface. When described using fixed graph lengths, the densities remain fixed physical coefficients; a new field dependence on fluctuating lengths must not be silently introduced.

For (20),

    chi=16/25,   d=3/5,
    F_W=(16/25)/{2[sinh^2(t)-(9/25)sinh^2(3t/5)]},
    (16/25)F0 <= F_W <= (25/34)F0,
    F_Z=(8/5)F_W.                                         (21)

Thus the charged gauge factor is between about 64% and 73.5% of its equal-local-density value at each momentum. It is outside all the sufficient no-go regions above. Failure of those inequalities is not proof that (20) has an interior vacuum.

### What the stronger actual-factor comparison establishes

One can use the exact F_W in (21), not its lower bound, in the angular comparison with (11). The gauge small-x coefficient, in units 1/(pi^2T^4), is

    (27/10) integral_0^infinity dt t^3 F_W(t).

An independent high-precision evaluation of this analytic moment gives

    integral t^3 F_W(t) dt = 0.6247719276134401...,
    gauge small-x coefficient = 1.6868842045562884...,
    maximal-envelope fermion chord-loss slope = 6C
                                       =1.7777982632800920....

The resulting envelope margin is negative near x=0, approximately -0.0909140587. These are ordinary multiprecision quadrature values of analytic bounds, not directed interval enclosures or a search for a fermion parameter point. They show why using the actual factor does not immediately rescue the same pointwise-envelope no-go proof. They do not prove that the maximal fermion loss is achievable by one fixed admissible action.

At the midpoint x=1/2, by contrast, a strictly positive bound follows without numerical integration. From (21) and concavity,

    h(8/25)>=(16/25)hhalf,
    h(64/125)>=(122/125)hhalf+(3/125)h1.

The sharp fermion envelope there is 6[hhalf-h1/2]=(279/1024)zeta(5). Combining gives

    V(1/2)-[V(0)+V(1)]/2
         >=[24831 zeta(5)]/[409600pi^2T^4]>0.               (22)

Hence theta=pi/2 is not a global minimum of this single-trace, equal-integrated-strength candidate, for any of the allowed positive fermion boundary coefficients. An interior vacuum closer to an endpoint remains undecided by these analytic inequalities. A finite-angle scan must not mistake (22) for a global all-angle exclusion.

## 8. Implications for the completed contrast experiment

There are now two clearly separated restrictions. Uniform local parent strength, with any simple-factor trace ratio, is ruled out as a route to a globally preferred broken Wilson vacuum in this minimal module, including arbitrary real constant identity bulk masses. Equal integrated strengths plus one representation trace gives a more restrictive nonuniform candidate with a concrete propagation change. It avoids the premises of the known theorem and has no arbitrary density contrast to tune after seeing an angle, provided (19) is adopted independently before the vacuum test.

The [completed contrast experiment](GAUGE_RESTRICTION_VACUUM_2026-09-09_RESULT.json) supplies the separate numerical test: its massless registered grid finds no interior local minimum in the 206 r=4 cases, while stronger freely selected contrasts produce numerical interior witnesses. The absence in that grid is not an all-coefficient exclusion of (20), and a positive result at a different contrast does not establish the independently motivated r=4 restriction. Read those outcomes with [the experiment synthesis](GAUGE_RESTRICTION_VACUUM_2026-09-09.md) and its validation, keeping the constant-mass analytic coverage distinct from the massless numerical grid. The analytic results here neither predict an observed angle nor remove the independent fermion boundary inputs. Higher loops, the omitted scalar/radion/PQ sectors, quantum protection and physical mass calibration remain outside these bounds.
