# Can an intrinsic metric-bundle deformation force a common gauge response?

10 September 2026. Bounded follow-up to the [size-response audit](SIZE_RESPONSE_RESULTS_2026-09-10.md). This note changes no historical action, canonical premise, graph, or vacuum. It distinguishes an available geometric operation from a physical fluctuation and from a prediction for its interactions.

**Finding:** no physically realized deformation with the requested nonzero universal response is established by the frozen construction. There is a precise conditional candidate: a homothety of the fibre metric, combined with a common finite reduction of independent bulk gauge fields. The ordinary scaling of a point in the metric fibre is not that homothety. Furthermore, the natural local gauge-generator trace is invariant under a fibre homothety. A nonzero common response must therefore come from a specified action, measure, profiles, or other kinetic prescription. The present geometry does not determine these ingredients.

This is an insufficiency result and a test of a candidate mechanism, not a theorem excluding every completion of the metric bundle.

## 1. Frozen objects and the meaning of the question

Use the original bundle Y=Lor+(T*X), with q a point of its ten-dimensional fibre and h,k actual metric variations. The selected fibre metric is

    G_lambda,q(h,k) = tr(q^-1 h q^-1 k)
                       + lambda tr(q^-1 h) tr(q^-1 k),
    lambda = -1/2.

The full zero-derivative Lorentz-isotropy-invariant family is a G_lambda, with a>0 and lambda != -1/4. This classification uses q alone, without additional reference tensors, fields or higher metric derivatives. Its selected signature is (6,4). These facts, including the independent status of the exact lambda selection, are recorded in [the foundation contract](../canon/FOUNDATION_CONTRACT_v94.md), rows F1-G and F1-SIG and the intervening lambda-selection row. Normalization and physical-action qualifications are in [corrections C1, C2, C7 and C9](../canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md).

Keep four objects distinct:

1. q: a point in the fibre, itself a Lorentzian metric at x.
2. G: the metric on variations of q, hence on the fibre tangent.
3. g: the selected physical spacetime metric section.
4. b: the separately supplied physical graph size in the current four-dimensional graph theory.

No identification of b with a fibre coordinate or a normalization of G has been derived. The current interpretation is [carrier-only](PHYSICAL_INTERPRETATION_2026-09-10.md); a theory of propagation on all of Y would be a further physical construction.

For fixed, charge-normalized gauge generators, let K(s) be the positive gauge kinetic matrix along a proposed physical scalar direction s. The common-factor condition is K(s)=u(s)K0. Infinitesimally it requires

    K^-1 dK/ds = kappa(s) I.                              (1)

On a connected one-dimensional path, (1) throughout the path integrates to factorization. At one vacuum it fixes only the first response. For the photon/colour target it suffices to impose the weaker projected condition d_s log Z_gamma = d_s log Z_c. Scalar-dependent changes of generator basis require the accompanying derivative interactions; they cannot establish a physical relation just by making a matrix look proportional.

## 2. Moving along the metric ray is an isometry

For a positive constant c, set D_c(q)=cq. Its differential sends h to ch. Direct substitution gives

    G_lambda,cq(ch,ck) = G_lambda,q(h,k).                  (2)

Thus D_c is a fibre isometry, not an expansion of intrinsic distances. To display the scale coordinate, choose a reference density locally and write q=e^(2 sigma) qhat, with |det qhat| fixed. Then

    q^-1 dq = 2 I d sigma + qhat^-1 d qhat,
    tr(qhat^-1 d qhat)=0,
    G_lambda = 16(1+4 lambda) d sigma^2 + G_shape.         (3)

At lambda=-1/2 the trace coefficient is -16. This is a signature statement about the fibre, not a diagnosis of a physical scalar ghost in an unspecified spacetime action. Translation of sigma leaves G_shape unchanged.

There is no nonconstant scalar function of q alone that is invariant under the full transitive GL+(4) congruence action. In particular, det q is a density, not an intrinsic scalar clock for a breathing mode. A reference density supplies a scale coordinate; a distinguished section g can instead supply relative invariants such as det(g^-1 q) in a total-space theory. Neither construction independently specifies an action or a localization profile.

A spacetime-dependent c(x) still preserves the fibre metric at each x, but it can change horizontal connection and pullback data. Equation (2) alone is not a symmetry theorem for an entire total-space action. Likewise, conformally changing the physical spacetime g is not the same operation as increasing a physical internal volume. A minimally coupled four-dimensional Maxwell action has zero classical response to a pure conformal change, since its volume and inverse-metric factors cancel.

If a complete action and domain preserved (2) as a physical shift symmetry, a potential or nonderivative gauge function of that coordinate would be restricted. Such a Ward identity has not been established here. An isometry also does not itself supply a propagating scalar.

## 3. Rescaling G is a different candidate

Let G_a=a G_0 at fixed lambda=-1/2, with a a positive dimensionless scale relative to the chosen reference units. For constant a this changes intrinsic curvature:

    R[G_a] = -9/a.                                       (4)

With an explicit reference length ell_0 the dimensionful expression is -9/(ell_0^2 a). Constant homotheties leave the vertical Levi-Civita connection and its curvature as an endomorphism-valued two-form unchanged; scalar contraction produces (4). These statements do not remove derivatives of a(x) from a completed total-space connection.

In fact the intrinsic connection is the same for all constant nondegenerate a,lambda:

    nabla_h k = D_h k - (h q^-1 k + k q^-1 h)/2.

It preserves the trace one-form alpha_q(h)=tr(q^-1 h) and the trace/shape splitting. Thus it preserves each constant linear combination in the family. This does not make a physical operator or its spectrum constant: the intrinsic Dirac differential expression scales as a^(-1/2) under constant homothety, with consistently identified spinors. Domains and spectral thresholds remain separate data. The coordinate connection is also recorded in [the original curvature calculation](../scripts/108_fibre_curvature_dewitt.py).

Changing a constant normalization is a change of geometric data. Making a(x) a physical field requires a configuration-space extension or a derived collective mode, a kinetic term after constraints, and dynamics. None follows just by replacing a with a function in the notation.

Changing lambda is another parameter change, outside the exact frozen selection. Equation (3) shows that within a fixed signature region its trace-line coefficient can be removed locally by rescaling sigma. This does not prove equivalence after specified endpoints, a reference section, horizontal data or physical operators are retained. It does show that lambda variation is not automatically a common dilation of all fibre directions.

## 4. The natural local gauge form does not acquire a homothety factor

Suppose a compact reduction R is supplied on V=T_q Y_x. It gives the positive majorant H(u,v)=G(u,Rv), with R^2=1. This is the geometric construction of [the configuration note, section 5](FOUNDATION_CONFIGURATION_2026-09-07.md). Its existence does not make the original indefinite principal symbol positive or choose physical gauge propagation.

For endomorphisms define

    X^(dagger_H) = H^-1 X^T H,
    B_H(X,Y) = tr(X^(dagger_H) Y).

Under G -> aG with R transported unchanged, H -> aH and therefore

    X^(dagger_(aH)) = X^(dagger_H),
    B_(aH)(X,Y) = B_H(X,Y).                               (5)

On the compact algebra k_R=so(V+) plus so(V-), this restricts to the positive form -tr(XY). Thus an induced generator trace is independent of the overall metric scale. A fixed spinor representation likewise has a fixed algebraic trace with fixed generator normalization. These statements concern the local internal bilinear, not an integrated action coefficient.

Moreover the existence of this common trace does not force the action to use it. The same reduction gives P_+=(1+R)/2 and P_-=(1-R)/2, and the separate natural forms

    B_+(X,Y) = -tr(P_+ X P_+ Y),
    B_-(X,Y) = -tr(P_- X P_- Y).                          (6)

On k_R each is positive semidefinite and their positive weighted sum is positive definite. They transform covariantly with the geometric reduction. On the selected oriented Spin(6) x Spin(4) cover, the four-plane also supplies the two so(4) simple ideals, giving three allowed positive ideal weights. An extra orientation-exchange symmetry could relate the last two, but would not identify the six-plane and four-plane weights.

Consequently even natural constructions using G and R offer distinct invariant quadratic forms. Naturality and positivity alone do not select their sum with a single coefficient. If a is admitted as a physical singlet, separate positive coefficients f_+(a), f_-(a) are permitted unless an additional principle forbids them. The later R-independent graph does not need a physical R to retain its independent product-group kinetic tensors.

The noncompact full frame algebra and its Killing form are not a ready-made positive physical unification. Identifying a physical gauge connection with the vertical Levi-Civita connection would also change the premise that the actual gauge fields are independent; it has not been shown to produce their physical degrees of freedom.

## 5. A conditional common-volume theorem

There is a legitimate mathematical mechanism under additional physical hypotheses. Suppose:

- a valid reduction has internal metric a G_0 of dimension d, with fixed shape;
- the relevant gauge fields are independent bulk Yang-Mills fields with fixed generators and constant bulk coefficients;
- their zero-mode profiles and the integration domain or localization weight have no additional a dependence;
- all required mode integrals are finite, and there are no independent boundary or threshold contributions at the stated order.

The internal measure contributes a^(d/2), while a four-dimensional curvature F_mu nu has no inverse internal-metric factors. Therefore

    Z_i(a) = c_i a^(d/2),
    d log Z_i = (d/2) d log a.                            (7)

The constants c_i may differ. A simple unified group is not necessary for this conditional common response: metric-only locality at the chosen order and the same reduction can suffice. In four spacetime dimensions the Maxwell Weyl factors cancel when moving to Einstein frame.

For a hypothetical reduction of the whole ten-dimensional fibre, (7) would read Z_i=c_i a^5. For an actual canonically normalized scalar phi with delta log a=v_phi phi, it would give the leading local coefficient g_phi,i=5 v_phi in the convention L_int=-(1/4)g_phi,i phi F_can,i^2. The normalization and mass eigenmode must be derived; this is not a prediction of a number or of a complete decay amplitude.

This exponent also depends on the origin of the gauge fields. In a valid metric Kaluza-Klein construction based on an actual isometric action, the Killing-vector norm supplies another a, yielding a^(d/2+1) for fixed charge generators. The selected tangent-frame compact group is not automatically such an isometry group; correction C2 explicitly blocks that shortcut. The graph has a different internal dimension and cannot inherit the exponent five from notation.

A finite spectral cutoff is also not automatically a fixed volume weight: a-dependent eigenvalues can change its mode weights and thresholds. Applying (7) to an entire spectral action requires a factorization proof or a stated asymptotic approximation with controlled corrections.

## 6. Why equation (7) is not yet a physical metric-bundle result

**The unweighted integral already fails.** Equation (3) has sigma in the whole real line. On any fixed shape patch of nonzero finite absolute volume,

    d vol_|G| = 4 sqrt(|1+4 lambda|) d sigma d vol_|G_shape|.

The sigma integral diverges. Hence the full unweighted fibre has infinite absolute metric volume, and a constant internal gauge profile has infinite norm in the proposed unweighted bulk kinetic integral. A uniform homothety is also not square-integrable in the analogous unweighted metric-variation norm: G^-1 delta G=(delta log a) I has constant nonzero squared trace norm. This is an obstruction to this specific naive reduction, not a conclusion about every physical mode or action.

The fibre is also indefinite. Replacing a divergent integral by a finite cutoff does not establish the causal/positive physical propagation problem. A compactification, localization, quotient, relative prescription or restriction to a physical locus could change the situation. It must specify the operator, domain, measure and retained modes, and show which data vary when a varies. The existing positive Bott/weighted branches are relevant candidate constructions, but their principal symbol, weight and reduction are additional inputs; corrections C30 and C35 retain that distinction.

Noncompactness itself is not a universal obstruction. For example, [Arai, Blaschke, Eto and Sakai](https://arxiv.org/abs/1801.02498) construct localized non-Abelian gauge fields using a field-dependent gauge kinetic weight in noncompact flat extra dimensions. That is evidence that localization can work with specified dynamics, not a realization on this indefinite metric fibre or a derivation of equal cross-sector responses.

**Finite profiles must preserve the same response.** If the effective weight or profiles depend on a, the actual integral is instead schematically

    Z_i(a)=a^5 integral d vol_|G0| w_i(y,a) c_i(y,a)
                       + Z_i,boundary(a) + Delta_i(a).    (8)

Here w_i includes the appropriate fixed-charge mode data, and Delta_i denotes matched threshold contributions. Equation (7) follows only when all relevant extra dependence is absent or has a common computed factor. A common weight is an available ansatz, not a consequence of assigning every sector the same carrier. Boundary terms can be radiatively generated in particular compactification models; [Carena, Tait and Wagner](https://arxiv.org/abs/hep-ph/0207056) establish this for brane/orbifold theories, not for the present bundle.

**A geometric scale can also enter allowed coefficients.** Once a is a four-dimensional physical singlet, positive functions

    f_i(a)=c_i[1+epsilon_i (a-1)/(a+1)], |epsilon_i|<1,

have f_i(1)=c_i and independent logarithmic slopes epsilon_i/2. Multiplying a common a^5 by these factors preserves its reference gauge quadratic form but gives slopes 5+epsilon_i/2. At zero background gauge curvature the new scalar-gauge term starts at cubic order. This is a symmetry-allowed comparison in that scalar EFT, not an assumed primitive metric-only term in a genuinely covariant higher-dimensional bulk. Such a bulk can restrict leading coefficients, but then its locality and derivative expansion have to be derived. Higher-curvature gauge operators and their suppression also need matching at the accuracy claimed.

**A physical mode is missing.** Even after finite coefficients are found, a proposed fluctuation must survive gauge/gravity constraints, have a finite positive physical kinetic norm, and be a solution of the linearized dynamics about an admissible background. Local stability and a controlled range of validity must be checked. Neither a family of background metrics nor equality of unnormalized integrals establishes these conditions.

## 7. What would constitute success, and the decision now

The substantive target is a reduction theorem, not a new fitted vacuum. It would identify an actual normalized physical deformation and compute enough of (8) to prove

    d_phi log(Z_gamma/Z_c)=0

through a declared order, or to bound the departure from zero. The minimal obligations are:

1. Explain where the mode lives in the physical field space and derive its positive norm after constraints.
2. Derive its finite common gauge overlap from one independently justified action/operator/reduction, retaining the physical source normalizations.
3. Show that permitted local terms, boundary matching and thresholds cannot independently change the tested response at that order, or bound them by a justified hierarchy.

The current original geometry passes none of these physical obligations for a nonzero breathing response. It does establish the ray-isometry identity, the available homothety, the trace cancellation and the explicit natural invariant-form freedom. The existing graph already supplies a size mode in a selected action, but its independent response counterexample remains in [the restriction test](SIZE_PHOTON_RESTRICTION_TEST_2026-09-10.md).

**Decision:** the question has a conditional mathematical yes and an unestablished physical yes. The fibre homothety is worth keeping as a precisely defined candidate, but it is not yet a reason to expect universality. The next useful test is whether an independently justified physical reduction of the original bundle supplies a finite, healthy common scale mode and its gauge overlaps. If that requires choosing the common weight and gauge functions expressly to get the relation, it will not have reduced the freedom diagnosed in the audit.

## 8. Verification

The accompanying [exact checker](METRIC_BUNDLE_COMMON_DEFORMATION_2026-09-10.py) and [result](METRIC_BUNDLE_COMMON_DEFORMATION_2026-09-10.json) pass all eight grouped checks: the ten-dimensional Gram determinant, ray pullback, trace/shape coefficients, endomorphism-adjoint cancellation, independent compact-block forms, the two oriented four-plane ideals, homothety density exponent and the independent scalar-response counterexample. An independent internal review found no blocker in the geometric derivations or their physical scope. General claims rely on the explicit analytic arguments above. These algebraic checks and internal reviews do not validate a physical spectrum, vacuum, localization mechanism or observable amplitude.
