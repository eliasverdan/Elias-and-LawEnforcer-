# A common augmented smoothing regulator and an interacting boundary Ward test

Date: 2026-09-08. New successor to [the quantum result](RESEARCH_QUANTUM_2026-09-08.md). Fixed s=1, alpha=1 S2, with all existing fields and the same graph. No canon, frozen input, prior numerical result or physical action is edited. Status: independently reviewed and accepted within the stated auxiliary-regulator/background-Ward scope; see [review](QUANTUM_REGULATOR_NEXT_2026-09-08_REVIEW.md).

**Result.** [THM, in the smooth positive chart and Euclidean prescription stated below] Closed positive auxiliary forms define one background-covariant heat regulator on the actual augmented trace spaces, including the noncommuting K(c) endpoint metric, independent curved sigma, ghosts and physical Real counting. A full-tower heat bound makes a class of one-insertion traces well-defined at finite cutoff. An explicit mixed sigma/gauge/fermion boundary Ward identity includes the coefficient-metric half connection and passes exact algebraic checks. [NEG] This background identity is not the nonlinear quantum BRST identity: a fixed spectral cutoff fails closure under the actual non-Abelian bracket. The full interacting renormalized quantum theory remains open, but a named-regulator proposal has been replaced by a construction preserving the augmented form/trace domains and a computed interacting boundary test. Preservation here does not mean commutation with every physical off-shell strong Euler row.

## 1. Premises, scope and the actual fields

Use [the graph action](FOUNDATION_ACTION_GRAPH_2026-09-07.md), its [variation](FOUNDATION_ACTION_VARIATION_2026-09-07.md), the [completed neutral domain](NEUTRAL_DOMAIN_COMPLETION_2026-09-07.md), and [the interacting gauge complex](INTERACTING_DOMAIN_RESIDUE_2026-09-07.md). In particular the latter's equations (8)-(9) supersede any historical quartet with only diagonal junction ghosts. The local gauge group has independent allowed product-group junction values; its sigma target has dimension eighteen. The 312 c coordinates and this sigma field are different fields. The Wilson coordinate is derived transport of the existing long connection.

Work on a smooth compact Euclidean base X_beta=S^1_beta times the same T3, with specified spin structure, as an **auxiliary infrared prescription** for perturbative ultraviolet analysis. No identification of beta or the torus periods with observations, infinite-volume limit, general Wick rotation of dynamical gravity, or change to the Lorentzian S2 manifold is claimed. Equivalent compactly supported local analysis can later be patched; it is not needed for the finite-cutoff theorem here.

Backgrounds here are smooth bosonic bodies; odd background dependence, if wanted, is treated as formal insertions rather than as a positive Hilbert metric. They have coefficients with b bounded above and below by positive constants, K=L0 exp H(c) uniformly positive, fixed source ranks and geometric reductions, and smooth independent sigma. The statements are local in the existing coefficient/sigma presentation charts; gauge arrows relate their covariant presentations. Every admitted fixed global bundle can be treated by its associated bundles and compatible transition functions, provided it has such a smooth chart of backgrounds. This is not a trivialization or a measure over the space of all bundle sectors.

An auxiliary positive smoothing operator is **not** the full physical Euclidean Hessian. Its auxiliary natural rows are determined by the forms below, not inserted as new Euler equations of S2. The original action, including its source equation, sigma curvature, polarization term, Wilson variations and metric couplings, supplies vertices and the physical leading propagator. Establishing the latter's complete gravitational contour, invertibility and renormalized quantum master identity is a separate obligation. The construction below is a regulator for perturbative contractions when those contractions are supplied; it is not a convergent bosonic path-integral measure.

## 2. Fermions: the metric and trace move together

At each base point the actual augmented Hilbert fibre and first-order internal domain are

    H_F(q) = sum_e L2(I_e, ell_e dr; physical spin/gauge carrier)
                 direct_sum (source fibre, K(q)),
    V_F(q) = { (psi,v): psi is edgewise H1, v=X_sigma psi },
    D_F(q)(psi,v) = (D_internal psi, K^-1(Bv+Y_sigma psi)).       (1)

The source/complement conventions, corrected full neutral far transport and physical two-spin count are precisely those of the cited action/domain notes. There is no extra fermion junction continuity condition. In a fundamental chart the fixed geometric source projection is used and sigma dresses the allowed maps; in a moving-polarization chart X_sigma and Y_sigma move as well. D_internal contains the actual normal connection, radius and mass. The internal Green-form proof applies pointwise with these positive weights. The relation v=X_sigma psi, rather than an eigenvalue-eliminated source equation, is its first-order domain.

Let nabla^bulk be the induced base spin/gauge/volume connection and

    nabla^K_mu v = D_mu v + (1/2) K^-1 (D_mu K) v.              (2)

The source Weyl intertwiner is parallel in the local spin presentation; invariantly its covariant divergence is retained. This is exactly the half connection selected by the symmetrized action. It is metric compatible:

    partial_mu(v^dagger K w)
      = (nabla^K_mu v)^dagger K w + v^dagger K nabla^K_mu w.

Choose one positive regulator mass mu_R and define the auxiliary form

    q_F[psi,v] = integral_X [ ||D_F(psi,v)||_H_F^2
                     + ||nabla^bulk psi||^2
                     + ||nabla^K v||_K^2
                     + mu_R^2 ||(psi,v)||_H_F^2 ].            (3)

Its form domain is the edge/base H1 domain together with v in base H1 and the actual trace constraint in (1). The tangential derivative in (3) need not itself lie in V_F: a covariant derivative of the trace map contributes (D X_sigma)psi and is retained as a coefficient vertex. No assertion that endpoint-only whitening fixes the trace domain is used. The complete neutral realification takes the corresponding sum on the corrected full Nambu carrier, with its conjugate connections; if necessary average the auxiliary form with its antiunitary Real transform. This averaging changes only the regulator, preserves its bounds and gauge covariance, and guarantees that the associated positive P_N commutes with the actual Real involution. It adds no physical carrier.

**Closedness proof.** On a bounded smooth chart, the bulk first-order internal differential expression controls the normal derivative up to an L2 term. Smooth positive weights give equivalent norms. Tangential covariant derivatives control the ordinary tangential H1 norms up to L2 terms. The endpoint derivative controls its base H1 norm. Thus q_F plus a fixed L2 multiple dominates the direct bulk H1 and endpoint H1 norms. Conversely the expression is continuous in those norms, including the endpoint value trace in the finite boundary part. The trace map from bulk H1 to H1/2 on each base endpoint is continuous. Its constraint is closed under convergence in these norms. Completeness follows. Smooth constrained sections are dense in the Hilbert space: independently prescribed endpoint states are approximated by thin smooth bulk collars with matching traces, whose bulk L2 norm tends to zero. The representation theorem defines a positive self-adjoint P_F from (3).

K and B derivatives are not discarded by this construction. In particular

    delta K = L0 integral_0^1 exp((1-u)H) delta H exp(uH) du,   (4)

and delta nabla^K contains both delta(K^-1) and D(delta K), plus the gauge/source-frame variations. Differentiating (3) produces these regulator vertices. A frozen K cutoff omits them.

## 3. Gauge, independent sigma, ghosts, and the remaining fields

Use the actual bulk gauge metric and sigma target metric. In a local orthonormal sigma tangent frame let C_sigma be the metric-normalized infinitesimal action of the allowed junction algebra on the coset; its sign is chosen as in the existing d complex. At U=1 it is the eighteen-row C with C^dagger C=B_g/L0^2 after the stated physical normalizations. Define fibrewise

    H_0 = sum_e L2(I_e, adjoint; physical bulk density),
    H_1 = H_0 direct_sum T_sigma(G_J/H),
    d_q f = (D_r f, C_sigma gamma_J f).                      (5)

Dom d_q has only the actual geometric Dirichlet reductions; allowed junction traces remain independent. Metric integration by parts gives

    d_q^dagger(v,eta) = formal weighted -D_r v,
    P_allow(n rho v + C_sigma^dagger eta)|_J = 0,
    P_allow(n rho v)|_far = 0.                               (6)

All radius/density factors in D_r and n rho are interpreted with the physical measure used in (5). At constant reference this is exactly the existing adjoint row, not a second independently imposed zero-normal or zero-sigma row. Changing an orthonormal tangent frame changes C and eta together. It never replaces curved sigma by independent flat physical fields.

Let nabla_0 and nabla_1 be their background gauge and induced **gauged** sigma Levi-Civita connections along X. The latter uses A_mu and the target Killing action as well as the pullback Levi-Civita connection; an ordinary ungauged derivative under an x-dependent group action would not be covariant. Define

    q_0[f] = ||d_q f||^2 + ||nabla_0 f||^2 + mu_R^2||f||^2,
    q_1[v,eta] = ||d_q^dagger(v,eta)||^2
                      + ||nabla_1(v,eta)||^2
                      + mu_R^2||(v,eta)||^2.                 (7)

Use the closed intersection domains with base H1, including (6) for q_1. The integration in these expressions is over X. Closedness follows as in section 2: d controls the normal derivative of f; d^dagger controls that of v; the finite sigma component is controlled by its base H1 norm; (6) is a closed trace constraint. Resulting P_0 and P_1 are positive self-adjoint. Use P_0 for the complex internal ghosts and for each base-vector gauge component, with its tensor connection; use P_1 for the normal-gauge/sigma coordinates. Their equality with the simple physical product Hessians is asserted only at the constant flat reference. On a general background, base-curvature terms and physical Hessian mixing remain vertices from S2. In particular it is not asserted that replacing d by D makes an arbitrary interacting curvature complex nilpotent.

For c, b and the independent base tensor metric fluctuations use positive covariant base H1 forms with the chosen positive target/background bundle metrics. A positive auxiliary metric-fluctuation norm does not rotate the negative conformal physical Hessian or make its integral convergent. The diffeomorphism ghost uses the covariant base-vector H1 form. The relative PQ gauge ghost obeys its actual endpoint-identity Dirichlet condition; the relative connection uses its matching gauge-fixed form domain. For Q use the form domain of its leading kinetic energy; the inhomogeneous J sources are vertices/tadpoles, not a homogeneous Dirichlet replacement for its variations. At a sourced background its mixing with b and the other retained fields remains in the physical action. Auxiliary direct summation does not assume that this mixing vanishes.

All these forms use the **same** mu_R and cutoff scale Lambda. No additional propagating field, independent Wilson Higgs, independent fermion endpoint species, changed alpha or changed short length is introduced. Gauge-fixing auxiliaries, if retained, are the usual nonpropagating BRST pairs and are normalized algebraically; they are not extra physical species.

## 4. Full-tower control and exact background covariance

Let P be this statistics-labelled direct sum, and define

    C_Lambda(q)=exp[-P(q)/(2 Lambda^2)].                      (8)

No graph tower is truncated. Every eigenmode, including physical/kernel modes, is retained. mu_R merely makes the auxiliary smoothing operator strictly positive; it is not added to the physical action or used to give a residual Gauss mode a fake physical inverse. Genuine kernels of the physical propagator still require their residual/collective measure and complementary inverse.

There are constants a,b>0, uniform on bounded smooth positive coefficient charts, such that the direct relaxed bulk/base H1 form is bounded by a q+b||.||^2. Relaxing the trace and joint sigma constraints leaves a finite sum of ordinary bulk five-dimensional H1 spaces and boundary four-dimensional H1 spaces. The min-max principle against their Neumann/base Laplace spectra therefore gives

    N_P(E) <= C (1+E)^(5/2),
    Tr exp(-tP) <= C' exp(-mu_R^2 t/2)(1+t^(-5/2)), t>0,      (9)

after harmless adjustment of constants and the shift in the comparison. The endpoint E^2 contribution is included in the larger exponent. These are existence bounds on each compact chart, not certified numerical constants. The density/length conversion is fixed s=1, not a uniform collapsing-edge limit.

For an insertion V bounded relative to the form of P, write

    B=P^(-1/2) V P^(-1/2), ||B||<infinity.

Then the regulated trace is defined as Tr[B P exp(-P/Lambda^2)]. Its omitted contribution above auxiliary eigenvalue E is bounded by

    |tail_E| <= ||B|| exp[-E/(2Lambda^2)]
                          Tr[P exp(-P/(2Lambda^2))].         (10)

The right side is finite by (9). Higher fixed differential-order insertions use a corresponding higher power of P when its graph-norm bound has been proved. No such bound is assumed for arbitrary vertices of unlimited order. This suffices for the one-insertion test below and the first coefficient variations of the displayed first-derivative forms.

Let u be an allowed smooth background gauge transformation, transforming the entire background q, including sigma, K/B, source maps and connection. Its tangent action U_u is an isometry between the varying Hilbert fibres. It maps the trace relation in (1) to the transformed trace relation. In (5)-(6), C and the sigma tangent vector transform together, so it maps the joint adjoint row exactly. Metric compatibility of (2) and invariance of the target Levi-Civita connection give

    q_{u.q}[U_u phi]=q_q[phi],
    P(u.q)=U_u P(q) U_u^-1,
    C_Lambda(u.q)=U_u C_Lambda(q) U_u^-1.                    (11)

The operator/domain equalities follow from the closed forms, rather than an unsupported manipulation of differential expressions with moving boundary conditions. This proves background covariance on arbitrary smooth admitted backgrounds in this chart, not just their constant gauge orbit. The same argument applies to base diffeomorphisms for these auxiliary geometric forms, where the full background metric and volume are transformed.

For a form insertion that transforms as V(u.q)=U_u V(q)U_u^-1, its finite-cutoff trace is invariant. In one fixed local trivialization put dot U=T, so dot P=[T,P], dot V=[T,V]. Duhamel's formula gives

    dot exp(-tP) = -integral_0^t exp[-(t-s)P] dot P exp(-sP) ds
                = [T,exp(-tP)].                             (12)

Hence the full one-insertion identity is

    dot Tr(exp(-tP)V)
       = Tr([T,exp(-tP)]V + exp(-tP)[T,V]) = 0.              (13)

Use its form-sandwiched definition when V is unbounded. Smooth multiplication generators preserve the relevant form cores, and (9)-(10) control the trace products; equivalently prove the finite-dimensional identity then use these dominated heat bounds. The first term in (13) is the **regulator insertion**. Dropping it while varying only the physical vertex need not give zero. A transported finite spectral subspace gives the same background identity, but a fixed one generally does not.

This is a valid common smoothing prescription for perturbative propagator contractions C_Lambda G C_Lambda and the S2 vertices, whenever the physical gauge-fixed complementary G has been defined with suitable form bounds. All finite-order graphs then still require their individual convergence/power-counting estimates; (13) alone is not a theorem for every interacting graph or every counterterm. The invariant sigma volume and K-induced physical fermion normalization are transported with the regulator. The magnitude weights are +1/2 per real bosonic log determinant, -1 per complex ghost log determinant, -1/2 for a physical complex Dirac squared operator, and -1/4 for a redundant Real/Nambu squared operator. The latter is used exactly once on the completed carrier. It fixes magnitude counting and does not choose its Pfaffian phase.

## 5. An explicit interacting boundary one-insertion identity

The natural fermion boundary Euler row, in a parallel source Weyl frame, is

    E(x)=i K s^mu D_mu x +(i/2)(D_mu K)s^mu x - Bx-y.         (14)

It is the actual action equation; spin/volume/source-frame divergence terms are understood covariantly. Take an arbitrary infinitesimal allowed junction generator T(x), anti-Hermitian in its actual representation. Sigma dressing forces

    delta x=T x, delta y=T y, delta K=[T,K], delta B=[T,B],
    delta A_mu=[T,A_mu]-partial_mu T.                       (15)

Thus delta(D_mu x)=T D_mu x and delta(D_mu K)=[T,D_mu K]. Inserting into (14) gives, term by term,

    delta E = T E.                                         (16)

This is already a mixed boundary gauge/sigma/fermion Ward identity at one gauge insertion. It holds with nonconstant, noncommuting K(c), with B bridges, and off shell in x; it is not a statement that all field Euler rows vanish. The action-level identity is S_,IJ R^J+S_,J R^J_,I=0. Dropping the second term off shell would give an incorrect stronger claim.

A useful nontrivial coefficient test differentiates this identity once in a physical c direction. Set J=delta_c K (given by (4)) and L=delta_c B. At a fixed fundamental source chart,

    V_c x = i J s^mu D_mu x +(i/2)(D_mu J)s^mu x - Lx.       (17)

The sigma/gauge transformation of this vertex includes delta J=[T,J], delta L=[T,L], and the induced connection. Direct substitution gives

    delta_g(V_c x)=T(V_c x).                                (18)

Consequently the physical one-coefficient boundary insertion and its regulator variation obey the finite-cutoff cancellation (13) when included in a covariant squared-Hessian insertion. This proves the required covariance of this vertex; it is not a computed renormalized coefficient or a proof of the fermionic determinant phase. For the magnitude insertion use delta_c(D_E^dagger D_E) with both terms and the varying metric/trace identifications; (17) is its boundary first-order constituent, not the whole squared operator.

**Diagnostic that detects an omitted derivative vertex.** Suppose K transforms by [T,K], but a purported one-insertion computation freezes the induced variation of the half-connection coefficient D_mu K. Relative to the complete variation its missing contribution is

    (i/2)[T,D_mu K]s^mu x.                                 (19)

If instead it differentiates partial_mu K but freezes the associated delta A_mu inside its covariant derivative, its error on an A=0 background is

    (i/2)[partial_mu T,K]s^mu x.                            (20)

These are different mistakes. A constant K background detects the second one but cannot detect the first. The checker uses variable noncommuting K and T to detect both. Merely deleting the half-connection term **from the entire action and transforming the remaining K D term consistently** still gives a gauge-covariant equation, but it is a different, non-symmetrized physical action and fails the selected metric/probability identity. Gauge covariance alone cannot determine its required one-half coefficient. This distinction prevents a false Ward-based derivation of that coefficient.

The accompanying exact SymPy test takes one tangential coordinate, a positive two-by-two noncommuting K(t), anti-Hermitian varying T(t), Hermitian B(t), and generic complex x(t),y(t). It verifies (16), the Frechet identity (18), metric compatibility of (2), both nonzero defects (19)-(20), and the two-term regulated trace cancellation on a noncommuting finite matrix witness. The matrix witness tests the algebraic cancellation only; the analytical full-tower argument is (9)-(13). It is not a substitute for the actual graph form proof. The two-by-two data are an algebraic transcription witness, not a claim that an arbitrary such matrix is an allowed S2 coefficient block; physical insertions always retain the actual representation/chirality supports.

## 6. Two explicit obstructions that still matter

**Separate bulk/endpoint smoothing exits the fermion domain.** In a permitted fixed left-source block on a unit interval take psi=(cos(n pi r),0), with its augmented source coordinate equal to its trace. It belongs to (1). Apply a bulk Neumann scalar heat cutoff and an unrelated identity cutoff to the endpoint coordinate. At r=0 the new bulk source trace is exp[-t n^2 pi^2], while its alleged endpoint coordinate is 1. For n>0,t>0 they differ. This is a strict domain failure before computing a determinant. It does not say that every scalar heat operator is forbidden: the augmented operator in sections 2-4 evolves its endpoint state jointly and preserves its own trace form domain.

**Nonlinear quantum BRST does not close in a fixed cutoff subspace.** On any base circle, let two ghost components be c=eta_1 T_1 exp(iNx)+eta_2 T_2 exp(iNx), with independent Grassmann eta_i and two actual noncommuting allowed SU(2) generators. The BRST term -[c,c]/2 contains a nonzero eta_1 eta_2 [T_1,T_2] exp(2iNx). A fixed Fourier/spectral cutoff retaining |k|<=N removes this component. The allowed transformations can be chosen inside the common diagonal SU(2), constant in graph distance, so this is an actual S2 subalgebra witness; no toy replacement of the gauge group is used. The ghost quadratic generator with a smooth heat cutoff also does not turn this bilinear product into an exact derivation of the smoothed algebra. For heat multipliers h(k)=exp(-t k^2),

    h(2N)-h(N)^2 = exp(-4tN^2)-exp(-2tN^2) != 0.             (21)

A background transformation changes q and the cutoff together as in (11). A quantum BRST transformation holds the chosen background fixed and transforms the integration variables nonlinearly. Equations (11)-(18) prove the first identity; (21) shows why they cannot prove the second. For a quadratic regulating term Delta S=1/2 <phi,R(q)phi>, its fixed-background BRST variation contains <s phi,R(q)phi> (with the graded counterpart for ghosts). With s phi=D_q c+[phi,c]+... this supplies both linear and nonlinear cutoff insertions. It is not generally zero. The regulated master/Slavnov identity must retain this breaking and the Jacobian, then establish restoration by the permitted boundary/bulk/Wilson counterterms, or use a separately constructed exact BV pushforward. No calculation here proves that restoration or identifies all anomaly classes.

The actual boundary algebra brings more requirements than (21): K/sigma/source-map vertices, the joint sigma row, residual finite Gauss measure and physical mixed metric/PQ terms must occur in the same restoration identity. The full graph tower remains present in the smoothing scheme, but taking Lambda to infinity still requires the counterterms and estimates described in the preceding quantum ledger.

## 7. What has closed and what has not

Closed here, within the stated compact Euclidean smooth positive chart: a common self-adjoint auxiliary regulator from closed forms on the actual augmented spaces; full-tower finite-cutoff bounds; domain-exact background covariance; the explicit K(c)/sigma/fermion boundary coefficient Ward identity; two distinct omitted-vertex controls; and explicit bulk/endpoint and nonlinear-BRST cutoff obstructions. These are constructions and equations, rather than an assumption that a formal supertrace is enough.

Still open: the complete physical Euclidean Hessian and graviton contour; all interacting loop graphs and quantum BV restoration; admissible local/nonlocal counterterm coefficients and matching; uniform approach to rank/length/enhancement boundaries; infinite-volume continuation; residual measure over every stratum; faithful global-bundle determinant/Pfaffian phases and large transformations; and a nonperturbative/UV completion. A positive squared operator determines a determinant magnitude, not a sign or eta phase. The new regulator mass and shape are auxiliary subtraction choices and supply no physical measured input.

Primary sources checked for scope: [Freire, Litim and Pawlowski, background gauge invariance and modified Ward identities](https://arxiv.org/abs/hep-th/0009110) distinguishes background symmetry from cutoff-modified quantum identities; [Moss, BRST-invariant boundary conditions and strong ellipticity](https://arxiv.org/abs/1301.0717) shows why symmetry is not an ellipticity theorem; [Witten, Fermion Path Integrals and Topological Phases](https://arxiv.org/abs/1508.04715) treats the phase information absent from positive determinant magnitudes. These works do not prove the S2 augmented-domain construction, which is derived above.

Artifacts: [checker](QUANTUM_REGULATOR_NEXT_2026-09-08_CHECKS.py), [result](QUANTUM_REGULATOR_NEXT_2026-09-08_RESULT.json). No prior result is rerun or rewritten.



