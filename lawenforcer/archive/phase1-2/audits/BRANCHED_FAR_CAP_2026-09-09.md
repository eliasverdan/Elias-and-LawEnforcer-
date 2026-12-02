# Branched far boundary: derived responses, but no unavoidable broken vacuum

9 September 2026. Continuation of the metric-bundle common-origin construction. This is a new restricted quadratic module, not a numbered framework gate or a completed physical vacuum.

**The construction makes one substantive advance:** a declared local branched geometry fixes the far fermion response, its pole residues, and the tree-level gauge response together. Already two branches cross the reflection-sign threshold that an ordinary scalar collar cannot cross. **It does not solve vacuum selection.** The registered angular calculations found symmetric endpoint minima, and an exact theorem proves an open symmetric-vacuum region for every finite branch count. The branch length and the physical origin of the vertex rule remain independent inputs.

## 1. What the explicit far mediator established

For a positive-norm localized Dirac mediator with mass M and mixing residue sigma=|mu|^2, the equal selected-source load is

    K_F(p^2)=sigma/(p^2+M^2),       z=p K_F.

For a massless transparent core, put S=sinh(pT), C=cosh(pT), x=sin^2(theta/2). Its angular characteristic is

    D(p,x)=(S+z C)^2+(1-z^2)x.

Consequently a reflection-sign change requires sigma/M>2. A self-adjoint positive-norm bulk-plus-mediator action permits this, but does not determine sigma/M. The actual G boundary permits separate chiral/representation parameters; a complete parent representation alone does not force the two Lorentz mixing structures to coincide. The complete massive caps must accompany the reduced kernel.

An exact single free collar instead gives pK_F=tanh(p delta)<1. Its poles and residues are correlated below the required threshold. A specified one-cell midpoint discretization saturates the threshold without an open sign-change band. Moreover, a mediator's loop gauge threshold cannot be inserted as an independent tree modification of the leading one-loop angular calculation.

These points are derived in the [far-mediator fermion](FAR_MEDIATOR_WILSON_2026-09-09_FERMIONS.md), [matching](FAR_MEDIATOR_WILSON_2026-09-09_MATCHING.md), and [gauge/origin](FAR_MEDIATOR_WILSON_2026-09-09_GAUGE.md) audits. They motivate changing the actual far domain rather than fitting M and mu.

## 2. A common geometric construction

Keep the transparent massless H core, length T, its short-far Gs reduction and its long-far G reduction. Attach N identical terminal G intervals of length delta to the long-far root. Use the same inherited common-trace gauge density rho and canonical Dirac normalization on all edges. The terminal branches carry the full source representation restricted to G, with three common families.

The new vertex rule is specific. For the P+ sector, left source amplitudes are continuous and complementary right fluxes sum; for P-, right sources are continuous and complementary left fluxes sum. At each leaf the complementary chirality vanishes. Gauge G values are continuous, their fluxes sum, and leaves are Neumann. Core H/G values remain Dirichlet at the physical G root.

The signed Dirac Green form cancels, the constraints are maximal isotropic, and the sum of edge norms is positive. The gauge operator is the positive graph operator d-dagger d with its paired normal/ghost domain. Thus this is a consistent classical quadratic graph. It is not transparent serial propagation through a single H interval, so the previous single-collar product bound does not apply.

There is an essential qualification: unit source transmission is a **declared Kirchhoff vertex axiom**. G symmetry and branch permutation symmetry also allow weighted transmission alpha, giving K_F=N|alpha|^2 tanh(p delta)/p. They do not independently select alpha=1. Nor has this graph been obtained as a smooth solution of the framework's gravitational equations. See the [domain audit](BRANCHED_FAR_CAP_2026-09-09_DOMAIN.md).

Self-adjoint Dirac matching on metric graphs is an established mathematical setting; general treatments include [Adamyan et al., Dirac-Krein systems on star graphs](https://arxiv.org/abs/1608.05865) and [Richtsfeld, Boundary Value Problems for Dirac Operators on Graphs](https://sigma-journal.com/2024/022/). The particular G-polarized domain, group factors and vacuum calculation here are derived in the attached audits, not taken as consequences of those papers.

## 3. What is actually derived

Eliminating the branches with their physical leaf conditions gives

    K_F(p^2)=N tanh(p delta)/p,
    z(p)=N tanh(p delta),
    N_G,load(p)=rho p^2 K_F(p^2).

This is a tree-level relation between the sectors. There is no remaining independent gauge/fermion load ratio within the declared common action.

The exact positive pole expansion is

    K_F(p^2)=sum_(n>=0) mu_n^2/(p^2+M_n^2),
    M_n=(n+1/2)pi/delta,
    mu_n^2=2N/delta,
    mu_n^2/M_n=4N/[(2n+1)pi].

For N=2, the lowest ratio is 8/pi>2. More generally the full response changes reflection sign at

    p_c=atanh(1/N)/delta,                 N>1.

These are the poles and source overlaps of the eliminated branch Green function. The masses of the coupled symmetric sector must still be obtained from the full characteristic; one must not identify all these kernel poles with its final mass eigenvalues. Orthogonal branch combinations do have the corresponding angle-independent half-integer towers.

With C_delta=cosh(p delta), S_delta=sinh(p delta), the complete fermion characteristic per internal pair is

    D_full=C_delta^(2N-2) {
        (S C_delta+N C S_delta)^2
        +(C_delta^2-N^2 S_delta^2)x }.

The prefactor retains the orthogonal branch modes. At N=1 this is exactly sinh^2[p(T+delta)]+x. At p=0 the characteristic is x; there are no new zero modes. At alignment the inherited opposite-chirality zero amplitudes have norm proportional to T+N delta. Their residual-group representations need not coincide. The angular multiplicity remains 24 core pairs, not 24N.

The complete gauge matrix contains the 21 short-far, 12 root and 12N leaf values. Its leaf Schur complement derives

    F_W=1/[2 sinh^2(pT)(1+N coth(pT)tanh(p delta))],
    F_Z=(8/5)F_W.

The relative angular determinant is (1+F_W sin^2 theta)^2(1+F_Z sin^2 theta). The graph index remains h0-h1=8: (h0,h1)=(12,4) at enhanced endpoints and (9,1) generically. The added G trees introduce massive towers but no additional Wilson zero modes. Full derivations and cap accounting appear in the [fermion](BRANCHED_FAR_CAP_2026-09-09_FERMIONS.md) and [gauge](BRANCHED_FAR_CAP_2026-09-09_GAUGE.md) notes.

## 4. The complete angular test

With fixed N, delta, T and rho, subtract V(0) and use

    q=(1-z^2)/(S+z C)^2,
    V_F=-(6/pi^2) integral_0^infinity p^3 log(1+xq) dp,
    V_G=(3/(16pi^2)) integral_0^infinity p^3 {
        2log[1+4x(1-x)F_W]+log[1+4x(1-x)F_Z] } dp.

The gauge term is nonnegative and vanishes at both symmetric endpoints. No prescribed angular selector is included.

The [registration](BRANCHED_FAR_CAP_2026-09-09_REGISTRATION.md) preceded the scan. T=1.25; N in {1,2,3,4,8,16,64}; delta/T in {1/64,1/16,1/4,1,4}. None of these 35 cases returned a broken lowest point. For each N>1 there is a unique delta where the two fermion endpoint energies coincide: the endpoint ratio decreases strictly as delta increases, crossing from an x=1 preference to an x=0 preference. Because the gauge energies at endpoints are equal, these are also equal-total-endpoint geometries.

Those lengths were calculated as **diagnostics**, not selected by dynamics or fitted to an observed angle. At each balance, and at 0.9 and 1.1 times it, the registered search again found symmetric lowest points: 18 further cases.

| N | Equal-endpoint delta/T | V_F(pi/2) | V_G(pi/2) | Total V(pi/2) |
|---:|---:|---:|---:|---:|
| 2 | 0.3282232586 | -0.0013847014 | 0.0109470134 | 0.0095623119 |
| 3 | 0.2009466663 | -0.0015774576 | 0.0109621763 | 0.0093847187 |
| 4 | 0.1466549481 | -0.0016426499 | 0.0109671946 | 0.0093245447 |
| 8 | 0.0714981937 | -0.0017045445 | 0.0109719125 | 0.0092673680 |
| 16 | 0.0355292425 | -0.0017198793 | 0.0109730747 | 0.0092531954 |
| 64 | 0.0088653059 | -0.0017246605 | 0.0109734366 | 0.0092487761 |

Energies use the stated T=1.25 units and V(0)=V(pi)=0 at balance. Every balance search found one interior stationary maximum, with both endpoints stable. For example N=2 has that maximum at theta=1.5911674772 and V=0.0095660366. The fermion sector alone benefits from an intermediate angle, but the derived gauge cost exceeds that benefit at these geometries.

These are finite numerical results. They do not exclude a broken minimum at all other N and delta. The [saved scan](BRANCHED_FAR_CAP_2026-09-09_RESULT.json) preserves every case and the [validation](BRANCHED_FAR_CAP_2026-09-09_VALIDATION.json) records separate adaptive integrations.

## 5. An exact surviving symmetric-vacuum region

There is a stronger conclusion than the unsuccessful sampled points:

    For every finite integer N>=1,
    0<delta/T<=1/(16N)
    implies theta=pi is the strict global angular minimum.

This is sufficient, not a sharp boundary. It holds with any nonnegative gauge angular term that vanishes at the two endpoints, including the actual branched gauge action.

To prove it, write u=pT, c=N delta/T and z=N tanh(u delta/T)<=cu. The fermion endpoint derivative has sign opposite to

    I=integral_0^infinity du u^3 (1-z^2)/(cosh u+z sinh u)^2.

If c<=1/16, the contribution on 0<=u<=1 is at least 15/[68 cosh^2(1)]. Negative contributions can occur only beyond u=16 and their magnitude is at most

    integral_16^infinity du u^3 csch^2 u
    <= exp(-32)(2*16^3+3*16^2+3*16+3/2)/(1-exp(-32))^2.

Even a weaker rational estimate gives I>61423/1114112>0. Thus V_F'(1)<0. Strict convexity in x then implies V_F'(x)<0 on the entire interval. Adding V_G>=0 cannot defeat the strict x=1 minimum.

For N>=2 this region still has a reflection-sign change at sufficiently high momentum. Therefore **a derived sign change is demonstrably insufficient for unavoidable electroweak breaking**, even after the sectors are linked. For N=1, the stronger exact complete-interval result gives the symmetric pi vacuum at every positive delta.

## 6. Relations and remaining physical freedom

Let k=K_F(0)=N delta. The declared geometry gives

    k M_0=N pi/2,
    g_C^-2=g_W^-2=rho(T+k),
    g_Y^-2=(5/3)rho(T+k),
    f_theta^2=2rho/T.

The last three equations use the existing Higgs normalization. They imply g_W^2 f_theta^2=2/[T(T+k)] and the formal aligned matching value sin^2 theta_W=3/8. The pole expansion around alignment also gives

    m_f^2=theta^2/[4(T+k)^2]+higher orders,
    m_W^2=theta^2/[2T(T+k)]+higher orders,
    lim_(theta->0) m_f^2/m_W^2=T/[2(T+k)].

These are conditional spectral and tree matching identities of this universal massless module. They are not observed fermion-mass predictions, running-coupling results or relations selected by an established broken vacuum. The branch count, k/T, scale and transmission axiom still require a physical origin.

In particular, the angularly subtracted potential cannot select delta. Absolute branch caps depend on delta and must be restored; the local action also permits an independent renormalized branch vacuum density, contributing N epsilon_5,G delta to the four-dimensional energy. That unknown coefficient shifts the branch-length force. Setting it to zero is a matching condition. Casimir stabilization is possible to investigate after such matching, but cannot be inferred from the relative angular determinant alone. The [domain audit, section 7](BRANCHED_FAR_CAP_2026-09-09_DOMAIN.md) spells out the heat-kernel and scaling argument.

## 7. Verification and next construction criterion

The supplemental validation passed 126/126 checks, including 72 complete fermion amplitude matrices (maximum absolute log-determinant error 1.78e-15), positive spectral remainders, exact single-branch identities, the linked response, six order-64/order-128 endpoint-balance comparisons, and independent adaptive energy/slope integrations (maximum difference 5.13e-14). No adaptive-integration warnings occurred. The two validation case-count labels were corrected after the run; no numerical value was changed. The independent [gauge validation](BRANCHED_FAR_CAP_2026-09-09_GAUGE_CHECKS.json) passed all 54 full-matrix comparisons: maximum angular log-ratio error 9.22e-12 and maximum absolute cap/Schur log-determinant error 3.80e-11, below the registered 2e-9 tolerance. Every tested full matrix was positive definite. An earlier 36-point gauge check is preserved separately as _GAUGE_CHECK.json; those preliminary points are not counted as additional vacuum cases.

The next construction must do more than amplify identical full branches. It must derive a restriction that excludes the proven short-branch symmetric region and then pass the actual combined angular and geometric vacuum test. A physical embedding or vertex sector that fixes different relative gauge and fermion source strengths is another concrete possibility; it would need a new action/domain derivation and complete mode counting. Merely inserting a new continuous load ratio or selecting the endpoint-balance length would reintroduce the freedom we are trying to remove.

The [independent review](BRANCHED_FAR_CAP_2026-09-09_REVIEW.md) found no blocking error within this stated scope. The [run log](BRANCHED_FAR_CAP_2026-09-09_RUN_LOG.md) records registrations, execution and output provenance.

The present result establishes a usable common-origin response model and an exact counterexample region. It does not establish stable electroweak breaking, a stabilized branch geometry, radiative closure, or a new unavoidable observable relation.
