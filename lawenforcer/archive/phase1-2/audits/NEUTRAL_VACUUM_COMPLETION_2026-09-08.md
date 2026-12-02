# Completion of the conditional messenger Casimir energy and stress

8 September 2026. Successor to [the partial graph-winding calculation](PHOTON_VACUUM_MATCHING_2026-09-08.md). Same selected complex messenger, sourced natural row, Einstein frame and fixed physical masses. No old input/result or action coefficient is changed.

**[THM/COND]** The complete nonlocal finite Casimir part of the conditional complex-Q determinant on R_tau times the retained rectangular T³ is calculated below, after subtraction of its two zero-image local heat terms. The omitted graph-zero/base-image and endpoint contributions from the prior pass are now included. All finite-period derivatives are strictly positive. Their associated rho+p_i cannot be changed by base-local generally covariant counterterms at the same flat constant-field background. This completes a conditional determinant factor and its finite-volume stress, not the remaining coupled Schur determinant, state selection or observed quantum vacuum.

## 1. Definition and complete image formula

The physical Einstein masses are mu_n²=m²/b+(npi)²/(L0²b³), n>=0, as previously derived. The complex multiplicity is two real fields with one-half each. Define ell=L0 b^(3/2), mu=m/sqrt(b), R_j²=sum_i P_i²j_i², and

    d_kj²=ell²k²+R_j²/4,
    I_nu(mu,d)=integral_0^infinity ds s^(-nu-1) exp(-mu²s-d²/s).

The Neumann heat trace is one-half the full integer graph trace plus one-half. Combining it with the exact spatial Poisson sum and subtracting only the graph/base zero-image bulk and endpoint pieces gives

    V_Q,Cas = -ell/(32pi^(5/2)) sum_{(k,j) in Z x Z³, (k,j)!=0} I_(5/2)(mu,d_kj)
              -1/(32pi²) sum_{j in Z³, j!=0} I_2(mu,R_j/2).           (1)

This is the whole nonlocal Casimir part of this conditional factor. In particular it includes k=0,j!=0 in the bulk sum and the endpoint-base-image term. The two subtracted local heat pieces carry the bulk and endpoint vacuum counterterms and finite local matching. Their values have not been proved zero in the physical theory; (1) is an explicitly defined subtraction component. The term k!=0 reproduces the prior graph-winding result, including all its base images.

The exact kernels are

    I_(5/2)=sqrt(pi) exp(-2mu d)[mu²/d³+3mu/(2d⁴)+3/(4d⁵)],
    I_2=2mu² K_2(2mu d)/d².                                      (2)

The proper-time integral identity follows from [NIST DLMF 10.32.10](https://dlmf.nist.gov/10.32.E10); the heat-image split is direct Poisson summation, with local boundary bookkeeping as in [Vassilevich, section 4](https://arxiv.org/html/hep-th/0306138v3). Neither source supplies S2-specific multiplicities: those follow from the actual conditional complex Neumann operator. Positive m,b,P_i ensure local uniform exponential convergence, including all fixed finite derivatives.

## 2. Stress and the local-counterterm obstruction

Every term in (1) is negative. Differentiating its proper-time representation with respect to P_i inserts -P_i j_i²/(2s) and cancels the negative overall sign. Thus

    partial_{P_i} V_Q,Cas >0                                      (3)

at every finite positive period. This now holds for the complete conditional finite-volume term, not merely the previous positive-graph-winding subset. The omitted conditional local terms have no P_i dependence at fixed b,m and hence cannot change (3).

For a static rectangular torus, rho=U_T and p_i=-U_T-P_i partial_{P_i}U_T. Therefore

    rho_Q+p_Q,i = -P_i partial_{P_i}V_Q,Cas <0.                   (4)

At a fixed constant-field flat background, any generally covariant term local on the base is either a vacuum density or contains curvature/derivatives/field strengths. A vacuum density has rho+p_i=0. The first metric variations of the remaining terms vanish on this background (total derivatives do not contribute on the closed torus); scalar-dependent curvature coefficients are constant there. Allowed graph-nonlocal Wilson functions still multiply a base-local density and are period independent at fixed background. Consequently **no such finite local counterterm can adjust (4)** while that background and vacuum state are held fixed. This statement assumes the selected base-local EFT class; adding explicit base-torus nonlocal state/functionals would be additional physical data.

This is not a claim that the full S2 spectrum cannot balance the stress. Fermion, gauge, mixed and other neutral determinants may compensate it, and an evolving metric can respond to it. It states precisely why choosing local photon/potential/curvature counterterms is insufficient by itself to complete a static finite-volume vacuum fit. If scalar backgrounds are re-extremized, the envelope theorem retains the explicit period derivative at their extremum; changing the selected background is a separate coupled solution, not cancellation by a local counterterm at the old point.

## 3. Numerical completion and analytic image tail

Use the already declared example mL0=2,b=1,P_i=2pi L0, with fixed physical Einstein periods in the b derivative. Summing |k|<=10 and |j|_infinity<=10, and restoring L0^-4, gives

| Component | L0⁴ times its energy density |
|---|---:|
| Prior nonzero graph winding, all base images | -0.000900413700800685324 |
| Graph-zero bulk term, nonzero base images | -0.0000000107889814210984 |
| Endpoint term, nonzero base images | -0.0000000220129634511166 |
| Complete finite sum | -0.000900446502745557539 |

The omitted energy is negative with absolute bound less than 1.557e-19 L0^-4. Analytic differentiation of (2) gives the ordinary numerical values

    L0⁴ partial_b V_Q,Cas = 0.00773150565025158,
    L0⁴ P_i partial_{P_i}V_Q,Cas = 2.23484114571808e-7

for each of the three equal periods. After a purely local energy cancellation the pressure in each direction is therefore approximately -2.23484114571808e-7 L0^-4. It is nonzero; its sign follows from (3), not numerical differentiation. The derivative values are finite-sum numerical diagnostics; the quoted energy tail is not silently a derivative tail or a directed arithmetic enclosure.

For completeness, put d_min=min(ell,P_min/2). The four-dimensional integer shell count is (2n+1)^4-(2n-1)^4=64n³+16n<=80n³. Using (2), the bulk energy tail beyond shell N is bounded by

    C_b exp[-2mu d_min(N+1)]/[1-exp(-2mu d_min)],
    C_b=5ell/(2pi²)[mu²/d_min³+3mu/(2d_min⁴)+3/(4d_min⁵)].         (5)

For the endpoint term let d_e=P_min/2. The three-dimensional shell count is <=26n². From K_2(z)=integral_0^infinity exp(-z cosh t)cosh(2t)dt, cosh t>=1+t²/2 and cosh(2t)<=exp(2t),

    K_2(z)<=sqrt(2pi/z) exp(-z+2/z), z>0.

Completing the Gaussian square proves this deliberately loose bound. Thus the endpoint tail has the same geometric form with d_e in place of d_min and

    C_e=26mu²/(16pi²d_e²) sqrt[pi/(mu d_e)] exp[1/(mu d_e)].       (6)

The numerical sum is performed at 35-digit precision, with cubic image degeneracies grouped exactly. Thirteen controls verify Bessel derivative/proper-time identities, recovery of the old subset, nested sums within (5)-(6), signs and shell counts. Nested derivative values agree to about 6e-19, as a convergence diagnostic. No new observed datum is used.

## 4. Coupled interpretation and remaining requirements

The source profile is shifted once and contributes its classical energy once. The full quantum block obeys det H_full=det H_QQ det(H_rest-H_rest,Q H_QQ^-1 H_Q,rest). Formula (1) belongs only to the first factor; it must not be added to an unreduced full determinant containing the same Q. The second factor still carries the mixed radion/PQ/gravitational response and source dependence. Local finite matching can change the total radius tadpole and energy, but cannot directly change the finite-period combination (4) at the same background.

The calculation completes the previously partial conditional messenger Casimir contribution and strengthens its stress test. Full quantum-vacuum completion requires the remaining determinant/state contributions and their stress, as well as the physical propagator/contour and quantum gauge identities. An absolute photon calibration cannot supply those missing terms, and a positive scalar block cannot replace the metric equations.

Artifacts: [checker](NEUTRAL_VACUUM_COMPLETION_2026-09-08_CHECKS.py), [result](NEUTRAL_VACUUM_COMPLETION_2026-09-08_RESULT.json). Prior artifacts remain unchanged.
