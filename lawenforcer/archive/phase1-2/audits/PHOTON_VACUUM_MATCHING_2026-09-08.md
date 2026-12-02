# Photon matching, the gravitational vacuum equations, and a calculated messenger tadpole

8 September 2026. New successor calculation for the unchanged selected S2 action. Read with [physical calibration](PHYSICAL_CALIBRATION_NEXT_2026-09-08.md), [the mixed determinant](RESEARCH_QUANTUM_2026-09-08.md), and [the auxiliary regulator construction](QUANTUM_REGULATOR_NEXT_2026-09-08.md). No selected coefficient, Card, frozen benchmark, or classical source row is changed.

**Result [COND/THM].** The existing neutral complex messenger supplies an explicitly computable finite graph-winding contribution to the one-loop vacuum energy and radion tadpole. Its conditional determinant produces no electromagnetic kinetic threshold. On the actual finite spatial torus it also produces period-dependent stress which a cosmological constant alone cannot cancel. Thus charge normalization, radius stationarity, and the gravitational vacuum equations are independent matching conditions already in a calculable sector of this action. The complete coupled quantum vacuum remains open; this is not an observed fit or a controlled Planck-energy expansion.

## 1. Coupled equations and which frame is held fixed

Use Einstein metric g_E=b g_J, dimensionless radius b, and fixed dimensional L=L0, m=m_Q, M, m_r, J0,J1. The physical Einstein torus periods P_i are metric data, independent of L and held fixed in a partial b derivative. Let phi denote every retained scalar/background coordinate, including the coefficient and actual holonomy/sigma coordinates; the messenger may be eliminated once using its natural sourced equation. A quantum-corrected extremum must also satisfy the complementary profile and gauge equations. Restricting to the old target branch is a conditional test, not permission to omit those equations in a complete fit.

For the **local two-base-derivative part** of the effective action write

    Gamma_loc = integral sqrt(-g) [F(phi) R/2 - U(phi)
                                  - Z_gamma(phi) F_em^2/4 + ...].       (1)

Here F_tree=M² in Einstein coordinates and Z_tree=17b/3 in the fixed charge convention. The vacuum has F_em=0. For constant phi in a maximally symmetric geometry, at this derivative order,

    F R = 4 U,
    U_,a - (R/2) F_,a = 0,
    equivalently partial_a(U/F²)=0.                                   (2)

The first equation is the metric equation, not an optional subtraction. Curvature-squared insertions and nonlocal curvature terms require their own consistent variations if retained. At a flat local vacuum, (2) reduces to U=0 and U_,a=0; curvature corrections do not justify dropping the vacuum-energy condition. At nonzero curvature, imposing U_b=0 alone generally misses F_b R/2. These equations describe local covariant terms; they do not represent the finite-torus stress by a cosmological constant.

On the same finite T³, let the stationary zero-temperature effective energy be E=V3 U_T(phi;P_i), V3=P1 P2 P3, with the time prescription R_tau and the actual spatial momentum sum. For a static rectangular flat torus,

    rho = U_T,
    p_i = -U_T - P_i partial_{P_i} U_T,
    partial_a U_T=0.                                                   (3)

These follow by varying lapse and the three spatial scale factors before setting them constant. A static flat solution therefore requires U_T=0 and P_i partial_{P_i}U_T=0 for all i, in addition to scalar stationarity. A single constant energy counterterm cannot generally satisfy all these equations. Evolving torus metrics can of course respond to nonzero stress; (3) is not a prohibition on cosmological evolution. The formulas presume the stated stationary vacuum-state prescription; a different state supplies different stress and is additional data.

## 2. A messenger determinant from the actual action

The messenger has DQ=(d-iB)Q, as in [the graph action, equation (7)](FOUNDATION_ACTION_GRAPH_2026-09-07.md); it has no direct electromagnetic charge. Its two endpoint sources are linear. At constant b and fixed flat relative-PQ connection, shift Q=Q_b+eta by the unique sourced classical profile. The fluctuation obeys the homogeneous **covariant Neumann** row. The shift contributes E_Q(b)/b² to the static action exactly once. It does not put the inhomogeneous Q_b itself in a homogeneous Neumann operator domain.

The Einstein-frame coefficients of the quadratic eta action are L for base derivatives, 1/(Lb³) for graph derivatives, and Lm²/b for its mass. Canonical mode masses at this conditional background are consequently

    mu_n²(b)=m²/b + (n pi)²/(L² b³),  n=0,1,... .                       (4)

Parallel transport unitarily conjugates the covariant-Neumann operator to the ordinary one: with these fluctuation endpoint conditions its spectrum is independent of the fixed flat relative holonomy. This spectral conjugation need not be an allowed endpoint-identity gauge symmetry of the sourced background. The determinant is independent of J0,J1; the classical source energy is not. At nonzero field strength of B or nonconstant backgrounds use the full covariant operator instead of (4).

The conditional complex-Q Gaussian gives Tr log H_Q (two real fields, each with its one-half). This does **not** claim that Q decouples from the dynamical radion, PQ connection, or gravity. At any compatible finite form approximation the bosonic determinant identity is

    det H_full = det H_QQ det(H_rest - H_rest,Q H_QQ^-1 H_Q,rest).       (5)

Thus the Q factor calculated here must be combined with the complementary Schur determinant, not with a second full determinant of a block containing Q. At the stationary reference the earlier real radion/messenger result was a *relative* determinant whose unmixed real Q factor was subtracted. Its background derivative was not supplied there and cannot be replaced by differentiating only the fixed-reference parameter t. Here we calculate only the Q factor's contribution, leaving the full off-shell Schur derivative explicit and open. The measure is the positive conditional Q Gaussian at this fixed background; local changes of measure belong to local matching coefficients. No full gravitational measure or gauge-restoration theorem is inferred from it.

## 3. Exact finite graph-winding energy on the retained torus

Set ell=L b^(3/2), a=m²/b, and R_j²=sum_i P_i² j_i² for j in Z³. The fixed-base heat density and Neumann graph trace are

    H_T(s)=(4 pi s)^-2 sum_j exp[-R_j²/(4s)],
    sum_(n>=0) exp[-s(n pi/ell)²]
       = 1/2 + ell/(2 sqrt(pi s))
                    + ell/sqrt(pi s) sum_(k>=1) exp[-ell² k²/s].       (6)

The first two graph terms contain the familiar local endpoint and bulk ultraviolet pieces when the base image is zero. Their nonzero base images also contain finite contributions. We do not silently discard those pieces from a claimed complete energy. Instead define and calculate the separately UV-finite **positive-graph-winding component**, including *all* base images:

    V_Q,gw(b;P) = -ell/(16 pi^(5/2))
       sum_(k>=1,j in Z³) integral_0^infinity ds s^(-7/2)
       exp[-a s - d_kj²/s],
    d_kj²=ell² k²+R_j²/4.                                             (7)

This is an actual component of the conditional one-loop determinant. It supplies a reproducible finite geometric subtraction decomposition, not an assertion that arbitrary allowed finite matching functions vanish. The integral equals

    sqrt(pi) exp[-2 sqrt(a) d]
       [a/d³ + 3 sqrt(a)/(2d⁴) + 3/(4d⁵)].                            (8)

The proper-time Bessel integral is independently checked against [NIST DLMF 10.32.10](https://dlmf.nist.gov/10.32.E10); (6) is direct Poisson summation. The derivation here keeps the actual interval endpoints and complex multiplicity. General heat-kernel boundary bookkeeping is reviewed in the primary [Vassilevich paper](https://arxiv.org/abs/hep-th/0306138); no coefficient for this action is imported from that review.

For m>0 and P_i>0, (7) and every finite b or P derivative converge locally uniformly. Exponential decay in sqrt(ell² k²+R_j²/4) dominates the four-dimensional image count on compact parameter sets. All summands are negative. Moreover

    partial_{P_i} V_Q,gw > 0                                         (9)

for every finite P_i: differentiating (7) multiplies its positive integrand by -P_i j_i²/(2s), canceling the overall negative sign; images with j_i nonzero give strict positivity. This is a concrete residual-pressure obstruction: even if an added local constant cancels this component's rho, it leaves p_i=-P_i partial_{P_i}V_Q,gw nonzero. Other sectors or the omitted graph-zero/base-image pieces may compensate it, so (9) is not a no-go for the full model's stationary torus. It proves that fitting only an energy value and scalar tadpole is an incomplete finite-volume gravitational fit.

## 4. Calculated radion tadpole and controlled image sums

The zero **base** image j=0 in (7) is a distinguished calculable term, and equals the decompactified-base limit of this graph-winding component. It is not substituted for the original finite torus without that label. Put x=mLb. Its closed form is

    V_Q,gw^0(b) = -1/(64 pi² L⁴ b⁶)
       sum_(k>=1) exp(-2kx)[3/k⁵+6x/k⁴+4x²/k³].                     (10)

Its derivative is strictly positive for every b>0:

    (V_Q,gw^0)' = 1/(64 pi² L⁴ b⁷)
       sum_(k>=1) exp(-2kx)
                    [18/k⁵+36x/k⁴+28x²/k³+8x³/k²] > 0.             (11)

This finite contribution pushes the isolated perturbed local target toward smaller b. It cannot by itself supply the negative tadpole needed to stabilize the old tree electromagnetic radius b_alpha>1, because the previously proved U_tree'(b)>0 there has the same sign. This statement is confined to the named component and local/decompactified-base comparison; it is not a sign assertion for the full off-shell Schur determinant or all finite-torus radius derivatives.

At mL=2,b=1, ordinary 50-digit calculations give

    L⁴ V_Q,gw^0       = -0.0009004024747595819987221484,
    L⁴ (V_Q,gw^0)'   =  0.0077317528526530755256804506,
    L⁴ (V_Q,gw^0)''  = -0.0709314913951791510326562948.               (12)

With only the old extra benchmark ML=1,m_rL=0.6 and all other quantum terms omitted, the formal first-order displacement is

    delta b = -(V_Q,gw^0)'/(A m_r²) = -0.0143180608382464,
    A=3M²/2.                                                        (13)

Equation (13) is an isolated loop contribution to the implicit-function expansion, not a matched vacuum or an error-controlled full-theory prediction. Holding the vacuum at b=1 instead requires its opposite finite tadpole in this subtraction partition. The classical source Taylor cancellation does not cancel (11). The nonzero curvature in (12) likewise requires separate consideration of pole matching; the complete kinetic/self-energy correction also enters the mass.

For the actual example P_i=2 pi L, summing (7) over 1<=k<=10 and |j|_infinity<=10 gives

    L⁴ V_Q,gw = -0.0009004137008006853238928402 + negative remainder,
    |remainder| < 1.245 times 10^-19.                                (14)

Here is an analytic truncation bound. In a shell n=max(k,|j|_infinity), the number of points is n(2n+1)³-(n-1)(2n-1)³ <=32n³. Set d_min=min(ell,P_min/2), mu=sqrt(a). Equation (8) bounds the omitted sum past shell N by

    C exp[-2 mu d_min(N+1)]/[1-exp(-2 mu d_min)],
    C=2 ell/pi² [mu²/d_min³+3mu/(2d_min⁴)+3/(4d_min⁵)].              (15)

The dimensions in (14)-(15) are restored by L⁴. The printed decimals use ordinary multiprecision, not directed interval arithmetic; (15) certifies the omitted image sum, not rounding or experimental errors. Nested N=8,10 sums and a direct proper-time quadrature test the implementation. The exact sign proof (9) does not depend on a numerical derivative or finite truncation.

## 5. What photon calibration can and cannot determine

At a fixed reference and derivative order, write renormalized local jets using beta=b-1:

    delta U=u0+u1 beta+(1/2)u2 beta²+...,
    delta Z_gamma=z0+z1 beta+... .                                  (16)

Both are invariant functions of the existing positive radius. They introduce no new field. They are *possible finite matching selections*, not terms added here to the unchanged S2 input. At zero photon field the Jacobian from (u0,u1,u2,z0,z1) to (vacuum value, radius tadpole, static curvature, charge norm, photon radius insertion) is triangular with unit diagonal before additional wave-function/curvature mixing. Thus the three vacuum jets cannot be determined from a single charge normalization. Even flat matching with known M and selected radius needs independently the energy and tadpole conditions, then scalar residues/masses and the photon derivative. At curved vacuum the F jets and (2) must be included.

The registered Thomson input sets Z_gamma(b_v)=alpha(0)^-1/(4 pi), which at b_v=1 requires the previously calculated total correction approximately 5.23831. It does not set partial_b Z_gamma(b_v). The corresponding soft CP-even scalar insertion is obtained by differentiating the **same renormalized photon effective action** with respect to the background, including the profile, regulator, boundary, and counterterm variations, and then contracting with the full normalized scalar mode. At tree level this reduces to the previously derived Z_gamma'/[Z_gamma sqrt(N_i)]; at quantum order the complete mixed eigenvector, kinetic normalization, and momentum form factors also change. A derivative of a bare mass spectrum alone is not this identity.

The present Q determinant is an explicit separation test. Its H_QQ has no electromagnetic-background dependence at fixed b,B and contributes zero to the direct F_em² coefficient, while (11) is nonzero. The remaining Schur determinant retains PQ/gauge and radion/photon interactions; these are not ruled out by the neutrality of this conditional factor. Conversely an allowed local z0 F_em² term changes charge normalization while leaving the zero-field vacuum equations untouched. The matching independence is therefore present both in an actual loop component and in the local invariant jet map, without postulating arbitrary new particles.

**Remaining calculation.** Complete the charged gauge/sigma/ghost and fermion photon thresholds with the common moving-domain regulator, including global phases where they affect the definition; combine the same determinants' vacuum and profile derivatives, counterterms, scalar kinetic corrections, and gravitational stress. Resolve finite matching at one declared scale before claiming a physical fit. The auxiliary smoothing proof and the calculated Q component do not supply the full propagators, BRST restoration, gravitational contour, or a UV completion.

The [checker](PHOTON_VACUUM_MATCHING_2026-09-08_CHECKS.py) and [result](PHOTON_VACUUM_MATCHING_2026-09-08_RESULT.json) contain seven exact identities and six numerical controls. No empirical datum or selected physical parameter is added by this note.
