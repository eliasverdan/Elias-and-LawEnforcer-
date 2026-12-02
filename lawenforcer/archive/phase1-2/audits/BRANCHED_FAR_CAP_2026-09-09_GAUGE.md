# Gauge operator of a common-trace branched far cap

9 September 2026. Independent analytic construction for a new graph. The massless transparent core has structure group H=(SU(4) x Spin(5))/diag Z2 and length T>0. Its short physical endpoint reduces to G_s. At its long endpoint attach N identical terminal G intervals of length delta>0, where G is the actual SM subgroup already selected at that endpoint. N is a positive integer. Every segment uses the same positive common-trace density rho. This note derives the complete gauge domain, determinant caps and physical mode count. It performs no vacuum scan and changes no historical graph.

**Result.** With the two endpoint inclusions inherited from the core, the exact full gauge/normal/ghost angular determinant is

    Delta V_G(theta)=(3/2) integral d4p/(2pi)^4
       {2log[1+F_W(p)sin^2(theta)]
                  +log[1+(8/5)F_W(p)sin^2(theta)]},

    F_W(p)=1/{2sinh^2(pT)[1+N coth(pT)tanh(p delta)]}>0.  (1)

The terminal load is tree-level propagation through actual gauge branches. No loop-induced boundary term has been promoted into a tree kernel. The gauge contribution continues to favor the two enhanced endpoints. The branches change its magnitude and add physical massive towers, while the gauge index stays eight and the Wilson cohomology is unchanged.

## 1. Local field assignment and the meaning of common trace

Use a core coordinate y from short far, y=0, to the branch root, y=T. On each terminal branch b=1,...,N use u from the root, u=0, to a leaf, u=delta. The core gauge algebra is h, of real dimension 25. Each branch gauge algebra is g, of real dimension 12. The root has the fixed inclusion j:g -> h. All branch root bundles are identified with this G bundle. This is a graph with different specified structure groups on its edges, not an unmentioned full-H bundle on every branch.

The common invariant form on h is the inherited representation trace, whose restrictions to SU(4) and Spin(5) are the previous 2tr_4 forms. The branch metric is its pullback

    <v,w>_g=<jv,jw>_h.                                   (2)

In an orthonormal g basis this metric is I_12. In the physical unnormalized hypercharge coordinate it has ||Y||^2=5/3, while the standard SU(2) and SU(3) generator coordinates have unit norm. The phrase 'same rho' therefore means the same scalar coefficient multiplying the inherited form (2); it does not mean assigning unit norm to the physical Y while retaining the earlier SU(2) normalization.

The local quadratic gauge action is the sum of the ordinary common-trace actions on these actual edges. At positive Euclidean four-momentum p, one tangential component has form

    q_p[A]=rho integral_0^T (|D_y A_c|_h^2+p^2|A_c|_h^2)dy
          +rho sum_b integral_0^delta
                                (|D_u A_b|_g^2+p^2|A_b|_g^2)du.
                                                               (3)

The local gauge transformations are H-valued on the core and G-valued on the branches. Their values at the root are the same G element under the fixed inclusions; their leaf values are unrestricted in G. Thus H/G tangential values really vanish at the root, while the G values are welded to all branch values. No physical sigma has been inserted there.

G covariance by itself would permit three independent branch gauge couplings and different coefficients on distinct branches. Their equality and the restriction (2) are actual action assumptions. The construction is a concrete local graph parent; a higher-dimensional derivation of the branch group assignment, multiplicity and lengths has not been supplied. The branches add 12 gauge directions on each new interval, and any matter placed on them adds its corresponding physical inventory.

## 2. Complete variational value and flux domain

After removing a flat core normal background into endpoint transport, let j_s be the orthonormal inclusion of g_s at short far and j_l(theta)=Ad_W(theta)j the inclusion of the physical root g in the common core frame. The orthonormal branch frame itself is held fixed. The quadratic form domain is

    A_c in H1([0,T];h),       A_b in H1([0,delta];g),
    A_c(0) in g_s,
    A_c(T)=j_l(theta)a_r,
    A_b(0)=a_r for all b,
    A_b(delta) unrestricted in g.                         (4)

The source a_r is one root G value. It is not N independent root connections. Variation of (3) yields, in the displayed global orientations,

    P_gs rho D_y A_c(0)=0,
    j_l(theta)^T rho D_y A_c(T)
                                  -sum_b rho D_u A_b(0)=0,
    rho D_u A_b(delta)=0 for every leaf.                  (5)

The first row has an immaterial overall sign from its outward normal. The middle row is the sum of the actual outward fluxes. The H/G root value condition is in (4); there is no extra condition on that component of the core conormal. Leaf values are genuinely free G values, with Neumann flux arising from variation.

The form is closed and positive on this fixed trace subspace. In the positive weighted edge Hilbert space it defines a self-adjoint second-order realization, with compact resolvent. At the zero-fermion body, matter currents have no linear contribution to these Gaussian rows. A full interacting variation adds the appropriate root and leaf currents without changing the declared value subspace.

The root and leaves must not be replaced by unrelated scalar Robin data when deriving the determinant. The momentum-dependent root response below is an exact elimination of this fixed graph domain.

## 3. Full root-and-leaf matrix before elimination

For p>0 define

    A=C=rho p coth(pT),       B=rho p csch(pT),
    a=rho p coth(p delta),    b=rho p csch(p delta),
    O_theta=j_s^T j_l(theta).                             (6)

After integrating the interiors with all endpoint values fixed, the remaining real boundary coordinates are

    (a_s in R^21, a_r in R^12, a_1,...,a_N in R^12).

Their complete positive matrix has dimension 33+12N:

    M_theta =
      [[A I21,       -B O_theta,          0],
       [-B O_theta^T,(C+N a)I12, -b(1_N^T tensor I12)],
       [0,            -b(1_N tensor I12), a I_(12N)]].   (7)

All terminal leaf variables are present. The core H/G root directions are absent because their values are the actual Dirichlet condition, not because their bulk determinants were discarded.

The leaf Schur complement is elementary and exact:

    det M_theta=a^(12N) det M_red(theta),

    M_red(theta)=[[A I21,-B O_theta],
                 [-B O_theta^T,D I12]],
    D=C+N(a-b^2/a)=C+N rho p tanh(p delta).              (8)

Thus the derived G root load is

    N_G,load(p)=N rho p tanh(p delta) I12.                 (9)

In physical hypercharge coordinates its coefficient is 5/3 the SU(2) coefficient. Treating Y as an independent unit coordinate at this stage would give the wrong neutral factor.

Equations (7)-(8) are a direct finite-matrix validation target once a calculation is registered: compare the ratio of the full 33+12N determinants, the 33-dimensional Schur ratio, and (1). They also expose the precise cap omitted by retaining only the root response.

## 4. Exact caps and the three angular factors

The fixed-value interior Gaussian supplies the core Dirichlet-Dirichlet determinant in all 25 directions and N branch Dirichlet-Dirichlet determinants in all 12 branch directions. These determinants are theta independent. The branch leaf integrations multiply the remaining degree-zero determinant by the exact a^(12N) factor in (8). Up to fixed normalization conventions, combining one branch Dirichlet-Dirichlet cap with its leaf cap gives

    [sinh(p delta)/p]^[12] [rho p coth(p delta)]^[12]
                      = [rho cosh(p delta)]^[12].        (10)

The constants depend on the common bulk and endpoint measure convention, but not on theta. Restoring these caps retains the complete graph spectrum. Poles introduced by a reduced root response must be assessed only after the caps are restored.

For the fixed-input relative angular determinant, every cap just described cancels. Hence

    Det[p^2+A0(theta)]/Det[p^2+A0(0)]
          =det M_theta/det M_0
          =det M_red(theta)/det M_red(0).                (11)

The caps cannot be omitted when comparing different N, delta or rho, or when computing their metric stabilization energies. This note concerns a Wilson comparison at those inputs held fixed.

Set z=B^2/(AD), which lies strictly between zero and one. As in the [common-profile gauge derivation](COMMON_ORIGIN_WILSON_2026-09-09_GEOMETRY.md), the overlap Q_theta=j_l(theta)^T P_gs j_l(theta) has nine eigenvalues one, two eigenvalues 1-sin^2(theta)/2, and one eigenvalue 1-(4/5)sin^2(theta). Therefore

    det M_red(theta)/det M_red(0)
       =[1+F_W sin^2(theta)]^2
                                  [1+(8/5)F_W sin^2(theta)],
    F_W=B^2/[2(AD-B^2)].                                 (12)

Using coth^2-csch^2=1,

    AD-B^2=(rho p)^2[1+N coth(pT)tanh(p delta)]>0,

which proves the formula in (1). Its positivity is independent of N and delta. The gauge energy is minimized at theta=0 and pi, with equal endpoint values. It supplies no interior vacuum by itself; its suppression relative to the core without branches is nevertheless a real tree-level effect of the same added geometry.

## 5. Gauge cohomology, ghosts and the physical normal modes

Define one closed first-order differential on the graph,

    d f=(D_y f_c,D_u f_1,...,D_u f_N),

whose degree-zero domain is (4). Both degrees use the inherited positive rho-weighted edge norms. The adjoint is edgewise minus the covariant derivative, with

    P_gs rho v_c(0)=0,
    j_l(theta)^T rho v_c(T)-sum_b rho v_b(0)=0,
    rho v_b(delta)=0 for every leaf.                     (13)

Then A0=d-dagger d is exactly (3)-(5). The normal operator A1=d d-dagger has (13) together with d-dagger v in Dom d. This specifies the full paired normal/ghost domain; no independent normal Dirichlet condition at the root is appended.

The index can be counted before solving any spectrum. The unconstrained edge derivative has index 25+12N. Its degree-zero trace restrictions have total codimension

    4 at short far,
    (25+12N)-12=13+12N at the root,
    0 at all leaves.

Consequently

    index d=h0-h1=25+12N-(4+13+12N)=8.                   (14)

A degree-zero harmonic field is covariantly constant on the core and every branch. Its root value determines every branch value, so

    h0=dim[g_s intersect Ad_W(theta)g].                   (15)

There are no independent leaf constants once the common root condition is imposed. At theta=0,pi this dimension is 12; at generic interior theta it is nine.

For a harmonic one-form, each branch value is constant and its leaf row in (13) forces it to vanish. The core constant one-form lies in the orthogonal complement of both endpoint algebras. Thus h1=4 at the enhanced endpoints and h1=1 generically, in agreement with (14). The terminal G trees introduce no extra physical Wilson coordinates: their normal transport is removable by gauge transformations whose leaf values are unrestricted in G. The four aligned core scalar tangent directions still constitute the one Higgs doublet of the protected core.

For p>0, nonzero spectral pairing yields uniformly, including enhancements,

    Tr log(p^2+A1)-Tr log(p^2+A0)=-8 log(p^2).             (16)

Four real tangential components, the complex ghost and one real normal component therefore give

    (4/2-1)Tr log(p^2+A0)+(1/2)Tr log(p^2+A1)
       =(3/2)Tr log(p^2+A0)-4log(p^2).                   (17)

The residual term is theta independent. This proves the full real Gaussian multiplicity 3/2 in (1). No additional sigma determinant is included. The prescription is the same zero-temperature R4 relative angular integral used for the protected core.

## 6. Added massive towers are not absent because their caps cancel

For identical branches, resolve the branch-label space into its uniform vector and N-1 orthogonal vectors. The uniform combination couples to the root and produces precisely the N-fold response in (9). Every orthogonal combination has zero root value, since all physical branch values coincide there, and a Neumann leaf. Its degree-zero masses are

    m_n=(n+1/2)pi/delta,       n=0,1,... .                (18)

There are 12(N-1) such independent Dirichlet-root/Neumann-leaf towers. Their normal partners have the interchanged endpoint conditions and identical positive masses. The paired gauge/ghost system describes ordinary massive four-dimensional vector towers with three physical polarizations, not additional massless Higgs fields. Their angular determinants are constant, but the modes remain physical states.

The remaining uniform branch combination and the core form the coupled sector whose spectrum is encoded by (8), with its caps restored. It is not legitimate to keep its effective load while claiming that the original core's entire physical inventory is unchanged. The leading high-mass degree-zero counting coefficient is proportional to

    25T+12N delta,                                       (19)

as expected from the actual edge dimensions and lengths. This section counts the gauge complex only; the added branch fermions have their own domain and spectrum.

## 7. Low-momentum normalization and comparison with a free single collar

At small p,

    N_G,load=N rho delta p^2+O(p^4),
    F_W=1/[2p^2 T(T+N delta)]+O(1).                      (20)

The aligned massless SU(2) and SU(3) modes are constant on the whole graph, giving

    g_2^-2=g_3^-2=rho(T+N delta),
    g_Y^-2=(5/3)rho(T+N delta).                           (21)

The common-trace coefficient ratio remains 3/8. The physical Wilson one-form has no terminal component, so its aligned kinetic normalization remains that of the core; in the previous Higgs convention f_H^2=2rho/T. The leading charged mass shift from (12) is theta^2/[2T(T+N delta)], consistent with g_2^2 f_H^2 theta^2/4. These are tree coefficient identities in this declared normalization, not measured-coupling calibration.

The shared response supplies a conditional fermion pole relation as well. Write k=N delta. For the separately derived pair characteristic D_F=[sinh(pT)+z cosh(pT)]^2+(1-z^2)sin^2(theta/2), z=N tanh(p delta), its small-p form is p^2(T+k)^2+theta^2/4 plus higher orders. Analytic continuation to the light pole yields

    m_f^2=theta^2/[4(T+k)^2]+O(theta^4),
    m_W^2=theta^2/[2T(T+k)]+O(theta^4),
    m_Z^2=(8/5)m_W^2+O(theta^4),
    m_f^2/m_W^2 -> T/[2(T+k)] as theta -> 0.             (22)

Equivalently g_W^2 f_H^2=2/[T(T+k)]. This is an unavoidable small-angle relation *within the declared massless graph*, where all physical fermion pairs use the same response. It is not a relation evaluated at an established broken vacuum, and it supplies neither realistic family splitting nor a measured mass prediction. The free ratio k/T remains in (22). Higher momentum coefficients contain additional geometric moments such as N delta^3, so knowing the total branch volume alone does not determine the entire Wilson potential.

Each individual free terminal branch has canonical fermion response tanh(p delta)/p. The selected-source sum-flux condition of the proposed fermion graph adds those responses, giving the total source length function N tanh(p delta)/p if that domain is adopted. The corresponding gauge load is exactly rho p^2 times this sum. Thus the multiplicity appears in both sectors through the same propagating branches, rather than through a freely chosen localized contact or a gauge threshold at a different perturbative order.

For N=1 the fermion quantity pK=tanh(p delta) is strictly less than one, as in the old free collar. For N>1 its sum can exceed one. This does not contradict the single-interval transparent-transfer theorem: the root now supports a branched source relation and new fields, rather than serial propagation of one two-component state through one interval. Whether that change produces a stable generic Wilson vacuum requires the complete fermion and gauge determinant of this new graph. It is not implied by the gauge suppression alone.

## 8. Scope and required physical inputs

The construction gives a fixed local gauge domain and an exact tree correlation between terminal response and added branch geometry. Its new inputs are the integer N, terminal length delta, group assignment, common-trace metric rule and the corresponding matter root domain. The count and length are not determined merely by calling the branches geometric. Equality of their local data is a real restriction whose microscopic origin remains to be supplied.

The exact determinant calculation retains all branch caps and the added gauge towers. It neither imports a loop-localized threshold into a tree action nor claims that finite branching is a solution of higher-dimensional gravitational field equations. It establishes the gauge part of a new classical quadratic graph and its leading angular Gaussian factor. The full vacuum, matter spectrum, stabilization of lengths, higher-loop matching and any observable relation remain separate tasks.

The present action fixes K_G(p)=rho K_F(p) after the common coordinate normalization. Replicating full identical gauge-plus-fermion branches multiplies both responses together. A different gauge/fermion load ratio would require a changed action or field/domain inventory. Extra gauge-only terminal channels, or a different branch gauge group with a larger index for its G embedding and a specified fermion-port multiplicity, could fix a discrete ratio in a new module. Neither follows from the current G branches or a relabelling of their trace, and all extra modes, vertices and caps would have to be counted. Absence of a broken vacuum in a finite scan is not a proof that changing that ratio is mathematically necessary throughout this graph family.

## 9. Independent finite gauge controls

The initial [gauge check](BRANCHED_FAR_CAP_2026-09-09_GAUGE_CHECK.py), under the original registration's fixed-point validation allowance, evaluated N=1,2 with delta=T/4 and N=4 with delta=T/16, at p=.07,.7,2.3 and theta=.4,1.1,2.5,pi. All 36 matrix comparisons passed. The maximum full angular-ratio discrepancy was 5.72e-12, the reduced-ratio discrepancy 1.84e-13, and the absolute leaf-cap identity discrepancy 1.92e-11. These are determinant identities, not vacuum evaluations.

Before the next run, the separate [validation registration](BRANCHED_FAR_CAP_2026-09-09_VALIDATION_REGISTRATION.md) fixes N=1,2,4; delta=.08,.4; p=.03,.4,1.7; and theta=.7,pi/2,pi. The new plural-named GAUGE_CHECKS script will compare the full (33+12N)-dimensional determinant against the leaf cap plus 33-dimensional Schur determinant, and its angular ratio against (12), with tolerance 2e-9. It will preserve the actual H/G root Dirichlet condition, use only gauge_basis from the old MODEL, and record source/input hashes. No vacuum scan is part of either check.

That registered run is now complete: [GAUGE_CHECKS.py](BRANCHED_FAR_CAP_2026-09-09_GAUGE_CHECKS.py) and [GAUGE_CHECKS.json](BRANCHED_FAR_CAP_2026-09-09_GAUGE_CHECKS.json) report all 54 comparisons passing. Maximum errors are 9.22e-12 for the full angular ratio, 4.25e-12 for the reduced angular ratio, and 3.80e-11 for the absolute leaf-cap identity. Every full matrix was positive definite, and the watched input hashes were preserved. The continuous determinant and cohomology conclusions follow from the derivation above rather than from these finite controls.
