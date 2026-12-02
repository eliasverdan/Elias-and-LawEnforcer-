# Fixed derivative loss: the time-form inverse and the actual stationary graph

Date: 2026-09-08. New research successor; the preceding artifacts are unchanged. The action is the selected leading two-derivative S2. This note distinguishes a proved tame estimate from an estimate whose constant is allowed to depend arbitrarily on high coefficient norms.

The results proved here are: a tame estimate for the moving **time-form** inverse; a finite total-order reconstruction which corrects the earlier pessimistic spatial/time derivative count; and a fixed-loss tame inverse for the actual stationary coupled graph. The extension to a tame inverse in all component spacetime norms on a moving off-shell body is stated separately, with the additional estimate it needs. It is not obtained merely by renaming the all-order constants of the preceding elliptic proof.

## 1. The actual spaces and the boundary package

Use [REGULARITY_ELLIPTIC](FOUNDATION_REGULARITY_ELLIPTIC_2026-09-08.md), sections 1–6, and [REGULARITY_TANGENT](FOUNDATION_REGULARITY_TANGENT_2026-09-08.md), sections 1–6. The fixed weak reference Coulomb slice is H0; V=H0 intersect X1. Xr is ordinary bulk Hr on the compact cylinders, independent junction sigma Hr on T3, and the ordinary Hr base metric/radion/coefficient blocks. The independent sigma is retained. The joint allowed normal/value row is

\[
 P_A(n\rho a_r+C_0^*\chi)=0 .                         \tag{1}
\]

Geometric forbidden tangential rows and relative PQ tangential rows are fixed as previously specified. Gauge inverses use the same nine-dimensional reference complement; no inverse of a physical zero mode is inserted. The principal chart, lapse, lengths, kinetic positivity and complementing margin are those of the elliptic note. No uniform large-W estimate is claimed.

For s>=0 let Y^s be the compatible local saddle source package:

| Row | Norm in Y^s |
| --- | --- |
| bulk equation and independent sigma equation | bulk H^s and sigma H^s |
| actual natural conormal row | endpoint H^(s+1/2) |
| geometric/joint value row, if a compatible affine lift is supplied | endpoint H^(s+3/2) |
| Coulomb divergence, if supplied compatibly | bulk H^(s+1) |
| stiffness auxiliary equation and its conormal | bulk H^s and endpoint H^(s+1/2) |

The corresponding outputs are q in X^(s+2), pressure p in bulk H^(s+1), and stiffness auxiliary eta in bulk H^(s+2). Eta=L^-1 Jq is not the temporal gauge potential, and is not the Coulomb pressure. The natural row of a time jet is the differentiated physical row, including its coefficient-derivative terms.

The inverse statements below use homogeneous fixed value/divergence rows; the forcing may have an arbitrary compatible smooth natural component and an independent sigma component. Nonzero fixed value/divergence rows can first be subtracted by a supplied compatible joint lift. Its time derivatives and induced bulk/natural sources must be included in the data norm. There is no theorem here for independently prescribed incompatible fluxes.

For an interval [0,T] write

\[
 \begin{split}
 \mathcal U_m(u)&=\sum_{j=0}^{m}\sup_t
       \|\partial_t^j u(t)\|_{X^{m+1-j}}
             +\sup_t\|\partial_t^{m+1}u(t)\|_{H},\\
 \mathcal F_m(F)&=\sum_{j=0}^{m}\sup_t
       \|\partial_t^j F(t)\|_{Y^{m-j}} .
 \end{split}                                             \tag{2}
\]

These are total-order component gradings. They are not rectangular norms asking for m time derivatives of m spatial derivatives. The half-order boundary offsets remain those in the table. A Y^0 source defines a V* functional by the trace theorem. The source grading is deliberately stronger than the minimum energy trace regularity; no sharp low-regularity boundary theorem is claimed.

To remove a separate initial-corner issue, the right inverses in this note act on smooth forcing flat at the initial slice, with zero initial response. Flat means every time jet vanishes there. The already proved smooth solver supplies existence in this class. For nonzero compatible initial data, finitely many actual equation-generated initial jets enter each estimate; specifying only two unrestricted component fields does not imply their corner compatibility.

## 2. A genuinely tame estimate for the moving time-form solver

Consider the actual abstract form equation constructed in [SMOOTH_BOUNDARY](FOUNDATION_SMOOTH_BOUNDARY_2026-09-08.md), sections 3–4:

\[
 M u_{tt}+(M_t+D+B)u_t+K u+T_1u=F .                  \tag{3}
\]

Here M is positive and self-adjoint on H, K:V to V* is a symmetric smooth Gårding form, D:V to H is skew in H, B:H to H and T1:V to H are smooth. The fixed coercive shift K_lambda=K+lambda I has a uniform V* to V inverse. These are exactly the previously constructed hypotheses, including the positive auxiliary harmonic metric energy and its lower position coupling; positivity of the DeWitt action is not assumed.

Let A_k be 1 plus the C^(k+3) time norm of the coefficient tuple in these operator spaces. Include uniform positivity, the V/H embedding constants, T, lambda, and the norm of K_lambda^-1 in the fixed low bound A_0. Let

\[
 N_k(u)=\sum_{j=0}^k\sup_t
       (\|u^{(j)}\|_V+\|u^{(j+1)}\|_H),\qquad
 F_k^*=\sum_{j=0}^k\sup_t\|F^{(j)}\|_{V^*}.           \tag{4}
\]

**Time-form tame theorem.** For the causal flat solution of (3),

\[
 N_k(u)\le C_k(A_0)\left[F_{k+2}^*+A_k F_2^*\right]. \tag{5}
\]

The loss is two source time derivatives and a fixed coefficient offset three. In particular high time coefficient norms occur linearly, outside the low-norm energy constant. This is a statement in the displayed time/operator scale. It is not yet a tame estimate for all spatial component derivatives.

### 2.1 The derivative weight in the corrected energy

First take H-valued flat forcing f. At time order k the only rough V* commutator is

\[
 -\sum_{j=1}^k {k\choose j}
      K^{(j)}u^{(k-j)} .                              \tag{6}
\]

Use the already established corrected energy: add
sum_{j=1}^k binomial(k,j) a^(j)(u^(k-j),u^(k)) to the ordinary level-k energy. Its derivative cancels (6) paired with u^(k+1). The remaining two types are a^(j+1)(u^(k-j),u^(k)) and a^(j)(u^(k-j+1),u^(k)). The j=1 term of the latter is k a_t(u^(k),u^(k)); its coefficient is a low norm.

This cancellation gives more information than an unspecified C_k:

| Remaining factor | Coefficient weight above its low derivative | Highest lower energy level |
| --- | ---: | ---: |
| K^(j+1) u^(k-j) | j | k-j |
| K^(j) u^(k-j+1), j>=2 | j-1 | k-j+1 |
| D^(j) u^(k-j+1), j>=2 | j-1 | k-j+1 |
| M^(j) u^(k-j+2), j>=2 | j-1 | k-j+1 |
| (M_t)^(j) u^(k-j+1) | j | k-j |
| B^(j) u^(k-j+1) | j | k-j |
| T1^(j) u^(k-j) | j | k-j |

Every row has sum at most k. The leading M_t and D_t terms multiply the level-k energy with low coefficients. D acting on u^(k+1) cancels by skewness. Cross-energy coercivity introduces products K^(j) times a strictly lower energy; these have no larger weight. All these statements hold on the fixed Galerkin form domain, so no differentiated natural operator domain is presumed.

Apply Cauchy–Schwarz in the energy pairings, absorb the level-k factors, and use Gronwall only for the leading low-coefficient terms. Adding a low-coefficient multiple of lower energies, or equivalently retaining their known suprema as inhomogeneous terms, yields the recursive square-root estimate

\[
 N_k\le C_k(A_0)\left[
   f_k+\sum_{i=1}^k \widetilde A_i N_{k-i}\right],
 \quad f_k=\sum_{j\le k}\sup_t\|f^{(j)}\|_H .         \tag{7}
\]

Here tilde-A_i is bounded by 1 plus the C^(i+1) norm of the tuple. Terms with weight zero and lower energy are absorbed in C_k(A_0); there are finitely many at each k. Neither a high coefficient nor a high-dependent equivalence constant is put into Gronwall. The finite-dimensional estimates are uniform in the Galerkin dimension and pass to the already constructed smooth solution.

### 2.2 Why the finite derivative tree is tame

Iterating (7) gives a finite sum of terms

\[
 C_k(A_0)\,\widetilde A_{i_1}\cdots
   \widetilde A_{i_l} f_{k-r},\qquad
 i_a\ge1,\quad r=\sum_a i_a\le k .                   \tag{8}
\]

The elementary Banach-valued finite-interval interpolation estimate, applied to the coefficient tuple and to f, bounds each product by
C_k(A_0) (f_k + tilde-A_k f_0). One can verify this directly: interpolate each tilde-A_i between its C1 and C^(k+1) norms, and f_(k-r) between C0 and Ck. The high powers are respectively r/k and 1-r/k; weighted Young gives the stated sum. A bounded finite-order extension at the two time endpoints gives the same estimate on [0,T]. Constants may depend on k and T; no analyticity or convergent Taylor expansion is used. The k=0 case is the ordinary energy estimate.

Thus for H forcing,

\[
 N_k(u)\le C_k(A_0)\,[f_k+\widetilde A_k f_0].         \tag{9}
\]

This argument also shows why merely multiplying successively chosen high-order energy constants loses useful information: it discards the conserved weight in (8).

### 2.3 Rough natural sources and the fixed two-derivative loss

Put p=K_lambda^-1 F, where p here is a source lift, **not** the Coulomb pressure. Then u=p+v and

\[
 P v=g=\lambda p-Mp_{tt}-(M_t+D+B)p_t-T_1p,
 \qquad P=M\partial_t^2+(M_t+D+B)\partial_t+K+T_1 .   \tag{10}
\]

The right side is H-valued. Flat F gives flat p and flat forcing. The inverse identity
(K_lambda^-1)'=-K_lambda^-1 K_t K_lambda^-1, iterated in the fixed spaces V* and V, has the same finite partition weights as (8). Leibniz and that identity imply

\[
 \|p\|_{C^{k+2}(V)}+\|g\|_{C^k(H)}
 \le C_k(A_0)\,[F_{k+2}^*+A_k F_2^*],               \tag{11}
\]

where g is the H-valued right side of (10). In (11) the coefficient low norm C3 controls the low norm of g, including p_tt. Substituting into (9) proves (5). This lift does not drop a source current: all compensating mass, gyro and position terms are displayed.

## 3. Finite total-order reconstruction

There is a separate derivative-count correction which does not require a tame coefficient estimate. Suppose the time energy controls u^(j) in X1 for j<=m and u^(m+1) in H. The joint saddle estimate then reconstructs

\[
 u^{(j)}\in X^{r+1}\quad\hbox{whenever }j+r\le m,
 \qquad r\ge0 .                                     \tag{12}
\]

At r=0 this is the energy statement. To gain X^(r+1) for r>=1, use the elliptic estimate with s=r-1 for u^(j). The mass term requires u^(j+2) in X^(r-1), whose total index is (j+2)+(r-2)=j+r. For r>=2 that is already known two spatial rungs lower. For r=1 it is an H norm: at the highest permitted j=m-1 it is precisely the controlled velocity u^(m+1), and at smaller j it follows from the X1 time energy. The gyro requires u^(j+1) in X^r, on the preceding spatial rung with the same total index. Lower position maps require no larger index.

At each rung ascend j from zero. K^(ell)u^(j-ell), ell>=1, uses a lower time jet already at X^(r+1). Its natural row has exactly H^(r-1/2), and its pressure coefficient terms use the already improved lower pressure jet. The same ordering treats the local eta equation. Thus no homogeneous-row assumption is made for differentiated fields.

For clarity, the first new rung X2 is r=1 and s=0: it uses u^(j+2) in H and u^(j+1) in X1. Two normals trade for two total tangential/time derivatives. They do not cost two time derivatives for each single spatial derivative.

All source requirements are bounded by F_(m+2) in (2); this is a generous fixed offset, not a sharp estimate. The finite induction proves an estimate

\[
 \mathcal U_m(u)\le C_m(\hbox{finitely many body norms})
                          \mathcal F_{m+2}(F).        \tag{13}
\]

It uses the actual local saddle, with pressure one spatial order below u and eta at the same spatial order as u. For m>=1 their corresponding graded outputs are sum_{j=0}^{m-1} sup ||p_pressure^(j)||H^(m-j) and sum_{j=0}^{m-1} sup ||eta^(j)||H^(m+1-j). The temporal gauge potential is reconstructed separately by the ordinary Gauss/cross maps, with its own specified forcing.

Equation (13) improves the finite derivative count. Because the preceding all-order elliptic constants were not proved tame, (13) does **not** yet give C_m depending only on low body norms with a linear high-body remainder.

## 4. The actual stationary coupled inverse has fixed loss

Freeze the exact selected stationary body of [SMOOTH_STATIONARY](FOUNDATION_SMOOTH_STATIONARY_2026-09-08.md), section 1: flat Einstein base, b=1, c=c_star, compatible constant sigma, selected flat Wilson connection, and the real sourced messenger profile. The background is fixed, not retuned with derivative order. Retain the radion/messenger Hessian and all independent sigma coordinates. The mixed PQ–colour term has zero quadratic contribution at this body; harmonic gravity decouples at this order for the stated full static functional, as proved there.

The reference Coulomb reduction is obtained by the actual ordinary Gauss maps and mass inverse of REGULARITY_TANGENT. These preserve the component Sobolev spaces. The stationary completed-gauge realization supplies the same variational solution after source-compatible gauge reconstruction. Alternatively use (3) directly with its frozen coefficients and the shifted coercive form. There is no need for the mass to commute with a falsely assigned scalar graph domain. Physical massless modes are propagated by the wave equation, not inverted as constraints.

**Stationary fixed-loss theorem.** For every m>=0 and compatible flat smooth reduced source tuple, the unique causal response of the actual stationary coupled S2 tangent system satisfies

\[
 \boxed{\mathcal U_m(u)\le C_m\,\mathcal F_{m+2}(F).} \tag{14}
\]

Include the pressure/eta outputs following (13) if those auxiliaries are wanted. The constants depend on the fixed body, the finite interval, lengths and low gaps, but not on the data. Thus this is a tame linear map in the ordinary total-order component gradings, with a fixed loss mu=2. No high-body norm appears because the body is frozen.

Proof: (5) with fixed coefficients gives the required time energy from at most m+2 time derivatives of the V* source. Formula (12) and the stationary joint elliptic estimate recover each remaining component derivative with the same total budget. Every actual boundary row occurs in Y^s at its tabled order. The smooth causal solver already exists, so the estimate is an inverse estimate, not only an a priori inequality between hypothetical solutions. Arbitrary flat reduced sources are supplied by [INVERSE_REDUCTION](FOUNDATION_INVERSE_REDUCTION_2026-09-08.md), section 6. Ward and initial constraint conditions additionally identify this reduced response with a physical forced tangent response. The four stationary compact Einstein range conditions and the finite residual Gauss constraints remain conditions on physical data; they are not restrictions on an arbitrary off-shell reduced evolution force.

An affine compatible value-row lift changes F to F-P(lift). Its second time derivative belongs in the norm; no zero-loss statement for arbitrary moving Dirichlet data is implied by (14).

## 5. What is still needed for a moving off-shell tame inverse

The moving reduced map and its smooth off-shell inverse are now specified in INVERSE_REDUCTION, sections 2–7. That map is differentiated as the Hessian of the exactly reduced action. The identities for alpha=L_U^-1 B_U and its parameter derivatives preserve a fixed finite differential order, but this alone does not bound their high norms tamely. Off shell the full physical Ward identity has a residual term; it is not replaced by homogeneous on-shell Ward forcing. Theorem (5) applies to the resulting time-form equation with its assembled operator coefficient norms. It therefore improves its time estimate without presupposing that the body solves S2.

To combine (5) and (12) into the desired full moving estimate one still needs a **joint high-low** bound for the local stiffness saddle and its parameter-dependent Robin/Green maps. In schematic norm notation the required estimate has the precise structure

\[
 Z_{m+2}(q,p,eta)\le C_m(\|U\|_{s_0+nu})
  \left[\|\mathcal G\|_{Y^m}
   +(1+\|U\|_{m+nu})Z_{s_0+2}(q,p,eta)\right],       \tag{15}
\]

with a fixed s0 and nu, and the same estimate for coefficient differences/parameter derivatives in the exact half-order affine package. Z includes q/eta at the displayed order and pressure one below. Formula (15) is an **application obligation here**, not a theorem borrowed from the all-order estimate. The small principal chart and fixed complement alone do not supply its high-low dependence.

The dangerous step is not the number of normal derivatives. It is the multiplication of high body coefficients by high solution norms when commuting the local pressure/eta boundary saddle, and the associated uniform elliptic inverses. A valid proof must place every such term in either low-body times high-solution, absorbable in the principal estimate, or high-body times a fixed low-solution norm. It must do this for the natural conormal, joint normal/sigma value row, pressure boundary forcing and independent sigma equation simultaneously. A generic statement that smooth elliptic inverses depend smoothly on coefficients does not provide this bound.

The total-order staircase and the time derivative tree show that a loss growing linearly with m is **not forced by the earlier proof**. They do not by themselves establish the missing spatial high-low commutator estimate. No full smooth nonlinear existence, off-shell Newton inverse, quantum theorem or unrestricted graph-domain theorem is claimed by this note.

## 6. Checks and scope

The derivative table in section 2 preserves weight at every row; the sum in (8) never exceeds k. The source lift uses the sign and all terms of (10). The local saddle inputs have the half-order offsets in section 1. The construction keeps independent sigma, both distinct gauge auxiliaries, the fixed finite complement and actual differentiated conormal rows. These are mathematical checks; no sampled matrix maximum is used to certify a uniform PDE claim.

Independent bounded reviews checked sections 2.1–2.3 (corrected energy, finite interpolation tree and source lift) and sections 3–4 (total-order reconstruction, pressure/eta rows and the stationary inverse). No material correction was requested. The interval T is fixed before choosing m; C_m may depend on T, including the finite-interval interpolation constants. This does not establish a nonlinear common-small-T threshold from high-order estimates alone.

The concrete advance is (5) and (14), together with the improved total-order count (12). The correctly reduced off-shell source/domain map is supplied by INVERSE_REDUCTION. The moving full-spacetime tame application still requires (15), its parameter versions, and their combination with the total-order energy estimate.
