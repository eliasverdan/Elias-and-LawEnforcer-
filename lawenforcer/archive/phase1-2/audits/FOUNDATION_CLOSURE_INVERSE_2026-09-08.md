# Moving inverse in the physical total-order grading

Date: 2026-09-08. New successor; historical artifacts are unchanged. This is a linear theorem on the fixed positive principal chart of the selected two-derivative S2 action. It concerns its bosonic reduced equations, including the independent sigma, the sourced relative PQ module, and the coupled harmonic Einstein/scalar equations. It does not infer nonlinear convergence from an a priori estimate.

The spatial weak realization and complementing condition are those of [REGULARITY_ELLIPTIC](FOUNDATION_REGULARITY_ELLIPTIC_2026-09-08.md). The spatial coefficient estimates, including the off-shell ordered Wilson term, are [REFERENCE_TAME](FOUNDATION_REFERENCE_TAME_2026-09-08.md). The smooth causal off-shell inverse already constructed in [INVERSE_REDUCTION](FOUNDATION_INVERSE_REDUCTION_2026-09-08.md) supplies existence. The purpose here is to estimate that inverse without placing high body norms in its constant.

## 1. The actual map and fixed slab

Fix a slab I=[0,T0], the compact T3 product, fixed internal intervals, and the same weak reference Coulomb slice H0. Its form space V=H0 intersect X1 contains ordinary mixed bulk H1 and independent sigma H1 on T3. The allowed joint value row is

\[
 P_A(n\rho a_r+C_0^*\chi)=0.                         \tag{1}
\]

Forbidden geometric and relative PQ values are fixed. The reference coefficients may depend on r, including the messenger profile in the PQ gauge differential. They do not depend on the base coordinates. Consequently base translations preserve V, its weak Coulomb condition and every fixed value row. The reference finite gauge complement is fixed; physical massless modes are not elliptically inverted.

Use the actual normalized residual, not a separately symmetrized equation at each body. If F_g is the previously defined harmonic Einstein residual, its row is

\[
 \widetilde E_g(U)=\frac{2}{M^2}\mathcal T_g F_g(U),
 \qquad \mathcal T_g S=S-\tfrac12g\,\operatorname{tr}_g S.
 \tag{2}
\]

The variational matter rows have the fixed sign convention giving positive wave energy. Trace reversal is invertible in four dimensions, so the zero set is unchanged. The derivative includes
2 M^-2 (D T_g[h])F_g(U). This is a zero-order term in the unknown h with a two-jet body coefficient. It is retained off shell, as are E(U) times the second derivative of a sigma/coefficient chart. The tangent in this note is D Etilde(U), with these terms included. Its common-V decomposition therefore differentiates one specified nonlinear map.

The body is smooth and lies in a fixed neighborhood with uniform positive lapse, kinetic matrices, lengths, the timelike-coordinate margin, the small principal-symbol perturbation and the ordinary reference-complement gaps. The size of this principal neighborhood is chosen once, independently of derivative order. A fixed low Sobolev bound will be imposed below. T0 is fixed. No claim of a constant uniform as T0 tends to zero is needed.

The sources and responses are smooth and flat at t=0, and the response has zero initial data. A source contains all natural boundary and independent-sigma rows. Nonzero fixed value/divergence rows require a compatible supplied lift; its complete induced source is included. An arbitrary reduced source need not obey the physical Ward identity. Physical interpretation requires the additional full gauge/diffeomorphism Ward and initial-constraint conditions. These are not silently imposed on the off-shell reduced inverse.

## 2. Grading and source rows

For a component field let

\[
 \|v\|_{\mathfrak Z_m}
 =\sum_{j+k\le m}\|\partial_t^jv\|_{L^2(I;X^k)}.
 \tag{3}
\]

Xk is ordinary spatial Hk on each four-dimensional cylinder, Hk on the independent three-dimensional sigma/base components, with their fixed finite weights. No power-domain norm substitutes for a component norm. Let Yk be the saddle package: bulk and independent-sigma Hk; natural conormal H^(k+1/2); compatible fixed value H^(k+3/2); compatible divergence H^(k+1); and the stiffness-Gauss auxiliary bulk/conormal Hk/H^(k+1/2). Put

\[
 \|f\|_{\mathfrak Y_m}
 =\sum_{j+k\le m}\|\partial_t^j f\|_{L^2(I;Y_k)}.
 \tag{4}
\]

The unknown grading used for comparison with iteration is

\[
 \|(q,p,\eta)\|_{\mathfrak X_m}
 =\|q\|_{\mathfrak Z_{m+2}}
   +\|p\|_{\mathfrak Z_{m+1}}
   +\|\eta\|_{\mathfrak Z_{m+2}}.                    \tag{5}
\]

p is complementary Coulomb pressure. Eta is the stiffness auxiliary L^-1 Jq, not the velocity-dependent eliminated alpha. Its affine source, if present, is part of (4). The norms for p and eta in (5) use their ordinary scalar/bundle Sobolev spaces. The last time jet of pressure has spatial H0; it will be obtained from the weak complementary equation, not by taking a nonexistent L2 conormal trace.

For the proof use supremum-in-time versions of the source norm, denoted F_m, and the component energy norm

\[
 U_m(q)=\sum_{j=0}^m\sup_I\|q^{(j)}\|_{X^{m+1-j}}
              +\sup_I\|q^{(m+1)}\|_H.               \tag{6}
\]

On the fixed slab F_m <= C(T0) ||f||Yfrak_(m+1), by the vector-valued one-dimensional H1 estimate. The same finite shift applies to coefficient/body supremum norms. Constants may depend on T0. The conversion does not demand m time derivatives of m spatial derivatives.

## 3. Translated weak Green maps and their derivative weight

Write a for the actual local coefficient/transport tuple and A_m=1+||a||C^(m+4) on the closed spacetime cylinders and boundaries. Include fixed finite-rank maps and the smooth inputs of Wilson transport; do not assign a C norm to a Heaviside kernel. The low constants below may depend on A5, the fixed coercive shift and the stated gaps, but not on A_m for increasing m.

Let tau_h translate one base coordinate. The actual weak gauge Green map satisfies

\[
 \tau_h L_a^{-1}\tau_{-h}=L_{\tau_h a}^{-1},\qquad
 [\partial_i,L_a^{-1}]
       =-L_a^{-1}L_{a,i}L_a^{-1}.                   \tag{7}
\]

This equality holds in W* to W, with W the fixed gauge H1/relative space on the chosen complement. It follows by translating the weak bilinear form and its full boundary pairing. Thus it translates its natural Robin row as well. It requires no local integral kernel. The same identity holds for the two cross Green maps, their adjoints, and the relative PQ Green map. Time differentiation is the ordinary parameter identity in the same fixed spaces.

Applying (7) to the exact products gives the corresponding coefficient commutators for Pi, M, M^-1, K, D and T1. In particular
Pi=I-R L^-1 R*G, and the exact mass inverse contains the two cross factors
(I-R C^-1 R0*)G^-1(I-R0(C*)^-1 R*).
R:W to H and R*:H to W* are used weakly. No normal trace of an arbitrary H vector is introduced. K includes K0+J*L^-1J plus the actual lower and time-derivative terms, with J:V to W*. The first-order gyro maps V to H using the ordinary strong Green estimate at its fixed low order. Differentiating that low-order map increases coefficient derivatives by the number of derivatives taken; it does not repeat the low offset at each factor.

For clarity, a word in a differentiated inverse has the form

\[
 L^{-1}L_{\beta_1}L^{-1}\cdots
          L_{\beta_s}L^{-1},\qquad
 \sum |\beta_i|=|\beta|,\quad |\beta_i|\ge1.          \tag{8}
\]

The finite number of undifferentiated inverses is controlled by the low weak inverse bound. Each differentiated coefficient/form has its indicated derivative count. Leibniz for R, G and J gives the same conservation law. Consequently the commuted operators have the required bounds in H to H for M, V to V* for K, and V to H for D,T1, with one fixed low coefficient offset. Parameter derivatives satisfy the same formula with additional marked direction factors. Interpolation collapses a product of marked coefficient derivatives into one high coefficient/direction norm and low norms for its other factors. No two high coefficient norms are multiplied in the resulting estimate.

The ordered Wilson Hessian obeys this statement too. Its auxiliary v_h solves v_h'=-T^-1hT with zero initial value; the endpoint v_h(1) is an integral. Commuting t or a base coordinate differentiates this equation. Its derivative words have exactly the total weight (8), while the homogeneous transport is unitary. The V_w delta-squared-w Volterra term is retained. It remains an order-zero map H to H and contributes no additional natural conormal row.

These arguments give more than applying a high-order spatial Green theorem separately after every time derivative. They give the distribution of the derivative count among the actual factors. That distribution is necessary in the next energy estimate.

## 4. Joint time/base energy

Let d=(partial_t,partial_x1,partial_x2,partial_x3), and set

\[
 E_m(q)=\sum_{|\alpha|\le m}\sup_I
  (\|d^\alpha q\|_V+\|d^\alpha q_t\|_H).            \tag{9}
\]

These derivatives preserve the fixed form space. The actual normalized tangent is
M q_tt+(M_t+D+B)q_t+Kq+T1q=f,
with the same symmetric Gårding form K, positive M, skew D and lower maps used in the smooth solver. The added off-shell term from (2) is included in T1/B as appropriate.

First suppose f is H-valued. Commuting d^alpha gives the rough terms
-sum_(0<beta<=alpha) binomial(alpha,beta) K_beta d^(alpha-beta)q.
Add to the level-alpha energy the cross terms
sum a_beta(d^(alpha-beta)q,d^alpha q).
Their time derivative cancels the rough pairings against d^alpha q_t. The derivative can fall on the coefficient or on the lower solution factor. Exactly as in the pure-time proof, the term with one coefficient derivative and a lower time derivative of the unknown either couples energies of the same total level with a low coefficient, or decreases the level.

The bookkeeping is the following; b=|beta|:

| Term after cancellation | coefficient weight above its low derivative | lower total energy level |
| --- | ---: | ---: |
| (K_beta)_t d^(alpha-beta)q | b | m-b |
| K_beta d^(alpha-beta)q_t, b>=2 | b-1 | m-b+1 |
| D_beta d^(alpha-beta)q_t, b>=2 | b-1 | m-b+1 |
| M_beta d^(alpha-beta)q_tt, b>=2 | b-1 | m-b+1 |
| (M_t)_beta d^(alpha-beta)q_t | b | m-b |
| B_beta d^(alpha-beta)q_t and (T1)_beta d^(alpha-beta)q | at most b | at most m-b |

For b=1 in the mass row, q_tt with m-1 total derivatives is the velocity of a total order m jet. It is present in the sum (9). Thus this row does not require an extra top derivative. The same observation handles a base derivative, not only a time derivative. Coefficient commutators from (7) have precisely these weights. Low-coefficient same-level couplings are treated as a finite energy system; their Gronwall constant depends on m and the low bound only.

The square-root estimate has the recursive form

\[
 E_m\le C_m(A_5)\left[f_m^H+
                    \sum_{i=1}^m a_i E_{m-i}\right],
 \qquad a_i\lesssim 1+\|a\|_{C^{i+c}},              \tag{10}
\]

with one fixed c<=5. The displayed A5 leaves a safe margin for the finitely many low strong-map bounds. Cross-energy coercivity only adds terms of the same or smaller weight. No high coefficient enters Gronwall.

Iterating (10) gives finite products a_(i1)...a_(il) f_(m-r)^H with sum i=r<=m. Mixed interpolation between the low and high total derivative norms bounds each by C_m(A5)(f_m^H+A_(m+1)f_0^H). One way to justify the mixed interpolation is to extend time by a fixed finite-order extension, use smoothing in (t,x), and apply its bounded convolutions in L-infinity_t L2_(x,r). The usual split at smoothing length epsilon gives the intermediate-derivative inequality; optimizing epsilon gives exponents r/m and 1-r/m. Sigma and natural boundary components use the same construction on T3. This is a total-order estimate, not a rectangular interpolation assertion.

For a V* source, including the full natural tuple, use the shifted source lift z=K_lambda^-1 f. If the local stiffness-auxiliary equation has affine source, write its sign convention as L eta=Jq+g_eta. Substitution contributes -J*L^-1 g_eta to the effective force in the q equation. This is a V* map of the full weak Robin tuple. Its translated/time derivatives obey (8), so it costs no additional derivative offset. The reference projection/source pullback has the same property. In this paragraph f denotes this complete effective force, not only the bulk row. The response is q=z+v and

\[
 P v=\lambda z-Mz_{tt}-(M_t+D+B)z_t-T_1z.           \tag{11}
\]

All four terms on the right are H-valued. Commuting this lift jointly in t and x uses (7)--(8), now for the shifted form inverse V* to V. Its two time derivatives consume two total source derivatives, once. The source is flat, so the lift and the new forcing are flat. The same weighted product interpolation gives

\[
 E_m(q)\le C_m(A_5)
          [F_{m+2}+A_{m+3}F_2].                    \tag{12}
\]

The existing smooth inverse allows these identities to be applied to smooth solutions. Alternatively they hold on translation-invariant reference spectral truncations and pass through the previously proved form approximation. Existence is not inferred from (12).

## 5. Normal reconstruction without restarting the derivative budget

Energy (9) controls every total derivative through m+1 having at most one internal normal derivative. It controls all derivatives of sigma and base-only fields at that order. The local stiffness saddle supplies the rest, including pressure and eta.

First apply its low H2/H1 estimate to base/time jets of degree d<=m-1, ascending d. Its mass source has d+2 tangent/time derivatives of q in H, present as a velocity in E_m. Its first-order gyro source has d+1 derivatives in V, also present. Differentiating a coefficient of K or of the eta equation places a positive number b of derivatives on that coefficient and leaves a previously treated degree d-b solution with two normals. The differentiated natural row has its actual H1/2 norm. The fixed joint value row has zero commutator. The first-rung recursion thus has conserved weight b+(d-b+1)=d+1<=m. The finite product argument of section 4 bounds all first-rung jets by E_m, the appropriate F jets, and one high A norm times fixed low E/F norms.

The reference normal identities are divergence followed by the normal vector equation and then tangential vector/scalar equations:

\[
 a_{r,rr}=g_r-\partial_i a_{i,r},\qquad
 p_r=f_r+(\partial_r^2+\Delta_x)a_r,
 \qquad
 a_{i,rr}=-\Delta_xa_i+\partial_i p-f_i.             \tag{13}
\]

Eta and the relative scalar obey their corresponding second-normal equations. Their actual small principal perturbation is kept in the single finite normal matrix of REFERENCE_TAME. Its low inverse bound is independent of m. Differentiating that matrix or its inverse distributes the number of derivatives among coefficient factors as in (8).

Increase normal count at fixed total order. A second-order mass term for a jet with n+2 normals asks for n normals of q_tt; the first-order gyro asks for at most n+1 normals of q_t. Both counts are already known earlier in this normal ordering. For their reduced Green factors use the strong order-zero/first-order maps, not an imagined pointwise mass matrix. At spatial order n>=1 their high-coefficient remainder multiplies the source's X1 norm. Its coefficient cost above the fixed low C5 norm is at most n-1. For a mass source d^j q_tt this gives
(n-1)+(j+2)=j+n+1,
the exact output energy budget. At n=0 the original weak H map is used. In particular the n=1 case uses only a low coefficient and a previously controlled one-normal velocity; it does not introduce a new high coefficient at every normal rung.

This last weight follows directly by commuting the low ordinary Robin estimate: its natural source is in H1/2, multiplication needs one coefficient derivative, and the coefficient's fixed C5 baseline absorbs that derivative and the low expansion derivatives. At each positive commutator at least one derivative is removed from the unknown. The two cross factors in M^-1 obey the same rule. Undifferentiated first-order gyro coefficients multiply previously recovered normal jets; differentiated ones lower the total unknown order. Wilson terms are order zero and the ordered-transport bound has the same derivative allocation.

One can formalize this normal induction by N_(m,n), the total-order-m energy output with at most n normals (and the corresponding one-lower pressure order). Its uncommuted principal terms use N_(m,n-1), while every differentiated coefficient uses a strictly lower total order N_(m-i,n), i>=1, with diverted coefficient weight at most i. Order by total degree first and normal count second. Expanding the finite recursion therefore gives only low-coefficient steps at unchanged degree and finite products with total positive coefficient weight at most the lost total degree. The interpolation argument after (10) applies to these products as well. The number of steps can grow with m, and hence C_m can grow, but their high coefficient dependence remains the single displayed high factor. This is the precise distinction between the present induction and multiplying unrelated high-order estimate constants.

The pressure equation is not supplied with another boundary condition. Its allowed normal row is the variational consequence already used in the local saddle. The independent sigma equation is an equation on T3, not a replacement boundary trace. The divergence source retains its one-derivative offset. All conormal products use a genuine H2 lower jet before taking its H1/2 trace. These observations give

\[
 U_m(q)+\sum_{j=0}^{m-1}\sup_I
  (\|p^{(j)}\|_{H^{m-j}}+
                     \|\eta^{(j)}\|_{H^{m+1-j}})
 \le C_m(A_5)
 [E_m+F_{m+2}+A_{m+5}(E_2+F_4)] .                 \tag{14}
\]

For the finitely many m<2 use the level-two bound. Equivalently a uniformly indexed, deliberately nonsharp consequence of (12)--(14) is

\[
 U_m(q)+\hbox{the stated auxiliary jets}
 \le C_m(A_5)[F_{m+4}+A_{m+5}F_4].                 \tag{15}
\]

Only one high coefficient is present. This is established before substituting the body norm. Repeated use of unrelated high-order constants would not prove (15).

For the last time pressure jet in (5), use the weak complementary equation. Its right side G consists of the actual source, Mq_tt, first-order velocity and form-position terms, viewed in the dual of the full fixed augmented form space before imposing Coulomb. Explicitly, for a complementary ghost test z in H0,
<p,z>=<G,R0 L0^-1 z>,
where L0 is the fixed complementary reference ghost operator. Its ordinary low elliptic estimate gives R0 L0^-1:H0 to the full augmented H1 form space, including the joint value row. Hence ||p||H0<=C||G||Vfull*. This is the transposed pressure equation; it includes the natural source pairing and does not take a boundary trace of Mq_tt. It also explains the reference-kernel normalization. Eta uses the weak ordinary inverse at that terminal time level. Applying (15) two levels higher supplies every derivative in (5); this leaves a safe extra level rather than asserting an optimal terminal-pressure estimate. Conversion from time suprema to (3)--(4) costs the single source derivative stated after (6).

Thus a conservative assembled-coefficient inverse estimate is

\[
 \boxed{
 \|(q,p,\eta)\|_{\mathfrak X_m}
 \le C_m(A_5)
  [\|f\|_{\mathfrak Y_{m+8}}
           +A_{m+7}\|f\|_{\mathfrak Y_8}].}
 \tag{16}
\]

The shifts eight and seven include the source lift, terminal weak pressure level and fixed-slab time embedding. They do not grow with m. The low coefficient requirement A5 is part of the fixed neighborhood.

## 6. Physical coefficient transfer and the resulting theorem

The separate body calculation [CLOSURE_BODY](FOUNDATION_CLOSURE_BODY_2026-09-08.md), sections 3--6, proves the following quantitative transfer, including actual natural rows and the normalized residual term (2):

\[
 A_j(U)\le C_j(\|U\|_{\mathfrak Z_{20}})
                  (1+\|U\|_{\mathfrak Z_{j+20}}).
 \tag{17}
\]

In fact that note bounds C^(j+7) by the same body index j+20, so (17) is a weaker consequence. Its proof uses the mixed ordinary Robin equation for alpha, its parameter identities and finite ordered Wilson transport. It does not follow merely from smooth dependence of alpha. In particular alpha is not eta; time derivatives of the eliminated velocity-dependent alpha are counted in (17). The body estimate also provides the corresponding marked first/second parameter estimates. The intermediate source norm contains its Robin conormal and independent sigma pieces.

Substituting this physical transfer into (16) proves the following fixed-index result, with a slightly enlarged low chart for convenience:

\[
 \boxed{
 \|\Psi(U)f\|_{\mathfrak X_m}
 \le C_m(T_0,\mathrm{gaps},\|U\|_{\mathfrak Z_{30}})
  \left[
    \|f\|_{\mathfrak Y_{m+8}}
       +(1+\|U\|_{\mathfrak Z_{m+30}})
                           \|f\|_{\mathfrak Y_8}
  \right].}
 \tag{18}
\]

Psi(U) is the existing causal right inverse of D Etilde(U) on smooth flat reduced sources, with compatible fixed rows and normalized pressure. The bound is uniform on a fixed low Z30 ball satisfying the positive chart conditions. Every higher body norm appears linearly in the displayed second term. The coefficient offset is conservative: (16) and (17) need m+27 and low 25, both covered by 30.

The identity D Etilde(U) Psi(U)f=f is the actual off-shell reduced identity. It is not a homogeneous Ward identity imposed on arbitrary Newton forces. First parameter differentiation obeys the exact formula
DPsi(U)[h]f=-Psi(U)(D-squared Etilde(U)[h,Psi(U)f]), with every affine natural row differentiated. Fixed higher parameter order follows by the corresponding finite ordered compositions and the already proved smooth parameter dependence. Each fixed order has finite additional shifts; no parameter-dependent natural row is discarded. Estimate (18), rather than an unproved zero-loss parameter estimate, is the inverse estimate needed for the separate iteration test.

The fixed slab is material. One may make a flat translated residual small by cutting it off close to t=0 while leaving the theorem's slab and its low neighborhood fixed. This avoids asserting any unproved behavior of an inverse threshold as the slab shrinks. Nonlinear second-derivative bounds, the actual iteration hypotheses, initial constraints and uniqueness remain separate arguments. Neither the linear estimate nor finite algebra controls alone establish nonlinear existence.

## 7. Scope and review targets

Independent bounded review checked the translated weak Green bookkeeping, joint energy table (including base-derivative mass commutators), normal-map weight n-1 after the fixed low offset, and the index match to CLOSURE_BODY. No material correction was requested. The pressure test is explicitly in the full augmented form space, not the Coulomb slice. The separate body proof was also reviewed for its strong natural and weak terminal Gauss rungs. This note retains fixed finite losses and a fixed low chart rather than an unquantified family of high-order constants.

The proof does not apply to arbitrary moving projectors without the established chart/transport, to a degenerating kinetic matrix, to an unbounded large-W family, or to the full higher-curvature EFT. The selected S2 equations and their specified quotient/gauge chart are the objects being estimated. Odd finite-Grassmann fields are governed by their separate first-order source theorem.
