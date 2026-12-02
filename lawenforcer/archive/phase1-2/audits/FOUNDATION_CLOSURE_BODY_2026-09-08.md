# Physical fields, temporal Gauss and the mixed coefficient grading

8 September 2026. New continuation of [REFERENCE_TAME](FOUNDATION_REFERENCE_TAME_2026-09-08.md) and [INVERSE_REDUCTION](FOUNDATION_INVERSE_REDUCTION_2026-09-08.md). This note changes no earlier action, Card or domain. The object is the ordinary bosonic body of the selected two-derivative S2, in its existing positive reference Coulomb/harmonic chart. Odd fields enter subsequently through finite-Grassmann induction. No general nonlinear evolution theorem is assumed here.

**Result.** Temporal Gauss and its differentiated natural rows have a quantitative mixed space/time realization. The physical body determines the assembled local/transport coefficients with one conservative total Sobolev offset **20**, including parameter variations; the offset does not recur at each Green composition or each time derivative. The exact nonlinear residual is separately a C2 map at its actual two-derivative finite levels. The weak highest-time Gauss rung is essential to that statement. These are the coefficient and nonlinear-map inputs to an evolution inverse/iteration argument, not that argument itself.

## 1. Fixed slab, scales and low neighborhood

Work on a fixed extended time interval \(I_0\), cylinders \(I_0\times T^3\times[0,1]\), and independent boundary/base fields on \(I_0\times T^3\). All constants below refer to these fixed charts, extensions and reference tensors. Restriction to a smaller evolution interval does not silently replace them by unknown shrinking-interval Sobolev constants. A compatible initial extension is fixed separately; this note does not construct a continuous Borel map on arbitrary jet sequences.

Let \(U=(g_E,b,c,A_s,A_l,\Sigma,B,Q)\) denote the physical coordinate body before temporal Gauss elimination. Use the actual invariant sigma chart, one positive coordinate for \(b\), affine connection/messenger coordinates and fixed reference Coulomb/value rows. \(X^k\) is ordinary spatial bulk \(H^k\), plus independent sigma/base \(H^k\). Set

\[
 |u|_m=\sum_{j+k\le m}\|\partial_t^j u\|_{L^2(I_0;X^k)},\qquad
 |f,h_N|_{\mathcal Y_m}
 =|f|_m+\sum_{j+k\le m}\|\partial_t^j h_N\|_{L^2_tH^{k+1/2}_\partial}.
 \tag{1}
\]

The bulk norm is equivalent to ordinary integer \(H^m\) on the five-dimensional spacetime cylinder; the independent factors have dimension four. Value/divergence rows, when affine, retain their separate \(H^{k+3/2}\)/\(H^{k+1}\) orders and compatible lifts. Pressure has the previous one-lower position order and is not a temporal gauge variable.

Fix a bounded low neighborhood

\[
 |U-U_*|_{20}\le B_0, \quad
 b,N,\text{kinetic eigenvalues and lengths bounded away from zero},
 \tag{2}
\]

with the existing uniform complement gap, principal boundary-symbol margin and fixed coercive shifts. It is small only in the principal norms required by the earlier elliptic/positive-mass proof. Large higher derivatives do not shrink this chart anew at each order. Constants \(C_{m,r}(B_0)\) can depend on fixed input tensors, these gaps and the fixed slab. They do not depend on a body's higher norm.

Fixed extension and Fourier interpolation give the usual product bounds

\[
 |uv|_m\le C_m(|u|_m|v|_6+|u|_6|v|_m),\quad m\ge6,
 \qquad \|u\|_{C^k}\le C_k|u|_{k+3}.                 \tag{3}
\]

The integer allowance three is strictly greater than half the largest dimension five. The same inequalities hold for matrix/tensor contractions and independent boundary factors. Smooth finite-dimensional functions on the compact low field range obey their differentiated versions by the integral chain rule and interpolation. Thus inverse metrics, positive powers of \(b,N\), matrix exponentials, the sigma chart and invariant target tensors have one high field/direction factor at a time. These are the standard interpolation mechanisms used in [Hamilton's original tame calculus](https://doi.org/10.1090/S0273-0979-1982-15004-2); the graph and Gauss claims below are derived explicitly rather than imported from that theorem.

## 2. Actual derivative ledger before eliminating temporal Gauss

Let \(R_U\) be the coordinate pullback of the genuine gauge generator and \(G_U\) the positive mechanical kinetic multiplier, including the independent sigma metric. The differential part of \(R_U\) differentiates only the gauge parameter; its remaining coefficients depend algebraically on the physical positions. In particular sigma's Killing map is evaluated at sigma and is not frozen. On the fixed complementary gauge form space \(W\),

\[
 L_U=R_U^*G_UR_U,\qquad L_U\alpha=\mathcal B(U,\dot U),\qquad
 A_t=\alpha+\iota_0\lambda,\quad\lambda\in\mathfrak k_0. \tag{4}
\]

The finite reference stabilizer is not inverted. Set \(\lambda=0\) only after the exact complementary action reduction. The following orders follow directly from the displayed S2 densities, not from an on-shell current simplification.

| Quantity | Actual dependence and maximal derivative order |
|---|---|
| Principal orbit coefficients \(L_U\) | Algebraic \(G_U\); expanding its divergence and covariant derivatives introduces at most one spatial body jet |
| Boundary orbit coefficients | Actual allowed conormal plus sigma/messenger orbit pairing; algebraic body values, with fixed geometric forbidden values |
| Velocity part of \(\mathcal B\) | \(R_U^*G_U\) applied to a mechanical velocity: one spatial divergence of \(\dot q\), its conormal value and independent sigma charge |
| Shift part of \(\mathcal B\) | Two spatial derivatives in the bulk weak divergence, one in its natural row; independent sigma derivatives remain boundary fields |
| Mixed-character Gauss charge | Products of spatial field strengths from \(B\wedge C_3\); at most two total first-derivative factors, no temporal velocity Hessian |
| Wilson potential | No \(A_t\) or velocity dependence; actual ordered spatial transport, treated in §6 |
| Local Euler/Hessian coefficients before the Schur term | At most two spacetime jets of \(U,\alpha\), including \(D_a\alpha_t\), body residuals multiplying chart second derivatives, and harmonic residual terms |

The last row concerns the coefficients after integrations by parts needed to identify a local second-order equation. The independent equation and natural-row outputs are both retained. Matter stress includes interval integrals and the genuine boundary sigma/source terms. It is not an independently conserved stress on an arbitrary off-shell body.

As a strong ordinary Gauss data tuple, the source satisfies

\[
 |\mathcal B(U)|_{\mathcal Y_m^{G}}
 \le C_m(B_0)(1+|U|_{m+2}),\qquad m\ge20,            \tag{5}
\]

where \(\mathcal Y_m^G\) includes the bulk equation, all actual natural rows and independent sigma contributions to those rows. For example \(\partial_t^j\dot A\in H^{k+1}\) has a value trace in \(H^{k+1/2}\) when \(j+k\le m\); its spatial divergence is \(H^k\). The shift row uses \(\partial_t^jA\in H^{k+2}\). The same counts apply to base coefficient products by (3). No strong trace of the highest merely \(L^2\) velocity is used in (5).

The source's first and second parameter derivatives obey the corresponding product bound: one \(|h|_{m+2}\) or \(|k|_{m+2}\), or one \((1+|U|_{m+2})\), times the other directions' fixed low norms. Smooth finite-dimensional maps and interval integrals preserve this form. The integral in \(r\) has bounded \(L^2_r\to\mathbb R\) norm; boundary evaluation is used only at its declared half-order trace level.

## 3. A mixed ordinary Green estimate, without accumulating offsets

For \(\alpha\), put

\[
 \|\alpha\|_{\mathcal A_m}
   =\sum_{j+k\le m}\|\partial_t^j\alpha\|_{L^2_tH^{k+2}},
 \quad
 \Lambda_m=1+\|\text{expanded }L_U\text{ and natural coefficients}\|_{C^{m+4}}.
 \tag{6}
\]

The ordinary Robin/relative estimate of REFERENCE_TAME §6 extends to

\[
 \|\alpha\|_{\mathcal A_m}\le C_m(\Lambda_0)
       \big(|f|_{\mathcal Y_m^G}+\Lambda_m\|\alpha\|_{\mathcal A_0}\big).
 \tag{7}
\]

Here is the extension argument. Commute all derivatives tangent to the spatial boundary, namely time and base derivatives, in one multiindex. Apply the low spatial elliptic estimate at each time and integrate in time. Every commutator has at least one derivative on a coefficient; its remaining solution order is strictly lower in the mixed \(\mathcal A\) grading. The conormal pairing is
\(\|(\partial^\beta a)\gamma\partial_n\partial^{\gamma-\beta}\alpha\|_{H^{1/2}}\),
bounded using the genuine \(H^2\) trace and one additional coefficient supremum derivative. Mixed interpolation gives exactly a low coefficient times \(\mathcal A_{m-1}\), plus one high coefficient times \(\mathcal A_0\), as in REFERENCE_TAME (4)–(5). Absorb \(\mathcal A_{m-1}\) by interpolation against \(\mathcal A_m\). Recover further spatial normals with the ordinary elliptic normal matrix, keeping undifferentiated coefficients on the left. Time never serves as the elliptic normal. The fixed relative/value rows commute; the moving natural row is differentiated on the right at every step.

Equivalently the mixed norm has Fourier weight comparable to
\((1+|\xi|^2)(1+|\tau|^2+|\xi|^2)^{m/2}\).
The fixed extension permits the interpolation just used. There is no application of a fresh \(m+4\) coefficient allowance for each time derivative. The entire mixed commutator has one such allowance.

By (3) and the first row of the ledger,
\(\Lambda_m\le C_m(B_0)(1+|U|_{m+8})\).
The low inverse controls \(\mathcal A_0\). Equations (5)–(7), with the finitely many small grades covered by the same low neighborhood, prove

\[
 \|\alpha(U)\|_{\mathcal A_m}
 \le C_m(B_0)(1+|U|_{m+8}).                         \tag{8}
\]

This conservative coefficient estimate already includes all mixed time derivatives. It uses the ordinary form inverse, not a different temporal Green operator.

Parameter differentiation retains its actual natural data:

\[
 \alpha_h=L^{-1}(\mathcal B_h-L_h\alpha),\quad
 \alpha_{hk}=L^{-1}(\mathcal B_{hk}-L_{hk}\alpha-L_h\alpha_k-L_k\alpha_h).
 \tag{9}
\]

For each fixed parameter order \(r\), (7), products and these identities give

\[
 \|D^r\alpha(U)[h_1,\ldots,h_r]\|_{\mathcal A_m}
 \le C_{m,r}(B_0)\left[
 (1+|U|_{m+8})\prod_i|h_i|_{20}
 +\sum_i |h_i|_{m+8}\prod_{\ell\ne i}|h_\ell|_{20}\right].
 \tag{10}
\]

Low factors in each inverse product are estimated at the fixed low level before the high factor is estimated. Thus (9) does not multiply two high norms. Coefficients and inverse gaps are taken on a common low neighborhood along the parameter segment.

## 4. The top weak rung and the actual finite-level residual map

The allowance eight in (8) is a convenient tame coefficient estimate, not the differential order of the nonlinear equation. The actual finite-level mapping uses

\[
 \|\alpha\|_{\mathcal Q_m}
 =\|\alpha\|_{\mathcal A_m}
       +\|\partial_t^{m+1}\alpha\|_{L^2_tH^1}.        \tag{11}
\]

For sufficiently large integer \(m\), \(U\in Z_{m+2}\) gives \(\alpha\in\mathcal Q_m\), continuously twice differentiably on the positive neighborhood. In fact

\[
 \|\alpha\|_{\mathcal Q_m}\le C_m(B_0)(1+|U|_{m+2}),
 \qquad m\ge20,                                    \tag{12}
\]

with the analogous first/second directional product bounds. This uses a Sobolev-coefficient version of the preceding commutation, rather than bounding every high coefficient in a supremum norm.

For completeness, the product mechanism for that version is as follows. In a bulk principal commutator place its most differentiated body coefficient in the joint spacetime \(L^2\)/Sobolev factor and its low solution factor in \(C^2\). The opposite extreme puts only one low coefficient derivative in \(L^\infty\) and the strictly lower mixed solution jet in \(\mathcal A_{m-1}\). Fourier interpolation bounds intermediate derivative distributions by these two extremes. Expanded coefficients have at most one body derivative, so the high term needs at most \(|U|_{m+2}\). At a natural row use the corresponding fractional boundary product: its high coefficient trace comes from \(H^{k+2}\) bulk data and its low normal-solution trace from \(H^2\) or a higher fixed low order. The independent sigma products use their own four-dimensional Sobolev norm. Boundary trace consumes precisely one half derivative; the available \(m+2\) body norm pays it. Low solution \(C^2\) norms are bounded from (8) at fixed grade by (2). The same interpolation absorption and normal recovery prove the strong \(\mathcal A_m\) part. This proof does not require \(C^{m+4}\) regularity of an \(H^{m+2}\) coefficient.

The extra pure-time rung is different. At order \(m+1\), the kinetic source \(R^*G\partial_t^{m+2}q\) is defined in \(W^*\) from a bulk/independent-boundary \(L^2\) velocity. The shift's second spatial derivative of \(\partial_t^{m+1}q\in X^1\) is also \(W^*\). Solve with \(L^{-1}:W^*\to W\). Lower differentiated coefficients and lower \(\alpha\) jets are controlled by the strong part already proved. This yields the last \(H^1\) term of (11), not \(H^2\). A value trace of this rung is \(H^{1/2}\), which suffices for its independent sigma Euler contribution. No normal trace of it is taken.

The physical spatial natural row at highest time grade \(m\) instead uses \(\alpha^{(m)}\in H^2\), from \(q^{(m+1)}\in X^1\) and \(q^{(m)}\in X^2\). Its normal trace is therefore \(H^{1/2}\). The interior gauge equation uses \(D_a\alpha^{(m+1)}\in L^2\). The remaining scalar/metric equations have no more demanding temporal Gauss trace. These are distinct rungs and cannot be merged.

A negative control is already present in the elementary Dirichlet orbit operator: with \(L=-\partial_r^2\) and velocity \(v_n=\cos(n\pi r)\), the solution of \(L\alpha_n=-\partial_rv_n\) is \(\alpha_n=\sin(n\pi r)/(n\pi)\). Its \(H^1\) norm stays bounded while its \(H^2\) norm grows like \(n\). A bare \(L^2\) velocity cannot supply the falsely strengthened top rung.

Consequently the normalized residual defined below is C2 from
\[
 \mathscr X_m=\{q,z\in Z_{m+2}\text{ in the fixed value/slice chart},\
                         p\in Z_{m+1}\}
       \quad\hbox{to}\quad\mathscr Y_m,
 \qquad m\ge20,                                    \tag{13}
\]
where \(\mathscr Y_m\) is the actual bulk/base/independent-sigma plus natural tuple. Smooth density, the ordinary positive form inverse, (9), (12) and the product bounds identify the continuous derivatives; no extra pressure Neumann datum is appended. Flat initial restrictions are closed subspaces; non-flat Cauchy data retain the existing corner hypotheses. This is differentiability of an equation map, not its nonlinear solvability.

## 5. One normalized residual and all residual-dependent coefficients

Use exactly the map selected for iteration:

\[
 \widetilde{\mathcal E}_g=\frac2{M^2}T_g\mathcal F_g,\qquad
 T_gS=S-\tfrac12g\,\operatorname{tr}_gS,
 \tag{14}
\]

with the fixed negative signs on matter variational rows used to give their positive wave mass. The pressure/source signs transform with those rows. This is one nonlinear map, not a premultiplication imposed only on each linearization. Its derivative includes
\[
 \frac2{M^2}\big(T_gD\mathcal F_g[h]+DT_g[h]\mathcal F_g\big),
 \tag{15}
\]
and its second derivative contains \(DT_g[h]D\mathcal F_g[k]\), the exchanged term, and \(D^2T_g[h,k]\mathcal F_g\), in addition to \(T_gD^2\mathcal F_g[h,k]\). Trace reversal is algebraic, so it adds no derivative order.

The following exact contributions all belong in the coefficient ledger: the chart term \(E\cdot\Phi''\); the negative Schur Hessian \( -S_{U\alpha}L^{-1}S_{\alpha U}\); \(\partial_t(L^{-1})=-L^{-1}(\partial_tL)L^{-1}\); harmonic terms \(C\,\delta\Gamma\), \(hH\) and differentiated index/trace factors; and the just-displayed residual multiples. Their local coefficients require at most two jets of \(U,\alpha\). No physical equation sets their body residuals to zero here. Neither their signs nor their omission is an adjustable symmetrizer choice.

Let \(\mathfrak a(U)\) collect the expanded local saddle/natural coefficients, their ordinary Green factors, and the finite Wilson transport data. For the local/transport coefficient part the derivative ledger, (3) and (8) give

\[
 \|\mathfrak a(U)\|_{C^{m+7}}
 \le C_m(B_0)(1+|U|_{m+20}).                        \tag{16}
\]

The count is explicit: local Hessian coefficients use at most two \(U,\alpha\) jets; \(C^{m+7}\) consequently needs \(U,\alpha\) in joint \(H^{m+12}\). The conservative (8) at index \(m+12\) bounds that alpha norm using \(U\) at index \(m+20\). It overpays some spatial derivatives deliberately. The three derivatives above \(C^{m+4}\) allow the fixed time-form coefficient offset without repeatedly paying it. For \(m=0\), the same low norm in (2) controls the coefficient constant.

Every fixed parameter derivative has the same offset:

\[
 \|D^r\mathfrak a(U)[h_1,\ldots,h_r]\|_{C^{m+7}}
 \le C_{m,r}(B_0)\left[
 (1+|U|_{m+20})\prod_i|h_i|_{20}
 +\sum_i|h_i|_{m+20}\prod_{\ell\ne i}|h_\ell|_{20}\right].
 \tag{17}
\]

This includes scalar target/potential tensors, the metric/radius weights, actual sigma Killing/source maps, \(K=L_0e^{H(c)}\), their inverse and derivatives, and the complete Real-carrier maps used later for odd propagation. Matrix differentiation uses the integral derivative of the exponential; it does not assume commuting coefficient variations. Boundary fields and bulk traces stay in their respective spaces.

## 6. Wilson transport and finite Green words

The actual Wilson map is governed by \(T_r=-A_rT,T(0)=I\). Its directional variation \(v_h=T^{-1}\delta T\) satisfies \(v_{h,r}=-T^{-1}hT\). The gradient/Hessian formulas W1–W4 of REFERENCE_TAME retain the ordered \(v_h(r)\) term, all endpoint involution variations, and the off-shell \(V_w\delta^2w\). Commuting time as well as base derivatives in this finite-interval ODE has the same total weight. Unitarity bounds the leading propagator with no high coefficient in Gronwall. The endpoint value is an integral, not a trace of \(h\). Thus (16)–(17) include its actual order-zero Volterra map; no smoothness is assigned to its diagonal-step kernel.

The nonlocal Schur maps are finite words built from \(R,R^*,G\), the ordinary \(L^{-1},C^{-1},(C^*)^{-1}\), fixed complement projections and the local shift maps. The largest unreduced shift source is second spatial order. Mass/projection words have net order zero; gyro words have order one; stiffness words and their natural tuple have order two. A time derivative introduces differentiated letters and the inverse identity in §5, not a new inverse loss.

For tangential multiindices \(D^\beta\), every differentiated inverse word is obtained by
\[
 D(L^{-1})=-L^{-1}(DL)L^{-1}
 \tag{18}
\]
and Leibniz. In a term with coefficient derivative weights \(\beta_1,\ldots,\beta_a\) and unknown derivative \(\gamma\), their sum is \(\beta\). A differentiated \(L\) remains spatial order two and its two adjacent inverses preserve the original word's net spatial order. Each nonzero diverted weight lowers the unknown's mixed derivative count by that weight. Spatial normal derivatives are recovered by the elliptic rows, not by asserting that \(\partial_r\) preserves an inverse's boundary domain.

The weighted estimates are therefore the mixed versions of REFERENCE_TAME §6: at any fixed word order, estimate the high factor at the requested level and every other factor at its fixed low level. Composition produces a high unknown norm or one high coefficient/direction norm times a low unknown norm. The outer high-coefficient term multiplies only the inner low estimate. It never multiplies the inner high-coefficient estimate. Interpolating intermediate diverted weights gives this same two-term bound, rather than one \(+4\) per letter or per rung.

Concretely, for \(m\ge6\), these estimates have the conservative form
\[
 \|W_Uv\|_{Z_m}\le C_m(B_0)
 \big[|v|_{m+d}+(1+|U|_{m+20})|v|_{d+6}\big],
 \qquad d=0\ \hbox{or}\ 1,                          \tag{19}
\]
for mass/projection or gyro words respectively. Stiffness has the corresponding \(\mathcal Y_m\) norm and \(d=2\). Directional versions replace one coefficient high norm by one high direction as in (17). The fixed low allowance six covers all intermediate strong trace slots and is not added at successive compositions.

For a pure time/tangential commutator with an order-zero word, the leading \(W_UD^\beta v\) is removed. Every remaining term has at least one diverted coefficient derivative; in the weak low operator norms its unknown order is at most \(|\beta|-1\), apart from fixed spatial word order. This is the derivative-weight statement needed by the time/energy recursion. It does not declare every coefficient norm to be the same highest norm at every term.

At the energy level the original weak maps give \(M^{\pm1},\Pi:H\to H\), \(K:V\to V^*\), and \(D:V\to H\), with the same parameter/time weight expansion. Their genuine conormal outputs are retained in the \(V^*\) pairing. A stiffness form commutator is not relabelled as \(H\) forcing. At \(X^0\) use \(R^*:H\to W^*\), \(L^{-1}:W^*\to W\), \(R:W\to H\); this avoids a normal trace of an \(L^2\) vector. Higher strong levels use the actual Robin source and half-order traces. The finite reference kernel remains projected out only in these complementary inverses.

## 7. Explicit nonlinear second derivative estimate

For the iteration interface fix the low grade \(m_0=30\). Write \(u=(U,p)\) for the full coordinate unknown and
\[
 \|u\|_{\mathscr X_m}=|U|_{m+2}+|p|_{m+1}.
 \tag{20}
\]
Use a bounded \(\mathscr X_{30}\) subset of the positive neighborhood, with the same fixed gaps and extension slab. For \(m\ge30\), a conservative second derivative estimate is
\[
\begin{split}
 \|D^2\widetilde{\mathcal E}(u)[h,k]\|_{\mathscr Y_m}
 \le C_m(\|u\|_{\mathscr X_{30}},\text{fixed gaps},I_0)
 \big[&
 \|h\|_{\mathscr X_{m+20}}\|k\|_{\mathscr X_{30}}
 +\|k\|_{\mathscr X_{m+20}}\|h\|_{\mathscr X_{30}}\\
 &+(1+\|u\|_{\mathscr X_{m+20}})
       \|h\|_{\mathscr X_{30}}\|k\|_{\mathscr X_{30}}\big].
\end{split}
 \tag{21}
\]
The constants are bounded when the displayed low norm is bounded; they do not depend on a higher body norm. Parameter segments stay in that low neighborhood. This supplies the conservative choices \(r=r'=20\). The reserve is not an assertion that the residual has differential order twenty: (13) remains a C2 map \(\mathscr X_m\to\mathscr Y_m\).

Here is a direct proof of the estimate, including the delicate terms. Apply the first and second parameter identities (9) with the Sobolev-coefficient proof of (12). Each resulting strong natural tuple has one high \(U,h,k\) factor at index at most \(m+2\), or a product of fixed low factors; the terminal pure-time tuple uses the weak \(H^1\) inverse and only the permitted value trace. Substitute these differentiated alpha fields into the original local two-derivative Euler densities, rather than first estimating all their expanded coefficients in \(C^{m+7}\). Products and contractions obey (3). Thus the high differentiated field occurs in the joint Sobolev factor, and all other factors have the fixed low supremum/trace norm. Fractional natural products use their stated half-order spaces. The source-map, mixed-character and interval-integral terms satisfy the same bound. For the ordered Wilson terms use their finite-interval integral variation; no endpoint trace of a highest \(L^2\) variation is introduced. Interpolation deals with the intermediate distributions of derivatives.

Finally differentiate the exact normalization (14). The three extra products \(DT_g[h]D\mathcal F_g[k]\), its exchange and \(D^2T_g[h,k]\mathcal F_g\) still have one high Sobolev factor and at most two derivatives on physical fields. The fixed reference pressure row is affine in \(p\); the chosen fixed matter row signs introduce no body-dependent pressure normalization. Coordinate pullbacks and their residual multiples have already been included. These steps prove a one-high-factor bound using the actual Sobolev levels of §4; enlarging each high norm to the displayed \(m+20\) yields (21). In particular the allowance twenty is paid once, not for each factor, parameter derivative or Green inverse.

Together with the physical inverse estimate of [CLOSURE_INVERSE](FOUNDATION_CLOSURE_INVERSE_2026-09-08.md), whose high source grade is \(m+8\) and high body grade is \(Z_{m+30}\), this gives the interface data \(s=8\), \(s'=28\) in the position grading (20). This note supplies the map estimate and those translations only. The finite iteration threshold, common-time construction and uniqueness argument belong to the separate iteration proof.

## 8. What has and has not been transferred

Equations (8), (10), (16)–(19) transfer the assembled coefficients, ordinary Green words, boundary/source maps and their parameter/time derivatives to one physical total Sobolev grading with a conservative fixed allowance 20. Equations (11)–(13) additionally give the finite-level C2 equation map at its actual order two, and (21) fixes an explicit conservative nonlinear estimate for the iteration interface. The highest pure-time Gauss field uses the weak rung, while the spatial natural row uses a different strong rung. This closes that distinction rather than inflating the nonlinear map's differential order to twenty.

The estimates are uniform only in the declared low positive principal neighborhood on the fixed extension slab. They do not prove a common-time nonlinear solution theorem, compatible approximation or initial-constraint solvability. To conclude nonlinear convergence one must use the actual normalized map (14), the evolution inverse estimate in the same grades, its source and parameter bounds, the smoothing construction, and an explicit common-time/small-residual hypothesis. The constraint/uniqueness argument must recover the finite Gauss and harmonic equations at a reduced zero. No quantum or unrestricted higher-curvature statement follows.

The concrete negative checks are: forgetting the short mass decoder changes fixed S2 inputs; assigning \(H^2\) to the top weak Gauss rung fails on \(\alpha_n\) above; dropping moving natural rows omits differentiated coefficient sources; dropping \(V_w\delta^2w\) fails the existing Wilson fixture; dropping \(DT_g[h]\mathcal F_g\) changes the off-shell derivative. The present result is a written PDE/coefficient argument, not a numerical certificate obtained by sampling bodies.
