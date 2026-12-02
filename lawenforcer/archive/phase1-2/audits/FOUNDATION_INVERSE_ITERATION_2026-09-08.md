# A causal all-grade smoothing scale and the nonlinear iteration interface

Date: 2026-09-08. Foundation step 9. This new successor concerns the same selected leading two-derivative classical action S2. Earlier artifacts are unchanged.

**Result.** An explicit signed Schwartz kernel supplies causal flat-time smoothing at every grade, and one Seeley-type operator extends the spatial fields at every grade. Combining these with the actual reference value/Coulomb projections supplies the smoothing scale that the preceding finite-moment construction left open. A verified primary inverse theorem then gives the conditional convergence statement in section 6. Its off-shell right-inverse and physical subsidiary hypotheses are stated, rather than assumed proved by smoothing. No unrestricted nonlinear existence theorem is claimed here.

## 1. An all-moment causal kernel exists

The previous compact-past-kernel obstruction does not apply to a rapidly decreasing kernel with unbounded past support. Put

\[
 P_\infty=\prod_{j=1}^\infty(1-2^{-j})>0,\qquad
 p(z)=P_\infty^{-1}\prod_{j=1}^\infty(1-z2^{-j})
       =\sum_{k=0}^\infty a_kz^k .                    \tag{1}
\]

The product converges uniformly on compact complex sets. Its functional equation p(2z)=(1−z)p(z) gives

\[
 a_0=P_\infty^{-1},\qquad
 a_k={(-1)^k\over P_\infty\prod_{j=1}^k(2^j-1)},
 \qquad
 |a_k|\le P_\infty^{-2}2^{-k(k+1)/2}.                 \tag{2}
\]

Thus every weighted sum sum |a_k|2^(kn) is finite. Since p(1)=1 and p(2^n)=0 for integers n>=1,

\[
 \sum_k a_k=1,\qquad
 \sum_k a_k2^{kn}=0\quad(n\ge1).                      \tag{3}
\]

Choose a smooth normalized bump rho0 supported strictly inside (1,2), and set

\[
 \rho(s)=\sum_{k=0}^\infty a_k2^{-k}\rho_0(s/2^k).
 \tag{4}
\]

The bump supports are disjoint, with smooth zero transitions. Equation (2) proves that rho is Schwartz, is supported in [1,infinity), and obeys

\[
 \int_0^\infty s^n\rho(s)\,ds=\delta_{n0}
       \quad\hbox{for every integer }n\ge0.           \tag{5}
\]

The kernel is signed; no positivity is asserted. Absolute moment summability justifies interchanging the sum and integral. This is compatible with the earlier no-go statement: rho is not compactly supported and need not possess a convergent positive exponential moment.

## 2. Causal flat-time smoothing at every grade

For u smooth on [0,T] and flat at t=0, extend it by zero for negative times. Define, with theta>=1,

\[
 J_\theta u(t)=\int_1^\infty\rho(s)u(t-s/\theta)\,ds.
 \tag{6}
\]

Only past values are used. For t<1/theta the result is identically zero. Time derivatives commute on the smooth zero extension. Taylor expansion and (5), or integration by parts on the Schwartz kernel, yield all-grade gain and approximation estimates. In particular, for integers b>=a>=0 and any fixed Banach component space Z,

\[
 \|J_\theta u\|_{C^bZ}\le C_{a,b}\theta^{b-a}\|u\|_{C^aZ},
 \qquad
 \|(I-J_\theta)u\|_{C^aZ}
       \le C_{a,b}\theta^{a-b}\|u\|_{C^bZ}.          \tag{7}
\]

All constants are finite absolute moments or derivative norms of rho. No finite moment ceiling remains. The same proofs use Young's inequality and Taylor's integral remainder in L2 time. For the theta derivative define nu(s)=rho(s)+s rho'(s). Integration by parts gives integral s^n nu(s)=−n integral s^n rho(s)=0 for every n>=0. Since

\[
 \partial_\theta J_\theta u
     =\theta^{-1}\int\nu(s)u(t-s/\theta)\,ds,
 \tag{7a}
\]

all-grade gain or Taylor remainder estimates give the extra theta^−1 factor, including when the output grade is lower than the input grade. No end-time extension is required: for t<=T all evaluated values precede t. In L2 arguments an extension by zero above T can be used only to perform convolution estimates; its possible endpoint jump cannot reach t<=T because the kernel has strictly positive delay.

## 3. The same coefficient sequence gives a universal spatial extension

Let b_k=1−2^(k+1)<0. Equations (3) and the binomial theorem imply

\[
 \sum_k a_kb_k^n=1\quad(n\ge0),\qquad
 \sum_k|a_k||b_k|^n<\infty.                           \tag{8}
\]

For a fixed cutoff chi equal to one near zero, supported in a sufficiently small positive collar, extend across r=0 by

\[
 Eu(r)=\sum_{k\ge0}a_k\chi(b_kr)u(b_kr),\quad r<0,
 \qquad Eu(r)=u(r),\quad r\ge0.                       \tag{9}
\]

At every fixed negative r the sum is finite. The weighted absolute bounds show convergence in each derivative norm and equality of every boundary jet. Scaling each summand proves boundedness on every nonnegative integer Sobolev space, with the same extension E and constants depending on the grade. Repeat at the other end and use fixed bundle charts. This is a direct Seeley-type construction; the original primary theorem is [Seeley, *Extension of C-infinity functions defined in a half space*](https://doi.org/10.1090/S0002-9939-1964-0165392-8).

Consequently the previous finite reflection ceiling can be removed. At positive spatial grades the fixed value-row correction and reference Coulomb projection from [the compatibility proof](FOUNDATION_REGULARITY_COMPATIBILITY_2026-09-08.md) have their stated bounds. A further correction is necessary at spatial H0: a fixed-width trace lift is not H0 bounded. The next section supplies the required scale-dependent collar. The physical natural conormal remains in the equation map, not in the smoothing constraints.

## 4. A concrete component scale and its full smoothing estimates

### 4.1 The necessary H0 repair is a thin geometric collar

At the selected reference the endpoint projectors are constant over T3. Write T_theta=restr S_raw(theta)E, where S_raw is a smooth spatial Fourier cutoff equal to one near zero. Let Gamma_D select only the forbidden tangential values; it does not include the augmented normal/sigma row. For h=Gamma_D T_theta q, define on disjoint endpoint collars

\[
 E_\theta h=\chi(\theta r)h(x),\qquad
 \widetilde T_\theta q=T_\theta q-E_\theta\Gamma_D T_\theta q.
 \tag{9a}
\]

Use the analogous inward coordinate at the other end. Choose a fixed theta0 large enough that collars are disjoint; replacing theta by theta0 theta normalizes the parameter to theta>=1. Tangential frequencies of h are bounded by a fixed multiple of theta. Consequently, for each integer b>=0,

\[
 \|E_\theta h\|_{H^b}\le C_b\theta^{b-1/2}\|h\|_{L^2},
 \qquad
 \|\partial_\theta E_\theta h\|_{H^b}
       \le C_b\theta^{b-3/2}\|h\|_{L^2}.             \tag{9b}
\]

For a=0, the Fourier trace bound gives ||h||L2<=C theta^(1/2)||q||L2. For an integer a>=1 and Gamma_D q=0, apply the multiplicative L2/H1 trace estimate to T_theta q−q and the Fourier approximation bounds; it gives ||h||L2<=C_a theta^(1/2−a)||q||Ha. The trace of the raw theta derivative obeys C_a theta^(−1/2−a)||q||Ha; for a=0 use its annular Fourier cutoff, and for a>=1 use its L2/H1 estimates. Thus (9a) is H0 bounded, gains all positive grades, and approximates the identity at the required rates. Its theta derivative has the extra inverse power in every pair of grades. For the zero/zero approximation estimate boundedness suffices; convergence there follows by density of smooth geometric-value fields. No high normal trace of an arbitrary L2 input was assumed.

Finally apply C=I−R0(R0*R0)^+R0*. This reference weak projection is H0 bounded and bounded at every positive grade by the ordinary gauge estimates. It preserves the corrected forbidden tangential values and restores the **joint normal/sigma row itself**. Therefore

\[
 S_{sp}(\theta)=\mathcal C\widetilde T_\theta          \tag{9c}
\]

has all these estimates on the fixed reference slice down to spatial H0. Independent sigma is smoothed tangentially before applying C. No separate fixed-width normal/sigma trace correction is used. The pressure component uses the same thin-collar idea for its actual forbidden values, followed by its finite complement projection, without a Coulomb condition on pressure. This construction uses the fixed product reference/projectors of the declared chart, not a new all-bundle gauge trivialization.

### 4.2 Component scales including the highest-time H0 term

Fix T>0 and a reference positive chart. Let E^s be ordinary spatial H^s on the graph cylinders, independent sigma H^s on T3, and H^s on T3 for the base metric, radius and coefficient fields. The physical field variables are the fixed reference-slice coordinates, not an extra independent Higgs. For integers m>=0 set

\[
 \|u\|_{Z_m}^2=
  \sum_{j+k\le m}\|\partial_t^j u\|_{L^2(0,T;E^k)}^2.
 \tag{10}
\]

Each Z_m is the completion of smooth flat-at-zero fields in this norm, with the fixed geometric and reference Coulomb restrictions when applicable. Their intersection consists of smooth fields whose complete time jet vanishes at zero. In particular the highest-time component is genuinely spatial H0. The thin-collar construction above is what makes the smoothing bounded there; the fixed positive-grade trace projector alone would not suffice. All manipulations use the sum of time derivatives in ordinary spatial Sobolev spaces and do not take an unjustified time-dependent trace of an H0 vector.

For a concrete free-source presentation use the equivalent Coulomb pressure saddle. The evolution positions q (including sigma/base fields) lie in the fixed reference slice. Pressure p has the actual forbidden value rows and the fixed complementary normalization. Choose

\[
 \mathbb X_m=Z_{m+2}(q)\oplus Z_{m+1}(p),
 \qquad
 \|(f,h_N)\|_{\mathbb Y_m}^2=
   \|f\|_{Z_m}^2+
   \sum_{j+k\le m}\|\partial_t^j h_N\|_{L^2_t
                         H^{k+1/2}(\partial\Omega)}^2.
 \tag{11}
\]

All entries are flat completions. Here f includes bulk, independent sigma and base equation sources. Pressure contributes through its gradient and its actual sigma pairing, and therefore costs one fewer derivative than q. Temporal Gauss and the stiffness auxiliary may remain the explicit ordinary elliptic functionals of the reduced variables. The natural source hN is retained; it is not replaced by a boundary delta function or forced to vanish during iteration. Fixed essential value rows are built into the unknown scale. No freely prescribed pressure Neumann row or independent sigma-to-trace identification is added.

The two-derivative differential equation maps the displayed q order to the displayed f order, and a first derivative followed by a normal trace maps to the hN order. Nonlinear tame estimates for the entire reduced map still have to check its elliptic compositions; this order bookkeeping is not such an estimate. One can also work in the projected reduced source space, but then its boundary/gradient quotient and smoothing must be explicitly identified. The pressure saddle avoids declaring a projected operator onto an unrestricted raw bulk source space.

Use (9c) on the evolution positions and the stated pressure variant. On raw source components use ordinary spatial smoothing directly, including its half-integer baseline on the natural sources. The gauge projection and finite complement are fixed; the geometric collar correction is explicitly theta dependent. The ordinary gauge estimate supplies the projection's all-order bound. Choose the low-grade neighborhood in section 5 high enough to control nonlinear multiplication and the positive principal chart; no nonlinear algebra property of the lowest H0 grade is presumed.

Now set S(theta)=J_theta S_sp(theta). The factors commute in time, preserve all zero jets and satisfy, on both families in (11),

\[
 \begin{split}
 \|S(\theta)u\|_\beta
   &\le C_{\alpha\beta}\theta^{(\beta-\alpha)_+}\|u\|_\alpha,\\
 \|(S(\theta)-I)u\|_\beta
   &\le C_{\alpha\beta}\theta^{\beta-\alpha}\|u\|_\alpha
                      &&(\beta\le\alpha),\\
 \|\partial_\theta S(\theta)u\|_\beta
   &\le C_{\alpha\beta}\theta^{\beta-\alpha-1}\|u\|_\alpha.
 \end{split}                                                    \tag{12}
\]

To check the joint gain, distribute the lower total grade between time and space below the requested pair (j,k), and apply the separate gain estimates. For approximation use I−J S_sp=(I−J)+J(I−S_sp): the extra grades can all be paid in time in the first term and all in space in the second. For the theta derivative use (7a) and the Fourier cutoff derivative. When the output grade is lower, the differentiated kernel has all zero moments and the cutoff derivative is confined away from zero frequency, giving the negative exponent in (12). The same fixed extensions and projections are used at every grade. Constants depend on the grades but are bounded on each finite set of integer grades, as required. Interpolation supplies the half-integer spatial baseline for natural sources.

In particular, S(theta) maps the lowest flat completion to smooth fields which vanish identically for 0<=t<1/theta. This supplies actual smoothing operators on the flat spaces; Borel surjectivity was not used to claim that they exist.

The connection to the natural supremum-in-time wave energy scale is finite and explicit. Write U_m=sum_(j<=m)||u^(j)||C_t E^(m+1−j)+||u^(m+1)||C_t E^0. For flat fields, the fundamental theorem in time and the finite interval give U_m<=C_T||u||Z_(m+2) and ||u||Z_(m+2)<=C_T U_(m+1). Thus a proved all-grade tame energy inverse can be transferred to this scale with fixed extra shifts; it is not necessary to assign a different loss at every m. The same conversion must include the natural-source half orders and reconstructed pressure.

## 5. The exact inverse-theorem hypothesis to be checked

Fix one smooth compatible initial datum and one smooth curve U* realizing all its formal jets in the chosen coordinates, including the determined auxiliary jets. Define the translated reduced evolution map

\[
 \mathcal F(v)=\mathcal E(U_*+v)-\mathcal E(U_*),
 \qquad f_*=-\mathcal E(U_*),\qquad \mathcal F(0)=0.
 \tag{13}
\]

Its natural boundary residual is part of E. Compatibility makes f* flat. At each smooth v, the off-shell derivative must include the residual-contracted chart Hessian, all parameter derivatives of the Gauss inverses and the actual moving conormal derivatives. A physical tangent inverse valid only when E(U*+v)=0 is not sufficient for the following hypotheses.

For clarity use m0 for a fixed low grade and r,r',s,s' for four fixed nonnegative integer losses. Require a bounded low-grade neighborhood U of zero in X_(m0), a twice differentiable F on the displayed scale, and

\[
 \begin{split}
 \|\mathcal F''(v)[h,k]\|_{\mathbb Y_m}
 \le C_m\{&\|h\|_{\mathbb X_{m+r}}\|k\|_{\mathbb X_{m_0}}
       +\|h\|_{\mathbb X_{m_0}}\|k\|_{\mathbb X_{m+r}}\\
       &+(1+\|v\|_{\mathbb X_{m+r'}})
          \|h\|_{\mathbb X_{m_0}}\|k\|_{\mathbb X_{m_0}}\},
 \end{split}                                                     \tag{14}
\]

and, at **every** v in U intersect X_infinity, a linear map Psi(v):Y_infinity to X_infinity such that

\[
 \mathcal F'(v)\Psi(v)g=g,
 \qquad
 \|\Psi(v)g\|_{\mathbb X_m}
  \le C_m\{\|g\|_{\mathbb Y_{m+s}}
           +\|g\|_{\mathbb Y_{m_0}}\|v\|_{\mathbb X_{m+s'}}\}.
 \tag{15}
\]

Constants may include finitely many norms of the fixed U*, but must be uniform on the specified low-norm neighborhood at each grade. Adding a harmless low-source term to (15) is absorbed in its first term after normalizing the increasing norms. The losses are independent of m. Source surjectivity is in the actual combined evolution/natural-source space (11), with pressure normalized; no unproved full-source Ward projection is hidden in it.

The verified primary framework is [Secchi, *On the Nash–Moser iteration technique*, assumptions 2.1–2.2, definition 2.3 and theorem 2.4](https://www.researchgate.net/publication/307210931_On_the_Nash-Moser_Iteration_Technique), using the full text uploaded by its author; the [institutional record](https://iris.unibs.it/handle/11379/483535?mode=complete) identifies the publication. It requires (12), (14), (15) throughout a neighborhood. With

\[
 m_*\ge m_0+\max(r,r')+\max(s,s'),
 \qquad \|f_*\|_{\mathbb Y_{m_*+s+1}}\le\epsilon,
 \tag{16}
\]

its conclusion supplies a solution in X_(m*). Its additional-regularity argument upgrades the same constructed solution whenever the source is smoother, without a new high-grade smallness assumption. Hence smooth f* yields a smooth solution on that same fixed interval. The cited theorem is an existence/right-inverse result; uniqueness and physical reconstruction are separate obligations here.

## 6. Conditional iteration closure on one interval

**Conditional theorem.** Suppose the actual pressure-saddle reduced map (13) satisfies (14)–(15) on a positive low-norm chart of the spaces (11), with full flat-source surjectivity, and the one finite smallness test (16) holds on [0,T]. Then the smoothing (12) and the primary theorem give a smooth flat v on that same interval satisfying E(U*+v)=0, including its natural rows. No continuous choice of Borel extension as a function of unrestricted jet lists is required.

For transparency, the error-correction scheme uses theta_n=(theta_0^2+n)^(1/2). Given v_n and accumulated errors A_n=sum_(k<n)e_k, choose g_n recursively so that

\[
 \sum_{k=0}^n g_k+S_Y(\theta_n)A_n=S_Y(\theta_n)f_*.
 \tag{17}
\]

Set delta v_n=Psi(S_X(theta_n)v_n)g_n, v_(n+1)=v_n+delta v_n, and define e_n by F(v_(n+1))−F(v_n)=g_n+e_n. Direct telescoping gives

\[
 \mathcal F(v_{N+1})-f_*
  =(S_Y(\theta_N)-I)f_*+
       (I-S_Y(\theta_N))A_N+e_N.                     \tag{18}
\]

The quadratic and smoothing-substitution errors are controlled by (14); (15) bounds the increment. Equation (18) shows why simply applying a smoothed Newton inverse with no accumulated-error accounting is not the stated theorem. Flatness is exact at every step because the source and unknown smoothing act on flat completions and Psi has flat output. The convergence assertion follows only when the hypotheses and smallness test have been verified.

For the common-lifespan issue, a fixed smooth flat residual obeys ||f*||Y_K([0,T])=O(T^N) for every fixed K,N as T decreases. This follows by integrating the vanishing time jets in each required spatial norm; natural-source norms have the same property. To deduce (16) by shortening time, the low-order inverse/nonlinear constants must be uniform for 0<T<=T0, or one must prove a sufficiently controlled, for example polynomial, lower bound for the resulting smallness threshold epsilon(T). Flatness cannot be asserted to beat an unspecified threshold which might decay faster than every power.

Once one finite threshold is met, the higher-regularity upgrade in the theorem takes place on this same T. A construction on intervals T_m depending on every derivative order, with no positive lower bound, would not prove smooth existence on a common interval. This distinction survives even when all formal jets exist.

## 7. Finite constraints and the physical subsidiary problem

The chosen reduced map has unrestricted evolution/natural sources. In complementary Routhian reduction the finite reference-stabilizer temporal multiplier is retained before fixing its temporal gauge to zero. Its nine residual Gauss functions are initial constraints and quantities monitored by the action identities. They are not nine freely independent extra output functions appended to (11). An arbitrary Gauss source and an arbitrary evolution source would generally violate their differentiated relation. Harmonic Einstein evolution is likewise part of the output; the harmonic constraint is reconstructed through its subsidiary equation, rather than specified as another arbitrary source.

Thus a physical application of the conditional theorem needs the following exact statements for the chosen map. The companion [off-shell reduction](FOUNDATION_INVERSE_REDUCTION_2026-09-08.md), section 7, supplies this residual reconstruction for the selected chart; it must be used at the converged zero rather than replaced by a condition on every iterate:

1. Vanishing reduced residual and its natural rows reconstruct the complementary temporal and pressure variables and imply the full gauge/matter equations up to the retained finite Gauss functions and harmonic constraints.
2. At zero residual the full action identities, including the mixed colour/PQ current and sigma boundary pairings, give a homogeneous subsidiary system for those remaining quantities.
3. The initial datum satisfies the actual finite Gauss and Einstein constraints and the required harmonic initial jets. Uniqueness of the subsidiary evolution then sets them to zero.

These conditions permit intermediate iterates to have residuals. They do not impose the homogeneous on-shell Ward identity on every Newton source. The four mean gravitational cokernel directions describe the stationary torus constraint problem; they are not four universal conserved numbers assigned to each moving body. No inverse on an unprojected changing stabilizer is used.

A full nonlinear finite-corner projector for arbitrary initial data is unnecessary for the conditional fixed-data existence statement: the chosen datum already satisfies its complete hierarchy. It would be needed for a stronger density or unconstrained-data parametrization theorem. Dependence on initial data can be obtained only after a separate direct difference estimate, rather than by claiming an unrestricted smooth Borel section.

## 8. Verification and present application status

The coefficient/product identities, causal support, all moments, universal extension bounds and smoothing estimates are proved above. **60 exact rational controls passed** in an inline Python/Fraction execution: twenty finite-product moment identities, twenty universal-extension jet moments, eight coefficient recurrences, seven differentiated-kernel moment identities and five telescoping residual identities. The product controls use exact finite products of degrees one through five and do not substitute those truncations for the proved infinite-product limit. Such checks do not prove the continuum inverse bound or a physical subsidiary theorem.

The companion [off-shell reduction](FOUNDATION_INVERSE_REDUCTION_2026-09-08.md) specifies the exact pressure/harmonic residual map and proves its smooth flat-source surjectivity, inverse and final Gauss/harmonic reconstruction on the declared chart. Its higher-baseline mixed scale has the same smooth intersection; a quantitative transfer must keep track of the fixed grade shifts. The [tame companion](FOUNDATION_INVERSE_TAME_2026-09-08.md) proves a moving time-form high-low estimate and a stationary full-component inverse with fixed energy-source loss two. Its improved total-order staircase also shows that a growing loss is not forced by the preceding smoothness bootstrap. The stationary result is not the neighborhood of inverses required by (15).

The remaining quantitative issue is the **joint moving spatial high-low coefficient estimate**, including all pressure/Gauss/sigma and half-order natural rows, and its transfer to the off-shell map with uniform low-grade time bounds. These, and the tame nonlinear second-derivative estimate in the same coordinates, are what must complete (14)–(16) before the conditional theorem becomes a general nonlinear graph theorem. The all-grade smoothing and fixed-data Borel issue no longer obstruct that route. This note does not substitute a scalar Robin inverse, an on-shell tangent family or finite matrix tests for the remaining bounds. It does not change the action, predict a vacuum or assert a quantum completion.
