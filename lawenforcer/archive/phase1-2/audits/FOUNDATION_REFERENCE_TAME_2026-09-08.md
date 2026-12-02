# Spatial high–low estimates on the fixed graph reference chart

Date: 2026-09-08. New successor; earlier artifacts are unchanged. The action is the selected two-derivative S2. This note addresses the coefficient dependence of the **spatial** elliptic estimates for its ordinary bosonic tangent system; the first-order odd solver is separate. It does not assert convergence of a nonlinear evolution iteration.

The reference chart is the compact T3 product used in [REGULARITY_ELLIPTIC](FOUNDATION_REGULARITY_ELLIPTIC_2026-09-08.md). Its weak realization, low-order elliptic estimate, fixed finite gauge complement, principal complementing condition and weak-to-strong identification are taken from that proof. The new issue is whether high coefficients enter linearly, outside the low-norm constant. The proof below commutes only the low-order estimate and retains the local pressure and stiffness-Gauss auxiliary.

## 1. Exact scales and coefficient conventions

The positions q have ordinary component H^(m+2) on each cylinder, independent sigma H^(m+2) on T3, and ordinary H^(m+2) base fields. The Coulomb pressure p has bulk H^(m+1); the stiffness auxiliary eta has bulk H^(m+2). Put

\[
 Z_m(q,p,\eta)=\|q\|_{X^{m+2}}
                   +\|p\|_{H^{m+1}}+\|\eta\|_{H^{m+2}} .
 \tag{1}
\]

This is a component Sobolev norm, not a power-domain norm. Let Y_m contain bulk and independent-sigma H^m equations, natural conormal H^(m+1/2), fixed value-row H^(m+3/2), Coulomb divergence H^(m+1), and the ordinary eta equation/conormal at H^m/H^(m+1/2). Only compatible affine tuples are admitted. Fixed physical slice/value rows can instead be homogeneous throughout.

The fixed allowed normal row is P_A(n rho a_r+C0* chi)=0. Forbidden tangential values and relative PQ values are fixed as in the preceding notes. Neither the normal component nor the independent sigma is discarded. Tangential reference derivatives preserve these rows. The nine reference gauge directions have their existing fixed complement; no moving unprojected kernel is inverted.

Write **a** for the finite tuple of coefficients of the expanded local saddle equations and natural rows, including its actual shift-generated principal coupling to eta, the independent-sigma operator, lower bulk/boundary matrices and the positive base elliptic block. Add the finite transport data for the actual Wilson Hessian, as specified in section 5, and the fixed finite-rank complement maps. Off shell the Wilson Hessian is not generally a fixed smooth-kernel operator: its second holonomy variation contains an ordered integral with a diagonal step. Section 5 retains and estimates that term. This is the coefficient/transport tuple of the actual variational saddle, not a freely selected scalar Robin replacement.

For definiteness use

\[
 A_m=1+\|\mathbf a\|_{C^{m+4}},
 \qquad m\ge0 .                                      \tag{2}
\]

Bulk coefficients and Wilson transport coefficients are measured on closed cylinders, boundary/endpoint coefficients on T3. Fixed smooth finite-rank kernels have their fixed seminorms. No C norm is assigned to a Heaviside kernel. The fixed offset four is deliberately conservative. A low bound A0 also includes inverse kinetic/length/lapse bounds, the normalized interior and boundary-symbol margins, the reference-complement inverse bound and a fixed coercive shift lambda. The principal chart is fixed independently of m. High derivatives may be arbitrarily large; they are not included in the constant denoted C_m(A0).

The shifted joint operator is denoted by A_lambda(**a**). The previously proved estimate at m=0, and its weak inverse, are

\[
 Z_0(z)\le C(A_0)\|A_\lambda(\mathbf a)z\|_{Y_0},
 \qquad z=(q,p,\eta).                                \tag{3}
\]

For the unshifted saddle one retains a low position norm on the right. Uniformity of (3) uses the declared low positive chart and coercive shift; it does not follow merely from pointwise invertibility of each high-order problem.

## 2. The product estimate used at a boundary

For the proof it is useful to keep the coefficient in a supremum norm and the solution in a Sobolev norm. On each fixed smooth component, interpolation and Leibniz give, for integer m>=2 and 1<=j<=m,

\[
 \|\mathbf a\|_{C^{j+1}}\|z\|_{Z_{m-j}}
 \le C_m\big[
       \|\mathbf a\|_{C^2}Z_{m-1}(z)
          +\|\mathbf a\|_{C^{m+1}}Z_0(z)\big].
 \tag{4}
\]

Here and below the notation ||z||_(Z_r) means Z_r(z). To verify (4), interpolate the first factor between C2 and C^(m+1), with high exponent (j-1)/(m-1). Interpolate the second between Z0 and Z_(m-1), with high exponent (m-j)/(m-1). The two exponents add to one; weighted Young gives (4). Fixed extension operators justify interpolation on cylinders and their boundaries. For m=1 the sole product already uses a fixed low coefficient norm and Z0.

The extra coefficient derivative in C^(j+1) is material. For 0<=s<=1, multiplication by a C1 function is bounded on H^s. Consequently a differentiated natural conormal term obeys

\[
 \|(\partial_x^j a)\,
          \gamma\partial_n\partial_x^{m-j}q\|_{H^{1/2}}
 \le C_m\|a\|_{C^{j+1}}\|q\|_{H^{m-j+2}} .            \tag{5}
\]

The trace is taken from H2 after the displayed lower derivatives. It is never a trace of an arbitrary L2 field. An H^(3/2) value-row product uses two coefficient derivatives, covered by the offset in (2). In the physical chart the joint normal/value row is fixed, so its commutator is actually zero.

The independent sigma equation has target L2 at this level. Its couplings to a first bulk derivative, a pressure trace or an eta derivative have H^(1/2) trace control before multiplication. A tangential derivative of chi in a conormal row is bounded by chi in H2 on T3. These are precisely the half-order gains already checked in the elliptic note; they persist in the coefficient commutators.

For primary context, [Poppenberg, section 7, especially theorem 7.4](https://ejde.math.txstate.edu/Volumes/2003/54/poppenberg.pdf) tracks weighted coefficient dependence in elliptic boundary estimates, beyond uniformity at each separate order. That theorem is not invoked as a theorem about this mixed-order augmented saddle. Equations (4)–(10) below supply its particular coefficient bookkeeping and pressure/independent-boundary steps.

## 3. Commuting the low-order saddle estimate

Let partial_x^alpha be a base-tangential derivative of order m. In the product reference chart it preserves the fixed geometric value rows, the joint normal/sigma row and the reference weak Coulomb slice. Constant reference connection matrices produce only fixed lower commutators. Apply (3) to partial_x^alpha z, with all differentiated affine rows retained.

An expanded bulk principal commutator contains
(partial_x^beta a) D^2 partial_x^(alpha-beta)q or the corresponding eta term. A pressure term contains only one derivative of p. A natural principal commutator has the form (5); a sigma principal commutator is the ordinary tangential second-order version. The independent eta Robin source is differentiated along with its interior equation. Fixed finite-rank projections commute with base translations at the reference; more general fixed smooth finite-rank kernels are bounded lower terms with constants determined before m is chosen.

Using (4) and (5), and the Wilson transport estimate proved in section 5, gives a bound for the part with m tangential derivatives and at most two normal derivatives of q/eta, and at most one normal derivative of pressure:

\[
 T_m(z)\le C_m(A_0)\big[
        \|\mathcal G\|_{Y_m}+Z_{m-1}(z)+A_m Z_0(z)\big].
 \tag{6}
\]

For m=0 this is (3). At positive m every coefficient commutator has at least one differentiated coefficient; its solution order is strictly below Z_m. Undifferentiated principal coefficients stay in the left operator of (3). This is why no smallness condition depending on m and no high coefficient in the inverse constant is needed.

The term T_m includes the base fields and all tangential sigma derivatives required by their closed-base elliptic equations. Their bulk/endpoint cross forms are one order lower than the diagonal elliptic blocks, as checked in [REGULARITY_TANGENT, section 5](FOUNDATION_REGULARITY_TANGENT_2026-09-08.md). Their commutators obey the same bound. They do not introduce a new normal derivative of a base field.

## 4. Recovering normals with pressure and eta present

Here is the actual normal recovery at the reference, in a collar with normal coordinate r. Suppress positive constant block weights, which can be inverted in the fixed low norm. The principal Stokes part is

\[
 -(\partial_r^2+\Delta_x)a_i+\partial_i p=f_i,\quad
 -(\partial_r^2+\Delta_x)a_r+\partial_r p=f_r,\quad
 \partial_r a_r+\partial_i a_i=g .
 \tag{7}
\]

First differentiate the divergence equation:
partial_r^2 a_r=partial_r g-partial_i partial_r a_i.
Then the normal vector equation determines partial_r p. The tangential vector equations determine partial_r^2 a_i once tangential pressure derivatives are known. The scalar, relative-PQ and eta principal equations determine their second normal derivatives. Thus the unknown highest normal list is (partial_r^2 a_i, partial_r p, partial_r^2 eta, partial_r^2 Q,...); partial_r^2 a_r is supplied by the fixed divergence equation.

In the admitted principal chart these rows form a finite square normal matrix N(**a**) which is a small perturbation of the invertible reference matrix. The shift/eta principal terms remain entries of this matrix. Its inverse has a low uniform bound. No zero-speed curvature component is divided by a frequency. Differentiating the divergence datum costs exactly the H^(m+1) norm assigned to it in Y_m.

Apply further normal derivatives to these identities, increasing the number of normals and decreasing the number of tangential derivatives at a fixed total order. Highest undifferentiated coefficients remain in N. Every new coefficient derivative multiplies a lower total-order solution jet. Derivatives of N^-1 can equivalently be expanded using

\[
 D(N^{-1})=-N^{-1}(DN)N^{-1}.                        \tag{8}
\]

Repeated expansion has finite products whose derivative orders sum to the total number commuted. Interpolation between the fixed low C norm and C^(m+4) makes each such product bounded by C_m(A0) A_m. Equivalently one can keep N on the left at every normal step and apply (4) to its differentiated terms. The uncommuted source derivatives have order at most m.

This yields

\[
 Z_m(z)\le C_m(A_0)\big[
      T_m(z)+\|\mathcal G\|_{Y_m}
                 +Z_{m-1}(z)+A_m Z_0(z)\big].
 \tag{9}
\]

The normal recovery does not impose an extra pressure boundary condition. Allowed pressure Neumann data remain the consequence of the variational saddle; forbidden pressure values have their original row. Nor is a new derivative boundary condition imposed on a_r: its normal derivatives are recovered by divergence. Sigma has no internal normal derivative and is already handled in T_m.

For m>=1, interpolation on the ordinary component spaces gives Z_(m-1)<=epsilon Z_m+C_(m,epsilon) Z0. Insert (6) in (9) and choose epsilon using only C_m(A0). The result is

\[
 \boxed{
 Z_m(z)\le C_m(A_0)\big[
           \|\mathcal G\|_{Y_m}+A_m Z_0(z)\big].}
 \tag{10}
\]

This is an a priori estimate for the **actual local augmented saddle**, with a fixed coefficient offset four. The already proved smooth inverse and weak-to-strong identification then give

\[
 \|A_\lambda(\mathbf a)^{-1}\mathcal G\|_{Z_m}
 \le C_m(A_0)\big[
       \|\mathcal G\|_{Y_m}+A_m\|\mathcal G\|_{Y_0}\big].
 \tag{11}
\]

No new weak existence assumption is inserted here. For the unshifted saddle, applying (3) with the added source lambda q gives Z0<=C(A0)(||G||Y0+||q||H). Thus its precise version is

\[
 Z_m(z)\le C_m(A_0)\left[
  \|\mathcal G\|_{Y_m}
       +A_m\big(\|\mathcal G\|_{Y_0}+\|q\|_H\big)\right].
 \tag{11a}
\]

An intermediate lambda ||q||H^m is absorbed by interpolation against the shifted high output with constants depending only on m and the low bounds. Equation (11a) is an estimate with the physical low position retained, not an inverse assigned to a zero eigenvalue. The pressure normalization and affine compatibility are those in section 1.

## 5. The actual off-shell Wilson Hessian is an ordered transport map

Use the selected invariant
w=one-quarter tr(H_F W H_J W-dagger),
where W=T(1), T_r=-A_r T, T(0)=I. A_r is anti-Hermitian, so T is unitary. H_J,H_F are the chosen Hermitian endpoint involutions. Any admitted dressed-coordinate variation of an endpoint involution is a finite-dimensional algebraic term; fixed endpoint data have zero variation. No additional endpoint field is introduced here.

For a bulk Lie-algebra variation h, put v_h=T^-1 delta T. Direct differentiation gives the **exact** initial-value equations

\[
 (v_h)_r=-T^{-1}hT,\quad v_h(0)=0,\qquad
 v_h(r)=-\int_0^r T(s)^{-1}h(s)T(s)\,ds .
 \tag{W1}
\]

Let B=W-dagger H_F W and C=[H_J,B]/4. The real pairing on anti-Hermitian matrices is <X,Y>=-Re tr(XY). Apart from fixed positive component-weight factors, the bulk gradient of w is

\[
 G(r)=T(r)C T(r)^{-1},\qquad
 \delta w(h)=\int_0^1\langle G(r),h(r)\rangle dr .
 \tag{W2}
\]

Indeed delta W=W v_h(1), delta B=[B,v_h(1)] for fixed H_F, and
delta w=tr(C v_h(1)).
If the endpoint data vary, add W-dagger delta H_F W to delta B and [delta H_J,B]/4 to delta C. Differentiating (W2) gives

\[
 \delta G_h(r)=T(r)\big([v_h(r),C]+\delta C_h\big)T(r)^{-1},
 \qquad
 \delta C_h=\tfrac14[H_J,[B,v_h(1)]]
 \tag{W3}
\]

for the pure bulk variation, with the just-stated algebraic endpoint terms in the general admitted variation. The v_h(r) term is Volterra; treating its kernel as smooth across r=s would be false.

For V_W=V(w,b), the bulk Hessian is
V_ww delta w(h) G+V_w delta G_h, together with its actual b and endpoint-coordinate blocks. The second term generally survives off shell. It vanishes at the selected stationary critical Wilson value, which explains the simpler stationary rank-one contribution without using it at a moving body.

Here are estimates which include that ordered term. The unitary inhomogeneous transport formula and finite-interval Cauchy–Schwarz imply, for every m>=0,

\[
 \begin{split}
 \|v_h\|_{H^m(\Omega)}
      +\|v_h(1)\|_{H^m(T^3)}
 &\le C_m(A_0)\big[\|h\|_{H^m(\Omega)}
                              +A_m\|h\|_{L^2(\Omega)}\big],\\
 \|K_W h\|_{X^m}
 &\le C_m(A_0)\big[\|h\|_{X^m}+A_m\|h\|_H\big].
 \end{split}
 \tag{W4}
\]

To derive these estimates, first commute base derivatives in T_r=-A_rT. Variation of constants bounds each new derivative by an interval integral of a differentiated A_r times a lower T derivative. The leading homogeneous propagator is unitary; no high coefficient enters Gronwall. The resulting finite products have total derivative weight at most m. Interpolating each coefficient factor between its fixed low C norm and C^(m+4), then applying weighted Young, gives ||T||C^m<=C_m(A0)A_m. Normal derivatives follow from T_r=-A_rT with the same total count.

Next differentiate (W1). Tangential derivatives act on h and the two smooth transport factors. Products interpolate into low transport times the high Sobolev norm of h, or high transport times its L2 norm. A normal derivative of v_h instead uses (W1) and consumes one fewer derivative of h. Its endpoint value is an **integral** of h, so base H^m regularity there uses L2_r H^m_x, not a boundary trace of h. This proves the first line. Formulas (W2)–(W3), ordinary multiplication and the algebraic endpoint/radion blocks prove the second.

The same derivative-weight proof with at least one derivative placed on a background transport coefficient bounds [partial_x^m,K_W]h by C_m(A0)(||h||H^(m-1)+A_m||h||H), for m>=1. In normal recovery its uncommuted H^m bound in (W4) is two orders below q in H^(m+2). Therefore it contributes only the lower terms already allowed in (6) and (9). The Wilson functional has no derivative of its variation h along the interval, so it adds an order-zero bulk force and algebraic independent-endpoint/base forces, not a new conormal row.

Finally variations of the background transport data satisfy (W1) themselves. Differentiating (W3) again gives finite ordered transport products, with no new derivative of an unknown h. Their bounds have one high background/direction norm at a time. Thus the coefficient-direction bound in section 6 remains valid for the actual Wilson map with the harmless A_m B0 term displayed there. This proves the needed lower-order treatment without assigning smoothness to a diagonal-step kernel.

## 6. Ordinary Robin/cross Green maps and parameter differences

The same argument, with no pressure/sigma differential unknown, applies to each ordinary gauge operator L=R*GR, C=R0*R and C*=R*R0 on the fixed complement, and to the relative PQ Dirichlet operator. Their source space is bulk H^m, natural H^(m+1/2), Dirichlet H^(m+3/2); their output is H^(m+2). Their low inverse bounds were already proved separately. Consequently (11) holds for these Green maps with the same fixed coefficient offset.

Let B_m(h)=||h||C^(m+4) for an admitted variation of the **assembled coefficient/transport tuple**. The local differential saddle is affine in its expanded coefficients. The Wilson transport dependence is nonlinear but obeys the finite ordered-product bound in section 5. Leibniz, trace and that interpolation give

\[
 \|(D A)[h]z\|_{Y_m}
 \le C_m(A_0)\big[B_0(h)Z_m(z)
                  +(B_m(h)+A_mB_0(h))Z_0(z)\big].
 \tag{12}
\]

In particular the natural row derivative is included in DA. Applying (11) to
D(A^-1)[h]G=-A^-1(DA[h])A^-1 G proves

\[
 \begin{split}
 \|D(A^{-1})[h]\mathcal G\|_{Z_m}
 \le C_m(A_0)\big[
 & B_0(h)\|\mathcal G\|_{Y_m}\\
 &+(B_m(h)+A_mB_0(h))\|\mathcal G\|_{Y_0}\big].
 \end{split}                                        \tag{13}
\]

The two-body difference has the same estimate with h=a1-a0, with A_m replaced by A_m(a0)+A_m(a1), and low constants uniform on the intervening chart. The resolvent identity supplies the exact difference equation, including both natural-row variations.

The second derivative in two assembled directions h,k has bound
C_m(A0){B0(h)B0(k)||G||Y_m
+[B_m(h)B0(k)+B0(h)B_m(k)+A_mB0(h)B0(k)]||G||Y0}.
This follows from the two ordered inverse-product terms, without commuting their factors, together with the Wilson transport second variation. For a nonlinear body-to-coefficient map there is also its explicit second coefficient variation; it must be substituted into (13), not omitted. Higher fixed parameter order repeats the finite derivative-weight argument. These are spatial parameter estimates; they do not yet assert a joint spacetime evolution inverse theorem.

There is a useful actual-composition corollary. For m>=1, the source R*Gv with v in X^m has bulk H^(m-1), conormal H^(m-1/2) and an independent sigma contribution in H^m. Applying the ordinary Green estimate at index m-1 and then R gives a high–low bound for Pi=I-R L^-1 R*G. The two cross Green maps give the same bound for each factor in the exact reduced mass inverse
(I-R C^-1 R0*) G^-1 (I-R0(C*)^-1 R*).
The component multiplier and geometric-value preservation were checked in REGULARITY_TANGENT section 3. Hence

\[
 \|\Pi v\|_{X^m}+\|M^{\pm1}v\|_{X^m}
 \le C_m(A_0)\big[\|v\|_{X^m}+A_m\|v\|_{X^1}\big],
 \qquad m\ge1 .                                     \tag{14}
\]

The mass statements take v in the fixed slice. The fixed low source X1 is intentional; no strong normal trace of a general X0 vector is taken. At X0 the original weak W* to W gauge inverse separately gives bounded projections and reduced mass maps. Parameter versions of (14) follow from (13) and the exact factor formulas, with one high direction norm or one high body norm at a time. Low-order factors in these products are bounded by A0, so their composition does not multiply two high norms. The fixed reference projection is the corresponding fixed-coefficient case.

## 7. What this closes, and what remains a separate transfer

Equations (10)–(13) address the missing spatial high–low estimate **in assembled local coefficient norms**, on the stated reference chart and with the original pressure/eta/sigma rows. The offset four and the low H2/H1 output are independent of m. This improves the arbitrary high-coefficient dependence left open in INVERSE_TAME equation (15).

There remains a distinction between this estimate and a tame theorem in the nonlinear physical field grading. One must bound every assembled coefficient and its parameter variations by the original g,b,c,A,Sigma,Q variables, including the eliminated alpha and its time derivative. [INVERSE_REDUCTION](FOUNDATION_INVERSE_REDUCTION_2026-09-08.md) proves their exact formulas and smooth dependence; it does not by itself prove a quantitative high–low bound in that grading. A local coefficient depending on at most two body jets has the elementary fixed-offset bound C^(m+4)<=C_m(low)(1+||U||H^(m+9)) on a four-dimensional spatial cylinder, with time jets counted in the corresponding total grading. Ordinary elliptic alpha compositions need the estimates of section 6 in that bookkeeping; the actual Wilson composition is supplied by section 5. No unverified smaller offset is claimed.

Finally the spatial estimate must be combined with the moving time-form estimate in the same total-order scale, including mixed parameter/time derivatives, the nonlinear second derivative and a controlled common-time threshold. Those are not consequences of the stationary reference result alone. No nonlinear convergence or full quantum construction follows merely from (11).

## 8. Bounded verification

Independent mathematical review checked the interpolation exponents, the genuine H2 conormal traces, the finite normal recovery matrix, and the off-shell Wilson transport term. The fixed principal smallness does not depend on derivative order.

An additional exact Fraction control tested (W2)–(W3) in four real dimensions. Let H_J=diag(1,1,-1,-1), let H_F=R H_J R-transpose with R=R12 R13 and each indicated plane rotation having cosine 3/5 and sine 4/5. At A_r=0 take h=E13-E31 on the first half interval and k=E12-E21 on the second. The ordered product W=exp(-y k/2)exp(-x h/2) gives mixed Hessian 24/125. Formula (W3), and its reversed symmetric pairing, give the same 24/125. Dropping its Volterra commutator gives zero. This finite algebra control detects the omitted ordered term; it does not certify the Sobolev estimates.
