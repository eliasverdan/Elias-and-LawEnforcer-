# The actual large-W lepton response limit

7 September 2026. New unnumbered derivation; the Card, frozen engines and canonical records are inputs, not edited outputs. Companion files are `LARGE_W_ACTUAL_LIMIT_2026-09-07.py`, its JSON result, and the registration note. Matrix norms below are spectral norms. Numerical comparisons validate the implementation of the formulas; they do not prove suprema.

The result is an explicit limiting matching problem and a quantified response limit. The previously proposed neutral estimate with exponents alpha=1, a=1 is false on an expanding logarithmic momentum window for the actual Card. An estimate with alpha=1, a=2 holds. Combined with the companion continuous determinant proof, this yields an actual, uniform-in-angle limit of the declared **lepton** integrated functional, with a conservative O(s log^5(1/s)) rate. Other physical sectors and angular derivatives are not covered by that statement.

## 1. The declared family and its small parameter

Use q=L p_E, W=pi L/(2 ell_w), W0=2 pi and s=W0/W. The pinned Card uses L=1 and ell0=1/4. In the declared no-fit family:

- the short length is s ell0, and each short bulk mass is mu/s, with c=ell0 mu fixed;
- short far and high junction kinetic matrices are s times their base values;
- charged high/long bridges are sqrt(s) times their base values;
- neutral high/high and long/long Majorana blocks stay fixed, while the high/long Majorana and kinetic blocks scale as sqrt(s).

The short transfer therefore depends exactly on t=sq. None of the arguments below identifies ell_F with L, determines a physical mass scale, or identifies a Wilson angle with a commuting scalar endomorphism.

The theorem concerns this exact mathematical trajectory of the base loaded matrices. The script's `family_local` constructs its kinetic congruence and fixed high Majorana block directly. Repeatedly serialized, rounded finite-W Cards are compared only as implementation diagnostics. All safe Card inequalities are checked on the actual loaded entries with exact rational arithmetic; the distinction between nominal decimal entries and their binary representations matters only when asserting an exact coefficient identity, and is made explicit in section 6.

## 2. Exact short response and its actual derivative at zero

For either short species let mu be its real diagonal base mass and define diagonal matrices

\[
 \kappa(t)=(\mu^2+t^2I)^{1/2},\qquad
 F(t)=\frac{\sinh(\ell_0\kappa(t))}{\kappa(t)},
\]
\[
 A(t)=\cosh(\ell_0\kappa(t))+\mu F(t),\quad
 D(t)=\cosh(\ell_0\kappa(t))-\mu F(t),\quad B(t)=tF(t).
\]

The removable value of F is ell0. These are the blocks of

\[
 T(t)=\exp\left[\ell_0
 \begin{pmatrix}\mu&tI\\tI&-\mu\end{pmatrix}\right]
 =\begin{pmatrix}A&B\\B&D\end{pmatrix},\qquad AD-B^2=I.
\]

In the v2 all-left frame, with the positive Hermitian base far kinetic matrices Z_L and Z_R, the two short responses are exactly

\[
 W_L(t)=t[D+t^2Z_LF]^{-1}(Z_LA+F),\qquad
 W_R(t)=t[A+t^2Z_RF]^{-1}(Z_RD+F).                 \tag{1}
\]

The charged L/R right response has the opposite sign, consistently with its right Wentzell term. Define a_L(t)=W_L(t)/t and a_R(t)=W_R(t)/t by their removable analytic values at t=0. Writing c=ell0 mu, those values are

\[
 a_L(0)=e^c Z_L e^c+ell_0\operatorname{diag}
       \left(\frac{e^{2c_j}-1}{2c_j}\right),
\]
\[
 a_R(0)=e^{-c} Z_R e^{-c}+ell_0\operatorname{diag}
       \left(\frac{1-e^{-2c_j}}{2c_j}\right).       \tag{2}
\]

These positive matrices, including the noncommuting far kinetic contribution, are the actual limiting data. They are not a response evaluated at a large finite W.

There is also a useful identity valid for every t>0:

\[
 W_L(t)=BD^{-1}+tD^{-1}
          [Z_L^{-1}+tBD^{-1}]^{-1}D^{-1}>0.       \tag{3}
\]

To prove it, multiply the right side by D+t Z_L B and use A-BD^{-1}B=D^{-1}. The right-species identity swaps A and D. All terms on the right are Hermitian positive. In particular positivity does not require Z to commute with mu.

## 3. A rational uniform Taylor bound

For the pinned Card, |c_j|<=7/20, ell0=1/4, ||Z_L||,||Z_R||<=1/8. On 0<=t<=1/10 the exponent generator has norm at most 3/2 before multiplication by ell0, so exp(ell0 ||generator||)<=exp(3/8)<=8/5. The standard integral formula for derivatives of a matrix exponential gives

\[
 \|T^{(k)}(t)\|\le\ell_0^k e^{3/8}.
\]

The diagonal blocks A,D are even and B is odd. Taylor's formula consequently gives

\[
 \|A(t)-A(0)\|,\|D(t)-D(0)\|\le t^2/20,
 \qquad \|F(t)-F(0)\|\le t^2/240.                \tag{4}
\]

Also ||A(0)||,||D(0)|| and their inverse norms are at most 2, and ||F(0)||<=1/2. For either species write a(t)=P(t)^(-1) Q(t), using the denominator and numerator in (1). Equations (4) imply

\[
 \|P(t)-P(0)\|\le(3/25)t^2,\quad
 \|Q(t)-Q(0)\|\le(11/1000)t^2,\quad
 \|a(0)\|\le3/2.
\]

The Neumann parameter is at most 2(3/25)/100=3/1250, hence ||P(t)^(-1)||<=3. Using

\[
 a(t)-a(0)=P(t)^{-1}
   \{Q(t)-Q(0)-[P(t)-P(0)]a(0)\}
\]

proves the explicit bound

\[
 \boxed{\|a_L(t)-a_L(0)\|,\|a_R(t)-a_R(0)\|
                 \le(3/5)t^2\quad(0\le t\le1/10).}       \tag{5}
\]

The constants are deliberately simple upper bounds, not fitted coefficients. The code proves the required input row bounds by `Fraction.from_float` arithmetic on the actual loaded matrix entries, with slack relative to every majorant used here. It also checks Hermiticity and strict positivity where required. Sampling (5) only checks for an implementation/sign error; it does not establish the inequality.

## 4. Charged matching matrix: a literal s=0 construction

Put

\[
 Z_h=\operatorname{diag}(Z_{h\ell},-Z_{he}),\quad
 Z_l=\operatorname{diag}(-Z_{l\ell},Z_{le}),\quad
 \Lambda=\operatorname{diag}(\Lambda_\ell,\Lambda_e).
\]

Let N_h(t),D_h(t) denote the charged L/R short cap matrices and N_l(q,theta),D_l(q,theta) the unchanged long cap matrices. In the displayed order (x_h,x_l,y_h,y_l), the frozen full matching matrix is

\[
 M_s=\begin{pmatrix}
 N_h(t)&0&D_h(t)&0\\
 0&N_l&0&D_l\\
 sqZ_h&\sqrt{s}\Lambda&I&0\\
 \sqrt{s}\Lambda^\dagger&qZ_l&0&I
 \end{pmatrix}.
\]

Multiply the high bulk and high junction rows by s^(-1/2), the x_h columns by s^(-1/2), and the y_h columns by s^(1/2). This gives exactly

\[
 \widetilde M_s=\begin{pmatrix}
 N_h(t)/s&0&D_h(t)&0\\
 0&N_l&0&D_l\\
 qZ_h&\Lambda&I&0\\
 \Lambda^\dagger&qZ_l&0&I
 \end{pmatrix},\qquad \det\widetilde M_s=s^{-6}\det M_s.   \tag{6}
\]

The numerator N_h(t)/s is q times the analytic Q blocks in (1), with the charged right sign. Set s=0 by replacing these Q blocks by Q(0) and D_h(t) by D_h(0). This defines the actual 24-by-24 matrix \widetilde M_0 for every finite q and theta, including cap-chart zeros. The transformation is theta-blind, so the relative determinant magnitude is unchanged for every s>0. It is a change of support coordinates, not a proof of physical kinetic normalization.

Where cap elimination is allowed, put

\[
 H(t)=\operatorname{diag}
   (Z_{h\ell}+a_L(t),-Z_{he}-a_R(t)),\quad
 L_c(q,\theta)=qZ_l-D_l^{-1}N_l.
\]

The long Schur matrix is

\[
 S_c(s,q,\theta)=L_c(q,\theta)
             -q^{-1}\Lambda^\dagger H(sq)^{-1}\Lambda.    \tag{7}
\]

The inverse high term survives at s=0. Deleting the shrinking edge would incorrectly delete this finite 1/q self-energy.

The positive high junction matrices have lower bound 1/8, and the diagonal bulk term in (2) is bounded below by ell0 exp(-7/10)>=3/40. Thus sigma_min H(0)>=1/5. Equations (5) give ||H(t)^(-1)||<=6, ||H(0)^(-1)||<=5 and

\[
 \|H(t)^{-1}-H(0)^{-1}\|\le18t^2.
\]

Since ||Lambda||<=1/8, the long-edge-free charged response Sigma_c=qZ_l-q^(-1)Lambda^dagger H^(-1)Lambda satisfies

\[
 \boxed{\|\Sigma_c(s,q)-\Sigma_c(0,q)\|
              \le\frac9{32}s^2q\qquad(0<sq\le1/10).}     \tag{8}
\]

## 5. Neutral limit, including the fixed Majorana block

Use the frozen twelve particle slots (high nu_L, high N_H, long L_L, long N_L), three generations each, and their twelve Nambu partners. Split the Nambu space into U (six high nu_L slots), H (six high N_H slots) and L (twelve long slots). The engine's fixed particle-hole maps are retained. For local kinetic K and symmetric mass M write

\[
 J_{\rm loc}(K,M)=\begin{pmatrix}M&-K^T\\K&\overline M\end{pmatrix}.
\]

Removing only the long bulk response leaves a matrix with no U-H block. Its high blocks and cross blocks have the exact scaling

\[
 J_{UU}=sq\,A_U(sq),\qquad
 J_{HH}=\widehat M+sq\,A_H(sq),\qquad
 J_{UL}=\sqrt{s}B_U,\ J_{LU}=\sqrt{s}C_U,
\]
\[
 J_{HL}=\sqrt{s}B_H(q),\quad
 J_{LH}=\sqrt{s}C_H(q),\quad
 \widehat M=\operatorname{diag}(M_{HH},\overline M_{HH}),
 \quad M_{HH}=\operatorname{diag}(2/5,1/2,3/5).            \tag{9}
\]

Here A_U is the skew Nambu arrangement of Z_h,ell+a_L; A_H is the engine's particle-hole arrangement of Z_HH+a_R. These arrangements preserve the relevant spectral norms and singular values. B_U,C_U contain the charged-ell bridge; B_H,C_H are explicitly affine in q and contain the neutral kinetic and Majorana cross blocks. The companion functions `neutral_mass_cross` and `mass_matrix_h` give these blocks without a fit or a limiting W.

The exact long response is

\[
 \Sigma_N(s,q)=J_{LL}(q)
 -q^{-1}C_U A_U(sq)^{-1}B_U
 -s C_H(q)[\widehat M+sq A_H(sq)]^{-1}B_H(q).              \tag{10}
\]

Its actual limit is therefore

\[
 \boxed{\Sigma_N(0,q)=J_{LL}(q)
                -q^{-1}C_U A_U(0)^{-1}B_U.}              \tag{11}
\]

The U zero-mode contribution survives; the fixed high Majorana block causes the H contribution to vanish at order s.

For a definition valid at cap-chart zeros, rescale only the U particle and Nambu slots by s^(-1/2). If R_s is this diagonal 24-by-24 matrix, define \widetilde X_s=R_s X_s R_s, with det \widetilde X_s=s^(-6) det X_s. In the exact chart-free engine formula this is obtained by replacing the high-left N block by N_L(sq)/s=q Q_L(sq), keeping the high-right N_R(sq) unchanged, and replacing local K,M by their corresponding congruences. The cap maps commute with this rescaling.

The literal s=0 prescription is: N_L/s=q Q_L(0), N_R=0, both short D blocks take their values at zero; the H kinetic rows and columns vanish; H-L Majorana cross blocks vanish; M_HH and all long blocks stay fixed; the U-long bridge stays fixed. This constructs \widetilde X_0 algebraically and agrees with (11) whenever Schur elimination is valid. The code implements this branch directly.

On sq<=1/10, ||A_H(sq)||<=2: the relevant junction kinetic norm is at most 1/4, and (5) bounds the response by 3/2+(3/5)/100. Since ||Mhat^(-1)||<=5/2, the high H inverse has norm at most 5. Direct rational row bounds on the Card give

\[
 \|B_U\|,\|C_U\|\le1/8,\qquad
 \|B_H(q)\|,\|C_H(q)\|\le3/25+q/100.
\]

Using (8) for U and (10) for H proves

\[
 \boxed{\|\Sigma_N(s,q)-\Sigma_N(0,q)\|
 \le\frac9{32}s^2q+5s(3/25+q/100)^2
 \quad(0<sq\le1/10).}                                  \tag{12}
\]

In particular this is a uniform alpha=1, a=2 estimate on any logarithmic window 0<q<=c log(1/s), once s c log(1/s)<=1/10. It is stronger near fixed q than the old finite-W comparison establishes.

## 6. The old alpha=1, a=1 neutral hypothesis is false

For fixed q>0, equations (5) and (10) yield the explicit first coefficient

\[
 \lim_{s\downarrow0}\frac{\Sigma_N(s,q)-\Sigma_N(0,q)}s
       =P(q):=-C_H(q)\widehat M^{-1}B_H(q).               \tag{13}
\]

This is a quadratic matrix polynomial. Its q^2 coefficient P_2 is nonzero for the actual Card. For the intended exact decimal entries, the first neutral kinetic cross entry is z=3/500+i 3/1000, and its high Majorana entry is 2/5. The relevant diagonal Nambu entries of P_2 are z^2/(2/5) and its conjugate, up to the displayed frame signs. Hence in that exact decimal model

\[
                  \|P_2\|=\frac{|z|^2}{2/5}
                              =\frac9{80000}.           \tag{14}
\]

For the binary64-loaded model actually used by the executable, replace the right side of (14) by rho_loaded=(Re(z_loaded)^2+Im(z_loaded)^2)/m_loaded. The script records its exact rational numerator and denominator and proves 1/10000<rho_loaded<1/8000. It is approximately 0.0001125, but is not asserted to equal 9/80000 as a rational number. Thus both interpretations have the same nonzero quadratic obstruction. This conclusion is not obtained by fitting a numerical derivative. Moreover the resolvent identity, with the preceding inverse bounds, gives the quantitative remainder

\[
 \left\|\frac{\Sigma_N(s,q)-\Sigma_N(0,q)}s-P(q)\right\|
 \le\frac9{32}sq+25sq(3/25+q/100)^2.                     \tag{15}
\]

Choose q(s)=c log(1/s), c>0. Dividing (15) by q(s)^2 sends the right side to zero. Equations (13)-(14) therefore imply

\[
 \lim_{s\downarrow0}
 \frac{\|\Sigma_N(s,q(s))-\Sigma_N(0,q(s))\|}{s q(s)^2}
                       =\|P_2\|>0.                     \tag{16}
\]

Consequently no fixed constant C can bound this response error by C s(1+q) throughout those expanding windows. The old proposed H3 exponent pair (1,1) fails for the declared family. Changing a from 1 to 2 repairs this particular hypothesis; it does not by itself prove the integrated limit.

## 7. Determinant limit and a quantified gap-dependent statement

Define the actual relative limiting magnitudes by

\[
 R_{e,0}(q,\theta)=\log|\det\widetilde M_0(q,\theta)|
                  -\log|\det\widetilde M_0(q,0)|,
\]
\[
 R_{N,0}(q,\theta)=\log|\det\widetilde X_0(q,\theta)|
                  -\log|\det\widetilde X_0(q,0)|.        \tag{17}
\]

For each finite q and theta for which both relevant limiting determinants are nonzero, continuity of the explicit rescaled matrices proves R_e,s -> R_e,0 and R_N,s -> R_N,0. This uses actual matrices at s=0. No W proxy enters the proof.

On a cap chart, theta-blind high determinant factors cancel and (17) can instead be evaluated as

\[
 R_{e,s}=\Delta_\theta\log|\det D_l|
                 +\Delta_\theta\log|\det S_c(s)|,
\]
\[
 R_{N,s}=2\Delta_\theta\log|\det D_l|
                 +\Delta_\theta\log|\det S_N(s)|,        \tag{18}
\]

where S_N is Sigma_N plus the fixed long bulk response in the same Nambu frame. If a limiting d-by-d Schur matrix S_0 has ||S_0^(-1)||<=G and ||S_s-S_0||<=delta with epsilon=G delta<1, singular values of I+S_0^(-1)(S_s-S_0) give

\[
 |\log|\det S_s|-\log|\det S_0||
                  \le d[-\log(1-\epsilon)].              \tag{19}
\]

Apply (19) separately at theta and at the reference angle, using d=6 or 12 and delta from (8) or (12). A compact set avoiding limiting determinant zeros and chart singularities has such a uniform inverse bound by continuity. The explicit matrices in (17) remove artificial cap-chart singularities, but not genuine determinant zeros. No global spectral gap has been assumed silently.

## 8. Noncommuting limits, zero modes and the integrated question

For positive far kinetic Z, (1) gives W_L(t),W_R(t)->I as t->infinity, while W_L(0)=W_R(0)=0. Thus

\[
 \lim_{q\to\infty}\lim_{s\downarrow0}W(sq)=0,
 \qquad
 \lim_{s\downarrow0}\lim_{q\to\infty}W(sq)=I.            \tag{20}
\]

The limits of W(sq)/(sq) are likewise a(0) versus zero. The fixed-q Taylor argument cannot control the whole ultraviolet half-line. The scaling region q of order 1/s is a separate region, even though long-edge exponential damping can make its integrated contribution small once a uniform determinant bound is proved.

The origin also requires treatment. At q=theta=0, the charged long cap has D_l=0 and invertible N_l; the high numerator vanishes and D_h is invertible. Equation (6) then imposes y_h=0, x_l=0 and y_l=-Lambda^dagger x_h, leaving six free x_h variables. The charged determinant therefore has a six-dimensional kernel there, for finite s and for the explicit limit. The script also reports neutral nullity six at this point as a numerical structural diagnostic, not as a global priming theorem. Pointwise logarithms at the origin cannot be defined by substituting q=0 into an unprimed ratio.

To pass from (17) to the physical relative functional

\[
 U_s(\theta)=\frac1{8\pi^2}\int_0^\infty q^3
                         [-2R_{e,s}-R_{N,s}]\,dq,
\]

one needs uniform integrability at determinant zeros and the origin, plus a uniform ultraviolet tail. A compact, nonzero-determinant band is covered by (19). Isolated zeros can be treated by uniform analytic determinant bounds and a coherent integrated-log argument; counting sampled small singular values is insufficient.

The independent determinant proof supplies a fixed-Card UV estimate. Identity (3) improves the charged part to a family-uniform estimate: sigma_min H(t)>=1/8 for all t>0, so the charged high self-energy has norm <=1/(8q). Combined with the fixed long-response bound ||W_l||<=5/4, the long charged inverse obeys ||S_c^(-1)||<=16/q for q>=24. Its theta dependence is only the long return term. The companion determinant audit derives |R_e,s|<=1120 exp(-2q), uniformly in s in (0,1], q>=24 and real theta. This resolves the charged UV interchange obstruction, including the noncommuting short limit.

The companion continuous determinant proof subsequently closes the neutral and infrared estimates by a stronger real-q accretivity argument, summarized in the next section. This is an additional proof input, not a consequence of the response estimate alone. In particular no fixed-Card IR theorem is silently assumed uniform in s.

## 9. Closing the declared lepton integrated limit

The companion [continuous determinant proof](CONTINUOUS_DETERMINANT_PROOF_2026-09-07.md), sections 1–6, supplies family-uniform determinant bounds. The key frame identity can also be checked directly here. With

\[
 T=\begin{pmatrix}0&I\\-I&0\end{pmatrix},\qquad
 S_2=\begin{pmatrix}Q&-P\\-P&Q\end{pmatrix},
\]

the neutral reduced junction matrix used in this note satisfies

\[
 TJ=\begin{pmatrix}qK&\overline M\\-M&qK^T\end{pmatrix}
          +S_2\operatorname{diag}(W,W^T)S_2.             \tag{21}
\]

The Card mass is symmetric, so its contribution in (21) is skew-Hermitian. The all-left high response is positive by (3); the long response has positive Hermitian part by the common-left response and partial Legendre construction. Congruence by the inverse square root of the high kinetic scaling turns K_s into K_0, whose lower bound is 1/8. Hence the resulting full matrix has Hermitian part at least q I/8, for every q>0, theta and s>0. A divergent congruenced Majorana block cannot damage this bound because it remains skew-Hermitian.

The long Schur complement preserves that lower bound: insert the vector (-F_hh^(-1)F_hl x,x) into Re(v^dagger Fv). Since all high determinant factors are theta-blind, its inverse norm gives precisely

\[
 \|S_N(s,q,\theta)^{-1}\|\le8/q.                       \tag{22}
\]

The charged version multiplies rows by their kinetic chirality signature. The bridge then becomes skew-Hermitian and the signed bulk response has positive Hermitian part; it gives ||S_c^(-1)||<=8/q as well. These bounds persist at s=0 by (8) and (12). The positive common-left cap representation also proves D_l invertible for every q>0. Thus the limiting matching determinants have no positive-real-q zeros; the only endpoint issue needed for this integral is q=0.

For clarity the concrete bounds used below are

\[
 \begin{array}{ll}
 |R_{e,s}|\le138+54\log(1/q),&
 |R_{N,s}|\le276+108\log(1/q),\quad 0<q\le1,\\
 |R_{e,s}|\le1120e^{-2q},&
 |R_{N,s}|\le2240e^{-2q},\quad q\ge24.
 \end{array}                                            \tag{23}
\]

They hold uniformly for s in (0,1] and all real theta. Their limits also hold at s=0. The infrared proof uses polynomial bounds on the fixed long cap and response, rather than sampled roots: the positive common-left V has qI/4<=V<=4I/q, which gives ||W_l||<=40/q^2. A direct cap factorization gives ||D_l||<=2e^2 and ||D_l^(-1)||<=504/q^3. Together with (22), these yield (23). The ultraviolet proof uses the theta-blind leading transfer determinant and the exponentially small return term. The full algebra and loaded-Card rational checks belong to the companion proof; neither estimate comes from numerical integration.

Here is an explicit convergence bound, not just an appeal to dominated convergence. Choose 0<epsilon<=1, Q>=24 and sQ<=1/10. Define

\[
 e_c=\frac94s^2,\qquad
 e_N(q)=\frac94s^2+40s\frac{(3/25+q/100)^2}{q}.          \tag{24}
\]

Suppose max(e_c,e_N(epsilon),e_N(Q))<=1/2. This controls e_N throughout the interval because a/q+b+cq is convex. Combining (19), (22) and -log(1-x)<=2x on x<=1/2 gives

\[
 |[-2R_{e,s}-R_{N,s}]-[-2R_{e,0}-R_{N,0}]|
 \le216s^2+1920s\frac{(3/25+q/100)^2}{q}
 \quad(\epsilon\le q\le Q).                            \tag{25}
\]

Integrating (25), and using (23) twice on the two tails, proves

\[
 \begin{split}
 \sup_\theta|U_s(\theta)-U_0(\theta)|\le{}&
 \frac{\epsilon^4[303+108\log(1/\epsilon)]}{8\pi^2}\\
 &+\frac1{\pi^2}\left\{\frac{27}4s^2Q^4
       +s\left[\frac{144}{125}Q^3+\frac{18}{125}Q^4
                          +\frac3{625}Q^5\right]\right\}\\
 &+\frac{1120}{\pi^2}e^{-2Q}
                  \left[\frac{Q^3}2+\frac{3Q^2}4
                                  +\frac{3Q}4+\frac38\right].
 \end{split}                                            \tag{26}
\]

The omitted lower-end terms of the middle integral are positive, so dropping them only weakens the upper bound. Taking epsilon=sqrt(s) and Q=max(24,log(1/s)) satisfies the hypotheses for all sufficiently small s and yields

\[
 \boxed{\sup_\theta|U_s(\theta)-U_0(\theta)|
                       =O(s\log^5(1/s))\longrightarrow0.} \tag{27}
\]

Here U_0 is the integral of the explicit determinant matrices (17), with the same current lepton weights. Equation (23) makes this an ordinary convergent improper integral; no arbitrary value of the unprimed determinant at q=0 is needed. The script evaluates (26) at several s as a check of the displayed inequality's arithmetic, not as quadrature of U_s.

This closes the actual large-W limit of the specified lepton relative magnitude functional. It does not prove convergence of theta derivatives, determinant phases, quark/gauge contributions, a complete physical potential, a selected vacuum, or a scalar pole mass. In particular uniform convergence of functions is not enough to interchange two angular derivatives or to prove a stable unique minimum. Those are separate tasks.

## 10. Reproducibility and scope

The companion implementation evaluates literal s=0 branches, reconstructs the frozen matrices at positive s by the stated row/column transformations, checks the neutral first coefficient independently, and records finite-s approaches to the limiting determinant. The reconstruction errors on the validation set are below 4e-16 in relative matrix norm; the short-response identity error is below 2e-16. These are implementation checks, not an interval certificate. The JSON stores input hashes and all finite comparisons.

Established here: exact short-family reduction, actual response coefficients, algebraic matching limits, the explicit response bounds (8) and (12), the nonzero first neutral coefficient, failure of H3 with a=1, noncommuting short limits, determinant convergence, and—with the explicitly cited uniform determinant bounds—the lepton functional limit (26)-(27). Not established here: the parent's positive elliptic realization, coherent global priming/phase, an integrated limit for all physical sectors or angular derivatives, physical gauge/residue matching, or any new physical prediction.
