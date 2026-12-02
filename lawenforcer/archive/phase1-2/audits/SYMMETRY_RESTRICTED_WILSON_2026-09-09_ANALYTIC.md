# Exact charged angular factor on the family-universal slice

9 September 2026. Independent analytic reduction for the next registered local-action test. This note uses the physical transfer and natural domain in `PHOTON_FERMION_MATCHING_2026-09-08_CHECKS.py`, retaining the whole graph determinant and its cap factors. The historical Euclidean rows are not substituted for that physical operator. No parameter vacuum search is performed here.

**Result.** With scalar family coefficients, positive boundary kinetic lengths, real scalar bulk masses and diagonal scalar bridges, each family contributes a strictly positive affine polynomial in \(x=\sin^2(\theta/2)\) at every Euclidean momentum \(p>0\). Its slope can have either sign, despite positivity of all kinetic metrics. Positivity and family universality alone therefore do not imply a monotonic Wilson force. The corresponding Dirac potential is convex as a function of \(x\), wherever the differentiated momentum integrals exist. Neither this convexity nor the scalar coefficient restrictions imply an interior minimum of the full matter-plus-gauge potential.

## 1. Physical short-edge elimination

For any scalar bulk mass \(m\in\mathbb R\) and edge length \(L>0\), write

\[
 k=\sqrt{p^2+m^2},\qquad s=\sinh(kL)/k,\qquad
 a=\cosh(kL)+ms,\quad d=\cosh(kL)-ms,\quad t=ps.
\]

The physical transfer at spectral parameter \(ip\) is

\[
 T=\begin{pmatrix}a&it\\-it&d\end{pmatrix},\qquad ad-t^2=1.
\]

All of \(a,d,s,t\) are positive for \(p>0\). The left and right polarizations of the two short fields give scalar caps \(D_{h,j}=-d_{h,j}\) and numerators \(N_{h,j}=-i n_{h,j}\), with

\[
\begin{array}{ll}
 d_{h,1}=d_s+p^2 k_{s,1}s_s,& n_{h,1}=p(s_s+k_{s,1}a_s),\\
 d_{h,2}=a'_s+p^2 k_{s,2}s'_s,& n_{h,2}=p(s'_s+k_{s,2}d'_s).
\end{array}
\]

Primes permit different real bulk masses on the two short species. Their far kinetic lengths are \(k_{s,j}>0\). If \(k_{h,j}>0\) are the high-side junction kinetic lengths, define

\[
 \alpha_j=p k_{h,j}+n_{h,j}/d_{h,j}>0.
\]

Eliminating the high junction traces from the exact physical matching equations gives the long-edge natural row

\[
 y_l=i\operatorname{diag}(\beta_1,\beta_2)x_l,\qquad
 \beta_j=p k_{l,j}+|\lambda_j|^2/\alpha_j>0. \tag{1}
\]

Here \(k_{l,j}\) are long-side junction kinetic lengths. The bridge signs or single-family phases disappear into their squared magnitudes. This is a Schur reduction at \(p>0\), where the displayed eliminated factors are strictly invertible; their determinants remain in the full answer.

## 2. Exact affine polynomial and its sign

Use \(a,d,t\) for the long edge, \(k_1,k_2>0\) for its two far kinetic lengths, and define

\[
 D_1=d+p k_1t,\quad D_2=a+p k_2t,\quad
 n_1=t+p k_1a,\quad n_2=t+p k_2d.
\]

Put \(c=\cos(\theta/2)\) and \(s_\theta=\sin(\theta/2)\). Direct polarization of the physical transfer gives

\[
 N_l=\begin{pmatrix}D_1c&-in_1s_\theta\\in_2s_\theta&-D_2c\end{pmatrix},
 \qquad
 D_l=\begin{pmatrix}-in_1c&-D_1s_\theta\\D_2s_\theta&in_2c\end{pmatrix}.
\]

Thus

\[
 \det[N_l+iD_l\operatorname{diag}(\beta_1,\beta_2)]
 =-A c^2-Bs_\theta^2,
\]

where

\[
 A=(D_1+n_1\beta_1)(D_2+n_2\beta_2)>0,\qquad
 B=(n_1+D_1\beta_2)(n_2+D_2\beta_1)>0. \tag{2}
\]

In the matching order of the physical engine, the complete single-family determinant is exactly

\[
 \det\mathcal M(p,\theta)
 =d_{h,1}d_{h,2}\alpha_1\alpha_2\,[A(1-x)+Bx],
 \qquad x=\sin^2(\theta/2). \tag{3}
\]

In particular, this is not a cap-stripped determinant. For three identical families the full determinant is the cube of (3). All its factors are positive for \(p>0\).

The elementary identities

\[
 D_1D_2-n_1n_2=(ad-t^2)(1-p^2 k_1k_2)=1-p^2 k_1k_2
\]

and cancellation of the mixed terms in (2) give the factorized slope

\[
 \boxed{B-A=-(1-p^2 k_1k_2)(1-\beta_1\beta_2).} \tag{4}
\]

Both signs are compatible with strictly positive kinetic data. A real bridge changes the second factor in (4) without introducing a negative kinetic metric. Equation (4) is a pointwise determinant statement; a sign change at one momentum is not by itself a sign change of the integrated vacuum force.

For one four-dimensional Dirac copy in the existing \(b=L_0=1\) normalization,

\[
 V_f(x)-V_f(x_r)
 =-\frac1{4\pi^2}\int_0^\infty dp\,p^3
 \log\frac{A+(B-A)x}{A+(B-A)x_r}. \tag{5}
\]

On any open interval on which differentiation under the integral is justified,

\[
 V_f''(x)=\frac1{4\pi^2}\int_0^\infty dp\,p^3
 \frac{(B-A)^2}{[A+(B-A)x]^2}\ge0. \tag{6}
\]

Endpoint limits can have infrared logarithms; (6) is not a finite endpoint fourth-\(\theta\)-derivative claim. When the first endpoint derivatives are finite, a strictly convex charged-only potential has a unique interior minimum precisely if \(V_f'(0)<0<V_f'(1)\). The gauge contribution must still be included in the actual vacuum test. Convexity in \(x\) is not convexity in \(\theta\), nor a pole-mass or quantum-stability theorem.

## 3. Stable formula for the explicitly chosen common-coefficient benchmark

The root calculation proposes further illustrative slices, beyond family symmetry: all physical kinetic lengths are the same \(\kappa>0\), all bulk masses vanish, the short length is \(1/4\), the long length is \(1\), and the two scalar bridges are the same real \(\lambda\ge0\). In the \(L_0=1\) units used here, the planned examples are \(\kappa=0.1,1\). These equalities between inequivalent supports and representations are additional benchmark choices, not consequences of common family \(U(3)\).

For this slice,

\[
 t_s=\tanh(p/4),\quad
 \alpha=p\kappa+\frac{p\kappa+t_s}{1+p\kappa t_s},\quad
 \beta=p\kappa+\frac{\lambda^2}{\alpha},\quad
 r=\frac{p\kappa+\tanh p}{1+p\kappa\tanh p}.
\]

The ratio of the two positive angular coefficients is

\[
 \rho=B/A=\left(\frac{r+\beta}{1+r\beta}\right)^2.
\]

To avoid subtracting large transfer logarithms or numerically indistinguishable hyperbolic functions, use

\[
 u=\frac{p\kappa-1}{p\kappa+1}e^{-2p},\qquad
 v=u\frac{1-\beta}{1+\beta},\qquad
 \rho=\left(\frac{1+v}{1-v}\right)^2,\quad
 \delta=\rho-1=\frac{4v}{(1-v)^2}. \tag{7}
\]

For every \(p>0\), \(|u|<1\), \(|(1-\beta)/(1+\beta)|<1\), and therefore \(|v|<1\). The complete relative single-family logarithm can be evaluated using

\[
 F(p,x)=(1-x)(1-v)^2+x(1+v)^2
       =1+v^2-2v\cos\theta,
\]

\[
 \log\frac{\det\mathcal M(p,\theta)}{\det\mathcal M(p,\theta_r)}
 =\log F(p,x)-\log F(p,x_r). \tag{8}
\]

Use the positive weighted-squares expression for \(F\), especially near an endpoint. At \(x=0\), its logarithm is \(2\log(1-v)\); at \(x=1\), it is \(2\log(1+v)\), naturally implemented with `log1p`. The alternative `log1p(delta*x)` is convenient relative to \(x_r=0\), but can lose precision at \(\lambda=0,x=1,p\to0\). Formula (8) preserves the complete theta-dependent cap contribution.

The exact point \(p=1/\kappa\) has \(u=v=0\): the determinant is angle independent there for every bridge value. At \(p>1/\kappa\), \(\beta\ge p\kappa>1\), so \(v<0\), \(B-A<0\), and the Dirac contribution at each such momentum increases with \(x\). For \(0<p<1/\kappa\), the sign reverses exactly when

\[
 \lambda^2>(1-p\kappa)\alpha(p). \tag{9}
\]

At \(\lambda=0\), one has exactly

\[
 v=-\left(\frac{p\kappa-1}{p\kappa+1}\right)^2e^{-2p}\le0.
\]

Thus the charged potential of this benchmark increases with \(x\) when all bridges vanish. This statement does not require a parameter scan.

There is no constant \(\lambda\) that makes \(\beta(p)=1\) for every momentum. The algebraic transformation \(\beta\mapsto1/\beta\) sends \(v\mapsto-v\) and exchanges \(x\leftrightarrow1-x\), but the chosen one-parameter family is not closed under that pointwise transformation: its common positive kinetic term enforces \(\beta\ge p\kappa\). Consequently no reflection-symmetric vacuum or special \(\theta=\pi/2\) follows from a constant critical bridge by this identity alone.

## 4. Uniform energy tails for these common-coefficient slices

For all \(p>0\), \(\kappa>0\), \(\lambda\ge0\) and angles, (7) gives the uniform estimate

\[
 |v|\le e^{-2p},\qquad
 \left|\log\frac{F(p,x)}{F(p,x_r)}\right|
 \le4\operatorname{atanh}(e^{-2p})=2\log\coth p. \tag{10}
\]

This follows by bounding both positive weighted squares in \(F\) between \((1-|v|)^2\) and \((1+|v|)^2\). It is independent of the common kinetic length and bridge. It covers endpoint angles and the zero-bridge limit for every \(p>0\), even when the zero-momentum spectrum has a kernel.

For an infrared cutoff \(0<\epsilon\le1\), the elementary bound \(\coth p\le2/p\) gives, **per Dirac copy**,

\[
 \left|\Delta V_f\big|_{0<p<\epsilon}\right|
 \le\frac{\epsilon^4}{8\pi^2}
       \left[\log\frac2\epsilon+\frac14\right]. \tag{11}
\]

For an ultraviolet cutoff \(Q>0\), use \(\operatorname{atanh}z\le z/(1-z^2)\) to obtain

\[
 \left|\Delta V_f\big|_{p>Q}\right|
 \le\frac{e^{-2Q}}{\pi^2(1-e^{-4Q})}
 \left[\frac{Q^3}{2}+\frac{3Q^2}{4}+\frac{3Q}{4}+\frac38\right]. \tag{12}
\]

Multiply (11) and (12) by the number of Dirac copies, namely 24 if the separately checked neutral Dirac-pair equivalence and selected common bridges are imposed. These are absolute energy-tail bounds in \(L_0^{-4}\) units. They do not certify the finite numerical quadrature, the gauge-sector tails, or the differentiated endpoint curvatures.

## 5. Scope and verification

The polynomial determinant identity, factorization of (B-A), and cap-response product identity were checked independently as exact SymPy expressions; all simplify to zero against the displayed formulas. This is an algebraic transcription check, not a numerical parameter scan or a certificate for the momentum integration. The neutral Dirac-pair equivalence and the total multiplicity are separate domain/counting assertions to be checked by the neutral audit. This note supplies the charged physical matching reduction and does not infer those neutral assertions merely from a coincident matrix size.

No claim is made that family universality yields viable observed flavour. If it is unbroken, the identical-family quadratic spectra are degenerate. Its use here tests how much the remaining singlet local coefficients control the Wilson vacuum after the matrix-valued freedom has been removed.
