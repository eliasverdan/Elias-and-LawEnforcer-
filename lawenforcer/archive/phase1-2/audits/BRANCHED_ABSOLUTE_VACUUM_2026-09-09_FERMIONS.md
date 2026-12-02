# Absolute fermion Casimir energy and branch-length variations

9 September 2026. Analytic supplement for the exact [branched far-cap module](BRANCHED_FAR_CAP_2026-09-09_FERMIONS.md). All branch caps are retained. The high-momentum bulk and vertex asymptotics are subtracted explicitly to define a finite nonlocal energy in a stated renormalization prescription. This is not an assertion that finite bulk and vertex vacuum coefficients have been fixed. No numerical length or vacuum scan is performed.

**Result.** For \(N\ge2\), the finite fermion contribution has an attractive short-branch term
\[
 V_{F,\rm nl}
 \sim\frac9{2\pi^2\delta^4}
 \left[\operatorname{Li}_5(\alpha)
           -\frac{15}{16}(N-1)\zeta(5)\right],
 \qquad \alpha=\frac{N-1}{N+1}.                       \tag{1}
\]
Its coefficient is strictly negative. It is angle independent and would be lost by keeping only a Wilson-relative determinant. The linked minimal gauge contribution weakens but does not cancel it: the combined coefficient is \(117/(32\pi^2)\) times the same bracket.

There is also a shape instability when branch lengths are independent physical variables. Every equal-length configuration with \(N\ge3\) has a strictly negative antisymmetric length Hessian, at every Wilson angle. For N=2 the corresponding statement holds at both enhanced endpoints. Finite local terms linear in edge lengths and constant at vertices do not change these shape Hessians.

## 1. Complete characteristic and its dimensional asymptotic

Use a massless transparent core of fixed length T, N equal source-preserving branches of length \(\delta>0\), and three common families. Set
\[
 S=\sinh(pT),\ C=\cosh(pT),\
 C_\delta=\cosh(p\delta),\ S_\delta=\sinh(p\delta),\
 x=\sin^2(\theta/2).
\]
The exact complete internal-pair characteristic is
\[
 {\cal D}=
 C_\delta^{2N-2}
 \left[(S C_\delta+N C S_\delta)^2
                  +(C_\delta^2-N^2S_\delta^2)x\right]. \tag{2}
\]
Its high-p asymptotic at fixed positive lengths is
\[
 {\cal D}(p)
 =\frac{(N+1)^2}{2^{2N+2}}\,
       e^{\,2p(T+N\delta)}[1+o(1)].                  \tag{3}
\]
The exponential is the full fermion Weyl length, including the additional branch towers. The N-dependent constant is a local vertex/normalization contribution in this fixed canonical trace convention.

Define
\[
 \widehat{\cal D}
 =\frac{2^{2N+2}}{(N+1)^2}
      e^{-2p(T+N\delta)}{\cal D},
 \qquad \widehat{\cal D}\longrightarrow1.             \tag{4}
\]
The finite nonlocal energy in this subtraction prescription is
\[
 V_{F,\rm nl}(T,\{\delta\},\theta)
 =-\frac{24}{4\pi^2}\int_0^\infty dp\,p^3
                           \log\widehat{\cal D}.      \tag{5}
\]
It is an energy per four-dimensional volume, of dimension length\(^{-4}\). The count 24 is the number of complete physical internal-pair determinants, including ordinary Dirac spin. It is not multiplied by N: all extra branch states are already present in (2).

In a cutoff language, the discarded \(2p(T+N\delta)\) gives a local bulk divergence proportional to length times \(\Lambda^5\); the constant in (3) gives a vertex normalization divergence proportional to \(\Lambda^4\). Any convention-dependent powers of p in an absolute spectral normalization must likewise be treated consistently and are independent of the varying lengths in this canonical convention. The finite nonlocal prescription (4) is not permission to omit a length-dependent cap.

## 2. What remains locally ambiguous after the subtraction

The renormalized total energy still has independent local terms. On the stated flat graph with constant local backgrounds, the vacuum terms at this order include
\[
 V_{\rm local}
 =\tau_c T+\sum_{j=1}^N\tau_j\delta_j
        +\Lambda_{\rm root}+\Lambda_{\rm short}
        +\sum_{j=1}^N\Lambda_{{\rm leaf},j}.           \tag{6}
\]
The bulk densities \(\tau\) have dimension mass\(^{5}\), and the point contributions have dimension mass\(^{4}\). Their finite parts require matching or renormalization conditions. They are not determined by an angular calculation or by declaring a common origin for kinetic coefficients.

Comparing different N additionally compares different vertex/leaf counterterms and field inventories. A Casimir number alone cannot select the branch count without that matching information.

Equation (6) lists the terms for the declared fixed flat-edge data. A microscopic metric, curvature, scalar profile or junction action may supply further length-dependent contributions and may change the boundary operator itself. Those must be derived and included explicitly. The present calculation does not assume that every possible microscopic local action is linear in the geometric moduli.

At fixed N and fixed coefficients in (6), those terms are finite or linear as a branch shrinks. They cannot cancel the nonlocal \(\delta^{-4}\) behavior below, and they have zero second variation in the length-shape directions considered in section 8.

## 3. Exact finite reflection decomposition

Put
\[
 q=e^{-2pT},\qquad r=e^{-2p\delta},\qquad
 \alpha=\frac{N-1}{N+1},\qquad
 {\cal R}(r)=\frac{r-\alpha}{1-\alpha r}.
\]
Equation (4) becomes exactly
\[
 \widehat{\cal D}
 =(1+r)^{2N-2}(1-\alpha r)^2
       [1-2q{\cal R}(r)\cos\theta+q^2{\cal R}(r)^2].
                                                               \tag{7}
\]
All factors are positive for \(p>0\). The reflection magnitude obeys
\(|{\cal R}|\le1\), so the last factor has exponential high-p decay in its logarithm after subtracting 1. The first two factors decrease exponentially on the branch scale. Near p=0 the aligned characteristic gives at most an integrable \(p^3\log p\) singularity.

The complete energy splits into a branch contribution and a core interaction:
\[
 \begin{split}
 V_{F,\rm nl}
 ={}&V_{F,\rm branch}(\delta)+V_{F,\rm int}(T,\delta,\theta),\\
 V_{F,\rm branch}
 ={}&\frac9{2\pi^2\delta^4}
 \left[\operatorname{Li}_5(\alpha)
                 -(N-1)\eta(5)\right],               \tag{8}\\
 V_{F,\rm int}
 ={}&-\frac6{\pi^2}\int_0^\infty dp\,p^3
       \log[1-2q{\cal R}(r)\cos\theta+q^2{\cal R}(r)^2],
 \end{split}
\]
where \(\eta(5)=(1-2^{-4})\zeta(5)=15\zeta(5)/16\).

The identity follows by integrating the absolutely convergent series at positive branch length:
\[
 \int_0^\infty dp\,p^3\log(1+\xi e^{-2p\delta})
       =-\frac3{8\delta^4}\operatorname{Li}_5(-\xi),
 \quad 0\le\xi\le1.
\]
The core interaction is bounded on the scale \(T^{-4}\), uniformly in \(\delta>0\), by the corresponding bounds with \({\cal R}=\pm1\). Thus it cannot cancel a branch-scale divergence.

For N=1, \(\alpha=0\), the branch term is zero and the complete result is the ordinary interval expression
\[
 V_{F,\rm nl}
 =\frac9{2\pi^2(T+\delta)^4}
                 \operatorname{Re}\operatorname{Li}_5(e^{i\theta}).
                                                               \tag{9}
\]
This is a complete-characteristic check, not an angular-only normalization.

## 4. Short-branch limit and the linked gauge coefficient

For every \(N\ge2\),
\[
 \operatorname{Li}_5(\alpha)
 \le\alpha\zeta(5)
 <\frac{15}{16}(N-1)\zeta(5),
\]
because \(\alpha/(N-1)=1/(N+1)<15/16\). Hence the bracket in (8) is strictly negative.

As \(\delta\downarrow0\) at fixed T,
\[
 {\cal R}(e^{-2p\delta})\longrightarrow1
\]
at every fixed p, and the core term has the finite limit
\[
 V_{F,\rm int}\longrightarrow
 \frac9{2\pi^2T^4}
       \operatorname{Re}\operatorname{Li}_5(e^{i\theta}).
\]
The complete fermion energy therefore diverges as (1), uniformly at leading order in the Wilson angle. This is a finite interaction between approaching root and leaf boundaries; it is not removed by subtracting the local Weyl length.

The leading linked gauge coefficient can be checked channel by channel without importing a different gauge domain. At momenta of order \(1/\delta\) with T fixed, the core looks semi-infinite at the root. One real G gauge channel of the N-branch star has normalized terminal factor
\[
 (1+r)^{N-1}(1-\alpha r).
\]
There are twelve such G channels. Their paired vector/normal/ghost energy carries \(3/(16\pi^2)\int dp\,p^3\log\det\), whereas the fermion expression has two copies of this bracket per internal-pair determinant and coefficient \(-6/\pi^2\). Thus
\[
 V_{G,\rm nl}
 \sim-\frac{27}{32\pi^2\delta^4}
       [\operatorname{Li}_5(\alpha)-(N-1)\eta(5)].
\]
The combined leading result is
\[
 \boxed{\quad
 V_{F+G,\rm nl}
 \sim\frac{117}{32\pi^2\delta^4}
       [\operatorname{Li}_5(\alpha)
                    -(N-1)\eta(5)]<0,\qquad N\ge2.
 \quad}                                             \tag{10}
\]
The index-dependent unpaired logarithm in the gauge complex is independent of these lengths at fixed topology and supplies no competing \(\delta^{-4}\) term.

Within this minimal fixed-graph Gaussian action, adding finite terms of the form (6) leaves the energy unbounded below towards shrinking branches. A global length minimum therefore does not follow from the nonlocal vacuum energy plus those local matching terms. This is a statement about the renormalized module as its mathematical length tends to zero; resolving lengths at the microscopic cutoff may require new physics and a changed action.

The leading common-length curvature is also negative:
\(d^2[-A_N/\delta^4]/d\delta^2=-20A_N/\delta^6\), with \(A_N>0\). A finite linear tension could balance the leading force only at a maximum in this short-length regime, not produce positive stiffness there. No exclusion of a more remote metastable stationary point is inferred solely from this asymptotic statement.

## 5. Long-branch limit and endpoint signs

For fixed N and T,
\[
 V_{F,\rm nl}(T,\delta,\theta)
 \longrightarrow
 \frac9{2\pi^2T^4}
       \operatorname{Re}\operatorname{Li}_5(-\alpha e^{i\theta})
       \qquad(\delta\to\infty).                      \tag{11}
\]
This is the core facing the limiting star reflection \(-\alpha\). It vanishes for N=1 but not generally for \(N>1\).

The leading correction can also be stated explicitly. Define \(\phi\in[0,\pi]\) by
\[
 \tan\frac\phi2=\frac1N\tan\frac\theta2,
\]
with the continuous endpoint values \(\phi=0,\pi\). Then
\[
 \begin{split}
 V_{F,\rm nl}
 ={}&\frac9{2\pi^2T^4}
       \operatorname{Re}\operatorname{Li}_5(-\alpha e^{i\theta})\\
 &+\frac9{2\pi^2\delta^4}
       [\operatorname{Re}\operatorname{Li}_5(e^{i\phi})
                    -(N-1)\eta(5)]
   +o(\delta^{-4}).                                  \tag{12}
 \end{split}
\]
To obtain this term, rescale p by \(1/\delta\) in the difference from (11). The residual quadratic in r has normalized coefficients
\(1-2r\cos\phi+r^2\); the remaining factor is
\((1+r)^{2N-2}\). Both the infrared logarithm and the exponential tail are integrable.

At \(\theta=\pi\), the correction coefficient is
\(-135N\zeta(5)/(32\pi^2)\). At \(\theta=0\), it is
\((279-135N)\zeta(5)/(32\pi^2)\), positive for N=2 and negative for \(N\ge3\). Thus the signs of large-length corrections cannot be read from the short-length term alone.

For fermions at the \(\pi\) endpoint, a further exact statement is available: \(V_{F,\rm nl}\) strictly increases with \(\delta\). The branch term in (8) increases for \(N\ge2\), and at \(\pi\) the core factor is
\([1+q{\cal R}(r)]^2\). Increasing \(\delta\) decreases \({\cal R}\), hence decreases that logarithm and increases its negative fermion energy. N=1 follows directly from (9). This does not include a separately chosen local tension or infer monotonicity of every other angular branch.

## 6. Unequal branches: complete normalization and individual collapse

Let the branch lengths be arbitrary positive \(\delta_j\), while their canonical local fields and root rule remain those of the branched module. Define
\[
 P=\prod_j\cosh(p\delta_j),\qquad
 Q=\sum_j\sinh(p\delta_j)\prod_{k\ne j}\cosh(p\delta_k).
\]
Then \(Q/P=z=\sum_j\tanh(p\delta_j)\), and the complete pair characteristic is
\[
 {\cal D}=(SP+CQ)^2+(P^2-Q^2)x.                       \tag{13}
\]
Its high-p normalization remains
\[
 \widehat{\cal D}
 =\frac{2^{2N+2}}{(N+1)^2}
        e^{-2p(T+\sum_j\delta_j)}{\cal D}.
\]
There is generally no diagonal orthogonal-branch tower when the lengths differ, but (13) retains all branch states and caps.

Put \(r_j=e^{-2p\delta_j}\) and
\[
 A=\prod_j(1+r_j),\qquad
 B=\sum_j(1-r_j)\prod_{k\ne j}(1+r_k),\qquad H=A+B.
\]
The normalized characteristic is
\[
 \widehat{\cal D}
 =\left(\frac{H}{N+1}\right)^2
   \left[1-2q\,\frac{A-B}{A+B}\cos\theta
                 +q^2\left(\frac{A-B}{A+B}\right)^2\right].
                                                               \tag{14}
\]
This is also a stable finite normalization for a future registered numerical calculation.

The terminal prefactor is strictly larger than one for \(N\ge2\). Indeed \(H=N+1\) when every \(r_j=0\), and
\[
 \frac{\partial H}{\partial r_j}
 =\sum_{k\ne j}(1-r_k)
                 \prod_{\ell\ne j,k}(1+r_\ell)>0
\]
for finite positive lengths. The corresponding fermion terminal energy is strictly negative.

If a single length \(\delta_j\) shrinks with all other lengths fixed, its leading prefactor is \(1+\alpha e^{-2p\delta_j}\). Therefore
\[
 V_{F,\rm nl}
 \sim\frac9{2\pi^2\delta_j^4}
               \operatorname{Li}_5(-\alpha)<0,
 \qquad N\ge2.                                      \tag{15}
\]
The same one-channel gauge check gives the combined coefficient
\(117\operatorname{Li}_5(-\alpha)/(32\pi^2\delta_j^4)<0\).
Thus fixing the total branch volume alone does not remove collapse: one branch can shrink while another carries the conserved length. This conclusion concerns the stated unchanged root rule at fixed N; the limiting zero-length topology itself is not substituted into the determinant.

## 7. Exact equal-branch shape Hessian

Now allow independent branch lengths and consider
\[
 \delta_j=\delta+\varepsilon\eta_j,\qquad
 \sum_j\eta_j=0.
\]
The \(\eta_j\) have dimensions of length if \(\varepsilon\) is dimensionless. These directions preserve the total branch length exactly. Write
\(t=\tanh(p\delta)\), \(z=Nt\), and
\[
 D=(1-x)(S+zC)^2+x(C+zS)^2.
\]
The logarithm of the complete fermion characteristic is
\[
 \log{\cal D}=2\sum_j\log\cosh(p\delta_j)+\log D(z).
\]
At equal lengths,
\[
 z'=0,\qquad
 z''=-2p^2t\,\operatorname{sech}^2(p\delta)\sum_j\eta_j^2.
\]
Consequently
\[
 \left.\frac{d^2}{d\varepsilon^2}\log{\cal D}\right|_0
 =2p^2\operatorname{sech}^2(p\delta)\,
                       f_F\sum_j\eta_j^2,            \tag{16}
\]
where
\[
 f_F=
 \frac{
  (1-x)(S+NtC)(S+(N-2)tC)
       +x(C+NtS)(C+(N-2)tS)}
 {(1-x)(S+NtC)^2+x(C+NtS)^2}.                        \tag{17}
\]
It is a positive weighted average of two ratios, each strictly larger than \((N-2)/N\). Thus \(f_F>(N-2)/N\) for \(N\ge2\).

The Weyl subtraction in (4) has zero second variation along these directions: the total length is fixed and its local vertex coefficient is independent of the \(\delta_j\). Hence (16) is also the second variation of the finite normalized logarithm. Keeping the caps is essential: their positive contribution in (16) becomes a negative contribution to the fermion energy.

## 8. Linked gauge comparison: negative shape stiffness

For the actual common-trace G branch gauge system, let \(\lambda_a\in[0,1]\), \(a=1,\ldots,12\), be the eigenvalues of the compressed short-far allowed projector on the long-root G space. Define
\[
 \alpha_a=1+\operatorname{csch}^2(pT)(1-\lambda_a)>0,
 \qquad \beta=\coth(pT).
\]
Each full scalar gauge channel has its branch caps and a root factor proportional to \(\alpha_a+\beta z\). The same shape variation gives
\[
 \left.\frac{d^2}{d\varepsilon^2}\log{\cal D}_{G,a}
                                                   \right|_0
 =p^2\operatorname{sech}^2(p\delta)
                      f_{G,a}\sum_j\eta_j^2,
\]
\[
 f_{G,a}=
 \frac{\alpha_a+(N-2)t\beta}{\alpha_a+Nt\beta}
 \le1.                                               \tag{18}
\]
There are twelve real G channels, with the paired gauge multiplicity \(3/(16\pi^2)\); the 24 fermion copies have coefficient \(-6/\pi^2\). Combining (16) and (18), the coefficient inside the common
\(p^5\operatorname{sech}^2(p\delta)\sum_j\eta_j^2\)
integral obeys
\[
 -\frac{12}{\pi^2}f_F+
       \frac3{16\pi^2}\sum_{a=1}^{12}f_{G,a}
 <\frac1{\pi^2}
       \left[-12\frac{N-2}{N}+\frac94\right].         \tag{19}
\]
The right side is negative for every integer \(N\ge3\), at every angle. Since
\[
 \int_0^\infty dp\,p^5\operatorname{sech}^2(p\delta)
       =\frac{225\zeta(5)}{32\delta^6},
\]
there is an explicit negative bound on the full nonlocal shape Hessian:
\[
 \frac{d^2V_{F+G,\rm nl}}{d\varepsilon^2}\bigg|_0
 <
 \frac{225\zeta(5)}{32\pi^2\delta^6}
  \left[-12\frac{N-2}{N}+\frac94\right]\sum_j\eta_j^2<0.
                                                               \tag{20}
\]
Every equal-length \(N\ge3\) background therefore has a downhill shape direction, even if a calculation restricted to one common length finds a local minimum.

For N=2 at either enhanced endpoint, all twelve \(\lambda_a=1\), so
\[
 f_G=\frac{S}{S+2tC}.
\]
At \(\theta=0\), \(f_F=f_G>0\). At \(\theta=\pi\),
\[
 f_F=\frac{C}{C+2tS}>f_G.
\]
The total coefficient is therefore at most
\(-39f_G/(4\pi^2)<0\) at both endpoints. This proves their shape instability for every positive common length. No corresponding theorem is asserted here for N=2 at an arbitrary interior angle.

These statements assume that the individual branch lengths are genuine independent degrees of freedom. Permutation symmetry of the action does not itself forbid unequal-length variations. If an additional construction imposes a single rigid common length as a kinematic constraint, these shape directions have been removed from the model and (20) is not a stability test for that reduced configuration space.

Terms of the form (6) have zero second variation along the length directions used here, irrespective of their finite values. They cannot restore the missing shape stiffness. A new nonlinear geometric or local-field contribution could affect it, but its form and parameters are additional physical work.

## 9. Consequence for the requested length dynamics

The absolute determinant supplies information that the angular ratio could not: the branch caps generate a dominant attractive length interaction, and the equal-branch configuration usually has negative shape stiffness. In the minimal renormalized graph with only flat-edge bulk densities and vertex vacuum constants, there is no global finite-length minimum for \(N\ge2\). For \(N\ge3\), equal-length stationary points cannot even be local minima in the full independent-length space; for N=2 this last statement is proved at the two enhanced endpoints.

The finite matching terms still matter for other extrema and for comparisons of different graph inventories. The calculation does not derive those terms, a gravitational origin, a preferred branch number or a junction rule from vacuum minimization. It identifies precise local information and additional dynamics that a successor construction would have to supply.
