# An analytic interior-vacuum mechanism when the gauge barrier is suppressed

9 September 2026. Independent analytic supplement for the new gauge-restriction target. It uses the actual protected hard-weld module and the full cap-cancelled fermion angular ratio derived in [the preceding fermion note](PROTECTED_PARENT_VACUUM_2026-09-09_FERMIONS.md). It does not modify the homogeneous-gauge obstruction, use an old mixed-junction determinant, perform a numerical vacuum scan, or determine a numerical contrast threshold.

**Result.** With massless scalar bulk propagation, lengths \(L_s=1/4,L_l=1\), all junction kinetic lengths \(\eta=1/10\), both short-far kinetic lengths \(a=1/10\), and common bridge \(\lambda=1\), there exists a finite positive common long-far kinetic length \(b_*>a\) for which the fermion-only energy has a unique nondegenerate interior angular minimum. A sufficiently large but finite positive gauge-density contrast between the two edges preserves a unique interior global minimum of the leading full gauge-plus-fermion angular energy. The construction extends to an open neighborhood of \(b_*\); exact endpoint-energy equality is a device for proving existence, not a required tuning of every successful point.

This establishes an existence mechanism outside the homogeneous-gauge theorem. It does not select the coefficients, calibrate gauge couplings, fix an observable relation, prove quantum stability of a restriction, or complete a dynamical vacuum beyond the stated Gaussian angular module.

## 1. Fermion energy and endpoint ordering

All physical support data are common in this illustrative slice, so there are 24 identical physical Dirac-pair contributions. Put \(x=\sin^2(\theta/2)\), \(g=|\lambda|^2=1\), and
\[
 r(p;k,L)=\frac{\tanh(pL)+pk}{1+pk\tanh(pL)}.
\]
The positive response numbers are
\[
 s_+=p\eta+r(p;a,L_s),\qquad
 s_-=p\eta+r(p;a,L_s)^{-1},
\]
\[
 l_+=p\eta+r(p;b,L_l)^{-1},\qquad
 l_-=p\eta+r(p;b,L_l).
\]
Define
\[
 A=(s_+l_++1)(s_-l_-+1),\qquad
 B=(s_+l_-+1)(s_-l_++1),\qquad R=B/A.
\]
The full physical characteristic has a positive, angle-independent cap times \(D(x)=(1-x)A+xB\). Its angular energy, with its aligned value subtracted, is
\[
 F_b(x)=-\frac6{\pi^2}\int_0^\infty dp\,p^3
                  \log[1-x+xR(p;b)].                     \tag{1}
\]
The coefficient already includes three families and eight internal pairs per family. There is no further spin, Nambu or Majorana multiplier.

Let
\[
 I(b)=\int_0^\infty dp\,p^3\log R(p;b),\qquad
 E(b)=F_b(1)-F_b(0)=-\frac6{\pi^2}I(b).                   \tag{2}
\]
The exact slope sign is
\[
 \operatorname{sign}(B-A)
 =\operatorname{sign}[(p^2a^2-1)(p^2b^2-1)].             \tag{3}
\]
At \(b=a\), it is positive except at one momentum. Consequently \(I(a)>0\) and \(E(a)<0\): the fermion energy selects the \(\pi\) endpoint there.

The uniform endpoint-ratio envelope proved in the preceding note is
\[
 \tanh^2(pT)\le R(p;b)\le\coth^2(pT),\qquad T=L_s+L_l=5/4.
                                                               \tag{4}
\]
Thus \(|\log R|\le2\log\coth(pT)\), an integrable majorant after multiplication by \(p^3\). This bound is uniform in positive b.

## 2. The opposite endpoint ordering at large b, without quadrature

Take the pointwise response limit \(b\to\infty\), keeping \(p>0\). Then
\[
 r(p;b,1)\longrightarrow\coth p,\qquad
 l_+\longrightarrow p/10+\tanh p,\qquad
 l_-\longrightarrow p/10+\coth p.                        \tag{5}
\]
This is a limit of the angular ratio only. An infinite boundary kinetic coefficient is not being admitted as a finite positive input or assigned a new physical domain. Bound (4) permits dominated convergence of (2).

In this limit \(l_--l_+>0\), whereas \(s_+-s_-\) has the sign of \(p^2/100-1\). Hence \(\log R_\infty<0\) for \(0<p<10\), and it is positive for \(p>10\). A coarse exact estimate proves that the low-momentum negative contribution is larger in magnitude.

For \(1\le p\le2\), write \(r_s=r(p;1/10,1/4)\). The inequalities
\[
 \frac15<\tanh(1/4)\le r_s
 \le \tanh(p/4)+p/10<\frac7{10}
\]
give
\[
 r_s-r_s^{-1}<\frac7{10}-\frac{10}7=-\frac{51}{70}.
\]
Here \(\tanh(1/4)>1/5\) follows from \(e^{1/2}>3/2\). Also
\[
 l_--l_+=\coth p-\tanh p
 =\frac2{\sinh(2p)}>\frac4{81},
\]
using \(\sinh4<e^4/2<81/2\). Thus
\[
 \Delta=B-A=(s_+-s_-)(l_--l_+)<-\frac3{100}.              \tag{6}
\]
On the same interval,
\[
 s_+<9/10,\quad s_-<26/5,\quad l_+<6/5,\quad l_-<11/5,
\]
where \(\coth1<2\) suffices for the last inequality. Therefore
\[
 A<\left(1+\frac9{10}\frac65\right)
       \left(1+\frac{26}5\frac{11}5\right)<30.
\]
Positivity of B and \(\log(1+u)\le u\) now give
\[
 \log R_\infty=\log(1+\Delta/A)<-\frac1{1000}
                      \quad (1\le p\le2).              \tag{7}
\]
It follows that the contribution of this interval to \(I(\infty)\) is smaller than \(-3/800\).

For the entire positive tail, (4) and
\[
 2\log\coth t=4\operatorname{atanh}(e^{-2t})
 \le\frac{4e^{-2t}}{1-e^{-4t}}
\]
imply, for \(p\ge10\),
\[
 \log R_\infty\le8e^{-(5/2)p}.
\]
The exact elementary exponential-tail integral obeys
\[
 \int_{10}^\infty dp\,p^3\log R_\infty
 \le8e^{-25}
       \left(400+48+\frac{96}{25}+\frac{96}{625}\right)
 <4000e^{-25}<\frac1{8000}.                             \tag{8}
\]
The last bound uses \(e>2\) and \(4000/2^{25}<1/8000\). The omitted intervals below 10 contribute negatively. Combining (7) and (8),
\[
 I(\infty)<-\frac3{800}+\frac1{8000}
             =-\frac{29}{8000}<0.                     \tag{9}
\]
Therefore \(E(\infty)>0\), opposite to its sign at \(b=a\). A quantitative convergence bound also supplies an explicit finite bracket. Define
\[
 Q(p;b)=\frac{\coth p}{r(p;b,1)}\ge1.
\]
Between finite b and the limit (5), \(l_+\) decreases by a factor at most Q and \(l_-\) increases by a factor at most Q. Each of A and B therefore changes by a factor in \([Q^{-1},Q]\). It follows that
\[
 |\log R(p;b)-\log R_\infty(p)|
 \le2\log Q
 \le\frac4{pb\sinh(2p)}.                               \tag{9a}
\]
The last inequality uses
\(Q-1=(1-t^2)/[t(t+pb)]\le2/[pb\sinh(2p)]\), with \(t=\tanh p\).
Positive-term integration of \(1/\sinh(2p)\) gives
\[
 |I(b)-I(\infty)|
 \le\frac4b\int_0^\infty dp\,\frac{p^2}{\sinh(2p)}
 =\frac{7\zeta(3)}{4b}
 <\frac{1841}{864b},                                  \tag{9b}
\]
where \(\zeta(3)<263/216\) follows from the elementary integral-tail bound used in the preceding note. In particular,
\[
 I(1000)<-\frac{29}{8000}+\frac{1841}{864000}
          =-\frac{1291}{864000}<0.
\]
Continuity now supplies at least one
\[
 \frac1{10}<b_*<1000,\qquad E(b_*)=0.                   \tag{10}
\]
This deliberately coarse analytic bracket neither computes b* nor asserts its uniqueness.

## 3. Equal endpoint energies force a strict interior fermion minimum

For finite positive b and nonzero bridge, \(R(p;b)\ne1\) on a set of positive measure. Equation (1) is strictly convex:
\[
 F_b''(x)=\frac6{\pi^2}\int_0^\infty dp\,p^3
       \frac{(R-1)^2}{[1-x+xR]^2}>0,\qquad 0<x<1.       \tag{11}
\]
At b*, its endpoints both vanish. Strict concavity of the logarithm gives, for every \(0<x<1\),
\[
 F_{b_*}(x)
 <(1-x)F_{b_*}(0)+xF_{b_*}(1)=0.                       \tag{12}
\]
Hence the fermion-only energy has a unique interior global minimizer x*, with finite strictly positive \(F''_{b_*}(x_*)\).

The endpoint first derivatives are finite by (4). Since
\[
 R-1>\log R>1-R^{-1}
\]
away from R=1 and the integral of \(\log R\) vanishes at b*,
\[
 F'_{b_*}(0)<0,\qquad F'_{b_*}(1)>0.                    \tag{13}
\]
In the physical angle,
\[
 \frac{d^2F}{d\theta^2}(0)=\frac12F'(0)<0,\qquad
 \frac{d^2F}{d\theta^2}(\pi)=-\frac12F'(1)<0.
\]
Thus both enhanced endpoints are unstable along this angular direction in the fermion-only module at b*. Its interior radial curvature is
\(F''(x_*)x_*(1-x_*)>0\). No finite endpoint second derivative in x, equivalent to a finite endpoint quartic in theta, is assumed.

The location x* need not be 1/2. Equality of integrated endpoint energies is weaker than reflection symmetry of the full determinant.

## 4. Positive gauge contrast can be made uniformly small

Use the [new hard-weld gauge factors](PROTECTED_PARENT_VACUUM_2026-09-09_GAUGE.md). Let
\(q=\rho_{s,5}/\rho_{l,5}>0\) and define
\(t_e=\tanh(pL_e),c_e=\coth(pL_e),a_e=c_e-t_e\).
The charged factor can be written exactly as
\[
 F_W(p;q)=
 \frac{a_sa_l}{2[q+q^{-1}+c_st_l+c_lt_s]}.               \tag{14}
\]
Since \(q+q^{-1}\ge2\),
\[
 0<F_W(p;q)\le F_W(p;1)
 =\frac1{2\sinh^2(pT)},\qquad
 F_W(p;q)\longrightarrow0\quad(q\to\infty\ {\rm or}\ 0).
                                                               \tag{15}
\]
The neutral factor satisfies \(F_W<F_Z<2F_W\) for all finite positive SU(4) densities. If both gauge simple factors share the same edge-density contrast, write \(\rho_{e,4}=\gamma\rho_{e,5}\) with the same positive \(\gamma\) on both edges; then \(F_Z/F_W=(\nu\gamma+2)/(\nu\gamma+1)\). The value \(F_Z=(8/5)F_W\), at \(\nu=2/3\), requires the stronger common-trace condition \(\gamma=1\), namely \(\rho_{e,4}=\rho_{e,5}\) on each edge. The general bound suffices for the existence proof below.

The positive gauge energy, with its equal endpoint values subtracted, is
\[
 G_q(x)=\frac3{16\pi^2}\int_0^\infty dp\,p^3
 \left\{2\log[1+4F_Wx(1-x)]
             +\log[1+4F_Zx(1-x)]\right\}.              \tag{16}
\]
Its maximum lies at x=1/2. Bounds (15), \(F_Z<2F_W\), and dominated convergence show
\[
 \sup_{0\le x\le1}G_q(x)=G_q(1/2)\longrightarrow0.       \tag{17}
\]
This conclusion only uses positive finite densities along the approaching sequence; it does not substitute a singular zero-density gauge operator.

There is also uniform first-derivative convergence:
\[
 \sup_x|G_q'(x)|
 \le\frac3{4\pi^2}\int_0^\infty dp\,p^3(2F_W+F_Z)
 \longrightarrow0.                                   \tag{18}
\]
The majorant \(p^3/\sinh^2(pT)\) is integrable. On every closed interior x interval, \(G_q''\to0\) uniformly as well: the differentiated terms are bounded by a fixed multiple of \(F_W\), using
\(F_W^2/(1+yF_W)^2\le F_W/y\) for \(y=4x(1-x)>0\).
No uniform endpoint second derivative in x is needed.

Choose any interior test point at b*, for example x=1/2, and set
\(\delta_*=-F_{b_*}(1/2)>0\).
For sufficiently large finite q, (17) gives \(G_q(1/2)<\delta_*\). Therefore
\[
 F_{b_*}(1/2)+G_q(1/2)<0
 =F_{b_*}(0)+G_q(0)=F_{b_*}(1)+G_q(1).                 \tag{19}
\]
A global minimum must be interior. More strongly, (13), (18), strict convexity of F, and the interior second-derivative convergence imply that for sufficiently extreme finite q there is a unique interior stationary point, with positive radial curvature, and it is the global minimum. To see this without a uniform endpoint fourth-derivative claim, choose a small closed interval around x*: F' is bounded away from zero outside it, while F'' is bounded below inside it. Equations (18) and the interior \(G_q''\) convergence preserve those respective signs.

## 5. The successful set is open; the coefficients remain inputs

At one sufficiently large finite q the full interior minimum has positive radial curvature and a strict energy gap from the endpoints. The response bounds give continuity in b and q, including the first derivatives needed to keep both endpoint angular curvatures negative. Consequently an open neighborhood of \((b_*,q)\) retains an interior minimum. Exact equality (10) is not necessary throughout that neighborhood.

This distinction matters for interpretation. The proof is more informative than a single tuned numerical point: it guarantees a nonempty open region with the requested leading angular behavior. It still does not explain why the local action should pick that region or impose a new cross-sector observable relation. Neither b* nor the gauge contrast is fixed by the existing local H symmetry.

### Corollary: a restriction on gauge densities alone cannot force the broken vacuum

Suppose a proposed restriction acts only on the four positive minimal gauge densities, admits at least one finite positive density tuple, and leaves the protected module's allowed fermion coefficients free. For any density tuple that it admits, choose positive far kinetic coefficients satisfying the matched-product conditions
\[
 k_{s+}k_{s-}=k_{lD}k_{lS}
\]
for every physical pair, with any positive junction kinetic weights and any finite nonzero common bridge. Taking all far kinetic lengths equal is an allowed example.

The exact fermion determinant then obeys \(\Delta=B-A\ge0\) at every momentum, with strict inequality except at isolated momenta. Hence
\[
 F(x)>F(1)\quad(0\le x<1).
\]
For every finite positive minimal gauge-density tuple, independently of contrast,
\[
 G(x)\ge0,\qquad G(1)=0.
\]
Consequently
\[
 F(x)+G(x)>F(1)+G(1)\quad(0\le x<1).                   \tag{19a}
\]
Thus the enhanced \(\pi\) endpoint remains the strict global minimum for this admitted nonzero-bridge fermion choice. No nonempty restriction **only on these gauge densities** can make an interior broken angular vacuum unavoidable over the remaining allowed fermion data.

This counterexample does not rely on a vanishing bridge or a singular boundary coefficient. It also survives arbitrary real constant H-scalar bulk masses: section 8 of the preceding fermion note proves that each relevant same-minus-opposite response difference retains the sign of \(p^2k_ak_b-1\), because its numerator is \((ad-t^2)(p^2k_ak_b-1)\) and \(ad-t^2=1\). The matched products therefore keep the determinant slope nonnegative with those masses as well.

The distinction is precise. Gauge contrast can **admit** a stable interior vacuum once suitable fermion data are chosen, as sections 2–5 prove. A restriction affecting only the positive minimal gauge densities cannot **select it unavoidably**. A stronger mechanism must also restrict the relevant fermion freedom or change the operator/domain assumptions; this corollary does not decide whether any particular such mechanism succeeds.
## 6. What an exact reflection-pairing restriction would require

An algebraically sufficient restriction is to pair equal-multiplicity fermion sectors with
\[
 A_2(p)=C(p)B_1(p),\qquad
 B_2(p)=C(p)A_1(p),\qquad C(p)>0,
\]
so \(R_2=R_1^{-1}\). Their combined angular determinant, normalized at either endpoint, becomes
\[
 \frac{D_1(x)D_2(x)}{D_1(0)D_2(0)}
 =1+\frac{[R_1(p)-1]^2}{R_1(p)}x(1-x).                 \tag{20}
\]
Its fermion energy is reflection symmetric and strictly minimized at x=1/2 whenever the angular determinant is nontrivial. With a sufficiently suppressed reflection-symmetric gauge contribution, the exact midpoint remains the unique stable interior global minimum. This would be a mechanism fixing \(\theta=\pi/2\), rather than balancing two integrated endpoint energies numerically.

However, (20) is **not an available consequence of the present finite positive kinetic coefficients and source domain**:

* For every admitted finite positive pair with nonzero bridge, the aligned full characteristic has its chiral zero modes, whereas the opposite endpoint is gapped. Equivalently \(R(p)\sim c/p^2\to\infty\) as \(p\to0\), with \(c>0\). An admitted partner has the same behavior and cannot satisfy \(R_2=1/R_1\).
* At the scalar-response level, interchanging \(r(pk,L)\) with its inverse requires \(pk\mapsto1/(pk)\). Realizing that with a new coefficient would require \(k_{\rm new}(p)=1/[p^2k]\), not another positive constant local kinetic length.
* The existing common family U(3) enforces equal family coefficients. It does not provide oppositely polarized mirror sectors or a reflection of the physical far projector.

A changed model with oppositely polarized mirror matter could be tested for a genuine discrete symmetry implementing (20). The complete gauge and far-boundary domains would have to transform consistently, and any extra matter must be counted. Equation (20) by itself is a spectral restriction, not proof that such a local symmetry has been built or is radiatively protected. It cannot be imposed on the present determinant as an unexplained momentum-dependent identity.

## 7. Scope and handoff

All existence estimates above are analytic inequalities. A sharper numerical b bracket, the numerical minimizer, contrast threshold, gauge normalization and physical observable consequences remain for a separately registered calculation. The earlier homogeneous-density no-go remains valid: (14) changes the assumption that made the gauge barrier uniformly dominate the available 24-pair fermion depression.

This note demonstrates a stable interior minimum of the specified leading angular energy for some finite positive inputs. It makes no mass fit, scalar pole prediction, all-order vacuum claim or assertion that positive radial angular curvature completes stability of fields absent from the module.
