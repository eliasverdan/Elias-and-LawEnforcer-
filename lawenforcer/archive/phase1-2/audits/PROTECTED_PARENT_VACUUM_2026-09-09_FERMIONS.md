# Exact fermion angular determinant for the protected junction

9 September 2026. Analytic reduction for the new protected-parent module, using its actual uniform L-short/R-long junction sources and its hard diagonal H gauge weld. Both far endpoints retain the mixed \(P_+\) L/\(P_-\) R sources. The long-far gauge reduction is G. This note does not use the old mixed-junction determinant, run a parameter search, or assign a vacuum before the new gauge contribution is included.

**Result.** Each physical plus/minus pair has a positive full characteristic \(C_{\rm cap}(p)[A(p)+\Delta(p)x]\), with \(x=\sin^2(\theta/2)\), angle-independent positive caps, and
\[
 \Delta=|\lambda|^2(s_+-s_-)(l_--l_+).
\]
For equal products of the two far kinetic lengths on the short and long pair, \(\Delta\ge0\) at every \(p>0\). Its Dirac energy therefore decreases monotonically towards \(\theta=\pi\) for any finite nonzero bridge. This statement includes all of the common-\(\kappa\) cases proposed for registration. Unequal far products allow a competing momentum band but do not themselves prove an interior vacuum. The fermion energy remains convex in \(x\).

## 1. Responses in the correct new source domain

Use massless scalar bulk propagation and \(p>0\). For edge length \(L\) and positive far kinetic length \(k\), define
\[
 U(p;k,L)=\cosh(pL)+pk\sinh(pL),\qquad
 V(p;k,L)=\sinh(pL)+pk\cosh(pL),
\]
\[
 r(p;k,L)=V/U
   =\frac{\tanh(pL)+pk}{1+pk\tanh(pL)}.
\]
The physical complementary response is \(y_J=-irx_J\) for equal J/F source chiralities and \(y_J=-ir^{-1}x_J\) for opposite ones. This follows from the exact physical transfer and outward polarizations in [the propagation note](PROTECTED_PARENT_JUNCTION_2026-09-09_PROPAGATION.md).

On one plus/minus internal pair, the short effective diagonal response is
\[
 S=\operatorname{diag}(s_+,s_-),\qquad
 s_+=pk_{Js}+r(p;k_{s+},L_s),\quad
 s_-=pk_{Js}+r(p;k_{s-},L_s)^{-1}.                 \tag{1}
\]
The long J source is uniformly R, so its unrotated response is
\[
 L_0=\operatorname{diag}(l_+,l_-),\qquad
 l_+=pk_{Jl}+r(p;k_{lD},L_l)^{-1},\quad
 l_-=pk_{Jl}+r(p;k_{lS},L_l).                     \tag{2}
\]
Here D denotes the long-far doublet coefficient and S the corresponding long-far singlet coefficient. All four response numbers are strictly positive.

On the standard neutral Higgs ray the Spin(5) spinor rotation decomposes into two plus/minus \(2\times2\) rotations. Up to fixed phase choices, use
\[
 {\cal U}_\theta=
 \begin{pmatrix}\cos(\theta/2)&\sin(\theta/2)\\
                -\sin(\theta/2)&\cos(\theta/2)\end{pmatrix},
 \qquad L_\theta={\cal U}_\theta^\dagger L_0{\cal U}_\theta.
\]
The two pairs are up/down in each colour component and neutral/charged-lepton in the colourless component. The sign of the off-diagonal entries is immaterial for the determinant below. The half angle is the physical spinor rotation; the adjoint gauge rotation has a different representation dependence.

## 2. Full junction determinant and cap factors

For a common physical bridge \(\lambda I\), the reduced four-source physical junction matrix is
\[
 {\cal J}_\theta=
 \begin{pmatrix}-iS&\lambda I_2\\
                \bar\lambda I_2&-iL_\theta\end{pmatrix}.
\]
Put \(g=|\lambda|^2\). Its determinant is exactly
\[
 \det{\cal J}_\theta=\det(SL_\theta+gI_2)>0.       \tag{3}
\]
Although \(SL_\theta\) need not be Hermitian, it is similar to the positive Hermitian matrix \(S^{1/2}L_\theta S^{1/2}\).

No cap may be discarded in the absolute characteristic. The four scalar caps for this pair are
\[
 D_{s,+}=-U_{s+},\quad D_{s,-}=iV_{s-},\qquad
 D_{l,+}=-iV_{lD},\quad D_{l,-}=-U_{lS}.
\]
Their product is the strictly positive number
\[
 C_{\rm cap}(p)=U_{s+}V_{s-}V_{lD}U_{lS}.         \tag{4}
\]
In the complete eight-source matching matrix, with variables
\((x_s,x_l,y_s,y_l)\), the exact determinant is
\[
 \det{\cal M}_\theta=C_{\rm cap}(p)\det{\cal J}_\theta. \tag{5}
\]

The long cap determinant is angle independent even for unequal doublet and singlet far kinetics. The uniform J source polarization commutes with the internal transport, so the polarized numerator and cap are \(N_\theta=N_0{\cal U}_\theta\), \(D_\theta=D_0{\cal U}_\theta\). Consequently the response is conjugated and \(\det D_\theta=\det D_0\), since \(\det{\cal U}_\theta=1\). The far kinetic matrices stay in their own physical far frame. This argument would fail if one silently restored the old nonuniform junction projectors.

Thus the full **angular ratio** cancels the caps:
\[
 \frac{\det{\cal M}_\theta}{\det{\cal M}_{\theta_r}}
 =\frac{\det(SL_\theta+gI)}{\det(SL_{\theta_r}+gI)}. \tag{6}
\]
It does not follow that arbitrary far-coefficient vacuum-energy differences cancel those same caps.

## 3. Affine angular polynomial and its sign

Let \(x=\sin^2(\theta/2)\). Direct expansion of (3) gives
\[
 D(x)=A+\Delta x=(1-x)A+xB,                       \tag{7}
\]
\[
 A=(s_+l_++g)(s_-l_-+g),\qquad
 B=(s_+l_-+g)(s_-l_++g),                          \tag{8}
\]
\[
 \boxed{\Delta=B-A=g(s_+-s_-)(l_--l_+).}          \tag{9}
\]
Both A and B are positive. An equivalent numerical formula is
\[
 \log\frac{D(x)}{D(x_r)}
 =\log[(1-x)A+xB]-\log[(1-x_r)A+x_rB].
\]
For high-p evaluation, compute the small slope from reflection factors rather than subtracting two nearly equal endpoint determinants.

For one edge write \(t=\tanh(pL)\), \(z_a=pk_a,z_b=pk_b\). The useful exact difference is
\[
 r(k_a)-r(k_b)^{-1}
 =\frac{(1-t^2)(z_a z_b-1)}
        {(1+z_at)(t+z_b)}.                       \tag{10}
\]
Thus the sign of (9), for \(g>0\), is
\[
 \operatorname{sign}\Delta
 =\operatorname{sign}\!\left[
   (p^2k_{s+}k_{s-}-1)(p^2k_{lD}k_{lS}-1)\right]. \tag{11}
\]
The two junction kinetic weights do not enter these sign factors, although they affect the size of the determinant and the integrated force.

If \(k_{s+}k_{s-}=k_{lD}k_{lS}>0\), the product in (11) is nonnegative for every momentum. It is strictly positive except at a single momentum. The common-\(\kappa\) choice on all far supports is a special case. With \(\lambda\ne0\), its fermion energy strictly decreases with \(x\) on \(0\le x\le1\). With \(\lambda=0\), (3) reduces to \(\det S\,\det L_0\), and the fermion angular ratio is identically one.

If the two products differ, the sign is negative only between
\[
 p_s=(k_{s+}k_{s-})^{-1/2},\qquad
 p_l=(k_{lD}k_{lS})^{-1/2};
\]
it is positive below both and above both. This provides an explicitly identified competing momentum band. Whether its integrated effect produces an interior minimum must still be determined.

A stable reflection expression for (10) is obtained from
\[
 w_a=e^{-2pL}\frac{1-pk_a}{1+pk_a},\qquad
 w_b=e^{-2pL}\frac{1-pk_b}{1+pk_b}.
\]
Then
\[
 r(k_a)-r(k_b)^{-1}
 =-\frac{2(w_a+w_b)}{(1+w_a)(1-w_b)}.             \tag{12}
\]
Apply this to the short ordering \((k_a,k_b)=(k_{s+},k_{s-})\) and the long ordering \((k_{lS},k_{lD})\). This avoids loss of the exponentially small numerator at large p.

## 4. Dirac counting and convexity

Each physical plus/minus pair has one complete Dirac spectral product: the nonzero signed normal eigenvalues pair as \(m,-m\), and the physical two Pauli spin components give the ordinary four-dimensional Dirac determinant factor \((p_E^2+m^2)^2\). Accordingly, one pair contributes
\[
 V_{\rm pair}(x)-V_{\rm pair}(x_r)
 =-\frac1{4\pi^2}\int_0^\infty dp\,p^3
       \log\frac{A+\Delta x}{A+\Delta x_r}.       \tag{13}
\]
There is no additional Majorana half, unconstrained Nambu copy or further factor of two.

Per family, the spinor decomposition supplies three colour-up pairs, three colour-down pairs, one neutral pair and one charged-lepton pair. Thus
\[
 V_F=3\,[3V_u+3V_d+V_N+V_e]
\]
for three common families. If all support data coincide, there are 24 identical pair contributions and the coefficient is \(-24/(4\pi^2)\).

As a counting anchor, in the continuous zero-kinetic, zero-bridge, massless limit the full pair characteristic is proportional to
\[
 \sinh(pL_s)\cosh(pL_s)\sinh(pL_l)\cosh(pL_l).
\]
Its two factors linear in p are the two opposite chiral zero modes making one massless Dirac pair. The remaining products are the ordinary integer and half-integer towers on the two edges. This is a limiting counting identity, not a substitute domain proof for singular zero boundary norms.

For an interior x where differentiation under the integral is justified,
\[
 V_{\rm pair}''(x)=\frac1{4\pi^2}\int_0^\infty dp\,p^3
             \frac{\Delta^2}{(A+\Delta x)^2}\ge0. \tag{14}
\]
The total fermion potential is therefore convex in x. If finite endpoint derivatives satisfy \(V_F'(0)<0<V_F'(1)\), strict convexity gives a unique fermion-only interior minimum. This does not include the gauge force, nor claim finite endpoint fourth derivatives in \(\theta\).

At the aligned point, for finite nonzero \(\lambda\), A has a finite positive \(p\to0\) limit, while the caps in (4) contain \(p^2\). For \(x>0\), \(\Delta\sim g/[p^2(L_s+k_{s-})(L_l+k_{lD})]\), so the full pair determinant has a nonzero zero-momentum limit. Thus the new-domain aligned chiral modes are lifted on this ray for nonzero bridge and \(x>0\); the endpoint \(\theta=\pi\) is not the aligned chiral spectrum even though its gauge group is again enhanced. No masses are numerically assigned here.

## 5. Uniform angular energy bounds

These bounds are independent of the values of the positive kinetic coefficients and of the nonzero bridge.

First,
\[
 |s_+-s_-|\le\frac2{\sinh(2pL_s)},\qquad
 |l_--l_+|\le\frac2{\sinh(2pL_l)}.
\]
Moreover, both endpoint factors satisfy
\[
 A,B\ge4g\,\tanh(pL_s)\tanh(pL_l),
\]
by applying \(a+g\ge2\sqrt{ag}\) to their two positive factors. It follows that
\[
 \left|\log\frac{D(x)}{D(x_r)}\right|
 \le \frac{|x-x_r|}
           {4\sinh^2(pL_s)\sinh^2(pL_l)}.        \tag{15}
\]
The zero-bridge case has zero ratio logarithm separately. At \(p\ge Q>0\), the right side is bounded by
\[
 \frac{4e^{-2p(L_s+L_l)}}
 {(1-e^{-2QL_s})^2(1-e^{-2QL_l})^2}.             \tag{16}
\]
Thus angular transmission involves both positive collars and is uniformly exponentially suppressed at high momentum.

Put \(a=2(L_s+L_l)\) and
\(F_Q=(1-e^{-2QL_s})^2(1-e^{-2QL_l})^2\).
The per-pair omitted UV energy obeys
\[
 |\Delta V_{\rm pair}|_{p>Q}
 \le\frac{e^{-aQ}}{\pi^2F_Q}
 \left[\frac{Q^3}{a}+\frac{3Q^2}{a^2}
              +\frac{6Q}{a^3}+\frac6{a^4}\right]. \tag{17}
\]

For the IR, the endpoint ratio A/B lies between \(l_+/l_-\) and its inverse: factor each of its two positive ratios in (8). The same argument applies to \(s_+/s_-\). Hence, with \(L_{\max}=\max(L_s,L_l)\),
\[
 \left|\log\frac{D(x)}{D(x_r)}\right|
 \le\min(\log\operatorname{cond}S,\log\operatorname{cond}L_0)
 \le2\log\coth(pL_{\max}).                       \tag{18}
\]
For \(0<\epsilon L_{\max}\le1\), using \(\coth u\le2/u\),
\[
 |\Delta V_{\rm pair}|_{0<p<\epsilon}
 \le\frac{\epsilon^4}{8\pi^2}
       \left[\log\frac2{\epsilon L_{\max}}+\frac14\right]. \tag{19}
\]
Multiply (17) and (19) by 24 for the common matter data. They bound omitted angular-energy tails, including endpoint comparisons. They do not certify finite numerical quadrature, gauge-sector tails, or differentiated endpoint curvatures.

## 6. Interpretation for the registered vacuum test

The common-far-product cases admit an analytic endpoint statement before any scan. If the independently derived full gauge/sigma-free weld contribution is nonnegative relative to its equal endpoint values, then
\[
 V_F(x)\ge V_F(1),\qquad V_G(x)\ge V_G(1)
\]
imply a global minimum of the **leading fixed-input angular energy** at \(x=1\). For finite nonzero bridge the fermion inequality is strict away from that endpoint. The gauge premise must be established for the new operator; an old gauge determinant cannot supply it.

For contrast cases, differing short/long far products preserve the actual local H core but open the sign-changing momentum band (11). Testing such cases is a principled way to ask whether remote data can produce a generic interior minimum, without fitting a primitive Wilson potential. Their remaining free coefficients must remain visible. A successful point would not prove that its vacuum or any cross-sector relation follows from local H alone.

The proposed benchmark lengths \(L_s=1/4,L_l=1\), common junction weights \(k_J=0.1\) or 1, bridge values \(0,0.1,0.25,0.5,1,2,4\), and declared short/long far contrasts can all use these formulas. No parameter case has been evaluated in this note. A full gauge/fermion computation must use the new domains, all eight physical pairs per family, the correct gauge partners, and the stated tail controls.


## 7. A stronger global obstruction for the homogeneous massless module

The following analytic result uses the independently derived [new gauge determinant](PROTECTED_PARENT_VACUUM_2026-09-09_GAUGE.md), not an old-model gauge factor. It does not require a new numerical parameter scan.

**Theorem.** Keep zero bulk fermion masses, the minimal hard-weld gauge domain without localized gauge kinetic terms, the standard invariant-form normalization \(\nu=2/3\), and equal positive densities on both simple gauge factors on both edges. Retain three identical families, hence 24 physical Dirac pairs. For every positive choice of all ten boundary kinetic lengths and every finite complex common junction bridge, the leading real Gaussian angular energy has no global minimum at \(0<x<1\). In fact, with \(T=L_s+L_l\),
\[
 V(x)-[(1-x)V(0)+xV(1)]
 > \frac{6869}{122880\pi^2T^4}x(1-x)
 \qquad(0<x<1).                                  \tag{20}
\]
The endpoints are the only possible global minima of this specified angular energy. This is stronger than failure to find an interior minimum on a finite scan. It is not a theorem excluding an interior metastable local minimum above the endpoints, a finite-coupling interacting vacuum, unequal gauge densities or additional local operators. Section 8 extends the massless derivation to arbitrary real constant H-scalar bulk masses.

### 7.1 A sharp endpoint-ratio envelope

For a pair, let \(R=B/A\) with A,B from (8), and write
\[
 P=s_+s_-l_+l_->0.
\]
As a function of \(g=|\lambda|^2\),
\[
 R(g)=
 \frac{g^2+g(s_+l_-+s_-l_+)+P}
      {g^2+g(s_+l_++s_-l_-)+P}.
\]
Its only positive extremum is at \(g=\sqrt P\), unless it is constant. The endpoint limits \(g=0,\infty\) both give R=1. At the extremum,
\[
 \sqrt{R_{\rm ext}}=
 \frac{\sqrt{s_+l_-}+\sqrt{s_-l_+}}
      {\sqrt{s_+l_+}+\sqrt{s_-l_-}}.              \tag{21}
\]
Let
\[
 u=\tfrac12\log(s_+/s_-),\qquad
 v=\tfrac12\log(l_+/l_-).
\]
Then (21) is \(\cosh[(u-v)/2]/\cosh[(u+v)/2]\). The response bounds, including the common positive additive junction weights, imply
\[
 |u|\le U=\log\coth(pL_s),\qquad
 |v|\le W=\log\coth(pL_l).
\]
The largest possible ratio occurs for opposite signs and maximal magnitudes:
\[
 \sqrt{R_{\max}}
 \le\frac{\cosh[(U+W)/2]}{\cosh[(U-W)/2]}
 =\frac{1+\tanh(pL_s)\tanh(pL_l)}
        {\tanh(pL_s)+\tanh(pL_l)}
 =\coth(pT).
\]
The inverse case gives the lower bound. Thus every admitted pair satisfies
\[
 \boxed{\tanh^2(pT)\le R\le\coth^2(pT).}         \tag{22}
\]
This envelope is uniform in the bridge and all positive far/junction kinetic values. Its use does not assume their equality across inequivalent far supports.

### 7.2 A uniform upper bound on the fermion's depression below its endpoint chord

For a positive endpoint ratio R, define
\[
 J(R,x)=\log(1-x+xR)-x\log R\ge0.
\]
As a function of \(\log R\), this grows away from R=1 in either direction, so its maximum on (22) occurs at an endpoint of that interval. Put \(t=pT\) and \(a=\operatorname{csch}^2t\). Since \(R_{\max}=1+a\) and \(J(R^{-1},x)=J(R,1-x)\),
\[
 J(R,x)\le\max_{u\in\{x,1-x\}}
                  [\log(1+ua)-u\log(1+a)].
\]
For either value of u the elementary integral identity is
\[
 \log(1+ua)-u\log(1+a)
 =u(1-u)\int_0^a\frac{z\,dz}{(1+z)(1+uz)}.
\]
Because \(u(1-u)=x(1-x)\) in both cases and \(1+uz\ge1\), both possible endpoint gaps obey the same bound. Hence
\[
 J(R,x)\le x(1-x)[a-\log(1+a)].                 \tag{23}
\]
The common bound applies separately to every one of the 24 pairs, even when their far data differ.

Define the convergent function
\[
 h(z)=\int_0^\infty dt\,t^3
             \log[1+z\,\operatorname{csch}^2t],
 \qquad 0\le z\le1.
\]
It is increasing and concave, with
\[
 h'(0)=\tfrac32\zeta(3),\qquad
 h(1)=\tfrac{93}{64}\zeta(5).                   \tag{24}
\]
For example, the first identity follows by expanding
\(\operatorname{csch}^2t=4\sum_{n\ge1}n e^{-2nt}\).
The second follows from
\(\log\coth^2t=4\sum_{n\ {\rm odd}}e^{-2nt}/n\).
All terms in these two expansions are nonnegative, justifying the integrated series.

Consequently the fermion energy, including its negative Dirac sign, obeys
\[
 V_F(x)-[(1-x)V_F(0)+xV_F(1)]
 \ge-\frac{6}{\pi^2T^4}x(1-x)
       \left[\tfrac32\zeta(3)-h(1)\right].       \tag{25}
\]

### 7.3 The homogeneous gauge contribution exceeds that depression

For equal densities, the new full gauge/normal/ghost factor has
\[
 F_W=\frac1{2\sinh^2(pT)},\qquad
 F_Z=\frac4{5\sinh^2(pT)}.
\]
Its equal endpoint values may be subtracted. With \(r=x(1-x)\),
\[
 V_G(x)-V_G(0)
 =\frac3{16\pi^2T^4}
    \left[2h(2r)+h\!\left(\tfrac{16}{5}r\right)\right].
                                                               \tag{26}
\]
Both arguments lie between zero and one: \(2r\le1/2\) and
\(16r/5\le4/5\). Concavity and \(h(0)=0\) therefore give
\(h(z)\ge z h(1)\), hence
\[
 V_G(x)-V_G(0)
 \ge\frac{27}{20\pi^2T^4}h(1)x(1-x).            \tag{27}
\]
Combining (25) and (27),
\[
 V(x)-[(1-x)V(0)+xV(1)]
 \ge\frac{x(1-x)}{\pi^2T^4}
       \left[\frac{13671}{1280}\zeta(5)-9\zeta(3)\right].
                                                               \tag{28}
\]
The bracket is strictly positive without any numerical zeta evaluation. The elementary bounds
\[
 \zeta(5)>1+\frac1{32}=\frac{33}{32},\qquad
 \zeta(3)<1+\frac18+\frac1{27}+\int_3^\infty t^{-3}dt
          =\frac{263}{216}
\]
give
\[
 \frac{13671}{1280}\zeta(5)-9\zeta(3)
 >\frac{6869}{122880}>0.
\]
This proves (20).

For any interior x the endpoint chord is at least
\(\min\{V(0),V(1)\}\), and (20) lies strictly above that chord. Thus no interior angle is a global minimum. The theorem does not decide which endpoint is lower for arbitrary far data; that energy competition may still depend on the inputs. For the matched far-product class, the separate monotonicity theorem already selects \(\pi\) when \(\lambda\ne0\).

The obstruction's assumptions identify substantive routes beyond it: change to nonconstant or noncommuting bulk mass structures, change the gauge-density structure, physical mode content or admitted local operators, or provide another physically motivated restriction in a genuinely changed model. These are routes outside the proved assumptions, not demonstrated positive-vacuum mechanisms. Merely varying the remaining positive boundary kinetic numbers within this homogeneous massless module cannot produce a globally preferred electroweak-broken angular vacuum.


## 8. Extension to arbitrary real constant H-scalar bulk masses

The massless case in section 7 is in fact the worst case for the response condition-number envelope. Hence changing either constant scalar bulk mass does not evade the global obstruction.

For one edge with real constant mass M, put
\[
 \omega=\sqrt{p^2+M^2},\quad
 a=\cosh(\omega L)+(M/\omega)\sinh(\omega L),\quad
 d=\cosh(\omega L)-(M/\omega)\sinh(\omega L),\quad
 t=(p/\omega)\sinh(\omega L).
\]
The physical transfer is \(\left(\begin{smallmatrix}a&it\\-it&d\end{smallmatrix}\right)\), with
\[
 a,d,t>0,\qquad ad-t^2=1.
\]
Let \(z=pk_F\ge0\). Direct physical polarization gives these four positive J response magnitudes:
\[
\begin{array}{c|cc}
 &\text{same J/F source chirality}&\text{opposite J/F chirality}\\ \hline
 J\text{ uniformly L}&(t+za)/(d+zt)&(a+zt)/(t+zd)\\
 J\text{ uniformly R}&(t+zd)/(a+zt)&(d+zt)/(t+za).
\end{array}                                                     \tag{29}
\]
The first response in each row increases with z and the second decreases, because the derivative numerator is \(ad-t^2=1\) with the corresponding sign. Thus every L-source response lies in
\([t/d,a/t]\), and every R-source response lies in \([t/a,d/t]\). These intervals have the same endpoint ratio:
\[
 \frac{\text{upper endpoint}}{\text{lower endpoint}}
 =\frac{ad}{t^2}=1+\frac1{t^2}.                  \tag{30}
\]
Adding the same positive local kinetic term \(pk_J\) to both internal responses cannot increase their ratio.

The function \(\sinh(qL)/q\) increases with \(q>0\). Indeed its derivative has numerator \(qL\cosh(qL)-\sinh(qL)>0\). Since \(\omega\ge p\),
\[
 t=\frac p\omega\sinh(\omega L)\ge\sinh(pL).
\]
Consequently
\[
 \operatorname{cond}S\le\coth^2(pL_s),\qquad
 \operatorname{cond}L_0\le\coth^2(pL_l),          \tag{31}
\]
for arbitrary real constant \(M_s,M_l\). These are exactly the bounds used in (21)–(22). The angular determinant remains affine, since H-scalar bulk transfer still commutes with the Wilson rotation and the local bridge remains the internal identity. Its cap factors remain angle independent. Dirac counting is unchanged.

It follows that the endpoint-ratio envelope (22), Jensen-gap bound (25), homogeneous gauge comparison (27), and strict global barrier (20) all remain valid for any real constant H-scalar masses on the two edges. No massive transfer nodes, scan, fitted mass or numerical extension is needed for this conclusion.

The matched-far-product sign statement also extends. In each row of (29), the same-chirality response at \(z_a\) minus the opposite response at \(z_b\) has numerator
\[
 (ad-t^2)(z_a z_b-1)=z_a z_b-1
\]
over a positive denominator. Thus the sign factors in (11) are unchanged by these scalar bulk masses.

The extended theorem therefore covers all twelve real boundary-fermion coefficient coordinates of the protected module, both real constant scalar bulk masses, and arbitrary positive lengths, while retaining the equal-density minimal gauge operator and the stated 24-pair content. It still leaves interior metastability, unequal gauge densities, nonconstant/noncommuting mass structures, additional fields/operators and interacting quantum effects outside its conclusion. In particular, varying a constant H-scalar bulk mass is **not** an established route around this obstruction.
