# Exact fermion determinant selects a zero-rank-lift orientation in the minimal candidate

9 September 2026. New audit, preserving every prior file. Inputs are the registered witness in `FLAVOUR_LOCALITY_CANDIDATE_2026-09-09.json`. Companion checker and result: `FLAVOUR_ORIENTATION_DETERMINANT_2026-09-09_CHECKS.py`, `_RESULT.json`; **11 checks pass**.

## 1. Result and limits

For the minimal single rank-one junction bridge, family-universal left bridge, and two positive rank-one far kinetic backgrounds, the exact one-fermion-loop potential increases strictly with both seed overlaps. Its minimum has

\[
 a=\operatorname{Tr}(C_AP_A)=0,\qquad
 b=\operatorname{Tr}(C_BP_B)=0.
\]

At that minimum \(C_AYC_B=0\), so the previously constructed mixed-scalar rank-lifting diagram vanishes. The equal-overlap witness \(a=b=1/2\) is an admitted configuration but is not dynamically selected by this minimal fermion determinant.

This conclusion uses the entire graph propagator, the exact finite exponential kinetic eigenvalue \(e^{h/M_F}\), and all powers of the junction bridge in the Gaussian determinant. It is **not** an all-orders interacting quantum theorem. Additional existing-field interactions, a changed common family symmetry, non-universal bulk data, or competing determinants can change the orientation potential. Such changes must be stated explicitly; the present result is a scoped obstruction, not a claim that the existing field inventory cannot select any useful orientation.

## 2. Which orientation variables remain

Write the rank-one right bridge as

\[
 Y=g_R|r_A\rangle\langle r_B|,\quad
 P_A=|r_A\rangle\langle r_A|,\quad P_B=|r_B\rangle\langle r_B|.
\]

The registered independent family transformations on the left/long family space and the short-right family space leave only the two overlaps \(a,b\in[0,1]\) for rank-one far projectors. Residual rotations in each null space and unphysical vector phases do not introduce another invariant in this determinant. The two far coefficients are

\[
 K_A=I+u_AC_A,\quad K_B=I+u_BC_B,\qquad
 u_A=e^{h_A/M_F}-1>0,\quad u_B=e^{h_B/M_F}-1>0.
\]

The fixed numerical witness has \(h_A=h_B=1\), \(M_F=100\), so \(u_A=u_B=e^{0.01}-1\). No expansion of this exponential is made here. The scalar rank-one directions may be rotated dynamically; their eigenvalues remain fixed in this angular calculation. The previously registered local scalar potential depends on norms and spectra and is flat in these relative orientations under its separate family symmetry.

## 3. Exact Schur reduction of the graph

The graph has massless universal bulk fermions, short length \(1/4\), long length 1, \(\theta=1\), and all other kinetic weights one. At positive Euclidean momentum \(p\), put

\[
 q=\coth(p/4),\qquad w^2=\operatorname{csch}^2(p/4).
\]

The isolated short-edge junction Green coefficient when its far kinetic eigenvalue is \(k>0\) is

\[
 f(k)=\left[q+p-\frac{w^2}{q+pk}\right]^{-1}
 =\frac{q+pk}{1+pq(k+1)+p^2k}>0.
\]

The corresponding augmented resolvent is \(if(k)\). For \(k=1+u\),

\[
 \Delta f=f(1)-f(1+u)
 =\frac{puw^2}
 {[1+2pq+p^2][1+pq(2+u)+p^2(1+u)]}>0.
\]

Thus, after contracting the short-right propagator with its seed direction,

\[
 F_B(b)=f_{B0}-b\Delta f_B>0.
\]

Use the exact long-junction coefficients from `FLAVOUR_LOCALITY_GRAPH_KERNEL_2026-09-09.md`:

\[
 Q_l=-itI+v\sigma_x,\qquad
 v=\frac{cs(1-p^2)}{c^2B^2+s^2A^2},\quad
 t=p+\frac{AB}{c^2B^2+s^2A^2},
\]

where \(c=\cos(1/2)\), \(s=\sin(1/2)\), \(A=\cosh p+p\sinh p\), and \(B=p\cosh p+\sinh p\). Retain the universal left bridge \(g_LI\) exactly. Eliminating the left short edge and then the long-left source gives the long-right junction coefficient

\[
 z(f)=\frac{t+g_L^2f}{t(t+g_L^2f)+v^2}>0.
\]

Its derivative is

\[
 \frac{dz}{df}=\frac{g_L^2v^2}{[t(t+g_L^2f)+v^2]^2}\ge0.
\]

Consequently the left far background, transmitted to the long-right source, gives

\[
 Z_A(a)=z_{A0}-a\Delta z_A,\qquad
 \Delta z_A=
 \frac{g_L^2v^2\Delta f_A}
 {[t(t+g_L^2f_{A0})+v^2][t(t+g_L^2f_{A1})+v^2]}\ge0.
\]

It is strictly positive for all \(p>0\) except the isolated reflection zero \(p=1\), assuming \(g_L>0,u_A>0\). That isolated zero cannot make the integrated angular potential flat.

Now start with \(Y=0\), keeping \(g_L\) and both far backgrounds finite. Its determinant depends on their spectra but not their relative orientations. Turning on the rank-one bridge yields the exact determinant lemma

\[
 \boxed{\mathcal R(p;a,b)=
 \frac{\det\mathcal M(p;Y,a,b)}{\det\mathcal M(p;Y=0,a,b)}
 =1+g_R^2 Z_A(a)F_B(b).}
\]

The factor has a plus sign because both uncoupled endpoint propagators carry the factor \(i\). It is positive. This formula is exact for arbitrary finite \(g_R\); it is not the first term of a bridge expansion. The checker independently modifies the actual 16-dimensional two-family source matrix, retaining all far rows and conjugate bridge entries, and verifies this ratio at several momenta and orientations, including a complex projector phase. It also verifies orientation independence of the \(Y=0\) denominator.

## 4. Strict monotonicity and endpoint selection

The absolute bridge-on/off vacuum difference can contain orientation-independent local UV terms. The finite angular quantity is its difference from \(a=b=0\):

\[
 V_F(a,b)-V_F(0,0)=
 \frac1{4\pi^2}\int_0^\infty dp\,p^3
 \log\frac{\mathcal R(p;0,0)}{\mathcal R(p;a,b)}.
\]

The weight is for one charged Dirac sector. Since \(\Delta z_A,\Delta f_B\ge0\),

\[
 \partial_a V_F=\frac1{4\pi^2}\int_0^\infty dp\,p^3
 \frac{g_R^2\Delta z_A F_B}{1+g_R^2 Z_AF_B}>0,
\]

\[
 \partial_b V_F=\frac1{4\pi^2}\int_0^\infty dp\,p^3
 \frac{g_R^2\Delta f_B Z_A}{1+g_R^2 Z_AF_B}>0.
\]

Therefore there is no interior stationary orientation and no alternative minimum with nonzero overlap in this minimal sector. The minimum is unique as a point of the overlap square, while rotations inside the null eigenspaces remain degenerate. In particular, orthogonality to both seed directions implies \(C_AY=YC_B=0\). The mixed-radial rank-lifting projection is then zero.

An argument based simply on concavity would have the wrong sign here: the fermionic potential is \(-\log\det\), and it is separately convex in each overlap. The stronger conclusion follows from the exact signs of the endpoint Schur coefficients. Separate convexity alone would not exclude an interior minimum after momentum integration with sign-changing slopes.

## 5. Numerical values and uniform perturbation margins

For \(g_L=g_R=0.1\), finite \(e^{0.01}\), and the other registered inputs, the numerical values in units \(L_0^{-4}\) are

| Quantity | Value |
|---|---:|
| \(V_F(1/2,1/2)-V_F(0,0)\) | \(4.73864609211\times10^{-7}\) |
| \(V_F(1,1)-V_F(0,0)\) | \(9.47729724909\times10^{-7}\) |
| \(V_F(1,0)-V_F(0,0)\) | \(1.86618107964\times10^{-11}\) |
| \(V_F(0,1)-V_F(0,0)\) | \(9.47711142864\times10^{-7}\) |

The two directions have very different stiffness. The left orientation must communicate through the long chirality conversion; the right orientation already affects propagation between the short far end and its right junction bridge. It is inappropriate to replace both by one assumed common angular coefficient.

The global minimum of \(\partial_aV_F\) lies at \((a,b)=(0,1)\): its integrand increases with \(a\) and decreases with \(b\). Similarly, the minimum of \(\partial_bV_F\) lies at \((1,0)\). Their numerical values are

\[
 m_A\simeq1.85820179742\times10^{-11},\qquad
 m_B\simeq9.47709970392\times10^{-7}.
\]

Independent positive interval integrations over only \(p\in[0.1,0.9]\) prove the conservative global lower bounds

\[
 \partial_aV_F>9.38799\times10^{-12},\qquad
 \partial_bV_F>5.08606\times10^{-8}.
\]

Exact binary endpoints are saved. Contributions outside the checked subinterval are analytically positive, so no tail subtraction is required for these lower bounds. Hence any continuously differentiable correction satisfying, uniformly on the overlap square,

\[
 |\partial_a\delta V|<9.38799\times10^{-12},\qquad
 |\partial_b\delta V|<5.08606\times10^{-8}
\]

cannot create an interior minimum or displace the global overlap minimum. This is a conditional perturbation bound, **not** an estimate of actual higher-loop or additional-field contributions. The small left margin makes an independently generated competition in that direction particularly relevant.

For comparison with a leading linear angular approximation, direct integration at the reference corner gives \(\partial_aV_F(0,0)\simeq1.86617833671\times10^{-11}\) and \(\partial_bV_F(0,0)\simeq9.47710050154\times10^{-7}\). These approximate coefficients must not replace the exact potential when a competing interaction moves an orientation substantially.

## 6. Full-tower convergence and scaling

For \(p\ge4\), put \(C_s=4/(1-e^{-2})^2\), \(C_v=2\cot(1/2)\). The short and long estimates imply

\[
 \Delta f\le u C_s\frac{e^{-p/2}}{p^3},\qquad
 \Delta z\le g_L^2C_v^2u C_s\frac{e^{-9p/2}}{p^7},
 \qquad f,z\le p^{-1}.
\]

They prove UV finiteness of both angular derivatives and the angular potential difference. The right derivative has a short round-trip exponential, while the left derivative has that round trip plus two long chirality reflections. The derivative tails above \(P\ge4\) satisfy

\[
 T_A(P)\le\frac{g_R^2uC_s}{4\pi^2}
 \frac{g_L^2C_v^2e^{-9P/2}}{(9/2)P^5},\qquad
 T_B(P)\le\frac{g_R^2uC_s}{4\pi^2}
 \frac{e^{-P/2}}{P/2}.
\]

Their sum bounds the angular energy tail over the unit overlap square. Above \(P=80\) it is less than \(1.44657\times10^{-24}\). Fixed-panel 32- and 64-node quadrature results agree to better than \(6.3\times10^{-23}\); that comparison is a numerical diagnostic, separate from the analytic tail and interval gradient bounds. There is no graph spectral truncation.

The exact derivative formulas also expose the perturbative scaling. They vanish when the relevant far exponential shift vanishes. The A-direction numerator contains \(g_R^2g_L^2v^2\Delta f_A\), whereas the B-direction numerator contains \(g_R^2\Delta f_B Z_A\). IR dependence in the denominators must be retained before making a uniform bridge expansion; power counting the numerators alone is not a certified global small-bridge asymptotic formula.

## 7. What would evade this result

The earlier finite mass-generating orientation witness cannot be promoted to a dynamically selected vacuum merely by retaining the same local spectral potentials and adding this one-fermion determinant. A successful successor must introduce a competing orientation dependence using admitted fields and a declared complete symmetry/action.

For example, changing from the registered separate family groups to a common family conjugation can admit local far-end invariants involving both Hermitian matrices. Changing their selected ranks can create geometric frustration between a local preferred relative orientation and the two seed overlaps. These are legitimate possibilities to investigate, but they alter the hypotheses above. Their global minima, angular Hessians, scalar spectra, and quantum counterterms require a new calculation. The present determinant formula can still serve as a precisely known contribution in such a comparison; it does not determine the competing potential or guarantee that its selected overlaps generate all observed masses.
