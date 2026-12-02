# Actual graph locality kernel for a two-family radiative rank lift

9 September 2026. New construction and independent calculation. Old Card, canon, manuscript, and previous audit files are unchanged. Inputs are fixed by `FLAVOUR_LOCALITY_CANDIDATE_2026-09-09.json`; no experimental observable enters this calculation. Reproduce with `FLAVOUR_LOCALITY_GRAPH_KERNEL_2026-09-09_CHECKS.py`; its result file contains **11 passing checks**.

## 1. Concrete result

For the registered rank-one junction bridge and existing short-far kinetic scalar fields, the actual full graph propagator gives a nonzero chirality-changing loop coefficient. In units \(L_0=1\), the coefficient linear in \(\kappa=0.01\), before the family projection and external normalization, is

\[
 I=\frac1{32\pi^2}\int_0^\infty dp\,p^5
 \frac{-0.04}{(p^2+1)^2}\,G_{LR}^{F_sF_s}(p)
 \simeq 7.105506305\times10^{-10}.
\]

An independent real interval calculation, with an analytic infinite-tail bound, proves the coarser statement \(I>5.14085\times10^{-10}>0\). The many-digit numerical estimate is not presented as a directed enclosure of the whole integral.

The registered family projection is \(1/4\). Including the actual external zero-mode norms and \(M_F=100\), the magnitude of the resulting leading projected mass coefficient is

\[
 |\delta m_{22}|\simeq 7.844694894\times10^{-15}\,L_0^{-1}.
\]

This is a nonzero coefficient in a controlled formal expansion, linear in \(\kappa\) and leading in \(M_F^{-2}\), at an admitted fixed relative orientation. It is not a selected orientation, a full loop-corrected physical mass, or a prediction of an observed hierarchy. The overall sign of the mass insertion depends on the convention relating the Euclidean inverse kernel to the self-energy; the nonzero singular mass coefficient and rank conclusion do not.

## 2. Actual support and chirality

`FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md`, sections 4–5, fixes the short multiplets \(\Psi_L\sim(4,2,1)\), \(\Psi_R\sim(4,1,2)\) under the full short Pati–Salam group. Both are five-dimensional Dirac multiplets with different four-dimensional source polarizations. The two Hermitian kinetic coefficient fields \(H_{F_s,L},H_{F_s,R}\) are already present at the **same short far vertex** \(F_s\). They are not two separated scalar locations, and no new field is introduced here.

At \(F_s\), their kinetic insertions are allowed singlets. A direct local chirality-changing \(\overline\Psi_L\Psi_R\) term would require a \((1,2,2)\) intertwiner, which these family matrices do not supply. The far-end full PS reduction must therefore be retained in deciding which local counterterms are allowed. Replacing it by a charged-component SM boundary would change the locality argument.

The registered junction left bridge is \(gI\), the right bridge is \(gP_3\), \(g=0.1\), with universal zero bulk masses. The short and long lengths are \(1/4,1\), all leading kinetic weights are one, and the original long Wilson angle is \(\theta=1\). The same-family scalar mass form factor on the massive family is computed exactly below; the other families do not acquire a tree mass from an invertible kinetic normalization. The external light family is \(e_2\); \(e_1\) is a spectator.

The fermion joining an \(F_s,L\) vertex to an \(F_s,R\) vertex must travel down the short edge to the junction, communicate through the long sector's Wilson-dependent reflection, and return. The mass-changing route contains the long-edge round trip as well as both short traversals. Its exponential length is therefore \(2\ell_s+2\ell_l=5/2\), not merely \(2\ell_s\). The explicit result establishes this stronger suppression rather than assuming it from a drawing.

## 3. Full-tower endpoint Green function

Use the physical transfer convention of `PHOTON_FERMION_MATCHING_2026-09-08_CHECKS.py`, with physical spectral parameter \(\lambda=ip\). For a massless short edge, the polarized transfer is

\[
 T_s(ip)=\begin{pmatrix}\cosh(p\ell_s)&-i\sinh(p\ell_s)\\
 -i\sinh(p\ell_s)&-\cosh(p\ell_s)\end{pmatrix}.
\]

The endpoint Dirichlet-to-Neumann operator, including both augmented kinetic weights, has diagonal entries \(-i[\coth(p\ell_s)+p]\) and cross entries \(i\operatorname{csch}(p\ell_s)\). These are the natural source rows of the existing graph realization; no separate boundary fermion species or normalization is added.

For the long edge define

\[
 c=\cos(1/2),\quad s=\sin(1/2),\quad
 A=\cosh p+p\sinh p,\quad B=p\cosh p+\sinh p,
 \quad D=c^2B^2+s^2A^2,
\]

\[
 v=\frac{cs(1-p^2)}{D},\qquad t=p+\frac{AB}{D}.
\]

After its actual far kinetic row is eliminated, the long-junction inverse kernel is

\[
 Q_l=-itI+v\sigma_x.
\]

The term \(p\) in \(t\) is the junction kinetic weight. The exact identity \(A^2-B^2=1-p^2\) gives the chirality-changing numerator. In particular, \(v(1)=0\): the physical Robin reflection changes sign there. This zero is retained by the calculation and is a useful negative control against an invented positive propagation ansatz.

On the active massive family the two bridge strengths are equal to \(g\). Put

\[
 a=\coth(p/4)+p,\quad b^2=\operatorname{csch}^2(p/4),\quad
 r=a^2-b^2=1+2p\coth(p/4)+p^2.
\]

Eliminating the long junction, and then the short junction, gives

\[
 Q_J=-iaI-g^2Q_l^{-1},\qquad
 Q_F=-iaI+b^2Q_J^{-1},\qquad G_F=Q_F^{-1}.
\]

This is the far trace of the augmented resolvent. Diagonalizing \(\sigma_x\), the two eigenvalues are

\[
 G_\eta=\frac{-ia(-it+\eta v)-g^2}
 {-r(-it+\eta v)+iag^2},\quad \eta=\pm1.
\]

Their difference gives the real chirality-changing coefficient

\[
 \boxed{G_{LR}^{F_sF_s}(p)=
 -\frac{g^2v b^2}{r^2v^2+(rt+ag^2)^2}.}
\]

It is negative for \(0<p<1\), zero at one, and positive for \(p>1\). The exact zero-momentum limit is

\[
 G_{LR}^{F_sF_s}(0)=-\frac{\cot(1/2)}{g^2}\simeq-183.0487722.
\]

This nonzero Dirac chirality coefficient is not a vector \(\slashed p/p^2\) propagator being misidentified as a mass. The complete family Green function also includes massless-family vector components; those do not replace the massive-family scalar coefficient used in the projected loop.

An independent transcription check forces each short-far source row of the unreduced 8-dimensional physical matching matrix, solves all eight source coordinates, and reconstructs the far traces. At seven Euclidean momenta from 0.001 through 12 it agrees with the closed formula to less than \(8\times10^{-53}\) at the chosen arithmetic precision. The 8-dimensional matrix counts endpoint data; its transfer functions retain every graph eigenmode. There is no KK truncation in this result.

## 4. Scalar insertion and external physical normalization

The scalar construction supplies canonical radial fields with \(h_A=h_B=1\), diagonal squared masses one, and mixed squared mass \(\mu_{AB}^2=4\kappa h_Ah_B=0.04\). To first order in \(\kappa\), their mixed propagator is

\[
 D_{AB}^{(1)}(p)=-\frac{0.04}{(p^2+1)^2}.
\]

The leading far kinetic derivatives are \(K'_A=C_A/M_F\), \(K'_B=C_B/M_F\), since \(K=e^{\Phi/M_F}\). The background \(\Phi\) is nonzero: the universal \(K=I\) graph here is the **leading term** of the inverse-\(M_F\) expansion, not the exact exponential at that background. Static corrections begin at relative order \(h/M_F\). The scalar audit is responsible for the radial potential and complete vertex bookkeeping; this calculation evaluates its specified two-vertex graph kernel.

The symmetrized kinetic vertex between momenta \(k,p\) carries \((\slashed k+\slashed p)/2\). At zero external momentum each supplies \(\slashed p/2\); the two insertions on the chirality-changing propagator give \(p^2/4\), up to the overall self-energy convention. The four-dimensional radial measure is \(p^3dp/(8\pi^2)\), giving the displayed \(p^5/(32\pi^2)\). There is no additional weak or colour multiplicity for a fixed charged external state. Extra sectors of the full action are not counted by multiplying this result.

The registered projectors are

\[
 C_A=C_B=uu^\dagger,\quad u=(e_2+e_3)/\sqrt2,
 \quad e_2^\dagger C_AP_3C_Be_2=\tfrac14.
\]

At tree level, each null-family short zero profile is constant, but the left profile has a nonzero long-edge component because its universal junction bridge remains active. The correct augmented norms are

\[
 Z_R=\ell_s+K_J+K_F=\frac94,
 \quad Z_L=\frac94+g^2\frac{s^2+2}{c^2}
 =2.2789533923122857\ldots .
\]

The second term follows by differentiating \(Q_l^{-1}\) at zero momentum, where \(v(0)=c/s\) and \(t'(0)=1+2/s^2\). It is also checked independently against the small-momentum diagonal far inverse kernel with the external-family right bridge set to zero. Omitting this term would normalize a different external state.

Consequently

\[
 \delta m_{22}=\text{(convention sign)}\,
 \frac{I}{4M_F^2\sqrt{Z_LZ_R}}.
\]

A nonzero projection onto both tree null spaces lifts the active rank at first order in the correction. In the two-dimensional active family space,
\(\det(P_3+zC_AP_3C_B)=z/4\). This is a genuine new mass direction when added to the seed, while tree canonical mixing alone is rank preserving. Nothing in this two-family witness generates the spectator family's mass.

## 5. UV convergence, quantitative tail and a certified nonzero integral

The UV bound is analytic. For \(p\ge4\), using \(c>s>0\),

\[
 |v|\le2\cot(1/2)e^{-2p},\quad t\ge p,\quad r\ge p^2,
 \quad b^2\le\frac{4e^{-p/2}}{(1-e^{-2})^2}.
\]

The closed kernel therefore obeys

\[
 |G_{LR}^{F_sF_s}(p)|\le
 C_*\frac{e^{-5p/2}}{p^6},\qquad
 C_* =\frac{8g^2\cot(1/2)}{(1-e^{-2})^2}<0.195868.
\]

Since \(|D_{AB}^{(1)}|\le0.04/p^4\), for any \(P\ge4\) the absolute integral tail is bounded by

\[
 T(P)=\frac{0.04C_*}{32\pi^2}\frac{e^{-5P/2}}{(5/2)P^5}.
\]

Numerically \(T(4)<4.39934\times10^{-13}\) and \(T(16)<4.02025\times10^{-29}\). The IR is regular: the chirality Green has a finite limit and the integrand is \(O(p^5)\). No UV or IR subtraction is required for this specific mixed graph diagram.

The directed nonzero test uses real interval arithmetic at 40 decimal digits. It integrates interval boxes of width 0.01 over the positive subinterval \([0.1,0.9]\) and the negative interval \([1,4]\), then subtracts the analytic absolute tail \(T(4)\). The omitted ranges \((0,0.1)\) and \((0.9,1)\) are known to be positive. The resulting rigorous lower bound is greater than \(5.14085\times10^{-10}\). All exact binary interval endpoints are saved in the result. This proves nonvanishing despite the physical sign change at \(p=1\).

Separately, 32- and 64-node Gauss–Legendre rules on a fixed set of panels through \(p=16\) give the reported estimate; their difference is below \(1.9\times10^{-26}\). That difference is a quadrature diagnostic, distinct from the interval proof and analytic tail. Keeping the exact mixed covariance \(-0.04/[(p^2+1)^2-0.0016]\) yields \(7.114044013\times10^{-10}\), a relative shift of 0.00120156. This is an optional higher-order-in-\(\kappa\) comparison, not part of the primary linear coefficient or a bound on all higher corrections.

## 6. What locality establishes, and what remains open

The two scalar vertices are coincident in the internal graph, but the chirality-changing fermion route is not local there. The exact exponential bound shows that this diagram cannot demand a divergent local far-end LR mass counterterm. The registered restriction to a graph-local bare flavour action and counterterm class is essential. If arbitrary independent finite nonlocal flavour operators are admitted, their coefficients are additional matching data and this loop contribution alone is not a mass prediction.

At a junction where only one aligned rank-one chiral bridge breaks family symmetry, local functions of that bridge preserve its null family subspace. At the far end the other orientation tensors exist, but the full PS source representations exclude the local LR mass. The calculation demonstrates a finite communication channel between these local restrictions. It does not by itself prove an all-orders quantum protection theorem: subdivergences, the complete allowed local operator basis, regulator symmetries, scalar tadpole prescription, and higher-order graph diagrams still need consistent treatment.

Most importantly, the relative orientation \(u\) is an admissible witness, not the solution of the combined graph effective potential. An orientation minimizing the total action could remove or change this projection. The result proves that the existing fields and actual graph can support a nonzero finite radiative rank-lifting coefficient. It does not establish that the physical vacuum selects it, that its small size survives every admitted finite matching term, or that all observed masses and mixing angles follow.
