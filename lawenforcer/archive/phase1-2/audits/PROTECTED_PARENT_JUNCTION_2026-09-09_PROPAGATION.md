# Propagation from distant breaking data to an H-symmetric junction

9 September 2026. Analytic note for a new proposed domain. Both edges have the parent gauge group $H=(SU(4)\times Spin(5))/\mathbb Z_2$, the junction uses the selected hard diagonal H gauge weld, with no physical junction sigma, and its short/long source chiralities are uniformly L/R on the full $R=(4,4)$. The old short-far reduction is retained away from the junction; the old junction $G$ reduction is relocated to long far. Both far source projectors have the original $P_+$ L and $P_-$ R pattern. This is **not** the old graph domain. No previous vacuum calculation or massive-pole witness is imported.

The purpose is to separate two statements: a genuine parent symmetry can restrict local junction counterterms, while propagation through a finite collar still transmits independent remote symmetry-breaking data to finite-momentum observables. The calculations below are exact one-channel transfer identities. They do not specify a complete interacting regulator or select a vacuum.

## 1. Positive one-channel Euclidean response

Use a massless physical internal Dirac field on a segment of length $L>0$. At Euclidean spectral parameter $ip$, $p>0$, its transfer matrix is

\[
 T(p,L)=\begin{pmatrix}c&it\\-it&c\end{pmatrix},\qquad
 c=\cosh(pL),\quad t=\sinh(pL).
\]

Let $k_F\ge0$ be the far boundary kinetic length, with the inherited physical row $y_F-ipk_Fx_F=0$, and put $z=pk_F\ge0$. If the J and F source chiralities are the same, exact elimination gives

\[
 y_J=-ir_+(p;k_F,L)x_J,\qquad
 r_+=\frac{t+zc}{c+zt}
 =\frac{\tanh(pL)+z}{1+z\tanh(pL)}. \tag{1}
\]

For opposite source chiralities the answer is

\[
 y_J=-ir_-(p;k_F,L)x_J,\qquad
 r_-=\frac{c+zt}{t+zc}=r_+^{-1}. \tag{2}
\]

These signs use $x=L,y=\epsilon R$ for a left source and $x=R,y=-\epsilon L$ for a right source, with outward endpoint signs $\epsilon_J=-1,\epsilon_F=+1$. The two right-source sign changes must not be replaced by the older nonphysical Euclidean convention.

Every numerator and denominator in (1)–(2) is strictly positive at $p>0$, even at $k_F=0$. There are no Euclidean response poles in this domain. With a positive local junction kinetic length $k_J$, the resulting diagonal physical J kernel is

\[
 -i\alpha(p),\qquad \alpha=pk_J+r_\pm>0. \tag{3}
\]

For reference, the actual scalar caps $D$ in $Nx_J+Dy_J=0$ are

| J/F source chirality | $N$ | $D$ |
|---|---|---|
| L/L | (-i(t+zc)) | (-(c+zt)) |
| R/R | (-i(t+zc)) | (-(c+zt)) |
| L/R | (-(c+zt)) | (i(t+zc)) |
| R/L | (c+zt) | (-i(t+zc)) |

Thus (1)–(2) retain the cap's role in the full characteristic even though its determinant is not part of the reduced response $r$.

## 2. The remote difference is exponentially small at high momentum

For the same-chirality response, write

\[
 w=e^{-2pL}\frac{1-z}{1+z},\qquad
 r_+=\frac{1-w}{1+w},\qquad r_-=\frac{1+w}{1-w}. \tag{4}
\]

The reflected far coefficient has magnitude at most one, so $|w|\le e^{-2pL}<1$. In particular

\[
 \tanh(pL)\le r_\pm\le\coth(pL).
\]

For two arbitrary nonnegative far loads,

\[
 r_+(z_1)-r_+(z_2)
 =\frac{(z_1-z_2)\operatorname{sech}^2(pL)}
        {[1+z_1\tanh(pL)][1+z_2\tanh(pL)]}. \tag{5}
\]

Either chirality choice therefore satisfies the uniform estimate

\[
 |r_\pm(z_1)-r_\pm(z_2)|
 \le \coth(pL)-\tanh(pL)
 =\frac{2}{\sinh(2pL)}
 =\frac{4e^{-2pL}}{1-e^{-4pL}}. \tag{6}
\]

The derivative with respect to a kinetic length is explicitly

\[
 \frac{\partial r_+}{\partial k_F}
 =\frac{p\operatorname{sech}^2(pL)}{[1+pk_F\tanh(pL)]^2}>0,
 \qquad
 \frac{\partial r_-}{\partial k_F}
 =-\frac{1}{r_+^2}\frac{\partial r_+}{\partial k_F}<0. \tag{7}
\]

Consequently remote data produce a finite, momentum-dependent change of this J response while becoming exponentially invisible in its ultraviolet asymptotics. This is the elementary propagation mechanism behind separating local protection from remote physical splittings.

**Scope of the bound.** Equation (6) is a response estimate, not a bound on an arbitrary full-vacuum-energy difference. Changing $k_F$ also changes its cap (c+zt) or (t+zc), whose large-$p$ logarithm contains far-local terms. Those caps stay in the complete determinant. Their cancellation is available in a suitable comparison that preserves the far-local spectra, such as a unitary orientation comparison; it is not automatic when the far kinetic coefficients themselves change. Nor does (6) calculate every multiloop graph or eliminate its local subdivergences.

## 3. Matrix projectors and the actual protected junction

For scalar bulk propagation and commuting positive far kinetics/source-chirality projectors, apply (1) on the same-chirality subspace and (2) on its complement. An equivalent matrix formula is

\[
 \mathcal R=(I-\mathcal W)(I+\mathcal W)^{-1},\qquad
 \mathcal W=e^{-2pL}S(I-pK_F)(I+pK_F)^{-1}, \tag{8}
\]

where $S=+I$ on same-chirality directions and $S=-I$ on opposite ones. The premise $[S,K_F]=0$ is the ordinary Lorentz-compatible far source decomposition; arbitrary forbidden L/R kinetic mixing is not introduced. The matrix is positive Hermitian and obeys

\[
 \tanh(pL)I\le\mathcal R\le\coth(pL)I.
\]

Transport from the far reduction to the junction conjugates this matrix by the actual Wilson transport and source frame. Its eigenvalues and bounds remain the same, while its orientation relative to the other edge can matter in the coupled determinant. The transported expression is covariant under local H at J because the transport and remote data transform together. It is a generated graph-nonlocal response, not a new bare H-breaking local J coefficient.

In the proposed domain, at the aligned reference with identity relative transport,

\[
 \mathcal R_s=r_{s,+}P_+ +r_{s,-}P_-,\qquad
 \mathcal R_l=r_{l,-}P_+ +r_{l,+}P_- . \tag{9}
\]

The opposite assignment on the long edge follows from its uniform R junction source. It is essential; transplanting the old mixed J projectors would change this construction back into a different domain.

## 4. Remote up kinetics retain an independent finite-momentum response

A far kinetic coefficient $k_{F,u}$ supported by the relocated long-far G reduction is permitted there. It can differ from $k_{F,d}$, despite the H-universal local J coefficient. At the aligned reference, the right-handed up support belongs to $P_-$, so its long J and F source chiralities are both R and it uses $r_{l,+}$.

For a nonzero scalar common bridge $\lambda$, the two-source J kernel for one aligned channel is

\[
 \mathcal J=\begin{pmatrix}-i\alpha_s&\lambda\\
                         \bar\lambda&-i\alpha_l\end{pmatrix},
 \qquad \det\mathcal J=-[\alpha_s\alpha_l+|\lambda|^2]. \tag{10}
\]

The inverse long-source block, after dropping its fixed overall factor (i), is

\[
 G_l(p)=\left[\alpha_l+\frac{|\lambda|^2}{\alpha_s}\right]^{-1}>0.
\]

Holding the other local and far coefficients fixed,

\[
 \frac{\partial G_l}{\partial k_{F,u}}
 =-G_l^2\frac{\partial r_{l,+}}{\partial k_{F,u}}<0
 \quad(p>0). \tag{11}
\]

Thus the universal local core does not fix this finite-momentum boundary response. This is an exact new-domain statement, not a reuse of the old mass-ratio witness. A changed response alone need not imply a changed pole set, since residues also matter; the separate spectral argument below supplies a pole statement under its explicit premises.

## 5. Exact chiral zero modes at the aligned reference

At zero four-dimensional spectral parameter and zero bulk mass, both L and R are constant on each edge. Far kinetic coefficients multiply the spectral parameter and drop out of their natural rows. The uniform J conditions at zero momentum are

\[
 -R_s+\lambda R_l=0,\qquad L_l+\bar\lambda L_s=0. \tag{12}
\]

On $P_+$, both far sources are L, hence their complementary R traces vanish. Equation (12) leaves one left-handed zero mode per internal $P_+$ direction, with

\[
 R_s=R_l=0,\qquad L_l=-\bar\lambda L_s.
\]

On $P_-$, both far sources are R, leaving one right-handed zero mode per internal direction:

\[
 L_s=L_l=0,\qquad R_s=\lambda R_l.
\]

There are eight left-handed and eight right-handed internal components per family, namely the expected $q,\ell$ and (u,d,e,N) supports. This count holds for finite $\lambda$, including zero, at the aligned reference. It counts chiral fields, not extra Dirac copies or independent boundary species. Their positive norms follow from positive bulk lengths and boundary kinetics. The statement does not assert that a generic transported configuration has these same zero modes or that the aligned point is a stable vacuum.

The cap matters here. A same-chirality cap tends to a nonzero constant as $p\to0$, whereas an opposite-chirality cap is proportional to $p(L+k_F)$. In each aligned channel one edge has each type. The finite reduced product $\alpha_s\alpha_l+|\lambda|^2$ does not remove that zero of the **complete** characteristic. A calculation dropping the caps would miss the chiral zero modes.

## 6. Positive poles can still move when a far kinetic length changes

The inherited positive augmented-fermion formulation permits the eigenproblem to be written on a fixed trace domain as

\[
 A\psi=m\,\mathbb W(k_{F,u})\psi, \tag{13}
\]

where $A$ contains the bulk first-order differential expression, bridge and natural source terms, while $\mathbb W$ is the positive bulk-plus-boundary kinetic weight. Here the geometry, source projections, bridge and bulk data are fixed; only the named positive boundary kinetic length changes. This fixed-domain selfadjoint-pencil formulation, rather than a change of boundary row with a silently fixed norm, is the premise of the following variation formula.

For a simple real eigenvalue in one charge/channel, normalize $\langle\psi,\mathbb W\psi\rangle=1$. Differentiating (13), using selfadjointness to cancel the eigenvector derivative, gives

\[
 \frac{dm}{dk_{F,u}}=-m\,\|x_{F,u}\|^2. \tag{14}
\]

With arbitrary normalization, divide the right-hand side by $\|\psi\|_{\mathbb W}^2$. For a degeneracy, use the corresponding Hermitian boundary-overlap matrix on its eigenspace; in particular a preserved family identity does not split the family degeneracy itself.

For a nonzero bridge in the isolated aligned channel, the far trace cannot vanish for a nontrivial eigenfunction. If it did, the natural far row would also set the complementary trace to zero. The first-order ODE would then make that entire edge vanish. At J its other natural row and nonzero bridge force the other source and complementary trace to vanish too, so the other edge vanishes. Therefore positive simple poles in that channel strictly decrease when its far kinetic length increases. Zero eigenvalues remain zero, consistent with section 5.

Equation (14) establishes residual spectral freedom within this proposed domain, conditional on its positive selfadjoint realization. It does not give physical interacting pole corrections, certify a coupled vacuum, or decide which positive tower should be identified with an observed particle.

## 7. A related finite connector identity, kept separate from the model

There is also an exact two-port identity for one massless segment of length (d). Choose endpoint sources $x_0=L(0)$, $x_d=R(d)$ and complementary traces $y_0=-R(0)$, $y_d=-L(d)$. Solving the same transfer problem gives

\[
 \begin{pmatrix}y_0\\y_d\end{pmatrix}
 =\begin{pmatrix}-i\tanh(pd)&-\operatorname{sech}(pd)\\
                 -\operatorname{sech}(pd)&-i\tanh(pd)\end{pmatrix}
   \begin{pmatrix}x_0\\x_d\end{pmatrix}. \tag{15}
\]

Writing the diagonal as (-ip,k(p)) identifies

\[
 k(p)=\tanh(pd)/p,\qquad b(p)=\operatorname{sech}(pd),\qquad
 [pk(p)]^2+b(p)^2=1. \tag{16}
\]

A constant endpoint phase can change the bridge sign. At small momentum, $k=d-p^2d^3/3+\cdots$ and $b=1-p^2d^2/2+\cdots$. These are generated momentum-dependent kernels, not equality of two independently allowed local operators at every derivative order. The source-elimination cap (cosh(pd)) must accompany this kernel in a full spectral determinant; the cap zeros and the corresponding kernel poles after timelike continuation cannot be discarded.

Implementing this connector as the physical origin of a junction coefficient would require specifying its field content, gauge transport, endpoints and domains. It is not automatically an extra component of the present proposed graph, and no determinant or vacuum contribution from it has been added here.
