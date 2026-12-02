# Exact fermion determinant for a branched far cap

9 September 2026. Analytic construction for a transparent massless full-H core of length T, followed at its actual long-far G root by N identical G-only Dirac branches of length \(\delta>0\). The intended benchmark is \(T=5/4\). The branch source identifications and flux sum are part of the physical domain. No free seam coefficient or primitive angular potential is inserted. No numerical vacuum scan is performed.

**Result.** On each plus/minus internal pair, let
\[
 S=\sinh(pT),\quad C=\cosh(pT),\quad
 S_\delta=\sinh(p\delta),\quad C_\delta=\cosh(p\delta),
 \quad x=\sin^2(\theta/2).
\]
The exact source load is
\[
 z=N\tanh(p\delta).
\]
The full physical characteristic, including all branch caps, is
\[
 \boxed{\;
 {\cal D}_{N,\delta}(p,x)=
 C_\delta^{\,2N-2}
 \left\{(S C_\delta+N C S_\delta)^2
              +(C_\delta^2-N^2S_\delta^2)x\right\}.
 \;}                                                        \tag{1}
\]
The prefactor is the complete determinant of the \(N-1\) orthogonal branch combinations for both internal channels. It is angle independent, not absent. For N=1, (1) is exactly \(\sinh^2[p(T+\delta)]+x\).

For every integer \(N>1\), varying the positive branch length produces exactly one equality of fermion endpoint energies. At that length strict fermion convexity forces an interior fermion minimum. A full gauge-plus-fermion statement additionally requires the actual branched gauge operator; the old gauge domain cannot be assumed unchanged.

## 1. Geometric fields and the source-preserving vertex

The H core ends at its physical G reduction. Every branch carries ordinary positive-norm Dirac fields in the decomposition of the source representation under G; it does not carry independent H-coset gauge degrees of freedom. The branches have equal canonical normal kinetic weights and no scalar Dirac masses in this construction. Three common families can be retained as in the core.

Orient the core from its short far endpoint towards the G root, and orient every branch from that root towards its leaf. Write \(v=i\Psi_R\) for the real Euclidean right amplitude. At the G root, impose for the physical plus sector
\[
 L_j=L_{\rm core}\quad(j=1,\ldots,N),\qquad
 v_{\rm core}=\sum_{j=1}^N v_j.
\]
For the physical minus sector, impose instead
\[
 v_j=v_{\rm core}\quad(j=1,\ldots,N),\qquad
 L_{\rm core}=\sum_{j=1}^N L_j.                       \tag{2}
\]
The displayed signs follow the one incoming core and N outgoing branch orientations. Equivalently, the complementary conormals sum to zero when every coordinate is oriented outward from the root.

At each branch leaf retain the same selected source chirality as at the root: plus L is free with complementary v zero; minus v is free with complementary L zero. These leaf conditions are essential to the result. The short-core far endpoint retains the original mixed \(P_+L/P_-R\) selection.

The identifications act within representations of the actual G at the root. The Wilson rotation specifies that G frame relative to the short-core frame. Equal branch profiles across inequivalent G representations are a common geometric specification, not a consequence of G symmetry alone.

## 2. Green form and maximality of the coupled domain

For this domain check use the physical chiral trace R, before the Euclidean rephasing \(v=iR\). For two test fields, the root contribution to the normal Dirac Green form, up to one fixed conventional factor, is
\[
 \Omega_{\rm root}
 =\Omega_{\rm core,end}-\sum_j\Omega_{j,\rm start},
 \qquad
 \Omega(L,R;\widetilde L,\widetilde R)
   =L^\dagger\widetilde R-R^\dagger\widetilde L.        \tag{3}
\]
In the plus sector, substitution of common L gives
\[
 \Omega_{\rm root}
 =L^\dagger\left(\widetilde R_{\rm core}
                    -\sum_j\widetilde R_j\right)
  -\left(R_{\rm core}-\sum_jR_j\right)^\dagger
                    \widetilde L=0.
\]
The minus sector has the same cancellation with L and R exchanged. The common phase \(v=iR\) preserves the source equalities and flux sums when the Euclidean transfer equations are used later. The orthogonal plus/minus projectors do not produce cross terms. Each leaf condition likewise annihilates its endpoint form.

This is a maximal condition. For one internal channel there are \(2(N+1)\) root traces. The N independent source-continuity conditions and one complementary flux condition impose exactly \(N+1\) independent constraints. Their annihilating subspace therefore has half the trace dimension and is maximal isotropic. Conversely, independent variations of the common source and the unconstrained complementary branch traces force an adjoint vector to obey the same constraints. With the fixed complementary leaf conditions, the normal domain is self-adjoint in the positive sum of interval norms.

No separate point kinetic norm is introduced. The branches are actual intervals in the Hilbert space, and eliminating them for a determinant does not erase their states. Unequal branch weights would require the corresponding weighted canonical identifications; those are not silently substituted for (2).

## 3. Exact source load from each physical leaf condition

The massless branch transfer is
\[
 \begin{pmatrix}L(\delta)\\v(\delta)\end{pmatrix}
 =
 \begin{pmatrix}C_\delta&S_\delta\\S_\delta&C_\delta\end{pmatrix}
 \begin{pmatrix}L(0)\\v(0)\end{pmatrix}.
\]
For a plus branch, \(v(\delta)=0\) gives
\(v(0)=-\tanh(p\delta)L(0)\). For a minus branch,
\(L(\delta)=0\) gives
\(L(0)=-\tanh(p\delta)v(0)\).
The source-continuity and flux equations (2) consequently give at the core end
\[
 L_-+zv_-=0,\qquad v_++zL_+=0,\qquad
 z=N\tanh(p\delta).                                  \tag{4}
\]
Thus the exact induced kinetic notation is
\[
 K(p^2)=\frac{N\tanh(p\delta)}p.
\]
Its entire momentum dependence is derived from the physical branches. Treating only \(K(0)=N\delta\) as an arbitrary constant at all p changes the model.

## 4. Full finite-N amplitude matrix and all caps

At the short-core endpoint write
\[
 L(0)=Ue_+,\qquad v(0)=Ve_-.
\]
Let \(s_\theta=\sin(\theta/2)\), \(c_\theta=\cos(\theta/2)\). In the rotated long-root frame, package the selected source traces in the order (minus v, plus L) and their complementary traces in the order (minus L, plus v):
\[
 q=Q_\theta\binom UV,\qquad f=P_\theta\binom UV,
\]
where
\[
 Q_\theta=
 \begin{pmatrix}-s_\theta S&c_\theta C\\
                 c_\theta C&s_\theta S\end{pmatrix},
 \qquad
 P_\theta=
 \begin{pmatrix}-s_\theta C&c_\theta S\\
                 c_\theta S&s_\theta C\end{pmatrix}.  \tag{5}
\]
Each branch has its two selected amplitudes \(q_j\) and two complementary amplitudes \(f_j\). The complete physical equations are
\[
 P_\theta\binom UV-\sum_j f_j=0,\qquad
 q_j-Q_\theta\binom UV=0,\qquad
 S_\delta q_j+C_\delta f_j=0.                         \tag{6}
\]
This is a square \(4N+2\) amplitude system before any branch elimination. In the ordered variables
\((U,V,q_1,f_1,\ldots,q_N,f_N)\), the branch diagonal block is
\[
 H_\delta=
 \begin{pmatrix}I_2&0\\S_\delta I_2&C_\delta I_2\end{pmatrix},
 \qquad\det H_\delta=C_\delta^2.
\]
The root row has block \((0,-I_2)\) on each branch; the corresponding branch-to-core block is \((-Q_\theta,0)^T\). Exact Schur elimination therefore gives
\[
 \det{\cal M}_{4N+2}
 =C_\delta^{2N}\det(P_\theta+zQ_\theta).               \tag{7}
\]
No large-N or numerical approximation is involved.

The reduced 2 by 2 determinant is
\[
 \det(P_\theta+zQ_\theta)
 =-\left[(S+zC)^2+(1-z^2)x\right].                   \tag{8}
\]
Fixing the overall characteristic sign once, the full determinant is
\[
 C_\delta^{2N}\left[(S+zC)^2+(1-z^2)x\right],
\]
which is exactly (1) after substituting \(z=N S_\delta/C_\delta\). The result is an entire combination of the physical transfer entries; the apparent reduced poles at \(C_\delta=0\) have been resolved.

For an angular ratio at \(p>0\), all caps are positive and angle independent:
\[
 \frac{{\cal D}_{N,\delta}(p,x)}
      {{\cal D}_{N,\delta}(p,x_r)}
 =
 \frac{(S+zC)^2+(1-z^2)x}
      {(S+zC)^2+(1-z^2)x_r}.                         \tag{9}
\]
The two positive endpoint values are
\[
 A=(S+zC)^2,\qquad B=(C+zS)^2;
\]
their difference is \(B-A=1-z^2\). Thus a negative slope does not imply a Euclidean zero or a negative-norm state.

Equations (6)–(8) supply a direct finite-N comparison target for a registered checker: construct the full \(4N+2\) matrix, its \(2N+2\) version after source-continuity elimination, and the final 2 by 2 matrix, keeping their stated determinant factors. The block proof establishes the identity for every integer \(N\ge1\); no finite sample is needed for the analytic conclusion.

## 5. Symmetric branch combination, orthogonal modes and exact poles

Choose an orthogonal branch basis whose first vector is
\((1,\ldots,1)/\sqrt N\). For each internal channel,
\[
 q_{\rm sym}=\sqrt N\,q,\qquad q_{\rm orth}=0,
 \qquad f_{\rm core}=\sqrt N\,f_{\rm sym}.
\]
The symmetric branch leaf equation is
\[
 S_\delta\sqrt N\,q+C_\delta f_{\rm sym}=0,
\]
giving the load N in (4). Every orthogonal combination obeys
\(q_{\rm orth}=0\) and \(C_\delta f_{\rm orth}=0\).
There are \(N-1\) such combinations for each of the two internal channels. Their determinant is exactly
\(C_\delta^{2N-2}\), the prefactor in (1).

For timelike mass m these orthogonal branches have the half-integer normal poles
\[
 M_n=\frac{(n+\tfrac12)\pi}{\delta},\qquad n=0,1,\ldots,
\]
independent of the Wilson angle. Generically their multiplicity in the normal characteristic per internal pair is \(2(N-1)\). If a symmetric-sector pole coincides with one of these values, its extra multiplicity must be read from the complete matrix or (1); no cap division is valid there.

The symmetric-sector entire timelike characteristic is
\[
 \begin{split}
 {\cal B}_{N,\delta}(im,x)
 ={}&x[\cos^2(m\delta)+N^2\sin^2(m\delta)]\\
    &-[\sin(mT)\cos(m\delta)
                  +N\cos(mT)\sin(m\delta)]^2.
 \end{split}                                         \tag{10}
\]
Together with the orthogonal factor \(\cos^{2N-2}(m\delta)\), this is the full normal characteristic. For N=1 it reduces to \(x-\sin^2[m(T+\delta)]\), a useful exact complete-interval check.

The load has the positive spectral representation
\[
 K(p^2)
 =\sum_{n=0}^\infty
       \frac{\mu_n^2}{p^2+M_n^2},\qquad
 \mu_n^2=\frac{2N}{\delta},\qquad
 M_n=\frac{(2n+1)\pi}{2\delta}.                        \tag{11}
\]
This follows from the Neumann-to-Dirichlet endpoint Green function of one collar and the sum of its N identical responses. Equivalently, the symmetric branch mode has source overlap \(\sqrt N\) times the single-branch overlap. The orthogonal branch modes remain in the full Hilbert space but have zero source overlap.

The dimensionless residue-to-mass ratios are fixed:
\[
 \gamma_n=\frac{\mu_n^2}{M_n}
          =\frac{4N}{(2n+1)\pi}.                     \tag{12}
\]
For N=1 all \(\gamma_n<2\), as in the unbranched geometric collar. For N=2 already the first ratio is \(8/\pi>2\). This enhancement follows from the integer branch count and the physical flux sum, not an independently fitted boundary residue.

## 6. Zero modes and angular multiplicity

At small p,
\[
 {\cal D}_{N,\delta}(p,x)
 =x+p^2(T+N\delta)^2+O(p^2x)+O(p^4).                 \tag{13}
\]
At alignment there are exactly the two inherited opposite-chirality zero amplitudes per internal pair. Their constant canonical profiles obey source continuity across all branches, and their positive kinetic norms include \(T+N\delta\). There are no independent zero amplitudes in the orthogonal branch sectors: one chirality is fixed to zero at their root and the complementary one at their leaf.

For every \(x>0\), including x=1, (13) is nonzero at p=0. Thus branching introduces no extra massless mirror states in this construction. The two aligned chiral modes generally have different residual-group representations. They supply one Dirac pair's worth of determinant degrees of freedom; the aligned gauge content remains chiral.

Per internal pair the full Dirac angular contribution is
\[
 \Delta V_{\rm pair}
 =-\frac1{4\pi^2}\int_0^\infty dp\,p^3
                 \log\frac{{\cal D}_{N,\delta}(p,x)}
                                {{\cal D}_{N,\delta}(p,x_r)}.
                                                               \tag{14}
\]
Three families have eight such internal pairs each, giving 24 copies for common support data. No additional factor of N is applied to the angular logarithm. The orthogonal branch towers cancel from the ratio because they are angle independent; the full symmetric-sector tower is already contained in (1). Ordinary physical Pauli-spin counting is included in (14), with no extra Nambu or Majorana multiplier.

## 7. Exact fermion sign change and a unique endpoint balance

For one common branched cap, the endpoint ratio is
\[
 R(p;N,\delta)=\left(\frac{C+zS}{S+zC}\right)^2.
\]
It decreases strictly with z because \(C^2-S^2=1\). In particular
\[
 \tanh^2(pT)\le R\le\coth^2(pT),                       \tag{15}
\]
uniformly in N and positive \(\delta\). This controls the ultraviolet tail and the integrable infrared logarithm.

For N=1, z<1 at every finite p, so \(R>1\) and the fermion energy strictly favors x=1. For every integer \(N>1\), the determinant slope changes sign exactly at
\[
 p_c=\frac{\operatorname{atanh}(1/N)}{\delta};
 \qquad 1-z^2<0\ \hbox{for }p>p_c.                   \tag{16}
\]
It remains positive in the deep infrared. The full angular ratio still approaches one exponentially at high p, by (15).

At fixed \(N>1\), increasing \(\delta\) increases z at every p. Therefore
\[
 I_N(\delta)=\int_0^\infty dp\,p^3\log R(p;N,\delta)
\]
is continuous and strictly decreasing. Bound (15) supplies its common integrable majorant. In the two limiting responses,
\[
 \delta\downarrow0:\ R\to\coth^2(pT)>1,
\]
\[
 \delta\to\infty:\ R\to
           \left(\frac{C+NS}{S+NC}\right)^2<1.
\]
The limits are used only to establish finite positive parameter existence. Thus there is exactly one finite \(\delta_*(N)>0\) at which \(I_N=0\), equivalently equality of the fermion endpoint energies. No numerical value is assigned.

At \(\delta_*\), the fermion energy is strictly convex in x and lies strictly below its equal endpoint values for every interior x. It has a unique nondegenerate interior minimum with negative angular curvature at both enhanced endpoints. The minimum need not be at x=1/2. Continuity yields an open region of interior fermion minima, not just an exactly balanced point.

An interior global minimum of the complete leading energy follows if the actual branched gauge contribution can be made sufficiently small with the derivative controls needed for persistence. That gauge calculation is a separate part of this changed domain. Conversely, the 24-copy endpoint-ratio envelope remains strong enough for an applicable homogeneous-gauge Jensen barrier if that actual gauge operator has the corresponding factors. Neither outcome is presumed from the old unbranched gauge model.

## 8. An explicit enhanced-vacuum region for every finite branch count

The [linked branched gauge operator](BRANCHED_FAR_CAP_2026-09-09_GAUGE.md) has a nonnegative angular contribution relative to its equal endpoint values, with \(F_W=1/[2S(S+zC)]>0\) and \(F_Z=(8/5)F_W\) in the stated common-trace normalization. Under that premise, the following gives an exact counterexample region to unavoidable breaking, independently of any finite vacuum scan:
\[
 \boxed{\quad N\ge1\text{ finite},\qquad
             0<\frac{\delta}{T}\le\frac1{16N}
       \quad\Longrightarrow\quad
       \pi\text{ is the strict global angular minimum.}\quad}  \tag{17}
\]

Put \(u=pT\) and \(\epsilon=N\delta/T\le1/16\). Since \(\tanh t\le t\),
\[
 z=N\tanh(u\delta/T)\le\epsilon u.
\]
At x=1, the fermion x derivative is
\[
 V_F'(1)
 =-\frac6{\pi^2T^4}\int_0^\infty du\,u^3
       \frac{1-z^2}{[\cosh u+z\sinh u]^2}.            \tag{18}
\]
For \(0\le u\le1\), \(z\le1/16\), and
\[
 \frac{1-z^2}{[\cosh u+z\sinh u]^2}
 =\operatorname{sech}^2u
       \frac{1-z^2}{(1+z\tanh u)^2}
 \ge\frac{15}{17}\operatorname{sech}^2u.
\]
Thus this interval contributes at least
\[
 \frac{15}{68\cosh^2 1}
\]
to the integral in (18). Its negative integrand can occur only when z>1, which requires \(u>16\). On that support its absolute value is bounded by
\[
 \frac{z^2-1}{[\cosh u+z\sinh u]^2}
 \le\operatorname{csch}^2u.
\]
The entire possible negative tail is consequently no larger than
\[
 \begin{split}
 \int_{16}^\infty du\,u^3\operatorname{csch}^2u
 &\le \frac{e^{-32}}{(1-e^{-32})^2}
       \left(2\,16^3+3\,16^2+3\,16+\frac32\right).
 \end{split}                                         \tag{19}
\]
No numerical constant is needed for positivity. The elementary bounds \(2<e<3\) imply \(\cosh1<2\), while the right side of (19) is smaller than
\(36038/2^{32}<1/65536\). Therefore
\[
 \int_0^\infty du\,u^3
       \frac{1-z^2}{[\cosh u+z\sinh u]^2}
 >\frac{15}{272}-\frac1{65536}
 =\frac{61423}{1114112}>0.                            \tag{20}
\]
The remaining contribution below 16 is nonnegative and has only strengthened this bound. Equation (18) gives \(V_F'(1)<0\).

The fermion energy is convex in x, with a strictly positive second derivative on the interior. Its derivative is therefore no larger at any \(x<1\) than at x=1. It follows that \(V_F\) strictly decreases throughout the interval and
\[
 V_F(x)>V_F(1)\quad(0\le x<1).
\]
Adding any gauge energy with \(V_G(x)\ge V_G(1)\) preserves this strict inequality. This proves (17) without claiming exclusion of broken minima for all branch lengths.

In particular, for every fixed finite N there is a nonempty open interval of positive branch lengths admitting the enhanced \(\pi\) vacuum. A restriction specifying branching alone while leaving these lengths allowed cannot make a broken vacuum unavoidable. This conclusion is stronger than a negative grid search and remains distinct from an all-parameter no-go theorem for the complete linked branched model.

## 9. Scope and validation targets

The construction fixes the load, pole masses and residues from N and \(\delta\), preserves the Green form, keeps all orthogonal branch modes, and derives the full characteristic without a numerical scan. It supplies concrete finite-N matrix and N=1 limit identities for independent validation.

It does not by itself fix N, \(\delta/T\), gauge-density data or a cross-sector observable relation. The same branch geometry must be included in the gauge domain before assigning a full vacuum. The new ingredient that removes unbranched alignment is the physical sum over multiple outgoing source-preserving branches.
