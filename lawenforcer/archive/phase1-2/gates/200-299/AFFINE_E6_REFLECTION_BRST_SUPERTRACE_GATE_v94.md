# Affine-\(E_6\) reflection-equivariant BRST and soft-supertrace gate (v94)

## Executive result

The reflection-equivariant determinant-line problem closes with **trivial
Weyl character**, and there is a canonical cohomological BRST completion whose
soft supertrace has

\[
 A_S=B_S=A_6=B_6=0.
\]

However, that completion is the Mathai--Quillen/topological BRST complex of
the hyperkähler quotient. It is larger than the ordinary physical gauge-BRST
complex currently derived from \(Y^{14}\). Consequently the cancellation is
proved for the cohomological localization surrogate, not yet for the physical
Wilsonian Hessians.

The exact conclusions are

\[
\boxed{\chi_S=\chi_6=+1},
\qquad
\boxed{A_R^{\rm MQ}=B_R^{\rm MQ}=0\quad(R=S,6)},
\]

and

\[
\boxed{
C_R^{\rm MQ}
=\operatorname{Ind}_T(\mathcal C_{\rm def}^\bullet\otimes\mathcal O_R)}.
\]

The tangent cohomology has real dimension \(24\), or complex dimension \(12\)
in a chosen complex structure. The corresponding unweighted complex carrier
counts are \(12\) and \(72\), but these are not the physical Wilson
coefficients. The physical \(C_S,C_6\), and even the physical
cancellations of \(A_R,B_R\), remain uncomputed because the current ordinary
BRST complex has no derived triplet of \(318\) constraint
antighosts/topological partners, and because the ALE pushforward kernel,
effective torus and physical normalization remain unspecified.

Thus Gate 327 closes the determinant anomaly and identifies the exact minimal
topological completion, while proving that importing its cancellation into
the physical threshold problem would be an additional
supersymmetric/topological-localization premise.

The exact audit is scripts/327_affine_e6_reflection_brst_supertrace.py.

## 1. Determinant-line reflection lift

### 1.1 Full FI space connects the real chambers

The real slice of Gates 325--326 has dimension six, but the hyperkähler
quotient carries

\[
 \vec\zeta\in\mathbb R^3\otimes\delta^\perp,
 \qquad \dim_{\mathbb R}=18.
\]

For every finite \(E_6\) root \(\alpha\), the singular set is

\[
 \vec\zeta\cdot\alpha=0\in\mathbb R^3,
\]

which imposes three real equations. The complement of the finite union of
these codimension-three subspaces is path connected. Points in opposite
chambers of the real slice can therefore be joined through nonsingular
hyperkähler FI parameters by turning on the second or third component. This
keeps fixed

\[
v=(6,3,0,5,4,4,2),\qquad
w=(0,0,1,0,3,0,0)
\]

and the Wilson/ADE sector.

### 1.2 Quiver orientation line

At a regular solution \(x\), the real hyperkähler deformation complex is

\[
 \mathcal C_{\rm def}^\bullet:
 0\longrightarrow\mathfrak g_v
 \xrightarrow{d_0}T_x\mathbb M(v,w)
 \xrightarrow{d\vec\mu}
 \mathfrak g_v^*\otimes\mathbb R^3
 \longrightarrow0.
\]

For the committed data,

\[
\begin{aligned}
\dim_{\mathbb R}\mathfrak g_v&=\sum_i v_i^2=106,\\
\dim_{\mathbb H}\mathbb M(v,w)
 &=\sum_{\{i,j\}}v_iv_j+\sum_i v_iw_i=112,\\
\dim_{\mathbb R}T\mathbb M&=448,\\
\dim_{\mathbb R}(\mathfrak g_v^*\otimes\mathbb R^3)&=318.
\end{aligned}
\]

Hence \(448-106-318=24\), the known dimension of the quiver variety.
The quaternionic ambient orientation, compact gauge-algebra orientation and
oriented moment-map triplet canonically orient
\(\det\mathcal C_{\rm def}^\bullet\). Nakajima reflection functors induce
orientation-preserving quasi-isomorphisms. The quiver determinant line
therefore has trivial finite-\(E_6\) Weyl character.

### 1.3 Physical fermion determinant line

Gate 258 proves that the retained

\[
3\times\mathbf{16}+\text{Dirac }\mathbf{45}
\]

fermion determinant line is flat with unit Dai--Freed holonomy on every loop
of admissible gauge/gravity backgrounds in the fixed Wilson/ADE sector. The
FI detours above remain in that sector. Parallel transport of the Gate-258
reference section supplies the reflection lift and gives

\[
 \boxed{\chi_{\det}(g)=1\quad\text{for all }g\in W(E_6).}
\]

Tensoring it with the quiver orientation line leaves no \(\mathbb Z_2\)
reflection anomaly.

## 2. Universal framed Higgs morphism

Let

\[
 \mathbb D^\dagger:\mathcal K_0\longrightarrow\mathcal K_1
\]

be the universal ADHM/McKay operator, with
\(\mathcal E_{\rm inst}=\ker\mathbb D^\dagger\). On its regular locus define

\[
 P_{\ker}
 =1-\mathbb D
  (\mathbb D^\dagger\mathbb D)^{-1}
  \mathbb D^\dagger .
\]

For the framing inclusion
\(\iota_W:W\hookrightarrow\mathcal K_0\) and parent map
\(\Delta^T:\mathbb C^2_R\to W\simeq\mathbb C^4\), set

\[
 \boxed{\mathscr D=P_{\ker}\iota_W\Delta^T},
\qquad
 \boxed{\mathscr A=\wedge^2\mathscr D}.
\]

Then \(\mathscr A\) is a gauge-equivariant, reflection-functorial section of
\(\Lambda^2\mathcal E_{\rm inst}\), with the required
\((\mathbf1_R,\mathbf6)\) carrier. At the framed end it reduces to
\(\wedge^2\Delta\).

This closes the morphism over
\(\mathrm{ALE}\times\mathfrak M_\zeta\). A scalar on
\(\mathfrak M_\zeta\) still requires pushforward over the ALE coordinate with
the physical boundary/Green kernel. That is where the uncomputed vertex
normalization and cycle enter.

## 3. Mathai--Quillen BRST lift

Introduce the cohomological differential \(Q\), with
\(Q^2=\mathcal L_\phi\). Besides the ordinary gauge
ghost/antighost/nonminimal pair, the hyperkähler moment-map section requires

\[
 \chi\in\Pi(\mathfrak g_v^*\otimes\mathbb R^3),
 \qquad
 H\in\mathfrak g_v^*\otimes\mathbb R^3,
\]

with

\[
 Q\chi=H,\qquad QH=[\phi,\chi].
\]

There are \(3\dim\mathfrak g_v=318\) real constraint-antighost components and
the same number of auxiliary partners.

For \(\Phi_S=S\) and \(\Phi_6=\mathscr A\), the Mathai--Quillen representative

\[
 \mathcal O_R(t)
 =\exp[-t\,Q\langle\chi_R,\Phi_R\rangle],
 \qquad R=S,6,
\]

is equivariantly closed. Its bosonic zero-form contains the required norm
square, and its quadratic background Hessian gives the \(S\) or
Plücker-six projector of Gate 324. Reflection functors act by
quasi-isomorphisms and commute with the universal projector, so these
observables have trivial Weyl character.

## 4. Soft supertrace

Let \(L_\varepsilon=\{Q,Q^\dagger\}\). On every positive-eigenvalue
subspace, \(Q\) pairs even and odd states with the same eigenvalue. Therefore

\[
 \operatorname{Str}_{\rm acyclic}f(L_\varepsilon)=0
\]

for the heat kernel, resolvent and logarithm wherever defined. In particular,

\[
\operatorname{Str}_{\rm acyclic}L_\varepsilon^{-1}=0,
\qquad
\operatorname{Str}_{\rm acyclic}\log L_\varepsilon=0.
\]

The \(\varepsilon\)-soft gauge/constraint modes lie in this acyclic
subcomplex for every \(\varepsilon>0\), so

\[
 \boxed{
 A_S^{\rm MQ}=B_S^{\rm MQ}
 =A_6^{\rm MQ}=B_6^{\rm MQ}=0.}
\]

The remaining supertrace is carried by \(Q\)-cohomology:

\[
 C_R^{\rm MQ}
 =\operatorname{Str}_{H^\bullet(Q)}\mathsf P_R
 =\operatorname{Ind}_T(
   \mathcal C_{\rm def}^\bullet\otimes\mathcal O_R).
\]

At a regular stable point \(H^0=H^2=0\) and \(H^1\) is the
24-real-dimensional, 12-complex-dimensional tangent space. The unweighted
complex carrier counts are

\[
 \operatorname{rk}_{\mathbb C}C_S^{\rm MQ}=12,\qquad
 \operatorname{rk}_{\mathbb C}C_6^{\rm MQ}=12\times6=72.
\]

These integers omit physical torus weights, the ALE Green kernel, APS factor,
species tensors, canonical normalization and Wilsonian subtraction. They are
not \(\Pi_S\) and \(\Pi_6\).

## 5. Physical obstruction

The ordinary gauge-BRST complex of the retained \(Y^{14}\) EFT cancels
gauge-orbit longitudinal modes. It does not automatically contain the
\(318\)-component fermionic moment-map antighost required by the
Mathai--Quillen complex.

This is not merely an unsearched identification. The physical parent gauge
algebra has

\[
 \dim\mathfrak g_{\rm PS}
 =\dim\mathfrak{su}(4)+\dim\mathfrak{su}(2)_L
  +\dim\mathfrak{su}(2)_R
 =15+3+3=21,
\]

whereas the auxiliary quiver quotient has

\[
 \dim\mathfrak g_v=106,
 \qquad
 \dim(\mathfrak g_v^*\otimes\mathbb R^3)=318.
\]

The quiver group acts on ADHM presentation data and is not a subgroup or
copy of the physical Pati--Salam gauge group. The retained physical ghost
complex therefore cannot supply either the \(106\)-component quiver ghost or
the \(318\)-component Mathai--Quillen constraint antighost by a
representation-preserving relabelling. The physical-partner test is
**negative for the currently committed field content**.

Adding \((\chi,H)\) is canonical for topological hyperkähler-quotient
localization, but identifying those fields with physical boundary/ALE modes
would add a cohomological supersymmetry not derived in the present programme.
The physical fermions whose Dai--Freed line is trivial have no demonstrated
mode-by-mode isomorphism to
\(\mathfrak g_v^*\otimes\mathbb R^3\).

Thus \(A_R^{\rm physical},B_R^{\rm physical}\) cannot be set to zero from the
Mathai--Quillen index alone. The physical calculation must either derive the
missing topological supercharge and partners or evaluate the unpaired
constraint-normal determinants directly.

## 6. Verdict and next target

\[
\begin{array}{c|c}
\text{item}&\text{result}\\ \hline
\text{reflection determinant character}&\chi_S=\chi_6=+1\\
\text{family-level }\mathscr D,\mathscr A&\text{constructed}\\
\text{cohomological BRST lift}&\text{constructed}\\
A_R^{\rm MQ},B_R^{\rm MQ}&0\\
C_R^{\rm MQ}&\text{equivariant index, conditional on proper pushforward}\\
A_R^{\rm physical},B_R^{\rm physical}&\text{uncomputed}\\
C_R^{\rm physical}&\text{uncomputed}
\end{array}
\]

The physical-partner test has therefore been decided:

\[
 \boxed{\text{current physical field content does not contain the }
 318\text{-component Mathai--Quillen partner complex}.}
\]

The next calculation must consequently choose between two genuinely
different theories:

1. add the Mathai--Quillen/topological localization sector as an explicit new
   premise, in which case \(A_R=B_R=0\); or
2. remain with the current physical theory and evaluate the unpaired
   constraint-normal determinant directly.

Only the second route tests the existing \(Y^{14}\) theory without adding a
topological supersymmetry. It requires the physical ALE pushforward kernel,
effective torus/fixed loci and normalization before \(A_R,B_R,C_R\) can be
numerically obtained.

## Primary references

- M. F. Atiyah and L. Jeffrey, *Topological Lagrangians and cohomology*,
  J. Geom. Phys. 7 (1990), 119--136.
- X. Dai and D. S. Freed, *Eta-invariants and determinant lines*,
  J. Math. Phys. 35 (1994), 5155--5194, arXiv:hep-th/9405012.
- H. Nakajima, *Reflection functors for quiver varieties and Weyl group
  actions*, Math. Ann. 327 (2003), 671--721.
