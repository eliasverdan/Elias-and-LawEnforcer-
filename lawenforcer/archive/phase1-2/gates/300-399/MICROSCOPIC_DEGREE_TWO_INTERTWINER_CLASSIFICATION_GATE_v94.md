# Microscopic degree-two boundary-intertwiner classification gate (v94)

## Executive verdict

The remaining route splits cleanly into a vacuum result and a species result.

There is a minimal, fully Pati--Salam-, quiver-, hyperkähler-, and
reflection-invariant degree-two interaction in the original 318-mode sector:

\[
 \boxed{
 \Delta V_{\partial,2}
 =\frac12\left(
 \lambda_S\,\rho_S+
 \lambda_6\,\rho_6
 \right)\|\mu-\zeta\|^2,}
\]

where

\[
 \rho_S=\operatorname{tr}(SS^\dagger),
 \qquad
 \rho_6=\|\mathscr A\|^2,
 \qquad \mathscr A=\wedge^2\mathscr D.
\]

It is precisely the finite \(q_R=1\) moment-map-square branch of Gate 329.
Its tensors and soft coefficients are

\[
 T_S^{\rm can}=\lambda_S1_{318},
 \qquad T_6^{\rm can}=\lambda_61_{318},
\]

\[
 \boxed{
 A_S=B_S=A_6=B_6=0,
 \qquad
 C_S^{\rm can}=159\lambda_S,
 \qquad C_6^{\rm can}=159\lambda_6.}
\]

Therefore the parent-vacuum gate can be closed conditionally by

\[
 \boxed{lambda_S>\frac{2\mu}{159},
 \qquad
 \lambda_6>\frac{2\mu\kappa^2}{159}.}
\]

No chamber or singular FI normalization is needed for this conditional EFT
completion.

These finite traces belong to the unpaired normal-mode theory selected in
Gate 328.  In the full Mathai--Quillen completion the same moment-map-metric
deformation is BRST exact and the acyclic soft contribution cancels, as in
Gate 327.  The two branches are alternative theories and their coefficients
must not be added.

The negative result is equally sharp: the two tensors are proportional.  A
complete invariant-space classification finds no second tensor selected by
the committed fields.  Gauge and hyperkähler symmetry allow a
27-dimensional space of constraint bilinear forms per physical scalar
source, hence 54 arbitrary Wilson coefficients for the two channels, but the
ledger specifies only the canonical trace metric.  Choosing another point in
that space is new boundary data.

The obstruction is a product-symmetry factorization theorem.  The physical
fields carry Pati--Salam indices and are singlets of the quiver gauge group
and hyperkähler rotation group.  The constraint modes carry quiver-adjoint
and hyperkähler-triplet indices and are Pati--Salam singlets.  After taking
the prescribed physical singlet bilinears, their representation labels no
longer select any particular constraint bilinear.  No committed intertwiner
identifies the two symmetry factors.

Thus the vacuum problem now has an explicit minimal conditional repair, but
the nonproportional physical pair is not derived.  The generation/Yukawa
cascade still requires two microscopic intertwiners or new symmetry-locking
data.

The exact audit is
`scripts/332_microscopic_degree_two_intertwiner_classification.py`.

## 1. Product-symmetry factorization theorem

Let

\[
 G_{\rm tot}=G_{\rm PS}\times G_v\times SO(3)_{\rm HK},
 \qquad
 G_v=\prod_{i:v_i>0}U(V_i).
\]

The constraint target is

\[
 \mathcal N
 =\bigoplus_{i:v_i>0}\mathfrak u(V_i)^*\otimes\mathbb R^3_{\rm HK},
 \qquad \dim_{\mathbb R}\mathcal N=318.
\]

It is trivial under \(G_{\rm PS}\).  Conversely, the finite physical fields
\(S\) and \(\mathscr A\) have no quiver-adjoint or hyperkähler-triplet
index.

The standard \(SO(3)\) triplet has no invariant vector.  Consequently

\[
 \operatorname{Hom}_{G_{\rm tot}}
 (\mathbf1_{\rm phys},\mathcal N)=0,
\]

so neither physical scalar can mix linearly with a constraint-normal mode.

At quadratic normal order, however,

\[
 \operatorname{Hom}_{G_{\rm tot}}
 \left(mathbf1_{\rm phys},\operatorname{Sym}^2\mathcal N^*\right)
 \simeq
 \left(\operatorname{Sym}^2\mathcal N^*\right)^{
 G_v\times SO(3)_{\rm HK}}.
\]

This is the factorization theorem: after the physical fields have been
projected to \(\rho_S\) or \(\rho_6\), their Pati--Salam representation does
not choose a tensor on \(\mathcal N\).  Both sources see the same available
space of quiver bilinear forms.

## 2. Exact invariant-form count

The six active nodes are

\[
 0,1,3,4,5,6,
\]

and all have \(v_i>1\).  Decompose

\[
 \mathfrak u(V_i)=\mathbb R\,1_i\oplus\mathfrak{su}(V_i).
\]

For the product gauge group:

- each of the six simple adjoints has one invariant trace form;
- the six centers are trivial representations and admit an arbitrary
  symmetric \(6\times6\) form, of dimension \(6\cdot7/2=21\);
- there are no invariant cross terms between a simple adjoint and a center,
  or between inequivalent simple factors.

The hyperkähler triplet has one invariant bilinear, \(\delta_{ab}\).  Hence

\[
 \boxed{
 \dim\left(\operatorname{Sym}^2\mathcal N^*\right)^{
 G_v\times SO(3)_{\rm HK}}
 =6+21=27.}
\]

For the two prescribed physical scalars, the most general local coupling has
54 real tensor coefficients.  Explicitly, writing

\[
 F_i^a=f_i^a\frac{1_i}{\sqrt{v_i}}+F_{i,0}^a,
 \qquad \operatorname{tr}F_{i,0}^a=0,
\]

it is

\[
\begin{aligned}
 \Delta V_{\partial,2}
 =\frac12\sum_{R=S,6}\rho_R\sum_{a=1}^3
 \bigg[&\sum_{i:v_i>0}a_{R,i}
       \operatorname{tr}(F_{i,0}^aF_{i,0}^a)\\
 &+\sum_{i,j:v_i,v_j>0}b_{R,ij}f_i^af_j^a\bigg],
\end{aligned}
\]

where each \(b_R\) is symmetric.  Positivity restricts these coefficients
to a cone but does not choose them.

This classification is important: symmetry does not forbid
nonproportional tensors.  It allows far too many of them.  The problem is
derivation and normalization, not algebraic existence.

## 3. Physical bilinears do not select a quiver tensor

For the Plücker carrier,

\[
 \mathbf6\otimes\mathbf6
 =\mathbf1\oplus\mathbf{15}\oplus\mathbf{20}',
\]

with the singlet appearing once.  Gate 324 uses precisely its norm-square
projection \(\rho_6\).  Once that projection is taken, no \(SU(4)\) index
remains to act on \(\mathcal N\).

The \(S\) channel is fixed by the separate scalar
\(\rho_S=\operatorname{tr}(SS^\dagger)\).  Even if the composite
\(S(\phi,\widetilde\phi,\Sigma)\) is decomposed into additional parent
carriers, choosing independent trace invariants would introduce additional
Wilson coefficients; it would not canonically choose one of the 27 quiver
forms.

Thus representation theory supplies the two scalar source lines but no map

\[
 \operatorname{span}\{\rho_S,\rho_6\}
 \longrightarrow
 \left(\operatorname{Sym}^2\mathcal N^*\right)^{G_v\times SO(3)}
\]

beyond the already chosen canonical metric line.

## 4. The canonical minimal interaction

The hyperkähler quotient action already contains the canonical trace norm

\[
 \|F\|^2
 =\sum_{i,a}\operatorname{tr}(F_i^aF_i^a),
 \qquad F=\mu-\zeta.
\]

Multiplying it by either physical scalar gives the unique coupling available
without selecting nodes, center directions, new gauge couplings, or a
physical/quiver intertwiner:

\[
 \Delta V_{\partial,2}^{\rm can}
 =\frac12(\lambda_S\rho_S+\lambda_6\rho_6)\|F\|^2.
\]

Because \(F(\sqrt\varepsilon x;\varepsilon\eta)=\varepsilon F(x;\eta)\),
this interaction has scalar degree two and normal-Hessian degree one.  The
relative determinant is

\[
 \Delta\Gamma_\perp^{(1)}
 =\frac12\operatorname{Tr}\log
 \left[1+\lambda_S\rho_S+lambda_6\rho_6\right]1_{318}.
\]

Therefore

\[
 C_S=159\lambda_S,
 \qquad C_6=159\lambda_6,
\]

with no \(1/\varepsilon\) or \(\log\varepsilon\) term.  Positive
\(\lambda_R\) gives the desired positive quadratic shifts.  The two matching
conditions in the executive verdict follow immediately.

The coefficients \(\lambda_S,\lambda_6\) remain independent because the two
physical invariants occur in different source sectors.  This is enough for a
conditional EFT repair of the parent vacuum.  It is not a derivation of
their magnitudes.

## 5. Why this does not unlock the species cascade

As endomorphisms of the constraint target,

\[
 T_6^{\rm can}
 =\frac{\lambda_6}{\lambda_S}T_S^{\rm can}.
\]

Consequently every pushforward depending only on functions of the same
canonical metric produces commuting, aligned species structures.  This is
the constraint-target version of Gate 307's common-kernel obstruction.

One can choose nonproportional positive forms by taking different node
weights \(a_{R,i}\) or center matrices \(b_R\), but those are precisely new
Wilson tensor coefficients.  The most general choice introduces up to 54
real parameters before normalization or additional discrete symmetries.

At the singular wall, the full finite-\(E_6\) Weyl group makes the invariant
bilinear-form space on the six-dimensional central root sector
one-dimensional.  Node selectors such as \(P_4\) fail this invariance and
require a chamber seed.  Nonproportional semisimple node weights are likewise
new relative quiver gauge-coupling data; no such weights occur in the
committed hyperkähler metric.

## 6. Cross-group locking is genuinely new input

There are two tempting ways to evade factorization:

1. identify the physical \(SU(2)_R\) adjoint triplet with
   \(SO(3)_{\rm HK}\), allowing physical triplet bilinears to contract with
   moment-map indices;
2. identify the physical \(SU(4)\) carrier with quiver/framing directions,
   allowing adjoint or exterior-square bilinears to act on \(\mathcal N\).

Neither identification is present.  The first locks an internal gauge group
to rotations of the hyperkähler complex structures and requires a
bifundamental spurion or condensate.  The second is obstructed in the minimal
sector by \(v_2=0\), which makes the only proposed dynamic
\(W_4\)-\(W_2\) connector vanish.  Moreover the quiver gauge group is not the
Pati--Salam group, as Gate 327 emphasized.

Even granting one map to \(\mathfrak{su}(4)\) does not suffice: the invariant
quadratic trace forms in \(\mathbf4\) and \(\Lambda^2\mathbf4=\mathbf6\)
are proportional with Dynkin-index ratio two.  Two nonproportional pullbacks
require two genuinely distinct intertwiners.

Finally, the universal maps \(\mathscr D\) and \(\mathscr A\) belong to the
parent \(\Delta\) source sector.  The physical \(S\) composite has no ADHM
morphism.  Reusing \(\mathscr D\) for \(S\) would violate the source-degree
separation established by Gate 321.

## 7. Gate verdict

\[
\begin{array}{c|c}
\text{item}&\text{result}\\ \hline
\text{minimal invariant }q=1\text{ interaction}&
 (\lambda_S\rho_S+\lambda_6\rho_6)\|\mu-\zeta\|^2/2\\
A_S,B_S,A_6,B_6&0\\
C_S,C_6&159\lambda_S,\ 159\lambda_6\\
\text{conditional parent-vacuum repair}&\text{available}\\
\text{invariant constraint-form space per channel}&27\\
\text{general two-channel coefficient count}&54\\
\text{canonical tensor-map rank}&1\\
\text{nonproportional physical pair}&\text{not derived}
\end{array}
\]

This closes the remaining route as far as the current theory permits.  The
parent-vacuum problem can now be cleanly parameterized by two finite matched
coefficients without choosing an FI ray.  The flavor/species problem cannot
be advanced by the same interaction: it needs either two microscopic
boundary mediators/intertwiners or an explicit symmetry-locking sector.

## Primary references

- P. B. Kronheimer, *The construction of ALE spaces as hyper-Kaehler
  quotients*, J. Differential Geom. 29 (1989), 665--683.
- H. Nakajima, *Instantons on ALE spaces, quiver varieties, and Kac--Moody
  algebras*, Duke Math. J. 76 (1994), 365--416.
