# Affine-\(E_6\) constraint-target two-tensor gate (v94)

## Executive verdict

The requested pair of positive, nonproportional constraint-target tensors
can be written after choosing a framed-node selector, but it cannot be
derived from the committed reflection-equivariant universal sections while
retaining both full-Weyl wall independence and parent Pati--Salam covariance.

There is first a zero-node correction to Gates 322 and 329.  The committed
dimension and framing vectors are

\[
 v=(6,3,0,5,4,4,2),\qquad w=(0,0,1,0,3,0,0).
\]

Although \(W_2\simeq\mathbb C\), one has \(V_2=0\).  Hence

\[
 I_2:W_2\to V_2=0,
 \qquad J_2:V_2=0\to W_2
\]

are zero, and the previously proposed path

\[
 \mathcal K_{24}=J_2B_{21}B_{10}B_{03}B_{34}I_4
\]

is identically zero.  It is not merely a six-factor map whose wall limit is
small.  There is no nonzero ADHM path connecting \(W_4\) to \(W_2\) in this
dimension-vector sector.

At the level of support alone, let

\[
 \mathcal N=\bigoplus_i\mathfrak u(V_i)^*\otimes\mathbb R^3,
 \qquad\dim_{\mathbb R}\mathcal N=318,
\]

and let \(P_4\) be the orthogonal projector onto
\(\mathfrak u(V_4)^*\otimes\mathbb R^3\), of rank
\(3v_4^2=48\).  Then

\[
 \boxed{T_S^{\rm min}=\alpha 1_{318},\qquad
        T_6^{\rm min}=\beta P_4}
\]

is positive and nonproportional for \(\alpha,\beta>0\).  In the finite
moment-map-square branch of Gate 329 it gives

\[
 C_S=159\alpha,\qquad C_6=24\beta,
\]

and the exact threshold conditions

\[
 \alpha>\frac{2\mu}{159},
 \qquad
 \beta>\frac{\mu\kappa^2}{12}.
\]

This is a conditional parametrization, not a derivation.  The selector
\(P_4\) chooses the dynamically framed rank-three sector; it is not invariant
under the full finite-\(E_6\) Weyl action at the singular wall.  Moreover
\(\alpha\) and \(\beta\) are precisely two new microscopic coefficients.

Two independent no-go arguments close the intrinsic route:

1. on the 18-dimensional central FI-sensitive constraint sector, the
   commutant of the full \(W(E_6)\) reflection representation and the
   hyperkähler \(SO(3)\) is scalar, so full-Weyl wall invariance cannot retain
   a nontrivial node selector;
2. on the parent \(SU(4)\) carrier, the invariant quadratic trace forms in
   the fundamental \(\mathbf4\) and exterior square \(\mathbf6\) are
   proportional, with Dynkin-index ratio two.  Pulling both back through one
   ALE/quiver intertwiner therefore gives proportional tensors.

There is also no physical singlet map to start with: \(\mathscr D\) is built
from the parent \(\Delta\) field, while \(S\) is the independent composite of
\(\phi,\widetilde\phi,\Sigma\).  Reusing \(\mathscr D\) for the \(S\) channel
would undo the source-degree separation proved in Gate 321.

Thus the physical two-tensor construction is not derived.  Closing it
requires either two independent microscopic boundary intertwiners or a
polarization/framed-node selector plus two matching coefficients.  Both are
new physical input.

The exact audit is `scripts/330_affine_e6_constraint_tensor_no_go.py`.

## 1. Constraint-target decomposition

Only six quiver nodes have nonzero tautological dimension:

\[
 i=0,1,3,4,5,6.
\]

Consequently

\[
 \dim\mathfrak g_v=106=6+100,
\]

where the first summand is the center of
\(\prod_iU(V_i)\) and the second is its semisimple part.  The hyperkähler
moment-map target decomposes as

\[
 \mathcal N
 =\mathcal N_{\rm cen}\oplus\mathcal N_{\rm ss},
 \qquad
 \dim_{\mathbb R}\mathcal N_{\rm cen}=18,
 \quad
 \dim_{\mathbb R}\mathcal N_{\rm ss}=300.
\]

The central part is the six-dimensional finite-\(E_6\) root/FI space
tensor the hyperkähler triplet.  It is the sector on which the chamber
reflections act linearly and canonically.

## 2. Zero-node correction and universal-bundle splitting

The formal graph contains the path \(4-3-0-1-2\), but a quiver path is a
composition of linear maps between the actual tautological spaces.  Since
\(V_2=0\),

\[
 B_{21}:V_1\to V_2=0,
 \qquad J_2:V_2=0\to W_2
\]

both vanish.  Hence every framed path entering \(W_2\) through \(J_2\) is
zero.  The arbitrary nonzero \(1\times3\) matrix used as a model in Script
322 did not respect the committed dimension vector.

The same fact gives a canonical splitting of the universal instanton bundle:

\[
 \mathcal E_{\rm inst}
 \simeq\underline W_2\oplus\mathcal E_3,
 \qquad \operatorname{rk}\mathcal E_3=3.
\]

The line \(\underline W_2\) is dynamically trivial in this quiver sector.
Its exterior square is

\[
 \Lambda^2\mathcal E_{\rm inst}
 \simeq\mathcal E_3\oplus\Lambda^2\mathcal E_3,
\]

giving the expected rank-three plus rank-three charged decomposition, but no
ADHM morphism mixing the two framing sectors.

This corrects, rather than merely refines, the old path candidate.  Its
homogeneity is irrelevant because the map is exactly zero.

## 3. The minimal conditional pair

The canonical flat metric on the constraint target supplies
\(1_{\mathcal N}\).  The framing data single out node 4 as the only framed
node with nonzero tautological space, because \(w_4=3\), \(v_4=4\), while
\(w_2=1\), \(v_2=0\).  This gives the support projector

\[
 P_4:\mathcal N\to
 \mathfrak u(V_4)^*\otimes\mathbb R^3.
\]

Its rank is

\[
 \operatorname{rk}_{\mathbb R}P_4=3\dim\mathfrak u(4)=48.
\]

Therefore the pair

\[
 T_S^{\rm min}=\alpha1_{\mathcal N},
 \qquad T_6^{\rm min}=\beta P_4
\]

passes the algebraic requirements of Gate 329:

- both tensors are positive for \(\alpha,\beta>0\);
- they are nonproportional;
- their traces are \(318\alpha\) and \(48\beta\);
- they are invariant under the presentation gauge group and the diagonal
  hyperkähler \(SO(3)\).

Substitution into \(C_R=\frac12\operatorname{Tr}T_R\) gives the executive
formulas.  Nothing in the universal sections fixes \(\alpha\) or \(\beta\),
however.  Assigning the singlet to the identity and the six to the node-4
projector is itself a vertex rule.

## 4. Full-Weyl wall obstruction

Delete the affine node 2.  On the ordered finite nodes
\((0,1,3,4,5,6)\), the Cartan matrix has determinant three and the six simple
reflections generate all \(51840\) elements of \(W(E_6)\).

Solving

\[
 [T,s_i]=0,
 \qquad i=1,\ldots,6,
\]

on the real six-dimensional root representation gives

\[
 \dim\operatorname{End}_{W(E_6)}(\mathbb R^6)=1.
\]

Including the hyperkähler triplet and requiring \(SO(3)\) invariance leaves
the scalar identity on \(\mathcal N_{\rm cen}\).  Hence two tensors with a
chamber-independent limit at \(\zeta=0\) have proportional restrictions to
the entire FI-sensitive sector.

The node-4 projector does not commute with all simple reflections.  It can be
transported covariantly from one chamber to another, but that construction
requires a seed chamber or polarization.  Its values then approach conjugate
tensors from different rays rather than one full-Weyl invariant wall tensor.
Weyl averaging removes the choice and collapses its central restriction to a
scalar.

Thus \(P_4\) realizes precisely the dichotomy anticipated by Gate 325:
nonproportionality is available after choosing a resolution ray, not as an
intrinsic tensor at the singular wall.

## 5. Pati--Salam quadratic-form obstruction

Suppose one tries to use one physical intertwiner

\[
 L:\mathcal N\longrightarrow\mathfrak{su}(4)
\]

and distinguish the two tensors only by tracing the fundamental and
exterior-square carriers.  Since \(\mathfrak{su}(4)\) is simple, every
invariant symmetric bilinear form is proportional to its Killing form.  In
the standard normalization,

\[
 \operatorname{Tr}_{\mathbf6}
  \bigl[(\Lambda^2X)(\Lambda^2Y)\bigr]
 =2\operatorname{Tr}_{\mathbf4}(XY),
 \qquad X,Y\in\mathfrak{su}(4).
\]

Consequently

\[
 T_6=L^*B_{\mathbf6}L
 =2L^*B_{\mathbf4}L=2T_4.
\]

The representation change alone cannot produce nonproportional tensors.

If one discards the inert \(W_2\) line and keeps only a dynamic \(U(3)\)
block, the central and traceless pieces acquire different ratios: the
central ratio between the exterior-square and fundamental trace forms is
five, whereas the \(SU(3)\) ratio is two.  This apparent nonproportionality
is exactly the loss of parent \(SU(4)\) covariance.  Completing the central
generator to the trace-free \(SU(4)\) element
\(\operatorname{diag}(-3a,a,a,a)\) restores ratio two.  The zero-node result
shows why the quiver cannot perform that dynamic completion internally.

## 6. The independent singlet obstruction

Even the proportional trace construction does not supply the physical
\(S\)-channel tensor.  The committed universal morphism is

\[
 \mathscr D=P_{\ker}\iota_W\Delta^T,
\]

and its exterior square represents the Plücker fluctuation of the parent
\(\Delta\) field.  By contrast, Gate 321 established that \(S\) is the
independent Dirac composite built from
\(\phi,\widetilde\phi,\Sigma\).  The two observables occupy different source
degrees, and no map

\[
 S\longrightarrow\mathcal E_{\rm inst}
 \quad\hbox{or}\quad
 S\longrightarrow\operatorname{End}(\mathcal N)
\]

has been constructed.

Replacing the missing singlet map by the fundamental trace of
\(\mathscr D\) would conflate \(\operatorname{tr}(SS^\dagger)\) with a
\(\Delta\)-sector invariant and reverse the correlator-separation theorem of
Gate 321.  It is not an allowed identification.

## 7. Gate verdict and remaining options

\[
\begin{array}{c|c}
\text{question}&\text{result}\\ \hline
\text{positive nonproportional pair as linear algebra}&
 \alpha1_{318},\ \beta P_4\\
\text{intrinsic framed-arm connector}&0\quad(v_2=0)\\
\text{full-Weyl invariant nonproportional central pair}&\text{impossible}\\
\text{one-intertwiner PS quadratic construction}&\text{proportional}\\
\text{physical }S\text{ intertwiner}&\text{absent}\\
\text{physical two-tensor construction}&\text{not derived}
\end{array}
\]

There are now only three honest continuations:

1. choose a resolution chamber and adopt
   \(T_S=\alpha1_{318}\), \(T_6=\beta P_4\) as matched boundary data;
2. derive two genuinely independent microscopic intertwiners
   \(L_S,L_6\) from new boundary vertices;
3. change the quiver sector so that the framed node 2 has \(v_2>0\), allowing
   a nonzero arm connector, and pay the accompanying dimension/instanton
   cost.

The current singular-wall, fixed-sector data do not select any of these.

## Primary references

- P. B. Kronheimer, *The construction of ALE spaces as hyper-Kaehler
  quotients*, J. Differential Geom. 29 (1989), 665--683.
- H. Nakajima, *Instantons on ALE spaces, quiver varieties, and Kac--Moody
  algebras*, Duke Math. J. 76 (1994), 365--416.
