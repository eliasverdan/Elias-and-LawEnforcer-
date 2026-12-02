# Orbifold root lines after contraction of the \(E_6\) cap

## Executive verdict

Let

\[
 \pi:X\longrightarrow X_0
\]

be a proper algebraic contraction from a projective K3 surface which contracts
the selected \(E_6\) configuration to an isolated Du Val point \(p\), and let

\[
 q:\mathcal X_0\longrightarrow X_0
\]

be the smooth canonical orbifold stack.  Near \(p\),

\[
 \mathcal X_0\simeq[\mathbb C^2/T^*],
 \qquad
 X_0\simeq\mathbb C^2/T^*,
\]

where \(T^*\subset SU(2)\) is the binary tetrahedral group.

The compact-orbifold route can be pushed substantially further, but it must be
kept distinct from the radially productized cone/Wilson operator.

1. The three local coefficient characters

   \[
    \chi_0,\chi_1,\chi_2\in\operatorname{Hom}(T^*,\mathbb C^*)
    \simeq\mathbb Z_3
   \]

   determine three local orbifold lines and three rank-one reflexive
   \(X_0\)-modules.  For a global rank-one reflexive sheaf \(F_a\) whose
   local germ is the module \(M_{\chi_a}\), reflexive pullback

   \[
    \mathcal L_a:=q^{[*]}F_a:=(q^*F_a)^{**}
   \]

   is an orbifold line and

   \[
    q_*\mathcal L_a\simeq F_a.
   \]

   Starting instead from an arbitrary resolution line \(E_a\) and setting
   \(F_a=(\pi_*E_a)^{**}\) constructs a reflexive sheaf, but does **not**
   prove that \(E_a\) is the full transform of \(F_a\).  That additional
   assertion is load-bearing.

2. Because the canonical stack is tame in characteristic zero,
   \(q_*\) is exact and \(R^iq_*=0\) for \(i>0\).  Consequently

   \[
    H^i_{\mathrm{orb}}(\mathcal X_0,\mathcal L_a)
    \cong H^i(X_0,F_a).
   \]

   In particular, the orbifold Dolbeault cokernel really is the coarse
   reflexive-sheaf group:

   \[
    \operatorname{coker}D^+_{\mathcal X_0,\mathcal L_a}
    \cong H^{0,1}_{\mathrm{orb}}(\mathcal X_0,\mathcal L_a)
    \cong H^1(X_0,F_a).
   \]

3. Let

   \[
    E_a=\pi^\dagger F_a
    :=(\pi^*F_a/\mathrm{torsion})^{**}
   \]

   be the invertible McKay full transforms.  The trivial character has
   \(E_6\)-degree vector \(0\), while the two primitive characters have the
   two minuscule degree vectors of \(E_6\).  With the sign chosen so that these
   vectors are \(0,e_+,e_-\), the three transforms are \(\pi\)-nef and

   \[
    R^1\pi_*E_a=0.
   \]

   Leray then gives

   \[
    H^1(X_0,F_a)\cong H^1(X,E_a).
   \]

4. If the selected sign of each \(u_a=c_1(E_a)\), \(u_a^2=-2\), is a rigid
   effective root and the opposite sign is not effective, K3
   Riemann--Roch gives

   \[
    H^1(X,E_a)=0.
   \]

   Under precisely these hypotheses,

   \[
    \boxed{H^{0,1}_{\mathrm{orb}}(\mathcal X_0,\mathcal L_a)=0}
   \]

   for all three sectors.

5. For the canonical Kähler spin lift and the Chern connection,
   the compact-orbifold Dolbeault--Dirac operator is therefore surjective and
   has positive kernel dimension one.  This conclusion has **not** yet been
   transferred to the radially productized cone metric or the named Wilson
   boundary realization.

6. Kawasaki Riemann--Roch is exactly consistent with index one.  The local
   corrections are

   \[
    \delta_0=\frac{167}{288},
    \qquad
    \delta_1=\delta_2=-\frac{25}{288},
   \]

   and the rational identity-sector terms add to \(1\) in every sector.

The explicit \(E_8\) enumeration in `verify_proof_round6.py` now proves that
one fixed \(E_6\) chamber contains simultaneous sector representatives with

\[
 d_0=0,\qquad d_1=e_+,\qquad d_2=e_-.
\]

Thus there is no finite-lattice obstruction.  What remains is to identify
those representatives with three named global holomorphic full transforms in
one **partial-\(E_6\)** K3 model and prove the ADE effectivity condition

\[
 h^0(E_a)+h^0(E_a^{-1})=1.
\]

There are then two independent bridges.  A literal one-K3
\(\Sigma\perp E_8\) contraction produces an \(E_8\), not \(E_6\), ADE
component and destroys the local \(\mathbb Z_3\) character triple.  Even in a
valid partial-\(E_6\) model, compact Kähler-orbifold cokernel vanishing does
not transfer to the non-Kähler radial productization without a uniform
no-crossing/coercivity theorem.  The vanishing theorem below is therefore
conditional but exact within its stated compact Kähler-orbifold category.

---

## 1. The three local objects

### 1.1 Orbifold lines

The local orbifold Picard group is

\[
 \operatorname{Pic}([\mathbb C^2/T^*])
 \simeq\operatorname{Hom}(T^*,\mathbb C^*)
 \simeq\mathbb Z_3.
\]

For \(a=0,1,2\), define

\[
 \mathcal L^{\mathrm{loc}}_a
 =
 [\mathbb C^2\times\mathbb C_{\chi_a}/T^*].
\]

Its restriction to the link \(S^3/T^*\) is the flat boundary line
\(\ell_a\).  The coefficient-line convention has determinant character
\(\chi_a^2=\chi_{2a}\).

### 1.2 Coarse rank-one reflexive modules

The coarse module associated to \(\chi_a\) is

\[
 M_a
 =
 \bigl(\mathcal O_{\mathbb C^2}\otimes\mathbb C_{\chi_a}\bigr)^{T^*}.
\]

It is a maximal Cohen--Macaulay rank-one reflexive module over
\(\mathcal O_{\mathbb C^2/T^*}\).  For \(a=0\), it is the structure sheaf.
For \(a=1,2\), it is not locally free at the singular point.  The choice
between \(\chi_a\) and \(\chi_a^{-1}\) depends on whether one lets \(T^*\)
act on sections or fibres; this merely exchanges the two primitive sectors.

### 1.3 McKay full transforms

Let \(C_1,\ldots,C_6\) be the exceptional curves of the minimal resolution.
The two nontrivial one-dimensional representations of \(T^*\) correspond,
under the \(E_6\) McKay correspondence, to the two minuscule end nodes
\(i_+\) and \(i_-\).  Their tautological/full transforms are line bundles
\(\mathcal R_+\) and \(\mathcal R_-\) satisfying

\[
 c_1(\mathcal R_\pm)\cdot C_i=\delta_{i,i_\pm}.
\]

The trivial module has full transform \(\mathcal O_X\) locally and degree
zero on every \(C_i\).

This identifies the unique \(\pi\)-nef normalization of each local character:

\[
 d_0=0,\qquad d_1=e_+,\qquad d_2=e_-.
\]

Adding an exceptional root changes a resolution line bundle but not its
rank-one reflexive hull downstairs.  The full-transform normalization removes
that ambiguity.

---

## 2. Global construction

Assume that \(X\) is a projective K3, that the \(E_6\) configuration is
contracted algebraically, and that \(E_a\) is a holomorphic line bundle with

\[
 c_1(E_a)=u_a,\qquad u_a^2=-2.
\]

Set

\[
 F_a=(\pi_*E_a)^{**}.
\]

Then \(F_a\) is a rank-one reflexive sheaf on the normal surface \(X_0\),
and it agrees with \(E_a\) away from \(p\).  Its local divisor class at \(p\)
is the image of

\[
 (u_a\cdot C_1,\ldots,u_a\cdot C_6)
\]

in the discriminant group

\[
 E_6^*/E_6\simeq\mathbb Z_3.
\]

If that class is \(a\), then the completed (equivalently, local analytic)
germ of \(F_a\) is \(M_a\); \(M_a\) is not a fibre.  Pulling to the smooth
canonical stack and taking the reflexive hull gives

\[
 \mathcal L_a=(q^*F_a)^{**}.
\]

Locally this is \(\mathcal L_a^{\mathrm{loc}}\), while away from \(p\) it
corresponds to \(E_a\) under the resolution/coarse isomorphism.  It is
therefore a global orbifold coefficient line.  This construction alone does
not say that pulling it back to the resolution recovers the original
\(E_a\).

This construction proves a useful distinction:

- a global **topological** orbifold extension follows by gluing along the
  link;
- a global **holomorphic** orbifold extension follows from an actual
  algebraic line \(E_a\) and contraction \(\pi\), by first forming the
  reflexive coarse sheaf;
- neither follows from the boundary character by itself.

Moreover, the resolution line used to compute cohomology must be the McKay
full transform.  Equivalently,

\[
 E_a\simeq(\pi^*F_a/\mathrm{torsion})^{**}
\]

and its exceptional degrees must be the \(\pi\)-nef vectors above.  A
different extension having the same boundary character need not have the same
cohomology.

---

## 3. Exact finite \(E_6\) lattice calculation

The local character calculation can be made completely finite.  In the
labelling used in the root audit, the positive \(E_6\) Cartan matrix is

\[
 C=
 \begin{pmatrix}
 2&0&-1&0&-1&0\\
 0&2&-1&0&0&-1\\
 -1&-1&2&-1&0&0\\
 0&0&-1&2&0&0\\
 -1&0&0&0&2&0\\
 0&-1&0&0&0&2
 \end{pmatrix}.
\]

It has

\[
 \det C=3,
\qquad
 \operatorname{diag}(C^{-1})
 =
 \left(\frac{10}{3},\frac{10}{3},6,2,\frac43,\frac43\right).
\]

Thus nodes \(5\) and \(6\) are the minuscule nodes, and their fundamental
weights have norm \(4/3\).

Enumerating the \(E_8\) roots in the decomposition

\[
 E_8\supset E_6\oplus A_2
\]

and moving each \(E_6\) component to its dominant Weyl representative gives:

\[
\begin{array}{c|c|c}
 A_2\text{ discriminant class}
 &E_6\text{ dominant Dynkin labels}
 &E_6\text{ norm}\\ \hline
 0 &(0,0,0,0,0,0)&0\\
 1 &(0,0,0,0,0,1)&4/3\\
 2 &(0,0,0,0,1,0)&4/3 .
\end{array}
\]

The two mixed classes have complementary \(A_2\) weight norm \(2/3\), so

\[
 \frac43+\frac23=2,
\]

as required for an \(E_8\) root.

This proves the local statement up to the unavoidable geometry sign:
positive-lattice Dynkin labels become either \(e_\pm\) or \(-e_\pm\) as
degrees on the negative-definite exceptional curves.  The orbifold character
does not choose that sign.  The \(\pi\)-nef McKay transform is the choice
\(+e_\pm\).

It also proves that no further search through the 81 mixed roots is needed.
All roots in a fixed mixed orbit give the same minuscule local module after
\(E_6\) Weyl normalization.  What is not yet fixed is whether the
manuscript's named representative and geometric chamber realize the nef sign.

---

## 4. Orbifold cohomology equals coarse reflexive cohomology

The canonical stack \(\mathcal X_0\) is a smooth proper tame Deligne--Mumford
stack with no codimension-one stack structure.  For a rank-one reflexive
coarse sheaf \(F_a\),

\[
 \mathcal L_a=q^{[*]}F_a=(q^*F_a)^{**}
\]

is rank-one reflexive on a smooth two-dimensional stack, hence invertible.
The equality \(q_*\mathcal L_a=F_a\) is not a formal consequence of exactness.
On a quotient chart

\[
 X_0=\operatorname{Spec}(S^{T^*}),\qquad
 \mathcal X_0=[\operatorname{Spec}S/T^*],
\]

with \(F_a\) represented by the covariant module \(M_{\chi_a}\), one has

\[
 \mathcal L_a\simeq S\otimes\mathbb C_{\chi_a},
 \qquad
 (S\otimes\mathbb C_{\chi_a})^{T^*}\simeq M_{\chi_a},
\]

up to the one declared \(\chi\leftrightarrow\chi^{-1}\) convention.  The
adjunction map is therefore an isomorphism away from and at the quotient
chart; equivalently, it extends uniquely because both sides are reflexive and
the omitted point has codimension two.  Thus

\[
 \boxed{q_*\mathcal L_a\simeq F_a.}
\]

Since all stabilizers are finite and linearly reductive over \(\mathbb C\),
the coarse map \(q\) is cohomologically affine:

\[
 R^iq_*=0\quad(i>0),
\]

and \(q_*\) is exact on coherent sheaves.  The Leray spectral sequence for
\(q\) therefore degenerates and gives

\[
 \boxed{
 H^i(\mathcal X_0,\mathcal L_a)
 \cong H^i(X_0,F_a).}
\]

Choose the canonical Kähler spin lift
\(K_{\mathcal X_0}^{1/2}\simeq\mathcal O\), an orbifold Kähler metric, and the
Chern connection of \(\mathcal L_a\).  Dolbeault resolution gives

\[
 H^{0,i}_{\mathrm{orb}}(\mathcal X_0,\mathcal L_a)
 \cong H^i(\mathcal X_0,\mathcal L_a).
\]

The resulting Kähler Spin\(^c\) Dirac operator (equivalently this chosen spin
Dirac operator on a K3) has

\[
 S^+\otimes\mathcal L_a
 =\Omega^{0,0}(\mathcal L_a)\oplus\Omega^{0,2}(\mathcal L_a),
 \qquad
 S^-\otimes\mathcal L_a=\Omega^{0,1}(\mathcal L_a),
\]

and

\[
 D^+_{\mathcal X_0,\mathcal L_a}
 =
 \sqrt2\bigl(\bar\partial_{\mathcal L_a}
 +\bar\partial_{\mathcal L_a}^*\bigr)\big|_{\mathrm{even}},
\]

so

\[
 \ker D^-_{\mathcal X_0,\mathcal L_a}
 \cong H^{0,1}_{\mathrm{orb}}(\mathcal X_0,\mathcal L_a).
\]

Therefore

\[
 \boxed{
 \operatorname{coker}D^+_{\mathcal X_0,\mathcal L_a}
 \cong H^1(X_0,F_a).}
\]

Here “orbifold \(H^1\)” means ordinary stack/sheaf (or Dolbeault) cohomology,
not Chen--Ruan cohomology.  It is canonically isomorphic to coarse reflexive
\(H^1\) in this tame canonical-stack setting.  Replacing \(F_a\) by an
ordinary line on the coarse space would be wrong in the primitive sectors:
\(F_1,F_2\) are reflexive but not locally free at \(p\).

---

## 5. Resolution, \(R^1\pi_*\), and Leray

### 5.1 Relative vanishing for the McKay normalization

Let \(L\) be a line bundle on the resolution with

\[
 L\cdot C_i\ge0\qquad\text{for all }i.
\]

For a rational surface singularity, relative Lipman vanishing gives

\[
 R^1\pi_*L=0.
\]

For the present \(E_6\) singularity this can also be proved directly.  Let
\(Z\) be the fundamental exceptional cycle.  In the labelling of Section 3,

\[
 Z=2C_1+2C_2+3C_3+2C_4+C_5+C_6,
\]

and

\[
 (Z\cdot C_1,\ldots,Z\cdot C_6)=(0,0,0,-1,0,0).
\]

After shrinking to an affine neighbourhood of \(p\), the
\(\mathfrak m_p\)-adic thickenings and the thickenings \(nZ\) are cofinal:
their defining ideals have the same radical, the ideal of the exceptional
fibre, so Noetherianity gives mutually bounding powers.  Formal functions may
therefore be computed on \(nZ\):

\[
 \widehat{(R^1\pi_*L)_p}
 \cong\varprojlim_n H^1(nZ,L|_{nZ}).
\]

For each \(n\ge0\), the successive thickening sequence is

\[
 0\longrightarrow L(-nZ)|_Z
 \longrightarrow L|_{(n+1)Z}
 \longrightarrow L|_{nZ}
 \longrightarrow0.
\]

It remains to show \(H^1(Z,L(-nZ)|_Z)=0\).  Build \(Z\) from zero by adding
the components in the Artin computation sequence

\[
 4,3,1,5,2,6,3,1,2,3,4.
\]

Each node occurs with exactly its coefficient in \(Z\).  If \(Z_{j-1}\) is
the partial cycle before adding \(C_{i_j}\), the relevant quotient is a line
on \(C_{i_j}\simeq\mathbb P^1\) of degree

\[
 L\cdot C_{i_j}
 -nZ\cdot C_{i_j}
 -Z_{j-1}\cdot C_{i_j}\ge-1.
\]

The last inequality follows directly along the displayed sequence from
\(L\cdot C_i\ge0\), \(-Z\cdot C_i\ge0\), and
\(Z_{j-1}\cdot C_{i_j}\le1\).  Since
\(H^1(\mathbb P^1,\mathcal O(d))=0\) for \(d\ge-1\), induction along the
computation sequence gives

\[
 H^1(Z,L(-nZ)|_Z)=0.
\]

Induction in the thickening exact sequence then gives

\[
 H^1(nZ,L|_{nZ})=0
\]

for all \(n\).  Thus the completed coherent stalk vanishes.  Completion of a
Noetherian local ring is faithfully flat, so the stalk itself vanishes and
\(R^1\pi_*L=0\).

For the trivial local character the relative line is locally trivial and
\(R^1\pi_*\mathcal O_X=0\) is exactly the rational-singularity property.
For the two primitive characters the McKay degrees are \(e_+\) and \(e_-\),
so the same vanishing applies.

The sign matters.  A representative with degree \(-e_\pm\) is not
\(\pi\)-nef, and the preceding argument does not apply.  It must first be
replaced by its McKay full transform.  Conversely, \(\pi\)-nefness proves
relative \(R^1\)-vanishing but does not prove
\(\pi_*E_a=F_a\); that equality separately requires the genuine
full-transform hypothesis.

### 5.2 Leray

Suppose \(E_a\) is the full transform of \(F_a\).  Then

\[
 \pi_*E_a=F_a,
\qquad
 R^1\pi_*E_a=0.
\]

The Leray sequence gives

\[
 \boxed{
 H^1(X_0,F_a)\cong H^1(X,E_a).}
\]

Thus no new “singular \(H^1\)” is created at the \(E_6\) point for the
McKay-normalized lines.  Possible jumping under contraction is excluded here
by the explicit \(R^1\)-vanishing; it remains possible for a non-nef
resolution extension.

---

## 6. The rigid-root calculation

On a complex K3,

\[
 \chi(E_a)
 =
 2+\frac12c_1(E_a)^2
 =
 1.
\]

Serre duality gives

\[
 h^2(E_a)=h^0(E_a^{-1}),
\]

and therefore

\[
 h^1(E_a)
 =
 h^0(E_a)+h^0(E_a^{-1})-1.
\]

Assume that exactly one sign of \(u_a\) is represented by a rigid effective
\((-2)\)-divisor.  Then

\[
 h^0(E_a)=1,\qquad h^0(E_a^{-1})=0
\]

after choosing that sign, and hence

\[
 H^1(X,E_a)=0.
\]

Combining Sections 4 and 5 proves:

### Theorem 6.1 (conditional orbifold root-line vanishing)

Let \(\pi:X\to X_0\) be a proper algebraic contraction from a projective K3
which contracts the selected \(E_6\) configuration, and let
\(q:\mathcal X_0\to X_0\) be the smooth canonical stack.  For \(a=0,1,2\),
let \(F_a\) be rank-one reflexive sheaves and assume:

1. \(E_a=\pi^\dagger F_a\in\operatorname{Pic}(X)\) and
   \(c_1(E_a)^2=-2\);
2. the local germ of \(F_a\) is the covariant module for \(\chi_a\);
3. \(E_a\) is the \(\pi\)-nef McKay full transform, with exceptional degree vector
   \(0,e_+,e_-\), respectively;
4. exactly one of \(E_a,E_a^{-1}\) is a rigid effective root line.

Define

\[
 \mathcal L_a=q^{[*]}F_a=(q^*F_a)^{**}.
\]

Then

\[
 R^1\pi_*E_a=0
\]

and

\[
 \boxed{
 H^{0,1}_{\mathrm{orb}}(\mathcal X_0,\mathcal L_a)
 =
 H^1(X_0,F_a)
 =
 H^1(X,E_a)
 =
 0.}
\]

Consequently the canonical Kähler-spin-lift coefficient-line Dirac operator
with the Chern connection is surjective and has one-dimensional positive
kernel:

\[
 \dim\ker D^+_{\mathcal X_0,\mathcal L_a}=1,
\qquad
 \operatorname{coker}D^+_{\mathcal X_0,\mathcal L_a}=0.
\]

This is a theorem about the compact Kähler-orbifold operator.  It transfers
exactly to a cut problem only when the cut uses that same operator and its
genuine Calderón space.  The radial metric

\[
 dr^2+f(r)^2g_{S^3/T^*},
\qquad
 f(r)=r\ \text{near }0,\quad f(r)=1\ \text{near the seam},
\]

does give an explicit spectral transmission half-space, but is generally not
Kähler.  Index is preserved along a metric/connection deformation to this
productized operator; the separate kernel and cokernel dimensions need not be.
Actual-kernel transfer therefore requires a uniform coercive gap/no-crossing
theorem.  Only after that step does the sign comparison with the named Wilson
APS domain arise: the transmission half agrees with named APS for
\(B_{\mathrm{named},W}=-B_{W,\mathrm{out}}\), while the standard
outward-\(W\) convention gives the opposite spectral half.

---

## 7. Exact Kawasaki check

For an isolated quotient \([\mathbb C^2/T^*]\) and a one-dimensional
character \(\chi_a\), the local Kawasaki correction to holomorphic
Riemann--Roch is

\[
 \delta_a
 =
 \frac1{|T^*|}
 \sum_{g\ne1}
 \frac{\operatorname{tr}\chi_a(g)}
      {\det_{\mathbb C}(1-g^{-1})}.
\]

Because \(T^*\subset SU(2)\),

\[
 \det(1-g^{-1})=\det(1-g)=2-\operatorname{tr}g.
\]

Replacing \(g\) by \(g^{-1}\) in the numerator is the other common
convention; it only exchanges \(\chi_1,\chi_2\), whose corrections coincide.
For the link oriented as the boundary of the quotient ball/cap and the
matching tangential operator, the convention-safe APS relation is

\[
 \delta_a=\frac{\eta(B_{\chi_a})+h(B_{\chi_a})}{2}.
\]

The round link has positive scalar curvature and the coefficient lines are
flat, so the Lichnerowicz formula gives \(h(B_{\chi_a})=0\).  Hence, in this
cap orientation,

\[
 \delta_a=\frac12\eta(\chi_a).
\]

For the complementary Wilson orientation the tangential operator changes
sign, and the same equality reads

\[
 \delta_a=-\frac12\eta(B_{W,\chi_a}).
\]

Using

\[
 \eta(\chi_0)=\frac{167}{144},
\qquad
 \eta(\chi_1)=\eta(\chi_2)=-\frac{25}{144},
\]

gives

\[
 \boxed{
 \delta_0=\frac{167}{288},
 \qquad
 \delta_1=\delta_2=-\frac{25}{288}.}
\]

In particular,

\[
 \delta_1-\delta_0
 =
 \delta_2-\delta_0
 =
 -\frac23,
\]

which is the half-rho/discriminant fraction already seen in the APS ledger.
Reversing the link orientation moves the corresponding sign into the APS
boundary term; it does not change the integer index.

There is also an absolute check.  Since the \(E_6\) point is rational,
\(\chi(\mathcal O_X)=\chi(\mathcal O_{\mathcal X_0})=2\).  Therefore the
identity-sector Todd integral is

\[
 \int_{\mathcal X_0}^{\mathrm{id}}\operatorname{Td}
 =
 2-\delta_0
 =
 \frac{409}{288}.
\]

For the trivial-character root, the rational self-intersection downstairs is

\[
 \bar u_0^2=-2.
\]

Thus

\[
 \frac{409}{288}
 +\frac12(-2)
 +\frac{167}{288}
 =1.
\]

For either primitive character, the full-transform degree is a minuscule
vector \(d\), with

\[
 d^TC^{-1}d=\frac43.
\]

The rational self-intersection on the contracted surface is

\[
 \bar u_a^2
 =
 u_a^2+d^TC^{-1}d
 =
 -2+\frac43
 =
 -\frac23.
\]

Therefore

\[
 \frac{409}{288}
 +\frac12\left(-\frac23\right)
 -\frac{25}{288}
 =
 1.
\]

So Kawasaki Riemann--Roch gives, exactly,

\[
 \boxed{\chi_{\mathrm{orb}}(\mathcal X_0,\mathcal L_a)=1}
\]

in all three sectors.  The orbifold index-one claim is arithmetically
consistent, including its local correction.  As always, index one alone does
not imply \(H^1=0\); it permits

\[
 (h^0+h^2,h^1)=(1+r,r).
\]

The rigid-root theorem is what forces \(r=0\).

---

## 8. Why the present inputs do not yet prove the hypotheses

### 8.1 Boundary data do not choose the full transform

The character \(\chi_a\) records only a class in

\[
 E_6^*/E_6\simeq\mathbb Z_3.
\]

It does not select an integral lift, a Weyl chamber, or a sign.  Many
resolution line bundles have the same boundary character.  The local McKay
construction supplies the preferred \(\pi\)-nef lift, but the programme must
identify the named coefficient root with that lift.

### 8.2 The wall does not choose effectivity

The condition

\[
 \Sigma\perp E_6
\]

sets the FI parameters to zero.  It does not orient a resolution chamber.
Riemann--Roch ensures that one of \(u_a,-u_a\) is effective, but it does not
by itself show that the effective divisor is unique and rigid.  The
calculation needed for vanishing is

\[
 h^0(E_a)+h^0(E_a^{-1})=1,
\]

not merely \(u_a^2=-2\).

### 8.3 Root norm is insufficient

On an elliptic K3 with fibre \(F\) and a \((-2)\)-component \(C\) of a
reducible fibre,

\[
 E_n=\mathcal O_X(C+nF)
\]

satisfies

\[
 c_1(E_n)^2=-2,
\qquad
 \chi(E_n)=1,
\qquad
 h^1(E_n)=n.
\]

Thus a root norm and index one do not force cokernel vanishing.  More
generally, tensoring by a square-zero class orthogonal to the chosen root and
trivial in the local discriminant group preserves both root norm and boundary
character whenever such a class is present.  The missing rigidity statement
is genuine global geometry.

### 8.4 The full-\(E_8\) compatibility warning

If the stronger condition

\[
 \Sigma\perp E_8
\]

is interpreted literally on one algebraic K3 and the nef, big/semiample
contraction class \(H\) is the Kähler direction contained in that same
\(\Sigma\), then \(H\perp E_8\).  Riemann--Roch makes one sign of every
\(E_8\) root effective, and every such effective divisor belongs to
\(\operatorname{Null}(H)\).  The contraction therefore contains a connected
\(E_8\) ADE component, not merely an isolated \(E_6\) quotient cone.  There
may be additional disjoint null components, so this need not be the only
singularity.

That matters because the \(E_8\) link has binary icosahedral isotropy, whose
abelianization is trivial; it does not carry the three \(T^*\) characters.
Therefore the exact \(E_6\)-cone proof must keep one of the following
interpretations explicit:

1. only the \(E_6\) configuration is geometrically contracted, while the
   complementary \(A_2\)/colour datum is an external boundary or fibre datum;
2. a second, partial-\(E_6\) geometry is related to the \(E_8\) lattice ledger
   by an explicit correspondence;
3. the whole \(E_8\) is contracted, in which case the local group and the
   three-character argument must be replaced.

A partial \(E_6\) contraction is coherent only after replacing the literal
one-geometry condition by \(H\perp E_6\) with \(H\) generic on the remaining
\(E_8\) roots.  Treating colour \(A_2\) as external is instead a
two-geometry/fibre construction.  The current package moves between these
possibilities and the full-\(E_8\) language.  That compatibility choice must
be fixed before the orbifold line can be called canonical.

---

## 9. Exact remaining work

The abstract finite lattice question is now closed: the explicit
\(E_8\) enumeration constructs one fixed \(E_6\) chamber with simultaneous
\(0,e_+,e_-\) representatives.  The remaining cohomological question is a
global geometric selection problem.  Choose:

- one marked projective K3 \(X\);
- one nef contraction class producing exactly the intended \(E_6\) point;
- one ordered set of exceptional curves \(C_1,\ldots,C_6\);
- three actual holomorphic coefficient roots \(u_0,u_1,u_2\);
- one convention identifying discriminant classes with
  \(\chi_0,\chi_1,\chi_2\).

Then compute:

\[
 d_a=(u_a\cdot C_1,\ldots,u_a\cdot C_6).
\]

The required result is

\[
 d_0=0,\qquad d_1=e_+,\qquad d_2=e_-
\]

after one globally declared inversion of the two primitive characters, not
after an independent sign change in each sector.

Next enumerate the positive roots in the selected effective ADE chamber and
verify that the effective sign of each \(u_a\) has a unique ADE divisor.  This
is equivalent to

\[
 h^0(E_a)+h^0(E_a^{-1})=1.
\]

Finally verify that the contraction is really partial \(E_6\), rather than
the full \(E_8\) contraction.  These are lattice/divisor calculations plus a
genuine choice of algebraic geometry; no new eta invariant, APS index, or
\(K\)-theory reformulation will substitute for them.

If these checks pass, Theorem 6.1 proves compact Kähler-orbifold
\(H^{0,1}\)-vanishing and hence the \((1,0)\) kernel/cokernel dimensions for
that operator.  Reaching a Wilson operator then requires one further analytic
choice:

1. cut the unchanged Kähler operator and use its genuine Calderón space; or
2. deform to the radial/product operator and prove a uniform spectral gap or
   direct coercivity along the deformation.

Only after route 2 is complete can the cap-oriented versus outward-\(W\) APS
sign comparison identify the result with a named spectral projector.  If the
global geometric checks fail, a different McKay-normalized extension can
still have index one, but the present root lines do not acquire a cokernel
theorem.

---

## 10. Final status

The exact-cone approach has not hit an analytic wall at the level of
orbifold sheaf cohomology.  Its status is:

| Item | Status |
|---|---|
| Local extension of \(\chi_a\) | Proved |
| Coarse rank-one reflexive module | Constructed |
| Global orbifold line from a reflexive coarse sheaf | Constructed on the smooth canonical stack |
| Arbitrary resolution root is its full transform | False without the full-transform hypothesis |
| Orbifold \(H^1\) versus coarse reflexive \(H^1\) | Canonically identical |
| Primitive McKay degree vectors | Exactly \(e_+,e_-\), up to the common sign convention |
| One fixed chamber with simultaneous \(0,e_+,e_-\) representatives | Constructed explicitly |
| \(R^1\pi_*E_a\) | Vanishes for the \(\pi\)-nef full transforms |
| Kawasaki index | Exactly \(1\) in all three sectors |
| \(H^{0,1}_{\mathrm{orb}}=0\) | Proved under rigid-root/full-transform hypotheses |
| Named global roots satisfy those hypotheses | Not yet selected/proved |
| Partial \(E_6\) contraction compatible with full \(E_8\) language | Must be fixed |
| Kähler-orbifold kernel transfers to its own cut Calderón problem | Exact |
| Transfer through radial productization | Unproved; needs no-crossing/coercivity |
| Transfer to the named Wilson APS kernel | Also needs the boundary-sign/domain comparison |

The sharp conclusion is therefore:

\[
 \boxed{
 \text{McKay full transform}
 +\text{rigid effective root}
 \Longrightarrow
 H^{0,1}_{\mathrm{orb}}=0,}
\]

but

\[
 \boxed{
 \text{root norm}
 +\text{boundary character}
 +\text{index one}
 \not\Longrightarrow
 H^{0,1}_{\mathrm{orb}}=0.}
\]

The crux is no longer an unspecified cokernel theorem.  It is the concrete
selection of one holomorphic partial-contraction chamber and the verification
that the three named coefficient roots are its rigid, \(\pi\)-nef McKay
transforms.
