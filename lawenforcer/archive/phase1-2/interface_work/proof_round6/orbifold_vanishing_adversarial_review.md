# Adversarial review of `orbifold_root_line_vanishing.md`

## Verdict

The central **conditional cohomological theorem is defensible**, but several
bridges are presently asserted more broadly than proved.

The following parts check out:

1. on the smooth canonical stack of an \(E_6\) quotient singularity, a
   rank-one reflexive coarse sheaf has an invertible reflexive pullback;
2. for an ADE, hence rational, surface singularity, an invertible
   \(\pi\)-nef full transform satisfies \(R^1\pi_*L=0\);
3. the Kähler Dolbeault--Dirac identification is correct after fixing the
   canonical spin lift and Chern connection;
4. the Kawasaki numbers
   \[
   \delta_0=\frac{167}{288},\qquad
   \delta_1=\delta_2=-\frac{25}{288}
   \]
   and the resulting compact-orbifold index \(1\) are arithmetically correct.

The most important unresolved compatibility is not the relative-vanishing
theorem. It is the passage from the **Kähler orbifold Dirac operator**, whose
kernel is computed by Dolbeault cohomology, to the **radially productized
cone/Wilson operator**, whose explicit transmission space is used later. The
radial interpolation \(dr^2+f(r)^2g_M\), with \(f=r\) near the cone point and
\(f=1\) near the seam, is generally not Kähler. Index is preserved under that
metric change, but separate kernel and cokernel dimensions need not be.

There is also a genuine \(E_6/E_8\) fork: if the contraction class occurring
in the literal hyperkähler condition \(\Sigma\perp E_8\) is nef and big, it
forces an \(E_8\) ADE component, not a partial \(E_6\) contraction. The
three-character \(T^*\) argument then disappears.

## 1. Reflexive pullback to the canonical stack

### 1.1 The construction is valid, but only in the stated canonical setting

For a normal quotient surface \(X_0\) and its **smooth canonical stack**
\[
q:\mathcal X_0\longrightarrow X_0,
\]
the construction
\[
q^{[*]}F:=(q^*F)^{**}
\]
takes a rank-one reflexive sheaf \(F\) to a rank-one reflexive sheaf on a
smooth two-dimensional stack, hence to an invertible sheaf. Locally, if
\[
X_0=\operatorname{Spec}(S^{T^*}),\qquad
\mathcal X_0=[\operatorname{Spec}S/T^*],
\]
and \(F=M_{\chi}\), then
\[
\left(S\otimes_{S^{T^*}}M_\chi\right)^{**}
\simeq S\otimes\mathbb C_\chi
\]
up to the declared \(\chi\leftrightarrow\chi^{-1}\) convention.

This conclusion would be false for an arbitrary singular stack. The draft
should state explicitly that it uses the smooth canonical stack, with no
codimension-one stack structure.

### 1.2 Exactness of \(q_*\) does not by itself prove \(q_*\mathcal L=F\)

The equality at lines 347--351 needs its own lemma. The adjunction morphism
\[
F\longrightarrow q_*q^{[*]}F
\]
is an isomorphism away from the quotient point. On the quotient chart its
target is
\[
(S\otimes\mathbb C_\chi)^{T^*}=M_\chi.
\]
Both sides are reflexive, so the isomorphism extends uniquely across the
codimension-two point. This proves
\[
q_*q^{[*]}F\simeq F.
\]
Without reflexivity, pull--double-dual--push generally returns \(F^{**}\),
not \(F\).

Once that lemma is supplied, tameness in characteristic zero makes \(q_*\)
exact on quasi-coherent, hence coherent, sheaves and gives
\[
R^iq_*=0,\qquad
H^i(\mathcal X_0,q^{[*]}F)\simeq H^i(X_0,F).
\]
Thus this bridge is valid and is not the obstruction.

### 1.3 Algebraic versus analytic hypotheses must be made consistent

Theorem 6.1 assumes only a complex K3 and a holomorphic contraction, whereas
Section 4 invokes a proper tame algebraic Deligne--Mumford stack. An \(E_6\)
configuration may occur on a nonprojective K3. The theorem should therefore
either:

- assume \(X\) is projective and \(\pi\) is algebraic; or
- work throughout with the compact complex analytic orbifold, prove exactness
  locally by the Reynolds operator, and invoke analytic Leray and orbifold
  Dolbeault theory.

The notation \(F_a|_p\simeq M_a\) is also ill-typed: \(M_a\) is a local MCM
module, not the fibre at \(p\). It should refer to the analytic, étale, or
completed local germ of \(F_a\).

## 2. Full transforms, pushforward, and relative vanishing

### 2.1 The \(\pi\)-nef vanishing claim is correct for ADE

For a proper resolution of a rational surface singularity and an invertible
sheaf \(L\) satisfying
\[
L\cdot C_i\geq0
\]
on every exceptional component, the Lipman--Laufer criterion gives
\[
\boxed{R^1\pi_*L=0.}
\]
An \(E_6\) Du Val point satisfies the required rationality hypotheses.
Full-transform status is not needed for this vanishing theorem itself; it is
what supplies the degree vectors \(0,e_+,e_-\) and hence \(\pi\)-nefness.

### 2.2 The formal-functions proof is incomplete, not false

Formal functions initially gives the inverse limit over the
scheme-theoretic \(\mathfrak m\)-adic fibres, not automatically over \(nZ\).
The proof must:

1. shrink to an affine or Stein neighbourhood of \(p\);
2. prove that the filtrations
   \(\{\mathfrak m^n\mathcal O_X\}\) and
   \(\{\mathcal O_X(-nZ)\}\) are cofinal;
3. use
   \[
   0\to L(-nZ)|_Z
     \to L|_{(n+1)Z}
     \to L|_{nZ}\to0;
   \]
4. prove \(H^1(Z,L(-nZ)|_Z)=0\) by an Artin computation sequence;
5. use faithfulness of completion for the coherent module
   \(R^1\pi_*L\), which is supported at \(p\).

For the displayed \(E_6\) labelling,
\[
Z=2C_1+2C_2+3C_3+2C_4+C_5+C_6,
\qquad
Z\cdot(C_1,\ldots,C_6)=(0,0,0,-1,0,0).
\]
The relevant layer has component degrees
\[
L\cdot C_i-nZ\cdot C_i\geq0.
\]
An explicit computation sequence, for example
\[
4,3,1,5,2,6,3,1,2,3,4,
\]
reduces each quotient to a line on \(\mathbb P^1\) of degree at least
\(-1\), proving the required \(H^1\)-vanishing. The complete argument is
written in Appendix A below. Thus the proposed proof can be completed, but
the current phrase "using an Artin computation sequence" does not yet contain
that proof.

### 2.3 \(\pi\)-nefness does not imply \(\pi_*E=F\)

The equality
\[
\pi_*E_a=F_a
\]
requires the genuine full-transform hypothesis. It does not follow merely
from \(\pi\)-nefness or from defining
\[
F_a=(\pi_*E_a)^{**}.
\]
For example, on the blow-up of a smooth point,
\(\mathcal O(-E_{\rm exc})\) is relatively nef but pushes forward to the
nonreflexive ideal of the point.

The clean formulation starts with a rank-one reflexive \(F\) and defines
\[
E=\pi^\dagger F:=(\pi^*F/\mathrm{torsion})^{**}.
\]
For the genuine full transform, the adjunction maps and codimension-two
reflexive extension give \(\pi_*E=F\). If \(E\) is additionally \(\pi\)-nef,
then \(R^1\pi_*E=0\), and Leray gives
\[
H^1(X,E)\simeq H^1(X_0,F).
\]
The named \(E_a\) still have to be proved to equal these full transforms.

## 3. Dolbeault--Dirac statement

The displayed formula is correct after specifying the operator. On the
orbifold K3, choose the canonical spin lift
\(K_{\mathcal X_0}^{1/2}\simeq\mathcal O\), the orbifold Kähler metric, and
the Chern connection of \(\mathcal L_a\). Then
\[
S^+\otimes\mathcal L_a
=\Omega^{0,0}(\mathcal L_a)\oplus\Omega^{0,2}(\mathcal L_a),
\qquad
S^-\otimes\mathcal L_a=\Omega^{0,1}(\mathcal L_a),
\]
and
\[
D^+
=\sqrt2(\bar\partial_{\mathcal L_a}
          +\bar\partial_{\mathcal L_a}^*)\big|_{\mathrm{even}}.
\]
Consequently
\[
\operatorname{coker}D^+
\simeq\ker D^-
\simeq\mathcal H^{0,1}(\mathcal L_a)
\simeq H^{0,1}(\mathcal X_0,\mathcal L_a).
\]

Calling this simply "the spin Dirac" silently fixes the spin lift; another
two-torsion spin structure would tensor the coefficient line. Also,
"orbifold \(H^{0,1}\)" here means ordinary Dolbeault/sheaf cohomology of the
stack, not Chen--Ruan orbifold cohomology.

## 4. Kähler cohomology versus the radial Wilson collar

This is the principal analytic gap in the claimed transfer at lines 575--586.
The Dolbeault calculation controls the Dirac operator of a Kähler orbifold
metric. The explicit cone-to-product construction used elsewhere takes
\[
g_f=dr^2+f(r)^2g_{S^3/T^*},
\qquad
f(r)=r\ \text{near }0,\quad f(r)=1\ \text{near the seam}.
\]
For the standard quotient complex structure this metric is generally not
Kähler unless the conic relation is retained. Therefore the same operator
cannot simultaneously be identified with Dolbeault cohomology and with the
explicit productized radial transmission problem without another theorem.

There are two honest routes:

1. retain a globally Kähler orbifold metric and use its actual Calderón
   space on the cut boundary; or
2. productize the metric and prove a uniform spectral gap or direct
   cokernel-vanishing theorem along the deformation.

Index invariance is insufficient: kernel and cokernel can jump together by
\((r,r)\). Hence Theorem 6.1 proves compact Kähler-orbifold vanishing, but
does not yet prove vanishing for the named radially productized Wilson
operator.

## 5. Kawasaki correction and the claimed index

### 5.1 Numerical correction: correct

A convention-safe local term is
\[
\delta_\rho
=\frac1{|T^*|}
 \sum_{g\ne1}
 \frac{\operatorname{tr}\rho(g)}
      {\det_{\mathbb C}(1-g^{-1})}.
\]
Some conventions put \(\rho(g^{-1})\) in the numerator instead. Since
\(T^*\subset SU(2)\),
\[
\det(1-g^{-1})=\det(1-g),
\]
and inversion merely exchanges \(\chi_1\) and \(\chi_2\). Their sums agree.
Thus the three displayed values are robust.

### 5.2 The half-eta identity needs orientation and kernel terms

The precise relation is
\[
\delta_\rho=\frac{\eta(B_\rho)+h(B_\rho)}2
\]
for the link oriented as the boundary of the quotient ball/cap and for the
matching induced tangential operator and spin lift. On the round
\(S^3/T^*\), positive scalar curvature and a flat coefficient line imply
\(h(B_\rho)=0\), so
\[
\delta_\rho=\frac12\eta(B_\rho)
\]
is valid in that convention.

For the complementary Wilson orientation the tangential operator changes
sign, so the same statement reads
\[
\delta_\rho=-\frac12\eta(B_{W,\rho}).
\]
The unqualified sentence \(\delta=\eta/2\) should therefore be replaced by
the orientation-labelled formula. The Kawasaki calculation establishes the
compact orbifold index, not the index or kernels of a differently oriented
or differently domain-realized Wilson operator.

### 5.3 Identity-sector arithmetic: correct under the one-\(E_6\)-point model

For one \(E_6\) point,
\[
\chi(\mathcal O_{\mathcal X_0})=2
\]
and hence
\[
\int_{\mathcal X_0}^{\mathrm{id}}\operatorname{Td}
=2-\delta_0=\frac{409}{288}.
\]
With exceptional intersection matrix \(-C\) and
\(d_i=u\cdot C_i\), the Mumford/orbifold square is
\[
\bar u^2=u^2+d^TC^{-1}d.
\]
Thus
\[
\bar u_0^2=-2,\qquad
\bar u_1^2=\bar u_2^2=-2+\frac43=-\frac23.
\]
The two arithmetic checks are indeed
\[
\frac{409}{288}-1+\frac{167}{288}=1,
\]
and
\[
\frac{409}{288}-\frac13-\frac{25}{288}=1.
\]
There is no numerical error here. This index-one result still does not imply
cokernel vanishing without the rigid-root/full-transform theorem.

## 6. The \(E_6\) versus \(E_8\) warning

The group-theoretic conclusion is correct:
\[
(2T)_{\mathrm{ab}}\simeq\mathbb Z_3,
\qquad
(2I)_{\mathrm{ab}}=0,
\]
equivalently
\[
E_6^*/E_6\simeq\mathbb Z_3,
\qquad
E_8^*/E_8=0.
\]
Thus an \(E_6\) quotient has three rank-one local sectors, while a full
\(E_8\) quotient has only the trivial local character. "Binary icosahedral
isotropy of the link" should more precisely say the local quotient group, or
the fundamental group of the link.

The geometric warning should be sharpened. If the nef and big/semiample
contraction class \(H\) is the Kähler direction in a literal
\(\Sigma\perp E_8\), then \(H\perp E_8\). Riemann--Roch makes one sign of
every \(E_8\) root effective, and every such effective divisor lies in
\(\operatorname{Null}(H)\). The contraction therefore contains a connected
\(E_8\) ADE component. There may be additional orthogonal components, so it
need not be the only singularity.

Accordingly:

- a partial \(E_6\) contraction is possible if \(H\perp E_6\) but is generic
  on the other \(E_8\) roots;
- it is not compatible with literal hyperkähler
  \(\Sigma\perp E_8\) when \(\Sigma\) contains that same \(H\);
- treating the complementary \(A_2\) datum as external is coherent only
  after abandoning a literal one-K3 \(E_8\) realization;
- a "chamber choice" alone cannot evade the implication
  \(H\perp E_8\Rightarrow E_8\subset\operatorname{Null}(H)\).

If the full \(E_8\) is contracted, the local group, Kawasaki correction,
identity-sector ledger, and three-character construction must all be
recomputed; the \(E_6\) index-one calculation cannot simply be retained.

## 7. What the expanded verifier does and does not prove

The expanded \(126/126\) verifier supplies a useful new finite result. In one
fixed abstract \(E_6\) Weyl chamber it constructs explicit representatives
whose Dynkin-label vectors are
\[
0,\qquad e_+,\qquad e_-.
\]
This discharges the **existence of a simultaneous fixed-chamber lattice
triple**. It is stronger than merely checking the three Weyl orbits
separately.

It does not by itself prove that those three vectors are the manuscript's
three global holomorphic Chern classes on one marked K3. Nor does a lattice
verifier prove:

1. that the chosen classes are the reflexive full transforms
   \(\pi^\dagger F_a\) for the selected holomorphic contraction;
2. that the selected sign is effective and rigid;
3. that the contraction polarization is positive on all unwanted
   \(E_8\setminus E_6\) roots;
4. that the Kähler and productized Wilson operators have identical kernels.

Accordingly, the finite local McKay representative problem is now solved,
while the global geometric realization and analytic transfer remain
conditional.

## 8. Corrected theorem boundary

After the preceding repairs, the defensible theorem is:

> Let \(q:\mathcal X_0\to X_0\) be the smooth canonical stack of a proper
> algebraic K3 surface with exactly the selected \(E_6\) quotient point (or
> work in a fully stated analytic analogue). Let \(F_a\) be rank-one reflexive
> sheaves and let \(E_a=\pi^\dagger F_a\) be their invertible, \(\pi\)-nef
> full transforms. If each chosen root line has
> \(h^0(E_a)+h^0(E_a^{-1})=1\), then
> \[
> H^{0,1}(\mathcal X_0,q^{[*]}F_a)=0
> \]
> and the corresponding **Kähler orbifold** Dirac operator is surjective with
> one-dimensional positive kernel.

What remains unproved is:

1. that the fixed-chamber representatives found by the verifier are the
   manuscript's named global roots and are precisely the full transforms
   \(\pi^\dagger F_a\);
2. that they satisfy the rigid-effectivity condition in one common chamber;
3. that the selected geometry is genuinely a partial \(E_6\), rather than
   the full \(E_8\), contraction;
4. that the Kähler orbifold operator and the named radial/product Wilson
   realization have the same actual kernels.

The first three are finite/global geometric selection problems. The fourth
is an analytic metric-and-domain comparison and cannot be replaced by the
index calculation.

## Appendix A. Complete \(E_6\) formal-functions proof

Let \(\pi:X\to\operatorname{Spec}R\) be the minimal resolution of the
isolated \(E_6\) rational double point, let \(\mathfrak m\) be its maximal
ideal, and let \(L\) be invertible with
\[
L\cdot C_i\geq0\qquad(1\leq i\leq6).
\]
All assertions below are local near the exceptional fibre.

### A.1 Cofinality of the two formal neighbourhood systems

Let \(E_{\mathrm{red}}=\bigcup_iC_i\) and let \(Z\) be the fundamental cycle.
The coherent ideals
\[
\mathfrak m\mathcal O_X
\quad\text{and}\quad
\mathcal O_X(-Z)
\]
have the same radical, namely the ideal of \(E_{\mathrm{red}}\). On a
Noetherian space, powers of two coherent ideals with the same radical are
cofinal. Hence there are positive integers \(a,b\) such that
\[
(\mathfrak m\mathcal O_X)^a\subseteq\mathcal O_X(-Z),
\qquad
\mathcal O_X(-bZ)\subseteq\mathfrak m\mathcal O_X,
\]
and iteration shows that the \(\mathfrak m\)-adic thickenings and the
thickenings \(nZ\) define the same formal completion.

The theorem on formal functions therefore gives
\[
\widehat{(R^1\pi_*L)}_{\mathfrak m}
\simeq
\varprojlim_n H^1(nZ,L|_{nZ}).
\tag{A.1}
\]

### A.2 Vanishing on one fundamental cycle

In the labelling of the draft,
\[
Z=2C_1+2C_2+3C_3+2C_4+C_5+C_6.
\]
Put \(D_0=0\) and successively add the components in the order
\[
(i_1,\ldots,i_{11})
=(4,3,1,5,2,6,3,1,2,3,4),
\qquad
D_j=D_{j-1}+C_{i_j}.
\]
Then \(D_{11}=Z\). Direct use of the displayed \(E_6\) intersection matrix
shows
\[
D_{j-1}\cdot C_{i_j}\in\{0,1\}
\qquad(1\leq j\leq11).
\tag{A.2}
\]

Let \(M\) be any line bundle with \(M\cdot C_i\geq0\) for all \(i\). At the
\(j\)-th step there is an exact sequence
\[
0\longrightarrow
M(-D_{j-1})|_{C_{i_j}}
\longrightarrow M|_{D_j}
\longrightarrow M|_{D_{j-1}}
\longrightarrow0.
\tag{A.3}
\]
The left term has degree
\[
M\cdot C_{i_j}-D_{j-1}\cdot C_{i_j}\geq-1.
\]
It therefore has vanishing \(H^1\) on \(C_{i_j}\simeq\mathbb P^1\).
Starting from \(D_0=0\), the long exact sequences of (A.3) prove
\[
H^1(Z,M|_Z)=0.
\tag{A.4}
\]

### A.3 Induction over all thickenings

For each \(n\geq0\), put \(M_n=L(-nZ)\). Since \(Z\) is anti-nef,
\[
M_n\cdot C_i
=L\cdot C_i-nZ\cdot C_i\geq0.
\]
Equation (A.4) gives
\[
H^1(Z,L(-nZ)|_Z)=0.
\tag{A.5}
\]
The thickening sequence
\[
0\longrightarrow L(-nZ)|_Z
\longrightarrow L|_{(n+1)Z}
\longrightarrow L|_{nZ}
\longrightarrow0
\tag{A.6}
\]
and induction from \(n=1\) now yield
\[
H^1(nZ,L|_{nZ})=0
\qquad(n\geq1).
\tag{A.7}
\]

### A.4 Faithful completion

The coherent sheaf \(R^1\pi_*L\) is supported at the isolated point \(p\).
Its stalk \(N=(R^1\pi_*L)_p\) is a finite \(R_{\mathfrak m}\)-module.
Equations (A.1) and (A.7) give \(\widehat N=0\). Completion of a Noetherian
local ring is faithfully flat on finite modules, so \(N=0\). Away from \(p\),
\(\pi\) is an isomorphism. Therefore
\[
\boxed{R^1\pi_*L=0.}
\]

This proves the relative-vanishing step directly for the displayed \(E_6\)
configuration. It does not prove \(\pi_*L=F\); that separate equality still
requires \(L=\pi^\dagger F\), the genuine full-transform hypothesis from
Section 2.3.
