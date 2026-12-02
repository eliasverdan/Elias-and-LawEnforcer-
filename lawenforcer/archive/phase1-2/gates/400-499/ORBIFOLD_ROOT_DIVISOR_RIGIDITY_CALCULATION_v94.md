# Exact root-divisor calculation for orbifold coercivity

## Result

There is a concrete marked algebraic K3 carrying the partial \(E_6\)
contraction and three McKay-normalized sector lines whose complete linear
systems are fixed.  For this marked K3,

\[
 h^0(E_a)=1,
 \qquad h^0(E_a^{-1})=0,
 \qquad h^1(E_a)=0
 \quad(a=0,1,2).
\tag{0.1}
\]

Consequently

\[
 \boxed{
 H^{0,1}_{\rm orb}(X_0,\mathcal E_{a,0})=0,
 \qquad
 \ker(D^+_{0,a})^*=0,}
\tag{0.2}
\]

and every orbifold sector has kernel/cokernel dimensions \((1,0)\).

This is an existence-and-selection result for a concrete marked K3.  It does
not prove that the previously selected vacuum canonically chooses this marking;
it supplies the definite marked complex K3 that the earlier gate identified as
the alternative sufficient input.

---

## 1. The marked K3

Take an elliptic K3 with section and a Kodaira \(\mathrm{II}^*\) fibre.  Its
Néron--Severi lattice contains

\[
 U\oplus E_8(-1),
\tag{1.1}
\]

where the eight non-identity components of the \(\mathrm{II}^*\) fibre are
smooth rational curves with negative \(E_8\) Cartan intersection matrix.  Such
K3 surfaces can be written in Weierstrass form

\[
 y^2=x^3+f_8(s,z)x+g_{12}(s,z)
\tag{1.2}
\]

over \([s:z]\in\mathbb P^1\), with

\[
 \operatorname{ord}_{z=0}(f,g,\Delta)=(4,5,10).
\]

For example, one may start from

\[
 f_8=s^4z^4,
 \qquad
 g_{12}=z^5(s^7+z^7),
 \qquad
 \Delta=-16z^{10}
 \bigl(4s^{12}z^2+27(s^7+z^7)^2\bigr),
\tag{1.3}
\]

and, if desired, take a generic coefficient perturbation preserving the
orders at \(z=0\).  The minimal resolution has the required \(E_8(-1)\)
curve configuration.  Equivalently and more invariantly, choose a generic
\(U\oplus E_8(-1)\)-polarized K3; the lattice is a direct primitive summand of
the K3 lattice, so the marked moduli space is nonempty.

The marking below identifies the positive-definite coordinate \(E_8\) roots
with negatives of K3 curve classes.  The following roots form an \(E_8\)
simple system; their corresponding K3 curves are denoted by the same symbols:

\[
\begin{aligned}
C_1&=\tfrac12(-1,-1,-1,-1,-1, 1,-1, 1),\\
C_2&=\tfrac12(-1,-1,-1, 1, 1, 1, 1,-1),\\
C_3&=(0,0,0,-1,1,0,0,0),\\
C_4&=(0,0,0,0,0,-1,1,0),\\
C_5&=\tfrac12(1,1,1,1,-1,1,1,-1),\\
C_6&=\tfrac12(1,1,1,1,1,-1,-1,1),\\
C_7&=(1,-1,0,0,0,0,0,0),\\
C_8&=\tfrac12(-1,1,1,-1,-1,-1,-1,-1).
\end{aligned}
\tag{1.4}
\]

The exact Gram calculation gives

\[
 (C_i\cdot C_j)_{\rm Euclidean}=C_{E_8},
 \qquad
 (C_i\cdot C_j)_{K3}=-C_{E_8}.
\tag{1.5}
\]

Moreover \(C_1,\ldots,C_6\) have the \(E_6\) Cartan graph.  Let
\(H_{E_8}=S+3F\) in the elliptic \(U\)-summand, where \(S\) is the section and
\(F\) the fibre.  It is big and nef, is orthogonal to the eight non-identity
\(\mathrm{II}^*\) components, and has no additional root in its orthogonal
complement on a generic \(U\oplus E_8(-1)\)-polarized member.

Let \(\omega_7,\omega_8\in E_8(-1)\) be the dual fundamental weights, normalized
by \(\omega_j\cdot C_i=\delta_{ij}\).  They are integral because \(E_8\) is
unimodular.  For sufficiently large integer \(N\), the class

\[
 H_0=N H_{E_8}+\omega_7+\omega_8
\]

is big and lies in the closure of the same root chamber, with

\[
 H_0\cdot C_i=0\ (1\le i\le6),
 \qquad
 H_0\cdot C_7>0,
 \qquad
 H_0\cdot C_8>0.
\tag{1.6}
\]

Because every positive \(E_8\) root is a nonnegative combination of the
\(C_i\), (1.6) is nef.  It contracts exactly the connected
\(C_1,\ldots,C_6\) configuration and therefore produces an \(E_6\) rational
double point with link \(S^3/T^*\), while leaving the other two curve
directions uncollapsed.  This is the required partial, not full, \(E_8\)
contraction.

---

## 2. The three sector divisors

In the chamber (1.4), choose

\[
\begin{aligned}
u_0&=(1,-1,0,0,0,0,0,0),\\
u_1&=\tfrac12(1,-1,1,-1,-1,-1,-1,-1),\\
u_2&=\tfrac12(-1,-1,1,1,-1,-1,-1,-1).
\end{aligned}
\tag{2.1}
\]

They have Euclidean norm \(2\), hence K3 square \(-2\), and their
complementary \(A_2\) discriminant classes are respectively \(0,1,2\).
Their pairings with the ordered \(E_6\) roots are

\[
\begin{aligned}
 (u_0\cdot C_i)_{\rm Euclidean}&=(0,0,0,0,0,0),\\
 (u_1\cdot C_i)_{\rm Euclidean}&=(0,-1,0,0,0,0),\\
 (u_2\cdot C_i)_{\rm Euclidean}&=(0,0,-1,0,0,0).
\end{aligned}
\tag{2.2}
\]

After reversing to the K3 intersection convention, their exceptional degree
vectors are

\[
 d_0=0,
 \qquad d_1=e_2,
 \qquad d_2=e_3.
\tag{2.3}
\]

The two nodes are the audited minuscule pair, up to the single common
character-inversion convention.  Thus (2.3) is exactly the
\(0,e_+,e_-\) McKay normalization, not an arbitrary exceptional lift.

Most importantly, the roots have the following effective expansions:

\[
\begin{aligned}
D_0&=C_7,\\
D_1&=C_7+C_8,\\
D_2&=2C_1+2C_2+C_4+C_5+2C_6+C_7+2C_8.
\end{aligned}
\tag{2.4}
\]

Direct substitution into (1.4) reconstructs (2.1), and the \(E_8\) Cartan
matrix gives

\[
 D_a^2=-2
 \qquad(a=0,1,2).
\tag{2.5}
\]

Define

\[
 E_a=\mathcal O_X(D_a).
\tag{2.6}
\]

Equations (2.2)--(2.3) prove that these are the global lines whose local
restrictions are the trivial and two primitive McKay full transforms.

---

## 3. Fixedness and rigidity

Use the big nef class \(H_{E_8}=S+3F\) constructed above, orthogonal to all
eight curves in (1.4).  It is used
only as an auxiliary algebraic certificate; the physical partial contraction
continues to use \(H_0\) from (1.6).  We have

\[
 H_{E_8}\cdot D_a=0.
\]

If \(D'_a\) is any effective divisor linearly equivalent to \(D_a\), then

\[
 H_{E_8}\cdot D'_a=0.
\]

Nefness and bigness imply that every irreducible component of \(D'_a\) lies
in the contracted \(E_8\) configuration.  The classes
\(C_1,\ldots,C_8\) are linearly independent: their intersection matrix has
determinant one.  Therefore the coefficient vector of an effective divisor
supported on them is uniquely determined by its cohomology class.  Comparing
with (2.4) gives

\[
 D'_a=D_a.
\tag{3.1}
\]

Thus

\[
 |D_a|=\{D_a\},
 \qquad h^0(E_a)=1.
\tag{3.2}
\]

The inverse class cannot be effective: an effective divisor orthogonal to
\(H_{E_8}\) would have to be a nonnegative combination of the \(C_i\), whereas
\(-D_a\) has the negative of the nonzero coefficient vector in (2.4).  Hence

\[
 h^0(E_a^{-1})=0.
\tag{3.3}
\]

K3 Riemann--Roch and Serre duality now give

\[
 \chi(E_a)=2+\frac12D_a^2=1,
 \qquad
 h^1(E_a)=h^0(E_a)+h^0(E_a^{-1})-1=0.
\tag{3.4}
\]

This proves the required rigidity, including for the reducible divisors
\(D_1\) and \(D_2\).  Irreducibility was sufficient but not necessary;
negative-definite fixed support is the correct condition.

---

## 4. Orbifold cohomology and adjoint coercivity

Let \(\pi:X\to X_0\) contract \(C_1,\ldots,C_6\).  Because the degree
vectors (2.3) are \(\pi\)-nef McKay degrees,

\[
 \pi_*E_a=F_a,
 \qquad R^1\pi_*E_a=0,
\tag{4.1}
\]

where \(F_a\) is the corresponding rank-one reflexive orbifold sheaf.  Leray,
the canonical-stack/coarse comparison, and (3.4) give

\[
 H^{0,1}_{\rm orb}(X_0,\mathcal E_{a,0})
 \cong H^1(X_0,F_a)
 \cong H^1(X,E_a)
 =0.
\tag{4.2}
\]

Under the Kähler spin--Dolbeault identification,

\[
 \ker(D^+_{0,a})^*
 \cong H^{0,1}_{\rm orb}(X_0,\mathcal E_{a,0})=0.
\tag{4.3}
\]

The singular Dirac realization already has compact resolvent, so (4.3)
implies the adjoint coercive estimate

\[
 \|\psi\|_{H^1_{\rm conic}}
 \le C_a\|(D^+_{0,a})^*\psi\|_{L^2}.
\tag{4.4}
\]

Finally, the sector index is one, and therefore

\[
 \dim\ker D^+_{0,a}=1,
 \qquad \operatorname{coker}D^+_{0,a}=0.
\tag{4.5}
\]

This closes the orbifold adjoint-coercivity calculation for the concrete
marked K3 datum (1.1)--(1.6).

---

## 5. Reproducibility

The deterministic verifier is

`scripts/400_orbifold_root_divisor_rigidity.py`.

It enumerates all 240 \(E_8\) roots, reconstructs the fixed \(E_6\) chamber,
searches all finite \(E_8\) simple extensions containing those six curves,
selects one anti-dominant representative in each discriminant sector, and
checks:

1. the \(E_8\) and \(E_6\) Cartan matrices;
2. the sector classes \(0,1,2\);
3. the \(\pi\)-nef degrees \(0,e_+,e_-\);
4. the nonnegative divisor expansions (2.4);
5. the three squares \(-2\); and
6. the three Euler characteristics equal to one.

The result is \(24/24\) PASS.
