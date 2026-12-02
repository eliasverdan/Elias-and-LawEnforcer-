# Unreduced Cartan--Lichnerowicz decision theorem (SC281)

## Outcome

The recommended decision sequence closes negatively for the proposed
canonical \(K\)-Casimir repair.

The unreduced geometric Dirac operator on the metric fibre contains no
additional positive **left orbital** compact Casimir. Its coefficient is

\[
 \boxed{\alpha_{\rm orb}=0}.
\]

The apparent alternative compact Casimir is a different operator: the
finite-dimensional spin Casimir of the Cartan stabilizer. On the chiral
sixteen it is a bounded scalar, so it cannot control any unbounded generator.

Consequently the existing geometry does not derive an operator

\[
 D_{F_0}^2+\alpha C_K
\]

with the properties needed by SC280. Inserting \(\alpha>0\) would define a
new, merely \(K\)-invariant spectral geometry. It would control six orbital
isotropy generators, not the full 21 Pati--Salam derivations, and would change
the fibre spectral order from 9 to 15 in the minimal-principal sector.

No monolith edit has been made.

## 1. Two compact groups, not one

Two distinct groups have been denoted by \(K\) in the programme.

### 1.1 Homogeneous-fibre isotropy

For

\[
 F_0=G/K_{\rm iso},\qquad
 G=SL(4,\mathbb R),\qquad K_{\rm iso}=SO(4),
\]

the Cartan decomposition is

\[
 \mathfrak{sl}(4,\mathbb R)
 =\mathfrak k_{\rm iso}\oplus\mathfrak p,
 \qquad \dim\mathfrak k_{\rm iso}=6,
 \qquad \dim\mathfrak p=9.
\]

This is the group whose descended left generators

\[
 J_X=dU(X),\qquad X\in\mathfrak k_{\rm iso},
\]

were computed in SC280. They act on the infinite representation factor and
have unbounded \(K_{\rm iso}\)-type towers.

### 1.2 DeWitt Cartan stabilizer

The ten-dimensional DeWitt tangent space has the Cartan split

\[
 V=V_+\oplus V_-,\qquad \dim V_+=6,\quad\dim V_-=4.
\]

The stabilizer of its orientation involution is

\[
 K_{\rm PS}=\operatorname{Spin}(6)\times\operatorname{Spin}(4),
 \qquad \dim K_{\rm PS}=15+6=21.
\]

This is the group selected algebraically in SC268--SC269. It is not the
isotropy group of \(SL(4,\mathbb R)/SO(4)\). In particular, its 15 colour
directions have no left-\(G\) orbital completion on that homogeneous space.

Therefore

\[
 \boxed{K_{\rm iso}\ne K_{\rm PS}}.
\]

Any proposed \(C_K\) must first say which of these two operators it means.

## 2. The unreduced homogeneous Dirac operator

Represent a spin section by a right-equivariant function

\[
 f(gk)=\tau(k)^{-1}f(g),\qquad k\in K_{\rm iso}.
\]

Before radial or Plancherel compression, the symmetric-space Dirac operator
has the form

\[
 \boxed{
 D_{F_0}=\sum_{a=1}^{9}c(X_a)R_{X_a},
 \qquad X_a\in\mathfrak p,
 }
\]

up to the common sign and Clifford normalization. The cubic term vanishes
for a symmetric pair. The full ten-dimensional trace-plus-traceless operator
adds the one trace derivative; it adds no compact-orbit derivative.

This formula has two immediate consequences.

1. The principal symbol uses only
   \(T^*F_0\cong G\times_K\mathfrak p^*\).
2. A right vertical derivative is not an extra dynamical direction. On an
   equivariant section,

   \[
   R_Yf=-d\tau(Y)f,
   \qquad Y\in\mathfrak k_{\rm iso},
   \]

   so it reduces to a bounded finite-spin endomorphism.

The left generator \(J_Y=L_Y\) from SC280 is a different operator. Right
equivariance does not reduce it to a finite matrix.

The same distinction is explicit in the geometric cubic Dirac construction:
the first-order sum is over the orthogonal complement \(\mathfrak q\) of the
isotropy algebra; for a symmetric pair the cubic term vanishes. See the
geometric formula and square identity in
[Mehdi--Zierau](https://math.okstate.edu/people/zierau/papers/mz/mz4_preprint.pdf),
which restate the Parthasarathy/Kostant formula on homogeneous bundles. The
original source is
[Parthasarathy, *Dirac operator and the discrete series*](https://www.mathnet.ru/eng/mat661).

## 3. Exact square and the zero-coefficient theorem

In the manuscript normalization, Parthasarathy's identity is

\[
 D_{F_0}^2
 =-\Omega_G+|\rho_K|^2-|\rho_G|^2,
 \qquad |\rho_G|^2=5,
 \qquad |\rho_K|^2=\frac12.
\]

It gives

\[
 D_{F_0}^2=|\lambda|^2+\frac12
\]

on the minimal-principal carrier and

\[
 D_{F_0}^2=|\nu|^2
\]

on the forced \(D_2^\pm\) \(2+1+1\) carrier.

On the complete Plancherel decomposition this means

\[
 D_{F_0}^2
 =\int^\oplus
  1_{\mathcal H_\pi}\otimes B_\pi\,d\mu(\pi).
\]

By contrast the positive left compact Casimir is

\[
 C_{K_{\rm iso}}^{\rm orb}
 =-\sum_{r=1}^{6}J_r^2
 =\int^\oplus
  \left[-\sum_r d\pi(Y_r)^2\right]\otimes1\,d\mu(\pi).
\]

It has different eigenvalues on the infinitely many \(K_{\rm iso}\)-types
inside a fixed principal or generalized-principal representation. Hence a
term \(\alpha C_{K_{\rm iso}}^{\rm orb}\) would split a fixed \(\pi\), whereas
the exact geometric square is scalar on its \(\mathcal H_\pi\) factor.
Therefore

\[
 \boxed{\alpha_{\rm orb}=0}.
\]

Equivalently, \(D_{F_0}^2\) is \(G\)-invariant, while a separate left
\(K_{\rm iso}\)-Casimir is only \(K_{\rm iso}\)-invariant. A nonzero
coefficient changes the homogeneous geometry rather than completing its
Lichnerowicz formula.

This statement concerns an **additional positive control term**. If the
central element \(-\Omega_G\) is expanded in a Cartan basis, its individual
monomials include compact and noncompact derivatives with opposite signs.
Those pieces are not separately positive, and their \(K\)-type dependence
cancels in the central \(G\)-Casimir. Extracting the compact piece and adding
it back positively is precisely the new, merely \(K\)-invariant modification
whose coefficient is absent from the geometric square.

The compact term already present in Parthasarathy's formula is the finite
right isotropy-spin contribution after equivariance. It is not the unbounded
left orbital Casimir needed to dominate the \(J_r\).

## 4. The 21-dimensional Casimir is bounded and scalar

On the chiral Cartan spin module

\[
 S^+=({\bf4},{\bf2},{\bf1})
 \oplus(\overline{\bf4},{\bf1},{\bf2}),
\]

use the standard compact normalization
\(\operatorname{tr}_{\bf N}(T_aT_b)=\tfrac12\delta_{ab}\). Then

\[
 C_2({\bf4}\text{ of }SU(4))=\frac{15}{8},
 \qquad C_2({\bf2}\text{ of }SU(2))=\frac34.
\]

Thus on both chiral blocks

\[
 \boxed{
 C_{K_{\rm PS}}^{\rm spin}
 =\left(\frac{15}{8}+\frac34\right)1
 =\frac{21}{8}1_{16}.
 }
\]

Changing normalization rescales the number but not the conclusion: this is a
bounded scalar. Adding it shifts a mass term. It gives no graph-norm control
of any orbital generator and creates no descended 21-direction action.

There is also a bundle-level obstruction. A constant matrix on
\(G\times_{K_{\rm iso}}S_9\) descends only when it lies in

\[
 \operatorname{End}_{K_{\rm iso}}(S_9)
 =\mathbb C1\oplus\mathbb C J_{LR}.
\]

The nonabelian 21-dimensional derivation algebra cannot lie in this
two-dimensional commutant. The six isotropy generators have the orbital
completion \(J_X\); no corresponding \(SL(4,\mathbb R)\) action supplies the
remaining 15 colour completions.

## 5. Conditional test if an orbital Casimir is inserted

It is useful to record exactly what the un-derived modification would buy.
For

\[
 H_\alpha=D_{F_0}^2+\alpha C_{K_{\rm iso}}^{\rm orb},
 \qquad \alpha>0,
\]

quadratic-form positivity gives, for \(X\in\mathfrak k_{\rm iso}\),

\[
 \|J_X\psi\|
 \le \frac{\|X\|}{\sqrt\alpha}
      \|H_\alpha^{1/2}\psi\|.
\]

So it does cure the SC280 domain problem for the six orbital generators. It
also makes the representation-factor heat insertion finite under a new
full-fibre semifinite trace.

But the cost is structural. In the minimal-principal compact picture the
\(K_{\rm iso}\)-Casimir heat factor has six-dimensional Weyl order,

\[
 \operatorname{Tr}_{\mathcal H_\pi}
 e^{-t\alpha C_K}
 \sim \kappa_K\alpha^{-3}t^{-3}.
\]

Multiplying the established order-nine radial density gives

\[
 Z_\alpha^{\min}(t)
 \sim A_9\kappa_K\alpha^{-3}t^{-15/2}.
\]

Hence the fibre order changes from 9 to 15, and after the four-dimensional
base from 13 to 19. The limit \(\alpha\downarrow0\) diverges; it does not
return the SC226/SC279 radial trace.

For an orthonormal basis \(Y_r\) of the six-dimensional isotropy algebra, put

\[
 Q_{t,\alpha}(X,Y)
 =-\tau_\alpha(J_XJ_Ye^{-tH_\alpha}).
\]

The trace is \(K_{\rm iso}\)-invariant and positive. Its summed leading term
is fixed by differentiation:

\[
 \sum_{r=1}^{6}Q_{t,\alpha}(Y_r,Y_r)
 =-\frac1t\partial_\alpha Z_\alpha(t)
 \sim3A_9\kappa_K\alpha^{-4}t^{-17/2}.
\]

If the two \(SU(2)\) ideals are normalized symmetrically, the coefficient per
generator is

\[
 q_{t,\alpha}
 \sim\frac{A_9\kappa_K}{2}\alpha^{-4}t^{-17/2}>0.
\]

This is a valid conditional positive Yang--Mills Hessian for six modes. It
depends singularly on the un-derived parameter \(\alpha\), introduces the new
compact heat normalization \(\kappa_K\), and says nothing about descended
colour generators.

## 6. SC279 compatibility test

SC279 fixed the absolute \(D_2^\pm\) radial coefficient to

\[
 (2\pi)^{-3}.
\]

That result remains correct for the radial partial trace. The proposed
controlled trace is a different object: it additionally traces
\(e^{-t\alpha C_K}\) over the infinite representation factor. Its coefficient
therefore requires the \(K\)-type heat normalization of each carrier and the
new parameter \(\alpha\). SC279 fixes neither.

Thus there is no numerical contradiction, but there is also no normalization
continuation:

\[
 \boxed{
 \tau_{\rm rad}\ \text{is not the }\alpha\downarrow0
 \text{ limit of }\tau_\alpha.
 }
\]

The latter diverges like \(\alpha^{-3}\) already in the minimal sector.

## 7. Decision

The recommended sequence now has a definite answer.

1. **Reconstruct the unreduced square:** complete.
2. **Test for a forced compact control term:** absent; its additional
   coefficient is exactly zero.
3. **Test the 21-dimensional Cartan Casimir:** bounded scalar, so it supplies
   no control.
4. **Test domains and trace conditionally:** a manually inserted orbital
   Casimir controls only six modes and defines a new order-19 total spectral
   geometry.
5. **Test SC279 normalization:** the old radial normalization survives only as
   a factor; the new full trace needs extra data and has a singular
   \(\alpha\to0\) limit.
6. **Compute the Yang--Mills form:** conditionally positive for six isotropy
   modes, but its coefficient depends on the un-derived \(\alpha\); no 21-mode
   Yang--Mills action follows.

Therefore the canonical-\(K\)-control branch is closed negatively within the
current metric-fibre ontology. The remaining honest choices are:

- accept an independent relative-vacuum Pati--Salam connection in the EFT;
- enlarge the geometric carrier so that \(K_{\rm PS}\) acts as a genuine
  principal-bundle symmetry, then derive a new Dirac operator and trace on
  that enlarged space;
- derive a different relative trace/renormalization that handles the SC280
  orbital generators without adding a new positive Casimir.

The second and third choices are new theorem programmes, not unfinished
algebra in the existing \(SL(4)/SO(4)\) spectral triple.

## Reproduction

Run:

    python scripts/281_unreduced_cartan_lichnerowicz_decision.py
