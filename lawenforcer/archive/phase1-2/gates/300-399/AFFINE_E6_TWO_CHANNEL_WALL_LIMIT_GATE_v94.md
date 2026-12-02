# Affine-\(E_6\) two-channel FI wall-limit gate (v94)

## Executive result

The FI-chamber problem reduces much further than Gate 325 suggested, but the
physical wall value is not yet computable from the committed data.

Let

\[
 \mathfrak M_{\varepsilon\eta}(v,w),\qquad
 v=(6,3,0,5,4,4,2),\quad
 w=(0,0,1,0,3,0,0),
\]

and recall

\[
 u=w-Cv=(0,0,4,0,0,0,0).
\]

Node (2), the sole support of (u), is the affine/trivial-representation
node.  Deleting it leaves the finite \(E_6\) Cartan matrix.  For every one of
the six finite-\(E_6\) simple reflections \(s_i\), \(u_i=0\), and Nakajima's
reflected dimension vector is therefore

\[
 (s_i* v)_i=w_i+\sum_{j\sim i}v_j-v_i=v_i+u_i=v_i.
\]

Hence the reflection functor gives a hyperkähler isometry

\[
 \mathsf F_i:
 \mathfrak M_{\varepsilon\eta}(v,w)
 \overset{\sim}{\longrightarrow}
 \mathfrak M_{\varepsilon s_i\eta}(v,w)
\]

without changing either \(v\) or \(w\).  The six reflections generate the
full \(51\,840\)-element Weyl group \(W(E_6)\), which is transitive on generic
chambers.  Thus all generic **chambers** are mathematically equivalent inside
the same framed instanton problem.  This does not identify two arbitrary rays
inside one chamber.

For a reflection-covariant lift of the two observables, the chamber law is

\[
 \boxed{
 \Pi_R(\varepsilon g\eta)
 =\chi_R(g)\Pi_R(\varepsilon\eta),
 \qquad R=S,6,\quad g\in W(E_6).}
\]

where the bosonic carriers have trivial character:

\[
 \chi_S^{\rm carrier}=1,
 \qquad
 \chi_6^{\rm carrier}=1.
\]

The singlet is external, while
\(\Lambda^2\mathcal E_{\rm inst}\) is functorial under pullback of the
universal instanton bundle.  Hyperkahler reflection functors also preserve
the canonical integration orientation.  The only possible relative chamber
sign is therefore a Weyl anomaly in the lifted determinant/Pfaffian line or
in the still-missing physical morphism \(\mathscr D\).

Because the finite \(E_6\) Coxeter diagram is connected, its one-dimensional
real characters are only the trivial character and the reflection-sign
character.  This gives a sharp dichotomy:

1. **anomaly-free lift:** Weyl-related finite wall limits, if they exist, are
   equal;
2. **sign lift:** adjacent chambers differ by a sign, so a nonzero wall value
   needs a chosen chamber/polarization (or unmarked invariance forces it to
   vanish).

There are then two analytic questions, not one.  The quadratic
moment map obeys

\[
 \mu(\sqrt\varepsilon\,x)=\varepsilon\mu(x),
 \qquad
 d\mu_{\sqrt\varepsilon x}=\sqrt\varepsilon\,d\mu_x.
\]

Consequently the raw gauge-fixed normal Hessian contains eigenvalues of order
\(\varepsilon\).  Its Green kernel can contain \(1/\varepsilon\) or
\(\log\varepsilon\) terms.  A finite physical limit requires cancellations
in the complete BRST supertrace.  Even after those cancellations, the finite
part can be a nonconstant Weyl-invariant function of the angular direction of
\(\eta\).  Neither the physical \(\mathscr D\) lift, the determinant line,
the uniform cancellation, nor angular independence has yet been constructed.

Therefore:

\[
 \boxed{
 \text{carrier-level chamber dependence: absent},\qquad
 \text{physical finite wall value: not yet defined}.}
\]

The period condition is sufficient to specify the endpoint once an
anomaly-free BRST/determinant lift and a finite, **ray-independent**
renormalized wall limit are proved.  A polarization is not yet an unavoidable
new input; it becomes necessary precisely if the lift has the sign character
or the renormalized finite part depends on the ray.

The exact audit is
`scripts/326_affine_e6_two_channel_wall_limit.py`.

## 1. The finite-\(E_6\) chamber group preserves the physical sector

In the node convention

\[
 0-1-2,\qquad0-3-4,\qquad0-5-6,
\]

the null root is

\[
 \delta=(3,2,1,2,1,2,1).
\]

The coefficient-one node (2) is the affine McKay node used for the trivial
representation.  The submatrix on nodes

\[
 I_{\rm fin}=\{0,1,3,4,5,6\}
\]

is positive definite with determinant \(3\), hence is the finite \(E_6\)
Cartan matrix.  It has 72 roots and Weyl group order \(51\,840\).

For a quiver reflection at node (i), the framing is unchanged and

\[
 v_i'=w_i+\sum_{j\sim i}v_j-v_i
     =v_i-(Cv-w)_i
     =v_i+u_i.
\]

All six finite nodes have (u_i=0).  Thus (v'=v) across every finite root
wall.  Reflection at the affine node would instead change (v_2:0\mapsto4),
but it is not a generator of the finite \(E_6\) chamber group.  The previous
concern that wall crossing necessarily changes the instanton sector is
therefore absent for the physical FI chambers.

Nakajima's reflection-functor theorem identifies

\[
 \mathfrak M_\zeta(v,w)
 \simeq
 \mathfrak M_{s_i\zeta}(s_i*v,w)
\]

by a hyperkähler isometry.  In this sector \(s_i*v=v\), so this is an
isometry between adjacent chambers of the same quiver variety data.

## 2. Transformation of the two Hessian carriers

### Singlet block

The \(S\)-channel projector is a Pati--Salam singlet and carries no finite
\(E_6\) root label.  Its bosonic insertion is invariant under pullback:

\[
 \mathsf F_i^*\mathcal O_S=\mathcal O_S.
\]

### Plucker-six block

Gate 323 replaced the rank-28 surrogate by

\[
 \mathscr A=\wedge^2\mathscr D
 \in\Gamma_T(\Lambda^2\mathcal E_{\rm inst}).
\]

Reflection functors are pullbacks of the corresponding instanton connections.
Exterior powers commute with pullback, hence

\[
 \mathsf F_i^*(\Lambda^2\mathcal E_{\rm inst})
 \simeq\Lambda^2\mathcal E_{\rm inst}.
\]

Thus the rank-six K-class has trivial chamber character.  If the physical
equivariant map \(\mathscr D\) is chosen functorially, its norm-square Hessian
does too.

The hyperkähler isometry preserves all three symplectic forms and therefore
the canonical real orientation.  Relative orientation signs between
chambers cannot arise from the bosonic moduli space itself.

## 3. Determinant-line dichotomy

Let \(\widetilde{\det D}_R\) be the lifted determinant/Pfaffian line entering
the \(R\)-channel integrand.  Pullback around the Weyl action can carry a
one-dimensional character \(\chi_R\), provided the projective action first
admits a genuine lift.  The abelianization of the connected,
simply-laced Coxeter group \(W(E_6)\) is \(\mathbb Z_2\): adjacent generators
are equal in the abelianization and each has order two.  Hence

\[
 \chi_R\in\{1,\operatorname{sgn}_W\}.
\]

This is the complete possible chamber-sign ambiguity.  The charged APS factor
\(\omega+\bar\omega=-1\) found in Gate 322 is an absolute multiplier of the
charged saddle pair; it is not by itself the Weyl reflection character.

For an anomaly-free determinant lift,

\[
 \Pi_R(\varepsilon s_i\eta)=\Pi_R(\varepsilon\eta)
\]

for every simple wall and every \(\varepsilon>0\) for which the observable is
defined.  Transitivity then proves equality of Weyl-related rays before taking
the wall limit.  Constancy inside a chamber requires an additional topological
or analytic argument.

## 4. Ray scaling and the analytic wall limit

The ADHM/quiver moment maps are homogeneous quadratic functions of the arrow
and framing coordinates.  Scaling a solution at \(\eta\) by
\(x\mapsto\sqrt\varepsilon x\) produces a solution at
\(\varepsilon\eta\).  The induced hyperkähler metric scales as

\[
 g_{\varepsilon\eta}=\varepsilon g_\eta
\]

under this identification.

For a purely cohomological equivariant integral, metric rescaling is
irrelevant.  Such a correctly lifted topological surrogate is constant along
the ray and, in the anomaly-free branch, identical in every chamber.

The Wilsonian Hessians of Gate 324 are stronger objects.  They contain
zero-momentum Green kernels.  Since

\[
 d\mu_{\sqrt\varepsilon x}^{\dagger}
 d\mu_{\sqrt\varepsilon x}
 =\varepsilon\,d\mu_x^\dagger d\mu_x,
\]

the raw normal resolvent scales as \(\varepsilon^{-1}\).  The renormalized
projected supertrace has the general form

\[
 \Pi_R(\varepsilon\eta)
 =\frac{A_R(\eta)}{\varepsilon}
  +B_R(\eta)\log\varepsilon
  +C_R(\eta)+o(1).
\]

BRST pairing can set \(A_R=B_R=0\), but that is a property of the complete
operator, determinant lift and insertion—not of the K-class alone.  A finite
limit requires

\[
 A_R=B_R=0,
 \qquad R=S,6.
\]

If those cancellations hold and the lift is anomaly-free, then

\[
 \Pi_R^{\rm wall}:=
 \lim_{\varepsilon\downarrow0}\Pi_R(\varepsilon\eta)=C_R
\]

is Weyl invariant.  This is not yet full path independence.  Because
\(W(E_6)\) is finite, nonconstant angular invariants exist.  Schematically,
ratios built from the basic invariant degrees \(2,5,6,8,9,12\) can give
degree-zero functions of \(\eta/\|\eta\|\).  Therefore the period condition
supplies the wall value without a polarization only if

\[
 C_R(\eta)=C_R
 \quad\text{for every generic }\eta\in\delta^\perp,
 \qquad R=S,6.
\]

The absolute value and sign must then be computed from the projected spectral
supertrace.

## 5. Exact status of the two channels

\[
\begin{array}{c|c|c}
\text{test}&S&(\mathbf1,\mathbf6)\\ \hline
\text{same }(v,w)\text{ in every finite }E_6\text{ chamber}&\checkmark&\checkmark\\
\text{bosonic carrier reflection invariant}&\checkmark&\checkmark\\
\text{canonical relative moduli orientation}&\checkmark&\checkmark\\
\text{physical equivariant/BRST lift}&\text{missing}&\text{missing }\mathscr D\\
\text{determinant Weyl character}&\text{unknown}&\text{unknown}\\
\text{cancellation of }1/\varepsilon,\log\varepsilon&\text{unproved}&\text{unproved}\\
\text{angular/ray independence of }C_R(\eta)&\text{unproved}&\text{unproved}\\
\text{finite value and threshold sign}&\text{uncomputed}&\text{uncomputed}
\end{array}
\]

Accordingly, Gate 326 does not claim numerical values for \(\Pi_S\) or
\(\Pi_6\).  It proves that a generic five-parameter polarization is not the
first missing datum.  The wall problem has reduced to two much smaller gates:

1. construct the reflection-equivariant BRST/determinant lift and determine
   its \(\mathbb Z_2\) Weyl character;
2. compute the two soft-mode supertraces and test
   \(A_S=B_S=A_6=B_6=0\), then test whether both finite parts are
   independent of \(\eta/\|\eta\|\).

Only if one of these tests fails is a resolution ray physically
irreducible.

## References used for the chamber theorem

- H. Nakajima, *Reflection functors for quiver varieties and Weyl group
  actions*, Math. Ann. 327 (2003), 671--721,
  DOI: 10.1007/s00208-003-0467-0.
- P. B. Kronheimer, *The construction of ALE spaces as hyper-Kahler
  quotients*, J. Differential Geom. 29 (1989), 665--683,
  DOI: 10.4310/jdg/1214443066.
