# Gate 696: nonminimal Lorentzian \(\xi\)-family -- causal propagation versus spectral calculus (v94)

**Status:** REGISTERED / FROZEN BEFORE CERTIFICATE  
**Date:** 2026-08-21  
**Depends on:** Gates 597, 599--601, 604, 690, 693--695; S1-SA,
S3-LOR, S4-MICRO, S5-BVOPEN, S9-BVREL, S12-OFFA4DF,
S13-SPHDYN, S14-BVMIX

## 0. Scope, question and disclosed scout

Gate 695 closed the retained-\(B\) mixed-order operator and paired BV
pushforward on the **compact Euclidean** thermal benchmark.  Gate 694 proved
compact on-shell \(\xi\)-cancellation but expressly left open the corresponding
Lorentzian nonminimal calculus.  This gate asks the next question on

\[
 X=\mathbb R_t\times\Sigma,
 \qquad \Sigma=S^3_R/T^*,
\]

for either static on-shell Gate-693 connection

\[
 A=A_W,\qquad A=A_\sharp=A_W+\frac12\Theta_L,
\]

and every finite physical gauge parameter \(\xi>0\), \(\xi\ne1\):

1. does the nonminimal gauge operator have a closed Lorentzian realization;
2. is it Green hyperbolic;
3. does it possess a nonempty \(L^2\) resolvent set and a common
   Agmon/Feynman complex-power calculus with the ghost;
4. can Gate 695's retained-\(B\) compact theorem be continued to real time;
5. and can any resulting object be traced absolutely on infinite time?

The disclosed scout predicts a sharp split.  A fixed-\(\xi\) maximal Fourier
multiplier is closed and an exact advanced/retarded inverse exists.  However,
for \(\xi\ne1\) the principal symbol becomes a nonzero nilpotent Jordan block
on the light cone.  Its pointwise inverse grows quadratically along
high-frequency null covectors, leaving the maximal \(L^2\) realization with
empty resolvent.  Thus causal propagation survives while the standard
operator spectral calculus does not.  The certificate may refute every scout
prediction.

No Gate 696 file or certificate existed before this registration was frozen.

## 1. Frozen exits

- **EXIT C -- causal/Fourier pass and spectral obstruction.**  The
  fixed-\(\xi\) maximal operator is closed; the exact Green maps exist and
  obey the BRST Ward identities; the null-Jordan estimate proves that the
  natural \(L^2\) realization and its retained-\(B\) continuation have empty
  resolvent for every \(\xi\ne1\).  No standard operator complex powers or
  absolute trace follow.  Any distributional Feynman family is kept
  explicitly below operator level.
- **EXIT F -- full nonminimal spectral theorem.**  A common closed gauge/ghost
  domain, nonempty resolvent sector, uniform Feynman estimate, operator-valued
  complex powers and the required relative trace ideal are proved despite the
  registered null-symbol test.
- **EXIT G -- Green maps only.**  Causal propagation is proved, but the maximal
  Fourier closure or the null-resolvent adjudication is not completed.
- **EXIT O -- operator construction fails.**  Even the fixed-\(\xi\) maximal
  closure or the claimed causal inverse is inconsistent.
- **EXIT X -- certificate failure.**  A frozen algebra, domain, resolvent,
  retained-\(B\), trace, source or propagation test fails.

The expected exit is C.  EXIT C is a positive causal theorem and a negative
spectral theorem; it does not close S3-LOR or S5-BVOPEN.

## 2. Frozen on-shell Ward system

Let

\[
 P_{0,A}=d_A^*d_A,
 \qquad
 P_{1,A}^{(\xi)}=K_A+\xi^{-1}d_Ad_A^*,
\]

where \(K_A\) is the ungauge-fixed Yang--Mills Hessian.  On either declared
on-shell background the identities to be certified on smooth compactly
supported fields are

\[
 K_Ad_A=0,\qquad d_A^*K_A=0,
\]

and hence

\[
 \boxed{
 P_{1,A}^{(\xi)}d_A=\xi^{-1}d_AP_{0,A},
 \qquad
 d_A^*P_{1,A}^{(\xi)}=\xi^{-1}P_{0,A}d_A^*.}
\]

At \(\xi=1\), the vector operator is minimal and normally hyperbolic.  This
gate concerns \(\xi\ne1\).  Lower-order curvature terms do not alter the
principal-symbol obstruction below.

## 3. Frozen covariant principal symbol

For a nonzero real covector \(\kappa\), put

\[
 q=g^{-1}(\kappa,\kappa),
 \qquad N(\kappa)=\kappa^\sharp\otimes\kappa,
 \qquad N(\kappa)^2=qN(\kappa).
\]

Up to one harmless global wave-sign convention, the vector principal symbol
is

\[
 p_\xi(\kappa)=qI+(\xi^{-1}-1)N(\kappa).
\]

For \(q\ne0\), its eigenvalues are \(q\) on \(\ker\kappa\) and \(q/\xi\)
on \(\operatorname{span}\kappa^\sharp\).  The corresponding longitudinal
projector is

\[
 \Pi_L(\kappa)={N(\kappa)\over q},
\]

which is not bounded through the characteristic set.  On a null covector,

\[
 q=0,qquad p_\xi=(\xi^{-1}-1)N,qquad
 N^2=0,qquad N\ne0.
\]

Thus, for \(\xi\ne1\), the symbol on the light cone is a nonzero nilpotent
Jordan block.  Any proof that diagonalizes it by \(N/q\) without controlling
the null cone is invalid.

For \(z\ne0\), the exact pointwise inverse target is

\[
 \boxed{
 (p_\xi-z)^{-1}
 ={I\over q-z}
 +{\xi-1\over(q-z)(q-\xi z)}N.}
\]

## 4. Frozen ultrastatic Fourier block and maximal domain

Spatial Hodge reduction of the scalar temporal/longitudinal sector gives, for
\(L_{0,A}\phi=\lambda\phi\), \(\lambda\ge0\), and time frequency \(\nu\),

\[
 p=\lambda-\nu^2,
 \qquad
 v=(-i\nu,\sqrt\lambda)^T,
 \qquad v^Tv=p,
\]

\[
 \boxed{
 M_\xi(\nu,\lambda)
 =pI+(\xi^{-1}-1)vv^T.}
\]

The frozen positive-\(L^2\) maximal realization is the multiplication
operator with domain

\[
 \operatorname{Dom}P_{1,A}^{(\xi),\max}
 =\left\{u\in L^2:
 \int_{\mathbb R}\sum_\lambda
 \|\mathcal P_{A,\xi}(\nu)\widehat u_\lambda(\nu)\|^2d\nu<\infty
 \right\}.
\]

The certificate must prove that it is closed and that compact-time-frequency,
finite-spatial-mode tensors form a core.  It may not rename this domain
\(H^2\), import Gate 695's compact domain, or identify it with Gate 690's
\(\xi=1\) graph domain.

With

\[
 J=\operatorname{diag}(-1,1)
\]

in every temporal/longitudinal block, the target adjoint relation is

\[
 M_\xi^\dagger=JM_\xi J.
\]

This makes the maximal multiplier Krein-self-adjoint in the declared
fundamental symmetry.  It is not Hilbert self-adjoint or normal.  The Hilbert
self-adjoint multiplier \(JM_\xi\) is a different operator, not a similarity
transform, and cannot be substituted into the Ward, determinant or BV
functional.

## 5. Frozen empty-resolvent theorem

At the null points \(p=0\), namely \(\nu^2=\lambda\),

\[
 (vv^T)^2=0,qquad vv^T\ne0,qquad \|vv^T\|=2\lambda.
\]

The Fourier-block inverse is

\[
 (M_\xi-z)^{-1}
 ={I\over p-z}
 +{\xi-1\over(p-z)(p-\xi z)}vv^T.
\]

For every fixed \(z\ne0\), take \(\nu=\sqrt\lambda\) and let the unbounded
spatial eigenvalues tend to infinity.  The registered lower bound is

\[
 \|(M_\xi-z)^{-1}\|
 \ge {2|\xi-1|\lambda\over \xi|z|^2}-{1\over|z|}
 \longrightarrow\infty.
\]

The certificate must thicken these points to positive-measure frequency
intervals, so that the result is an essential-supremum obstruction rather
than a measure-zero observation.  At \(z=0\), the characteristic continuum
already prevents a bounded inverse.  The target conclusion is

\[
 \boxed{
 \rho\!\left(P_{1,A}^{(\xi),\max}\right)=\varnothing,
 \qquad \xi>0,\quad\xi\ne1.}
\]

This rules out, for this natural realization, a Hilbert resolvent calculus, an
Agmon ray, a Seeley/Dunford construction, a definitizable Krein spectral
calculus and operator-valued complex powers.  Pointwise invertibility of
\(M_\xi-z\) is not enough: a decomposable inverse must be essentially bounded.

## 6. Frozen exact causal theorem

Let \(G_1^\pm\) and \(G_0^\pm\) be the advanced/retarded Green maps for the
minimal vector and scalar operators.  Their extensions to past/future-compact
supports permit the causal composition \((G_0^\pm)^2\).  The frozen formula is

\[
 \boxed{
 G_\xi^\pm
 =G_1^\pm+(\xi-1)d_A(G_0^\pm)^2d_A^*.}
\]

Using the Ward identities, the evaluation must prove both left and right
inverse identities on test sections, causal support, and

\[
 \boxed{G_\xi^\pm d_A=\xi d_AG_0^\pm.}
\]

This is a Green-hyperbolic statement.  Green maps act between test and causal
support spaces; they are not bounded \(L^2\) resolvents and do not contradict
Section 5.

## 7. Frozen retained-\(B\) Lorentzian test

In the same Fourier sector let \(N=vv^T\) and introduce the common auxiliary
scale \(\mu_B>0\).  The real-time retained block to be tested is

\[
 \mathbb M_{\xi,\mu_B}
 =\begin{pmatrix}
 pI-N&\mu_Bv\\
 \mu_Bv^T&-\xi\mu_B^2
 \end{pmatrix}.
\]

For \(z\notin\mathbb R\), the Schur complement of the lower block of
\(\mathbb M_{\xi,\mu_B}-z\) is

\[
 \boxed{
 S_z=(p-z)I+
 \left({\mu_B^2\over\xi\mu_B^2+z}-1\right)N.}
\]

At \(p=0\), the inverse again has a coefficient multiplying \(N\) whose norm
grows like \(\lambda\).  The evaluation must adjudicate the natural maximal
retained multiplier separately, not simply infer its result from the Schur
complement.  The expected result is again empty resolvent.  Therefore Gate
695's compact Euclidean theorem cannot be Wick-continued by replacing
Matsubara frequencies with real \(\nu\).

## 8. Frozen distributional Feynman survivor

The strongest permitted spectral-looking replacement is the declared
distributional family

\[
 \mathcal R_{\xi,F}(s)
 =(P_{1,A}^{(1)}-i0)^{-s}
 +(\xi^s-1)d_A(P_{0,A}-i0)^{-s-1}d_A^*.
\]

Off the characteristic set its temporal/longitudinal symbol is

\[
 p^{-s}I+(\xi^s-1)p^{-s-1}vv^T,
\]

and the formal Ward relation is

\[
 \mathcal R_{\xi,F}(s)d_A
 =\xi^sd_A(P_{0,A}-i0)^{-s}.
\]

This gate may record this formula as a meromorphic distribution only to the
extent supplied by the scalar/minimal Feynman distributions already admitted
by Gates 597 and 599 and the explicit ultrastatic mode construction.  It must
not call \(\mathcal R_{\xi,F}(s)\) an \(L^2\) resolvent, a holomorphic operator
power, or an absolute determinant.  In particular, its \(s=1\) correction is
the double-pole distribution

\[
 (\xi-1)d_A(P_{0,A}-i0)^{-2}d_A^*.
\]

## 9. Frozen relative-density and trace firewall

If the distributional family is used, the only admissible trace-like object
on infinite time is a localized or per-unit-time relative density.  Formally,

\[
 \Delta\tau_{1,\xi}(s)
 =\Delta\tau_{1,1}(s)
 + (\xi^s-1)\Delta\tau_0(s),
\]

with stabilizer thresholds, the Gate-693 subtraction and the sphaleron
thimble treated separately.  The Gate-695 paired gauge--\(B\)--ghost
prescription may cancel the determinant-level \(\xi\)-dependence after
compactification; it does not turn the full Lorentzian complex-power density
into a common operator supertrace for arbitrary \(s\).

Every nonzero bounded time-translation-invariant operator on
\(L^2(\mathbb R)\widehat\otimes\mathcal H_\Sigma\) is noncompact in the time
factor.  A time-independent endpoint difference remains decomposable and is
not Schatten merely because it is relative.  Therefore no absolute
Lorentzian trace, Fredholm determinant or trace-class relative operator is
permitted here.

## 10. Frozen stabilizer, phase and dynamics separation

The compact stabilizer dimensions \(h_W=13\) and \(h_\sharp=10\) become
zero-frequency continuous thresholds on \(\mathbb R_t\); they are not simply
finite-dimensional Lorentzian zero modes.  Any density must retain the
Gate-695 declared residual convention.

The physical transverse sphaleron mode remains at \(-2/R^2\) and is
\(\xi\)-independent.  Gate 694's thimble is a separate contour datum.  The
fermionic Dai--Freed phase remains the Gate-692/693 result and is not computed
from the nonminimal bosonic symbol.  This gate proves neither a bath nor an
irreversible transition rate.

## 11. Frozen certificate requirements

The independent standard-library certificate must:

1. verify the frozen registration and all upstream semantic identifiers;
2. derive \(N^2=qN\), the off-cone eigenvalues and the exact symbol inverse;
3. construct the temporal/longitudinal matrices for several exact rational
   \(\xi,\lambda,\nu,z\) values and verify the inverse algebra;
4. establish the maximal multiplication domain, closedness and core theorem
   by sourced/written analytic assertions distinct from numerical checks;
5. verify the Krein-adjoint identity and exhibit failure of Hilbert
   self-adjointness/normality for \(\xi\ne1\);
6. compute exact null-block norms and a growing sequence of inverse norms;
7. test positive-measure neighborhoods and source the essential-supremum
   multiplier criterion;
8. prove the Green-map inverse and BRST intertwining algebra;
9. derive the retained-\(B\) Schur complement and its null growth;
10. distinguish the distributional Feynman family from an operator power;
11. needle the no-Schatten, stabilizer, thimble, Dai--Freed and propagation
    firewalls; and
12. emit a canonical payload SHA-256, semantic common identifier and its own
    file SHA-256.

Computed/static checks and sourced/written assertions must be reported
separately.  No hard-coded expected exit, assigned zero or tautological
identity counts as a computed check.

## 12. Frozen hard kills

Any one of the following forces EXIT G, O or X rather than C or F:

- using \(N/q\) as a bounded Lorentzian Hodge projector;
- importing Gate 695's compact Euclidean domain or determinant;
- calling the maximal domain an ordinary common \(H^2\) domain;
- claiming pointwise invertibility implies a bounded multiplier inverse;
- ignoring positive-measure neighborhoods of the null sequence;
- replacing the original operator by \(JM_\xi\) without a new physical
  measure and BRST theorem;
- calling a causal Green map or the double-pole Feynman distribution an
  \(L^2\) resolvent;
- claiming a Seeley, Agmon, Dunford or definitizable complex-power calculus
  without a nonempty resolvent sector;
- claiming Gate 695 Wick-continues merely by replacing Matsubara frequency by
  real frequency;
- taking an absolute trace or determinant on \(\mathbb R_t\);
- ignoring the stabilizer threshold, sphaleron thimble or determinant-line
  phase;
- claiming a general interacting QME, noncompact Fock line, bath or physical
  rate; or
- closing S3-LOR or S5-BVOPEN.

## 13. Frozen primary-source boundary

The evaluation may use the following primary sources only for their stated
roles:

- B\"ar, *Green-hyperbolic operators on globally hyperbolic spacetimes*,
  arXiv:1310.0738 -- Green operators, causal support and closure of the
  Green-hyperbolic class under composition/direct sums;
- Wrochna--Zahn, *Classical phase space and Hadamard states in the BRST
  formalism for gauge field theories on curved spacetime*, arXiv:1407.8079 --
  causal linear BRST/Hadamard framework, not determinants or complex powers;
- G\'erard--Wrochna, *Hadamard states for the linearized Yang--Mills equation
  on curved spacetime*, arXiv:1403.7153 -- linearized Yang--Mills Hadamard
  input, not a nonminimal spectral theorem;
- Dang--Wrochna, *Complex powers of the wave operator and the spectral action
  on Lorentzian scattering spaces*, DOI 10.4171/JEMS/1389 -- scalar
  Lorentzian complex powers only;
- Wrochna--Zeitoun, *The wave resolvent for compactly supported perturbations
  of static spacetimes*, arXiv:2204.08767 -- scalar uniform Feynman resolvent
  estimates, not the null-Jordan matrix system;
- Gate 690 -- the fixed \(\xi=1\) ultrastatic graph-domain construction;
- Gates 693--695 -- the compact off-flat, Nielsen and retained-\(B\) results.

None of these sources may be promoted into a published theorem for the
nonminimal matrix complex powers.  The empty-resolvent result must be proved
directly from the registered Fourier multiplier.

## 14. Frozen propagation firewall

EXIT C may add one restricted conditional row recording the exact causal
Green family, the fixed-\(\xi\) maximal closure and the spectral no-go.  It
must leave S3-LOR and S5-BVOPEN open.  It sharpens their reason: at
\(\xi\ne1\), the obstruction is not merely missing literature but a
null-characteristic Jordan amplification for the natural positive-\(L^2\)
realization.

The result directs future dynamics toward causal/local BV or compact
relative prescriptions, rather than an absolute nonminimal Lorentzian
spectral trace.  It does not rule out a different enlarged first-order
formulation with new fields, a different Hilbert/Krein completion, or a
renormalized local causal construction; each would be a new theorem with new
physical data.

## 15. Frozen evaluation record

The registration above was frozen with preregistration-prefix SHA-256

`4b3a90012651bec2992a8ee3c9143c3317e112d89a27ab8cf965dbb5d076d0af`

before Script 696 was executed.

### 15.1 Exit

**EXIT C -- CAUSAL/FOURIER PASS AND NULL-JORDAN SPECTRAL OBSTRUCTION.**

For every finite \(\xi>0\), the on-shell nonminimal equation has exact
advanced and retarded Green maps.  For every \(\xi\ne1\), its natural
observer-positive maximal Fourier realization is closed and
Krein-self-adjoint but has empty resolvent.  It therefore has no standard
operator-valued complex powers.  The retained-\(B\) real-time multiplier has
the same obstruction.  A derived Feynman stencil remains only a conditional
distributional construction; its diagonal pullback and spatially summed
meromorphic trace were not promoted here.

### 15.2 Closed maximal realization

Two notation corrections to the frozen display are enforced in the
evaluation without rewriting the preregistration.  The normalized
temporal/spatial-longitudinal (2\times2) block is used only for
\(\lambda>0\): when \(\lambda=0\), (d_{\Sigma,A}\phi=0), so there is no
normalized spatial-longitudinal basis vector and the mode belongs to the
separate stabilizer threshold of Section 10.  Also every occurrence of the
literal string `,qquad` in the frozen formulas means the TeX separator
`\(,\qquad\)`.

Spatial Hodge decomposition is used only before the time Fourier transform.
On the temporal/longitudinal sector the exact multiplier is

\[
 M_\xi=pI+(\xi^{-1}-1)vv^T,
 \quad p=\lambda-\nu^2,
 \quad v=(-i\nu,\sqrt\lambda)^T.
\]

Multiplication by the measurable finite matrix \(M_\xi(\nu,\lambda)\), on
the maximal domain registered in Section 4, is closed.  Indeed, if
\(u_n\to u\) and \(M_\xi u_n\to w\) in the direct-integral Hilbert space, a
subsequence converges fibrewise almost everywhere, so finite-dimensional
closedness gives \(M_\xi u=w\) almost everywhere.  Truncating first in
spatial mode, then in \(|\nu|\), and finally in multiplier norm gives
finite-mode compact-frequency vectors converging in the graph norm.  Smooth
compact-frequency approximation supplies the stated core.

The identity

\[
 M_\xi^\dagger=JM_\xi J,
 \qquad J=\operatorname{diag}(-1,1),
\]

gives the correct domain relation

\[
 \operatorname{Dom}(M_\xi^*)=J\operatorname{Dom}(M_\xi),
\]

because the Hilbert adjoint of a maximal matrix multiplier is maximal
multiplication by the pointwise adjoint.  Therefore
\(M_\xi^\times:=JM_\xi^*J=M_\xi\): the operator is Krein self-adjoint.  It is
important that this does **not** assert
\(J\operatorname{Dom}(M_\xi)=\operatorname{Dom}(M_\xi)\), which is generally
false for the null-Jordan graph norm.  For \(\xi\ne1\), \(M_\xi\) is neither
Hilbert self-adjoint nor normal.  Multiplication by \(JM_\xi\) is a different
maximal Hilbert-self-adjoint problem; the equality
\(\|JM_\xi u\|=\|M_\xi u\|\) fixes its domain but does not make it a
replacement for the gauge operator.

The exact block is a reducing summand for both declared endpoints.  Static
temporal gauge \(A_0=0\) and \(F_{0i}=0\) give

\[
 P_{1,A}^{(1)}(dt\,\phi)=p\,dt\,\phi.
\]

For every positive scalar spatial eigenmode, the on-shell Ward identity gives

\[
 P_{1,A}^{(1)}(d_{\Sigma,A}\phi)
 =d_{\Sigma,A}P_{0,A}\phi
 =p\,d_{\Sigma,A}\phi
\]

after time Fourier transformation.  Its adjoint Ward identity preserves the
orthogonal complement.  Hence the temporal/exact-spatial sector and its
complement reduce the maximal operator.  Compact ellipticity of the spatial
scalar Laplacian supplies \(\lambda_n\to\infty\) for both (A_W) and
\(A_\sharp\).  The null sequence below therefore occurs in an exact reducing
summand at both endpoints; empty resolvent of that summand forces empty
resolvent of the full maximal operator.

The graph domains really differ.  Choose disjoint narrow (L^2)-normalized
frequency packets
about \(\nu_n=\sqrt{\lambda_n}\), with \(\lambda_n\) growing geometrically,
and coefficients \(c_n=\lambda_n^{-1}\) in a vector on which \(vv^T\) is
nonzero.  Their \(L^2\) and \(\xi=1\) graph sums converge after the packet
widths are chosen so that \(|p|\le1\), whereas the \(\xi\ne1\) graph sum has
one order-one contribution per packet and diverges.  Thus the spacetime map
\(d_AP_0^{-1/2}\) is not a bounded Hodge unitary and Gate 690's domain is not
common to the \(\xi\)-family.

### 15.3 Empty resolvent

The exact algebra is

\[
 (vv^T)^2=pvv^T,
\]

and

\[
 (M_\xi-z)^{-1}
 ={I\over p-z}
 +{\xi-1\over(p-z)(p-\xi z)}vv^T
\]

wherever the fibre matrix is invertible.  At \(p=0\),

\[
 (vv^T)^2=0,\qquad \|vv^T\|=2\lambda,
\]

so for fixed \(z\ne0\) the inverse norm grows linearly with \(\lambda\).
Continuity in \(\nu\) thickens each null frequency to an interval of positive
measure on which the norm exceeds any prescribed bound.  Consequently the
pointwise inverse is not an essentially bounded decomposable operator.  A
bounded inverse of a maximal multiplication operator would have to coincide
with that pointwise inverse almost everywhere, so no \(z\ne0\) belongs to
the resolvent.  At \(z=0\), neighborhoods of the characteristic set already
make \(1/p\) unbounded.  Hence

\[
 \boxed{\rho(P_{1,A}^{(\xi),\max})=\varnothing
 \quad(\xi>0,\ \xi\ne1).}
\]

This is stronger than the absence of a published theorem.  On the frozen
positive-\(L^2\) carrier there is no Agmon ray or holomorphic resolvent set
from which Seeley, Dunford or definitizable Krein powers could be built.  The
off-cone eigenvalues \(p,p/\xi\) do not cure the unbounded eigenprojector
\(vv^T/p\).

### 15.4 Exact causal reconstruction

On shell,

\[
 P_\xi=P_1+(\xi^{-1}-1)d_Ad_A^*,
 \qquad d_A^*G_1^\pm=G_0^\pm d_A^*.
\]

Therefore

\[
 P_\xi G_1^\pm
 =I+(\xi^{-1}-1)d_AG_0^\pm d_A^*,
\]

while

\[
 P_\xi(\xi-1)d_A(G_0^\pm)^2d_A^*
 ={\xi-1\over\xi}d_AG_0^\pm d_A^*.
\]

The two corrections cancel.  The right-inverse calculation is identical
using the second Ward identity.  Composition of the two scalar Green maps on
past/future-compact supports preserves causal support.  Thus

\[
 \boxed{G_\xi^\pm
 =G_1^\pm+(\xi-1)d_A(G_0^\pm)^2d_A^*}
\]

is the exact advanced/retarded inverse, and

\[
 G_\xi^\pm d_A=\xi d_AG_0^\pm.
\]

There is no contradiction with empty \(L^2\) resolvent: Green maps are
continuous between test/support spaces, not bounded inverses on spacetime
\(L^2\).

### 15.5 Retained \(B\) and the distributional boundary

For nonreal \(z\), the retained block has Schur complement

\[
 S_z=(p-z)I+
 \left({\mu_B^2\over\xi\mu_B^2+z}-1\right)vv^T.
\]

Give the full retained matrix the maximal multiplier domain
\(\{u:\mathbb M_{\xi,\mu_B}u\in L^2\}\).  If this full operator had a
bounded inverse and the lower scalar block were invertible, bounded
compression to the vector component would give the displayed Schur inverse.
The coefficient of \(vv^T\) cannot vanish for nonreal \(z\), so the same
null sequence makes that compression unbounded.  For real \(z\), either the
Schur complement has this null amplification or its scalar coefficient
vanishes and the continuum \(p=z\) makes the inverse unbounded.  At the
exceptional value \(z=-\xi\mu_B^2\), using the complementary Schur block
shows a zero scalar complement at \(p=0\).  Hence the natural maximal
retained-\(B\) multiplier also has empty resolvent.  This does not contradict
Gate 695, whose compact Euclidean mixed operator has a discrete spectrum and
a different graph problem.

Off the characteristic set, exact finite-matrix algebra gives

\[
 \mathcal R_{\xi,F}(s)
 =\mathcal R_{1,F}(s)
 + (\xi^s-1)d_A\mathcal R_{0,F}(s+1)d_A^*.
\]

Script 696 verifies its integer-power recurrence and Ward factors.  However,
the certificate does not prove all of: meromorphic differentiation of the
scalar family, diagonal pullback through the double pole, uniform spatial
summation on the off-flat endpoint, and relative trace continuation.  The
object therefore remains a **derived conditional Feynman stencil**, not the
complex powers of the closed maximal operator.  This is why the exit is C,
not a stronger distributional exit.

### 15.6 Trace and physical consequences

A nonzero decomposable multiplication operator over the nonatomic time
frequency line is not compact: restrict to a positive-measure set on which
its norm is bounded below and choose infinitely many orthogonal functions
supported on disjoint subsets.  Thus a time-translation-invariant relative
endpoint operator is not Schatten merely because the spatial difference is
relative.  Only localization, compactification, or a density per unit time
can produce a trace-like quantity.

The compact conclusions are unchanged: the local four-dimensional
longitudinal \(a_4\) coefficient is \(\xi\)-invariant, Gate 695's paired
\(B\)/ghost normalization cancels the determinant-level gauge parameter, and
\(\Delta a_4^{\rm BV}=3\beta/(64R)\).  None of these is rederived from an
absolute Lorentzian trace.  The physical transverse sphaleron mode, its
outgoing contour, the residual-stratum convention and the Dai--Freed phase
remain separate.

The result therefore closes the proposed **general \(\xi\ne1\) Lorentzian
complex-power route negatively on the natural carrier**, while improving the
causal side of the programme.  S3-LOR and S5-BVOPEN remain open because no
absolute physical trace, common BV supertrace, interacting QME or noncompact
determinant line has been constructed.  No bath, damping law or irreversible
transition rate is derived.

### 15.7 Certificate record

Script 696 is an expected-exit **C-versus-X integrity certificate**: it proves
all registered EXIT-C requirements or fails closed at X.  The alternate
preregistered F/G/O outcomes would require a new evaluated proof and payload,
not reinterpretation of a partially failing C certificate.

Script `scripts/696_nonminimal_lorentzian_xi_complex_power.py` returned
**31/31 computed/static checks and 17/17 sourced/written assertions** after
this record was added, with:

- exit: `C`;
- common semantic ID: `sc696-9140a95fe43e8c65f6f9`;
- payload SHA-256:
  `9140a95fe43e8c65f6f92997166458ea04f27e4de1a6ea43714b7b61050f8da6`;
- script SHA-256:
  `e39bc5686d64b0c069bd9e7801226dbe0125704add516759758e826430b05f1f`.

The canonical payload is

```json
{"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"absolute_lorentzian_trace":false,"backgrounds":["A_W","A_sharp"],"causal_green_family":true,"closed_operator_complex_powers":false,"common_xi_graph_domain":false,"dai_freed_phase_N0":1,"derived_feynman_stencil":"conditional distribution below operator level","exit":"C","formulation":"on-shell xi-family; B-eliminated plus retained-B obstruction","gate":696,"geometry":"R_t x S3_R/Tstar","interacting_QME":false,"irreversible_rate":false,"noncompact_Fock_line":false,"null_symbol":"nonzero nilpotent Jordan block","relative_level":"localized or density per unit time only","retained_B_lorentzian_complex_powers":false,"xi_ne_1_maximal_operator":"closed Krein-selfadjoint Fourier multiplier","xi_ne_1_resolvent_set":"empty","xi_range":"xi>0; spectral obstruction for xi!=1"}
```
