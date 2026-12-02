# The transferred Pati--Salam scalar potential on the \(Y^{14}\) finite data

## Outcome

The generalized Pati--Salam scalar calculus transfers exactly to the finite
data recovered from the \(Y^{14}\) bundle.  In \(Y^{14}\) notation its
one-generation fundamental fields are

\[
 \phi_{\dot a}{}^{b}\in(2_R,\bar 2_L,1),\qquad
 \Delta_{\dot aJ}\in(2_R,1_L,4),\qquad
 \Sigma_I{}^J\in(1,1,1\oplus15).
\]

The transfer, however, does **not** provide a global dynamical derivation of
the Standard Model vacuum.  The exact conclusions are:

1. the complete transferred polynomial has a universal sum-of-squares lower
   bound;
2. on the ordinary one-generation scalar-coupling branch that bound is
   attained at \(\Delta=0\), so the global minimum has no Majorana breaking;
3. a decomposable Standard-Model-aligned \(\Delta\) has a nonempty strict
   stability domain when the remaining scalar background is held fixed;
4. the illustrative point used in the original Pati--Salam analysis is a
   saddle once the omitted \((\Sigma,\Delta)\) directions are restored;
5. consequently this potential is not a second completed breaking mechanism
   competing with the independent relative-vacuum/non-Wilson construction.

Thus the algebraic and representation-theoretic results survive unchanged,
but the unmodified transferred scalar action does not select their desired
Majorana orbit globally.

## 1. Self-contained \(Y^{14}\) field dictionary

Use dotted weak indices \(\dot a,\dot b=1,2\) for \(SU(2)_R\), undotted
indices \(a,b=1,2\) for \(SU(2)_L\), and \(I,J=1,\ldots,4\) for
\(SU(4)\).  Define

\[
 \widetilde\phi=\sigma_2\overline\phi\,\sigma_2.
\]

Let \(k^\nu,k^e,k^u,k^d\) denote the Dirac Yukawa data and \(k^R\) the
right-neutrino Majorana datum.  For one generation these may be treated as
complex numbers; with generations restored, products below also carry the
corresponding flavour matrices and traces.

The generalized finite fluctuation \(A^{(1)}+A^{(2)}\) is encoded by the two
composite fields

\[
\begin{aligned}
 S_{\dot aI}{}^{bJ}
 &=\bigl(k^\nu\phi+k^e\widetilde\phi\bigr)_{\dot a}{}^b
       \Sigma_I{}^J\\
 &\quad+\bigl(k^u\phi+k^d\widetilde\phi\bigr)_{\dot a}{}^b
       \bigl(\delta_I{}^J-\Sigma_I{}^J\bigr),\\[2mm]
 H_{\dot aI\dot bJ}
 &=(k^R)^*\Delta_{\dot aJ}\Delta_{\dot bI}.
\end{aligned}
\]

This is the transferred beyond-first-order calculus, not an additional
assumption about the \(Y^{14}\) representation.  The quadratic appearance of
\(\Delta\) in \(H\) is the contribution of the second-order fluctuation.

## 2. Exact compact potential

Suppressing the common factor \(1/(2\pi^2)\), the finite scalar potential is

\[
\begin{aligned}
 V={}&F_0\left[
   \frac12\operatorname{Tr}(HH^\dagger HH^\dagger)
   +2\operatorname{Tr}(H^\dagger HSS^\dagger)
   +\operatorname{Tr}(SS^\dagger SS^\dagger)
 \right]\\
 &-F_2\left[
   \operatorname{Tr}(H^\dagger H)
   +2\operatorname{Tr}(SS^\dagger)
 \right].
\end{aligned}
\]

Here \(F_0>0\), and the displayed convention absorbs the appropriate cutoff
power into \(F_2\).  Put

\[
 X:=H^\dagger H\succeq0,\qquad
 Y:=SS^\dagger\succeq0,\qquad
 \mu:=\frac{F_2}{F_0}>0,
\]

and write \(P:=V/F_0\).  On the eight-dimensional \((2_R,4)\) block,

\[
 P=\frac12\operatorname{Tr}X^2+2\operatorname{Tr}(XY)
    +\operatorname{Tr}Y^2-\mu\operatorname{Tr}X
    -2\mu\operatorname{Tr}Y.
\]

This invariant formula is the useful self-contained form of the transferred
potential.  It contains all mixed \(\phi\), \(\Delta\), and \(\Sigma\)
terms through the displayed composite map.

## 3. A nonempty analytic stability domain on the aligned slice

Choose the decomposable Standard-Model-aligned direction

\[
 \Delta_{\dot aJ}=w\,\delta_{\dot a1}\delta_{J1}
\]

and hold a diagonal \(S\)-background fixed.  Denote its four weights by

\[
 a=s_{0\ell},\qquad b=s_{1\ell},\qquad
 c=s_{0c},\qquad d=s_{1c},
\]

where \(0,1\) label the two right-weak entries, \(\ell\) is the selected
lepton direction, and \(c\) is any colour direction.  With
\(\kappa:=|k^R|\), the nonzero rank-one stationary solution obeys

\[
 \kappa^2w^4=\mu-2a^2,
 \qquad \mu>2a^2.
\]

Diagonalizing the full real Hessian in all \(\Delta\) components gives the
following necessary and sufficient nonnegativity conditions, apart from the
expected phase-orbit zero mode:

\[
 \boxed{
 c^2\ge a^2,\qquad
 b^2\ge a^2,\qquad
 c^2+b^2\ge\mu.}
\]

Strict inequalities give strict transverse stability in the \(\Delta\)
sector.  Comparing the remaining coordinate stratum also requires
\(d^2\ge a^2\).  The mode interpretation is transparent:

- \(c^2-a^2\) controls same-\(SU(2)_R\), colour fluctuations;
- \(b^2-a^2\) controls the other-\(SU(2)_R\), lepton fluctuation;
- \(c^2+b^2-\mu\) controls the mixed other-\(SU(2)_R\)/colour modes.

The domain is nonempty.  One explicit interior point at \(\mu=1\) is

\[
 k^\nu=0,\quad k^u=1,\quad k^d=2,\quad
 k^e=\sqrt{\frac{17}{5}},\quad
 u=1,\quad v^2=\frac5{17},\quad
 \kappa^2w^4=1.
\]

It gives

\[
 (a,b,c,d)=
 \left(0,1,\sqrt{\frac5{17}},2\sqrt{\frac5{17}}\right),
\]

so every displayed inequality is strict.  The aligned radial Hessian is also
nondegenerate: its relevant determinant is

\[
 16\left(\sqrt{17/5}-2\right)^2\,3(1^2+2^2)>0.
\]

The implicit-function theorem therefore supplies an open neighbourhood of
stationary, strictly stable points **within this aligned/constrained
problem**.  This qualifier is essential.  The same point is not stationary
under arbitrary independent \(\phi\) and \(\Sigma\) variations, so it does
not establish a nonempty full-field local-stability domain.

## 4. Global sum-of-squares theorem

The compact potential has the exact identity

\[
\boxed{
 P+8\mu^2
 =\frac12\lVert X+Y-\mu I_8\rVert_F^2
  +\operatorname{Tr}(XY)
  +\frac12\lVert Y-\mu I_8\rVert_F^2.}
\]

Because \(X,Y\succeq0\), one has \(\operatorname{Tr}(XY)\ge0\).  Hence

\[
 P\ge-8\mu^2.
\]

Equality is possible only if

\[
 X=0,qquad Y=\mu I_8,
\]

or equivalently

\[
 H=0,qquad SS^\dagger=\mu I_8.
\]

On the one-generation branch with real \(k^u+k^d\ne0\), this lower bound is
actually in the image of the fundamental fields:

\[
 \Delta=0,qquad \Sigma=0,qquad
 \phi=\frac{\sqrt\mu}{k^u+k^d}I_2.
\]

Indeed \(\widetilde\phi=\phi\), so \(H=0\) and
\(S=\sqrt\mu I_8\).  Thus

\[
 \boxed{V_{\min}=-\frac{F_0}{2\pi^2}8\mu^2,qquad \Delta=0}
\]

on this branch.  The unmodified transferred potential therefore does not
globally select the decomposable Majorana line.

For general flavour matrices the composite identity and its equality
conditions remain universal, while reachability of \(Y=\mu I_8\) inside the
fundamental-field image must be checked separately.  The one-generation
result is already enough to rule out a universal global-vacuum theorem for
the desired orbit.

## 5. Why the illustrative published point is not a full local minimum

For the illustrative parameters

\[
 k^\nu=k^e=1,\qquad k^R=k^u=k^d=2,qquad \mu=1,
\]

take the only nonzero fundamental entries to be

\[
 \Delta_{11}=\frac1{\sqrt2},\qquad
 \Sigma_1{}^1=2,
 \qquad \phi_1{}^1=\frac12.
\]

The original analysis establishes nonnegative Hessian eigenvalues in the
\(\Delta\) directions.  It does not establish positivity in the full
\((\phi,\Delta,\Sigma)\) field space.  An explicit omitted descent path is

\[
 \Sigma_1{}^1=2+\varepsilon,qquad
 \Delta_{11}=\left(\frac{1-\varepsilon^2/2}{4}\right)^{1/4},
 \qquad \phi_1{}^1=\frac12.
\]

Direct substitution into the transferred potential gives

\[
 P(\varepsilon)-P(0)=-\frac{\varepsilon^2}{2}.
\]

Therefore every sufficiently small nonzero \(\varepsilon\) lowers the
energy.  The point is a full-field saddle, not a local minimum.  Its
normalized value is \(-13/2\), whereas the exact competitor

\[
 \Delta=0,qquad\Sigma=0,qquad\phi=\frac14I_2
\]

has \(P=-8\).

There is a second warning even before coupling to \(S\).  In the isolated
\(S=0\) Majorana sector, in the \(\mu=1\) normalization, let

\[
 p=\frac{\operatorname{Tr}[(\Delta\Delta^\dagger)^2]}
        {[\operatorname{Tr}(\Delta\Delta^\dagger)]^2}
 \in\left[\frac12,1\right].
\]

After minimizing the norm, the energy is proportional to

\[
 P_{\min}(p)=-\frac1{2p^2}.
\]

The decomposable rank-one orbit has \(p=1\) and value \(-1/2\), while the
equal-singular-value rank-two orbit has \(p=1/2\) and value \(-2\).  The
isolated Majorana quartic therefore also prefers rank two rather than the
Standard-Model line.

## 6. Relation to the independent relative-EFT/non-Wilson work

The two constructions answer different questions.

| Feature | Transferred finite spectral potential | Relative-vacuum/non-Wilson construction |
|---|---|---|
| Configuration space | Finite inner fluctuations \((\phi,\Delta,\Sigma)\) | Lorentzian fields around a selected metric/relative-vacuum branch |
| Action | Euclidean cutoff spectral-action polynomial | Local renormalized EFT with BRST/BV control below the first omitted threshold |
| What is derived | Parent algebra, scalar representations, composite potential, exact stabilizer | Consistency of a chosen low-energy branch, conditional on unmatched Wilson coefficients |
| Vacuum status | Global minimum is non-Majorana on the reachable one-generation branch | Vacuum/branch is background or matching data; it is not minimized by the finite polynomial |
| Predictive limitation | Desired orbit requires an added restriction or term | Relevant and marginal coefficients remain inputs until microscopic matching is supplied |

They can coexist: the transferred finite fields may be included as a matter
sector of the relative EFT and their coefficients may be matched at a heavy
threshold.  They cannot presently be identified.  A relative determinant is
not the finite spectral scalar potential, and the existence of a consistent
EFT around a selected branch does not prove that branch is the global
minimum of the finite spectral action.

One could stabilize the decomposable Majorana line by freezing the dangerous
\(S\)-directions, constraining \(SS^\dagger\), or adding symmetry-allowed
mass, portal, or quartic terms.  Such a modification may be perfectly
legitimate as EFT matching data.  It would not be a parameter-free
prediction of the transferred spectral action.

The correct relationship is consequently:

\[
\boxed{
 \begin{gathered}
 \text{the non-Wilson first-order equalizer remains an exact algebraic}\\
 \text{selection theorem, while the relative-EFT vacuum remains independent;}\\
 \text{the unmodified transferred Pati--Salam potential supplies no}\\
 \text{competing global mechanism, and no full local one is established.}
 \end{gathered}}
\]

## 7. Paper-level verdict

This calculation is worth retaining, but its scientific value is diagnostic
rather than the hoped-for positive vacuum theorem.  It establishes, in a
particularly clean way, all of the following:

- the generalized Pati--Salam scalar calculus really is present on the
  \(Y^{14}\)-recovered parent data;
- the frequently cited Majorana vacuum test is only a restricted Hessian
  test;
- the full compact potential admits an exact global solution;
- the desired Standard Model stabilizer and the energetically preferred
  vacuum are distinct statements;
- any successful dynamical completion must add identifiable new structure.

That is a substantive no-go/diagnostic result.  It should not be advertised
as a second derivation of Standard Model symmetry breaking.  In a paper, the
strongest honest framing is: **geometric recovery of the spectral
Pati--Salam parent and its Standard Model equalizer, followed by an exact
global obstruction for the minimally transferred scalar action.**

## 8. Reproduction

Run

    python scripts/295_y14_ps_potential_stability.py
    python scripts/297_y14_ps_potential_global_no_go.py

The first script derives the aligned \(\Delta\)-sector Hessian factors.  The
second checks the composite square completion, reachable global vacuum,
nonempty constrained stability domain, isolated-rank comparison, explicit
descent path, and mechanism comparison.  Its current audit returns 36 passes
with no failures.

## Reference

A. H. Chamseddine, A. Connes, and W. D. van Suijlekom, *Beyond the Spectral
Standard Model: Emergence of Pati--Salam Unification*, JHEP 11 (2013) 132,
[arXiv:1304.8050](https://arxiv.org/abs/1304.8050).

## 9. Classification of nonzero full stationary profiles

The existence audit can be sharpened beyond the published aligned point.
At \(S=0\), both a rank-one representative
\(\Delta_1=w e_{11}\) and an equal-rank-two representative
\(\Delta_2=w(e_{11}+e_{22})\) solve the full fundamental stationarity
equations when

\[
 w^4=\frac{\mu}{\kappa^2}.
\]

Their compact-potential values are respectively \(-\mu^2/2\) and
\(-2\mu^2\), so the isolated Delta sector prefers rank two.  This does not
produce a viable charged vacuum.  For either representative, \(X=H^\dagger
H\) has a nontrivial kernel.  Taking \(SS^\dagger=\epsilon^2|v\rangle
\langle v|\) with \(v\in\ker X\) gives

\[
 P(\epsilon)-P(0)=-2\mu\epsilon^2+\epsilon^4,
\]

and hence a Hessian eigenvalue \(-4\mu\).  Both nonzero stationary profiles
are full-field saddles.  Together with the exact reachable global solution
\(\Delta=0\), this proves that the minimally transferred action contains no
dynamically stable nonzero charged profile.  The classification is checked
in `scripts/308_cubic_vertex_charged_profile_existence.py`.
