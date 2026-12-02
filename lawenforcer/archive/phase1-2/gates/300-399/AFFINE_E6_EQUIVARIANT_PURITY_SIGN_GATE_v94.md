# Affine-\(E_6\) equivariant purity representative and sign gate (v94)

## Executive result

There is a canonical equivariant **K-theory lift** of the exterior-square
projector, but the present data do not identify it with the physical
\(H^\dagger H\) insertion.

Let \(\mathfrak M_\zeta(v,w)\) be the smooth affine-\(E_6\) quiver variety
with

\[
 v=(6,3,0,5,4,4,2),\qquad
 w=(0,0,1,0,3,0,0).
\]

Its tautological and framing bundles define the universal rank-four
instanton K-class

\[
 \mathcal E_{\rm inst}
 =\mathcal W+(Q_{\rm McKay}-2)\mathcal V,
 \qquad \operatorname{rk}\mathcal E_{\rm inst}=w\cdot\delta=4.
\]

The parent right carrier is therefore represented by the rank-eight class

\[
 \mathcal E_{\rm PS}
 =\underline{\mathbb C^2_R}\otimes\mathcal E_{\rm inst}.
\]

The swap projector lifts without choices to

\[
 [\Lambda^2\mathcal E_{\rm PS}]
 =\lambda^2(\mathcal E_{\rm PS})\in
 K_T(\mathfrak M_\zeta),
\]

and its Chern--Weil polynomial is

\[
 2c_2^T(\mathcal E_{\rm PS})
 =(c_1^T)^2-\operatorname{Tr}
 \left(\frac{iF_T}{2\pi}\right)^2.
\]

At equivariant Chern roots \(x_a\), this is precisely

\[
 (\sum_a x_a)^2-\sum_a x_a^2.
\]

This is the formal equivariant analogue of
\((\operatorname{tr}X)^2-\operatorname{tr}X^2\).

The analogy is not an identification.  The \(x_a\) are equivariant curvature
or moment-map weights, while the vacuum operator uses the nonnegative
endomorphism \(X=H^\dagger H\).  No \(T\)-equivariant section

\[
 \mathcal H:\mathcal E_{\rm PS}^{\,*}\longrightarrow
             \mathcal E_{\rm PS}
\]

or BRST/equivariant extension with zero-form component
\(\mathcal H^\dagger\mathcal H\) has been derived from the boundary/ALE
geometry.  Consequently \(2c_2^T(\mathcal E_{\rm PS})\) is a genuine
equivariant class, but it is not yet the physical purity observable.

The sign question also closes negatively at the present level:

\[
 \boxed{\operatorname{sign}a_\partial\ \text{undetermined},\qquad
        \operatorname{sign}c_\partial\ \text{undetermined}.}
\]

Pointwise positivity of
\(Q(H^\dagger H)\) does not imply positivity of its localized coefficient.
The canonical central \(U(1)\) restriction of the Chern--Weil surrogate is
in fact \(-24u^2\), the charged APS instanton/conjugate phase sum is
\(\omega+\bar\omega=-1\), the Euler denominator and integration orientation
are unchosen, and independent local counterterms can shift
\(a_\partial\) and \(c_\partial\).  None of these data fixes the sign of the
renormalized Wilson coefficients.

The exact audit is
scripts/322_affine_e6_equivariant_purity_sign.py.

## 1. Universal affine-\(E_6\) class

Write

\[
 \mathcal V=\bigoplus_i\mathcal V_i\otimes R_i,\qquad
 \mathcal W=\bigoplus_i\underline{W_i}\otimes R_i,
\]

where \(\mathcal V_i\) are the tautological bundles of rank \(v_i\),
\(\underline{W_i}\) are the framing bundles of rank \(w_i\), and \(R_i\)
are the irreducible \(T^*\)-modules.  The universal ADHM complex has
K-class

\[
 \mathcal E_{\rm inst}
 =\mathcal W+Q_{\rm McKay}\mathcal V
  -\mathcal V-\Lambda^2Q_{\rm McKay}\mathcal V.
\]

Because \(T^*\subset SU(2)\),
\(\Lambda^2Q_{\rm McKay}=1\), giving

\[
 \mathcal E_{\rm inst}
 =\mathcal W+(Q_{\rm McKay}-2)\mathcal V.
\]

The virtual \(V\)-part has rank zero and

\[
 \operatorname{rk}\mathcal E_{\rm inst}
 =\sum_iw_i\dim R_i=w\cdot\delta=4.
\]

This is the universal \(SU(4)\) instanton class associated with the Wilson
framing.  Tensoring by the external \(SU(2)_R\) doublet gives the correct
rank-eight carrier for the parent Majorana block.

The ALE instanton/ADHM framework and equivariant K-homological structures on
quiver varieties are developed by Nakajima
(<https://arxiv.org/abs/1801.06286>,
<https://arxiv.org/abs/math/0103008>).

## 2. Exterior power as the canonical equivariant lift

For any equivariant vector bundle \(\mathcal E\), the transposition on
\(\mathcal E\otimes\mathcal E\) is equivariant.  Therefore

\[
 \mathsf P_-=\frac{1-\tau}{2}
\]

defines \(\Lambda^2\mathcal E\) functorially.  Applied to
\(\mathcal E_{\rm PS}\), this produces a rank-\(\binom82=28\) equivariant
bundle without choosing a basis in the multiplicity-three framing block.

In equivariant K-theory,

\[
 \operatorname{ch}_T(\Lambda^2\mathcal E)
 =\frac12\left[
   \operatorname{ch}_T(\mathcal E)^2
   -\psi^2\operatorname{ch}_T(\mathcal E)
 \right],
\]

where \(\psi^2\) is the second Adams operation.  In Chern roots this is

\[
 \sum_{a<b}e^{x_a+x_b}.
\]

At quadratic Chern--Weil order,

\[
 2c_2^T(\mathcal E)
 =(\sum_a x_a)^2-\sum_ax_a^2.
\]

Thus the exterior-square identity from Gate 321 has a canonical equivariant
counterpart.

## 3. Why \(2c_2^T\) is not yet \(Q(H^\dagger H)\)

There are three distinct objects:

1. the K-class \(\lambda^2(\mathcal E_{\rm PS})\);
2. its equivariantly closed Chern--Weil representative built from \(F_T\);
3. the scalar function
   \(Q(H^\dagger H)\) on the parent field configuration space.

The first two are defined by the quiver data.  The third belongs to the
finite Pati--Salam scalar sector.  To identify them requires a
moduli-dependent, equivariant Higgs morphism \(\mathcal H\) and a BRST
extension whose equivariant curvature has zero-form component
\(\mathcal H^\dagger\mathcal H\).  Neither the universal ADHM complex nor the
finite spectral triple supplies such a map between their configuration
spaces.

A nonconstant gauge-invariant scalar function on
\(\mathfrak M_\zeta\) is not automatically an equivariant cohomology class:
its ordinary differential need not vanish.  Equivariant localization
requires a closed extension or a supersymmetric/BRST observable, not merely
an invariant polynomial.

### The canonical graph path is zero in the committed dimension vector

The affine-\(E_6\) graph is a three-arm tree.  Between the framed tips
\(4\) and \(2\) there is a unique undirected path

\[
 4-3-0-1-2.
\]

The formal doubled-quiver composition would be

\[
 \mathcal K_{24}
 =J_2B_{21}B_{10}B_{03}B_{34}I_4:
 \underline W_4\longrightarrow\underline W_2.
\]

But the committed dimension vector has \(v_2=0\).  Hence

\[
 B_{21}:V_1\to V_2=0,
 \qquad J_2:V_2=0\to W_2
\]

are zero and therefore

\[
 \boxed{\mathcal K_{24}=0.}
\]

The nonzero arbitrary \(1\times3\) matrix formerly used in the numerical
audit did not respect the quiver dimension vector.  Thus there is no
intrinsic framed-arm connector in this sector, even before the rank,
\(SU(2)_R\), and BRST obstructions are considered.  A nonzero connector
requires changing the dimension vector or adding a new boundary morphism.

## 4. Fixed-weight test: the Chern class is not positive purity

The only basis-free effective framing torus is the relative central
\(U(1)\).  In the \(SU(4)\) determinant convention its fundamental weights
are

\[
 (-3u,u,u,u).
\]

After tensoring with the \(SU(2)_R\) doublet, the eight roots are

\[
 (-3u,-3u,u,u,u,u,u,u).
\]

Their sum vanishes, while their sum of squares is \(24u^2\).  Therefore

\[
 \left.2c_2^T(\mathcal E_{\rm PS})\right|_{U(1)_{\rm rel}}
 =-24u^2.
\]

By contrast, for \(X=H^\dagger H\succeq0\),

\[
 Q(X)=2\sum_{a<b}\lambda_a\lambda_b\ge0.
\]

The opposite behavior is not a contradiction: equivariant Chern roots are
signed weights, not eigenvalues of a positive Hermitian endomorphism.  It is
an exact warning that the Chern-class surrogate cannot determine the sign of
the physical purity coefficient.

## 5. APS phase and sign accounting

For the charged framing, the committed determinant convention gives

\[
 \rho=-\frac43,\qquad
 e^{-i\pi\rho/2}=\omega=e^{2\pi i/3}.
\]

At zero theta angle the conjugate saddle contributes \(\bar\omega\), hence

\[
 \omega+\bar\omega
 =2\cos\frac{2\pi}{3}=-1.
\]

This is a definite real phase factor, but it is not the sign of either
Wilson coefficient.  The full coefficient also contains:

- the sign from expanding the bosonic or fermionic determinant;
- the equivariant Euler class of the normal complex;
- the orientation of the integration cycle;
- the sign and normalization of the \(H\) or \(S\) vertex;
- possible neutral-sector contributions with a different APS phase;
- the local renormalization prescription.

Changing the determinant convention conjugates \(\omega\) and leaves the
zero-theta pair sum at \(-1\).  A theta angle changes it to

\[
 2\cos\left(\theta+\frac{2\pi}{3}\right),
\]

which itself changes sign as \(\theta\) varies.

Even before localization, the logarithmic expansion distinguishes
statistics:

\[
 -\operatorname{Tr}\log(1+GV)
 =-\operatorname{Tr}(GV)
  +\frac12\operatorname{Tr}(GV)^2
  -\frac13\operatorname{Tr}(GV)^3+\cdots
\]

for a fermionic determinant, while a bosonic
\(\frac12\operatorname{Tr}\log\) has the opposite even-order signs.
The two-point and exterior-square four-point reduced amplitudes therefore
cannot acquire a sign from representation theory alone.

## 6. Renormalized-sign no-go

Both

\[
 \operatorname{tr}(SS^\dagger)
 \quad\hbox{and}\quad
 (\operatorname{tr}X)^2-\operatorname{tr}X^2
\]

are local Pati--Salam invariants.  Finite local counterterms may shift their
renormalized coefficients independently:

\[
 a_\partial\mapsto a_\partial+\delta a,\qquad
 c_\partial\mapsto c_\partial+\delta c.
\]

Therefore their signs are not topological invariants of the quiver variety.
A sign becomes meaningful only after specifying:

1. the physical FI chamber and torus lift;
2. the determinant/Pfaffian line and orientation;
3. the BRST-closed Higgs and \(S\) observables;
4. the integration cycle or decay prescription;
5. a renormalization condition fixing the finite local counterterms.

No subset of the currently derived data fixes all five.

## 7. Gate verdict

The strongest correct result is

\[
 \boxed{
 \begin{gathered}
 \lambda^2(\mathcal E_{\rm PS})\in K_T(\mathfrak M_\zeta)
 \quad\text{is canonical},\\
 2c_2^T(\mathcal E_{\rm PS})
 \quad\text{is its Chern--Weil purity analogue},\\
 \mathcal H^\dagger\mathcal H
 \longleftrightarrow F_T
 \quad\text{is not derived},\\
 \operatorname{sign}a_\partial,\operatorname{sign}c_\partial
 \quad\text{are not fixed}.
 \end{gathered}}
\]

The next irreducible construction is no longer “find an equivariant
polynomial.”  It is to build a \(T\)-equivariant/BRST complex containing the
universal path \(\mathcal K_{24}\), the \(SU(2)_R\) carrier, and the finite
Majorana composite, with a specified zero-form moment map
\(\mu_H=H^\dagger H\).  Only that construction can turn the canonical
exterior-power K-class into the physical observable whose localized
coefficient can be compared with

\[
 a_\partial>2\mu,\qquad c_\partial>\frac12.
\]
