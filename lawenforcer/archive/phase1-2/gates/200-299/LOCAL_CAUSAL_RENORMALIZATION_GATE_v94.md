# Local causal renormalization gate (SC256)

## Result

On the SC255 admissible-background class, local covariant time-ordered
products can be constructed recursively by causal factorization.  At every
fixed loop order, field order and EFT dimension, the extension ambiguities are
a finite-dimensional space of local Diff × Lorentz × compact-\(K\) densities.

The construction uses the Hadamard singularity and local jets.  It does not
use an absolute trace over the noncompact metric fibre.

## Algebra of local functionals

Let \(\mathfrak F_{\rm loc}\) contain compactly supported functionals

\[
F[\Phi]=\int_X f(x)\,
P\big(j^r\Phi,j^r g,j^r\mathcal B\big)\,d\mu_g,
\]

where \(P\) is a polynomial local density, \(\Phi\) is the complete SC254 BV
field multiplet, and \(\mathcal B\) is an admissible background.  Functionals
are graded by ghost number, Grassmann parity, loop order and EFT dimension.
The microcausal enlargement uses the standard wavefront-set exclusion so that
functional contractions with the SC255 Hadamard two-point functions exist.

Choose a Hadamard parametrix \(H_{\mathcal B}\).  Wick products defined with
two choices \(H_{\mathcal B}\) and \(H_0\) are related by

\[
\alpha_{H_{\mathcal B}-H_0}
=\exp\!\left[
\frac{\hbar}{2}
\left\langle H_{\mathcal B}-H_0,
\frac{\delta^2}{\delta\Phi^2}\right\rangle
\right].
\]

The difference of two Hadamard parametrices is smooth.  On every polynomial
functional the exponential terminates after finitely many contractions.  This
is the precise relative-vacuum implementation: changing the reference changes
finite local terms, not the wavefront singularity or a global determinant.

## Recursive time-ordered products

Define multilinear maps \(\mathcal T_n\) with \(\mathcal T_0=1\) and
\(\mathcal T_1\) equal to the chosen Wick prescription.  Away from the total
diagonal, define \(\mathcal T_n\) recursively by causal factorization:

\[
\mathcal T_n(F_1,\ldots,F_n)
=\mathcal T_{|I|}(F_I)\star
 \mathcal T_{|I^c|}(F_{I^c})
\]

whenever no point in \(I\) lies in the causal past of a point in \(I^c\).
The causal cover and lower products determine a unique distribution off the
total diagonal.  Renormalization is the extension of that distribution to the
diagonal.

The normalization conditions are:

1. locality and covariance;
2. causal factorization;
3. graded symmetry and field independence;
4. microlocal spectrum condition;
5. almost-homogeneous scaling;
6. unitarity/* compatibility;
7. the action Ward identity modulo equations of motion;
8. background agreement for compactly supported changes;
9. BRST Ward identities when the anomaly class of Gate 4 vanishes.

The first eight conditions are compatible with the SC254/SC255 construction.
Condition 9 is intentionally not assumed here.

## Extension and finite counterterms

If a distribution on \(\mathbb R^{4N}\setminus\{0\}\) has scaling degree
\(s\), its extension ambiguity has degree

\[
\omega=s-4N
\]

and is a linear combination of

\[
\partial^\alpha\delta,
\qquad |\alpha|\le\omega.
\]

For finite \(\omega\), the number of four-dimensional multiindices is
\(\binom{4+\omega}{4}\).  It is finite.  Curvature and background dependence
covariantize these terms into local jet polynomials; they do not turn them
into nonlocal functions.

At ghost number zero, the essential counterterms are representatives of

\[
H^0_{\rm loc}(s\mid d)
\]

with canonical dimension at most the declared cutoff \(D\).  BRST-exact,
total-derivative and equation-of-motion terms parameterize field/gauge-fixing
redefinitions and do not add physical Wilson coefficients.

For this theory the representatives are generated, at each fixed \(D\), from
local contractions of:

- Riemann curvature and covariant derivatives;
- compact \(K\) curvature \(F_A\);
- \(D\phi\), \(u\), \(D\nu\), and their invariant potentials;
- covariant fermion bilinears in \(\chi\) and independent \(\psi\);
- the repaired invariant Shiab and \(T\)-tensor vertices;
- background Wilson/Plancherel data only through local covariant coefficient
  tensors.

All building blocks have positive EFT dimension once the volume term is
listed separately.  Hence only finitely many monomials occur at fixed \(D\).
Compactness of \(K\) supplies an invariant projector on every finite tensor
power, so the invariant subspace is finite-dimensional.  Across unbounded
\(D\), the tower is infinite—as an EFT should be.

## Scheme and prediction ledger

Two acceptable prescriptions differ by a local Stückelberg–Petermann map

\[
Z(S)=S+\sum_i\delta c_i\,\mathcal O_i,
\]

triangular in loop order and EFT dimension.  Therefore every calculation must
record:

1. the truncation \((L,N,D)\);
2. the basis of \(H^0_{\rm loc}(s|d)\) used at that order;
3. normalization/matching conditions fixing its coefficients;
4. residual \(E/\Lambda\) and loop error;
5. which claimed quantities are invariant under the remaining finite scheme
   freedom.

The spectral/Plancherel calculation may provide the numbers \(c_i\).  It does
not alter the local classification, and a coefficient not fixed by matching
remains an EFT parameter.

## Verdict and residual

**Gate 3 is closed as an existence and finite-classification theorem.**  The
time-ordered products and their ambiguity space exist locally and covariantly,
and there are finitely many counterterms at every declared order.  A complete
numerical Wilson ledger is not yet claimed; that is Gate 6 matching.

The remaining obstruction is cohomological: Gate 4 must determine whether the
BRST Ward identity has a nontrivial ghost-number-one anomaly.  A nontrivial
class cannot be removed merely because the counterterm space is finite.

Primary references:

- [Hollands–Wald, local Wick polynomials and time-ordered products](https://arxiv.org/abs/gr-qc/0103074)
- [Hollands–Wald, existence of local covariant time-ordered products](https://arxiv.org/abs/gr-qc/0111108)
- [Dang, causal renormalization on curved spacetimes](https://arxiv.org/abs/1312.5674)

## Reproduction

```powershell
python scripts/256_local_causal_renormalization_gate.py
```
