> # PARTLY STALE — the scalar phenomenology is RETRACTED
> **Withdrawn:** the scalar-spherical phenomenology derived from these moments.
> **Stands:** the vacuum four-channel Plancherel moment calculation itself,
> which is closed and verified by `scripts/227_physical_spinor_moments.py`.
> A retraction that was announced once and then contradicted at four downstream
> sites (see `STRUCTURE_REVIEW_2026-07-15.md`), which is why it is banner-level
> here rather than a status line.

# SC227 — Physical four-channel spinor Plancherel moments

Date: 2026-07-14  
Status: vacuum moment calculation closed; scalar phenomenology retracted  
Verification: `scripts/227_physical_spinor_moments.py`

## 1. Question

SC226 proved that the geometric spin Dirac square on

\[
F_0=SL(4,\mathbb R)/SO(4)
\]

does not use the scalar spherical measure or its gap.  It has four physical
Plancherel channels, each with multiplicity four,

\[
\rho_a(\lambda)=\prod_{i<j}{u_{ij}\over2}
\begin{cases}
\coth(\pi u_{ij}/2),&a\in\{i,j\},\\
\tanh(\pi u_{ij}/2),&a\notin\{i,j\},
\end{cases}
\qquad
D_{F_0}^2=|\lambda|^2+\frac12.
\]

This reopened every use of the scalar ratio `f6/f5 = 0.0855`.  SC227 computes
the physical replacement.

## 2. Moment definition and normalization

Suppressing the common Plancherel constant `((2π)^3 |W|)^−1`, in the same
reduced normalization used by the scalar verifier, define

\[
\widetilde f_k^{\rm spin}
=\Gamma(k)\,4\sum_{a=1}^4\int_{\mathfrak a^*}
\left(|\lambda|^2+\frac12\right)^{-k}\rho_a(\lambda)\,d^3\lambda.
\]

The factor four is the multiplicity of each M-character.  The Weyl group acts
transitively on the four channels, but all four are retained explicitly in the
verification.  The omitted global constant cancels from every ratio.

## 3. Convergence proof

At a Weyl wall,

\[
{u\over2}\coth{\pi u\over2}\longrightarrow {1\over\pi},
\qquad
{u\over2}\tanh{\pi u\over2}={\pi u^2\over4}+O(u^4).
\]

Thus every channel density is locally bounded.  At infinity all six rank-one
factors are linear, so each density has degree six.  The rank-three radial
Jacobian then gives

\[
r^2\,r^6(r^2+1/2)^{-k}\,dr
=r^8(r^2+1/2)^{-k}\,dr.
\]

It is integrable at infinity exactly when `8 − 2k < −1`, hence

\[
\boxed{k>9/2}.
\]

The physical moments `f5`, `f6`, and `f7` therefore all exist.  The spectral
dimension remains nine, as SC226 found.

## 4. Quadrature and tail control

Put

\[
A_{\rm spin}(r)=\int_{S^2}4\sum_a\rho_a(r\omega)\,d\omega.
\]

The calculation uses the exact density from zero to a matching radius `R`.
The ultraviolet tail uses

\[
A_{\rm UV}(r)=16r^6\int_{S^2}\prod_{i<j}
{|\omega_i-\omega_j|\over2}\,d\omega.
\]

With `u=1/r`, its radial tail is

\[
\int_0^{1/R}{u^{2k-10}\over(1+u^2/2)^k}\,du.
\]

The production calculation uses a `64 × 128` Gauss–Legendre/trapezoidal
angular grid and 640 radial nodes:

| R | f5 | f6 | f7 | f6/f5 | f7/f6 |
|---:|---:|---:|---:|---:|---:|
| 30 | 2.1394863481 | 2.7729912359 | 9.5457351285 | 1.2961013929 | 3.4423964291 |
| 50 | 2.1395434584 | 2.7729914571 | 9.5457351296 | 1.2960668998 | 3.4423961550 |
| 80 | 2.1395582081 | 2.7729914779 | 9.5457351297 | 1.2960579747 | 3.4423961291 |

The relative matching-radius spread is `3.36 × 10^−5` for `f5`,
`8.73 × 10^−8` for `f6`, and `1.19 × 10^−10` for `f7`.  A separate
`96 × 192` angular refinement changes `f6/f5` by less than `3 × 10^−5`.
The quoted uncertainty conservatively covers both effects.

## 5. Result

\[
\widetilde f_5^{\rm spin}=2.13955(8),\qquad
\widetilde f_6^{\rm spin}=2.7729915(20),\qquad
\widetilde f_7^{\rm spin}=9.5457351(30),
\]

and

\[
\boxed{{f_6^{\rm spin}\over f_5^{\rm spin}}=1.2961(1)},
\qquad
{f_7^{\rm spin}\over f_6^{\rm spin}}=3.44240(2).
\]

The degree-six ultraviolet model alone gives

\[
{f_6\over f_5}={5-9/2\over1/2}=1.
\]

The exact physical density is 29.6% above that value.  This is the opposite of
the scalar channel, where six tanh factors suppress the exact ratio below its
ultraviolet value.  The three coth factors give finite wall weight precisely
where the scalar density vanishes.

## 6. Required correction

The scalar-spherical chain

\[
0.0855\longrightarrow\kappa^{\rm FP}=0.844
\longrightarrow\lambda(\Lambda_{\rm PS})=0.0176
\]

is not a physical spinor calculation.  Literal substitution of the physical
vacuum ratio into the inherited formulae gives only the diagnostics

\[
\pi^2{f_6\over f_5}=12.792(1),\qquad
{\pi^2\over48}{f_6\over f_5}=0.2665(1),\qquad
{M_S\over\Lambda}=\sqrt{{8\over25}{f_6\over f_5}}=0.6440(1).
\]

At `Λdet = 7.46 × 10^14 GeV`, the last number is
`MS ≈ 4.80 × 10^14 GeV`, roughly nine times the CMB-required value.  Therefore:

1. the old Higgs-quartic boundary value is retracted as a physical prediction;
2. the old near-CMB Starobinsky claim and its small trace-tower repair are
   retracted;
3. scalar moment insertion bounds in the support-channel chain are reopened.

The large diagnostic numbers are not promoted to new interacting predictions.
That requires the next calculation: determine how every term in the five-term
off-vacuum operator changes the four M-characters, build the minimal channel
algebra, and prove affiliation before forming its heat trace.

## 7. Reproducibility

Run:

```powershell
python scripts/227_physical_spinor_moments.py
```

The verifier checks the orthonormal spectral coordinates, wall limits,
positivity, four-channel multiplicity, Weyl equality, the ultraviolet factor
16, matching-radius stability, both headline ratios, and the old scalar result
as an independent control.
