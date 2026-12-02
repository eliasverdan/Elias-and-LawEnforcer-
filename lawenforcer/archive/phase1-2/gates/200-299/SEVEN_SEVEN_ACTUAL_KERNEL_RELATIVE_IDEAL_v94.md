# SC234 — Actual non-decaying kernel and relative-ideal obstruction

Date: 2026-07-14  
Status: actual kernel class fixed; ordinary relative route closed; exceptional semifinite thresholds proved  
Verification: `scripts/234_actual_kernel_relative_ideal.py`

## Result

SC229 left two possibilities for a generic off-vacuum coefficient: a genuine
two-frequency Plancherel kernel, or a fixed-parameter channel matrix in the
programme's frozen fibre frame.  The existing coupled-Dirac proposition decides
which model v94 actually commits to:

> every five-term coefficient has the form `[x-dependent] tensor [constant
> fibre operator]`, and the perturbation is fibre-coordinate-independent and
> non-decaying.

Consequently SC234 does **not** acquire the compact support or fibre decay needed
by the tentative relative route.  Within this stated constant-coefficient
model, define

\[
\begin{aligned}
B_a(x)&=\gamma^\mu A_\mu^{AB}(x)\otimes\Sigma_{AB},\\
B_c(x)&=\frac14F^r_{\mu\nu}(x)\gamma^{\mu\nu}\gamma_5
        \otimes(\gamma_F)_r,\\
B_d(x)&=\frac12(D_\mu\varepsilon_A)(x)\gamma_5\gamma^\mu
        \otimes T_F^A,
\qquad B=B_a+B_c+B_d.
\end{aligned}
\]

The fibre transform is a delta kernel,

\[
K_B(x;\lambda,\lambda')=B(x)\,\delta(\lambda-\lambda'),
\]

and for `D_s=D_0+sB`,

\[
P_s-P_0=s\{D_0,B\}+s^2B^2.
\]

The first term is affine in the fibre momentum.  Thus the squared-operator
kernel remains supported on `lambda=lambda'`, with symbol order one.

## Ordinary relative ideal: exact no-go

Let `R_s(z)=(P_s-z)^{-1}`.  The resolvent identity gives

\[
R_s(z)-R_0(z)
=-R_s(z)(P_s-P_0)R_0(z).
\]

Its leading symbol has order `-3`.  High-energy decay of this symbol does not
make the operator compact on a non-atomic direct integral.  The elementary
reason is decisive: if a matrix multiplier `M(λ)` is nonzero on a set of
positive Plancherel measure, there is an `epsilon>0` and an infinite orthonormal
family supported on disjoint subsets on which `||M(λ)v(λ)||>=epsilon`.  Their
images have no convergent subsequence.  Therefore

\[
R_s(z)-R_0(z)\notin\mathcal K,
\qquad
e^{-tP_s}-e^{-tP_0}\notin\mathcal L^1
\]

for a generic nonzero fibre-constant perturbation.  The heat-difference trace
norm is fibre-volume times a nonzero density.

This does not contradict SC202/204: their ordinary trace-class heat statement
was proved on the compactified 13-dimensional branch.  It does correct the old
interpretation of SC156 on the *absolute noncompact* fibre.

## Why the physical four-channel transform is even stricter

SC226 has channel measures `rho_a(lambda)d lambda`.  Near the wall
`u_12=lambda_1-lambda_2=0`, channels 1 and 2 contain the odd factor

\[
\frac{u_{12}}2\coth\frac{\pi u_{12}}2\longrightarrow\frac1\pi,
\]

while channels 3 and 4 contain the even factor

\[
\frac{u_{12}}2\tanh\frac{\pi u_{12}}2
\sim\frac{\pi u_{12}^2}{4}.
\]

Hence `rho_1/rho_3 ~ C |u_12|^-2`.  The raw fixed-`lambda` identification
between the two weighted channel spaces requires a Radon–Nikodym amplitude
growing as `|u_12|^-1`.  A constant `M4` channel matrix is therefore not even a
bounded decomposable operator in the raw SC226 normalization.  Renormalizing it
to a bounded partial isometry returns the SC228 trace obstruction: its source
and range projections have unequal trace.

Thus the two programme statements — constant fibre matrices and the physical
unequal channel measures — cannot be combined into a naïve pointwise matrix
Plancherel algebra.

## The positive result on the exceptional affiliated subsector

There remains a precise positive theorem for channel-diagonal terms and exact
normalized Weyl/Knapp–Stein transitions, because those are affiliated with the
SC228 group-measure-space algebra.

The physical fibre has spectral dimension 9 (`rho(r)dr ~ r^8 dr`).  Including
the compact base/conformal factor gives spatial spectral dimension 13.  Since
the first resolvent difference has order `-3`,

\[
R_s-R_0\in L^p(\tau)
\quad\Longleftrightarrow\quad
\begin{cases}
p>3,&\text{fibre only},\\
p>13/3,&\text{full spatial operator}.
\end{cases}
\]

For powers,

\[
R_s(z)^m-R_0(z)^m
\quad\hbox{has order}\quad-(2m+1).
\]

The first trace-class powers are therefore

\[
m_{\rm fibre}=5,
\qquad
m_{\rm full}=7.
\]

The preceding powers `m=4` and `m=6` are strict logarithmic borderlines.  If
the order-one anticommutator vanishes and the perturbation is genuinely order
zero, the full threshold improves to `m=6`.

These thresholds imply a semifinite relative heat ideal by the contour or
Duhamel calculus — but only after affiliation.  They do not rescue the generic
fixed-parameter channel-changing matrices.

## Correction to the mass-supertrace statement

SC156 correctly computed a *graded heat-density expansion per unit fibre
volume*:

\[
\theta_{\rm rel}(t)
\sim -t^{-4}\,\operatorname{Str}\mathcal M^2+\cdots,
\qquad
\operatorname{Str}\mathcal M^2=-\frac{27}{4}R_X.
\]

But it incorrectly promoted cancellation of the signed moment tower to
ordinary trace-class membership.  A supertrace can vanish through cancellation
while the trace norm is positive and volume-divergent.  Moment cancellation
removes ultraviolet coefficients of a renormalized density; it does not make a
nonzero homogeneous multiplier compact.

The nonzero `-27/4 R_X` remains important: it shows that even the graded
per-volume density is not ultraviolet-finite without the prescribed local
counterterms.  It is an additional obstruction, not the criterion for operator
trace-class membership.

## Programme consequence

The relative route proposed after SC229 survives only after adding new input:

1. fibre localization/decay, contradicting the current coupled-Dirac
   proposition;
2. a compact quotient, changing the exact Plancherel problem; or
3. restriction to the channel-diagonal/normalized-Weyl covariant subsector
   (subsequently tested and generically excluded by SC235).

For the full generic nonperturbative five-term family, neither the absolute nor
the ordinary relative trace is now available.  SC235 proves that the crossed
product closes abstractly but the local sourced five-term equations do not
preserve it.  Only the source-free diagonal vacuum survives.  The programme
must therefore choose explicitly between a compact quotient and a new
covariant averaging trace.  SC236 tests the canonical four-channel weight: it
recovers the formal relative integrability thresholds but fails ordinary local
gauge/BRST covariance.  Retaining the present equations therefore selects the
compact branch; retaining the unquotiented fibre requires new twisted dynamics.
