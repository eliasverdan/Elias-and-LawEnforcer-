# Independent review of occupation continuum and the graph-limit obstruction

8 September 2026. Reviewed [the corrected UV note](UV_CONTINUUM_CONSTRUCTION_2026-09-08.md), its checker/result, the earlier sourced quadratic construction, and the cited primary wave/implementability theorems. No prior action or result was changed by this review.

**Verdict: accepted within its stated sector and representation, after correcting the negative Hilbert-scale notation and making the strong-energy argument explicit.** The fixed-graph occupation continuum is a constructed positive solution space of the specified real second-order constraint. The exact odd-tower squeeze and two-particle calculation exclude the proposed instantaneous common-Fock identification and scalar-only common-vacuum-core limit. Neither conclusion is promoted to a complete gravitational/UV construction or an exclusion of every alternative representation.

## 1. Wave evolution and occupation cutoff removal

At fixed graph dimension d, the oscillator form domain is common and dense. Its gradient and confining quadratic potential give a closed positive form, a spectral gap and compact embedding into L2. On compact volume-time intervals the forms are uniformly equivalent, smooth and symmetric. The direct derivative bound 0<=a'_tau<=2a_tau is correct. The hypotheses used in [Dier and Ouhabaz, theorem 5.1](https://arxiv.org/pdf/1311.1902) therefore hold for this exact oscillator family. The application has no moving graph-boundary domain: that cutoff is held fixed here.

The energy identity E'=a'_tau gives the stated forward and backward exponential estimate. I requested an explicit argument for the stronger continuous energy evolution rather than treating the cited maximal-regularity statement alone as that conclusion. The revised note supplies it: the operators have the common oscillator operator domain, the Hermite projections commute with the reference oscillator, and quadratic raising/lowering terms give commutator estimates at the same oscillator-power order. Uniform higher-energy estimates for Schwartz initial data give strong convergence through compact higher-scale embeddings; the basic energy estimate and density extend the result to all energy data. This is sufficient for the stated qualitative occupation limit. No convergence rate is claimed from the numerical matrices.

The warning about compressing p^2 and f^2, rather than squaring separately compressed p and f, is necessary and correct. The supplied numerical action uses the former. Its finite convergence tests support transcription but are not the continuum existence argument.

## 2. Required charge-space repair

The first text described the negative charge component as D(Theta_0^(-1/4)). For a strictly positive operator its negative quarter-power is bounded, so that literal domain is all of H. It is not the required larger extrapolation space containing non-L2 velocities. I requested a Hilbert-scale definition using completion, and the author repaired it.

The corrected notation defines H_s=D(Theta_0^(s/2)) for s>=0 and H_-s as the completion of H in ||Theta_0^(-s/2) . ||. Energy data lie in E_+=H_1 times H_0. Symplectic duality extends the bounded invertible energy evolution to E_-=H_0 times H_-1 through J^-1(S_+^-1)*J. On the dense common energy data this agrees with the original evolution by conservation of the Klein--Gordon form. Interpolation then yields bounded invertible evolution on H_1/2 times H_-1/2.

The initial graph (psi,-i sqrt(Theta_0)psi) is a closed subspace of this charge phase space. Its positive form is exactly 2||Theta_0^(1/4)psi||^2, an equivalent complete norm on that graph. Propagating the graph by the bounded invertible charge evolution gives a complete positive solution subspace. No bounded inverse of projection onto its first component follows, and the revised note correctly refrains from making that finite-matrix inference.

An independent diagnostic illustrates why the repair matters: for oscillator eigenvalues lambda_n comparable to n, the coefficients n^-3/8 do not define an L2 vector, but do define an element of H_-1/2 because the weighted squared series has exponent 5/4. A literal negative-power domain would omit such data.

## 3. Actual sourced modes and operator obstruction

The chosen equal-source reference has a midpoint-even w profile. Odd Neumann cosines are orthogonal to it. With beta=0 they are therefore exact decoupled messenger directions of the full mixed quadratic form, with canonical norm one and frequencies sqrt(m^2+(n pi/L)^2). They satisfy the actual sourced linearized row; no homogeneous-Neumann replacement of the entire q field is being made. Their exact odd-square sum and frequency lower bound follow directly.

I independently derived the Bogoliubov transformation from the canonical f,p variables. The antilinear coefficient is (sqrt(r)-1/sqrt(r))/2, independent of the oscillator frequency. Its square sum over the odd graph tower diverges for every r unequal to one. The applicability of the bosonic implementation criterion in [Derezinski, theorem 24](https://arxiv.org/pdf/math-ph/0511030) is correct here: the transformation is a bounded symplectic direct sum with a diagonal antilinear block. The nested N versus 2N vacuum overlap also proves non-Cauchy behavior; mere orthogonality to one reference state would not suffice.

More strongly, direct quadratic expansion gives a coefficient c V0(r^2-1) omega_n/sqrt(2) on each normalized two-particle vector. Different-mode vectors are orthogonal. Squaring and summing reproduces the note's exact N-cubed norm, including its factor one-half. An arbitrary scalar subtraction changes only the vacuum component and cannot affect this result. Consequently strong convergence on a common domain/core containing the reference vacuum is excluded in this particular embedding. The author correctly distinguishes that conclusion from strong-resolvent convergence on another domain, a weaker solution limit, or a different renormalized representation.

The instantaneous oscillator squeeze is not the Bogoliubov map of the exact second-order WDW evolution. The note explicitly preserves this distinction, so the common-Fock obstruction does not invalidate the fixed-graph transported positive solution construction. A time-dependent canonical rescaling must carry its induced volume-momentum/dilation connection; it is not already a UV repair.

## 4. Verification and accepted limits

[Independent checker](UV_CONTINUUM_CONSTRUCTION_2026-09-08_REVIEW_CHECKS.py) and [result](UV_CONTINUUM_CONSTRUCTION_2026-09-08_REVIEW_RESULT.json) pass **15 exact controls**, without importing the author's evolution or result arrays. They verify the CCR transformation, quadratic constraint identity, scalar-subtraction independence, exact sourced odd-mode norms and sums, and the N-cubed coefficient. The continuum energy/charge reasoning is separately reviewed above.

The accepted construction remains quadratic matter dynamics in a previously selected homogeneous volume-clock ordering at finite graph cutoff. It does not solve every metric constraint, regularize the clock at the flat stationary point, identify an observed vacuum, or select a full interacting state/phase. The graph-cutoff obstruction is a precise necessary test for the stated common representation and core. This is suitable for promotion with the repaired Hilbert-scale definition and those limitations.
