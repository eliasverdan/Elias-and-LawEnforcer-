# SC229 — Knapp–Stein affiliation test and absolute-trace obstruction

Date: 2026-07-14  
Status: decisive negative for the generic absolute five-term extension; relative route survives  
Verification: `scripts/229_knapp_stein_affiliation_test.py`

## Question

SC228 found the four physical spinor channels and the only finite transitions
that preserve their unequal Plancherel densities: a channel permutation must be
accompanied by the corresponding Weyl permutation of the continuous parameter.
SC229 asks whether the channel-changing pieces of the five-term Dirac operator
are in fact those normalized Knapp–Stein intertwiners.

## The exact test

For a Weyl element `w`, a normalized Knapp–Stein operator has the form

\[
J_w(\chi_a,\lambda):
\pi_{\chi_a,\lambda}\longrightarrow
\pi_{\chi_{w(a)},w\lambda}.
\]

On the unitary axis it is unitary (away from the standard null-set of singular
parameters), satisfies the Weyl cocycle, and is supported in Fourier space on
the graph `lambda' = w lambda`.  This is exactly why it preserves

\[
\rho_{w(a)}(w\lambda)=\rho_a(\lambda).
\]

The three double transpositions of SC228 therefore give a valid finite
Knapp–Stein/Weyl subalgebra.  They do **not** identify a generic local geometric
endomorphism with an intertwiner.

Let `V(y)` be a zero-order endomorphism of the homogeneous spinor bundle.  If
`L_g` is the homogeneous `G` action, then

\[
[M_V,L_g]
=M_{V-g\cdot(V\circ g^{-1})}L_g.
\]

Thus `M_V` is a `G`-intertwiner only when `V` is equivariant.  After the
vector-bundle Fourier transform its general form is

\[
(\mathcal F M_V\mathcal F^{-1}\widehat\psi)_a(\lambda)
=\sum_b\int K^V_{ab}(\lambda,\lambda')
\widehat\psi_b(\lambda')\rho_b(\lambda')\,d\lambda'.
\]

For a generic coefficient this is a genuine two-parameter kernel, not a sum of
delta kernels on the four Weyl graphs.  There are only two special cases:

1. a fibre-scalar/equivariant coefficient is channel diagonal;
2. an exactly Weyl-covariant coefficient can be a normalized `J_w` transition.

If one instead models a channel endomorphism as acting at fixed `lambda`, SC228
already excludes it: the polar partial isometry would identify channel
projections carrying unequal weights `rho_a(lambda)` and `rho_b(lambda)`.
Hence both realizations of a generic channel-changing term fail — continuous
kernel or fixed-parameter matrix — unless the coefficient is in the exceptional
Weyl-intertwining subspace.

## Application to the five terms

| five-term piece | SC229 result |
|---|---|
| (a) base and gauge Dirac | the base differential part is harmless for the fibre transform; a channel-changing gauge endomorphism is not `J_w` for a generic background |
| (b) fibre Dirac | homogeneous and decomposable; remains in the vacuum algebra |
| (c) Shiab/tangent Clifford term | generic curvature contraction is a local non-equivariant endomorphism, hence a two-parameter kernel (or a forbidden fixed-`lambda` transition in the frozen-frame model) |
| (d) `T`/Yukawa term | same dichotomy; it does not enlarge the finite `K4` graph, but it is generically outside its trace-compatible representation |
| (e) mean curvature | fibre identity, channel diagonal; it vanishes on the committed determinant-fixed coset |

Therefore the actual generic off-vacuum five-term family is **not affiliated**
with the SC228 algebra `N_grp`.  The Knapp–Stein hypothesis is false except on a
special Weyl-covariant subsector.

## Why the obvious larger absolute algebra fails

Suppose the nonperturbative coefficient algebra contains all bounded local
matrix multipliers needed to separate points of the fibre, together with the
homogeneous translations/convolutions.  On the homogeneous spinor Hilbert
space their common commutant is scalar: commuting with every matrix multiplier
forces a scalar multiplication operator, and transitivity makes that scalar
constant.  By the bicommutant theorem the generated von Neumann algebra is

\[
\mathcal B\bigl(L^2(F_0,S_9)\bigr).
\]

Every faithful normal semifinite trace on this type-I-infinite factor is a
multiple of the ordinary operator trace.  But the homogeneous vacuum heat
operator and every nonzero bounded vacuum spectral window have infinite
ordinary trace on the noncompact fibre.  Consequently this enlargement cannot
both extend the SC226 Plancherel trace and retain trace-compact vacuum resolvent.

This is not merely the earlier statement that the ordinary trace diverges.  It
shows that **closing the generic local coefficient algebra converts the
semifinite Plancherel problem into the ordinary type-I-infinite problem**, so an
absolute common-trace affiliation proof cannot exist under the stated
nonperturbative completeness assumption.

## Surviving route

The object that can still be finite is a *difference*, even when neither heat
operator has a finite ordinary trace:

\[
\Theta_{\rm rel}(t;A,A_0)
=\operatorname{Tr}\bigl(e^{-tA}-e^{-tA_0}\bigr),
\qquad
\mathcal S_{\rm rel}[f]
=\operatorname{Tr}\bigl(f(A)-f(A_0)\bigr).
\]

The next calculation must therefore construct the actual transformed kernels
of (a), (c), and (d), impose a precise fibre support/decay or covariance class,
and prove a relative resolvent estimate strong enough to imply trace-class heat
and spectral-action differences.  Uniform APS/DtN promotion comes only after
that estimate.  If the coefficients are homogeneous rather than decaying, an
additional covariant averaging datum (or a compact quotient) is required; the
absolute SC226 trace cannot simply be extended by fiat.

## Finite-model verification

Script 229 verifies:

- exact preservation of `rho_a` by simultaneous Weyl/channel moves;
- failure of every nontrivial fixed-`lambda` channel move;
- the Weyl-intertwining relation `J T J^{-1}=T^{-1}`;
- dense two-frequency Fourier support of a generic local multiplier;
- generation of the full matrix algebra by local projections and translations;
- linear volume growth of the ordinary heat trace and convergence only after
  division by volume.

The calculation closes the SC228 affiliation fork.  It does not yet prove the
relative trace ideal; that is now the sharply isolated next obstacle.
