# Plancherel continuum and the compact-resolvent obstruction

**Date:** 2026-07-14  
**Verification:** `scripts/224_plancherel_compact_resolvent_obstruction.py`,
40/40 PASS

## 1. The obstruction

The compactification stated in v94 replaces only the one-dimensional
trace/conformal fibre by `S1/Z2`.  It explicitly leaves the nine-dimensional
traceless factor.  After the GHP rotation, the absolute calculation uses

\[
F_0=\mathrm{SL}(4,\mathbb R)/\mathrm{SO}(4),
\]

which is noncompact.  The Plancherel appendix diagonalises its Dirac square as

\[
D_F^2\big|_{\pi_\lambda}=|\lambda|^2+5,
\qquad \lambda\in\mathfrak a^*\simeq\mathbb R^3,
\]

and defines the regularised fibre object by integration over all `lambda`.
This is a continuous spectral decomposition, not a discrete eigenvalue list.

Let `E` be any positive-Plancherel-measure annulus in `lambda`-space.  On
`L2(E,dmu_Pl)`, the resolvent `(D_F^2+1)^-1` is multiplication by

\[
r(\lambda)=\frac1{|\lambda|^2+6},
\]

which is bounded below by a positive constant.  Since the Plancherel measure
is non-atomic, `E` contains infinitely many disjoint positive-measure subsets.
Their normalised indicator functions are orthonormal, while their resolvent
images remain uniformly separated.  Therefore the resolvent is not compact.
Equivalently, every nontrivial bounded spectral interval in the continuous
band has an infinite-dimensional spectral projection.

Tensoring with a compact base eigenmode, a conformal-circle mode, or a finite
spin space only shifts the band or gives finite multiplicity.  It cannot make
the resolvent compact.  The manuscript's coupled-Dirac no-go also states that
the five geometric channels have fibre-coordinate-independent coefficients
and generate no confining potential.  Hence the full spatial operator in the
geometry currently specified cannot have ordinary compact resolvent.

## 2. What the `t^-9/2` factor actually is

The appendix's finite quantity

\[
\frac1{(2\pi)^3|W|}\int_{\mathfrak a^*}
e^{-t(|\lambda|^2+5)}|c(i\lambda)|^{-2}\,d^3\lambda
\]

is the invariant Plancherel heat density.  At high energy the density has
degree six in a rank-three variable, so its radial model is

\[
\int_0^\infty r^8e^{-t(r^2+5)}dr
=\frac{\Gamma(9/2)}2e^{-5t}t^{-9/2}.
\]

This correctly supplies nine spectral dimensions.  It is not the ordinary
Hilbert trace on `L2(F0)`: the latter also integrates the constant heat-kernel
diagonal over the infinite homogeneous-space volume and diverges.  Thus the
paper's `M^13`, `Re z>7`, and residue calculations are density statements in
the Plancherel normalisation.  Their exponents survive this correction, but
their interpretation as an ordinary compact spatial trace does not.

## 3. Consequences for sc213 and sc216--223

The frozen ultrastatic theorem in sc213 and the transported-Wick theorem in
sc216 are valid conditional compact-resolvent theorems.  They apply after a
genuine compact quotient/truncation or any other construction that supplies
their stated hypotheses.  They do not apply, as ordinary Hilbert-space trace
theorems, to the unquotiented Plancherel fibre actually used by the absolute
v94 coefficient calculation.

Likewise, the ordinary finite-rank crossing packet and ordinary Fredholm
spectral-section statements in sc217--223 remain correct on that
compact-resolvent branch.  On the Plancherel branch, a bounded low-energy band
can have infinite ordinary rank.  One cannot perform a finite crossing census
before changing the operator category.

## 4. The surviving fork

There are three logical possibilities.

1. **Compact quotient.** Choose a cocompact lattice and replace `F0` by a
   compact quotient.  Ordinary compact resolvent, finite-rank crossings and
   the previous APS construction then apply.  This is new global topology and
   changes the exact Plancherel formula into a discrete spectral problem; it
   is not present in v94.
2. **Semifinite Plancherel branch.** Construct the invariant von Neumann
   algebra and its faithful normal semifinite Plancherel trace `tau`.  Bounded
   spectral projections then have finite `tau`-trace even though they have
   infinite Hilbert rank, and the resolvent is a candidate for `tau`-compactness.
   The correct objects become Breuer--Fredholm operators, semifinite spectral
   flow, `tau`-spectral sections and `tau`-trace-class relative resolvents.
   This is the branch compatible with the coefficients already computed.
3. **Confinement.** Add a proper fibre-coordinate-dependent potential.  This
   changes the model and conflicts with the current coupled-Dirac no-go, so it
   is not a surviving route within the stated geometry.

The mathematical technologies needed by branch 2 exist in general form:
semifinite spectral flow and local index formulae are developed by Carey,
Phillips, Rennie and Sukochev, while Benameur et al. treat Breuer--Fredholm
spectral flow including noncompact covering examples.  Noncompact symmetric
spaces naturally carry continuous-spectrum resolvent theory, as in Mazzeo and
Vasy.  What remains is to construct the particular algebra, trace, boundary
module and family calculus for the v94 fibre; those references do not do that
model-specific work.

Primary references:

- R. Mazzeo and A. Vasy, [Analytic continuation of the resolvent of the
  Laplacian on symmetric spaces of noncompact type](https://arxiv.org/abs/math/0308043).
- A. L. Carey, J. Phillips, A. Rennie and F. A. Sukochev, [The Local Index
  Formula in Semifinite von Neumann Algebras I: Spectral Flow](https://arxiv.org/abs/math/0411019).
- M.-T. Benameur et al., [An Analytic Approach to Spectral Flow in von Neumann
  Algebras](https://arxiv.org/abs/math/0512454).

## 5. Next calculation: sc225 — completed

The next useful step is not an ordinary low-energy eigenvalue census.  It is a
semifinite promotion theorem with explicit hypotheses:

- define the von Neumann algebra acting on the post-GHP spatial module and the
  normalisation of `tau` that reproduces `eq:Zreg-def`;
- prove affiliation and `tau`-compact resolvent for the vacuum fibre square;
- identify the correct boundary algebra and formulate a Breuer--Fredholm APS
  family;
- replace finite rank by finite `tau`-trace in the crossing packet;
- establish the `tau`-trace beta identity and transported-Wick variation in
  the initial half-plane;
- state precisely which relative heat/DtN estimates are still required for
  the off-vacuum family.

Script 225 completes the scalar-spherical vacuum construction and formulates
the Breuer--Fredholm APS promotion criterion.  It also exposes the next precise
obstacle: `eq:Zreg-def` comes from the scalar `K`-spherical transform, whereas
the physical spectral action needs the full spinor homogeneous-bundle
Plancherel measure and its matrix multiplicity trace.  See
`SEVEN_SEVEN_SEMIFINITE_PLANCHEREL_PROMOTION_v94.md`.
