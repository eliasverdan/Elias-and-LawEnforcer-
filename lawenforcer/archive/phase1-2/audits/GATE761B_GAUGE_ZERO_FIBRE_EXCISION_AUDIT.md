# Gate 761B exact zero fibre and the stratified residual scalar

**Date:** 2026-09-03  
**Scope:** regulator-contract obligation 2, the stratified residual
BV/Haar/collective-coordinate pushforward through `theta in pi Z`, examined
for the quantity the assembly protocol actually integrates: the intensive
Wilson potential density under the continuum-first prescription  
**Canonical effect:** none; frozen files loaded by hash  
**Decision code:**
`761B-ZERO-FIBRE-EXCISION-LEMMA__EXACT-Q0-FIBRE-DROPS-OUT-OF-THE-POTENTIAL-DENSITY__RESIDUAL-SCALAR-IS-A-THETA-INDEPENDENT-VOLUME-SUPPRESSED-CONSTANT__OBLIGATION-2-DISCHARGED-FOR-THE-DENSITY`

## 1. Lemma

Let `V(theta) - V(0) = (1/8 pi^2) int_0^inf q^3 R_G(q, theta) dq` be the
continuum-first gauge potential density, with `R_G` the endpoint-determinant
response of the free-flat quartet.  By the enhancement-angle joint-limit
theorem the near-kernel eigenvalues obey
`(2/3) q^2 <= lambda <= 1.62 ((2/3) q^2 + (1/6) sin^2 theta)` and every other
eigenvalue is bounded away from zero, so for every `theta`

\[
 \Bigl|\int_0^\delta q^3 R_G(q,\theta)\,dq\Bigr|
 \le C\int_0^\delta q^3\log\!\Bigl(1+\frac{M}{q^2}\Bigr)dq
 = O\bigl(\delta^4\log(1/\delta)\bigr)
\]

uniformly in `theta`.  Hence the exact fibre `q = 0`, which is where and only
where the ghost/stabilizer and harmonic-`A5` ranks jump from `(9, 1)` to
`(12, 4)`, contributes nothing to the density.  Whatever finite-volume Haar
or collective-coordinate normalization the rank-changing zero modes receive
is a `theta`-independent constant, and in the intensive limit it enters as
`(1/Vol) log(const) -> 0`.  The physics of the near-zero modes, the massless
threshold at the enhancement points, is fully retained because nothing is
primed at `q > 0`.

## 2. Numerical content

[GATE761B_GAUGE_ZERO_FIBRE_EXCISION_CERTIFICATE.py](GATE761B_GAUGE_ZERO_FIBRE_EXCISION_CERTIFICATE.py)
integrates the frozen continuum-first response from a lower cutoff `delta`
and compares with the full value at `theta in {0.71, 1.37, pi - 0.01, 0.01}`:

| `delta` | excised contribution (all four angles) |
|---|---|
| `1e-1` to `1e-2` | scaling exponent rising from `2.0` to `2.8` (the near-kernel scale `sqrt(1/6) ~ 0.4` is not yet passed) |
| `3e-3` to `3e-4` | exponent `3.3` to `3.8`, the `delta^4 log(1/delta)` law |
| `1e-3` | `1.9e-13` (generic angles), `5.6e-14` (enhanced-adjacent) |

The excised piece is therefore far below every other uncertainty of the
density at any cutoff the quadrature could resolve, and its decay law is the
one the lemma predicts.  The exact-fibre ranks `(9,1)` and `(12,4)` are
recorded from the frozen `q = 0` ledger.

## 3. Consequence for the contract and the protocol

Obligation 2 of the regulator contract is discharged **for the potential
density**: no stratified residual scalar enters `V(theta) - V(0)`, so the
assembly protocol's integrand needs no angle-dependent zero-mode rule and no
Haar normalization.  The scalar remains relevant only to a finite-volume
partition-function normalization, which the protocol does not use.  The
warning of the `q = 0` residual audit against priming zero modes angle by
angle stands, and is respected: the continuum-first prescription primes
nothing.

## 4. Artifact identifiers

| artifact | SHA-256 |
|---|---|
| [certificate](GATE761B_GAUGE_ZERO_FIBRE_EXCISION_CERTIFICATE.py) | `0D4245E32986840BE305BFDF4D4441C84C1E1DE1078F10D44F375CFD0C23716F` |
| [result](GATE761B_GAUGE_ZERO_FIBRE_EXCISION_RESULT.json) | `210C18F3C4D11E8B33E171F8CC0999853AF4916A40A9B1D17A911B72D2A22B20` |
| [enhancement-angle certificate](GATE761B_GAUGE_ENHANCEMENT_ANGLE_JOINT_LIMIT_CERTIFICATE.py) | `79B19C5996B8F230E54C6F54DD862AD41A710A9EA7802DE0F6BB0E5116296FEC` |

Runtime: Python 3.12.13, numpy 2.3.5.
