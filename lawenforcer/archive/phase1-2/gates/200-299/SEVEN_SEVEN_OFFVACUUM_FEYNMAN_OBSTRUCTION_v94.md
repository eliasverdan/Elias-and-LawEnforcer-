# Off-vacuum Feynman-cut obstruction and the corrected continuation problem

## 1. Question decided

Scripts 202, 204, and 207 prove useful but off-shell facts for the compactified
off-vacuum family

```text
A_s = A_0 + s Q_1 + s^2 Q_0,
```

where `Q_1` has order at most one and `Q_0` has order zero: the graph domain is
stable, the negative real ray is a common Agmon ray, and the sectorial heat
difference is trace class.  The remaining question was whether those facts
imply a single Lorentzian real-axis boundary calculus for

```text
P_s = partial_t^2 + A_s,
    (P_s-i0)^(-alpha).
```

They do not.  Script 214 gives an exact normal two-dimensional counterexample.
Thus the obstruction is not an artefact of pseudospectral growth, an infinite
tower, an APS boundary, or an uncontrolled domain.

## 2. Minimal counterexample

Let

```text
A_b = m^2 I + i b sigma_x,       m^2>0, b>0.
```

This matrix is normal and

```text
spec(A_b) = {lambda_+,lambda_-},
lambda_+ = m^2+i b,  lambda_- = m^2-i b.
```

It has all of the properties used in the previous sectorial argument:

- positive real part;
- sector half-angle `arctan(b/m^2)`, arbitrarily small with `b`;
- a common negative Agmon ray;
- the sharp off-shell estimate
  `||(A_b+r)^(-1)|| <= 1/(m^2+r)` for `r>=0`;
- a bounded, arbitrarily small perturbation of the positive vacuum matrix.

The pair is exactly the collision block used in script 208.

## 3. Exact scalar frequency integral

For `Re(alpha)>1/2` and the principal spatial complex power, set

```text
C_alpha = Gamma(alpha-1/2)/(2 sqrt(pi) Gamma(alpha)),
E_alpha(lambda) = integral_R (xi^2+lambda)^(-alpha) dxi/(2 pi)
                = C_alpha lambda^(1/2-alpha).
```

Contour rotation of the real-frequency integral gives two different answers:

```text
L_alpha(lambda)
 = integral_R (lambda-omega^2)^(-alpha) domega/(2 pi)
 = +i E_alpha(lambda),   Im lambda < 0,
 = -i E_alpha(lambda),   Im lambda > 0.
```

The sign is already unavoidable at `alpha=1`: closing the contour encounters
opposite members of the pole pair according to the sign of `Im(lambda)`.
Analytic continuation in `alpha` gives the displayed formula throughout the
initial convergence half-plane.

Therefore

```text
L_alpha(lambda_-)+L_alpha(lambda_+)
 = i E_alpha(lambda_-)-i E_alpha(lambda_+),
```

not `i(E_alpha(lambda_-)+E_alpha(lambda_+))`.  The heat trace remains

```text
exp(-t lambda_-)+exp(-t lambda_+)
 = 2 exp(-t m^2) cos(tb),
```

so its first variation vanishes.  That heat-level cancellation does not imply
the claimed value-level Feynman identity.

## 4. Noncommuting limits

For fixed `b>0`, taking `epsilon -> 0+` in the single prescription
`lambda-i epsilon` leaves `lambda_+` above and `lambda_-` below the real axis.
The two modes therefore retain opposite phases.  Sending `b -> 0` afterwards
makes their real-frequency sum tend to zero.  In the reverse order, fixed
`epsilon>0` places both modes below the real axis; after `b -> 0`, the
`epsilon -> 0+` limit is the ordinary two-mode vacuum value
`2 i E_alpha(m^2)`.  Hence

```text
lim_(b->0) lim_(epsilon->0+) != lim_(epsilon->0+) lim_(b->0).
```

The single real-axis boundary object is not a continuous off-vacuum
continuation through a conjugate-pair splitting.

## 5. What the previous estimates still prove

Nothing in this correction invalidates the following results:

- `Q_1` is infinitesimally form-bounded relative to `A_0`;
- the graph domain and APS principal boundary symbol are stable;
- a common off-shell Agmon ray exists;
- the sectorial heat difference is trace class;
- the first heat-trace variation vanishes in the audited conformal channel;
- the off-shell spatial resolvent difference has pseudodifferential order
  `-3`, hence target membership `S_p` for `p>13/3`.

What fails is the inference from these off-shell statements to a unique
mass-shell boundary value with universal Wick factor `+i`.

## 6. Three mathematically honest continuation routes

### Route A: uniform quasi-self-adjointness

Prove

```text
A_s = S_s B_s S_s^(-1),
```

where `B_s` is positive self-adjoint and
`sup_s ||S_s|| ||S_s^(-1)|| < infinity`, with the similarity preserving the APS
graph domain.  Then the vacuum limiting-absorption theorem transports through
`S_s`, complex-power traces are similarity invariant, and the universal `+i`
factor survives.  For the present programme this is the cleanest route, but
the script-208 conjugate-pair block shows that it requires a new structural
identity excluding complex splittings.

### Route B: one-sided dissipativity

Require the whole spatial spectrum/numerical range to lie in the lower half
plane.  Then every mode uses the same `+i` rotation.  With the programme's
complex-conjugation symmetry, however, a one-sided conjugation-invariant
spectrum must be real.  Thus this route essentially reduces to Route A unless
the real structure is deliberately broken.

### Route C: transported Wick polarization

Transport the vacuum Feynman frequency contour with the Kato/Riesz spectral
clusters as `s` varies and define

```text
zeta_F^tr(alpha;s)
 = i C_alpha Tr A_s^(1/2-alpha).
```

This is analytic wherever the sectorial complex power and transported cluster
data are analytic, and it preserves the desired vacuum continuation.  But it
is not the boundary value of one scalar real-axis prescription
`(P_s-i0)^(-alpha)` when upper-half-plane modes occur.  It must therefore be
called a **transported Wick** spectral density, and its path independence and
uniform infinite-tower contour separation still require proof.

## 7. Corrected programme status

- **Closed:** the existing off-shell sectorial/Agmon/heat and graph-domain
  estimates.
- **Disproved under those hypotheses alone:** a universal off-vacuum identity
  `zeta_F=i zeta_E` for the single real-axis `-i0` boundary prescription.
- **Symmetrizer test (script 215):** linearization gives
  `[A_0,H]=Q_1-Q_1^*`.  The collision block allowed by the present assumptions
  fails the degenerate-cluster condition exactly, and generic inverse-gap
  growth is unbounded at 13D Weyl scaling.
- **Alternative structural question:** determine from the actual geometric channel
  selection rules whether all anti-Hermitian degenerate-cluster compressions
  vanish and whether the global Sylvester transform is bounded.  This would
  recover quasi-self-adjointness but is no longer required to define Route C.
- **Route C constructed abstractly (script 216):** on a fixed-cut sectorial
  component the endpoint functional `i C(z) Tr A_tau^(1/2-z)` is continuous,
  holomorphic, braid-invariant, and path independent.  Remaining work is its
  full-bundle APS promotion and the physical decision to adopt it.

## 8. Verification

`scripts/214_offvacuum_feynman_cut_obstruction.py` checks the normal
counterexample, both scalar integrals, the opposite phases, the noncommuting
limits, the surviving Agmon bound, and the sufficient similarity route.
`scripts/215_offvacuum_symmetrizer_obstruction.py` checks the linearized
symmetrizer equation, collision obstruction, inverse-gap blow-up, and 13D
scaling.
`scripts/216_transported_wick_functional_calculus.py` constructs and verifies
the surviving fixed-cut endpoint calculus.
