# Gate 761B projective Schur `u`-descent obstruction audit

Status: **ordinary matrix-valued `u=sin^2(theta/2)` descent fails for the
selected fixed Schur charts; no ordinary-matrix `q,u` interval pilot was
run.**  This is a noncanonical, no-fit negative result.  It changes no
coefficient, proof ceiling, Card entry, or canonical claim.  It does not
disprove determinant, invariant, bundle-valued, or projective descent.

## Question

The reviewed bounded 48 by 48 BFV/Forman characteristic isolates a numerical
two-mode near-kernel in the last neutral momentum strips.  The proposed next
step was to use a deterministic `46+2` Schur complement, with `44+4` as a
fallback, and replace the Wilson angle by

`u = sin^2(theta/2)`.

That replacement is legitimate only if the fixed Schur residual is an
ordinary single-valued analytic matrix of `u`.  In particular, the two angles
`theta` and `-theta` have the same `u`, as do `theta` and `theta+2*pi`.
Their residual matrices must therefore agree in a fixed ordinary
trivialization, not merely have the same determinant or be related by a
transition function.

## Exact Wilson transition

The long-edge Wilson rotation obeys

```text
U(-theta)       = C U(theta) C,
U(theta+2*pi)   = -U(theta).
```

In the frozen 48 by 48 ordering these identities become fixed signed
row/column transformations of the full projective characteristic.  At the
tested points the reconstructed transformations agree with the direct matrix
to relative error at most `3.96e-16`.

If a deterministic pivot set is unchanged, its Schur complement inherits
the corresponding signs restricted to the residual rows and columns.  This
is covariance of a possibly twisted boundary bundle.  It is weaker than
ordinary matrix invariance.

## Decisive strip-6 obstruction

The preregistered strip-6 parent is

```text
q     in [5.256420898437501, 5.2603125]
theta in [0.37122335066832524, 0.37275733145621087].
```

The test fixes the complete-pivot order at its midpoint.  At both `+theta`
and `-theta`:

- the same deterministic pivot row and column sets are selected;
- the `46+2` pivot Rump residual is only `6.38e-9` or smaller; and
- the `44+4` pivot residual is only `5.84e-9` or smaller.

The same fixed pivot sets also remain certified and are freshly reselected at
`theta+2*pi`.  Thus this is not a comparison across a pole or a chart change.

For the `46+2` chart the residual rows are `[8,47]` and columns are `[8,35]`.
Reflection acts as

```text
S46(-theta) = diag(1,-1) S46(theta) diag(1,-1).
```

The off-diagonal part is not zero: outward interval arithmetic gives a
strict lower bound

`||S46(-theta)-S46(theta)||_entry >= 5.0299202569e-6`.

The `2*pi` shift gives the same nontrivial sign transition and a lower bound
`5.0299202546e-6`.

For the `44+4` fallback, reflection restricts to

`diag(1,-1,-1,-1)`

on both residual sides.  Its direct reflection difference has the still
larger certified lower bound

`1.0827870781e-4`.

In all cases `u(+theta)=u(-theta)` exactly.  Therefore both proposed residual
matrices take two distinct values at the same `u`.  They are signed-covariant
matrix-bundle sections, not ordinary single-valued functions of `u`.

For every tested reflection and `2*pi` transition, the product of the
residual row- and column-sign determinants is `+1`.  Consequently this
obstruction does **not** obstruct the determinant: the signed matrices have
the same determinant at equal `u`.  Nor does it obstruct a bundle-valued or
projective description in which the displayed signs are transition data.

## Endpoint regularity

The same fixed strip-6 pivots also fail the certified regularity test at
`theta=0`, or `u=0`: the Rump result is infinite for both ranks, and a fresh
deterministic complete-pivot selection changes its pivot set.

A point diagnostic is consistent with

`det(H_pivot) proportional to sin^2(theta/2)=u`.

After subtracting `log u`, the last four tested log determinants span only
`4.40e-8` for rank 46 and `4.79e-8` for rank 44.  This scaling observation is
diagnostic rather than a separate theorem, but it is consistent with a Schur
pole rather than a regular endpoint chart.

## Other strips

The selected `46+2` residual happens to be reflection-invariant at the point
probes in strips 7--9, and its fixed pivots remain certified at `u=0` there.
The `44+4` residual retains nontrivial reflection signs.  These facts do not
rescue the proposed common route: the preregistered four-strip gate already
fails on strip 6, for both the primary and fallback charts.

No claim of a physical zero follows.  The obstruction concerns the proposed
proof coordinate, not the underlying determinant.

## Decision

The required gate for an ordinary residual matrix failed, so the promised
ordinary-matrix outward interval pilot in centered `q` and `u` was **not
run**.  In particular:

- no parent was claimed certified in `q,u`;
- no partial `q,u` leaves were generated;
- no atlas coverage changed; and
- Gate 761B remains closed.

The best honest successor is the scalar invariant route.  Because the full
finite-dimensional determinant is a trigonometric polynomial and its exact
reflection and `2*pi` transition multipliers are `+1`, it is even and
`2*pi`-periodic and therefore can be rewritten as a polynomial in
`cos(theta)=1-2u`.  One should certify that scalar directly from the bounded
48 by 48 characteristic, using overlapping regular Schur charts only as
computational factorizations; the singular strip-6 pivot at `u=0` must not be
treated as a singularity of the full determinant.  A bundle/projective
two-mode treatment remains a valid alternative.

## Reproduction and hashes

Run:

```powershell
$py = '<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe'
& $py 'audits\GATE761B_NEUTRAL_PROJECTIVE_SCHUR_U_DESCENT_OBSTRUCTION_CERTIFICATE.py'
```

- obstruction certificate:
  `A1707C9F4A07580F0D111370C9302D6E3D4AE1D0308EF917771AE06D6782BE30`
- obstruction result:
  `CC1E2025E8A6F47B4B9F2765B808792D3B932D7B57540B9BFBB7B8858927BBD8`
- reviewed projective certificate:
  `D6ABBC8E93935502C299A7CB06CB74E5E8D4DF5A7098E6A6E2CA9168B7F0AF38`
- reviewed projective result:
  `BC84192576AB8DA4341C24766424884F6F4A2BE2CF417B9B79F8512C09E28DDF`
