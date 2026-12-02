# Positive-symmetrizer test for the off-vacuum (7,7) family

## 1. Linearized equation

Write the compactified spatial family as

```text
A_s = A_0 + s Q_1 + O(s^2),       A_0=A_0^*>0.
```

The cleanest possible reduction to the vacuum theorem would be a uniformly
positive metric

```text
G_s = I+sH+O(s^2),       H=H^*,
A_s^* G_s = G_s A_s.
```

Expanding to first order gives the Sylvester equation

```text
[A_0,H] = Q_1-Q_1^*.
```

If `Pi_lambda` is the vacuum projection onto an eigenspace of `A_0`, compressing
this equation on both sides yields the necessary cluster condition

```text
Pi_lambda (Q_1-Q_1^*) Pi_lambda = 0.
```

Thus relative form boundedness, positive real part, and a common Agmon ray are
not enough.  The anti-Hermitian part must vanish inside every degenerate vacuum
cluster.

## 2. Exact collision obstruction

The collision model already admitted in script 208 is

```text
A_0 = m^2 I,
Q_1 = i b sigma_x.
```

Here `[A_0,H]=0` for every `H`, while

```text
Q_1-Q_1^* = 2 i b sigma_x != 0.
```

No differentiable symmetrizer through `G_0=I` exists.  More strongly,

```text
spec(A_0+sQ_1) = {m^2+i s b, m^2-i s b},
```

so no positive exact symmetrizer exists for `s != 0`: similarity to a
self-adjoint operator would force real spectrum.  This closes Route A
negatively for every actual block of this form.

## 3. Near-degenerate obstruction

For distinct vacuum eigenvalues `lambda_m != lambda_n`, the formal solution is

```text
H_mn = (Q_1-Q_1^*)_mn/(lambda_m-lambda_n).
```

Consequently a uniform bounded symmetrizer requires much more than the cluster
condition: the gap-divided Sylvester transform must define a bounded,
domain-preserving operator over the full tower.

The full spatial Weyl dimension is thirteen.  At mean-growth level,

```text
lambda_n ~ n^(2/13),
lambda_(n+1)-lambda_n ~ n^(-11/13).
```

An order-one numerator naturally scales as
`lambda_n^(1/2) ~ n^(1/13)`.  Dividing by the mean gap therefore gives

```text
|H_mn| ~ n^(12/13).
```

This is not a proof that the actual geometric matrix elements grow that way;
selection rules could cancel them.  It is a proof that the existing order-one
relative bound cannot imply a bounded symmetrizer.  A new channel identity or
global cohomological estimate is required.

## 4. Exact remaining fork

The quasi-self-adjoint route is viable only if both statements are proved:

1. `Pi_lambda(Q_1-Q_1^*)Pi_lambda=0` for every actual vacuum spectral cluster;
2. the off-cluster solution of `[A_0,H]=Q_1-Q_1^*` is a uniformly bounded
   graph-domain operator over the full Kaluza--Klein/fibre tower.

The script-208 allowed collision violates item 1.  If the physical spectrum is
shown to contain such a block, the single-boundary/quasi-self-adjoint route is
closed and the programme must construct the transported Wick polarization of
`SEVEN_SEVEN_OFFVACUUM_FEYNMAN_OBSTRUCTION_v94.md`.  If the block was only a
stress test and actual selection rules exclude it, those exclusions must now
be proved at the operator level, including the inverse-gap bound in item 2.

The alternative transported polarization has now been constructed abstractly
in `SEVEN_SEVEN_TRANSPORTED_WICK_CONSTRUCTION_v94.md` and script 216.  It does
not require the symmetrizer conditions above, but its fixed-cut APS hypotheses
must still be verified for the actual full bundle.

## 5. Verification

`scripts/215_offvacuum_symmetrizer_obstruction.py` verifies the Sylvester
identity, exact cluster failure, complex-pair no-go, inverse-gap blow-up, and
the thirteen-dimensional `n^(12/13)` generic scaling.
