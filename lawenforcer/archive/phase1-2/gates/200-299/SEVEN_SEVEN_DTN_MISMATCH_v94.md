# Lower-order Dirichlet-to-Neumann mismatch after conjugate pairing

## 1. Question left by sc.219

Calculation 219 showed that exactly matched charge-conjugate product collars
cancel their complete normal-tower correction.  The next question is what
happens when curvature, connection or other lower-order collar terms differ
between the two members of the pair.

There are two analytically different cases:

1. the mismatch is confined to the finite crossing packet;
2. the mismatch persists over the full twelve-dimensional boundary spectrum.

Only the first case automatically gives an ordinary Fredholm determinant.

## 2. First variation of the Dirichlet-to-Neumann operator

For the scalar collar with a constant lower-order potential `v`,

```text
Q_v(rho) = kappa_v coth(kappa_v ell),
kappa_v = sqrt(m^2+rho+v),
K_v(rho) = Q_v(rho)+a.
```

Let `P_rho` be the Dirichlet Poisson operator.  Green's identity gives the
general first-variation formula

```text
dot Q_rho[W] = P_rho^* W P_rho.
```

For a constant scalar variation,

```text
dQ_v/dv
 = [coth(kappa_v ell)-kappa_v ell csch^2(kappa_v ell)]/(2 kappa_v).
```

Script 220 verifies this both by integrating the squared Poisson kernel and by
a centered finite difference.

## 3. Residual scalar conjugate determinant

For conjugate partners with a symmetric potential mismatch

```text
v_+ = v_0+delta/2,
v_- = v_0-delta/2,
```

the residual endpoint factor is

```text
D_pair(rho) = K_(v_+)(rho)/K_(v_-)(rho).
```

Its first variation is

```text
log D_pair
 = delta [K_v^(-1) dQ_v/dv]_(v=v_0) + O(delta^3).
```

The quadratic term vanishes because the comparison is symmetric.  Although
the two finite parts need not cancel, their boundary heat constants remain
`+1/2` and `-1/2`.  Therefore the normalization scales cancel:

```text
log[K_+/mu] + log[mu/K_-] = log[K_+/K_-].
```

The paired residual is dimensionless even when it is nontrivial.

## 4. Finite crossing packet

Transport the minus DtN operator to the plus boundary Hilbert space.  Let `E`
project onto the finite crossing packet and `F=1-E`.  If the DtN operator
couples the packet to its complement, the correct finite operator is the Schur
complement

```text
Khat_+/- = E K_+/- E
           - E K_+/- F (F K_+/- F)^(-1) F K_+/- E.
```

Naively compressing to `E K E` would discard the virtual propagation through
the complement.

The residual factor is

```text
D_E = det(Khat_+ Khat_-^(-1))
    = det_F[1+(Khat_+-Khat_-)Khat_-^(-1)].
```

For a sufficiently small mismatch,

```text
log D_E
 = Tr X - Tr(X^2)/2 + Tr(X^3)/3 - ...,
X = Khat_-^(-1)(Khat_+-Khat_-).
```

This is finite, holomorphic while invertibility persists, and independent of
the boundary normalization scale.  Exact charge-conjugation intertwining sets
`Khat_+=Khat_-` and hence `D_E=1`.

## 5. Full-boundary obstruction

The compactified spatial collar is thirteen-dimensional, so its boundary is
twelve-dimensional.  A DtN operator has pseudodifferential order one and its
inverse has order minus one.  If the mismatch `T=K_+-K_-` has order `t`, then

```text
ord(K_-^(-1) T) = t-1.
```

Ordinary trace class is ensured only when

```text
t-1 < -12,
```

or equivalently `t<-11`.

Therefore:

- a boundary endomorphism mismatch of order zero gives total order `-1`;
- an interior-potential DtN mismatch of order `-1` gives total order `-2`;
- neither is trace class on a twelve-dimensional boundary;
- finite rank, smoothing mismatch, or symbol cancellation through order below
  `-12` is sufficient.

If the mismatch persists at order `0` or `-1` across the full spectrum, an
ordinary Fredholm determinant is not available.  A renormalized determinant
with its local boundary counterterms must be constructed instead.

## 6. What sc.220 closes

The spectral-section change itself is finite rank.  Consequently, if charge
conjugation matches the high-energy DtN symbols and leaves only the declared
finite crossing packet unmatched, the surviving route has a well-defined
correction `D_E`.

The remaining calculation was the symbol-level conjugation audit:

```text
J Q_-(rho) J^(-1) ?= Q_+(rho)
```

through the full high-energy symbol expansion.  The outcome has a sharp fork:

- exact/smoothing agreement: only the finite packet determinant remains;
- order-zero or order-minus-one disagreement: construct a renormalized
  boundary determinant and add its local counterterm ledger.

Script 222 has now completed that audit. It proves that exact equivalence of
the complete collar boundary problems would intertwine the DtN operators
exactly, but that the existing action-level Majorana and primitive-E6 crossing
results do not provide this identity. On the 12D boundary, the twelve layers
`q_0,...,q_-11` must cancel after the principal symbol. The missing
conformal/fibre-spin tangential blocks must therefore be written before the
finite-packet route can be promoted to the full bundle. See
`SEVEN_SEVEN_DTN_SYMBOL_AUDIT_v94.md`.

Script 223 subsequently constructs the post-GHP antiunitary on the complete
Euclidean Clifford module and verifies all five Dirac channels, including the
conformal and fibre-spin generators.  It proves exact formal collar/DtN
intertwining with the corrected full-symbol rule `xi -> -xi`.  Therefore the
high-energy branch is closed for geometric conjugate collars; the remaining
issue is the global compact-resolvent tangential domain and its low-energy
finite packet.

## 7. Verification

`scripts/220_dtn_mismatch_fredholm.py` checks:

- the Poisson-kernel variation formula;
- scalar finite differences and the cubic symmetric remainder;
- cancellation of the boundary normalization scale;
- a rank-two packet Fredholm determinant and its trace-log expansion;
- Schur-complement reduction with packet/complement mixing;
- exact and broken antiunitary conjugation models;
- the twelve-dimensional Schatten threshold and divergent order-minus-two
  singular-value sum;
- holomorphy and manuscript scope guards.

Primary analytic input: the Robin/Dirichlet BFK comparison in K. Kirsten and
Y. Lee, arXiv:2306.17572.
