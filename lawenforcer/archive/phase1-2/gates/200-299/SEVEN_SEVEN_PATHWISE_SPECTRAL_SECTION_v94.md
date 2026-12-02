# Pathwise spectral-section calculation for the transported Wick route

## 1. Question left by sc.217

Script 217 proved that exact APS domains can be Kato-trivialized on uniformly
gapped patches, but jump when an eigenvalue of the tangential operator
`B_tau` crosses zero.  The stated alternatives were to isolate every crossing
packet or to choose a spectral section.

The full thirteen-dimensional tangential operator has not yet been specified,
so its crossing eigenvalues cannot be computed numerically.  There is,
however, a topological calculation that can be completed before that geometry
is supplied: determine whether a spectral section is obstructed on the actual
Wick parameter path.

## 2. The family-index obstruction vanishes on a Wick path

Fix one Wick path with parameter space

```text
I = [0,1].
```

For a Riesz-continuous family of self-adjoint first-order elliptic operators
with compact resolvent, the Melrose--Piazza theorem says that a spectral section
exists exactly when the analytic family index vanishes in `K^1(I)`.  Since the
interval is contractible,

```text
K^1([0,1]) = K^1(point) = 0.
```

Therefore every such `B_tau` admits a norm-continuous spectral section along an
individual Wick path.  Equivalently, there is a finite-rank self-adjoint
trivializing family `C_tau` such that

```text
B_tau + C_tau is invertible,
P_tau = 1_[0,infinity)(B_tau + C_tau)
```

is norm-continuous.  Kato transport then trivializes `P_tau` globally over the
interval and gives a fixed real-parameter graph domain.

This does **not** prove that a spectral section exists over an enlarged field or
moduli parameter space with non-contractible loops.  The corresponding
`K^1` class would have to be computed separately.

## 3. Exact APS at both endpoints: the remaining integer

Assume that `B_0` and `B_1` are invertible and set

```text
Pi_j = 1_[0,infinity)(B_j),
delta_j(P) = ind(P_j, Pi_j).
```

When the projection difference is finite rank, the convention used here is

```text
delta_j(P) = Tr(P_j - Pi_j).
```

The endpoint-defect identity is

```text
sf(B_tau) = delta_0(P) - delta_1(P).
```

It follows immediately that a continuous spectral section can coincide with
exact APS at both endpoints only if `sf(B_tau)=0`.  Conversely, when the
spectral flow is zero, the two endpoint defects agree; the finite low-energy
bundle over the interval is trivial, so an equal finite-rank modification can
remove both defects.  Hence

```text
endpoint-matched spectral section exists  <=>  sf(B_tau)=0.
```

This is stronger and more precise than merely saying that a spectral section
exists.

## 4. The charge-conjugation test

At a regular crossing `tau=tau_*`, spectral flow is the signature of the
crossing form

```text
Gamma(B,tau_*) = P_* dot(B)_{tau_*} P_*  on ker B_{tau_*}.
```

If charge conjugation pairs a crossing eigenvalue `lambda(tau)` with
`-lambda(tau)`, their derivatives have opposite signs and the packet has zero
signature.  Thus a complete charge-conjugate splitting implies

```text
sf(B_tau) = 0.
```

The manuscript already establishes this cancellation for the primitive `E_6`
determinant-active family: non-trivial deck sectors occur in conjugate pairs,
and the primed trivial sector is gapped after quotienting its kernels.  That
four-dimensional determinant family therefore passes the endpoint test.

The result cannot yet be copied to the full thirteen-dimensional GHP spatial
family.  Its conformal compactification, fibre-spin multiplicity and full
tangential operator have not been fixed, so the conjugation action on the
missing boundary blocks is unknown.

## 5. Correction to the phrase “finite crossing packet”

A spectral section differs from exact APS by finite rank **on the boundary
Hilbert space**.  This does not automatically make its bulk determinant
correction finite-dimensional: a changed tangential mode carries an entire
normal tower.  The correct comparison is through the relative APS resolvent,
heat trace or determinant calculus.  It is a smoothing boundary change, but it
must not be replaced without proof by a finite matrix determinant.

## 6. What is now unlocked

For every chosen real Wick path:

1. the global family-index obstruction to a spectral section is absent;
2. APS domain jumps can be replaced by a continuous spectral-section domain;
3. that domain can be Kato-trivialized over the whole interval;
4. exact APS can be retained at both endpoints precisely when the spectral flow
   vanishes;
5. the primitive `E_6` determinant-active path already satisfies this endpoint
   condition.

The remaining full-bundle tasks are now narrower:

- write the conformal/fibre-spin tangential blocks and verify their
  charge-conjugation pairing or compute their residual spectral flow;
- construct the relative APS correction between the chosen spectral section
  and exact APS, retaining the normal tower;
- prove that the real pathwise trivialization extends to the complex parameter
  neighbourhood needed for the holomorphic type-(A) theorem;
- verify the common cut, invertibility and uniform full-tower APS resolvent
  bounds.

## 7. Verification

`scripts/218_pathwise_spectral_section.py` checks:

- the vanishing path obstruction;
- paired crossing-form signatures and zero spectral flow;
- an endpoint-matched continuous spectral section for paired crossings;
- explicit finite-rank trivializing perturbations;
- the endpoint-defect identity for two choices of section across an unpaired
  crossing;
- the impossibility of matching both exact APS endpoints when spectral flow is
  nonzero;
- local Riesz packet ranks and signatures;
- the v94 scope and correction guards.

Primary reference: N. V. Ivanov, *Spectral sections: two proofs of a theorem of
Melrose--Piazza*, arXiv:2112.04673.

## 8. Normal-tower correction completed by sc.219

Script 219 performs the relative bulk calculation that section 5 required.
For one product-collar mode the complete Robin/Dirichlet tower gives

```text
det_R/det_D = a + m coth(m ell),
zeta_R-D(0) = 1/2.
```

Thus an unpaired flip carries the boundary normalization
`log[(a+m coth(m ell))/mu]`.  Identical charge-conjugate collars flipped in
opposite directions cancel this determinant, its resolvent and its scale
anomaly exactly.  See
`SEVEN_SEVEN_COLLAR_DETERMINANT_CORRECTION_v94.md`.
