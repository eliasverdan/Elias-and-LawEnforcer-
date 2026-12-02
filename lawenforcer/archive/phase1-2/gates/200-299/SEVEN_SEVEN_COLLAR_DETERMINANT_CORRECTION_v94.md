# Full normal-tower correction for one APS boundary-mode flip

## 1. Problem left by sc.218

A spectral section differs from exact APS by finite rank on the boundary
Hilbert space.  It does not follow that the induced bulk determinant correction
is finite-dimensional: every changed tangential mode carries its complete
normal tower.

Calculation 219 evaluates that tower exactly on the product collar used by the
v94 APS-shadow atlas.

## 2. Collar model

For one tangential channel, let

```text
L = -d^2/du^2 + m^2,       0 <= u <= ell,
u(ell) = 0.
```

At the APS link `u=0`, compare

```text
D: u(0)=0,
R: u'(0)=a u(0),           a >= 0.
```

In the v94 APS-shadow convention, a positive tangential mode is Dirichlet and
a negative mode has `a=m=|b|`.

## 3. Exact zeta determinants

The one-dimensional Gel'fand--Yaglom/Dirichlet-to-Neumann calculation gives

```text
det_zeta L_D = 2 sinh(m ell)/m,
det_zeta L_R = 2[cosh(m ell)+(a/m)sinh(m ell)],
det_zeta L_R / det_zeta L_D = a + m coth(m ell).
```

For the APS value `a=m`,

```text
a + m coth(m ell) = 2m/(1-exp(-2m ell)).
```

The massless limits are regular:

```text
Neumann/Dirichlet:  1/ell,
Robin/Dirichlet:    a+1/ell.
```

This determinant quotient is the one-mode Dirichlet-to-Neumann factor.  It is
not a finite matrix approximation to the normal spectrum; it is the
zeta-regularized result of the whole tower.

## 4. Exact relative resolvent

Put `kappa=sqrt(m^2+rho)`.  Differentiation of the determinant quotient gives

```text
Tr[(L_R+rho)^(-1)-(L_D+rho)^(-1)]
 = [coth(kappa ell)-kappa ell csch^2(kappa ell)]
   / [2 kappa (a+kappa coth(kappa ell))].
```

At large `rho`,

```text
Tr(R_R-R_D) = 1/(2 rho) + O(rho^(-3/2)).
```

Script 219 independently sums 700 Robin and Dirichlet normal modes and agrees
with this formula at several resolvent parameters.

## 5. Relative heat constant and boundary scale

The Robin-minus-Dirichlet heat trace has

```text
Tr(e^(-tL_R)-e^(-tL_D)) = 1/2 + O(t^(1/2)).
```

Consequently, for

```text
zeta_R-D(s)=Tr(L_R^(-s)-L_D^(-s)),
```

the paired eigenvalue series converges for `Re(s)>0`, continues regularly to
zero and satisfies

```text
zeta_R-D(0)=1/2.
```

Introducing a dimension-one boundary normalization scale `mu` gives

```text
log[det_zeta(L_R/mu^2)/det_zeta(L_D/mu^2)]
 = log[(a+m coth(m ell))/mu].
```

Thus a single unpaired boundary flip has a genuine local boundary scale
anomaly.  It cannot be called regulator-independent without fixing this
normalization or embedding it in a cancelling relative pair.

## 6. Transported-Wick threshold

The one-mode contribution to the transported density is

```text
Delta zeta_F^tr(z)
 = i Gamma(z-1/2)/(2 sqrt(pi) Gamma(z)) zeta_R-D(z-1/2).
```

Since the spatial relative series starts at `Re(s)>0`, this correction starts
at

```text
Re(z)>1/2,
```

far to the left of the full absolute thirteen-dimensional threshold `Re(z)>7`.

## 7. Charge-conjugate cancellation

Suppose two boundary modes are charge conjugates and have identical product
collar data `(m,a,ell)`.  If their boundary changes have opposite orientations,

```text
mode 1: D -> R,
mode 2: R -> D,
```

then their corrections cancel exactly:

```text
Delta resolvent_pair = 0,
Delta heat_pair = 0,
Delta zeta_pair = 0,
Delta log det_pair = 0,
Delta zeta_pair(0) = 0.
```

Therefore the boundary scale anomaly cancels as well.  This strengthens the
primitive `E_6` charge-conjugation ledger: in a conjugation-matched product
collar, cancellation extends from spectral-flow signs to the complete normal
tower.

The qualifier is load-bearing.  The calculation does not prove that the
missing conformal/fibre-spin blocks have equal masses, collar lengths,
lower-order endomorphisms or conjugation intertwiners.

## 8. Remaining calculation

The next promotion step is to perturb the product collar by its lower-order
endomorphism and non-product terms.  One must determine whether charge
conjugation intertwines the two Dirichlet-to-Neumann operators exactly.  If it
does, pair cancellation survives.  If it does not, the residual object is the
relative boundary determinant

```text
det_zeta[(Q_D+S)_+ (Q_D+S)_-^(-1)],
```

whose trace-class and holomorphic dependence must be proved and whose local
boundary normalization must be retained.

## 9. Verification

`scripts/219_collar_relative_determinant.py` performs 29 checks covering:

- the exact Gel'fand--Yaglom determinants;
- the APS simplification and massless limits;
- a 700-mode Robin/Neumann/Dirichlet spectral calculation;
- the exact relative resolvent trace;
- the heat constant and zeta threshold;
- the boundary scale anomaly;
- cancellation of opposite conjugate towers;
- manuscript scope guards.

Primary reference: K. Kirsten and Y. Lee, *The BFK type gluing formula of
zeta-determinants for the Robin boundary condition*, arXiv:2306.17572.

## 10. Lower-order result from sc.220

Script 220 computes the first lower-order DtN variation
`dot Q=P^*WP`.  A mismatch confined to the finite crossing packet is reduced by
the packet/complement Schur operator to a finite, holomorphic and
scale-independent Fredholm determinant.  A generic mismatch across the full
twelve-dimensional boundary is not trace class at its natural order `-1` or
`-2`; it requires smoothing/cancellation through order below `-12` or a
renormalized boundary determinant.  See `SEVEN_SEVEN_DTN_MISMATCH_v94.md`.
