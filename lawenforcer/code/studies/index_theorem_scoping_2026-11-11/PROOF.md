# A proof of the cavity converse for walls inside the photon sphere

*11 November 2026, after `WALL.md`. Refereed independently on 12 November: no MUST finding, six SHOULD, all applied
here (`referee/REFEREE_2026-11-12.txt`, `referee/DISPOSITIONS_2026-11-12.txt`). Four dimensions, static spherical
sector. Nothing outside this folder was changed, and nothing was committed.*

## Result

Background: f = 1 + s r² − m/r with s ≥ 0 (Λ ≤ 0), horizon r_h, Dirichlet wall at R, and r\* = 3m/2, the radius at
which r f′ = 2f (the photon sphere). Notation as in `WALL.md`.

> **Theorem.** Let n = 4 and r_h < R < r\*. For every α in the window (−2, −1/2), the LMS fluctuation operator of
> the cavity, restricted to static spherically symmetric perturbations, has no eigenvalue μ with Re μ ≤ 0.

Here an eigenvalue means a physical mode: on the slice, with Dirichlet data a = c = 0 at the wall, regular at the
bolt. LMS's wall condition P†h = 0 is then automatic (by the Bianchi identity for μ ≠ 0, by definition of the slice
for μ = 0). The τ–r component of a static spherical perturbation is pure gauge and LMS set it to zero (their
eq. 3.24). In this sector the spectrum is the zero set of an analytic function, so it is discrete and "no
eigenvalue with Re μ ≤ 0" is the LMS stability criterion. The theorem says nothing about diagonalisability, which
LMS's rule also assumes.

In flat space r\* = 3r_h/2 is York's radius, so the hypothesis is exactly positive heat capacity:

> **Corollary (flat space).** In the static spherical sector of the four-dimensional Schwarzschild cavity, positive
> heat capacity implies stability under the LMS rule for every α in the window.

Together with statement A′ of `NOTE.md` (negative heat capacity implies an LMS-negative mode; still a sketch) this
is LMS's agreement between the rule and thermodynamics, for flat cavities in the sector they computed.

In AdS the theorem covers every cavity with R < r\*. That includes all walls up to 3m/2 around large black holes.
Every such cavity is thermodynamically stable (the referee checked 8,000 cases), so there is no conflict with
statement A′. It does not reach stable cavities with R > r\*.

**Prior art.** Gregory and Ross (hep-th/0106220) reduced the static spherical TT problem on Schwarzschild to one
equation, noted its regular singular point at r = 3M, and found numerically that a negative mode exists only for a
wall beyond 3M. Their wall condition is the vanishing of the denominator of W below, so the poles of W are their
eigenvalues, and steps 3 and 4 prove their numerical result analytically on the stable side as a by-product. (The
referee made this identification by hand from their eq. (25); it was not tested against their figure.) That
York's radius is the photon sphere in every dimension is published: André and Lemos, arXiv:2101.11010 and
2006.10050; Gregory and Ross give the d-dimensional threshold. Neither the referee nor I found an analytic proof of
the LMS statement, the secular equation or the mode h_c in the literature, in a limited search.

| step | status |
|---|---|
| 1. Every eigenmode with Re μ ≤ 0, μ ≠ 0 satisfies −W(μ) = x_λ(μ) | proved below; residual check in `secular.py` |
| 2. Re x_λ(μ) > 0 for Re μ ≤ 0, μ ≠ 0 | proved below |
| 3. Green identity with a positive weight for R < r\*; −W is a Nevanlinna function | proved below; checked to 10⁻⁸ |
| 4. 0 < W(μ) < ∞ for real μ ≤ 0 | proved below (two barriers); checked on 610 cases |
| 5. Re W(μ) ≥ W(0) > 0 for Re μ ≤ 0 | follows from 3 and 4; checked at 6,250 points |
| 6. μ = 0 is not an eigenvalue | proved below (§6a; added after the referee) |
| Diagonalisability; other sectors; other dimensions; AdS beyond r\* | **not covered** |

`proof_checks.py`: 5 of 5 checks pass (`proof_checks_log.txt`).

## 1. The TT system

Write a static spherical TT tensor as h = diag(a, b, c, c) in mixed components, a = −b − 2c. With u = 1 + 3sr² and
Δ = u − 3f = r f′ − 2f = 3m/r − 2, the equation (Δ_L − 2κ)h = μh and the divergence condition reduce to

> b′ = −[(f+u) b + Δ c]/(f r),    c′ = [(μr² − 2f) b − 2(Δ+1) c]/(r Δ).

This was derived symbolically from the Lichnerowicz operator (`riccati3.py`). The solution regular at the bolt has
c = −b there and is unique up to scale. The system is regular on (r_h, r\*), where f > 0 and Δ > 0.

At the wall, with p = R f′(R),

> W = R (b + 3c)/(f b + (p/2 + 2f) c).

## 2. Step 1: the secular equation

The bulk eigen-equation is 2E(h) = μ G_λ h, with no multiplier term: for h on the slice both Q(Pξ, h) and
G(Pξ, h) vanish, so the weak equation on the slice extends to all test tensors with Dirichlet data, and the Hessian
with the Gibbons–Hawking–York term has no wall term when both arguments have a = c = 0.

Let h be an eigenmode with eigenvalue μ, Re μ ≤ 0, μ ≠ 0. Its trace t solves −∇²t = L t with
L = (κ + μσ)/(1+λ) and is regular at the bolt, so t is a multiple of the regular solution.

- If t ≡ 0, h is TT with a = c = 0 at the wall, hence b = 0 there, hence h ≡ 0 by uniqueness for the system of §1.
- Otherwise put φ = t/((n−1)L − nκ). The denominator vanishes only at μ = −κ(n−2)/(n−1), which is positive for
  κ < 0 and zero for κ = 0, so not here. The tensor h_c[φ] of `WALL.md` §1 lies on the slice and solves the
  eigen-equation with the same μ, by direct computation: with c₀ = (1+λ)L − κ,
  2E(h_c) = (n−2) c₀ [−∇∇φ + (κ − L)φ g] and G_λ h_c = (1+nλ)[∇∇φ + (L − κ)φ g], so μ = −(n−2)c₀/(1+nλ).
  Then h − h_c[φ] is traceless, on the slice, hence divergence-free, regular, and solves the same equation: it is
  the regular TT solution. The wall conditions a = c = 0 are two linear equations for the two amplitudes; their
  determinant is −(μ/(n−2))(c_T − a_T) + Φ[(f′/2)c_T − (f/R)a_T], times φ(R). Dividing gives −W(μ) = x_λ(μ), as
  in `WALL.md` §1. The divisions are safe: φ(R) = 0 would need L, hence μ, real and positive; b(R) ≠ 0 by the
  Green identity off the axis and by the second barrier on it; the denominator of W is non-zero because Im m ≠ 0
  off the axis and m < −1/3 on it; and f′/2 ≠ f/R because R ≠ r\*.

## 3. Step 2: the scalar side

Multiply −∇²φ = Lφ by the conjugate of φ and integrate from the bolt, where the regular solution leaves no
boundary term:

> R² f(R) φ̄ φ′ |_R = D − L N,   D = ∫ r² f |φ′|² ≥ 0,   N = ∫ r² |φ|² > 0.

With u = −μ, −L = A′ + Bu, A′ = |κ|/(1+λ) ≥ 0 and B = σ/(1+λ) > 0 in the window,

> x_λ · u · R² f |φ(R)|²/(n−2) = (D + A′N) + B N u.

So x_λ is a positive multiple of (D + A′N)/u + BN. For Re u ≥ 0, u ≠ 0 it has positive real part, and its
argument lies between 0 and π − arg μ. (This replaces the Neumann expansion of the first version, whose convergence
had been left as an assumption; the expansion is correct but not needed. The identity is the referee's.)

## 4. Step 3: the Green identity

For two solutions of the system of §1 with parameters μ₁, μ₂,

> d/dr [ k (b₁c₂ − c₁b₂) ] = (μ₂ − μ₁) ρ b₁ b₂,   k = r⁴ f/(3m − 2r),   ρ = r⁶ f/(3m − 2r)².

*Proof.* The coefficient matrix is M₀ + μM₁ with M₁ having the single entry r/Δ in the (c, b) place. Then
(b₁c₂ − c₁b₂)′ = tr(M₀)(b₁c₂ − c₁b₂) + (μ₂ − μ₁)(r/Δ) b₁b₂, and
tr M₀ = −(u+3f)/(f r) − 2/(rΔ) = −k′/k, using (r f)′ = u and Δ = (3m − 2r)/r. ∎

For r < r\* both k and ρ are positive. At the bolt k vanishes and regular solutions are bounded. So

> k(R) (b₁c₂ − c₁b₂)(R) = (μ₂ − μ₁) ∫ ρ b₁ b₂ dr.

Taking the second solution to be the complex conjugate of the first: Im(c/b) at the wall has the sign of Im μ. So
c/b is a Nevanlinna function of μ. W is a Möbius function of c/b with determinant proportional to −Δ(R) < 0, so
**−W is a Nevanlinna function**: Im W < 0 for Im μ > 0.

Beyond r\* the weight ρ has a non-integrable double pole at r\* and the identity loses its sign. That is why the
theorem stops there.

## 5. Step 4: positivity on the negative axis

Let μ ≤ 0 be real and m = c/b. Then

> m′ = (μr² − 2f)/(rΔ) + m [(f+u)/(f r) − 2(Δ+1)/(rΔ)] + (Δ/(f r)) m²,   m(r_h) = −1.

The regular solution has m(r_h) = −1 exactly and is continuous on [r_h, R]; the singular coefficient of the
equation at the bolt is u m(1+m)/(f r), which vanishes at m = −1. So m starts strictly inside the region below.
Two barriers hold on (r_h, r\*):

- **At m = −1/3:** 9 f r Δ · m′ = −[2Δ² + 18 f s r² − 9 f μ r²] < 0, since s ≥ 0 and μ ≤ 0. So m cannot rise
  through −1/3.
- **At 1/m = 0:** (1/m)′ = −Δ/(f r) < 0. So 1/m cannot rise through 0; that is, b cannot vanish.

Hence −∞ < m < −1/3 on (r_h, r\*). In W the numerator b + 3c and the denominator f b + (p/2 + 2f)c then have the
same sign: the denominator is below (f − p/2)/3 = −Δ/6 times b. So **0 < W < 3R/(p/2 + 2f)** for every real μ ≤ 0.

This is where Λ ≤ 0 enters a second time (the first is step 2).

## 6. Step 5: the left half-plane

W is meromorphic in μ: the regular solution at the bolt is an entire function of μ (the Frobenius recursion is
polynomial in μ and the larger exponent carries no logarithm), b(R) ≠ 0 off the real axis by the Green identity,
and the Möbius map from m to W has no pole there because Im m ≠ 0. By §5 it is analytic on a neighbourhood of
(−∞, 0].

N = −W is a Nevanlinna function, analytic, negative and bounded on (−∞, 0]. Its integral representation therefore
has no linear term and a measure supported on (0, ∞) with ∫dρ(t)/t finite, and

> N(μ) − N(0) = ∫ μ/(t(t − μ)) dρ(t),   Re[μ/(t − μ)] = (t Re μ − |μ|²)/|t − μ|² ≤ 0 for Re μ ≤ 0.

So Re N(μ) ≤ N(0) < 0: **Re W(μ) ≥ W(0) > 0 on the closed left half-plane.**

By steps 1 and 2 an eigenvalue μ ≠ 0 there would need Re(−W) = Re x_λ > 0. Contradiction.

## 6a. Step 6: μ = 0

A zero mode is on the slice by definition.

- **AdS.** L = κ/(1+λ) < 0, c₀ = 0, h_c = (1+nλ)∇∇φ with E(h_c) = 0, and the remainder is the regular TT solution
  at μ = 0. For L < 0 the regular φ has φ′(R) > 0, so the two wall conditions force f + q m(R) = 0, that is
  W(0) = ∞. Step 4 gives m < −1/3 < −f/q. No zero mode.
- **Flat.** L = 0 and t is a regular radial harmonic function, hence a constant t₀. The tensor t₀g/4 is on the
  slice with E = 0, so h − t₀g/4 is the regular TT solution at μ = 0, and the wall conditions give b + 3c = 0, that
  is m(R) = −1/3. At μ = 0, s = 0 the first barrier is strict (9 f r Δ m′ = −2Δ² < 0), so m(R) < −1/3 for R < r\*.
  No zero mode. At R = r\* numerator and denominator of W vanish together: York's zero mode. ∎

## 7. Checks

`proof_checks.py`, ten geometries with R < r\* (four flat, six AdS, up to r_h = 3, R = 30):

- P1: the system of §1 reproduces Θ from the independent third-order integration to 1.7·10⁻⁹.
- P2: the Green identity holds to 1.0·10⁻⁸ (28 pairs of parameters, real and complex).
- P3: for 61 values of μ ≤ 0 per geometry, b > 0 and m < −1/3 everywhere; the largest m found is −0.3666.
- P4a: Im W < 0 at all 12,740 points sampled in the upper half-plane, both quadrants.
- P4b: Re W ≥ W(0) at all 6,250 points with Re μ ≤ 0; the smallest margin is zero to rounding, at μ → 0.

The earlier mixed signs of Im W in `probe_X.py` were noise from the cruder integration and from cavities beyond r\*.

## 8. What is not proved

1. **Diagonalisability.** LMS's rule is defined only when the operator is diagonalisable; the theorem does not
   address that.
2. **AdS with R > r\*.** See `ADS.md`.
3. **The unstable side.** For R > r\* in flat space a negative mode must exist; that rests on statement A′, still a
   sketch.
4. **Other dimensions.** York's radius equals the photon sphere in every dimension (André–Lemos), so the same proof
   plausibly works; the n-dimensional system was not derived.
5. **Other sectors.** LMS's numerics are static and spherical too.
6. **Literature.** Not read: York 1986, Allen 1984, Prestidge, Kol, Marolf–Santos 2202.12360.

Closed by the referee round: μ = 0 (§6a); the convergence assumption of the old §3; the hypotheses of §6.

## 9. Addendum, 12 Nov: a second proof, and the AdS attempt

`ADS.md` gives an independent and more elementary proof of the theorem, from one energy identity and the exact
formula for Im(μW); it replaces steps 3 and 5 and uses no representation theorem (`proof2_checks.py`, 4,200 points).
The extension to AdS cavities with R > r\* was attempted there and not proved.

**Later still on 12 Nov:** `UNSTABLE.md` (refereed 12 Nov, no MUST) proves the unstable side: exactly one eigenvalue with
Re μ ≤ 0, real and negative, whenever I″ < 0, in flat space and AdS. Item 3 of §8 no longer rests on statement A′.

**Later on 12 Nov:** `ADS2.md` proves it (unrefereed): no complex eigenvalue in the left half-plane at any wall
radius, flat or AdS, and in AdS no real one either until the wall passes a zero-mode radius.
