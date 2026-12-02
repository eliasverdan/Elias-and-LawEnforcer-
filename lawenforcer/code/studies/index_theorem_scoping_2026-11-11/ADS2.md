# The cavity theorem at every wall radius

*12 November 2026, after `ADS.md`. Refereed independently the same day: one MUST (a missed case, fixed in one
line), seven SHOULD, all applied here (`referee/REFEREE_ADS2_2026-11-12.txt`,
`referee/DISPOSITIONS_ADS2_2026-11-12.txt`). This text replaces the pre-referee version, which was not kept. Four
dimensions, static spherical sector, Λ ≤ 0. Nothing outside this folder was changed, and nothing was committed.*

## Result

Notation as in `PROOF.md`: f = 1 + s r² − m/r with s ≥ 0, r\* = 3m/2, the regular TT solution (b, c), m = c/b,
k = r³f/Δ, Δ = 3m/r − 2, q = R f′(R)/2 + 2f(R) (always positive), and W = R(1+3m)/(f + qm).

> **Theorem A (complex eigenvalues).** For every wall radius R and every α in the window, the LMS operator has no
> eigenvalue μ with Re μ ≤ 0 and Im μ ≠ 0.

This holds for flat space and AdS, for stable and unstable cavities alike. It uses Λ ≤ 0 and nothing about
thermodynamics. So an instability can only be a real eigenvalue. A real eigenvalue can become negative by crossing
zero or, as far as Theorem A goes, by arriving from −∞; the second is excluded here only where Theorem B applies.

> **Theorem B (AdS, real eigenvalues).** Let s > 0 and R ≥ r\*. If 3s r_h² ≥ 1, or if R < R_z, the operator has no
> real eigenvalue μ ≤ 0. Here R_z is the zero-mode radius: the unique root of
>
> R f(R) = r_h (1 + 3s r_h²)² / (2 (1 − 3s r_h²)),
>
> which exists exactly when 3s r_h² < 1.

R_z is where the local temperature at the wall is stationary in the mass at fixed R, that is, where the heat
capacity changes sign (§5). In flat space the formula gives York's radius. With `PROOF.md`:

> **Corollary.** In AdS, for every α in the window, the cavity is LMS-stable at every wall radius below R_z, and at
> every wall radius if the black hole is large (3 r_h² ≥ ℓ²). In both cases this is exactly the range of positive
> heat capacity that starts at the horizon. Beyond R_z there is at most one eigenvalue with Re μ ≤ 0, and it is real.

| step | status |
|---|---|
| Lemma Ξ (one identity, regular through r\*) | proved; author 1.4·10⁻⁸, referee 7.8·10⁻¹¹ with an independent solver |
| Theorem A | proved; no exception in 4,104 (author) and about 11,500 (referee) points |
| Monotonicity of Z and of the wrap radius; the radial barriers | proved |
| Down-set lemma; Theorem B | proved |
| Zero-mode radius in closed form = thermodynamic transition radius | **proved** (referee's closed-form solution, §5) |
| At most one eigenvalue with Re μ ≤ 0 beyond R_z | proved |
| At least one beyond R_z | **proved later on 12 Nov in `UNSTABLE.md`** (refereed 12 Nov, no MUST), without a large-μ estimate |
| Flat space beyond r\*, real axis | **done in `UNSTABLE.md`** (refereed 12 Nov, no MUST): exactly one negative eigenvalue |

`ads_proof_checks.py`: 5 of 5. The referee's own collocation solver and 78 runs of the 15 Oct engine found no
counterexample.

## 1. Lemma Ξ

The regular solution is analytic at r\* for every complex μ: the Frobenius obstruction vanishes identically, there
is no logarithm, and c = m_b b there with m_b = (μr\*² − 2f)/2. For Im μ ≠ 0 put

> Ξ(r) = −Re(k c b̄) − k|b|²/3 + (Re μ − 2s) · Im(k c b̄)/Im μ.

**Lemma.** Ξ′ = r²|c + b/3|² + (2/9) r²|b|², and Ξ is regular at r\*. Hence for every R,

> Ξ(R) = K₃(R) := ∫ from r_h to R of [ r²|c + b/3|² + (2/9) r²|b|² ] dr > 0.

*Proof.* From (E1) of `ADS.md`, Re (k c b̄)′ = r²f(Re μ · r² − 2f)|b|²/Δ² − r²|c|² and
Im (k c b̄)′ = Im μ · r⁴f|b|²/Δ². From the b-equation,
(k|b|²/3)′ = (r²/(3Δ²))(2f − 2fΔ − Δ²)|b|² − (2r²/3) Re(c b̄). In Ξ′ the terms in Re μ cancel, and the coefficient
of |b|² is (r²/(3Δ²))[6f² − 6s r² f − 2f + 2fΔ + Δ²] = r²/3, using 3s r² = Δ + 3f − 1.

Ξ = k·G with G real-analytic. At r\*, G is proportional to −Re m_b − 1/3 + (Re μ − 2s) r\*²/2
= f(r\*) − 1/3 − s r\*² = 0, so the simple pole of k is cancelled. At the bolt k = 0. ∎

Consequences, with a₁ = Im m / Im μ:

> Re m = −1/3 + (Re μ − 2s) a₁ − K₃/(k|b|²).

- **b(R) ≠ 0 whenever Im μ ≠ 0**, at any R: otherwise every term of Ξ would vanish.
- For real μ, with y = m + 1/3, the same computation with ∂/∂μ gives
  ∂/∂μ [ y/(μ − 2s) ] = K₃/(k b² (μ − 2s)²). So **Z(μ) := (m + 1/3)/(μ − 2s) is strictly increasing in μ inside
  r\* and strictly decreasing beyond it**, between its poles (the zeros of b(R; ·), and μ = 2s).
- At a zero r₀ of b, for real μ < 2s: **d r₀/dμ = K₃(r₀)/((2s − μ) r₀² c(r₀)²) > 0.** The zero moves outward as
  μ increases.

## 2. Theorem A

Write the root condition without divisions: μ R (b + 3c) φ(R) = 2 φ′(R) (f b + q c). Let Re μ ≤ 0 < Im μ.

Inside r\* this is `PROOF.md`. At R = r\* the wall is umbilic and the condition factorises as
(b + 3c)(2Φ f/R − μ) = 0: the roots are μ = 2s, and −R/f = x_λ, which is impossible because Re x_λ > 0.

Let R > r\*, so k < 0 and 3f − q = |Δ|/2 > 0. A root needs −W = x_λ, where Re x_λ > 0 and Im x_λ ≥ 0
(`PROOF.md` §3).

- **If a₁ > 0:** Im m > 0, and Im W = R(3f − q) Im m/|f + qm|² > 0. So −W has negative imaginary part. No root.
- **If a₁ ≤ 0:** (Re μ − 2s) a₁ ≥ 0 and −K₃/(k|b|²) > 0, so Re m > −1/3. Re W has the sign of
  3q|m|² + (q+3f) Re m + f, which is negative only inside the disc with diameter [−f/q, −1/3], and that disc lies
  in Re m ≤ −1/3. So Re W > 0. No root.

The degenerate cases do not occur or are harmless: b(R) ≠ 0 by the Lemma; f + qm = 0 would need m real, hence
a₁ = 0, and then m > −1/3 > −f/q; if 1 + 3m = 0 then W = 0, and x_λ ≠ 0. ∎

## 3. The radial picture for real μ ≤ 0 beyond r\*

**b(r\*) ≠ 0.** The system has a second solution at r\*, with b = c = 0 there (c ≈ x, b ≈ 2x³/(3 f r\*²),
x = r − r\*). On it b/c > 0 on both sides of r\*. By `PROOF.md` §5 the regular solution has m < −1/3 just inside
r\*, so it is not a multiple of that one.

For real μ ≤ 0 and r > r\* (Δ < 0), with m_p = −f/q the value of m at which W has its pole:

1. m(r\*) = (μr\*² − 2f)/2 ≤ −1/3 − s r\*². For s > 0 this is strictly below m_p(r\*) = −1/3.
2. At m = m_p: (m − m_p)′ = r[μ(u+3f)² − 24 f s u]/(Δ(u+3f)²), positive when s > 0. The trajectory can cross
   m_p only upward. (In flat space at μ = 0, m_p is itself a solution of the Riccati equation and the trajectory
   meets it at r\*.)
3. At m = −1/3: m′ > 0. At m = 0: m′ > 0. At 1/m = 0: (1/m)′ = −Δ/(f r) > 0. All three are strict for every
   s ≥ 0 and μ ≤ 0.

So, for s > 0, each trajectory has at most one of two events:

- **(B) b vanishes** at a radius r₀. Then m goes to −∞, returns from +∞, and 0 < m < ∞ from then on.
- **(A) m crosses m_p.** Then m > m_p from then on, and b never vanishes.

W is negative only while m is between m_p and −1/3, which can happen only after event (A). For a wall at R let
A_R and B_R be the sets of μ ≤ 0 whose event happens strictly before R. They are open (the crossings are
transversal and the solution depends analytically on μ, uniformly across r\*) and disjoint.

**Down-set lemma.** If μ′ ∈ B_R, then every μ < μ′ is in B_R.

*Proof.* On the component of B_R containing μ′, r₀(μ) is increasing, so as μ decreases to the lower end μ_b it has
a limit ρ in [r\*, R), and b(ρ; μ_b) = 0. If ρ > r\*, μ_b is in B_R, which is open: contradiction. If ρ = r\*:
contradiction with b(r\*) ≠ 0. So there is no lower end. ∎

Hence B_R is empty, or everything, or (−∞, θ). A pole of m(·; R) is a μ with r₀(μ) = R, which is the upper end
of B_R. So **m(·; R) has at most one pole on μ ≤ 0**, for every R > r\*.

## 4. Theorem B

At R = r\* the only roots are μ = 2s > 0 (§2). Let R > r\*. A real root μ < 0 needs W < 0, that is
m_p < m(R; μ) < −1/3, so μ ∈ A_R. In terms of Z this is Z = Z_λ(μ) with 0 < Z_λ < Z_p(μ) := |Δ|/(6q(2s − μ)),
where Z_p is the value of Z at m = m_p and is increasing in μ.

The hypothesis says the μ = 0 solution does not reach m_p at or before R (§5). So 0 ∉ A_R, and three cases remain.

- **0 ∈ B_R.** By the down-set lemma every μ ≤ 0 is in B_R: m(R; μ) > 0 and W > 0. No root.
- **b(R; 0) = 0.** Since r₀ is increasing, small negative μ are in B_R, hence every μ < 0 is. No negative root. At
  μ = 0, f b + q c = q c ≠ 0, so there is no zero mode either.
- **No event at μ = 0:** m(0; R) < m_p and b ≠ 0 up to R. Suppose μ_r < 0 is a root; it is in A_R, so it is not in
  B_R, and by the down-set lemma no μ ≥ μ_r is in B_R. A pole of m(·; R) in (μ_r, 0] would have points of B_R just
  below it, so there is none. Then Z is decreasing on [μ_r, 0], and
  Z(0) < Z(μ_r) < Z_p(μ_r) < Z_p(0), which says m(0; R) > m_p. Contradiction.

μ = 0 is an eigenvalue only if f b + q c = 0 at μ = 0, that is only at R = R_z. ∎

**Beyond R_z.** Now 0 ∈ A_R. In AdS x_λ → +∞ as μ → 0⁻, so Z_λ(0⁻) = Z_p(0) > Z(0). The scalar side x_λ is
increasing in μ on the negative axis (d(Φ/u)/du < 0), so Z_λ is increasing. Above the single possible pole Z − Z_λ
is strictly decreasing, and below it the solutions are in B_R with W > 0. So there is **at most one negative
eigenvalue**, and by Theorem A at most one eigenvalue with Re μ ≤ 0. That one exists needs either the pole or
Z > Z_λ at −∞, which requires an estimate at large negative μ; this is not done.

## 5. The zero mode in closed form

(The referee's; verified symbolically there, and against my numbers to 12 digits.)

Take the family of smooth cavity metrics labelled by the mass, with period β = 4π/f′(r_h), and add a radial
diffeomorphism ξ ∂_r. With B = d ln β/dm = (1 − 3s r_h²)/(r_h (1 + 3s r_h²)²), tracelessness and regularity at the
bolt give

> ξ = [ −B (r³ − r_h³) + 3 r_h²/(1 + 3s r_h²) ] / (3 r²),
>
> b = 2ξ′ − ξ f′/f + 1/(r f),   c = 2ξ/r,

and this pair solves both equations of the TT system at μ = 0 exactly, with c = −b at the bolt. So it is the
regular TT solution at μ = 0. Then

> f b + q c = −(2B − 1/(r f)) (r − r_h)(1 + s (r² + r r_h + r_h²))/r.

The pole of W(0; R) is therefore at 2B = 1/(R f(R)), which is d/dm ln[β² f(R)] = 0: the local temperature at the
wall is stationary in the mass. Since R f(R) increases from 0 to ∞, the root is unique and exists iff B > 0, that
is iff 3s r_h² < 1. For s = 0 it is R = 3r_h/2.

The hypothesis of Theorem B, "the μ = 0 solution does not reach m_p up to R", is thus "3s r_h² ≥ 1 or R < R_z".

## 6. Checks

`ads_proof_checks.py` (`ads_proof_checks_log.txt`), all in one clean run:

- **X1** Ξ = K₃ at 75 cases on both sides of r\*, to 1.4·10⁻⁸.
- **X2** Beyond r\*, 12 geometries, stable and unstable, 4,104 points with Re μ ≤ 0 < Im μ: Im m > 0 at 2,645,
  otherwise Re m > −1/3 at 1,459, neither at 0.
- **X3** Z decreasing between poles on 500 values of μ < 0 per geometry; never more than one pole. The referee
  notes that a fixed grid can miss the pole (it sat at μ = −1402 in one case, and within 0.5 % of the eigenvalue
  in another), so this check supports the monotonicity, not the count.
- **X4** The pole of W(0; R) against the thermodynamic radius: 10 digits for r_h = 0.2 … 0.5; none for
  r_h = 0.6, 1, 2. Now superseded by §5.
- **X5** The 15 Oct engine, 40 runs: no eigenvalue with Re μ ≤ 0 below R_z or for large black holes; exactly one,
  real, beyond R_z.

Two bugs in my own check scripts were found and fixed before the referee round: an omitted sliver of the integral
next to the bolt in X1, and a detector in X4 that mistook the zero of b for a pole of W. The radii that detector
reported (4.118, 6.197, 30.03) are exactly the radii of the case the referee found missing in Theorem B.

Referee's numerics (own collocation solver, no contour): Lemma Ξ to 7.8·10⁻¹¹ in 112 cases; Theorem A at 10,070
points in 29 geometries plus 1,400 between pole and eigenvalue; argument-principle counts of 0 for 8 stable and 1
for 8 unstable cavities; 78 engine runs for Theorem B.

## 7. What is not proved

1. That a negative eigenvalue exists beyond R_z (at most one is proved). The index theorem of `NOTE.md`, still a
   sketch, would also give it.
2. Flat space beyond r\*, real axis. The barriers hold; the start of the trajectory at r\* is degenerate at μ = 0
   and has to be redone. The identity gives m(R; 0) > −1/3 for every R > r\* there, which is a start.
3. Whether a real eigenvalue can enter from −∞ as R varies, outside the range of Theorem B.
4. Everything in `PROOF.md` §8: diagonalisability, other dimensions, other sectors.
5. Not checked by the referee: |μ| above about 300; `ADS.md` §§4–6.

*Added 12 Nov after the referee report on `UNSTABLE.md` (its S2): in §4, "below it" does not cover the point
μ = θ itself. It is not an eigenvalue: b(R) = 0 and c(R) ≠ 0 there, so the wall determinant would need
3μR = 2qΦ, impossible for μ < 0 with Φ > 0 and q > 0. The marginal radius R = R_z is treated in `UNSTABLE.md` §3a.*
