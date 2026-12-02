# SC238 — Wall-finiteness audit of the measure-weighted modular objects

Date: 2026-07-14  
Status: SC236 unboundedness located — it is confined to the ratio/matrix-unit presentation; every measure-weighted bilinear is wall-finite; the anomaly density is finite and exactly wall-localized  
Verification: `scripts/238_modular_wall_finiteness.py` (42/42)

## Question

SC236 exhibited two apparently independent halves of the modular
obstruction on the noncompact fibre: (α) analytic unboundedness — at a Weyl
wall `u = λ_i − λ_j → 0` an incident/nonincident channel pair has
`ρ_a/ρ_b ~ C|u|^{-2}`, so `σ_{-i}(E_ab)` and the raw weighted amplitude
`(ρ_a/ρ_b)^{1/2} ~ |u|^{-1}` blow up — and (β) the nonvanishing gauge
variation `δ_K Φ_h(X) = Tr([h,K]X)`.  SC238 audits where (α) actually
lives: in physical, measure-carrying pairings, or only in the unweighted
matrix-unit presentation.

Everything is at the SC236 model level (four-channel algebra over 𝔞* with
the exact SC226 densities).

## 1. Two elementary exact identities

Write `f_o(u) = (u/2)coth(πu/2)` (incident/coth factor) and
`f_e(u) = (u/2)tanh(πu/2)` (nonincident/tanh factor).  Then, identically,

\[
f_o(u)\,f_e(u)=\frac{u^2}{4},
\qquad
f_o(u)-f_e(u)=\frac{u}{\sinh(\pi u)} .
\]

The first (coth·tanh = 1) controls all products of channel densities; the
second controls all differences.  Both are verified to machine precision.

## 2. Closed form for every density product — weighted amplitudes are wall-finite

For distinct channels `a,b` with complementary pair `(c,d)`: the pair
`(a,b)` is incident to both channels, `(c,d)` to neither, and the four
mixed pairs have opposite parity.  Hence, exactly,

\[
\rho_a\rho_b
 = f_o(u_{ab})^2\,f_e(u_{cd})^2
   \prod_{\text{4 mixed pairs}}\frac{u^2}{4}.
\]

Consequently the measure-geometric-mean amplitude
`(ρ_a ρ_b)^{1/2} = f_o(u_{ab}) f_e(u_{cd}) ∏|u|/2` is an elementary,
globally wall-finite function which **vanishes** linearly at each mixed
wall and quadratically at the complementary wall, and has a finite positive
limit at the pair's own wall.  Verified for all six channel pairs
(closed form to 9e-16; wall rates confirmed).

The SC236 ratio divergence is confirmed with its exact constant,
`ρ_inc/ρ_noninc ~ (4/π²)|u|^{-2}·(finite factor ratio)`: it is real, but it
lives **only** in the ratio (equivalently, in the operator norm of a fixed
unweighted matrix unit on the physical spaces, or in the KMS continuation
`σ_{-i}(E_ab)`).  No `Φ_h`-measured bilinear contains it.

## 3. The anomaly density is wall-finite and exactly wall-localized

Two channels differ on exactly the four pairs incident to one of them but
not the other.  Swapping those factor parities one at a time telescopes

\[
\rho_a-\rho_b=\sum_{m=1}^{4}\pm\,
 \frac{u_{p_m}}{\sinh(\pi u_{p_m})}\,G_m(\lambda),
\qquad G_m\ge 0,
\]

an **exact** four-term identity (verified pointwise to 1e-13).  Each term
is single-signed and exponentially localized transverse to one wall.
Hence:

* `ρ_a − ρ_b` is bounded on every wall approach (finite nonzero limits;
  sup over all pairs and `u ∈ [10^{-8},10^{-1}]` verified);
* off the walls the normalized difference decays as `exp(−π u_min)` in the
  smallest mixed separation (ray test, decay constant confirmed);
* the gauge-variation integrand `(ρ_a−ρ_b)K_{ab}X_{ba}` of SC236 §4 is
  therefore wall-finite and wall-tube-supported — the modular anomaly is
  asymptotically a **Weyl-wall term**.

## 4. Integrability thresholds (tube-adapted quadrature)

With the Weyl-invariant regulator `w_k = (|λ|²+1/2)^{-k}`:

| object | k=5 | k=6 |
|---|---|---|
| ∫ \|ρ_a−ρ_b\| w (degree 0) | converges (tail S^{-3}) | converges |
| ∫ (ρ_a−ρ_b) w | **= 0 exactly** (Weyl transitivity) | = 0 |
| ∫ (ρ_a−ρ_b)·(deg-2) w, swap-odd | **= 0 exactly** (s_ij parity) | = 0 |
| ∫ (ρ_a−ρ_b)·(deg-2) w, generic | converges (slow, tail S^{-1}) | converges (tail S^{-3}) |
| ∫ ρ_a·(deg-2) w (single channel) | **diverges linearly** | converges |

The m=5 threshold of SC234 therefore survives on all *difference*
(anomaly) moments through degree 2, while absolute degree-2 channel
moments need k=6.  A shrinking wall tube's k=5 measure scales linearly
with its width: no wall concentration, no atom.

## Verdict

SC236's half (α) is presentation-dependent: the `|u|^{-2}` never enters a
physically weighted bilinear — products of densities are polynomial at
walls (coth·tanh = 1), differences are finite and exponentially
wall-localized, and all regularized anomaly moments through degree 2 are
finite.  SC236's statements remain correct as written (the ratio and the
KMS continuation of a fixed matrix unit genuinely diverge); what changes
is their import: **the surviving content of the modular obstruction is the
finite, wall-supported gauge-variation cocycle (β)** — quantified and
cancelled on the committed field content in SC239.
