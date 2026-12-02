# Operator-level ESA + Feynman resolvent for the actual vacuum bundle operator — SC247

**Date:** 2026-07-15.  **Script:** `scripts/247_actual_operator_esa_feynman.py` (38/38 PASS).
**Status:** closes the remaining promotion item of the roadmap's four-point list
(SEVEN_SEVEN_NONPERTURBATIVE_ROADMAP §2): *"prove essential self-adjointness /
Feynman resolvent estimates for the actual squared operator, including its bundle
endomorphism"* — on the actual (unquotiented-fibre) vacuum operator, in the
semifinite category, with the sc.199 value lift promoted from per-mode/model level
to operator level on the vacuum sector.

## 1. Position in the arc

sc.213 (`prop:ultrastatic-compactified-Feynman`) proved ESA + the Feynman
resolvent bound for a **conditional** compact-resolvent spatial operator; sc.224
showed the actual fibre SL(4,ℝ)/SO(4) has no ordinary compact resolvent; sc.225
built the semifinite trace (scalar), sc.226 the physical four-channel spinor
Plancherel lift, sc.210/211/212 the actual counting laws. SC247 assembles these
into the operator-level statement for the actual bundle operator.

## 2. The operator

H_sp = L²(Σ³,S) ⊗ L²(F₀,S₉) ⊗ ℓ²(conf), with

    A = D_Σ² ⊗ 1 + 1 ⊗ D_F₀² + C + conformal block,
    P = ∂_t² ⊗ 1 + 1 ⊗ A     on L²(ℝ_t) ⊗ H_sp,

committed data: base S³/T* Dirac tower λ_k = k + 3/2 with total degeneracies
d_k = (k+2)m₀(k/2) + (k+1)m₀((k+1)/2) → (2,0,0,0,0,6,8),…; bounded Schur
endomorphism c_k² = α₀(λ₀²/λ_k²)² = O(k⁻⁴) (α₀ swept — sc.210 showed the form
factor shifts no poles); fibre spinor square with spectrum |λ|² + ½ and
four-channel density ρ_a; post-GHP positive conformal circle tower (L_conf swept
— a **named normalization decision**, not derived).

## 3. Theorem chain (analytic legs cited, quantitative legs verified 38/38)

**(i) ESA of the fibre square.** F₀ is homogeneous Riemannian, hence complete;
the Cl(9) principal symbol satisfies σ(ξ)² = |ξ|² exactly (verified on the 16-dim
spinor module) — unit propagation speed — so Chernoff's theorem gives essential
self-adjointness of D_F₀ **and all its powers** on C_c^∞.

**(ii) ESA of A.** Commuting sum of self-adjoint bounded-below operators on the
algebraic tensor product of cores (Reed–Simon VIII.33); the committed bundle
endomorphism is bounded (sup_k c_k² = α₀), so Kato–Rellich preserves ESA and the
floor: **A ≥ m² = 11/4 + α₀ > 0**.

**(iii) ESA of P.** sc.213's joint-spectral proof verbatim — it never used
compactness: ∂_t²⊗1 and 1⊗Ā have commuting spectral measures; the closure is the
multiplier a − ω² (independent finite-difference inversion confirms at O(h²));
deficiency criterion |a − ω² ∓ i| ≥ 1 exact.

**(iv) Feynman resolvent estimates.** ‖(P̄ − iε)⁻¹‖ ≤ 1/ε, sharp on shell
(verified ε = 1, 0.1, 0.01). NEW — the piece the compact case never needed: the
**weighted limiting-absorption bound, uniform over the spectrum**: per spectral
point a ≥ m², the Feynman kernel is i·e^{−i√a|t−t′|}/(2√a) (FFT cross-check
3.7×10⁻³ at finite ε; ε→0 linear rate uniform over the a-sweep), so

    ‖⟨t⟩⁻¹ (P_a − i0)⁻¹ ⟨t⟩⁻¹‖_HS = π/(2√a) ≤ π/(2m),

and the ε→0 Feynman inverse exists as a bounded map ⟨t⟩⁻¹L² → ⟨t⟩L² on the full
operator (Dereziński–Siemssen static framework, ultrastatic case).

**(v) Semifinite zeta density.** A is affiliated to N_sp = B(H_c) ⊗ N_{F,spin}
(sc.225/226 construction); every bounded spectral window has finite τ-measure
while N(a) diverges — τ-compact resolvent, no ordinary trace. Verified on the
actual data: counting exponent d log N/d log a → 13/2 (the committed M¹³ law;
invariant under the α₀/L_conf sweeps); fibre integrals carry the exact analytic
UV tail T_s with T_s(0) = B(9/2, s−5)/2 (Beta value, table consistency 2×10⁻⁶;
matching-radius drift 3×10⁻⁶); ζ_E(s) = C(s)·τ(Ā^{1/2−s}) converges for
Re s > 7 (K,J-stability 10⁻³ after Richardson), diverges at s → 7⁺. **Residue:**
the mode-sum zeta and the counting function describe the same spectral data
(Stieltjes cross-assembly, 0.27%/0.31% at s = 7.5/8.0), so the Weyl form gives
Res_{s=7} ζ_E = C(7)·(13/2)·C₁₃ (arithmetic), bracketed by the δ·ζ_E(7+δ) trend
(a full δ→0 extrapolation is blocked by the next pole at s = 6 — radius-1
Laurent series; noted honestly).

**(vi) OPERATOR-LEVEL VALUE LIFT: ζ_F(s) = i·ζ_E(s) for Re s > 7.** The proof
order is: rotation first at fixed ε, then ε → 0 on the rotated side.
- STEP A (exact rotation at every fixed ε > 0): I₋(ε) = i·I₊(ε), verified to
  1.8×10⁻¹¹ (scaled; the substitution ω = √a·x carries it to every a > 0 —
  confirmed directly at a = 27 to 10⁻¹⁰). ε-uniform validity = the branch points
  √(a − iε) never touch the rotation quadrants for any ε > 0 (verified over a
  6-decade ε sweep). Direct small-ε evaluation of the unrotated integral is the
  numerically ill-conditioned path (cancellation ε_mach·ε^{1−s}) and is exactly
  what the rotation avoids.
- STEP B (ε → 0, rotated side): the domination |(a+u²−iε)^{−s}| ≤ (a+u²)^{−s} is
  EXACT and ε-uniform (no envelope constant), the dominating function is
  dN-integrable for Re s > 7 (= the ζ_E sum), and the limit hits
  √π·Γ(s−½)/Γ(s)·a^{1/2−s} (closed-form error 0; linear-in-ε approach, ratio
  0.100 under a decade of ε).
- Fubini on a Schur block (rotated side): fibre-first = u-first to 10⁻¹¹.
- Assembly: per-mode constant/2π = C(s) exactly (10⁻¹⁷) ⟹ **ζ_F = i·ζ_E at
  operator level on the actual spectral data**. The J-grading assigns per-mode
  weights ±1 and commutes with the per-mode lemma, so the graded (relative)
  density inherits the identity.
- Tachyonic no-go retained: a < 0 gives phase e^{iπs} ≠ i (verified) — **(C) +
  GHP remain essential**.

**(vii) Off-vacuum affiliated subsector.** For committed channel-diagonal /
normalized-Weyl W (sc.229), on a 13-dim-Weyl truncated model with non-normal W:
the sc.202 form bound holds; P_s = P + sQ₁ + s²Q₀ is sectorial with
numerical-range angle O(s) (common Agmon ray) and uniform negative-ray resolvent
bounds; the relative resolvent difference singular values decay with the
13-dimensional exponent (slope −0.224 vs asymptotic −3/13 = −0.231) — the sc.234
thresholds p > 13/3 reproduced as operator estimates.

## 4. What this closes and what it does not

**Closed:** the roadmap §2 third bullet on the actual vacuum operator; the sc.216
transported-Wick hypotheses (fixed domain, fixed cut, uniform calculus) hold on
the vacuum + affiliated sector with the semifinite trace substituted; the sc.199
value lift — thm:seven-seven-vacuum-jtrace point (4) — is now a **proved contour
identity at operator level on the vacuum sector**, not a van den Dungen–Rennie
import. With sc.210 (counting law) and the density/trace/Mellin separation
already in place (sc.211/212/213 corrections), **all four bullets of the
roadmap's promotion list are now closed on the vacuum sector.**

**Not closed (walls unchanged, stated exactly):**
1. generic non-affiliated five-term coefficients (sc.228/229; the |u|⁻² wall
   re-verified, slope −2.002);
2. the absolute Π_∞ Lorentzian trace on the unquotiented (7,7) geometry
   (Q1/Q2 no-gos of sc.187 untouched);
3. the conformal state / L_conf normalization stays a named decision (sweep
   shows no pole/exponent sensitivity);
4. regulator variation beyond one loop (modular arc item, unchanged).

## 5. Ledger consequences

1. rem:conformal-index-correction promotion-input status: the ESA/Feynman-
   resolvent item moves from OPEN to CLOSED-on-vacuum-sector (SC247); the
   remaining operator-level residual is the non-affiliated absolute branch,
   which is a **wall**, not a promotion item.
2. prop:ultrastatic-compactified-Feynman: conditional compact-resolvent
   hypothesis upgraded — semifinite companion statement on the actual operator.
3. rem:offvacuum-sectorial-Feynman-boundary: scoped — uniform sectorial calculus
   supplied on the affiliated subsector; general non-affiliated family stays open.
4. sc.245's fermionic value-lift piece (phase = η, modulus = Euclidean) now sits
   on an operator-level vacuum foundation for the bosonic side.

## 6. Verification

`247_actual_operator_esa_feynman.py`, 38/38 PASS. Quadrature: four-channel
density code shared with SC246 (SC227 production scheme); counting via a fine
cumulative fibre interpolant (16001 nodes); zeta mode sums with the exact Beta
UV tail, chunked over ~10⁵ Schur×conformal blocks, K,J-Richardson; all
rotation/limit numerics scale-reduced to conditioning-safe regimes with the
ill-conditioned paths excluded by construction (as in the proof).
