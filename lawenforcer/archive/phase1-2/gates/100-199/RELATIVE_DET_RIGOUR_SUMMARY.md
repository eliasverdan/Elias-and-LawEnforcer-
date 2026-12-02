# Relative ζ-determinant rigour (A2, deeper half — the D1–D5 analytic backbone)

> **Physical interpretation (SC260):** diagonalizing the Morse operator and
> constructing its relative determinant establishes auxiliary spectral data.
> It does not, without a unitary heavy sector and a derived heavy--light
> Hessian, fix a Wilson coefficient of the reduced Lorentzian EFT.  In
> particular \(D_{\rm tr}=189^{-1/11}\) is retained as a conditional spectral
> normalization rather than a matched physical threshold or absolute-scale
> input.

**Date:** 2026-06-25
**Status:** delivered. Script 105: **13/13 PASS** (~20-digit, exact ground truth).
Paper recompiles clean (354 pp, 0 undefined refs). New `lem:relative-zeta-regularity-explicit`
+ `rem:relative-vs-absolute-zeta` after `lem:relative-heat-zeta-admissible`.

## What was open
The absolute-cutoff stack rests on the relative/subtracted determinant
`det_{ζ,rel}` (`def:relative-det-heat-trace-criterion` D1–D5;
`lem:relative-heat-zeta-admissible`; `thm:lorentzian-causal-relative-determinant-measure`).
The load-bearing analytic facts — trace-class heat-trace *difference* while each
absolute trace diverges; `O(t^δ)` remainder after the fixed counterterm subtraction;
**regularity of `ζ_rel(s)` at `s=0`** so `−log Sdet = ζ_rel'(0)` is finite;
scheme/regulator independence — were *stated* and proved at the standard
parametrix-sketch level, never made mechanistically explicit and never numerically verified.

## What I added

**1. Sharpened lemma `lem:relative-zeta-regularity-explicit`** (full proof). Under the
already-established hypotheses (same principal + APS boundary symbol; lower-order
difference → Duhamel trace-class; matching symbols → negative-exponent heat
coefficients cancel → `Θ_rel(t)=c_0+O(t^δ)`; post-quotient gap → exp decay):
- `ζ_rel(s)=Γ(s)^{-1}∫₀^∞ t^{s-1}Θ_rel dt` continues to `Re s>−δ`, **regular at s=0**,
  `ζ_rel(0)=c_0`, via the explicit Mellin mechanism `M(s)=c_0/s+H(s)+G(s)` and
  `1/Γ(s)=s+γs²+…`;
- closed value formula `ζ_rel'(0)=γ·c_0 + ∫₀¹(Θ_rel−c_0)/t dt + ∫₁^∞ Θ_rel/t dt`;
- **scheme stability**: over-subtracting convergent local terms and restoring their
  analytic Mellin contributions leaves `ζ_rel'(0)` identically unchanged ⇒ `|Sdet_{ζ,rel}|`
  is counterterm-scheme-independent.

**2. `rem:relative-vs-absolute-zeta`**: the cancellation is *why* the relative object is
robust where the absolute one fails — each absolute trace diverges (`t^{−n/2}`) and in
`(7,7)` doesn't exist at all (`rem:krein-scope`), but the difference is trace-class with a
finite `t→0` limit, so `ζ_rel` is regular at `s=0` with no indefinite-signature absolute
trace. This is exactly why the cutoff stack is built on `Sdet_{ζ,rel}`.

## Verification — `scripts/105_relative_zeta_determinant_rigour.py` (13/13)
Two solvable models with **exact closed-form ground truth**, where the ABSOLUTE
determinant needs nontrivial continuation but the RELATIVE one is elementary:
- **Model A** (shift spectrum, mult 1; Hurwitz): `det_{ζ,rel}=Γ(α)/Γ(β)`. Verified:
  absolute trace diverges `~1/t`; relative trace-class (sum = closed form); bounded `t→0`
  → `α−β`; exp decay; **three methods agree to >12 digits** (spectral Hurwitz continuation,
  Mellin-with-subtraction formula, closed form); scheme independence (order-0 vs order-2
  subtraction identical).
- **Model B** (mult = eigenvalue; absolute `~1/t²`): regularity at `s=0` with `q0=ζ_H(−1)`
  value; Mellin det = spectral-continuation det `0.70155114` (exact). Small-`t` handled with
  an `expm1`-stable form + a sympy-exact series on `[0,δ]`.

## Scope / honesty
- This verifies the **analytic machinery** of `det_{ζ,rel}` (existence, regularity,
  well-definedness, scheme-independence of the modulus) on models carrying the same
  symbol-matching/gap structure the paper invokes. It does **not** by itself prove the
  metric-bundle Hessian satisfies the hypotheses — that is `prop:actual-det-admissibility`
  / `thm:actual-relative-det-trace-gluing` (already in the paper, accepting the compact K3
  spin^c index input). The contribution is to make the previously-sketched continuation
  **explicit, quantitative, and numerically airtight**.
- Combined with this session's earlier results: the (7,7)→(13,1) bridge gives the trace a
  Layer-B foundation at the vacuum; the Λ_det audit localises the only calibration to the
  3-digit `D_CW`; and now the relative-determinant backbone — the actual escape underwriting
  `Λ_det` — is rigorous on solvable models with exact ground truth.

## Lift to the actual def:Dvac-W4 operator — DONE (script 106, 15/15; `rem:dvac-w4-numeric`)
The model verification is now lifted to the actual operators entering `D_vac=D_CW·D_tr·D_rest`:
- **Trace block (EXACT):** diagonalising the actual Morse Witten–Laplacian `H_-=-∂_u²+V'²-V''`
  for `V(u)=Ae^{9u}-15u` reproduces the SUSY zero mode, the first non-zero level = the Witten
  gap `E_1=p(2q-p)=189` (mechanism confirmed on tractable `(p,q)`, then physical `(9,15)→189.01`),
  the SUSY pairing (`min spec H_+ = E_1`), and the harmonic scale `V''(u_0)=pq=135`. The
  11-channel assembly then gives `D_tr=189^{-1/11}` **from the actual spectrum** — `189` is now a
  diagonalized eigenvalue, not an asserted number.
- **Wilson/CW block (FRAMEWORK):** on the actual S³/T* KK tower with the `W_4=diag(ω,ω,ω,1)`
  holonomy, the leading `t^{-3/2}` Weyl term cancels between twisted/untwisted (matching principal
  symbol; `c₋₃/₂≈−0.0007` vs `c₋₁≈−0.985`), the relative heat trace is trace-class while the
  absolute tower diverges (`~t^{-3/2}`), and after the local counterterm subtraction (a genuine
  `t^{-1}` divergence — the full D5 case, not just a constant) `ζ_rel` is regular at `s=0` with a
  finite `D_CW`. I.e. `lem:relative-zeta-regularity-explicit` **applies to the actual Wilson
  operator**. The central `e^{-1.03}` remains the paper's full field-content CW sum (band [0.2,0.5]).
- **Assembly:** `D_vac=D_CW·D_tr·1` with the verified `D_tr` reproduces `Λ_det` at the calibrated
  central `D_CW`, inside the factor-2 forward band (script 104).

## Follow-ups (not done)
- Full field-content CW sum to pin `D_CW`'s central value within [0.2,0.5] from first principles
  (matter 6×(4+4̄)+2×15+8×6 + gauge + ghosts, Bernoulli sums at θ=2π/3) — would tighten the
  3-digit `1.03`, the one calibrated number.
- The editorial Λ_det sweep was completed (separate session).
