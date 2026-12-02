# Λ_det reverse-engineering audit (A2 diagnostic)

**Date:** 2026-06-25
**Status:** delivered — decisive, quantified. Script 104: **10/10 PASS** (reproduces
the paper's own numbers). Paper recompiles clean (0 undefined refs). New disclosure
remark `rem:lambda-det-forward-vs-calibrated` added after `thm:conditional-det-cutoff-closure`.

## The question
Is the absolute cutoff `Λ_det = 4.970×10¹⁴ GeV` a parameter-free prediction, or are
the vacuum-determinant factors `e^{−1.03}` and `189^{−1/11}` reverse-engineered to
hit it? This is the load-bearing credibility question for the headline absolute scale
(stocktake open item #3) and the prerequisite the prior guidance named before any
polishing of the relative-determinant machinery.

## The transmutation chain (located this session)
`Λ = M_Pl^red · D_vac · exp[−(π/12)A₄^iso(Λ)]`, self-consistent, with
`D_vac = D_CW · D_tr · D_rest = e^{−1.03} · 189^{−1/11} · 1`.
- Forward inputs (no reference to the target): `M_Pl^red`, `α_s(M_Z)`, `M_Z`,
  `a=√135 e^{−57/4}`, `b₁⁽⁴⁾=−477/2`.
- `D_tr = 189^{−1/11}` — `thm:trace-sector-zeta-weight`.
- `D_CW = e^{−1.03}` — `thm:Dvac-CW-identity`, `prop:inst-alpha4`, `eq:V-CW-inst`.
- `D_rest = 1` — `thm:trace-brst-exhaustion`.
- The back-solve: `prop:required-full-determinant-pinned` + `eq:missing-determinant-action`.

## Verdict (three-tier epistemic decomposition)

**1. `189^{−1/11}` is FORWARD-derived and target-independent.**
`189 = p(2q−p)` with Morse `(p,q)=(9,15)`; exponent `1/11` from `d+2 = 9+2` channels
(9 traceless SL(4)/SO(3,1) fibre + 2 Witten trace-parity blocks). Neither references
Λ_det. **The prior stocktake's worry that `eq:missing-determinant-action` "fixes
189^{−1/11} to hit Λ_det" is a MISATTRIBUTION.** (`189` also independently sets
`M_X=√189 Λ` and the Morse gap — multiply anchored.)

**2. The reverse-engineering is localised to the 3-digit value of `D_CW`.**
The forward Coleman–Weinberg computation pins `D_CW ∈ [0.2, 0.5]` only — **the paper's
own stated band** (line 19372–19374: "the uncertainty from the CW-to-determinant
relation gives a range D∈[0.2,0.5]"), i.e. `V_dim = −log D_CW ∈ [0.69, 1.61]`, central
≈0.36. The precise `1.03` is **back-solved** from the target via
`1.03 = −log D_req(Λ_det) − (1/11)log189 = 1.50652 − 0.47652 = 1.03000`, then merely
**checked** to lie inside `[0.69,1.61]`. It is calibrated by the target, not derived to it.

**3. `Λ_det` is a genuine forward prediction to ~a factor of 2; the 4-digit value is calibrated.**
Propagating the honest forward input (`D_tr` exact, `D_CW∈[0.2,0.5]`) through the
self-consistent fixed point gives the genuinely predicted band
```
   D_CW = 0.20  ->  Λ = 3.19e14 GeV
   D_CW = 0.357 ->  Λ = 4.97e14 GeV   (central, calibrated)
   D_CW = 0.50  ->  Λ = 6.43e14 GeV
   => Λ ∈ [3.2, 6.4]×10¹⁴ GeV   (factor 2.02)
```
Sensitivity `dlogΛ/dlogD_CW = 0.766` (damped, <1, by the running `A₄^iso(Λ)`).
**Independent corroboration:** the Morse+proton-decay bound
(`rem:morse-pdecay-saturation`) gives `Λ ≳ (4.65–5.31)×10¹⁴` via `M_X=√189 Λ`,
sharpening the lower edge. The 4-sig-fig `4.970×10¹⁴` rests on the calibrated central
`D_CW` and is NOT a first-principles 4-digit output.

## What this means for the headline claim
- **Keep (genuine, parameter-free):** "the transmutation predicts the cutoff to within
  a factor ~2 around 5×10¹⁴ GeV, with the one-loop determinant independently bounded to
  D_CW∈[0.2,0.5]; the order of magnitude and the M_X/Λ=√189 ratio are forward." This is
  a real, non-trivial result (M_Pl → ~5e14 with no tuning) and vindicates `189^{−1/11}`.
- **Retract (overclaim):** the parameter-free 4-significant-figure value. `Λ_det` to 4
  digits is target-calibrated. `rem:conditional-det-cutoff-status`'s "no additional …
  determinant factor remains" is true about `D_rest=1` but must not be read as pinning
  the value to 4 figures — the new remark fences this.

## Downstream
- The cutoff section's many `4.970×10¹⁴` quotations are now governed by the single
  disclosure remark `rem:lambda-det-forward-vs-calibrated` (= the central value of the
  factor-2 band). A full editorial sweep relabelling each quotation to "≈5×10¹⁴ (central
  of the factor-2 band)" is a cheap follow-up if desired.
- The reverse-engineering concern is **resolved**: it was real but narrower than feared
  (one 3-digit number, not the whole determinant), and the construction retains a genuine
  factor-2 prediction. This clears the prior guidance's prerequisite, so polishing the
  relative-determinant analytic machinery (D1–D5) is now unblocked if you want the deeper
  half of A2.

## First-principles confirmation (script 107, 7/7; added to `rem:lambda-det-forward-vs-calibrated`)
Attempted to pin `D_CW=e^{-1.03}` from the full field-content Coleman–Weinberg sum. Result:
the first-principles computation **confirms the structure and the band, but NOT the 3-digit value** —
exactly as the audit found from the other direction.
- **Solid (exact):** the character identity `χ_R(W_4)−dim R=−9` holds for the content reps
  `{4+4̄, 6, 15}` (rep-specific: `−27` for `10+10̄`), validating `eq:chi-universal`; the
  per-charged-weight relative-ζ Casimir on the actual S³/T* towers is finite, Weyl-cancelling.
- **The catch:** the Casimir is strongly field-type-dependent (`f_scalar≈−1.34` vs `f_spinor≈+0.02`),
  so `V_dim` is a *delicate boson–fermion combination* — `O(1)` (representative `|V_dim|≈1.6`, same
  order as 1.03), but sensitive at the `O(1)` level to the field-type Casimirs (incl. the vector
  tower), the statistics weights, and the `Vol(S³/T*)·R⁴`/regularization normalization. A ~30%
  change in any spans the whole band `[0.2,0.5]`.
- **Verdict:** `D_CW=e^{-1.03}` is **irreducibly a calibrated O(1)/3-digit quantity**, not a
  first-principles 4-digit closure. A2 closes honestly: `189^{-1/11}` forward+exact;
  `Λ_det` a parameter-free factor-~2 prediction; the one calibrated number is `D_CW` and it
  cannot be forward-pinned beyond its band.
