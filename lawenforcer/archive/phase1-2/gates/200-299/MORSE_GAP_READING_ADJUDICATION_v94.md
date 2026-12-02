# Morse-trace gap-reading adjudication — SC248

**Date:** 2026-07-15.  **Script:** `scripts/248_morse_gap_reading_adjudication.py` (16/16 PASS).
**Status:** adjudicates the SC246 reading band on `prop:higgs-morse-trace-threshold`;
the band [0.0176, 0.0217] collapses to **λ(Λ_PS) = 0.0176**, now with the depletion
coefficient **derived** by K-type selection rather than anchored by closure.

## 1. The question

The Morse-trace threshold Δλ_tr = (1/16π²)(1 − |ρ|²/4d)·log 189 uses |ρ|² = 5 under
the label "Harish–Chandra/**Dirac** gap". SC226 proved the physical Dirac-square gap
is ½ (Parthasarathy), so SC246 flagged two readings: (b1) gap 5 → 31/36 → λ = 0.0176;
(b2) gap ½ → 71/72 → λ = 0.0217.

## 2. The adjudication: the depletion gap is the K-type of the fluctuating field

The committed mechanism (script 60) takes the depletion from the short-time factor
e^(−gap·t)·t^(−d/2) of the **regularising fibre trace of the trace-mode determinant**.
Which trace regularises which determinant is fixed by the bundle the fluctuation
lives on:

1. **The trace mode is a K-singlet boson.** It is the conformal/Weyl scaling
   direction of the fibre metric — the trace part of Sym²(ℝ⁴) — which is a singlet
   under the isotropy group K = SO(4) (verified by explicit group action; the
   9-dim traceless complement moves, and the trace projector is a Schur block).
2. **A K-singlet field on F₀ = SL(4,ℝ)/SO(4) is analysed by the scalar spherical
   transform** — exactly the L²(F₀)^K Plancherel theorem of `app:plancherel-rigorous`
   that the committed proof cites, and that sc.225 certifies as scalar-spherical.
   The scalar Laplacian on the spherical principal series has spectrum |λ|² + |ρ_G|²
   with |ρ_G|² = 5. Hence gap = 5 and C_tr = 31/36 — **reading (b1) is derived**.
3. **The ½ belongs to the spinor bundle** (K-type S₉|M, four odd channels, sc.226) —
   the fermionic trace of the spectral action. Applying it to a bosonic K-singlet
   determinant is a category error. The SC227 gate ("no scalar value propagated to
   physical phenomenology") is scoped to spinor-bundle *moment* phenomenology (the
   f_k); it does not re-type the trace-mode determinant, whose own K-type is trivial.

## 3. Consequences

- The SC246 band [0.0176, 0.0217] **collapses to 0.0176**; branch (b2) closed.
- Upgrade: the depletion 31/36 was previously supported by the convention stress
  test ("the closure selects the depleted coefficient"); it is now **derived**
  independently by K-type selection, and the stress test (re-run with the spin-gap
  branch added: unit, double, harmonic, spin — all fail; only Witten 189 + 31/36
  closes) becomes a confirmation.
- **Naming erratum:** "Harish–Chandra/Dirac gap" → "scalar spherical gap (the trace
  mode is a K-singlet)". Propagated to the manuscript.

## 4. Honest scope

The depletion **mechanism** (short-time factor → subtraction gap/(4d), script 60)
is committed model-level input; SC248 derives the **gap selection** within that
mechanism, not the mechanism itself. The λ_SM+45(Λ_Morse) = −0.011 running input and
the Witten gap 189 are unchanged committed data.
