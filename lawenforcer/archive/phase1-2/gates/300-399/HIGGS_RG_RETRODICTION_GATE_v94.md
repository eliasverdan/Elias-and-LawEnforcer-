# A7 opening deliverable: the missing m_H script exists — and it locates the one real hole (v94)

**Gate 388 - 2026-07-30**
**Certificate:** `scripts/388_higgs_two_regime_rg_retrodiction.py` (7/7)
**Addresses:** audit avenue **A7** (precision-ladder rederivation), opening deliverable: the 2026-07-16 ledger's one real cited-verification-missing find ("NO committed script computes the m_H = 126 ± 2 two-loop retrodiction")
**Paper edit:** status bracket in `prop:higgs-mass`

---

## What was implemented

The two-regime chain of `prop:higgs-mass`, at clean one-loop with the
proposition's stated inputs (m_t = 172.69, α_s = 0.1180, Buttazzo-fit
boundary values at M_t; internal convention λ_std, paper λ = 2λ_std):
SM running m_t → M_KK; PS matching (g₄ = g₃, g₂L = g₂,
α₁⁻¹ = (3/5)α₄⁻¹ + (2/5)α₂R⁻¹); PS regime M_KK → Λ_det with the *displayed*
`eq:beta-lam-PS` content (b₀(SU4) = 0 ⟹ g₄ frozen at 0.664 ✓ the committed
value; b₀(SU2) = −22/3) and two declared y_t-coefficient sets.

## Verified

| item | result | committed target |
|---|---|---|
| SM-only λ(M_Pl) = 0 | **m_H = 135.0** | the "134 → 129 → 125.5" pattern's first entry ✓ |
| near-criticality crossing (m_H = 125.2) | μ₀ = 2×10⁸ GeV | the 1-loop window ✓ |
| SM-only λ(Λ_det) = 0 | 133.8 (1-loop) | `rem:higgs-two-scale`'s ≈130 after the −3…−4 GeV loop pattern ✓ |
| λ_paper(Λ_det) = +0.0176 | +2.3 GeV over λ = 0 | positive threshold, expected sign/size ✓ |
| committed pair (λ(M_KK) = −0.030 ∧ λ(Λ) = 0) | internally consistent at effective PS **ŷ_t = 0.66** | plausible continuation of y_t(M_KK) ≈ 0.6 ✓ |
| SM-leg retrodiction from the committed checkpoint alone | **m_H = 123.9** | inside the 1-vs-2-loop slop of the (two-loop-quoted) −0.030 checkpoint ✓ |

## The finding

With only the **displayed** terms of `eq:beta-lam-PS` and either natural
declared y_t set, λ(Λ_det) = 0 is **unreachable for any m_H ∈ [110, 160]**:
the gauge-quartic floor (12g₄⁴ + (9/4)(g₂L⁴+g₂R⁴)) dominates because both
declared sets run y_t too low in the PS regime. The proposition's "+⋯" —
in particular the PS-regime β_{y_t} — is **load-bearing**. The committed
chain is *coherent* (C1b: one effective ŷ_t makes both committed
checkpoints hold simultaneously), but not *reproducible from the text
alone*.

**The 07-16 exposure therefore reduces** from "no committed
implementation" to a single sharply-posed display obligation: the
PS-regime coefficient set (from `prop:b1-exact`'s content) must be
displayed. This is recorded in the proposition's new status bracket.

## A7 status after this gate

| leg | status |
|---|---|
| missing m_H script | **discharged at the implementable level** (this gate); residual = the PS coefficient display obligation |
| 126-vs-≈130 reconciliation (A28-family) | **verified as content-difference** — `rem:higgs-two-scale`'s account is numerically consistent (C3) |
| κ / V_CW-normalisation leg (Layer-B: `rem:vcw-exact-status`) | open — next A7 session |
| m_μ/m_e ladder re-derivation on the corrected assembly | open — next A7 session |
| two-loop PS implementation | open, blocked on the coefficient display |
