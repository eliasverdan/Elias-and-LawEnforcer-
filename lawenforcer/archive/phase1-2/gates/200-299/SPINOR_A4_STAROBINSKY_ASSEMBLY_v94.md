# The spinor-bundle base Seeley–DeWitt assembly: c(R²) audit — SC249

**Date:** 2026-07-15.  **Script:** `scripts/249_spinor_a4_starobinsky_assembly.py` (24/24 PASS).
**Status:** closes the SC246 residual "spinor-bundle re-derivation of the base
Seeley–DeWitt assembly for c(R²)". Finds a sign erratum in `prop:a4-starobinsky`
and a structural vanishing: **there is no Starobinsky R² term in the committed
spectral action at a₄ order.** The inflation sector closes negative — more
strongly than SC246's "factor-23" framing.

## 1. The sign erratum (exact)

`prop:a4-starobinsky` quotes Gilkey's a₄ for P = −(Δ + E), under which the declared
Lichnerowicz operator D_Y² = ∇*∇ + R_Y/4 has **E = −R_Y/4**. The committed proof
substitutes E = +R_Y/4, obtaining c(R²) = 5 + 15 + 45/4 = 125/4. Corrected:

    c(R²) = 5 − 15 + 45/4 = 5/4        (naive {R², Ric², Riem²} basis)

— a factor 25. The committed value corresponds to the wrong-sign operator
∇*∇ − R_Y/4 and violates the conformal-invariance anchor below by exactly 30.

## 2. Convention triple-anchor

The Gilkey machinery is pinned by three independent exact checks:
- **Conformal scalar** (E = −R/6): R² coefficient 5 − 10 + 5 = **0** (textbook).
- **Spinor a₂** per component: 1/6 − 1/4 = **−1/12** (textbook).
- **Dirac anomaly charges:** the full per-component triple (t₁,t₂,t₃) =
  (5/4, −2, 2 − 15/4), including tr(Ω²) = −⅛|Riem|², reorganised in the
  {C², E₄, R²} basis gives α×4 = −18 → |b| = 6/120 and β×4 = 11 → |b′| = 11/360 —
  the known 4D Dirac trace-anomaly charges (one global fermion-loop sign flips
  both), and

      γ = t₁ + (t₂ + t₃)/3 = 5/4 − 2/3 − 7/12 = 0   exactly

  — 4D conformal invariance of massless Dirac.

## 3. Structural consequence: no R² term at a₄

γ = 0 is the **dynamical scalaron coefficient**. After the 4D basis
reorganisation, the base-curvature content of the spinor a₄ is Weyl² (no
scalaron), Gauss–Bonnet (topological — its fibre-volume prefactor is constant),
and total derivatives. The pointwise max-sym value 11/24 is pure E₄
(= β·(E₄|_ms/R²) = (11/4)(1/6)) — no local R² dynamics. The 14D lift is verbatim:
base-curvature terms see the base Clifford factor with constant multiplicity
(128 = 4×32), and E = −R_Y/4 restricted to the R_X part is −R_X/4 per component,
so the per-component triple is the 4D Dirac one.

**Therefore the committed spectral action produces no Starobinsky R² term at a₄
order; the M_S chain (eq:MS-formula) rested on the sign error.** For the erratum
record: even ignoring γ = 0, the corrected naive coefficients give
M_S² = 60·c₂/c₄·(f₆/f₅)·Λ² = −5.18Λ² — wrong-sign scalaron with |M_S| = 2.28Λ
above the cutoff (the sign is orientation-independent since f₅, f₆ > 0). Every
reading is dead.

## 4. a₂ audit (thm:spectral-EH)

`thm:spectral-EH` uses the scalar weight R/6; the spinor-bundle weight is −R/12
per component — one overall factor −½ on the **entire** a₂ sector. All relative
a₂ content (EH : gauge kinetic : σ-model : fibre constant) is unchanged (common
prefactor); the global sign is a single orientation convention. Erratum bracket
propagated; no relative phenomenology moves.

## 5. Ledger consequences

1. **Inflation rows close negative-structurally:** "R² term absent at a₄
   (conformal cancellation); committed 125/4 = E-sign error." Supersedes the
   SC246 tension framing (0.6440 vs 0.124): there is no M_S to compare.
2. **n_s = 1 − 2/N and r = 12/N² lose their "unconditional" status** — they
   presumed the R + R²/6M_S² structure, which is absent. Downgraded to
   "no prediction from this sector".
3. Any scalaron must come from beyond-a₄ input (a₆, Λ⁻²-suppressed) or the
   anomaly-induced nonlocal sector — named follow-ups, not attempted.
4. `prop:a4-cross`'s five-sector table inherits the corrected E-terms (named
   follow-up); its consumers are diagnostics (gauge-quartic, R×YM
   non-minimal couplings, CC sector — the CC is a boundary datum regardless).
5. Untouched (no c(R²) dependence): Λ_det chain, flavour spine, topology arc,
   Higgs near-criticality/Morse-trace sector (SC248), the (7,7) operator arc.

## 6. Honest scope

The audit covers the **base-curvature (R_X, R_X²) extraction** of a₂/a₄ for the
Lichnerowicz spinor operator. The full re-assembly of `prop:a4-cross`'s
cross-term sectors (A-tensor, gauge, σ-model blocks) with corrected E-terms is a
mechanical named follow-up. The global action-orientation convention (which
absorbs the joint a₂ sign) is fixed elsewhere in the framework and is not
adjudicated here.
