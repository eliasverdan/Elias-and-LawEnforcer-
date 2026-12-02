# The "45-sector Yukawa display" item, resolved by refutation: no such invariant exists, the sign is wrong anyway, and m_H's residual re-localises to the scalar-sector matching (v94)

**Gate 398 - 2026-07-31**
**Certificate:** `scripts/398_45_sector_yukawa_display.py` (11/11; exact Haar-character arithmetic + exact rationals)
**Addresses:** audit T4 — m_H's sole residual after gates 388/389 ("display the 45-sector Yukawa coefficients")
**Monolith:** prop:higgs-mass status bracket updated in place; rebuilt **433 pp / 0 undefined**; backup `.bak_20260731_pre_398.tex`

---

## The item

Gate 388 found the displayed terms of `eq:beta-lam-PS` cannot connect
the committed pair (λ(Λ) = 0, λ(M_KK) = −0.030); gate 389 sized the
deficit (δ ≈ 0.7) and noted it matches a 2×**45**-sector Yukawa trace
at ŷ₄₅ ≈ 0.6 — "the '+⋯' plausibly denotes the 45-sector Yukawa
terms", making their display the residual reproducibility item.

## The resolution: a triple refutation

1. **No invariant exists** (S1, exhaustive and exact). Scanning every
   fermion-bilinear × scalar combination of the committed
   renormalizable content — fermions 3×16 ⊕ 2×45 (prop:b1-exact's
   content, whose b₁ coefficients −433/3 and −477/2 are recomputed
   exactly as an anchor), scalars Φ(1,2,2), H₁₅(15,2,2), χ ∈ 16 —
   via exact SU(4) Haar-character integrals (uniform-torus quadrature,
   exact for the bounded trig bandwidth; anchored on 4⊗4̄ = 1⊕15,
   6⊗6, 15⊗15⊗15 = 2 singlets): the **only** Φ/H₁₅ Yukawas are the
   committed 16·16·Φ (y_t) and 16·16·H₁₅ (Georgi–Jarlskog) blocks.
   **No 45-45-Φ, 45-45-H₁₅, 16-45-Φ, or 16-45-H₁₅ invariant exists**
   — the SU(2)_L×SU(2)_R doublet parity and the SU(4) singlet channels
   close simultaneously only on the 16–16 bilinear. The 45-fermions
   couple only through χ-mediator Yukawas (6 patterns found), which do
   not feed β_λ(Φ) at one loop. There is nothing to display.
2. **The sign is wrong anyway** (S2a2). Reproducing the deficit at the
   declared inputs (ŷ_t = 0.66, g₄ = 0.58): the required additional
   (16π²)β-term is **B ≈ +0.93, positive in the upward MV
   convention** (gate 389's "negative source" was the downward-flow
   phrasing). A Yukawa trace −cŷ⁴ contributes *negatively* — pushing
   λ(M_KK) away from the committed −0.030. Even if the invariant
   existed, it would move the chain the wrong way.
3. **The magnitude fails too** (S2b): the committed H₁₅/GJ Yukawa is
   bottom-scale; its quartic trace is ~10⁵ short.

## The re-localisation

The right-sign closures are **scalar-sector**:
- a heavy-doublet threshold Δλ = −|Z₆|² at the M_KK matching (the
  standard two-doublet decoupling form) with **|Z₆| ≈ 0.24** closes
  the committed pair exactly — an O(0.1) dimensionless mixing, natural;
- the pure-g₄ closure would need g₄* ≈ 1.2, far outside the committed
  g_PS ≈ 0.58 — ruled out (S2d).

m_H's ownership status (gate 389) is unchanged; its residual is
re-posed from "display the 45-sector coefficients" (impossible — none
exist) to **"derive the heavy-doublet mixing |Z₆| from the committed
scalar potential"** — a sharply-posed scalar-sector matching item.

## Files

- `scripts/398_45_sector_yukawa_display.py` (new, 11/11)
- monolith: the prop:higgs-mass status bracket's final clause replaced
  by the resolution (refutation + sign dictionary + |Z₆| closure);
  433 pp, 0 undefined.
