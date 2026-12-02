# Closed-universe T* CMB transfer gate (v94)

**Gate 443 — 2026-08-04**
**Certificate:** `scripts/443_tstar_cmb_transfer_implementation.py` — **24/24 PASS**
**Consumes:** `TSTAR_EXACT_GLOBAL_CMB_KERNEL_GATE_v94.md` §14 (the named next
calculation), gates 434–435 (visibility inequality), the measured curvature
band (declared comparison input).
**Type:** deterministic certificate; declared cosmological comparison inputs;
SW-level transfer; no fits.

## 1. Executive verdict

**The global branch has NO observable CMB-topology content within the
measured curvature window — and this closes the CMB arc with a legitimate
hiding mechanism replacing the retracted inflation-washout argument.**

The structural key: on Σ = S³_R/T* the topology scale IS the curvature
radius, so χ*/R = √|Ω_K| · (χ*H₀/c) is fixed by measured curvature with no
inflation bookkeeping.  Results (declared background H₀ = 67.4,
Ω_m = 0.315, z* = 1090; χ* = 3.12 c/H₀ by exact quadrature):

| Quantity | Value | Consequence |
|---|---|---|
| χ*/R at central \|Ω_K\| = 0.0007 | 0.083 | far below every visibility threshold |
| χ*/R at 2σ closed bound \|Ω_K\| = 0.005 | 0.221 | still < π/6 = 0.524 |
| \|Ω_K\| required for matched circles | **0.028** | **excluded ≳ 5× by the measured band** |
| nearest-copy distance at the 2σ bound | 2.4 × (2χ*) | no self-intersection of the LSS |
| retired R₀ = 184 Mpc bookkeeping | needs \|Ω_K\| ≈ 583 | dead on curvature alone |

**Matched circles from S³/T* are geometrically impossible within measured
flatness.**  Consequently: (i) the global branch predicts no matched
circles — but as a *consequence of the measured Ω_K*, not of the framework;
(ii) any future matched-circle detection would EXCLUDE the global branch as
its source (it cannot produce circles at allowed curvature); (iii) the
branch is CMB-safe but also CMB-undetectable via circles.

## 2. SW-level discrete transfer (P4)

The §14 pipeline was implemented at Sachs–Wolfe level with exact unitary
SU(2) representation matrices (Sym^{2j}, binomial-weighted basis, unitarity
verified), exact T*-invariant projectors per level (ranks = Molien
coefficients, verified through N = 30 by two independent routes: character
sums over the exact 24-element census vs the committed Molien series
(1+t¹²)/((1−t⁶)(1−t⁸)); gate-439 anchors n=6, d=7 and n=8, d=9
reproduced), the image-kernel identity verified pointwise at every level,
and the cover-isotropic quotient C_ℓ assembled against the full-cover C_ℓ
at the same declared spectrum P(β) ∝ 1/(β(β²−1)), at the 2σ-bound
χ*/R = 0.221 with levels N ≤ 16.

Result: quotient/cover SW ratios (ℓ = 2..6) = 2.48, 2.05, 1.80, 1.65,
1.56.  The overall scale is degenerate with the primordial amplitude; the
residual SHAPE deviation satisfies |ln ratio| < 2× the per-ℓ cosmic
variance band at every ℓ (0.91 < 1.26 at ℓ=2, declining).  **No
detectable low-ℓ signature at SW level within measured curvature.**
Caveats declared: N ≤ 16 truncation (support beyond ℓ ≈ 4 incomplete);
SW only — Doppler/ISW, polarization, beam/mask/noise named out of scope
(they cannot alter the P2 geometry verdict).

## 3. State-freedom guard (P5)

N = 12 is the first level with multiplicity space c = 2; a non-scalar
positive state there changes the covariance — gate-440's cover-isotropic
conditionality reproduced downstream of the transfer.  Any future
likelihood must carry this freedom from n = 12 up.

## 4. Verdict table

| Object | Verdict |
|---|---|
| Matched-circle visibility of the global branch | **EXCLUDED by measured Ω_K** (needs \|Ω_K\| ≈ 0.028) |
| Low-ℓ SW signature within measured Ω_K | **below cosmic variance** (shape < 2CV per ℓ at truncation level) |
| Global branch CMB status | **safe and undetectable-by-circles; effectively CMB-silent at allowed curvature** |
| CMB route to selecting global vs local branch | **closed for the foreseeable data** (would require \|Ω_K\| ≳ 0.026, itself excluded) |
| Full likelihood (mask/noise/polarization) | OPEN but no longer decision-relevant: the geometry verdict caps what it could show |

**The topology arc (gates 434–443) is now RESTING:** Σ_cosm underived
(independent global datum), particle sector topology-independent (438),
transport postulate irreducible (441), realizations equivalent (442), and
the CMB cannot presently distinguish the branches (443).  The sharp
residual falsifier: a matched-circle detection, or a measured |Ω_K| ≳
0.026, would re-open the arc decisively.

## 5. Propagation — not executed

After author approval: predictions-ledger row 12 refinement (replace "open
computation" with this gate's quantified verdict), the §sec:cosmo-topology
restated-verdict item (2) pointer, and the gate-439/440 doc §14 discharge
note.  Next free script: 444.
