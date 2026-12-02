> # PARTLY STALE — the tension framing is SUPERSEDED by SC249
> **Withdrawn:** the SC246 tension framing (0.6440 vs 0.124). SC249 found the
> committed `c(R²) = 125/4` to be an E-sign error and showed there is no `M_S`
> to compare, so the tension does not exist as posed. **Stands:** the
> interacting four-channel heat calculus assembled here, 36/36, and the
> near-CMB match closing definitively dead. **Successor:**
> `SPINOR_A4_STAROBINSKY_ASSEMBLY_v94.md`.

# The interacting four-channel quartic assembly — SC246

**Date:** 2026-07-15.  **Script:** `scripts/246_interacting_quartic_channel_assembly.py` (36/36 PASS).
**Status:** closes the "interacting four-channel heat calculus" question left open by SC227's
retraction corollary (`cor:physical-spinor-moment-retraction`); settles the reopened
Higgs-quartic and inflation rows of the prediction ledger.

## 1. Question

SC227 retracted the scalar-spherical chain
`f6/f5 = 0.0855 → κ = π²(f6/f5) = 0.844 → λ_PS = κ/48 = 0.0176`,
`M_S/Λ = √((8/25)(f6/f5)) = 0.165`, and withheld the literal spin substitution
(`1.2961 → 12.79 → 0.2665 → 0.6440`) *pending the interacting four-channel heat
calculus* — the possibility that the channel structure of the physical insertions
(which mix the four odd M-characters, SC228) could restore a small quartic. The
channel calculus now exists: SC228 (K₄ transition graph, trace-compatible crossed
product), SC229 (affiliation: diagonal + normalized-Weyl transitions only), SC238
(exact wall identity `f_o(u)·f_e(u) = u²/4`, closed forms for the geometric-mean
transition weights). SC246 assembles the interacting quartic in that calculus.

## 2. One-loop channel rigidity (the escape hatch closes)

The vacuum heat operator is **channel-diagonal** (the four-channel decomposition
of `eq:spinor-semifinite-trace` diagonalizes it). Hence for **every** fibre-constant
insertion X — arbitrary channel structure, including all five committed off-vacuum
terms distributed over the K₄ edges — the one-loop trace is

    Tr(X e^{−t·vac}) = Σ_a X_aa · [ρ_a-weighted heat density],

weighting only the four **diagonal** densities. The Weyl group S₄ permutes the four
channels transitively and the Plancherel measure is Weyl-invariant, so the four
diagonal moment families are **equal**. Therefore the one-loop interacting Mellin
ratio is **insertion-independent**:

    f6/f5 |_(interacting, one loop) = f6/f5 |_spin = 1.29606(10).

Verified: the four channel angular traces agree to 3×10⁻¹⁶; the Weyl-symmetrized
diagonal profile reproduces the full SC227 spin ratio exactly (`1.2960579747` at
R = 80, production grid 64×128 angular / 640 radial; `spin_density = 16 ×
symmetrized-diagonal` is a pointwise identity). No interacting channel assembly
can change the one-loop ratio. **The channel-algebra escape hatch left open by
SC227 is closed.**

## 3. The transition (edge) moment family

Bilinears of affiliated normalized-Weyl transitions weight the geometric mean,
computable in closed form from SC238:

    (ρ_a ρ_b)^{1/2} = f_o(u_ab) · f_e(u_cd) · Π_(4 mixed pairs) |u|/2   (exact),

verified pointwise against the direct product to 1.0×10⁻¹⁵ on all six edges. All
six edges are Weyl-equivalent (transitive S₄ action on the edges of K₄). Reduced
moments (same normalization as SC227, gap 1/2, single edge):

    f5_edge = 1.14286×10⁻¹,  f6_edge = 1.28280×10⁻¹,  f6/f5|_edge = 1.12244(2)
    (R-stability spread 1.3×10⁻⁵ over R = 30/50/80)

Same order as the diagonal family. By the mediant inequality, **every** convex
channel weighting (any mixture of diagonal and transition content) produces a
ratio inside

    [1.12244, 1.29606].

## 4. Route (a) verdict: the first-principles Plancherel quartic is dead

With the committed structure λ_PS = π²(f6/f5)/48 (route (a), `verify_kappa_first_principles.py`
T8/T10; the companion CutoffSpectralNote is not in-repo — flagged):

    λ_PS (one loop, unique)      = 0.26649
    λ_PS (full channel family)   = [0.23079, 0.26649]

against the near-criticality window |λ(Λ)| ≲ 0.02: **excluded by a factor 11.5 at
the family minimum**, robust to a factor-3 uncertainty on C_hk = π². Rescue
requirements computed on the physical (coth-enhanced) density shape:

- required effective gap g* = 5.51 — exceeds every committed gap (physical
  Parthasarathy 1/2; scalar benchmark 5);
- even at the retracted scalar gap 5, the physical shape gives 0.1078 > 0.0973
  (window boundary);
- the scalar control (gap 5 + all-tanh shape) reproduces 0.08539 and passes.

**Conclusion: the old closure was an artifact of the scalar-spherical benchmark —
it required BOTH the scalar gap 5 AND the tanh-suppressed shape; the physical
channels have gap 1/2 and three coth factors, and each substitution alone already
breaks the closure. The first-principles Plancherel quartic route is DEAD on
committed physical data** (SC227's "not promoted" upgraded to a definitive
negative on the committed sector).

## 5. Route (b) audit: the Morse-trace threshold carries a gap-reading ambiguity

`prop:higgs-morse-trace-threshold` uses `Δλ_tr = (1/16π²)(1 − |ρ|²/4d)·log 189`
with `|ρ|² = 5` labelled "the Harish–Chandra/**Dirac** gap". SC226 proved the
physical Dirac-square gap is `|λ|² + 1/2`; the constant 5 is `|ρ_G|²` — the
**scalar** Laplacian gap / group half-sum constant. Two readings:

- **(b1) group-constant reading** (|ρ|² is the sl(4,ℝ) invariant, 5 regardless of
  bundle): `31/36 · log 189/16π² = 0.0285835076`, λ = −0.011 + 0.0286 = **0.0176**
  (committed value reproduced) — but the label "Dirac gap" is then a misnomer
  (prose erratum).
- **(b2) spectral-gap reading** (the constant is the fibre operator's zero-point,
  → 1/2 on the physical channels): `71/72 · log 189/16π² = 0.0327327`,
  λ = **0.0217** (+23%).

Both readings remain near-criticality-compatible at the 0.02–0.03 level, so route
(b) survives — but as a **band [0.0176, 0.0217]**, and the previous coincidence of
routes (a) and (b) at 0.0176 is identified as scalar-benchmark luck (route (a) on
physical data sits at 0.2665, nowhere near route (b)). Adjudicating the reading
requires re-deriving the trace-mode ζ-determinant with the spinor heat kernel —
**named follow-up, not performed here**.

## 6. Inflation

The same rigidity fixes `M_S/Λ = √((8/25)·f6/f5)` at one loop:

    M_S/Λ (unique one-loop)  = 0.64400
    M_S/Λ (edge family)      = 0.59932
    M_S/Λ (required by A_s)  = 0.12394   (f6/f5 ≈ 0.048)

The CMB amplitude requires f6/f5 a factor **23.4** below the smallest committed
channel value (mass tension 5.2×): **the near-CMB Starobinsky match is
definitively dead on committed data.** The structural predictions n_s = 1 − 2/N ≈
0.964 and r = 12/N² ≈ 0.004 carry no moment dependence and stand. Scope note: the
8/25 factor inherits the scalar-route base coefficient c(R²) = 125/4; a
spinor-bundle re-derivation of the base Seeley–DeWitt assembly is flagged as a
residual (it cannot move the factor-23 conclusion by O(1) adjustments).

## 7. Ledger consequences

1. Prediction-table rows "λ(Λ_PS)" and "M_S/A_s": *"interacting spin trace open"*
   → **closed negative** (one-loop rigid; transition family bounds higher
   corrections at the same order).
2. λ(Λ_PS) headline: route (a) retired permanently; surviving content = SM
   near-criticality diagnostic + route (b) Morse band [0.0176, 0.0217] with the
   gap-reading ambiguity flagged.
3. Inflation: near-CMB match retired permanently; n_s, r retained.
4. Errata/prose: "Harish–Chandra/Dirac gap" in `prop:higgs-morse-trace-threshold`
   (misnomer under reading (b1)); support-channel M_eff diagnostic inherits the
   physical M_S (reopened row stays reopened, now with the physical value).
5. Named follow-ups: (i) trace-mode determinant with spinor heat kernel (fixes the
   route-(b) reading); (ii) spinor-bundle base Seeley–DeWitt assembly for c(R²).

## 8. Verification

`246_interacting_quartic_channel_assembly.py`, 36/36 PASS: exact SC238 identities
(1×10⁻¹⁵), Weyl equalities, SC227 reproduction (f5/f6/f7 to production
tolerances), R-stability (≤3.4×10⁻⁵), rigidity (diag ≡ spin to 10⁻¹²; channel-0
anisotropy budget 2×10⁻⁵), mediant interval, exclusion + robustness, g*
bisection, route-(b) arithmetic (exact), inflation factors, manuscript-presence
checks. Quadrature: SC227 production scheme verbatim (Gauss–Legendre 64×128
angular, 640 radial, matched degree-six UV tail, R = 30/50/80).
