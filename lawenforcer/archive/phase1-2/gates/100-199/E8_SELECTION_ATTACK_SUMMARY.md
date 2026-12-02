# E8-enhancement selection — attack outcome

> **SUPERSEDED / RESOLVED (2026-06-28/29).** This 2026-06-24 summary concluded the no-mixing /
> E8-singularity placement was "the hardest residual — do not claim derived." That status is now
> settled: the placement is **certified the unique** configuration consistent with observed `SU(3)` +
> 3 generations (`scripts/148`, `INPUT3_COLOUR_E8_LOCUS_v94.md`), the energetic non-selection is a
> clean static+dynamical no-go (`scripts/149`), and the once-"imported" K3 spin^c index theorem is
> reduced to standard index theory on the same lattice (`scripts/151`,
> `K3_INDEX_IMPORT_REDUCTION_v94.md`). Read the two companions for the current position; the analysis
> below remains accurate as the historical machinery (E6-cap selection, determinant sign sc.100/101).

**Date:** 2026-06-24
**Status:** framing CORRECTED, actual mechanism VERIFIED, and a conditional
determinant-dynamical UPGRADE delivered. Not fully closed — the no-mixing input
remains. Paper compiles clean (347 pp). (Workflow `wf_b19be9a8`: machinery + 1 of 4
lit agents completed before a session limit; enough to settle the question.)

## The framing was wrong (important correction)
I initially expected the saddle to select **E8 by maximal enhancement** (the
benefit/cost ratio `|Δ|/A_grav` peaks at E8). The machinery extraction shows that is
**not** what the program does:
- The selection functional is the static APS/Feynman spectral-action determinant
  `S = Σ Λ^{14−k} f a_k − log|det_rel D_BV| + Θ_APS` (an infimum).
- E8 is **not** a dynamically-chosen cap — it's the fixed K3-lattice summand `E8(−1)`.
  The **cap is E6**, selected among the *order-3* caps (A2, A5, E6).
- Two literature facts confirm E8-maximal is the *wrong* target: the gravitational BPS
  action `12π²(r−η)` **increases** with rank, and the static bosonic Coleman–Weinberg
  energy `+N_B m⁴log m²` also rises with the number of extra massless bosons. Maximal
  enhancement is statically *disfavoured*; only *dynamical* moduli-trapping (Kofman et
  al., "Beauty is Attractive") favours it — and that's a cosmological, not static, effect.

## The actual mechanism, verified — `scripts/100_e6_massless_root_audit.py` (10/10)
Among the order-3 caps `C ⊂ E6`, the residual (Wilson-invisible) root system
`H(C) = {β ∈ E6 root : (β,C)=0}` is, by explicit enumeration of the 72 E6 roots:
- `C=A2` → `H = A2⊕A2` (12 residual = hidden su(3)⊕su(3))
- `C=A5` → `H = A1` (2 residual = hidden su(2))
- `C=E6` → `H = 0` (no hidden sector)

So **E6 is the unique order-3 cap with no hidden massless gauge sector** — verifying
`thm:residual-root-massless-obstruction`.

## The genuine contribution — a determinant-dynamical upgrade (conditional)
The program presents the E6 selection as a **minimal-SM input** (clause vi: exclude
hidden sectors). But the selection functional contains `−log|det_rel D_BV|`, which
**rises** with extra near-zero gauge modes (consistent with the +sign bosonic CW).
So the **determinant-minimal** order-3 cap is the one with the **fewest** residual
massless gauge bosons = **E6** (0, vs A2's 12, A5's 2). This **upgrades** the E6
selection from phenomenological (minimal-SM) toward **determinant-dynamical** —
recorded in the paper's `rem` after `thm:residual-root-massless-obstruction`.

**Conditional on:** (i) the bosonic sign of the relevant determinant block (no exact
Bose–Fermi cancellation in the BV spectrum — needs the actual matter content checked);
(ii) the Lorentzian determinant itself (Layer-C, WP-1).

## What remains genuinely open (honest residual)
- **No-mixing** (colour `A2 ⊂ E8(−1)`) = the E8 local singularity = Lemma A (script 99).
  Still an input. The cap selection (E6 vs A2/A5) is *downstream* of this.
- **Order-3 restriction** (the Z3 Wilson), tied to the three-generation index.
- **The determinant sign** (conditional, above).

## Net
The E8-selection attack did NOT close three generations, but it: (1) corrected the
framing (E6-cap selection, not E8-maximal); (2) verified the actual mechanism
(massless-root audit, script 100); (3) converted the cap-selection step from a
phenomenological minimal-SM input into a **conditional determinant-dynamical**
statement (E6 = determinant-minimal among order-3 caps). The irreducible remaining
GEN3 input is the no-mixing/E8-singularity placement (Lemma A) plus the conditional
determinant sign. Three generations remains contingent on these — do not claim derived.

## Determinant PINNED — `scripts/101_determinant_sign_bose_fermi.py` (8/8)
The conditional sign is now settled, and favorably, at **Layer-A**. Key argument:
compare the order-3 caps at fixed colour `A2⊂E8`. The matter `3×16 ⊕ 2×45` is charged
under Pati–Salam and is **cap-independent** (uncharged under the residual `H(C)`), so it
**cancels** in the cap-to-cap comparison. The ONLY cap-dependent content is the hidden
**gauge** sector (dim: A2→16 `su(3)²`, A5→3 `su(2)`, E6→0) — **purely bosonic**, so
**no Bose–Fermi cancellation is possible**. Hence the cap-dependent heat-kernel
supertrace `Str(1) = +dim(hidden gauge) > 0`, the local spectral action
`S ~ +Λ^14 f_14 a_0` is raised monotonically by hidden gauge dimension (and the ordering
persists in the subleading `a_2,a_4` after CC normalization), so **E6 is the
spectral-action-minimal order-3 cap**.

**Upgrade:** the E6 cap-selection is no longer "conditional on the bosonic sign" nor a
minimal-SM input — it is a **Layer-A (rigorous local heat-kernel) spectral-action
preference**, modulo the NCG postulate and `f_14>0`. Recorded in the paper (the remark
after `thm:residual-root-massless-obstruction`).

**GEN3 ledger now:** cap-selection (E6 among order-3) = **Layer-A**. The only remaining
GEN3 inputs are (a) **no-mixing** (colour `A2⊂E8` = E8 singularity = Lemma A), and (b)
the **order-3 restriction** (Z3 Wilson, tied to the index). Three generations is now
reduced to those two structural inputs — everything dynamical/arithmetic about the cap is
pinned.

## Next candidates
- The no-mixing/E8-singularity input (Lemma A) remains the hardest residual — it needs
  the saddle to land on the E8-enhanced locus (genuinely open, Layer-C/WP-1 entangled).
- The kinematic-core paper split (Phase-A publishable weak claim).
- WP-9 terminal-sector honesty downgrades.
