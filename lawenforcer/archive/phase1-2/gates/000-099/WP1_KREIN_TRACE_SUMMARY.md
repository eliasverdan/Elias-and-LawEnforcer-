> # PARTLY STALE — the Π₁/rank-one formulation was CORRECTED 2026-07-13
> **Withdrawn:** the rank-one trace formula `Tr_J f = Tr f − 2Tr(P₋f)` as a
> *global* statement. The compactified conformal index is infinite — one
> negative direction per conformal Fourier mode — so the sector is Π_∞, not Π₁.
> **Stands:** conclusions (2)–(3), under the corrected full conformal-tower GHP
> rotation that script 88 actually verifies and that the manuscript adopts at
> `rem:conformal-index-correction`. **Successor:**
> `CONFORMAL_NEGATIVE_INDEX_PROBLEM_v94.md`, scripts 203/204.

# WP-1 — Krein/Pontryagin regularised trace on the compactified (13,1) sector

**Date:** 2026-06-24
**Status:** delivered as a *conditional theorem* (not a closure). Paper compiles clean
(345 pp, 0 undefined refs/cites/errors).

> **SUPERSESSION NOTE (2026-07-13):** the Π₁/rank-one formulation described below was
> CORRECTED — the global compactified conformal index is infinite (one negative
> direction per conformal Fourier mode), so the sector is Π_∞ and the rank-one
> `Tr_J f = Tr f − 2Tr(P₋f)` formula is retracted as a global statement.  What script 88
> actually verifies (and the corrected manuscript definition adopts,
> `rem:conformal-index-correction`) is the full conformal-tower GHP rotation; the
> theorem's conclusions (2)–(3) stand under that corrected definition.  See
> `CONFORMAL_NEGATIVE_INDEX_PROBLEM_v94.md` and scripts 203/204.  This file is kept as
> the dated session record.

## What WP-1 set out to do
The audit's Layer-C gap: no rigorous definition of the spectral-action trace on the
indefinite total space. WP-1 either builds a framework for it or sharply bounds what
is impossible.

## The key structural fact
There are **two** indefinite problems, of very different difficulty:
- **Physical (7,7)** [base (1,3) × fibre (6,4)]: 7 negative directions, non-compact
  fibre `GL(4,R)/O(3,1)` with unbounded Plancherel density, **infinite** Pontryagin
  index, operator not definitizable. **GENUINELY OPEN** — confirmed by the paper and
  by the literature (van den Dungen–Rennie Wick bijection needs a weak-anticommutation
  hypothesis that fails for the generic Lorentzian Dirac operator).
- **Wick-rotated (13,1)** [base (4,0) × fibre (9,1)]: **exactly one** negative
  direction (the conformal/trace mode), compactified → discrete KK tower → finite-index
  Pontryagin `Π₁`. **TRACTABLE.**

## Result delivered
**Theorem `thm:krein-jtrace`** (paper §`sec:krein-13-1`, after `prop:euclidean-sector`):
on the compactified (13,1) sector, `D_Y` is J-self-adjoint on a Pontryagin `Π₁` Krein
space; under three hypotheses (H1 finite index, H2 conformal decoupling, H3 Schwartz
cutoff + parameter-ellipticity) the J-regularised trace `Tr_J f(D_Y²/Λ²)` exists,
trace-class, and reproduces the **same local Seeley–DeWitt a_2n** as the definite case.
Equivalently it is the Gibbons–Hawking–Perry rotation of the single conformal mode,
allowable in the Kontsevich–Segal sense; the local coefficients are unchanged because
they are symbol invariants.

Lemma chain L1–L5 cited to verified literature. **All load-bearing citations were
web-verified real** (vanDenDungen2016, Strohmaier2006, vanDenDungenRennie2016,
Langer1982, LangerNajmanTretter2006, KontsevichSegal2021, Moretti2000) — added as
`\bibitem`s.

## Numerical verification — `scripts/88_wp1_krein_jtrace_convergence.py` (13/13 PASS)
- Naive (13,1) trace **diverges** (no trace-class heat semigroup) — honest negative result.
- J-rotated (14,0) trace **converges**; `a_0,a_2,a_4` reproduced (e.g. a_4 = 39.23115
  analytic vs 39.23116 extracted) — rotation does not corrupt Layer-A data.
- **H1 checked**: internal Dirac block squares to `(λ_k²+c_k²)1 > 0` at every level →
  indefiniteness confined to the single conformal mode, not per-level.
- **H2 checked**: DeWitt Gram(trace, traceless) = 0 exactly (Schur — different SO(1,3)
  irreps), so the conformal mode decouples at the physical point; failure mode is a
  sharp threshold `δ_c=(a+b)/2`, not an open assumption.

## Honest scope (`rem:krein-scope`)
- This is a **regularised trace with correct local invariants, NOT a Lorentzian
  spectral *action*** (no first-principles Chamseddine–Connes action exists in
  indefinite signature — both Strohmaier and van den Dungen flag this open).
- **Scorecard move is narrow:** DET cutoff `Λ_det` and `R_3` move Layer C → B (their KK
  spectral sums gain a trace foundation). Higgs/inflation/matter were already Layer
  A/B (local, never gated by the indefinite trace) — unchanged. The Layer-C objects on
  the Lorentzian fibre (`Δ(t)`, Z₃ fractional instanton, CC trace) are **untouched and
  remain open** — they live on the (7,7) side.
- The cutoff's real load-bearing escape remains the **relative/subtracted determinant**
  (`sec:conditional-lambda-det-audit`), built from trace-class differences, which never
  needed a convergent absolute trace.

## Residual risks (for follow-up / a referee)
- H1/H2 are checked in the model and at the physical point, but a fully general
  operator-level proof that the conformal sector never proliferates across the *full*
  KK/Morse spectrum is the main thing a referee would press on.
- The Euclidean→Lorentzian continuation of the *value* (not just coefficients) still
  carries the standard Layer-B Wick caveat (needs static/stationary structure;
  the base foliation is an input, not derived).
- (7,7) remains open — do NOT claim otherwise.

## Next candidate steps (not yet done)
WP-2 (K3 three-generation theorem + write scripts 91/92), or the kinematic-core split
(Phase-A publishable weak claim). DET/R3 now have a firmer foundation to build on.
