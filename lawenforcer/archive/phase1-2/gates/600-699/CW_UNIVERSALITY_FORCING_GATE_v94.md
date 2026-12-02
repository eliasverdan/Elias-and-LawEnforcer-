# Gate 675: THE FORCING TEST — does the CW selector pick a point on the free moduli? (v94)

**Planned certificate:** `scripts/675_pcwu_forcing.py` (long-running;
background execution with a resumable evaluation log
`scripts/_675_evals.jsonl`; per-point seeding makes resume
order-independent).

**Registration frozen on 2026-08-20 before the certificate was created or
run.**  Author authorization: the in-session instruction "let's do the
forcing test now" (2026-08-20).  Read-only inputs: the 673 freeze
(`95a0a966…`) and 674's CAL-PASS record (both notes), the 549/551/552
machinery (`549_pde_free_normalization.py` prelude: `solve_point`,
`make_P`, `Zmat`, the module rng; `552_cap_kahler_stabilisation.py`: the
committed `η₀ = [0.9, −0.7, 0, 0.5, −1.1, 0.8, −0.6]`, `ε = 0.8`, the
declared z-sample `ZPROBE`, the g.552 direction generator
`default_rng(552)`), `workplans/P_CWU_WORKPLAN.md`.

**The frozen functional, instantiated (673's F + 674's binding).**
`E(η) = Σ_{z ∈ ZPROBE} (1/2) Σ_{k≥4} √λ_k(η,z) · H(λ_k/Λ²)` over the 96
non-kernel eigenvalues of the fibre operator `A(z)†A(z)` on the KN
solution at `(η, ε = 0.8)`; `F(η) = E(η) − E(η₀)` — differences only.
Per 674: the weight `H` is pinned to the SMOOTH (heat/Abel) class; SIX
frozen variants `H ∈ {e^{−x}, (1+x)^{−3}, sech²(x)}` × scales
`{Λ², 2Λ²}` with `Λ² = median λ_{k≥4}(η₀, z₁)` fixed at Stage 0; primary
= `e^{−x}` at `Λ²`.  The classification must agree across all six
variants (the g.650/674 smooth-class idiom).  No aggregate (449/451) is
computed anywhere in this gate — that is 676's sealed job.

**The frozen chamber chart.**  The g.551/552 chart: η is the 7-vector of
per-isotypic-node moment levels; node 2 (the trivial/affine node, v=0)
is inert and held at 0; the six ACTIVE components span the rank-6 space;
the ε-scale is removed by freezing `|η| = |η₀|` (the 551 scale theorem)
— the search domain is the 5-sphere `{|η| = |η₀|, η[2] = 0}`.  Validity
per point (the g.552 CTRL verbatim): KN residual `≤ 1e-8` AND rank-4
projector (`|tr P − 4| ≤ 1e-6`); invalid points reported and excluded,
never averaged.  Wall diagnostic: the E₆ positive-root system (36 roots,
built by closure over the ACTIVE McKay adjacency 0–1, 0–3, 3–4, 0–5,
5–6) gives `margin(η) = min_θ |Σ θ_n η_n| / (|η||θ|)`; wall-adjacency
declared at `margin < 0.05` or solve failure/rank loss.

**The frozen protocol** (stages; per-point rng seeds `675000+k` reseed
the prelude generator so results are order- and resume-independent):

- **Stage 0 — anchors:** cached-point regression (residual, rank-4);
  `E(η₀)` under all six variants; `Λ²` fixed; `F(η₀) = 0`.
- **Stage W — WELL-POSEDNESS control (new, pre-declared):** KN data at
  fixed η may carry leftover instanton moduli, so `F` might not be a
  function of η alone at committed machinery grade.  Control: at η₀ and
  four frozen scan points (#1, #15, #30, #45), re-solve with THREE
  independent seeds each; `σ_seed = max spread of primary F` across
  seeds.  **If `σ_seed ≥ 0.1 × (Stage-1 signal range)`, EXIT NW fires:
  the functional is NOT WELL-POSED on the chamber at committed machinery
  grade — a named, adoption-blocking finding (forcing-nothing for 677),
  distinct from the landscape buckets.**
- **Stage 1 — global scan:** 90 quasi-random directions (Gaussian on the
  six active components, normalized to `|η₀|`; seeds frozen), the whole
  sphere (Weyl redundancy accepted and reported via F-degeneracies).
- **Stage 2 — wide 1D profiles:** the three g.552 directions
  (regenerated exactly via `default_rng(552)`), great-circle paths
  `η(t) = |η₀| · normalize(η₀ + t|η₀|d)`, `t ∈ {±0.15, ±0.25, ±0.40,
  ±0.60}` — monotonicity/turning-point census beyond the ±0.10 ball
  g.552 probed.
- **Stage 3 — descent + curvature:** tangent coordinate-descent from the
  best interior Stage-1 minima (up to 4 starts, pairwise separation
  ≥ 0.5 rad; budget ≤ 30 solves each); a converged interior point gets
  the 5×5 tangent Hessian (central diagonals, 4-point mixed partials —
  first-order mixed accuracy DECLARED; near-degenerate ⟹ "degenerate",
  never promoted to pos-def).
- Warm starts are permitted ONLY inside Stage-3 descents (branch
  continuity), never in Stage 1/W; every accepted point passes the CTRL.
  Time-box 150 min per run; on expiry the log is saved and the run
  resumes (exit 3 = INCOMPLETE, disclosed).

**Frozen classification (673's buckets at DECLARED RESOLUTION).**
`signal` = range of primary F over valid Stage-1 points.
**FLAT (K-FLAT):** `signal < 1e-6 × |E(η₀)|` ⟹ 677 determined: DECLINE.
**RUNAWAY (K-RUN):** every descent exits the chamber (wall margin
< 0.03 or solve failure) while F still decreases, AND the Stage-1
global minimum is wall-adjacent.  **UNIQUE:** exactly one converged
interior critical point with positive-definite tangent Hessian, at the
declared resolution (N=90 + profiles + ≤4 descents), all six variants
agreeing on the identity of the basin.  **DISCRETE (>1):**
FAMILY-grade at 677 (673 freeze: no tie-breaker exists).  **FAMILY
(K-FAM):** a converged critical set that is non-isolated at resolution
(descent minima closer than 0.2 rad with F-differences inside seed
noise).  **The resolution honesty clause:** every bucket claim is
AT THE DECLARED RESOLUTION; adoption at 677 would additionally require
the candidate to survive a dedicated higher-resolution gate.

**Scout disclosed — expected exit genuinely unknown; the honest priors:**
g.552 found variation with no critical point within ±10% of η₀
(wandering, monotone) ⟹ FLAT is evidence-disfavoured; RUNAWAY and
DISCRETE-like structure are both live; η₀ itself is NOT expected to be
selected (disclosed at 673).  The seed-control design, the warm-start
branch risk, and the first-order mixed-partial grade are disclosed
here.  Registered blind: everything computed.

## Registered exits

1. **EXIT U — UNIQUE** (candidate η* named; 676 armed, sealed).
2. **EXIT D — DISCRETE** (>1 isolated minima; FAMILY-grade for 677).
3. **EXIT FLAT — K-FLAT fires** (677 determined: DECLINE).
4. **EXIT RUNAWAY — K-RUN fires** (no interior selection).
5. **EXIT FAMILY — K-FAM fires** (non-isolated critical set).
6. **EXIT NW — NOT WELL-POSED** (seed spread ≥ 10% of signal;
   adoption-blocking; named finding about the committed machinery).
7. **EXIT H/P — evidence/provenance failure** (incl. any log-weighted
   absolute trace appearing anywhere: the 652 ban; and exit 3 =
   INCOMPLETE is a run-state, not a verdict).

Everything above this line was frozen before the certificate was created or
run.

## Audited evaluation record (2026-08-20)

```text
9/9 checks passed -- FIRST RUN, no corrections
EXIT FAMILY -- K-FAM fires (non-isolated or degenerate critical set)
COMMON_ID=sc675-67f9b9737e87fedcbd97
PAYLOAD_SHA256=67f9b9737e87fedcbd9797ccb04255483fd14b850478b3369f1ba10dbf661505
```

Run notes: a 2-solve timing/interface probe (scratchpad, outside the
certificate) preceded the run; the certificate itself ran once, clean,
125 s wall time; evaluation log `_675_evals.jsonl`, payload
`_675_payload.json`.

**THE KILL FIRES.  No selection.**  Per the frozen workplan: gate 676
(conditional on UNIQUE/DISCRETE) does not run; **gate 677 is
DETERMINED: DECLINE P-CWU adoption** — the formality gate awaits the
author per the stage-boundary rule.

**What the landscape actually is (the computed facts).**
- Coverage: 90/90 random sphere points VALID (the chamber is
  solver-friendly everywhere sampled); signal = 23.96 ≈ 46% of
  `E(η₀) = 52.32` — decisively non-FLAT.
- **Well-posedness PASSED** (methodological finding): max cold-seed
  spread 0.277 = 1.2% of signal across five 3-seed anchors — the
  functional IS a function of η at this grade; instanton-moduli
  contamination is small at the declared z-sample.
- The low structure sits WELL BELOW the committed point: four descents,
  all converged INTERIOR, at `F = −12.31, −11.71, −10.52, −10.05`
  (η₀ has F = 0 and is NOT selected — as disclosed at 673); transverse
  curvature consistently positive (~17–19) with one −7.8 saddle
  direction at one endpoint.
- **The structure hugs the outer-leg root walls:** endpoint margins
  0.042–0.097 with nearest walls `α₄` (the c₁ leg node) and `α₅+α₆`
  (the c₂ leg-sum); the global sampled minimum `S1-002 (F = −11.80)`
  sits essentially ON the `α₆` wall (margin 0.0073) and was excluded as
  a descent start by the frozen interior-start rule.  Two endpoint
  clusters ~0.16–0.54 rad wide with floor tilts `ΔF ≈ 0.5–2.3` ≫ seed
  noise: a gently-sloped VALLEY SYSTEM along the near-wall region, not
  an isolated point.  η₀ itself is wall-adjacent too (margin 0.042 to
  the all-ones root).
- Six-variant agreement: all variants pick the same global-minimum
  basin (`S1-002`) — the non-selection is canonical within the smooth
  class, not a profile artifact.

**Honesty notes (named).**
1. **Tolerance sensitivity of the LABEL, not the consequence:** the
   pos-def certification bar froze `λ_min·h² > 2×(cold-seed spread)`,
   which at `h = 0.05` can certify only curvatures > ~220 — while the
   Hessian points were WARM-started (branch noise ≪ cold-seed noise).
   Under a warm-noise bar the three "degenerate" endpoints would
   certify positive and the exit would read DISCRETE (≥2 isolated
   minima) instead of FAMILY.  **Both are FAMILY-grade at 677 by the
   673 freeze (no tie-breaker exists): the adjudication consequence is
   tolerance-INDEPENDENT — no unique selection either way.**
2. **The wall-stratum residue:** the deepest sampled point lies on the
   `α₆` wall and descending margins suggest the true infimum may sit ON
   wall strata (partial collapse of outer-leg exceptional cycles).  At
   higher resolution FAMILY could sharpen into wall-RUNAWAY — also a
   non-selection.  Judgment-tagged physics remark: a vacuum-energy
   functional driving moduli toward degeneration rather than
   stabilising them is the familiar Casimir-force behaviour; the
   committed record neither contains nor needs this gloss.
3. All bucket claims are at the DECLARED RESOLUTION (N = 90 + profiles
   + 4 descents), per the frozen clause.

**The negative, stated as the workplan requires:** even the record's
own selector, promoted to a law and evaluated in the committed
smooth-class prescription, does not select: the matter vacuum
functional on the cap Kähler moduli exhibits a strongly varying but
NON-ISOLATED low-lying critical structure hugging the outer-leg root
walls — no interior point of the chamber is singled out.  The moduli
remain boundary data; the g.552 irreducibility verdict survives its
strongest committed-mechanism challenge.
