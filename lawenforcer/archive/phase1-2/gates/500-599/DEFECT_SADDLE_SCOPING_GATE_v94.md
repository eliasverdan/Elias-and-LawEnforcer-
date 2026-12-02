# The defect-saddle scoping gate (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 563 — 2026-08-11 (speculation-frontier arc, the examination of
ideas 1+2: the quantized boundary state / the no-boundary saddle)**
**Certificate:** `scripts/563_defect_saddle_scoping.py`
**Consumes:** g.437 (the transport obstructions: no free `T*` on `S⁴`;
the ±1 mod-3 linking obstruction; the admissible-completion list
"defect / non-flat flux / broken Z₃ / orbifold sector"), g.454 (Σ_cosm =
S³ + volume margin), `def` of the stable isolated spectral-action BUBBLE
(the corpus's own saddle class), `lem:E6-spinc-rho-fractional` (the cap's
fractional phase), g.552 + g.561 (η flat; 5-parameter direction; compact
direction space), g.551's η-machinery (the aggregate evaluator + solver),
g.554 (P-N/P-M complements), g.559/560 (the D-block one-bit structure),
`thm:boundary-character-glue` (the ± equivalence).

## 0. The question

Ideas 1+2 of the frontier discussion propose ONE new physics layer: the
committed boundary state promoted to a wavefunction — concretely a
no-boundary (HH-type) state on the boundary-data mini-superspace, whose
norm is P-N's object, whose spread is P-M's, and whose saddle carries a
mod-3 charge (the D-block's bit). This gate does NOT construct it. It
scopes it: (A) what the committed obstructions leave as the admissible
saddle inventory; (B) what mod-3 data the saddles carry and whether the
saddle can DERIVE the D-block bit or only HOUSE it; (C) the first
testable consequence — and it computes that consequence.

## 0b. HAND SCOUT — FULL DISCLOSURE (the 523/473 idiom)

1. **The corpus already owns the saddle class.** The "stable isolated
   spectral-action bubble" definition IS the Euclidean saddle inventory
   for fillings of `S³/T*`; the committed `E₆` cap is the selected one.
   Idea 2's "construct the HH saddle" largely reduces to recognizing
   this.
2. **The saddle HOUSES the D-block bit but cannot derive it.** The cap
   carries the primitive character `ℓ_W^{±1}` — exactly one mod-3 label —
   but the two conjugate saddles are ACTION-DEGENERATE (the evenness
   theorems: energies are type-only, `ρ(v) = ρ(−v)`), so the HH sum runs
   over both unless a decoration rule picks one. Expected: the bit
   relocates ("the initial condition's charge"), it does not compute.
3. **THE SHARP NEW CONSEQUENCE (the computable one):** g.552 proved the
   committed action is exactly FLAT along η, and g.561 proved the
   direction space is COMPACT (a sphere in the rank-6 FI space, mod
   Weyl). A no-boundary weight `e^{−2S(η)}` on a compact space with S
   flat induces **THE UNIFORM MEASURE on η**. Under ideas 1+2 the parked
   aggregates therefore stop being "undetermined" and become
   **η-ensemble averages with definite error bars** — a falsifiable
   prediction of the speculation, computable with the committed
   machinery. Frozen protocol: 12 uniform directions (declared seed),
   the committed 551 evaluator, compare mean ± spread against the
   committed envelope `[0.485, 0.541]`.
4. Expected: the scoping lands well-posed (Exit S); the uniform-average
   leg is genuinely open — I do not know whether the mean lands inside
   the envelope, and I freeze that ignorance here.

## 1. Frozen tests

- **T1 — the obstruction census (g.437 recomputed).** (i) `24 ∤ χ(S⁴) =
  2` — no free `T*` action (Euler multiplicativity, exact); (ii) the
  suspension has two cone points and `χ_top((S⁴ − poles)/T*) + 2 = 2`
  (exact); (iii) the discriminant pairing `2/3 ≠ 0 mod 1` — the flat
  transport obstruction (recompute); (iv) anchor: g.437's admissible
  list (defect / flux / broken Z₃ / orbifold).
- **T2 — the saddle inventory table (exact arithmetic).** For each
  admissible filling of `S³/T*`: the committed `E₆` cap/bubble
  (`χ = 7, σ = −6`, curvature energy `167/3 π²`, spin, carries
  `ℓ_W^{±1}`); the suspended orbifold `S⁴/T*` (two cone points, `χ = 2`,
  carries the full `T*` structure but no smooth spin filling); the
  defect-decorated sphere (carries a `Z₃` holonomy surface). Each row:
  (χ, σ, action-class, mod-3 carrying capacity, committed status).
- **T3 — the bit is housed, not derived.** The two conjugate cap saddles
  have IDENTICAL committed invariants (energy `167/3` type-only;
  `ρ(±v) = −4/3` equal; trace multisets equal — regressions) ⟹ the HH
  weight cannot split them ⟹ **the D-block bit survives as exactly one
  discrete datum of the state** (the 560 structure, relocated to the
  initial condition). Computed as an exact degeneracy statement.
- **T4 — THE UNIFORM-MEASURE CONSEQUENCE (the computation).** Under the
  flatness theorem + compactness, the induced η-measure is uniform.
  Protocol (frozen): 12 directions η_i = normalized N(0,1)⁷ draws with
  node 2 zeroed (seed 563), each re-solved at `ε = 0.8` (residual
  `< 1e-8` required; failures reported, not replaced), the 449-CORE and
  451-FLUX aggregates evaluated with the committed 551 evaluator.
  Report: mean, sample spread, min/max; the committed base (0.8-point)
  and envelope `[0.485, 0.541]` comparison. **Declared verdict bands:**
  (i) mean inside the envelope → "the HH postulate is CONSISTENT with
  the committed envelope" (evidence, not proof); (ii) mean outside by
  `< 2×` spread → "strained"; (iii) mean outside by `> 2×` spread →
  "the uniform-measure consequence REFUTES the naive HH reading" (the
  honest kill for ideas 1+2 at this level).
- **T5 — the missing-input list for a real HH gate.** Assemble (anchors
  only): the conformal-state/L_conf normalization (WP-7.7A — the P-N
  datum reappears as the HH measure's own normalization); the saddle
  one-loop prefactor (the committed relative-determinant stack); the
  saddle-class completion (T2's inventory). Deliverable: the HH
  programme's precise dependency graph — what is already committed
  machinery vs what is new.
- **Guards.** No mechanism is claimed; no ledger/monolith/prediction-row
  edits; rows 2/10 remain PARKED regardless of T4's outcome (an
  ensemble average under a NAMED POSTULATE is not a committed
  prediction); the CC no-gos, 552's flatness, and the D-block verdicts
  are consumed, not reopened.

## 2. Kills / exits

- **K1 (voids):** T1/T3 regressions fail.
- **Exit S (expected):** the scoping lands — inventory, housed-bit
  theorem, the uniform-average number with its band verdict, the
  dependency graph. Ideas 1+2 emerge as a WELL-POSED programme with
  named inputs and a first falsifiable number.
- **Exit X:** T4 band (iii) — the naive HH reading refuted at birth;
  record and stop the line.
- **Exit M:** solver failures leave `< 8` converged directions — report
  the machinery limit, no verdict on T4.

## 3. Predictions (frozen)

- **P1** T1/T2/T3 land exactly (the arithmetic is committed).
- **P2** ≥ 10 of 12 directions converge.
- **P3** the sample spread is comparable to 551's (~4% per direction
  scale) — the ensemble is genuinely dispersive.
- **P4** T4's mean: **genuinely unknown; frozen as such.** If forced to
  guess: the base point 0.52–0.54 sits high in the envelope and the 551
  perturbations moved BOTH ways, so I weakly expect the mean inside or
  just above — confidence no better than 60%.
- **P5 → Exit S.**

## 4. What this gate does NOT do

It does not adopt the HH postulate (an author decision of exactly the
P-N/P-M mechanism class); it does not un-park rows 2/10; it does not
compute ℓ_cc (T5 only maps what would be needed); it does not touch the
D-block's status (the bit is relocated conceptually, not resolved); no
edits anywhere.

*(Everything above this line was written before the script was run.)*

---

## Results (2026-08-11; script 563, **12/12 computed + 2 asserted — EXIT S**)

**SCOPED AND WELL-POSED.** P1–P3, P5 held; P4's frozen ignorance resolved
to the mixed outcome recorded below.

1. **T1/T2:** the g.437 obstruction census recomputed exactly; the saddle
   inventory has three rows — the committed `E₆` cap/bubble (`χ = 7,
   σ = −6, E = 167/3` reproduced from `8(χ − 1/|Γ|)`, spin, carries
   `ℓ_W^{±1}`), the suspended orbifold `S⁴/T*`, and the defect-decorated
   sphere — with **only the cap committed**. The corpus's "stable
   isolated spectral-action bubble" definition IS the Euclidean saddle
   class: idea 2's construction step mostly reduces to recognition.
2. **T3 — the housed-not-derived theorem:** the conjugate cap saddles are
   degenerate in every committed invariant (energy type-only;
   `ρ(±v) = −4/3`; identical trace multisets) ⟹ **the no-boundary state
   HOUSES the D-block bit as the initial condition's charge but cannot
   derive it** — g.560's one-bit structure relocated, not resolved.
3. **T4 — THE UNIFORM-MEASURE CONSEQUENCE (the first falsifiable number
   of the HH proposal):** 12/12 frozen directions converged (residuals
   `≤ 1.5e-17`); the ensemble is genuinely dispersive (rel spreads
   9.7% / 13.9%):

   > `449-CORE: 0.5711 ± 0.0552` over `[0.4589, 0.6613]` — **STRAINED**
   > (mean `0.030` above the envelope top `0.541`, ≈ 0.55 ensemble σ;
   > ≈ 1.9 standard errors of the mean).
   > `451-FLUX: 0.5325 ± 0.0741` — **INSIDE** `[0.485, 0.541]`.

   The naive HH reading survives its first contact — one aggregate lands
   inside, one is strained but not refuted (band (ii), not (iii)). Note
   the ensemble straddles the envelope on both sides (dir 07 below, dir
   08 above): the committed base point sits in the LOWER part of the
   uniform ensemble.
4. **T5 — the dependency graph:** a real HH gate needs exactly (1) the
   saddle inventory [done at scoping level], (2) the conformal-state /
   `L_conf` normalization [WP-7.7A — already a named open decision, now
   with an HH role: the state's own norm], (3) the one-loop prefactor
   [the committed relative-determinant stack], (4) the conjugate-pair
   decoration rule [the D-block bit]. **Nothing else is missing.**

### Standing

Ideas 1+2 emerge as a **well-posed programme built almost entirely from
committed machinery**, with one computed falsifiable number (mixed
verdict: strained/inside at n = 12), one relocated bit, and one already-
open normalization decision. Rows 2/10 remain PARKED (the ensemble
average is a consequence of a NAMED POSTULATE, not a committed
prediction); no ledger/monolith edits. Obvious successor if pursued: a
larger-n ensemble (the SEM at n = 12 is the limiting resolution of the
strain verdict) and the WP-7.7A decision. Next free script: 564.
