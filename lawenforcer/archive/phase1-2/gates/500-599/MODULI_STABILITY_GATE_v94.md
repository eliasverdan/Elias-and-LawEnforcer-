> # PARTLY STALE — the ε-caveat is RETRACTED
> **Withdrawn:** the `ε`-caveat, which was a fixed-grid window artifact. The
> envelope is exactly robust against the overall scale. **Stands:** the
> stability analysis of the committed 449/451 functionals. **Successor:**
> `BOUNDARY_COUNTERTERM_CENSUS_GATE_v94.md`.

# Are the committed 449/451 functionals ε-stable? (v94)
## REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 550 — 2026-08-10**
**Certificate:** `scripts/550_moduli_stability.py`
**Consumes:** sc.448 (grid, angular seed, KN construction), **sc.449** (the
per-shell-normalized core-window functional), **sc.451** (the flux weight
`ρ_F`), sc.457 (the rerun envelope), gate 470 (the C1 band), **gate 549**
(which raised this question and did NOT answer it).

## 0. Why this gate exists — and what it can cost

Gate 549 PART B found the **raw total-Gram** arm ratios moving **15.6% / 62.0%
/ 28.3%** across `ε ∈ {0.6, 0.8, 1.0}`. It explicitly declined to draw a
conclusion about the committed arc, because it used a *different functional*.

The 447–451 arc's standing result is:

> the cap deck-breaking MAGNITUDE is multiply-derived, parameter-free and
> robust — grand mean **0.49 ± 0.03** across all localization-respecting
> formulations — **with no adjustable choices remaining in that statement**.

But `ε = 0.8` and the `η` vector are **choices** fixing a point in the
hyper-Kähler moduli, and **the arc never tested moduli-dependence**. This gate
tests it directly, with the committed functionals.

**This gate can qualify a committed result.** That is the point of running it.
It is registered before evaluation precisely so the outcome cannot be shaded.

## 1. Declared functionals — the committed ones, not proxies

Per shell, on the sc.448 grid **verbatim** (`NRAD=26`, `NANG=40`,
`RMAX=14.0`, `rs = geomspace(0.08, 14, 26)`, angular seed `41800`):

- per-shell **normalized** Grams
  `q̂_ab(r) = Q_ab(r) / √(Q_aa(r)·Q_bb(r))` — the gate-449 object;
- the flux weight `ρ_F(r) = wgt(r)·⟨‖F‖²_F⟩_ang`, `F = P[∂₁P, ∂₂P]P`,
  finite differences `h = 1e-3` on every fourth angle — the gate-451 object.

Two aggregates, exactly as committed:

- **449-CORE:** unweighted mean of `q̂_ab(r)` over `r ≤ 2.0`;
- **451-FLUX:** `q̄_ab = Σ_r ρ_F(r) q̂_ab(r) / Σ_r ρ_F(r)`.

Evaluated at `ε ∈ {0.6, 0.8, 1.0}`, each from its own converged KN solve
(residual `< 1e-8` required).

## 2. Frozen targets (imported, not invented)

| object | committed value |
|---|---|
| 449-CORE triple | `(0.336, 0.796, 0.489)`, grand mean **0.541** |
| 451-FLUX triple | `(0.262, 0.802, 0.393)`, grand mean **0.486** |
| arc envelope (sc.457) | `0.513 ± 0.028` → **`[0.485, 0.541]`** |
| C1 band (gate 470) | `[0.485, 0.541]` |

## 3. Frozen tests

- **R1 — regression.** At `ε = 0.8` both functionals must reproduce their
  committed triples to **≤ 5%** per entry. If not, the machinery is not the
  committed machinery and nothing may be reported (K1).
- **T1 — MAGNITUDE STABILITY (the decisive test).** Does the grand mean of
  each functional stay inside the arc envelope `[0.485, 0.541]` at **every**
  `ε`?
- **T2 — pattern stability.** Is `BC` the largest pair at every `ε` (the
  committed Gram fingerprint, which gate 452's torsion argument independently
  favours)?
- **T3 — spread.** Report the relative spread of each entry across `ε`, for
  comparison with gate 549's raw-functional values (15.6 / 62.0 / 28.3%).
- **CTRL — localization.** Report the core fraction of `ρ_F` at each `ε`;
  gate 451 measured 0.958 at `ε = 0.8`. If localization itself collapses at
  some `ε`, that `ε` is outside the regime the arc's reasoning assumed and
  must be reported as such rather than silently averaged in.

## 4. Pre-registered kills

- **K1 (voids the run).** R1 fails, or fewer than two `ε` points converge.
- **K2 (the costly outcome).** Some `ε` puts a grand mean outside
  `[0.485, 0.541]` ⟹ **the "no adjustable choices remaining" claim requires a
  moduli caveat**, and the C1 band must be restated as conditional on the
  moduli point.
- **K3 (fingerprint outcome).** The dominant pair flips at some `ε` ⟹ the
  BC-dominant fingerprint is moduli-dependent, which bears on gate 452's
  concordance argument and on gate 470's C3 constraint.

## 5. Declared exits

- **Exit 1 — HARDENED.** Both functionals stay in the envelope and BC stays
  dominant ⟹ the arc gains the robustness result it never had, and
  `0.49 ± 0.03` is strengthened, not merely restated.
- **Exit 2 — QUALIFIED (K2).** Magnitude leaves the envelope ⟹ caveat
  required; propagate to the arc documents and to any consumer of C1.
- **Exit 3 — FINGERPRINT-UNSTABLE (K3).** Magnitude holds, pattern flips.
- **Exit 4 — MACHINERY (K1).**

## 6. Predictions

- **P1.** R1 passes.
- **P2. I do not predict the outcome of T1, and say so deliberately.** The
  per-shell normalization and the core/flux weighting are designed to suppress
  exactly the `r³`-measure tail that dominates the raw Gram, so I expect
  *substantial* improvement on 549's 15–62%. Whether that improvement clears
  the ±5%-class envelope is genuinely unknown to me. **If K2 fires it fires**,
  and the arc gets a caveat.
- **P3.** CTRL: `ρ_F` stays core-concentrated across this `ε` range — the
  flux localization is a statement about the ALE core, not about the
  deformation size.

## 7. What this gate does NOT do

- It does not re-open gate 549's PART A obstruction (the framed arm).
- It does not test the entry-level pattern beyond which pair is largest.
- It does not touch rows 2/10, which remain parked.

*(Everything above this line was written before the script was run.)*

---

## 8. Results (2026-08-10; script 550, 5/6 — **EXIT 2, K2 FIRED**)

**VERDICT: QUALIFIED. The 447–451 arc's "no adjustable choices remaining"
claim is FALSE as stated and requires a moduli caveat.** The regression is
exact, so this is the committed machinery, not a proxy.

| ε | 449-CORE `(AB, BC, CA)` | mean | 451-FLUX `(AB, BC, CA)` | mean | `ρ_F` core |
|---|---|---|---|---|---|
| 0.6 | `(0.334, 0.782, 0.456)` | 0.5238 | `(0.296, 0.764, 0.400)` | 0.4864 | 0.970 |
| **0.8** | `(0.336, 0.796, 0.489)` | **0.5406** | `(0.262, 0.802, 0.393)` | **0.4856** | 0.958 |
| 1.0 | `(0.513, 0.812, 0.421)` | **0.5823** | `(0.421, 0.782, 0.319)` | 0.5071 | 0.970 |

**R1 exact:** at `ε = 0.8` the committed triples reproduce to **0.000** (core)
and **0.001** (flux). The machinery is the committed machinery.

### 8.1 What fails

**T1 FAILED.** At `ε = 1.0` the 449-CORE grand mean is **0.5823**, outside the
committed envelope `[0.485, 0.541]`. The 451-FLUX mean stays inside at every
`ε` (0.4856–0.5071), so the flux functional is the better-behaved of the two —
but the arc quoted *both* as localization-respecting formulations and derived
its `0.49 ± 0.03` from their agreement.

**`ε` is a choice.** It fixes a point in the hyper-Kähler moduli (with the `η`
vector), it is not derived anywhere in the committed record, and moving it
across `[0.6, 1.0]` moves the answer. **The claim "no adjustable choices
remaining in that statement" is therefore false**, and the C1 band must be
restated as conditional on the moduli point.

**T3 is the uncomfortable detail.** The improvement over gate 549's raw
functional is only **1.3×** (worst spread 0.487 vs 0.620) — far less than the
localization-respecting design might suggest. Entry by entry:
`BC` **3.9–4.9%**, `CA` 15–22%, **`AB` 45–49%**. The instability is
concentrated in `AB`.

### 8.2 What survives, and is genuinely hardened

- **T2 PASSED: `BC` is the dominant pair in both functionals at every `ε`.**
  The Gram fingerprint — which gate 452's torsion argument independently
  favours — is **moduli-stable**. This is a robustness result the arc did not
  have.
- **`BC` itself is stable to ~4%**, and `BC` is the entry carrying the derived
  diagonal `|d₁| = |d₂|`.
- **CTRL passed:** `ρ_F` core fraction 0.958–0.970 across all `ε` — the flux
  localization is a statement about the ALE core and is robust to the
  deformation size, as predicted (P3).

### 8.3 The consequence for gate 470's C1 miss — stated carefully

Gate 470 found the data-implied normalization **0.6006** against the derived
`0.513 ± 0.028`, and isolated the entire solar discrepancy to that scalar.
With `ε` free over `[0.6, 1.0]` the derived 449-CORE mean ranges up to
**0.5823**, which sits about **3%** below the data-implied value rather than
~17%.

**This must not be read as a success.** The gap narrows *because the derived
quantity is less determined than was claimed*, not because a prediction
improved. **The correct reading is a loss of predictivity that happens to
reduce a tension** — and the tension was only ever quotable while the
normalization was believed parameter-free. Gate 470's EXIT-2 "structural
miss" verdict should now be read as **moduli-conditional**: at `ε = 0.8` it
stands as written; across the tested range it weakens.

### 8.4 The named successor

**Is `ε` determined by committed physics?** It is the FI/deformation parameter
setting the resolved bubble's size, so a committed relation to the bubble
scale (`M_KK`-class) would bound the caveat and could restore most of the
claim. If no such relation exists, the aggregate magnitude is genuinely
undetermined within roughly `[0.486, 0.582]` and every consumer of C1 inherits
that. **This is the single highest-value follow-up in the sector** and should
precede any hardware decision, exactly as gate 549 said of this gate.

### 8.5 Propagation required (not yet applied)

Banners are owed on: `WALL_OPERATOR_PROFILE_GATE_v94.md` (451),
`SOLAR_IDENTIFICATION_GATE_v94.md`, `SOLAR_BLOCK_REPLACEMENT_GATE_v94.md`,
`BOUNDARY_COUNTERTERM_CENSUS_GATE_v94.md`, `BOUNDARY_PROGRAMME_WORKPLAN.md`,
`CURRENT_STATE_LEDGER.md`, and `PREDICTIONS_LEDGER_v94.md` (rows 2/10 carry
the `0.51 ± 0.03` aggregate). **The monolith carries the aggregate too and
must be checked.**

Next free script: 551.

### CORRECTION to the moduli caveat above (gate 551, same day)

**The caveat was attributed to the wrong parameter.** `ε` is a *pure scale*:
the real moment map is quadratic in the quiver data, so `(B,i,j) → s(B,i,j)`
sends `ζ → s²ζ` while `z → s·z`. Gate 550 compared `q̂(r)` across `ε` on a
**fixed** radial grid, which moves the window relative to the geometry.

Gate 551 (4/5): the scaling law holds to `9.8e-10`; scale-adapted invariance
`q̂(r;ε) = q̂(s·r;s²ε)` holds to **2e-12** (against fixed-grid disagreements of
28.7% and 62.6%); and in scale-adapted windows the aggregates are
**ε-independent to eleven digits — 0.5406 and 0.4856 at every ε**, exactly the
committed values. **Gate 550's ε-caveat is therefore RETRACTED: the envelope
is exactly robust against the overall scale.**

**The caveat survives in corrected form.** The genuine modulus is the
*direction* `η`, which fixes the relative sizes of the exceptional cycles and
is derived nowhere. 10% perturbations (residuals ≤ 2.8e-17) give core means
`0.5295 / 0.5591 / 0.5844` and flux means `0.5038 / 0.4145 / 0.5656`, which
**leave the envelope**. So the envelope is conditional on the **Kähler moduli
direction of the resolved cap**, and "no adjustable choices remaining" remains
withdrawn — for the right reason.

Not tested, not claimed: whether BC-dominance survives `η` deformation.
Open question: what fixes `η` / the resolution's Kähler class.
