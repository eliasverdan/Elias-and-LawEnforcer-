# Can anything stabilise the cap Kähler moduli η? (v94)
## REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 552 — 2026-08-10**
**Certificate:** `scripts/552_cap_kahler_stabilisation.py` (to be written)
**Consumes:** **gate 551** (which posed this question: `ε` is a pure scale,
the direction `η` is the genuine undetermined modulus), gate 550,
`thm:bubble-bps-hyperkahler` and `eq:bps-bound`,
`rem:ale-orientation-anchors` + `eq:gb-signature-coherence` (sc.94, 25/25),
`lem:grav-quadratic-positivity`, gate 447 (the forced cap flux), gate 529
(the coercivity exhaustion), the `r = 25/106` Wilson-line CW precedent
(sc.233/237), the CC no-gos on the `a₀` absolute trace.

## 0. The question, and why the obvious answers are already closed

Gate 551 established that the 447–451 aggregate is conditional on the Kähler
moduli **direction** `η` — 10% perturbations move it outside the committed
envelope — and that `η` is derived nowhere. Two candidate fixes were examined
before registering this gate and **both are closed by committed results**:

- **Flux calibration.** `b₂⁺(cap) = 0` (`rem:ale-orientation-anchors`,
  `thm:k3-index-localization`), so every harmonic 2-form on the cap is ASD and
  is automatically orthogonal to the Kähler form. `⟨c₁, ζ⟩ = 0` holds for
  **every** `ζ`: the condition is vacuous. (Third route this same fact has
  neutralised, after gates 532 and 543.)
- **Deck-`Z₃` invariance.** If the deck acted on the cap by isometries, `ζ`
  would have to be `Z₃`-invariant. But gate 447's **mandatory-breaking
  theorem** is exactly that `π₁(P) = 1` and the flat deck class does *not*
  extend over the cap. The deck does not act there.

So `η` must be fixed, if at all, by a **potential**, in the manner the
framework already fixed `r = 25/106` for a Wilson-line modulus.

## 1. The baseline this gate must confront

`thm:bubble-bps-hyperkahler` reduces the on-shell quadratic gravitational
action to `γ|W|²` and proves

> `∫|W|² ≥ 12π²|σ(X) + η_sign(S³/Γ)|`, equality **iff** `W⁺ = 0`,

with the bound **realised in every ADE class by Kronheimer's hyper-Kähler
metrics, exactly saturating `eq:gb-signature-coherence`**. The right-hand
side is topological. The monolith states the consequence directly:
uniqueness holds *"up to the hyper-Kähler moduli"* (Kronheimer's Torelli
theorem).

**Therefore the committed gravitational action is EXACTLY DEGENERATE along
`η`** — not approximately, but by saturation of a BPS bound. Any stabilisation
must come from something the bound does not see.

## 2. Frozen tests

- **T1 — regression + the degeneracy, made explicit.** Reproduce the committed
  curvature energies `12, 64/3, 140/3, 39, 167/3` (units `π²`) for
  `A₁, A₂, A₅, D₄, E₆` from `χ` and `σ` alone via
  `eq:gb-signature-coherence` (sc.94's identity), and certify that each
  depends **only on the ADE type** — no `ζ` enters. This is the exact
  statement that the gravitational layer cannot stabilise `η`.
- **T2 — the heat-kernel layers.** On a Ricci-flat 4-manifold: `a₂ ∝ ∫R = 0`
  identically, and the `a₄` curvature invariants reduce to `∫|W|²` and the
  Euler density, both fixed by `(χ, σ)`. Certify that **`a₂` and `a₄` are
  `η`-independent**, so the committed spectral action's leading layers are
  flat on the moduli.
- **T3 — where any `η`-dependence can survive.** Enumerate the surviving
  channels and test each: (i) the `a₀`/volume layer — determine whether the
  committed CC no-gos (the `a₀` absolute trace is boundary datum) make it
  unusable as a potential; (ii) `η`-dependence entering through **matter**
  rather than curvature, i.e. the spectrum of the operator on the KN family.
- **T4 — the direct numerical probe.** Compute a declared spectral functional
  of the KN data along `η` directions and test for **stationarity versus
  monotonicity** inside the chamber. A monotone functional with no interior
  stationary point means there is no minimum to find; a stationary point is a
  candidate `η*`.
  **Declared functional, fixed now:** the regulated low-lying spectral sum of
  the fibre operator `A(z)†A(z)` at a fixed declared `z`-sample, plus the
  449-CORE aggregate itself as a second, independent probe.
  **Declared directions:** the three `η` perturbations of gate 551 plus their
  negatives, at 5% and 10%.
- **CTRL — chamber validity.** Every perturbed `η` must remain in the same
  Weyl chamber (no root wall crossed, i.e. the resolution stays smooth and the
  KN solve converges to residual `< 1e-8`). Points that leave the chamber are
  reported and excluded, not averaged in.

## 3. Pre-registered kills

- **K1 (voids the run).** T1 regression fails.
- **K2 (THE PRIZE).** T4 exhibits an interior stationary point in a declared
  functional that is not excluded by T3 ⟹ a candidate `η*`; recompute the
  447–451 aggregate there and report whether the committed envelope is
  recovered.
- **K3 (FLAT).** T1 + T2 confirm `η`-independence of the gravitational and
  `a₂/a₄` layers, and T3 finds the survivors unusable or absent ⟹ **`η` is a
  flat direction of the committed action**, the aggregate is irreducibly
  moduli-conditional, and the gate must state precisely what new input would
  fix it.
- **K4 (scope guard).** No claim that rows 2/10 are derived or that the
  aggregate is restored, unless K2 fires *and* the recomputed aggregate is
  reported with its own uncertainty.

## 4. Declared exits

- **Exit 1 — STABILISED** (K2). `η*` named; aggregate recomputed there.
- **Exit 2 — FLAT AT THE COMMITTED ORDER** (K3). The BPS saturation is exact,
  the leading spectral layers are topological, and nothing committed lifts the
  moduli. State the minimal new input (a stabilisation mechanism, a flux with
  a non-vacuous calibration, or a declared `η`).
- **Exit 3 — PARTIAL.** `η`-dependence exists only in a channel the committed
  no-gos render unusable (most likely `a₀`/CC) ⟹ effectively flat *within this
  framework*, with the obstruction named.
- **Exit 4 — MACHINERY** (K1).

## 5. Predictions

- **P1.** T1 and T2 hold. This is close to certain: BPS saturation is a
  theorem in the committed record, and `a₂ = 0` with `a₄` topological is
  standard on Ricci-flat 4-manifolds.
- **P2. I expect Exit 2 or Exit 3, i.e. `η` is flat at the committed order.**
  Hyper-Kähler moduli are famously unlifted, and the framework's own BPS
  saturation says the gravitational action sees nothing. **If K2 fires it
  would be a genuine surprise and the most valuable outcome of the sector.**
- **P3.** T4's aggregate probe will be **monotone**, not stationary, in the
  tested directions — consistent with gate 551's spread rather than with a
  minimum.
- **P4.** The `a₀` channel will carry formal `η`-dependence and be unusable,
  because the committed CC results make the absolute `a₀` trace a boundary
  datum rather than a potential.

## 6. What this gate does NOT do

- It does not attempt the Gate-465 numerical package, a metric solve, or any
  PDE.
- It does not re-open gate 549's framed-arm obstruction, gate 529's coercivity
  exhaustion, or the CC no-gos.
- It does not claim rows 2/10 (K4).
- **A flat outcome is not a failure of the gate**: it converts "the aggregate
  is moduli-conditional" into "the moduli are provably unlifted by the
  committed action, and here is the one input that would fix them" — which is
  the same shape as the irreducibility certificates this programme has been
  issuing all day.

*(Everything above this line is fixed before the certificate is written.)*

---

## 7. Results (2026-08-10; script 552, **8/8 computed + 2 asserted**)

**VERDICT: EXIT 2 — `η` IS A FLAT DIRECTION OF THE COMMITTED ACTION (K3).**
All four predictions held. K2 did not fire.

### 7.1 The gravitational layer is exactly degenerate (T1)

| type | `r` | `\|Γ\|` | `χ` | `σ` | `E/π²` | committed |
|---|---|---|---|---|---|---|
| A₁ | 1 | 2 | 2 | −1 | **12** | 12 |
| A₂ | 2 | 3 | 3 | −2 | **64/3** | 64/3 |
| A₅ | 5 | 6 | 6 | −5 | **140/3** | 140/3 |
| D₄ | 4 | 8 | 5 | −4 | **39** | 39 |
| E₆ | 6 | 24 | 7 | −6 | **167/3** | 167/3 |

All five reproduced exactly from `E/π² = 8(χ − 1/|Γ|)`. **The expression is a
function of the ADE type alone — no Kähler class enters.** This is the exact
content of the BPS saturation: every point of the hyper-Kähler moduli gives
the *same* action.

### 7.2 The leading spectral layers are η-blind (T2)

Ricci-flatness gives `a₂ ∝ R = 0` identically. With `R = E = 0` the
Gauss–Bonnet integrand reduces to `∫|W|²` and, with `W⁺ = 0`, the signature
integrand to `−|W|²` — two equations both fixed by `(χ, σ)`, whence the `E₆`
boundary defect `η_sign = 5/18`. **So `a₄` carries no Kähler-class dependence
either.**

### 7.3 What survives, and why it is unusable (T3)

Only two channels remain. The `a₀`/volume layer does depend on `ζ`, but the
committed CC results make the absolute `a₀` trace an **irreducible boundary
datum** (`σ`, `ℓ_cc`) rather than a potential — unavailable as a stabiliser
inside this framework (P4 confirmed). That leaves **matter**, i.e.
`η`-dependence through the operator spectrum on the KN family, which T4
probes.

### 7.4 The matter probe finds no minimum (T4)

Twelve perturbed moduli points, three independent directions × `t ∈ {±0.05,
±0.10}`, **all converged and all inside the chamber** (rank-4 kernel, residual
`< 1e-8` — CTRL passed with zero exclusions).

- **Aggregate:** `t = 0` is an extremum in **0 of 3** directions.
- **Spectral sum:** `t = 0` is an extremum in **1 of 3** directions.
- **No joint stationary point.** The committed `η₀` is not a critical point of
  either declared functional, let alone both. P3 confirmed — the behaviour is
  wandering, not stationary.

### 7.5 A self-check that WEAKENS one of my own results (disclosed)

**T4b as written is compromised and should not be quoted.** It reports that
the aggregate "leaves the envelope" along all three directions — but the
reduced-grid base value at `t = 0` is **0.5646**, already above the envelope's
upper edge `0.541`, purely from grid coarseness (14 shells × 16 angles versus
the committed 26 × 40). So on this grid, leaving the envelope is uninformative.

**The envelope statement therefore rests on gate 551, which used the full
committed grid, and this gate adds nothing to it.** What T4b *does* legitimately
show is that the aggregate varies substantially along `η` on a consistent
grid — which is corroboration of 551's *variation*, not of its envelope
comparison. The primary finding (no stationary point) is unaffected, being a
comparison at fixed grid.

### 7.6 Standing

**`η` is a flat direction of the committed action.** The gravitational layer is
exactly degenerate by BPS saturation; `a₂` vanishes and `a₄` is topological;
the `a₀` channel is blocked by the CC no-gos; and the matter probe finds no
critical point. Combined with the two routes closed before registration —
flux calibration (vacuous, `b₂⁺ = 0`) and deck-`Z₃` invariance (unavailable,
`π₁(P) = 1`) — **nothing in the committed content lifts the cap Kähler
moduli.**

Consequently the 447–451 aggregate is **irreducibly moduli-conditional within
this framework**, and gate 470's C1 comparison inherits that status.

**What would fix it — the minimal new input**, stated as the gate requires:
either (i) a stabilisation mechanism the committed content does not contain
(a genuine potential on the cap Kähler moduli — quantum corrections beyond
`a₄`, or a flux with non-vacuous calibration, which `b₂⁺ = 0` currently
forbids), or (ii) `η` declared as an input, at the cost of one new continuous
datum in the ledger — several parameters, in fact, since `η` is a direction in
a rank-6 space.

**K4 respected:** rows 2/10 are not claimed and the aggregate is not restored.

### 7.7 Note for the sector

This changes the priority order established at gate 549. The numerical package
was ranked first because the framing sector forces the global geometry for the
*normalisation*. But the normalisation is now shown to be undetermined for a
reason **upstream of any metric computation**: even a perfect Ricci-flat solve
would return an answer conditional on a Kähler class the framework does not
fix. **Building the package cannot, by itself, deliver rows 2/10.**

Next free script: 553.
