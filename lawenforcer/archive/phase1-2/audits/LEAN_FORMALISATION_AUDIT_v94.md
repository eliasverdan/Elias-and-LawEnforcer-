# The Lean formalisation — audit and repair

**2026-08-10.** No script number: this is work on the `MetricOrigin/` Lean 4
project at the repository root, not a certificate in `v94/scripts/`.

**Toolchain:** `leanprover/lean4:v4.15.0`, mathlib `v4.15.0`.
**Build:** `lake build` — green, one deliberate `sorry` warning.

---

## 0. Why this was opened

The Lean project is the programme's strongest available credibility
instrument: it is the one place where a claim is checked by something other
than the author's own scripts, and the manuscript cites it for the hypercharge
result. It had never been audited.

## 1. THE FINDING — eight theorems asserting nothing

`MetricOrigin/` contained **eight** declarations of the form

```lean
theorem headline_result : True := by trivial
```

in `Overview.lean` (5), `DeWittSignature.lean` (2) and `WilsonLine.lean` (1),
carrying the names of headline results of the paper:

| declaration | paper result |
|---|---|
| `pati_salam_max_compact` | Prop 3.3 — maximal compact / PS spin cover |
| `spin10_branching` | Thm 3.4 — `16 → (4,2,1) ⊕ (4̄,1,2)` |
| `force_localisation` | Thm 4.2 |
| `lc_holonomy_cartan_split` | Prop 5.2 |
| `n_decomposition` | Thm 6.2 |
| `dewitt_signature` | Prop 2.3 — the signature flip |
| `dewitt_schur_uniqueness` | Thm 2.6 |
| `z_three_wilson_rank_5` | Thm 7.3 — the rank-5 centraliser |

**Why this matters more than it looks.** Both of the checks a reader would
actually run reported success:

- `lake build` completed **green, with no warning**;
- `#print axioms` on those names reported **no `sorryAx`**.

So the project appeared to machine-check the headline claims. It did not — the
proofs were real and the *statements* were empty.

**Compounding it:** the `Overview.lean` header stated *"All theorems are stated
with `sorry`"*, and `WilsonLine.lean` said the rank-5 identification was
"stated with `sorry`". **There was no `sorry` anywhere in the project.**

This is the same defect class the verification suite documents — script 96's
`check(..., True, ...)` rendering as `[PASS]` — and it is sharper here, because
Lean's entire value proposition is that a proof cannot be faked. Here the proof
was genuine and the statement was the fake, which no amount of proof-checking
detects.

## 2. The repair

**All eight declarations removed.** Each paper result now appears as

- the **arithmetic content, proved**; plus
- an `UNFORMALISED OBLIGATION` block in a module comment, carrying **no
  declaration**.

Nothing is dressed as a theorem that is not one. False docstrings corrected.

**New proved companions added** where content was available and unclaimed:
`dewitt_signature_trichotomy` (the full sign trichotomy of `G_λ(η,η)`, which is
what the signature claim turns on), `wilson_total_rank`, `pati_salam_rank`,
`casimir_multiset_sum`.

## 3. New: `MetricOrigin/NaturalityBound.lean` — gate 538, machine-checked

Gate 538's bound is pure arithmetic, so it formalises completely. Proved:

| theorem | content |
|---|---|
| `metricComponents_eq` | `C(n+1,2) = n + C(n,2)` — Pascal, the whole proof |
| `bound_eq_dimSO` | **budget after diffeomorphisms `= dim so(n)`, all `n`** |
| `levi_civita_saturates` | Levi-Civita exhausts the budget in every dimension |
| `bound_four`, `dimSO_four` | the four-dimensional budget is `6` |
| `pati_salam_exceeds_bound` | `21 > 6` |
| `standard_model_exceeds_bound` | `12 > 6` |
| `lorentz_fits_exactly` | `dim so(1,3) = 6 = bound` |
| `bound_mono`, `bound_le_bound_add` | extra dimensions raise the budget (KK) |
| `pati_salam_fits_at_seven` | first fits at `d = 3`; dimensions only, no isomorphism implied |

Stating the bound via `Nat.choose` rather than `n(n±1)/2` avoids truncated
natural subtraction and division entirely, and reduces the saturation identity
to Pascal's rule.

**The geometric step is NOT proved and is visibly marked.**
`naturality_bound_geometric` — the reduction of (N1) locality, (N2)
`Diff`-equivariance and (N3) generic-orbit-reach to the counting premise —
carries an explicit `sorry`. The build reports it; `#print axioms` shows
`sorryAx`. The arithmetic must not be read as establishing the physics no-go.

## 4. New: `MetricOrigin/Status.lean` — the formalisation ledger

A table of what is proved versus obligated, plus `#print axioms` on every
headline name, so the formalisation status is **mechanically visible in the
build log** rather than resting on docstrings. Build output:

```
'NaturalityBound.bound_eq_dimSO'            [propext, Quot.sound]
'NaturalityBound.levi_civita_saturates'     [propext, Quot.sound]
'NaturalityBound.pati_salam_exceeds_bound'  does not depend on any axioms
'NaturalityBound.standard_model_exceeds_bound'  does not depend on any axioms
'NaturalityBound.lorentz_fits_exactly'      does not depend on any axioms
'hypercharge_formula_correct'               [propext, Classical.choice, Quot.sound]
'NaturalityBound.naturality_bound_geometric'  [sorryAx]        <- the one obligation
```

## 5. Second finding — the cited result was compiler-trusted, and now is not

`hypercharge_formula_correct` — **the one result the manuscript cites as
machine-checked** — closed by `native_decide`, which evaluates the goal in the
compiler rather than the kernel and appears as the `Lean.ofReduceBool` axiom.
That is a strictly larger trusted base (code generation and runtime), and
mathlib discourages it in library code.

**Converted to a kernel proof** (case-split over the 16 fermions plus
`norm_num`; needed `Mathlib.Tactic.NormNum`, which the file did not import).
Its axiom list is now `[propext, Classical.choice, Quot.sound]` — no
`ofReduceBool`.

**Residual, recorded not hidden: 37 further `native_decide` uses** in `Basic`
(5), `CovariantLambda` (6), `DeWittSignature` (17), `HiggsQuantumNumbers` (3),
`Topology` (6). `dewitt_signature_trichotomy` inherits one through
`dewitt_on_eta_eta`. Plain `decide` does **not** substitute — kernel reduction
gets stuck on `Rat` decidable equality and on `Matrix` entries — so each needs
the case-split-plus-`norm_num` treatment. Named follow-up.

## 6. What this changes

The project now reports its own status truthfully: green build, one declared
obligation, an axiom audit in the log, and no empty statements. The
formalisation is *smaller* than it appeared yesterday and *sounder* than it
was — and the one theorem the paper leans on is now kernel-checked rather than
compiler-checked.

**Honest scope:** this repair makes the Lean project trustworthy about what it
covers. What it covers is still a minority of the Tier-0 core — the
representation-theoretic content (max compact, branching, force localisation)
remains unformalised, and those are the claims most worth machine-checking.
That is the real formalisation programme and it has not been started.
