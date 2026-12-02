# Deep text-consistency review — kickoff prompt (paste as the first message of a fresh session)

## Mission

Exhaustively audit the full text of the v94 monolith
`<repo>\sm_from_lorentzian_metrics_standalone_clean.tex`
(377 pp) for **staleness and internal inconsistency** — every place where the prose still
reflects an older state of the programme (superseded scale values, retracted mechanisms,
de-noted companion notes, pre-sharpening framing, broken or stale cross-references,
inconsistent claim-status labels, notation drift). Produce a triaged discrepancy ledger,
then apply the fixes and rebuild. This is the long-tail follow-up to the 2026-06-30 targeted
7-lens review (which already caught the headline items); the goal now is *completeness*.

## Source of truth (read these first; do NOT treat the paper's prose as the reference)

1. **`v94/CURRENT_STATE_LEDGER.md`** — the canonical values, claim statuses, recent
   supersessions, and the list of known false-positives (§11 — don't flag those). This is the
   fixed reference. Where the paper disagrees with the ledger, the paper is presumptively stale.
2. **`v94/scripts/`** (01–187 + verify_*) — ground truth for every quantitative claim. All
   pass with `PYTHONIOENCODING=utf-8` (next free number is 188). Re-run a script rather than
   trust prose when a number is in doubt.
3. **Memory** (`project_*` files, esp. project_gravity_renorm, project_continuous_sector,
   project_stocktake, project_higgs_identity, project_cabibbo_mechanism, project_strong_cp) —
   the supersession trail (what changed and when).

## Method — a structured workflow, NOT a linear read

No single agent can coherently hold 377 pp. Run a Workflow (ultracode) with two kinds of pass
in parallel, then synthesize:

### A. Section-cluster passes (each agent owns a chunk; reads it; flags vs the ledger)
Split into ~12 units (cluster small sections; split the giants — §16 K3, §22 Quantisation,
§23 Cosmology each ~3000–5000 lines):
1. Front matter + Intro + theorem map (secs 1–2)
2. Bundle + DeWitt + geometric setup + trace-reversal (secs 3–6)
3. Structure group / Pati–Salam / spinors / SM fermions / force localisation (secs 7–11)
4. Connection + metric-reach inside so(6,4) (secs 12–13)
5. Compact reduction + dynamics (secs 14–15)
6. K3 index / E₆ / Z₃ (sec 16) — split into 2 if needed
7. Wilson breaking + EW breaking + scalars (secs 17–19)
8. Summary + consolidated prediction tables (secs 20–21) — check **every** number vs ledger §1–3
9. Quantisation (sec 22) — incl. the (7,7)-trace / Krein / definability remarks
10. Cosmology (sec 23) — incl. **all CC remarks** (this is where most staleness lives; check vs ledger §4)
11. Scope + limitations (sec 24)
12. Appendices (split into 2–3 sub-units; ~16000 lines)

### B. Cross-cutting passes (orthogonal to chunking; each is one agent)
- **CC1 numeric consistency** — every quoted scale/observable vs ledger §1–3; flag any old
  value (4.97e14, 3.74e9, 6.83e15, D_vac 0.2217, V_dim 1.03, D_CW 0.357, τ_p 5.9e33 as a
  prediction) that is live (exclude the §11 false-positives).
- **CC2 CC-magnitude framing** — every CC passage vs ledger §4; flag any "84-vs-105 fork",
  "Avenue D → ~100 orders", "no landscape", "determined-but-wrong", "S_σ≈195" used as the
  *live* account without a forward pointer to the certified-irreducible result.
- **CC3 claim-status labels** — Layer A/B/C and forward/anchored/no-go applied consistently
  (ledger §8); flag mislabels or missing labels on headline claims.
- **CC4 companion-note integrity** — vs ledger §6; flag any note cited as *load-bearing*
  (provenance citations are fine); confirm app:internal-note-ledger is current.
- **CC5 cross-reference integrity** — do `\ref`/`\eqref` resolve to current, non-retracted
  targets? Watch the `\iffalse … \fi` retracted-block hazard (live refs into dead blocks bit
  us before). The build already reports 0 undefined refs, so this is about *logical* dangles.
- **CC6 superseded-mechanism / retraction scan** — emergent-SUSY "186=186", PMNS=I,
  "M_KK^(R₃) sole open parameter", "R₃ the sole open continuous scale", old Higgs-identity
  H/H̃ language — all superseded (ledger §4,§7).
- **CC7 terminology/notation drift** — symbol/notation consistency (M₃ vs M_KK, Λ vs Λ_det,
  σ overloaded, etc.).

### C. Synthesis → triaged discrepancy ledger
Consolidate into must-fix (factual error / stale value / broken ref / superseded-as-live) /
should-fix (missing forward pointer / label) / cosmetic. Each entry: location (line + label),
the stale text quoted, the canonical replacement.

## Honesty rules
- Scripts are ground truth for numbers; re-run rather than guess.
- Quote the offending text and give a line number. Do **not** invent problems — if a section
  is clean, say so.
- Respect the §11 false-positives (diagnostic 4.97, intentional supersession references,
  provenance citations, "naive" way-stations).
- Distinguish *stale-as-live* (must fix) from *correctly-labelled-as-superseded* (leave).

## Apply + verify loop
- Back up first: `cp …clean.tex …clean.tex.bak_pre_deep_review`.
- Prefer text-matched edits (line numbers drift as you edit). Apply must-fixes, then
  should-fixes.
- Rebuild after each batch: `pdflatex -interaction=nonstopmode -halt-on-error …` ×2; confirm
  **0 undefined references / 0 errors** and page count stable (~377).
- Update `CURRENT_STATE_LEDGER.md` if the review reveals the ledger itself was wrong about
  anything (the ledger is authoritative but not infallible — scripts win).
- Update memory (project_stocktake / project_gravity_renorm) with the outcome.
- Do **not** deposit to Zenodo or rebuild the zip — that is a separate, user-gated step.

## Expected outcome
Most of the paper is internally consistent (the build is clean and the 7-lens review found no
core error). The deep review targets the long tail: a handful of stale scale values in
appendices/diagnostic tables, CC passages lacking forward pointers, and any label drift. The
honest default for many sections will be "clean — no discrepancy."
