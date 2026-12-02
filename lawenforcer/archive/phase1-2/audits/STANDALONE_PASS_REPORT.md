# Standalone monograph pass — report

**Target:** `v94/sm_from_lorentzian_metrics_standalone_clean.tex`
**Backup:** `sm_from_lorentzian_metrics_standalone_clean.tex.bak_2026-08-05_pre_standalone_pass`
**Build:** `pdflatex` ×2 → **0 errors, 0 undefined references**, 444 pp
(the single `undefined` string in the log is `LaTeX Font Warning: Font shape
'OMS/cmtt/m/n' undefined`, present in the baseline build too).

---

## 0. Headline

Two substantive mathematical changes, one of them **a new finding not in the
gate record** (§2, item A2). Everything else is voice: ~250 sites of process
narration removed or restated, all 22 prediction rows and every conditionality
label intact, no theorem/proposition/lemma/corollary/definition removed.

---

## 1. Pass-0 inventory, classified

Grep over the baseline returned 342 raw hits on the process-language patterns
(`superseded|withdrawn|retracted|erratum|formerly|no longer|earlier version|
predate|stale|[Status|[Updated|[Erratum`), plus ~60 further sites found by
follow-up greps (`gate NNN`, `sc.NNN`/`SCNNN` in visible titles, date stamps).

| class | count | disposition |
|---|---|---|
| **(A)** hidden correction — body states the superseded thing | **6 clusters** | body corrected first, then correction machinery removed (§2) |
| **(B)** date-stamped editorial bracket | 34 | folded into body or deleted (§3) |
| **(C)** historical prose | ~200 | restated in published voice (§4) |
| **(D)** internal jargon | ~55 | visible titles + `gate NNN` de-jargoned; labels left alone (§5) |

The (A) clusters were: the `a4`/Starobinsky chain; `lem:grav-quadratic-positivity`;
the `Z_3`-depletion sign inference; the Krein/conformal-index items at
`eq:spinc-aps-index-P`; the `prop:cutoff-matching` branch-(ii) inconsistency;
and `prop:starobinsky` itself.

---

## 2. Pathology-(A) corrections — the substantive changes

### A1. `prop:a4-starobinsky` / `eq:a4-R2` — the flagship case

**What the body said.** The proposition derived, displayed and *proved*
`c(R²) = 125/4 = 31.25`, from the breakdown `+5, +15, +45/4` using the
endomorphism `E = +R_Y/4`.

**What it now says.** Under the proposition's own quoted Gilkey convention
`P = −(Δ+E)`, the Lichnerowicz operator `∇*∇ + R_Y/4` has `E = −R_Y/4`. The
naive-basis triple is therefore

    (t₁, t₂, t₃) = (5/4, −2, −7/4)   on (R², |Ric|², |Riem|²)

(`t₃` including `tr Ω² = −⅛|Riem|²`), and in the 4D anomaly basis the
*dynamical* coefficient is

    γ = t₁ + (t₂+t₃)/3 = 5/4 − 2/3 − 7/12 = 0   exactly.

The proof was rebuilt around the three exact anchors that pin the convention:
conformal scalar (`5−10+5 = 0`), spinor `a₂` (`1/6 − 1/4 = −1/12`), and the 4D
Dirac trace-anomaly charges (`A = −9/2`, `B = 11/4` per component → `6/120`
and `11/360` over four components). The physical consequence — **no `R_X²`
scalaron at `a₄` order** — is now stated in the proposition itself and in the
subsection opening, not in a remark elsewhere.

**Authority:** `SPINOR_A4_STAROBINSKY_ASSEMBLY_v94.md` (script
`249_spinor_a4_starobinsky_assembly.py`, 24/24); arithmetic independently
re-derived in `scripts/270_ghost_free_a4_recompute.py`.

**Machinery removed:** `rem:SC249-a4-erratum` deleted; its surviving content
(the robustness reading `M_S² = −5.18Λ²`, the `a₂` weight note, the scope of
`c(R²)`) moved into the new `rem:a4-no-scalaron-scope`. All **23** citations of
the deleted label were rewritten individually.

**Downstream consumers repaired:** `prop:starobinsky` (see A3),
`rem:inflation-predictions`, `rem:cutoff-function`, `prop:cosmo-signatures`(4),
`rem:cosmo-starobinsky-scope`, the cosmology narrative, the falsifier lists in
Discussion and Scope, `thm:spectral-EH`'s proof bracket, `prop:ghost-free`'s
proof, and two consolidated-table rows. `125/4` now appears **nowhere** in the
document.

### A2. `lem:grav-quadratic-positivity` — **NEW FINDING, NOT IN THE GATE RECORD**

**This is the item that most needs your attention.**

**What the body said.** The lemma asserted positive-definiteness of the
pure-base curvature-squared sector, deriving

    (125/4) R² − 2|Ric|² + 2|Riem|²  =  (373/12) R² + 2|E|² + 2|W|²

— all coefficients positive — and concluded the pointwise domination
`Q ≥ c|Riem|²`, hence **finite quadratic-sector action ⟹ Riem ∈ L²**.

**The problem.** Those inputs are the *erroneous* `(α,β,γ) = (125/4, −2, 2)`.
With the corrected per-component triple `(5/4, −2, −7/4)`, the same conversion
(verified by exact rational arithmetic) gives

    (a, b, g) = (11/24, −11/2, −7/4)

which is **indefinite** — the Weyl and traceless-Ricci directions carry
*negative* coefficients. (The `11/24` reproduces SC249's own "pointwise
max-sym value 11/24 is pure E₄", an independent consistency check that I have
the right triple.)

**Why this was missed.** SC249's §5 lists the consumers of `c(R²)` as: the
inflation sector, the `M_eff` diagnostic, prediction-table rows, and
`prop:ghost-free`. **`lem:grav-quadratic-positivity` is not on that list.** The
consequence was therefore never propagated.

**Why it matters.** The lemma is load-bearing — 8 dependents, including the
chain at `thm:bubble-ale`: *finite action ⟹ Riem ∈ L² ⟹ Ricci-flatness on
ALE-ended bubbles ⟹ ALE classification*.

**What I did — and did not do.** I did **not** repair it and did **not** paper
over it. Following §9 of the brief, the lemma is restated as what is actually
established: a *coercivity criterion*, algebraically correct for general
`(α,β,γ)`, with the hypothesis `a,b,g > 0` explicit. A new adjacent remark,
`rem:coercivity-hypothesis-open`, states plainly that the committed
per-component triple does **not** satisfy that hypothesis, that positivity of
the assembled base sector therefore depends on the base×fibre and
fibre×fibre cross-terms this paper does not compute, and that the analytic
chain downstream should be read as resting on it.

**What I need from you.** Either (i) the cross-term assembly is performed and
shown to restore definiteness — `prop:ghost-free`'s proof asserts the fibre
cross-terms "are all positive and increase `c_{C²}`", which is suggestive but
is not the base-sector statement; or (ii) the downstream chain is explicitly
re-labelled conditional. I did not make that call for you. I also left the 8
downstream citations reading "by Lemma …" rather than cascading a
conditionality relabel through the analytic core — that is your decision.

### A3. `prop:starobinsky` — a proposition asserting a refuted result

**What it said.** "Starobinsky inflation from the spectral action": the
spectral action *produces* a 4d Starobinsky action, with
`M_S² = 10Λ²/c(R²) × f₆/f₅ = (8Λ²/25) f₆/f₅`, plus a numerical fit
`f₆/f₅ ≈ 0.048` matching Planck `A_s` — carrying a `[RETRACTED …]` bracket at
the end.

**What it now says.** "No Starobinsky sector in the spectral action". The
Einstein–Hilbert term is present from `a₂`; the `R_X²` term is not. The
relation `eq:MS-formula` is kept as the *conditional* it is — what the
scalaron mass *would* have been — and the proposition states that since
`c(R²) = 0` exactly it has no left-hand side, and that no other heat-kernel
slot can supply an `R²` invariant (mass dimension four). Environment count
preserved; the negative result is now prominent rather than bracketed.

### A4. `prop:a4-cross` — a hole I report rather than fill

The five-sector table's coefficients (`125/4 R_X²`, `2250 R_X`, `40 644`,
`(125/4) G²`, …) are all built on the erroneous `c(R²)`. **The gate record
explicitly leaves the corrected re-assembly unexecuted** —
`SPINOR_A4_STAROBINSKY_ASSEMBLY_v94.md` §5(4) and §6 call it "a mechanical
named follow-up", and `CURRENT_STATE_LEDGER.md` (2026-07-15) lists
"prop:a4-cross re-assembly … = named follow-up".

I therefore did **not** produce corrected numbers. The proposition is restated
*structurally* — which invariants populate which sector, which is exactly what
the O'Neill expansion establishes — with the pure-base sector correct (no
dynamical `R²`; Weyl² + Gauss–Bonnet) and the representation-theoretic content
that is independent of the normalisation retained
(`d₄(SU(4))/d₄(SU(2)_L) = 10`, the `δρ/ρ ~ few×10⁻³` smallness). A new remark
`rem:a4-cross-coefficients-open` states that the cross-sector coefficients are
not derived here, names the specific obstruction (the `E` and `tr Ω²` terms
redistribute across base/gauge/σ-model blocks, so the `30 Ω²` split between
sectors (i) and (iv) requires an assembly this paper does not carry out), and
records that nothing downstream depends on them.

### A5. The `Z₃`-depletion sign inference

**What the body said.** "…the fermionic mode count is depleted by `ΔN = −96` …
and the resulting effective action difference `ΔΓ > 0` favours the trivial
vacuum", with an erratum bracket underneath saying the inference is superseded.

**What it now says.** The depletion alone does not fix the sign: the
regularised relative kernels are *positive*, so on the raw Euclidean
statistics assembly a depletion argument would give `ΔΓ < 0`. `ΔΓ > 0` holds
in — and only in — the stability-selected orientation of
`rem:orientation-status`. Ordering and superselection reading unchanged.
**Authority:** scripts 197/232/233, as cited in the removed bracket.

### A6. Two smaller ones

- `eq:spinc-aps-index-P` / Krein items: the "global negative index is infinite"
  and "single rank-one defect holds per conformal mode" corrections were folded
  into the theorem statements they qualify.
- `prop:cutoff-matching` branch (ii): the "[Erratum flag … at least one of the
  two displayed solutions … is inconsistent as printed]" is restated as a
  plain consistency caveat naming branch (iii) as canonical. **This is a real
  internal inconsistency that remains** — see §8.

---

## 3. Section move

**One move, justified.** `sec:summary` ("Summary of the construction and its
extensions") + `sec:prediction-inventory` ("Consolidated prediction tables"),
a contiguous 680-line block, moved from *before* `sec:quantisation` to
*immediately before* `sec:discussion`.

This fixes structure questions 1 and 2 together with a single clean diff:
the summary no longer sits mid-document with five major sections after it, and
the prediction tables no longer tabulate `Λ_det` ahead of the determinant
stack that derives it. New order: … EW / scalars → quantisation → cosmology →
determinant stack → **summary → prediction tables** → discussion → scope.

The summary's opening note, which described the old order ("Steps 30–31
forward-summarise the quantisation and cosmology … that follow"), was rewritten.

**Considered and not moved, with reasons:**

3. *Determinant stack before cosmology?* **No.** `def:cutoff-status-ledger`
   sits at line 1978 — the cutoff and its status are defined early and derived
   late, which is the standard monograph pattern, so cosmology's use of the
   value is not a forward dependency on an underived result. The stack itself
   depends on the APS/Feynman and BV machinery developed in `sec:quantisation`,
   so moving it earlier would create a genuine break where none exists now.
4. *"Towards dynamics" (44 lines)?* **Kept.** It carries a proposition
   (`prop:Lorentz-embed`) and a remark, and it closes Part I immediately before
   the `PART II: CONDITIONAL EXTENSIONS` banner. It earns section status as the
   Part-I terminus.
5. *Appendix order?* **Not reordered.** 22 appendices, all reached by explicit
   cross-reference rather than read in sequence; reordering is a very large diff
   for no reader benefit. Flagged as a judgement call, not a finding.
6. *Reader guide?* It is a *dependency* map, not a section-order map, so the
   move leaves it correct as written. Verified.

---

## 4. Environment counts

| environment | before | after | Δ |
|---|---|---|---|
| theorem | 85 | 85 | 0 |
| proposition | 180 | 180 | 0 |
| lemma | 24 | 24 | 0 |
| corollary | 27 | 27 | 0 |
| **remark** | **269** | **271** | **+2** |
| definition | 24 | 24 | 0 |
| principle | 5 | 5 | 0 |

**Net +2 remarks, fully itemised:** three added
(`rem:a4-no-scalaron-scope`, `rem:a4-cross-coefficients-open`,
`rem:coercivity-hypothesis-open`), one removed
(`rem:SC249-a4-erratum`, content folded into `prop:a4-starobinsky` and
`rem:a4-no-scalaron-scope`). **No theorem, proposition, lemma, corollary or
definition was removed.**

---

## 5. Forbidden-vocabulary scan

| term | total | **visible** |
|---|---|---|
| superseded | 0 | **0** |
| withdrawn | 0 | **0** |
| retracted | 1 | **0** |
| retraction | 22 | **0** |
| erratum | 7 | **0** |
| errata | 0 | **0** |
| formerly | 0 | **0** |
| no longer claim | 0 | **0** |
| earlier version | 0 | **0** |
| predate | 0 | **0** |
| stale | 0 | **0** |
| retained for the record | 0 | **0** |
| `[Status` (date-stamped) | 0 | **0** |
| `[Updated` | 0 | **0** |
| `[Erratum` | 0 | **0** |
| `2026-XX-XX` date stamps | **0** | **0** |

**Every surviving occurrence is inside `\label{…}` or `\ref{…}` and never
renders** — `rem:susy-retraction` (14 refs),
`cor:physical-spinor-moment-retraction` (4), `rem:eta-sign-erratum` (5),
`rem:order3-shadow-erratum`, `rem:equivariant-refinement-retracted`. Per the
brief's (D) ruling these were deliberately left: renaming touches ~26 sites
plus every cross-reference for zero reader benefit.

25 `[Status …]` remark *titles* survive (e.g. "Status of coupling
unification", "Status of the ν-field"). These are scope statements about the
logical status of a claim — the category the brief says to **keep** — not
editorial brackets. All date-stamped ones are gone.

`gate NNN` in prose: 29 → 0 (converted to `script~\texttt{NNN}` citations).
`sc.NNN`/`SCNNN` in **visible** environment titles: 20 → 0.

---

## 6. Numbers preserved — spot checks

| quantity | value | occurrences |
|---|---|---|
| `Λ_det` | `7.46×10¹⁴` GeV | 39 |
| `M_3` | `5.61×10⁹` GeV | 8 |
| `M_X` | `1.03×10¹⁶` GeV | 25 |
| `m_ρ₃` | `1.96×10¹⁰` GeV | 15 |
| `M_X/Λ` | `√189` | 35 |
| `sin²θ₁₃` | `0.0219895` | 10 |
| `V_CW` | `977/1944` | 15 |
| `C''` | `−553/27` | 1 |
| `r` (Casimir ratio) | `25/106` | 17 |
| `sin²θ₂₃` (labeling-internal) | `0.4888` | 2 |
| `sin²θ₂₃` (row 21) | `[0.5168, 0.5723]` | 2 |
| `κ_x(Λ)` | `0.0286` | 4 |
| `m₁₂²` | `0.9952 w²` | 3 |
| `C_tr` | `31/36` | 8 |
| `λ(Λ_PS)` | `0.0176` | 25 |
| `M_eff` | `1.21×10¹⁴` GeV | present |
| `b''(vector)` | `−232/3` | present |
| `n_s` | `0.9649` | 4 |
| `J` | `3.20×10⁻⁵` | present |
| `tan θ_d` | `0.2086` | 1 |
| `r` (tensor) | `r=0` | 10 |
| **`c(R²)`** | **`125/4` — removed** | **0** |

`m_μ/m_e` at `+0.3%`, `θ̄_tree = 0`, forward `θ̄ ~ 9×10⁻²²`: all present.

---

## 7. Currentness

- **All 22 prediction rows** present in the consolidated tables with matching
  values and statuses, including row 21 (cap-constraint octant
  `[0.5168, 0.5723]`, status `C(cap-repair parametrisation)`) and row 22
  (`r = 0`, status `U` with the extended scope clause).
- **Abstract** checked line-by-line against `PREDICTIONS_LEDGER_v94.md`: all
  headline numbers match, and it is already written in published voice — it
  names the negatives (solar angle and ordering not predicted; gauge-unification
  relation refuted; no inflationary mechanism, hence `r = 0`) without narrating
  their history. Left unchanged; used as the tone reference for the pass.
- **Recent arcs** all represented in the body, not only in remarks: the
  cosmology census chain (scripts 469–486, incl. the anomaly-tower closure at
  `M_eff = 1.21×10¹⁴` GeV), the cap/solar programme (441–476), the octant
  statement (473/476), `r = 0` (479–486).
- **All `U` / `C(item)` / `M` status labels** in the prediction tables intact;
  no conditionality label, negative result, or falsification condition removed.

---

## 8. What I could not resolve — flagged, not guessed

1. **`lem:grav-quadratic-positivity` (§2 A2)** — the coercivity hypothesis is
   not discharged by the corrected coefficients, and the fix is not in the
   record. **This is the item to look at first.** It is a live question about
   the analytic core, not a wording issue.
2. **`prop:a4-cross` coefficients (§2 A4)** — genuinely underived; the gate
   record says so explicitly. Stated as open rather than invented.
3. **`prop:cutoff-matching` branch (ii)** — branches (ii) and (iii) are
   presented as fixed points of the same monotone map, yet (ii) quotes the
   *smaller* `Λ = 7.16×10¹⁴` for the *larger* `D_CW = 0.607`. This was already
   flagged in the file as an unrecomputed erratum; I restated it as a plain
   consistency caveat and left the arithmetic alone. Nothing downstream consumes
   branch (ii), but the two displayed solutions still cannot both be right.
4. **A pre-existing typo fixed:** a doubled "The" at the seam before "The
   historical `T*` instanton-weighted seesaw benchmark" (present in the
   baseline). Corrected.

---

## 9. What still reads as a working record

Honestly: very little in the running prose, and the remaining items are
structural rather than editorial. Three things a reader may still notice.
First, `§sec:scope` and `rem:internal-selection-arc` are organised as *ledgers*
— enumerated inputs, per-item status verdicts, script citations — which is a
deliberate and defensible choice for a paper whose central claim is about
conditionality, but it is a genre a referee may find unusual; it now reads as a
standing dependency ledger rather than a changelog, which is the right side of
the line. Second, the appendices remain in accretion order and several
(`app:scan`, `app:topo-selection`, `app:emergent-susy`) overlap in scope with
body sections that supersede their conclusions parameter-free; each now says so
in published voice, but the duplication is real and a future pass could merge
them. Third, script citations are dense in places — legitimate as pointers to
shipped verification material, but in a few remarks (`rem:internal-selection-arc`,
the cosmology verdicts) the density of `script~\texttt{NNN}` pointers still
signals "laboratory notebook" more than "monograph", and thinning them to one
citation per claim would help. None of these affects correctness or scope
honesty.

---

# Addendum — verification-suite guard sweep

Prompted by discovering that script 231's `T30` guard string-matched against
manuscript **prose** and could therefore be disarmed silently by copy-editing.

## Method, and a correction to it

Two passes were needed, and the first was wrong.

**Static analysis** extracts every string literal membership-tested or counted
against a manuscript-text variable, classifies it LABEL vs PROSE, and diffs
presence against the pre-pass backup. Its first run used an allowlist of
variable names discovered by sampling — and **missed `flat`**, the
whitespace-normalised copy several scripts use. That hid roughly a third of
all anchors. On the strength of that incomplete run I reported "exactly one
regression". **That figure was wrong.**

**Runtime sweep** — executing all 94 manuscript-referencing scripts against
both manuscript versions — is the ground truth, and found five. Two further
harness defects had to be corrected before its output could be trusted: the
first harness omitted the gate-note `.md` files (15 spurious "improvements"),
and the corrected harness still omitted *sibling* `.tex` files such as
`discrete_sector_parameter_free.tex` (5 more).

## Result — runtime sweep, 94 scripts

| outcome | count | |
|---|---|---|
| unchanged | 83 | |
| **real regressions** | **5** | 249, 381, 384, 386, 399 |
| timeout artifact | 1 | 366 (runs 3m43s; harness limit was 240s — exits 0 when given time) |
| harness artifacts | 5 | 425, 478, 489, 494, 497 — read sibling `.tex` files absent from the harness |

Plus **265**, which failed both before and after (so shows as "unchanged") but
in which my pass broke one check, 29/1 → 28/2. **Six scripts touched in total.**

Corrected static analysis (with `flat` included): 43 scripts carry anchors,
332 anchors total.

| anchor kind | total | broken by this pass |
|---|---|---|
| **LABEL** | 92 | **0** |
| PROSE | 237 | 9 |

**92 of 92 label anchors survived ~350 prose edits. Every breakage is
prose-anchored.** That is the actionable finding, and it is what the `T30`
re-anchoring was based on.

## All six failures are the same phenomenon

Not one is a physics failure. Every failing check audits the **presence of
changelog or status language** that this pass was commissioned to remove:

| script | failing check anchors on |
|---|---|
| **249** | that `c(R²)=125/4` sites *exist* and are confined to the a₄/inflation sector — now **0 occurrences**, because the correction was completed rather than bracketed |
| **265** | `"is retracted"` + `"over-permissive random-momentum"` (the latter also split across a line break by my rewrite) |
| **381** | `"explicit retraction of the former N=1-multiplet argument"` |
| **384** | `"[Status 2026-07-30 …]"` bracket; `"either now suffices"` |
| **386** | `"promoted 2026-07-30"`, `"no longer determines it"`, `"[Promotion note 2026-07-30 …]"`, supersession recorded |
| **399** | `[Status: OPEN.]`, `"… are superseded"`, `"retracted scalar-spherical value"` ×3, `"Superseded; retained as a pointer"`, a dated move comment, and the dated `sec:EW-caveats` bracket |

That last one is quoted **verbatim in the task brief as a ✗ REMOVE example**.
Script 249's case is the sharpest: it fails because the erratum it was
policing has been *discharged*, which is the outcome the erratum wanted.

The guarded **facts** all survive, restated in published voice — the open
items are still marked open, the scalar-spherical values are still marked
proxies, the lens-proxy thresholds are still recorded as inapplicable at
`p=3`, `sec:EW-caveats` still separates its open caveat from its settled ones.

## Disposition — all six re-anchored

Every guard broken by this pass has been re-anchored onto a surviving
statement, following one rule: **where the guarded fact survives, move the
anchor to a label plus a substantive phrase; where the guarded object was
itself a changelog artifact, drop that conjunct and narrow the check to the
fact that remains.**

| script | before | after | what changed |
|---|---|---|---|
| **231** | 30/30 | **31/31** | `T30` → label + technical term; `T20`/`T28` updated for `A_reg` derived; new `T26b` manuscript-readable guard |
| **249** | 23/24 | **26/26** | blast-radius check inverted: `4 ≤ n(125/4) ≤ 40` → **`n == 0`**, plus new checks that the corrected result (`eq:a4-gamma-zero`) and the scope remarks are present |
| **265** | 28/2 | **29/1** | `D5` → `"over-permissive"` + `"random-momentum"` + `"not a genuine hit"` |
| **381** | fail | **all pass** | `S7` → `rem:susy-retraction` label instead of `"is therefore retracted"` |
| **384** | fail | **all pass** | `C9` → label + the numbers (`η(3) = −3/16`, integrality `1/2`, spectral flow) instead of the dated bracket |
| **386** | 6/13 | **13/13** | seven guards re-anchored onto the published-voice statements |
| **399** | 7/15 | **15/15** | eight guards; five re-anchored, three narrowed after dropping changelog conjuncts |

Three conjuncts were **deliberately dropped**, not re-pointed, because what
they guarded no longer exists by design: 399's `P5` dated move comment,
`P6`'s `"Superseded; retained as a pointer"` opener, and `F4`'s dated
`sec:EW-caveats` status bracket. Each check was narrowed to the substantive
fact and its description records why.

## Validation — the guards are live, not vacuous

Re-anchoring is worthless if the new anchors always match. Every new anchor
was tested by **removing it from the manuscript and confirming the script
fails**:

| script | mutation | result |
|---|---|---|
| 249 | strip `eq:a4-gamma-zero` | fails ✓ |
| 249 | **re-inject `125/4`** | fails ✓ |
| 381 | strip `rem:susy-retraction` | fails ✓ |
| 384 | strip spectral-flow statement | fails ✓ |
| 386 | strip convention-load statement | fails ✓ |
| 399 | strip open-problem statement | fails ✓ |
| 399 | strip scalar-spherical proxy marking | fails ✓ |
| 265 | strip `"not a genuine hit"` | fails ✓ |
| 231 | strip `rem:internal-selection-arc` | fails ✓ |

**Vacuous guards: 0 / 9.** The `125/4` injection test is a net gain: 249's old
bounded-count check could not detect the erroneous value *returning*, and the
new one does.

## Final state

Static sweep, 43 scripts / 335 anchors: **broken by this pass — 0.**

All six scripts exit 0 except **265**, which remains at **29 PASS / 1 FAIL**
— its exact pre-pass state. The single failure is `D3`, which asserts the
manuscript contains `"order-3 image has a 3-dimensional compact shadow"`, a
claim `rem:order3-shadow-erratum` now explicitly **denies**. That guard
predates the order-3 retraction and is stale physics-side, not editorial.
Left untouched: reconciling it is a content decision.

**Pre-existing broken anchors — resolved separately below.**

## Standing recommendation

Anchor guards on `\label{}` names and stable technical terms, never on prose.
92/92 label anchors survived ~350 prose edits; the 9 that broke were all
prose. A one-line convention note in the scripts README prevents recurrence.
Second-order: any before/after harness here must copy the **entire** `v94`
tree — three rounds of false results came from omitting, in turn, the `.md`
notes, the sibling `.tex` files, and the `flat` variable name from the static
analyzer's allowlist.

---

# Addendum 2 — the pre-existing broken anchors

## The "43" was a static-analysis figure, not a failure count

Runtime is ground truth. Of the 18 scripts carrying statically-flagged dead
anchors, **only five actually failed**: 242, 243, 265, 268, 389. The other 13
exit 0 — their flagged anchors are either analyzer unescaping artifacts (raw
strings containing `\a`, `\t`, `\b`) or occurrences in non-gating positions.
All five real failures are now fixed; **every one of the 18 scripts exits 0.**

## One of them was a real manuscript defect, not anchor rot

**`389` T1 — the abstract was missing a conditionality label.** The guard
required the abstract to qualify the `m_μ/m_e` claim as model-conditional.
Prediction-ledger **row 7** is status **M — permanently model-conditional**
("the `V_CW` normalization is a MODEL POSTULATE … this label is final, not
pending"). The abstract listed it among unqualified *"Forward outputs"*,
alongside genuinely forward results, with no label. The prediction table
carries the label correctly (`"0 add.; forward, model-conditional"`); the
abstract did not.

The guard had been failing since the abstract rewrite and was correctly
reporting a real gap. **This is also a miss in my own §6 currentness check** —
I compared the abstract against the ledger and reported a match. It did not
match on row 7.

**Fixed in the manuscript**, minimally:

> …the lepton mass ratio `m_μ/m_e` at +0.3% **(model-conditional: its
> normalisation is a declared model postulate, not a derivation)**, and
> `m_H ≈ 125 GeV` given the electroweak scale and one interface datum.

This restores a conditionality label, which non-negotiable #2 of the brief
requires. Flagging it prominently because **it is a change to the abstract**.

## The other four

| script | check | why it broke | disposition |
|---|---|---|---|
| **242** | T24 | required `"Conditional on … $A_{\rm reg}/G_{\rm ind}$"` — a conditionality that no longer exists, `A_reg` being a theorem twice over | re-anchored to `thm:cover-family` + `thm:two-form-forcing` + `rem:family-not-gauged-status` (same fix as 231's `T20`/`T28`) |
| **243** | T23 | phrasing drift: manuscript says *"invokes no finite algebra or internal Hilbert space"*, guard wanted *"No such finite algebra, no internal Hilbert space"* | re-anchored to the surviving phrasing + `rem:spectral-scope` |
| **268** | D7, G3 | notation drift: `τ_{F,spin}` → `τ_sp`; *"off-vacuum five-term family"* → the *"Unchanged walls"* list | re-anchored to `thm:semifinite-plancherel-vacuum` and the walls list |
| **389** | T5 | the quantified 45-sector residual (`ŷ₄₅ ≈ 0.6`) is **gone because it was eliminated** — script 398's exhaustive scan shows no `45–45–Φ`, `45–45–H₁₅` or `16–45` invariant exists | re-anchored to the stronger outcome: discharge **by refutation** |
| **265** | D3 | asserted the manuscript *carries* an order-3 compact shadow; that claim was **reversed** (sc.266/267) and the manuscript now denies it | re-anchored to the current statement + the surviving location fact. **265 is now 30 PASS / 0 FAIL** |

`389` T5 and `249`'s `125/4` check are the same species as each other: guards
that fail because the thing they policed was *discharged*. Both now assert the
stronger post-discharge state.

## Validation

Every new anchor was tested by removing it from the manuscript and confirming
the script fails: **7/7 fire, 0 vacuous** (242, 243, 268 ×2, 389 ×2, 265) —
on top of the 9/9 from Addendum 1.

Manuscript rebuilds **0 errors, 0 undefined references, 444 pp** after the
abstract change.

## Residual

35 anchors remain statically flagged. Every one sits in a script that exits 0,
so none is a live guard failure; they are analyzer artifacts and non-gating
occurrences. They are not worth chasing, but the static tool over-reports and
should not be read as a defect count without a runtime cross-check.

---

# Addendum 3 — final full-suite confirmation

Full 94-script runtime sweep against the final manuscript, 600 s per script
(generous enough to avoid the 366 timeout artifact of the earlier run).

| | pass | fail |
|---|---|---|
| pre-pass baseline | 79 | 15 |
| **final** | **89** | **5** |

**Repaired: 10. Regressed: 0.**

The baseline's 15 failures include **5 harness artifacts** (425, 478, 489,
494, 497 — the incomplete "before" tree lacked sibling `.tex` files), so the
true pre-pass failure count was **10**. Five of those were the pre-existing
broken guards, now fixed (242, 243, 265, 268, 389). Five remain.

The five scripts I broke and then re-anchored (249, 381, 384, 386, 399)
correctly net to unchanged: they passed before and pass now.

## The five remaining failures are pre-existing and untouched

| script | verdict |
|---|---|
| **267** | *"SPECTRAL REDIRECT FAILS PROJECTOR/CIRCULARITY GATE; PS CONNECTION NOT DERIVED"* (40 PASS / 3 FAIL) |
| **435** | *"THE N=55 GLOBAL S³/T\* BRANCH IS HIGHLY VISIBLE, NOT WASHED OUT"* |
| **437** | *"PRIMITIVE FLAT Z₃ TRANSPORT IS OBSTRUCTED; S⁴/T\* IS NOT A FREE SMOOTH SADDLE"* |
| **402** | solar tension propagation, 5/8 checks |
| **427** | one-knob merge audit |

Three of these (267, 435, 437) plainly encode **established negative results
that the manuscript records** — the undelivered Pati–Salam connection, the
reversed visibility inequality, and the absence of a free `Γ`-action on `S⁴`.
Their non-zero exit is the finding, not a defect. 402 and 427 were not
diagnosed here; both are unchanged from the baseline and neither was touched
by this work.

**Conclusion: the editorial pass leaves the verification suite in a strictly
better state than it found it — no regressions, five previously-broken guards
repaired, and every guard touched validated by anchor-stripping.**
