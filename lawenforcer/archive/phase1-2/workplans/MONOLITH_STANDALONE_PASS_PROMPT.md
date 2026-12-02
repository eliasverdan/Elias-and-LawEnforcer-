# Task brief: convert the monolith from a working record into a standalone monograph

You are taking over a 446-page physics monograph that has accumulated ~490
numbered research "gates" of history. It currently reads like a living
laboratory notebook: it narrates its own corrections, carries superseded
results next to the remarks that overturn them, and is stamped with dates,
script numbers and status brackets.

**Your job is to make it read as if it had been written once, correctly, and
published in a single pass** — while remaining exactly as honest about its
scope as it is now.

---

## 0. Orientation

| item | value |
|---|---|
| file | `v94/sm_from_lorentzian_metrics_standalone_clean.tex` (~1.8 MB, 446 pp) |
| build | `pdflatex` twice; must end **0 errors, 0 undefined references** |
| self-contained | yes — no bibliography database, no graphics, no `\input` |
| authoritative state | `v94/PREDICTIONS_LEDGER_v94.md`, `v94/CURRENT_STATE_LEDGER.md`, `v94/SCRIPT_NUMBER_LEDGER.md` |
| proof notes | ~314 `*_GATE_v94.md` / `*_v94.md` files in `v94/` |
| verification suite | `v94/scripts/` (531 files) |

**Before touching anything:** make a dated backup
(`.bak_<date>_pre_standalone_pass`). Work in passes. Build after every pass.
Never let the file sit in a non-building state at the end of a pass.

### The key reassurance, which resolves the obvious tension

You may worry that removing "this was retracted" language destroys the
programme's honesty. **It does not.** The complete history — every
retraction, every correction, every negative result, with dates and script
numbers — lives permanently in `CURRENT_STATE_LEDGER.md`, the gate documents
and the script ledger, **all of which ship inside the same deposit archive**.

The paper does not need to carry its own changelog. A published monograph
states *what is true and what is conditional*. It does not narrate *how its
authors changed their minds*. Both documents exist; let each do its job.

---

## 1. The distinction that governs every edit

This is the most important section of this brief. Get this wrong and you will
either leave the job undone or destroy the paper's integrity.

**REMOVE — process narration.** Statements about the document's own history:
what an earlier draft said, what was withdrawn, when it changed, which gate
changed it.

> ✗ "The former induced-regular-bundle premise `A_reg` is correspondingly
> derived and demoted; see Remark 3.4."
> ✗ "[Status (2026-07-31): caveats (a)–(c) below predate the field-identity
> resolution and are retained for the record.]"
> ✗ "This coefficient rested on an exact sign erratum; the corrected value is…"
> ✗ "Full statement superseded."

**KEEP — scope and conditionality.** Statements about the *logical status of a
claim in the finished theory*. These are the paper's greatest asset.

> ✓ "This chain is unconditional given the two postulates of §1."
> ✓ "Conditional on the named interface datum `m₁₂²`."
> ✓ "The solar angle and the neutrino ordering are not predicted."
> ✓ "A derived gauge-unification relation is refuted by the measured
> couplings; we record this as a quantified negative."
> ✓ "This is a model postulate, not a derivation."

**The test to apply to every candidate edit:**

> Would this sentence still make sense, and still be worth printing, if this
> paper had been written correctly the first time?
>
> - *Yes* → it is a scope statement. **Keep it.**
> - *No, it only makes sense as a record of change* → **remove it**, after
>   making sure the body states the correct thing.

**Negative results are results, not retractions.** "We find no inflationary
mechanism at any heat-kernel order, hence predict r = 0" is a finding and must
survive prominently. "The inflation section previously claimed Starobinsky
inflation; this is now withdrawn" is narration and must go. Same physics,
different voice.

---

## 2. The four pathologies, in order of risk

### A. Superseded content still stated as current, corrected only elsewhere — **HIGHEST RISK, DO FIRST**

This is not an editorial problem. It is a **correctness** problem, and it
requires real mathematical work.

**Worked example — the one you must handle first.** Around line 13133,
`prop:a4-starobinsky` derives, displays and *proves*:

```latex
\begin{equation}\label{eq:a4-R2}
  c(R^2) \;=\; \frac{125}{4} \;=\; 31.25
\end{equation}
```

with a three-line breakdown `+5, +15, +45/4` using the endomorphism
`E = +R_Y/4`. A reader proceeding linearly meets this as an established
proposition with a proof.

It is **wrong**. Script 249 established that under the proposition's own
quoted Gilkey convention `P = −(Δ+E)`, the Lichnerowicz endomorphism is
`E = −R_Y/4`, so the middle term is `−15`, not `+15`; and — decisively — the
anomaly-basis coefficient `γ = t₁ + (t₂+t₃)/3 = 0` **exactly**, so there is no
dynamical `R²` term at `a₄` order at all. The correction currently lives in
`rem:SC249-a4-erratum`, far from the proposition it overturns.

**The fix is not to delete the remark.** It is to:

1. rewrite the proposition so it derives the correct result (`E = −R_Y/4`,
   the `γ = 0` conclusion) with a correct proof;
2. carry the physical consequence into the body where it belongs — there is
   no scalaron at this order;
3. *then* delete the erratum remark, because it no longer corrects anything;
4. repair every downstream consumer that used `125/4` or assumed an `R²`
   term.

**Find every instance of this pattern.** Grep for `erratum` (40 hits),
`superseded` (47), `withdrawn` (47), `retracted` (35) and read *what each one
is correcting*. Wherever a correction sits apart from the thing it corrects,
the body is currently wrong and must be fixed before the correction machinery
is removed.

> **Rule: never delete a correction until the body states the corrected
> result.** If you cannot determine the corrected result with confidence from
> the gate documents, stop and report it rather than guessing.

### B. Editorial brackets — mechanical, low risk

17 date-stamped brackets of the form `[Status (2026-07-31): …]`,
`[Erratum 2026-07-13: …]`, `[Updated 2026-08-04, gates 441–442: …]`.

Each one either (i) contains a correction that belongs in the body — fold it
in, per (A) — or (ii) is pure bookkeeping — delete it. None survive as-is.

Note `sec:EW-caveats` (~line 8747): an entire subsection preserved with
"predate the field-identity resolution and are retained for the record."
Either state the current caveats plainly, or delete the subsection if the
current statements elsewhere already cover it. Do not keep a subsection whose
own header says it is obsolete.

### C. Historical prose — moderate risk, high volume

~200 instances of `formerly`, `no longer`, `earlier version`, `previously`,
`is now`, `now derived`, `corrected`. Most are one-clause rewrites.

> ✗ "$G_{\rm geom}$ is *withdrawn* — collapsing the colour $A_2$ alongside the
> cap $E_6$ would force the full $E_8$ contraction…"
> ✓ "Colour is realised in the fibre/Wilson sector. It cannot be carried by
> collapsed K3 classes: collapsing $A_2$ alongside $E_6$ forces the full $E_8$
> contraction, whose link $S^3/2I$ has trivial abelianisation and so admits no
> deck $\mathbb{Z}_3$."

Note what the good version keeps: the whole mathematical content, including
*why the alternative fails*. A published paper may absolutely say "route X is
impossible, here is the obstruction." It simply does not add "…which is why
we abandoned it in July."

### D. Internal jargon — lowest risk, do last

- **Labels are invisible to readers.** `\label{rem:SC249-a4-erratum}` never
  renders. Renaming labels is cosmetic, touches ~26 sites plus every `\ref`,
  and risks breaking cross-references for zero reader benefit. **Lowest
  priority. Skip unless everything else is done and verified.**
- **Remark titles ARE visible** and do render. `\begin{remark}[Both named
  inflation-revival routes are closed (SC469, SC471)]` prints that title.
  These must be de-jargoned: → `[No inflationary mechanism at any
  heat-kernel order]`.
- **Script citations may stay.** `script~\texttt{469}` is a pointer to
  verification material shipped in the same archive — legitimate and good
  practice, like citing supplementary data. Keep them, but drop narrative
  framing ("gate 483 later showed…" → state the result).
- **"gate NNN" in prose** (31 instances) is internal vocabulary. Remove or
  convert to a script citation.

---

## 3. Non-negotiables

1. **Do not change any number, formula or proof** except where fixing a
   documented error under (A) — and then only to the value the gate documents
   establish, cited in your report.
2. **Do not remove a conditionality label.** Every `U` / `C(item)` / `M`
   status, every "given the postulate that…", every "this is anchored, not
   derived" stays.
3. **Do not remove a negative result.** Restate it in published voice.
4. **Do not remove the prediction table or any falsification condition.**
5. **Do not silently drop a theorem, proposition, lemma or corollary.** Count
   them before and after; every removal must be justified in the report.
6. **Do not invent content** to paper over a gap. If a correction leaves a
   hole you cannot fill from the record, report it.
7. **Build must end 0 errors, 0 undefined references** after every pass.

---

## 4. Method

Work in this order. Build and spot-check after each pass.

| pass | work | risk |
|---|---|---|
| **0** | **Audit only — no edits.** Classify all ~200 process-language sites into (A) hidden-correction / (B) bracket / (C) prose / (D) jargon. Produce the inventory as a file. For every (A), record: what the body currently says, what the correct statement is, and the gate document that establishes it. | — |
| **1** | Fix all (A) sites: correct the body, then remove the correction machinery. One at a time; build between clusters. | high |
| **2** | Remove/fold all (B) editorial brackets. | low |
| **3** | Rewrite (C) prose into published voice. | moderate |
| **4** | De-jargon visible remark titles; remove "gate NNN" narration. | low |
| **5** | Structure review (§5). | moderate |
| **6** | Currentness check (§6). | moderate |
| **7** | Final verification (§7). | — |

The file is too large to read linearly. Work grep-driven and
section-by-section; the section map in §5 is your index.

---

## 5. Structure review

Current top-level order (line numbers):

```
 146 Introduction                       9225 Consolidated prediction tables
 539 Reader guide and theorem map       9551 Quantisation of the bundle theory
 820 The bundle of Lorentzian metrics  12998 Cosmological implications
 846 The DeWitt family                 17023 Determinant theorem stack / cutoff
 891 Geometric setup                   18421 Discussion and outlook
1289 Trace-reversal involution         19508 Scope and limitations
1324 Structure group and Pati--Salam   20042 [APPENDIX ×22]
1348 Weyl spinors / PS generation
1364 Identification with SM fermions
1374 Geometric localisation of forces
1643 Why the trace-reversed metric
1728 The natural connection
2128 What metric geometry reaches
3551 Compact reduction
3703 Towards dynamics
3748 K3 index completion / E6 boundary
7970 Topological symmetry breaking
8339 Electroweak breaking
8777 Scalar content and predictions
8869 Summary of construction/extensions
```

**Answer these, then act on your conclusions:**

1. **Prediction tables (9225) sit before quantisation, cosmology and the
   determinant stack** — i.e. they tabulate results not yet derived, including
   the cutoff `Λ_det` that §17023 establishes. Should they move after the
   determinant stack?
2. **"Summary of the construction and its extensions" (8869) sits mid-document**
   with five major sections after it. Is it a summary, or should it be folded
   into the Introduction / Discussion?
3. **The determinant stack (17023) comes after cosmology (12998)** but supplies
   `Λ_det`, which cosmology and the flavour sector both consume. Should it
   precede them?
4. **"Towards dynamics" (3703)** is a short section wedged between the
   reach analysis and the K3 construction. Does it earn section status?
5. Is the **appendix order** logical (currently ~22 appendices in accretion
   order)?
6. Does the **Reader guide (539)** still describe the document as reorganised?

**Constraint:** moving a section is a large diff. Only move where the reading
order is genuinely broken (a result used before it is derived). Prefer the
minimal set of moves. Report each move and its justification.

---

## 6. Currentness

Authority order, highest first:

1. `PREDICTIONS_LEDGER_v94.md` — the 22 prediction rows and their statuses
2. `CURRENT_STATE_LEDGER.md` — reverse-chronological; **later entries
   override earlier ones**
3. `SCRIPT_NUMBER_LEDGER.md` — per-script results
4. individual `*_GATE_v94.md` proof notes

**Checks to run:**

- Every prediction-ledger row (1–22) appears in the paper's consolidated
  tables with a matching value and status.
- The abstract's claims match the ledger. (The abstract was rewritten
  2026-08-05 and is current — use it as the reference for tone and for what
  the paper's headline claims are.)
- Recent arcs are represented in the body and not only in remarks: the
  cosmology census chain (scripts 469–486), the cap/solar programme
  (441–476), the octant statement (473/476), `r = 0` (479–486).
- No paper claim contradicts a later gate verdict. Where the body still
  asserts something a later gate refuted, that is a pathology-(A) site.

---

## 7. Verification before you report done

| gate | requirement |
|---|---|
| build | `pdflatex` ×2 → **0 errors, 0 undefined references** |
| environment counts | count `\begin{theorem|proposition|lemma|corollary|remark|definition}` before and after; every net removal itemised and justified |
| forbidden vocabulary | `grep -ci` for: `superseded`, `withdrawn`, `retracted`, `retraction`, `erratum`, `formerly`, `no longer claim`, `earlier version`, `predate`, `stale`, `retained for the record`, `\[Status`, `\[Updated`, `\[Erratum` → expected **0**, with any survivor individually justified |
| numbers preserved | spot-check ≥20 key values against the ledgers (e.g. `Λ_det = 7.46e14`, `M_3 = 5.61e9`, `M_X/Λ = √189`, `sin²θ₁₃ = 0.0219895`, `m_μ/m_e +0.3%`, `sin²θ₂₃ ∈ [0.5168, 0.5723]`, `r = 0`, `V_CW = 977/1944`, `C'' = −553/27`) |
| reads correctly | read the Introduction, one mid-body section and Scope end-to-end as a new reader. No sentence should reference the document's own history |
| conditionality intact | every `U`/`C(item)`/`M` status still present in the prediction tables |

---

## 8. Deliverables

1. The edited `sm_from_lorentzian_metrics_standalone_clean.tex`, building
   clean.
2. The rebuilt PDF.
3. `STANDALONE_PASS_REPORT.md` containing:
   - the pass-0 inventory, classified;
   - **every pathology-(A) correction**: what the body said, what it now says,
     and the gate document authorising the change — this is the most important
     part of the report, since these are substantive changes to stated
     mathematics;
   - every section move with justification;
   - environment counts before/after and every net removal justified;
   - forbidden-vocabulary scan results;
   - **anything you could not resolve from the record**, flagged explicitly
     rather than guessed.
4. A one-paragraph statement of anything you believe is still wrong or still
   reads as a working record, so the author knows what remains.

---

## 9. Standing instruction

If you find a genuine error in the physics or mathematics that is *not* already
documented in the gate record — as opposed to an already-known correction being
folded in — **do not fix it silently and do not paper over it.** Report it
prominently. The programme's convention is that discovering an error is a
result, and it is recorded as one.
