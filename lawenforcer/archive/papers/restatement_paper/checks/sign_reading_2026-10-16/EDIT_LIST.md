# Where the sign comes from, and what it means: a draft remark for the restatement (16 October 2026)

*Status: APPLIED on 16 Oct on the author's instruction (`apply_draft.py --really --scope`; 41 pp; committed 1f8eeef),
without the referee pass recommended below. The restatement's submission draft of 22 Oct supplies that pass
(`restatement_paper/submission_draft_2026-10-22/working/REFEREE_2026-10-22.txt` §7: fit for submission after its
batch 3). Drafted by a side session that brought the record in line with the 15–16 Oct λ-line results; the text below
is the draft as it stood, against the committed text of 6efa277 (sha256 f20331aa…).*

## Why it is not applied

- The brief said to draft the remark, and to apply it only if no other session was editing `restatement.tex`. None was
  on 16 Oct: the only running session in the repository was working in `gauge_metric_paper/`.
- It is still left as a draft, for two reasons.
  - Its first item rests on the extension study's D5 (`gauge_metric_paper/extension_2026-10-15/REPORT.md`), which is
    exploratory, unrefereed and not in the gauge-metric paper's fourth version. The argument is elementary and the
    remark gives it in full, but it is a new claim in the paper.
  - The record's restatement changes of this weight went through a referee pass first (10 Oct, 12 Oct).
- So it waits for the author's go-ahead. A referee pass is recommended.

## What the remark says

`rem_sign.tex`, Remark `rem:sign`, placed right after Remark `rem:lambda` in Section 2. Three items:

1. **It needs the full diffeomorphism group.** The conformal mode is the n-th negative direction because the gauge
   planes are n-dimensional (`cor:conformalsign`). For unimodular gravity (TDiff), the gauge planes
   {k⊙ξ : ⟨k,ξ⟩ = 0} are null for every G_λ, so condition (a) fixes nothing. Adding the Weyl rescalings (WTDiff)
   forces λ = −1/n, with g in the radical. Diff × Weyl has no solution. Both restricted formulations leave the (6,3)
   form on V₀, whose compact type su(4) ⊕ su(2) makes the 16 vector-like (`rem:volume`). The proof is the identity in
   the proof of `thm:gauge` plus G_λ(g,g) = n(1+nλ). Source: REPORT D5, D5′ (exact).
2. **It holds in Euclidean signature, read over complex covectors.** (P) over complex null covectors gives G_{−1/2} for
   any nondegenerate complex metric. The frame change diag(1,i,i,i) makes the Lorentzian and Euclidean statements one
   polynomial identity. It fixes the sign, inertia (9,1), but not a contour. Source: gauge-metric paper, fourth
   version, Prop 3.6, Rem 3.7 (refereed).
3. **What it means, for Λ ≤ 0.** The Schur complement over a Euclidean gauge plane is the Liu–Marolf–Santos slice
   metric. Its pencil with the Fierz–Pauli symbol gives ρ = (2−n)(1+λ)/(1+nλ) on the conformal mode, so agreement with
   thermodynamics needs ρ > 0, i.e. −1 < λ < −1/n, at the level of the symbol, and ρ = 1 at −½. Sufficiency rests on
   LMS's numerics, for Λ ≤ 0. For Λ > 0 the conformal-Killing gauge modes on Sⁿ have negative norm throughout the
   window, so the rule's premise fails. Source: fourth version, Thm 6.3, Cor 6.4, Rem 6.5 (refereed).

A closing sentence: the value −½ has no on-shell consequence (fourth version, Sec. 10); the selection results use only
the sign. These are statements about the gravitational field.

What it leaves out on purpose:
- the de Sitter cavity results (`gauge_metric_paper/lms_positive_lambda_2026-10-15/` and the Laplace-last verdict in
  `…/lms_microcanonical_representative_2026-10-15/`), which find no α at which the rule agrees for cosmological
  horizons. They are exploratory and unrefereed. If the author wants them, the sentence would be: "Exploratory tests on
  de Sitter cavities find that no value of λ in the window restores agreement for cosmological horizons", cited to a
  research-record bibitem;
- the covariant-contour theorem (`spectral_route_2026-09/notes/covariant_contours_2026-10-15/NOTE.md`, CC05.e). The
  remark makes no claim about the observer, and the optional S6 below only scopes the name.

## Files

| file | purpose |
|---|---|
| `rem_sign.tex` | the remark, with a comment header (the apply script drops the `%` lines) |
| `apply_draft.py` | edits S1–S5, and S6–S7 with `--scope`, at exact anchors of 6efa277; refuses to run twice; refuses the repository file without `--really` |
| `EDIT_LIST.md` | this file |

## Edits

| # | where | change |
|---|---|---|
| S1 | `rem:lambda`, last sentence; then a new remark | "For a Euclidean base, condition (a) is empty over real covectors, while condition (b) with M = g⁻¹, and condition (a) read over complex null covectors (Remark rem:sign), still give G_{−1/2} …". Then Remark `rem:sign` between `rem:lambda` and `prop:volume` |
| S2 | `rem:lambda`, "The chain", last bullet | "Every other known route to λ that yields a value adds a dynamics and one choice …, and agrees at the choice the condition singles out, except the self-dual co-metric outside four dimensions; the Euclidean contour rule of Remark rem:sign yields only a window." This is the fourth version's corrected headline (its referee item M2); the current sentence is the third version's |
| S3 | Section 1.4 | (A1)–(A30) becomes (A1)–(A31) |
| S4 | Appendix A | new row A31: REPORT D5/D5′ (`gm_extension_checks.py`, exact) and the fourth version's ancillary checks (134) |
| S5 | bibliography | `GaugeMetric`: "third version, 12 October 2026" becomes "fourth version, 15 October 2026". The restatement's two numbered citations of it, Prop. 7.4 and Rem. 9.1, keep their numbers in the fourth version (checked against `gauge_metric.aux`). New bibitem `LMS`, as in the fourth version's bibliography |
| S6 (optional) | `rem:lambda`, "The observer" | "the observer's Euclideanisation (the Wick rotation followed by the flip of the trace, one contour for every momentum) is a polarisation …". It scopes the name as the covariant-contour note's §6 item 9 asks. The two later uses (`sec:type` l.797, `sec:finitegeom` l.1168) are cited to Reading A as definitions and need nothing |
| S7 (optional) | `rem:volume`, last paragraph | after "unimodular ones included.": "What forces the sign of its conformal direction is the full diffeomorphism group (Remark rem:sign)." |

## Scratch build (16 Oct)

The script was run on two copies of the committed text in the session's scratch folder, never on the repository file.
Each copy was built with MiKTeX `pdflatex`, three passes.

| copy | pages | log |
|---|---|---|
| S1–S5 | 41 (40 before) | no warning, no undefined reference or citation, no overfull box |
| S1–S7 (`--scope`) | 41 | the same |

- Both logs keep the committed build's two underfull boxes, at the same badness (1960 and 1067). They sit in the same
  paragraphs, 48 lines lower (50 with `--scope`).
- The remark is Remark 2.11, on p. 9. Section 2 shifts by one after it: `prop:volume` 2.11 → 2.12 and `rem:volume`
  2.12 → 2.13. Section 3 onwards keeps its numbers.
- The guards were tested: a second run on the same copy refuses (the label exists), and a run without `--target`
  refuses the repository file.

## To apply

1. From this folder: `python apply_draft.py --really` (add `--scope` for S6–S7). It writes
   `../sign_reading_2026-10-16_manifest.json` with the hashes before and after.
2. Build: `pdflatex restatement.tex`, three passes from a clean folder. Check the log as above.
3. QA in the record's pattern (`../restatement_delivery_2026-10-15_martin.py`): the log is clean, `rem:sign`, `LMS` and
   A31 resolve, and the page count is 41.
4. Bookkeeping:
   - PAPERS.md: the RS row (pages, PDF date, content) and the restatement section's "Drafted, not applied" bullet;
   - START_HERE.md: the λ-line entry ("drafted, not applied");
   - `restatement_paper/README.md`.
5. A referee pass first is recommended (above).

## Sources

- `gauge_metric_paper/gauge_metric.tex`, fourth version: Prop 3.6, Rem 3.7, Thm 6.3, Cor 6.4, Rem 6.5, Sec. 10; its
  `REFEREE_2026-10-15_v4.txt` and `gauge_metric.aux` (numbers).
- `gauge_metric_paper/extension_2026-10-15/REPORT.md` D5 and `gm_extension_checks_log.txt` (D5, D5′).
- `restatement_paper/restatement.tex`: `thm:gauge` (the identity in its proof), `prop:inertia` (V₀ is (6,3)),
  `cor:conformalsign`, `rem:lambda`, `rem:volume`.
- `spectral_route_2026-09/notes/covariant_contours_2026-10-15/NOTE.md` §6 item 9 (for S6).
- `spectral_route_2026-09/notes/dynamics_blueprint_2026-10/SPEC.md`, K1 and K4 (16 Oct), which carry the same content
  for the outer-theory specification.
