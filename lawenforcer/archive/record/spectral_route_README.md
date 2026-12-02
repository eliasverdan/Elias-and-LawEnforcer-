# Spectral route (phases III–IV, 14–23 September 2026)

**Status: ACTIVE, waiting for an author decision.** This folder holds the
programme's newest line of work: the Lorentzian finite spectral triple read
from the DeWitt fibre, the Standard Model from a compatible complex structure,
a series of dynamical models, an independent audit on 22 Sep, and the
missing-ingredients panels and two-region test of 22–23 Sep.
- The audit tested every dynamical route it listed inside the construction and
  found that none selects the Standard-Model-preserving vacuum. See
  [`SUMMARY_2026-09-22_return.md`](SUMMARY_2026-09-22_return.md).
- The panels (`notes/missing_ingredients_2026-09-22/`) found why: the walls are
  one Schur-convexity wall, and the lock theorem shows that, in flat space
  with constant fields and the bidoublet off, a spectral action with an
  admissible cutoff can prefer the SM vacuum only with
  a gauge ghost below about 2m_R. They
  identified the one vacuum datum with the KO-6 paper's premise D5 (not new),
  found no principle that derives it, and reduced it to one bit.
- The two-region boundary test
  ([`RESULTS_2026-09-23_two_region_boundary.md`](RESULTS_2026-09-23_two_region_boundary.md))
  FAILS, which closes the boundary line.

See [`../START_HERE.md`](../START_HERE.md) for how this fits the whole
programme, and for the full list of closed routes.

The open decision has two options (`notes/missing_ingredients_2026-09-22/SYNTHESIS.md`
§5, and §2 of the same folder's `ADDENDUM_2026-09-23b_D5.md`):
- **(a)** declare the vacuum through the D5 hard constraint ("the
  right-handed Majorana mass is carried by a single state per family, and the
  other seven right-handed states are protected by the unbroken symmetry"),
  list the remaining inputs, and reduce the claims; or
- **(b)** declare a new bosonic functional and test it with the engines here.
  It must evade the lock theorem: no fermion-induced functional supplies the
  sign without a gauge ghost. A multi-trace term is not enough by itself: what is needed is
  the Li sign, a negative purity-type single trace held up by a dominant
  double trace.

## Read in this order
1. `SUMMARY_2026-09-22_return.md`: one page.
2. `notes/missing_ingredients_2026-09-22/README.md`, then that folder's
   `SYNTHESIS.md` (22 Sep) read through its two addenda,
   `ADDENDUM_2026-09-23_other_side.md` and `ADDENDUM_2026-09-23b_D5.md`: the
   one wall, the lock theorem, the vacuum datum D5 and the remaining inputs.
3. `RESULTS_2026-09-23_two_region_boundary.md`: the frozen protocol and its
   FAIL.
4. `AUDIT_2026-09-22_independent.md`: dependency map, findings, errors E1–E7,
   the manuscript change list (§4, applied on 22 Sep), and the stage updates
   for D, F, G and H (§5–8). Stage E is not in that file; it is in
   `CANDIDATES_2026-09-22.md` §6 and `RESULTS_2026-09-22_cone_sigma_model.md`.
5. `CANDIDATES_2026-09-22.md`: mechanisms, boundary values, stage outcomes.
6. [`INDEX.md`](INDEX.md): the batch timeline, and which document corrects
   which. Read any older result together with its corrections.
7. `RESEARCH_HANDOFF_2026-09-21_independent_audit.md`: the construction and
   its inputs in full.
8. `notes/design_report.md` and `notes/status_report.md`: the 14 Sep critique.

`python ../scripts/tools/context_pack.py spectral_route` lists the full
working set. The `reading_a_paper` pack covers the manuscript.

## Layout (do not reshuffle)

| path | contents |
|---|---|
| `*.md` (the research documents, flat: 74 on 23 Sep including that day's manuscript note, plus this README and INDEX) | prompts, notes, frozen results, summaries, memos, the audit |
| `notes/` | the 13–16 Sep pre-history and the 14 Sep critique |
| `notes/missing_ingredients_2026-09-22/` | the 22–23 Sep panels: `SYNTHESIS.md`, two addenda, and `working/` (briefs, panel reports, their scripts and logs); its `README.md` indexes it |
| `paper_reading_A/` | the active manuscript (page count and PDF state in `../PAPERS.md`) |
| `finite_geometry_reading_A_draft.pdf` | the delivered copy of `paper_reading_A/main.pdf`; the two must be byte-identical |
| `scripts/` | 171 Python scripts on 23 Sep (33 of them the `two_region_*` set of that day, and one the manuscript QA `missing_ingredients_delivery.py`): engines, stage computations, delivery/QA one-offs |
| `scripts/_deps/`, `scripts/_plotdeps/` | vendored packages (not in git; see below) |
| `results/` | JSON/NPZ records, run logs (failed runs kept on purpose), render QA, pre-edit paper snapshots (`*_before/`, `*_original_sources/`), arXiv sources (`source_texts/`), and since 23 Sep the two-region agent reports (`two_region_report_*.md`) |

The layout is load-bearing:
- Scripts reach their documents as `ROOT = Path('..')` or `HERE.parent`. The
  EFT modules (`benchmark_model_IV`, `repair_model_V`, `neutrinos_model_VI`,
  `flavour_model_VII`, `matching_model_VIII`) define `baseline()`, which
  hashes the frozen prefix of their RESULTS note; the stage scripts call it.
- The geometric engines (`core_model_II`, `dynamics_model_III`,
  `correlated_model`) read no document, but they write to the
  working-directory-relative `../results`, so they only work when run from
  `scripts/`.
- Delivery scripts address `paper_reading_A/` and assert its hashes.
- The 23 Sep `two_region_*` scripts are different: 32 of the 33 load `_deps`
  by its absolute path on this machine, and three of them
  (`two_region_modes_lib.py`, `two_region_galerkin_controls.py`,
  `two_region_xcheck_validate.py`) also import the stage-3 finite-space
  conventions, `notes/missing_ingredients_2026-09-22/working/stage3/b_common.py`,
  by absolute path. The scripts under that `working/` folder that use `_deps`
  (directly or through their `*_common.py` modules) load it the same way. So
  `working/stage3/` is load-bearing, and moving the folder means
  editing those paths.

The folder moves only as a unit.

**Moved 2026-09-22** from `workplans/spectral_route_2026-09/` to the
repository root. Nothing outside the folder referred to it, and nothing inside
changed. Documents and delivery manifests written earlier still cite the old
absolute path `D:\…\v94\workplans\spectral_route_2026-09\`. Only one script
consumes such a path: `scripts/correlated_finish.py`, a one-off that reads the
correlated delivery manifest and was not re-runnable anyway
(`../archive/MOVES_2026-09-22.md`).

## Running the scripts

Run from `scripts/`, with a **CPython 3.12** interpreter: the vendored wheels
are cp312, and a bare `python` on this machine is 3.11.9, which cannot import
them (`No module named 'numpy._core._multiarray_umath'`).

```sh
cd spectral_route_2026-09/scripts
"<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe" cone_rg_flow.py
```

In PowerShell, set `$env:PYTHONIOENCODING='utf-8'` first.

**The stage scripts overwrite their own records.** They write fixed names into
`results/` (for example `coupled_running.json` on every check), so a re-run
replaces the evidence: `results/coupled_running.json` currently holds the last
cone run, and Stage D's own record survives only as
`coupled_running_run1/run2.json`. Copy or rename the previous file before
re-running, and send the console to `results/<script>_runN_output.txt`.

- **Engines** (imported or exec'd by others):
  - `core_model_II.py` → `dynamics_model_III.py` → `correlated_model.py` (the
    algebra, finite Dirac embedding and correlated image)
  - `coupled_running.py`, exec'd with an overridden `sys.argv` by
    `cone_sigma_model.py`, `cone_rg_flow.py` and `coupled_running_diag.py`
  - `krein_sector.py`, `a6_curvature_splitting.py`, `twisted_extension.py`,
    `audit_exact_cutoff.py`, `audit_shape_running.py`
  - `fst_check*.py`, the 15–17 Sep chain
  - `two_region_modes_lib.py` (23 Sep; defines functions only): the exact
    engine for interface heat traces of a Dirac operator with a finite-mass
    step. It holds the per-mode scattering formula for commuting steps (the
    reference for control C2), the M → ∞ bag limit, the general-matrix
    Krein/Dirichlet-decoupling identity for non-commuting finite masses, and
    the Pati–Salam generators. It prints the sha256 of itself and of the
    calling script at the top of every log. Its independent cross-checks are
    `two_region_xcheck_engine.py` (exact full-line resolvent on a parabolic
    contour) and `two_region_galerkin_engine.py` (multi-element p-Galerkin
    with a Jost-determinant/Talbot engine; its docstring asks for `python -B`,
    so that no `__pycache__` is written)
- **The EFT chain:** `benchmark_model_IV.py` → `repair_model_V.py` →
  `neutrinos_model_VI.py` → `flavour_model_VII.py` → `matching_model_VIII.py`.
  Each defines `baseline()`, which hashes its RESULTS note; the stage scripts
  call it.
- **One-offs:** delivery, integration and QA scripts (`*_delivery*.py`,
  `*_pdf_qa.py`, `manuscript_*_IX.py`, `consolidate_paper*.py`,
  `*_record.py`) assert the paper's state *before* their edit. Re-running
  them now fails by design.
- **Engineering notes:**
  - The 76⁴ running tensor is 267 MB and runs in the background.
  - Cone flows must use a Galerkin projection of degree 3–4, because
    collocation is anti-diffusive.
  - Kernel-dimension diagnostics need an absolute threshold.

**Recreating the vendored trees.** Run these with the same CPython 3.12
interpreter (the wheels are cp312, win_amd64), from `scripts/`:

```sh
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
"$PY" -m pip install --target _deps numpy==2.5.3 scipy==1.18.1 sympy==1.14.0 mpmath==1.3.0
"$PY" -m pip install --target _plotdeps numpy==2.5.3 matplotlib==3.11.2 pillow==12.3.0 contourpy==1.4.0 fonttools==4.65.0 kiwisolver==1.5.1 cycler==0.12.1 pyparsing==3.3.3 python-dateutil==2.9.0.post0 six==1.17.0 packaging==26.3
"$PY" -m pip install --target ../../tmp/gate761a_interval_deps mpmath==1.3.0
```

`../../tmp/restriction_runtime_2026-09-09/`, which the phase-II checkers of
10 Sep use, is a near-identical copy of `_deps`; recreate it with the `_deps`
line and that target. The PDF QA and final-audit scripts also need `pypdf`,
which is not vendored.

**Runtime history.** The scripts of 16–17 Sep ran on Python 3.11.9 with numpy
2.3.3. `_deps` was created on 18 Sep, and everything from batch I onwards ran
on the vendored CPython 3.12.14 with numpy 2.5.3 and sympy 1.14.0.

## Starting a new stage

The route's own protocol, set out in
`RESEARCH_HANDOFF_2026-09-21_independent_audit.md` §9:

1. Write the frozen protocol first, as a dated `RESULTS_<date>_<topic>.md` at
   this level: question, method, pre-registered checks and kills.
2. End the frozen part with exactly
   `(Results follow below; nothing above this line was edited after the run.)`
   The 22 Sep stage scripts locate that marker with `proto.index(marker)` and
   raise `ValueError` without it; the EFT `baseline()`s split on it instead and
   will hash the whole file without warning if it is missing.
3. Put new code in `scripts/`, run it from there, and append the results
   below the marker.
4. Keep the console output as `results/<script>_runN_output.txt`, including
   failed runs.
5. Summarise in a `SUMMARY_<date>_<topic>.md`, and record any correction to an
   earlier document in [`INDEX.md`](INDEX.md).
