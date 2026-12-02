# The space of metrics and the Standard Model: papers and research record

Version of 12 November 2026. L. McCurrach. Licence: CC BY 4.0 (see `LICENSE`).

This archive holds two papers and the research record behind them. *14 Nov (record update): this is the archive of 12 Nov; the 13 Nov paper set (BIG, SHORT, S2-S5; PAPER_PLAN.md) is not in it, and no rebuild for BIG and SHORT is recorded.*

- **`papers/crux.pdf`** — *What the space of Lorentzian metrics selects in the Standard Model, and what it leaves to
  be declared* (88 pp). Its reference [Record] is this archive.
- **`papers/gauge_metric.pdf`** — *Which metric on the space of metrics? One gauge principle, and what follows from
  it: the DeWitt parameter, the conformal sign, the canonical supermetric and the cosmological term* (31 pp), the
  companion paper.

The LaTeX sources are beside the PDFs and at their own paths (`crux_paper/crux.tex`,
`gauge_metric_paper/gauge_metric.tex`).

## Layout

The archive's root stands for the root of the author's repository, and every path is kept. The first paper's
Appendix "Sources and numerical checks" maps each of its results to a place in the record; read its paths from this
root, with `SR/` for `spectral_route_2026-09/` and `N/` for `spectral_route_2026-09/notes/`.

- `spectral_route_2026-09/` — the research record, September to November 2026:
  - `RESULTS_*.md` and the dated notes at its top level: pre-registered protocols with their results, and summaries;
  - `scripts/` and `results/`: scripts, and their printed outputs, records (`.json`) and matrices (`.npz`);
  - `notes/`: one folder per study, with its note or report, frozen protocol, scripts, logs and referee reports;
  - `paper_reading_A/` and `paper_reading_A_split_2026-10-22/`: an earlier integrated manuscript and the three
    documents it was split into, kept as supporting documents.
- `crux_paper/` — the first paper, its build tools, section drafts, referee reports and the fixes applied.
- `gauge_metric_paper/` — the companion paper, its verification script and log (`ancillary/`), its referee reports,
  and follow-up studies.
- `restatement_paper/` — an earlier paper that the first paper rebuilds, with its checks (`checks/`).
- `spectral_algebra_paper/` — an earlier standalone note that the first paper names twice.
- `MANIFEST.sha256` — the SHA-256 hash and size of every other file.
- `PATH_CHECK.txt` — every path the first paper names in its appendices, and where it resolves in this archive.
- `requirements.txt` — the Python packages the runs used.

## Conventions

- A frozen protocol states its expected outcomes and decision rules before the computation. Its results are appended
  below a marker, and nothing above the marker was edited after the run.
- Where a study's folder has a `DISPOSITIONS*.txt` file, it records what the referee's read changed, and it takes
  precedence over the report it sits beside.
- A file name ending in `_runN_output.txt`, or containing `_runN`, is the output of the N-th run of a script. Earlier
  runs are kept, with the reasons they were repeated.
- Names with "referee" are independent re-derivations or reads. The referees were instances of large language
  models, separate from those that produced the results; both papers state the use of language models.
- The logs and notes are unedited. Some print local paths of the author's machine, and many describe the
  AI-assisted workflow.
- Negative results are kept. Most of the record's studies end in a closure, and the first paper reports them as
  such.

## Environment and running

- Python 3.12.14 with the packages of `requirements.txt`: `pip install -r requirements.txt`.
- Exceptions: the runs of 27 September and Tests TT and KS ran with NumPy 2.3.5. The gauge-metric checks, and the
  runs the first paper's appendix lists with them, ran with Python 3.11.9 and NumPy 2.3.x.
- Run a script of `spectral_route_2026-09/scripts/` from that folder, or with it on `PYTHONPATH`. Scripts in a
  `notes/` folder run from their own folder unless their protocol says otherwise.
- Many scripts add the author's local package folder, an absolute path, to `sys.path`. Elsewhere that entry is
  skipped and the installed packages are used.
- The frozen protocols of Tests DIP, BAU, BAU-E, BAU-S, BAU-D and BAU-L check that the packages are loaded from
  `spectral_route_2026-09/scripts/_deps`, and stop otherwise. To rerun them, install the packages there as well:
  `pip install --target spectral_route_2026-09/scripts/_deps -r requirements.txt`.
- A few scripts write to an absolute path on the author's machine, and a few helpers are Windows-only; their
  protocols say so.
- A rerun overwrites the recorded outputs: run on a copy.

## What this build is, and is not

- It was built on 12 November 2026 from the author's working tree. `BUILD_INFO.txt` names the commit and lists the
  files that differ from it or are not yet committed.
- It contains every tracked file of the five folders above, and the uncommitted files in them. Left
  out: vendored Python packages (`_deps`), caches, one folder of working notes on a third party's unpublished draft,
  and the test-build copies of the first paper.
- **The scripts were not re-run for this build.** The outputs are those recorded at the time. Two small checks were
  run on the day: the spin-content check of `spectral_route_2026-09/notes/dof_lemma_2026-11-12/`, and the builds of
  both papers.
- The archive has no DOI yet. The first paper's reference [Record] carries a placeholder for it.

## Citation

Cite the paper whose appendix names the file, or this archive by its DOI once it has one.
