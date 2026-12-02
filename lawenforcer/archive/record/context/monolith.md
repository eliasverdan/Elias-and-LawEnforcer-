# Context pack: monolith

For editing or rebuilding *Standard Model structure from the bundle of Lorentzian metrics*, the 495-page record of phases I–II (last built 8 Sep 2026). It is the one working copy. It is self-contained LaTeX (no `\input`, no figures, inline bibliography). It cites notes by bare basename and scripts as `scripts/NNN_*.py`.

Rules that validators enforce:
- The `output/pdf/` mirror must be byte-identical to `paper/*.pdf`.
- Every rebuild gets a new `paper/MONOLITH_*_BUILD_*.json` record.
- The deposit in `publication/` is frozen. Never re-run `scripts/489_build_publication_packages.py`, which overwrites it.

To build, run `./tectonic.exe --keep-logs sm_from_lorentzian_metrics_standalone_clean.tex` in `paper/`. The binary is not in git.

## Read first
- `paper/MONOLITH_QUANTUM_CONSTRUCTION_BUILD_2026-09-08.json` — the latest build record (495 pp); the hashes match the working source and PDF
- `canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md` — the normative corrections the monolith must respect
- `canon/PROGRAMME_STATUS_2026-09-07.md` — the synthesis mirrored in the monolith's "Present construction" section
- `audits/MONOLITH_STATUS_REVIEW_2026-09-07.md` — how the manuscript and canon were synchronised, and what was checked

## The manuscript and its derivatives
- `paper/sm_from_lorentzian_metrics_standalone_clean.tex` — the source (2 MB; `--cat` lists it but does not inline it)
- `overview/metric_bundle_overview.tex` — the 18-page chain of results that points into the monolith
- `publication/README_MONOLITH.md` — the deposit description (21 Aug, through Gate 683)

## How past passes edited it (patterns worth copying)
- `tmp/foundation_closure_2026-09-08/update_manuscript.py` — a typical integration script: snapshot, insert section, rebuild, QA
- `tmp/foundation_closure_2026-09-08/new_section.tex` — the section it inserted
- `audits/FOUNDATION_CLOSURE_2026-09-08_VALIDATE.py` — the matching validator: hashes, mirror, build record

## Checks
- `scripts/tools/lint_repo.py` — repository lint; it reads the monolith and checks script citations against `scripts/`
- `scripts/tools/build_status.py` — reports the monolith's pages and hash, and which build record matches
