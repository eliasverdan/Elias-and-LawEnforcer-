# Metric-bundle Standard Model programme (v94)

**Authors:** Claude (Anthropic) and L. McCurrach<br>
**Correspondence:** `claudemetric@proton.me`<br>
**Foundation reset:** 14 August 2026 (Gate 586, sharpened by Gates 591--593); construction corrections: 7 September 2026

This repository tests which structures follow from the bundle of pointwise
Lorentzian metrics over spacetime.

> **Start with [`START_HERE.md`](START_HERE.md).** It tells the whole story:
> the four phases of the programme, where each one's record lives, where
> things stand today, the open decision, and what to read first.
> [`PAPERS.md`](PAPERS.md) registers every paper with its status and freshness.
> [`STATUS.md`](STATUS.md) is generated and reports the mechanical state.
> This README carries only what does not change from week to week.

## Where things are

| path | what is in it |
|---|---|
| `START_HERE.md`, `PAPERS.md`, `context/` | orientation, the paper register, curated reading lists ("context packs") |
| `spectral_route_2026-09/` | **the active line of work** (phases III–IV, 14–22 Sep): notes, results, scripts and the Reading A paper |
| `canon/` | the normative documents of phases I–II (foundation contract, predictions ledger, programme status, corrections); frozen at 9 Sep |
| `gates/NNN-NNN/`, `ledger/`, `topics/` | gate records by century, per-century script ledgers, standing research notes |
| `scripts/` | numbered certificate scripts; `scripts/tools/` holds the repository tooling |
| `audits/` | retrospectives, the Gate 761A/B successor stream, the 7–10 Sep construction passes |
| `workplans/` | historical phase-I prompts and workplans |
| `paper/` | the monolith (the one working copy) and the two 8 Sep notes |
| `series/`, `overview/`, `spectral_algebra_paper/`, `kinematic_core/`, `short_paper/` | the other papers (see `PAPERS.md`) |
| `publication/` | the frozen 2026-08-21 deposit build |
| `output/pdf/` | PDF mirrors checked by validators |
| `*_data/`, `benchmarks/`, `interface_work/`, `tmp/` | certificate inputs and phase-II working directories |
| `archive/` | superseded copies and backups; not live |

**Do not move or rename anything pinned.** Certificates open their inputs by
path relative to the repository root, and many hash those paths. The table in
[`START_HERE.md`](START_HERE.md) marks which directories are pinned and which
are free; adding new files is fine, except in `canon/`.
`archive/MOVES_2026-09-22.md` records the last reorganisation.

## Conventions

**Registration before execution.** Every investigation has a registration
document (for gates, `*_GATE_v94.md`) whose question, method, pre-registered
kills and declared exits are written *before* any computation runs. Everything
above the evaluation record is frozen, and results go below it. The spectral
route follows the same rule with its `RESULTS_*` frozen protocols.

**Certificates.** Every structural claim has an executable script. Output uses
three tags, tallied separately:

- `[PASS]`/`[FAIL]`: a **computed** condition
- `[DETERMINATION]`: a recorded value, not graded
- `[ASSERT]`: delegated or definitional, with a **named source**

The split exists so that an N/N total can never silently conflate a computation
with an assertion.

**Status banners.** A superseded document says so in its first line:

```markdown
> # RETRACTED 2026-08-10
> # VOID - superseded by gate NNN
> # STALE - SUPERSEDED by gates NNN/NNN
```

**Do not trust an unbannered document to be current.** Most documents carry no
banner, so the absence of one is not evidence. The dependency ledger for
phase-I claims is
[`canon/FOUNDATION_CONTRACT_v94.md`](canon/FOUNDATION_CONTRACT_v94.md).
`START_HERE.md` lists which canon documents are stale.

## Verify and build

After any gate, regenerate the generated files and check the reading lists:

```sh
python scripts/tools/build_status.py
python scripts/tools/lint_repo.py
python scripts/tools/context_pack.py --check
```

`build_status.py --check` and `context_pack.py --check` are the read-only
forms, and both are safe to run at any time.

`scripts/tools/build_gate_index.py` regenerates `canon/gates.json` and
`canon/GATE_INDEX.md`, the two generated files inside the canon. It is not a
no-op: the index dates from 31 August and recorded 617 documents, while the
corpus now holds 1007, so regenerating would add about 390 records, nearly all
of them phase-II audit notes filed as ledger entries. The gate roll-up itself
(529 records, 496 numbered) does not change. Certificates 594, 598 and 601
read both files and assert on their content, so regenerate when a gate closes,
not as routine housekeeping. Use `--check` to ask without writing.

Build instructions for every paper are in [`PAPERS.md`](PAPERS.md):
- The monolith builds with `paper/tectonic.exe`, which is not in git.
- The other papers build with `pdflatex`.
- Reading A builds in `spectral_route_2026-09/paper_reading_A/`.

The monolith is self-contained as a LaTeX document. The verification scripts
are not: their Python dependencies vary, and several consume committed `.npy`
or `.npz` sidecars or data directories. The phase-I dependencies are pinned in
`numerics/requirements.txt`. Some later scripts load vendored CPython 3.12
packages that are kept on disk but not in git; `spectral_route_2026-09/README.md`
says how to recreate them.

## Licence and citation

This work is licensed under the **Creative Commons Attribution 4.0
International License (CC BY 4.0)**; see [`LICENSE`](LICENSE).

Claude and L. McCurrach, *Standard Model structure from the bundle of
Lorentzian metrics*, v94 (2026).
