# Status

*Generated 2026-11-14 by `scripts/tools/build_status.py`. Do not hand-edit -- regenerate.*

This file reports state. For the story, where things stand and what to read first, see [START_HERE.md](START_HERE.md); for every paper and its freshness, [PAPERS.md](PAPERS.md); for conventions, [README.md](README.md).

**Construction corrections (7 September 2026).** Read the [normative supplement](canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md) before historical gate verdicts: curvature normalization, physical strong CP, spectral moments and numerical certification have been corrected. Passing finite diagnostics does not close the physical or analytical proof obligations.

## Frontier

**Gate 761** -- Gate 761: matched-EFT open-region feasibility and evaluability (v94)  
*2026-08-31* &middot; `MATCHED_EFT_OPEN_REGION_AND_EVALUABILITY_GATE_v94.md`

> X / 761-NOT-EVALUABLE

Next gate number: **762**.

## After the numbered frontier

No gate has been opened since the frontier above; the research continued outside the gate series. [START_HERE.md](START_HERE.md) states where it stands and which documents supersede which.

| phase | dated documents | where | newest |
|---|---|---|---|
| II. construction passes | 287 `.md`, 2026-09-07 to 2026-09-10 | `audits/`; canonical synthesis `canon/PROGRAMME_STATUS_2026-09-07.md` (to 9 Sep 16:02) | 15 dated 2026-09-10 |
| IV. spectral route (**active**) | 127, 2026-09-16 to 2026-10-29 | [`spectral_route_2026-09/`](spectral_route_2026-09/README.md); its `notes/` also hold the undated phase-III critique of 14 Sep | 2026-10-29 |

## Canonical artefacts

| artefact | where | detail |
|---|---|---|
| monolith source | `paper/sm_from_lorentzian_metrics_standalone_clean.tex` | 1928 KB |
| monolith PDF | `paper/sm_from_lorentzian_metrics_standalone_clean.pdf` | 495 pages, sha256 `4b94ea7418a6...` |
| deposit bundle | `publication/monolith/metric_bundle_SM_v94.zip` | 13 MB, sha256 `10b635933407...` |
| Reading A (active paper) | `spectral_route_2026-09/paper_reading_A/main.pdf` | 82 pages, built 2026-09-28; no source is newer than the PDF (file times, so only meaningful in a working copy) |

There is exactly one working copy of the monolith, in `paper/`. The deposit zip is a frozen snapshot and is not edited in place. [PAPERS.md](PAPERS.md) registers every other paper, and records what the Reading A draft does not yet contain.

**Working PDF provenance:** source and PDF hashes match the build record [`MONOLITH_QUANTUM_CONSTRUCTION_BUILD_2026-09-08.json`](paper/MONOLITH_QUANTUM_CONSTRUCTION_BUILD_2026-09-08.json) (495 pages). The deposited archive remains a separate frozen snapshot.

## The canon (phases I-II, last extended 2026-09-09)

| document | vintage | what it gives you |
|---|---|---|
| `canon/PROGRAMME_STATUS_2026-09-07.md` | 2026-09-09 | whole-construction synthesis of phase II; covers the passes up to 9 Sep 16:02 only -- see START_HERE.md for everything later |
| `canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md` | 2026-09-08 | normative correction supplement (dated sections to 8 Sep); supersedes affected closure claims |
| `canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md` | 2026-09-08 | specification of the selected classical model S2 |
| `canon/FOUNDATION_CONTRACT_v94.md` | 2026-09-07 | normative dependency ledger for phase-I claims |
| `canon/PREDICTIONS_LEDGER_v94.md` | 2026-09-07 | predictions and negatives by row; lacks the phase-II negatives |
| `canon/LOGICAL_CHAIN_v94.md` | 2026-09-07 | historical whole-chain map; self-declared stale |
| `canon/CURRENT_STATE_LEDGER.md` | 2026-09-07 | historical running-state detail; partly stale |
| `canon/GATE_INDEX.md` | 2026-08-31 | every gate document and its status banner |
| `canon/SCRIPT_NUMBER_LEDGER.md` | 2026-08-31 | prose verdict per script, newest first |

## Gate status roll-up

529 gate records; 496 carry a gate number. Read from `canon/gates.json`, generated 2026-08-31: it counts the phase-I corpus only, and re-running `build_gate_index.py` rewrites two canon files, so do it deliberately (see README.md).

| status | count |
|---|---|
| RETRACTED | 6 |
| VOID | 1 |
| STALE | 23 |
| SUPERSEDED | 2 |
| unmarked | 497 |

> **497 documents carry no status banner.** That is not a claim they are live -- it is the gap the index exists to expose. Do not trust an unbannered document to be current without checking it against the foundation contract.

## Ten most recent gates

| gate | date | status | title |
|---|---|---|---|
| 761 | 2026-08-31 |  | Gate 761: matched-EFT open-region feasibility and evaluability (v94) |
| 760 | 2026-08-31 |  | Gate 760: forced transmutation and Hosotani computation licence (v94) |
| 759 | 2026-08-31 |  | Gate 759: fermion domain and compensated-triality closure (v94) |
| 758 | 2026-08-31 |  | Gate 758: minimal two-domain boundary dynamics and no-scale obstruction (v94) |
| 757 | 2026-08-31 |  | Gate 757: fluxed-cycle physical-carrier hard stop (v94) |
| 756 | 2026-08-30 |  | Gate 756: unified geometric completion and anomaly-cascade audit (v94) |
| 755 | 2026-08-28 |  | Gate 755: boundary RG ideals and equivariant quotient-eta audit (v94) |
| 754 | 2026-08-28 |  | Gate 754: strict-defect gap, high-scale saturation and interval-length audit (v94) |
| 753 | 2026-08-28 |  | Gate 753: localized `Delta` activation without a fitted mass (v94) |
| 752 | 2026-08-28 |  | Gate 752: physical self-adjoint defect/factorized-domain derivation audit (v94) |

## Corpus shape (the phase I-II document directories)

`gatelib.DOC_DIRS` scans these only. The active line of work in `spectral_route_2026-09/` and the reading lists in `context/` are deliberately outside it.

| directory | documents |
|---|---|
| `./` | 5 |
| `audits/` | 412 |
| `canon/` | 9 |
| `gates/000-099/` | 6 |
| `gates/100-199/` | 11 |
| `gates/200-299/` | 85 |
| `gates/300-399/` | 87 |
| `gates/400-499/` | 75 |
| `gates/500-599/` | 81 |
| `gates/600-699/` | 96 |
| `gates/700-799/` | 62 |
| `gates/unnumbered/` | 3 |
| `ledger/` | 6 |
| `topics/` | 25 |
| `workplans/` | 45 |

## Context packs

7 reading lists in `context/` (`current_state`, `gate_programme`, `monolith`, `phase2_construction`, `reading_a_paper`, `spectral_route`, `submission`); every entry resolves.

