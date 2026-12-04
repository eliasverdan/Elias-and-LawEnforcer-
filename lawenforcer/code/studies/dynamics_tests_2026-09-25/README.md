# Dynamics tests T1–T4 (25 September 2026)

The tests set out in `spectral_route_2026-09/FOLLOW_ON_PROMPT_2026-09-25_dynamics_tests.md`, run as frozen protocols.
- The protocols, with their appended results, are at the top level of `spectral_route_2026-09/`.
- The one-page summary is `spectral_route_2026-09/SUMMARY_2026-09-25_dynamics_tests.md`.
- The status note is the dated addendum at the end of `notes/dynamics_diagnosis_2026-09-25/DIAGNOSIS.md`.

| test | verdict | protocol and results | scripts | logs and records (`results/`) |
|---|---|---|---|---|
| T1 topology review check | (a) CORRECTED, (b) CONFIRMED, (c) CONFIRMED | `RESULTS_2026-09-25_T1_topology_check.md` | `dt1_run.py`, `dt_common.py` | `dt1_run_run{1,2}_output.txt`, `dt1_run.json` |
| T2 Planck-critical orientation | MISALIGNED; DOWN-LIGHT | `RESULTS_2026-09-25_T2_planck_orientation.md` | `dt2_run.py`, `dt2_quartics.py` | `dt2_run_run1_output.txt`, `dt2_run.json` |
| T3 stage A, principles for n | (i-a), (i-b), (iii) FIXES; (ii) SILENT; K-A2 FAIL as frozen (explained) | `RESULTS_2026-09-25_T3A_principles_for_n.md` | `dt3a_run.py`, `dt_fin.py`; diagnostic `dt3a_diag_hodge.py` | `dt3a_run_run{1,2}_output.txt`, `dt3a_run.json`, `dt3a_diag_hodge_run1_output.txt` |
| T3 stage B, zero-parameter Test M | B-ia, B-ib, B-iii INCONCLUSIVE; no pass | `RESULTS_2026-09-25_T3B_zero_parameter_testM.md` | `dt3b_run.py` | `dt3b_run_{ia,ib,iii}_run1_output.txt`, `dt3b_run_{ia,ib,iii}.json` |
| T4 Test M robustness | FAIL (M_t = 174.24 GeV, bound 1.38) | `RESULTS_2026-09-25_T4_testM_robustness.md` | `dt4_run.py`, `dt4_match.py`; diagnostics `dt4_diag_rg.py`, `dt4_diag_w3.py`, `dt4_diag_w12a.py`, `dt4_diag_t4t.py` | `dt4_controls_run1_output.txt`; `dt4_fits_p{1..4}_run{1,2}_output.txt`; `dt4_collect_run1_output.txt`; `dt4_diag_*_run1_output.txt`; `dt4_job_*.json` (run 2); `dt4_run1_records/` (run 1); `dt4_controls.json`, `dt4_m3limit.json`, `dt4_collect.json`; `dt4_beta_tables_fcc2e27f7d6a.npz` (a cache of T2's one-loop tables) |

- **`T1_restatement_insert.tex`:** the proposition–proof text for the restatement paper from T1. It contains:
  - the corrected class-weighted lock;
  - the charge-bit no-go with W_B's uniqueness;
  - the orbifold lift;
  - the replacement for `restatement.tex` l.1733–1735.

  It was inserted in the restatement on 26 Sep, at the author's request, as Section 6.4 "Flat gauge backgrounds".
  Only the macros (`\H` → `\HH`, `H_F` → `\Hf`) and the appendix tag (A T1 → A13) were changed; see
  `restatement_paper/README.md`.
- **Runtime:** the Codex CPython 3.12 interpreter with `scripts/_deps`, and `PYTHONIOENCODING=utf-8`.
- **Frozen-prefix hashes** are listed in `scripts/dt_common.py` (`PROTOS`). Every script checks its protocol's hash at
  start-up.
- **Every scripted run's log is kept,** including failed runs. Only a scratch code check of the stage-B solver, run at
  Test M's own values and noted in the T3B protocol, has no log here.
