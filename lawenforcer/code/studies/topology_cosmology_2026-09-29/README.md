# Topology and cosmology scoping (29 September 2026)

Exploratory review, not a frozen protocol. The author asked whether, after a long focus on the dynamics, there is
something in the topological or cosmological sectors worth working on, given how much of the v50-era work there has
since been demoted.

Read `SCOPING.md`:
- §0 is the bottom line;
- §1 says what v50 had and where each piece ended;
- §2 says what the construction implies for cosmology today;
- §3 screens the candidates (Test BAU, the spin–PS global form, a cosmology section for the restatement,
  housekeeping) and lists what is not recommended;
- §4 is the recommendation.

## Files

| file | what it is |
|---|---|
| `SCOPING.md` | the review |
| `working/agent_C1_cosmology_inventory_and_trail.txt` | agent report: the 44 v50 cosmology claims, their fates with the records that demoted them, the monolith's current cosmology, portable kernels, untested items, and two checks (the Gilkey sign; the S³/T* η-invariant) |
| `working/agent_C2_leptogenesis_literature.txt` | agent report: SO(10)-inspired leptogenesis literature, formulas, benchmarks, regimes, alternatives, current data, design notes for Test BAU |
| `working/agent_C3_ncg_cosmology_global_structure.txt` | agent report: spectral-action cosmology, Higgs stability windows, CMB status, PS inflation, global structure, mimetic dark matter, spectral-PS cosmology |
| `working/cosmo_quick_checks.py`, `…_run1_output.txt` | Dirac a₄ decomposition; conformally coupled quartic inflation; Starobinsky reference values; the Higgs barrier during inflation |
| `working/spin_ps_check.py`, `…_run1_output.txt` | admissibility of the menu and the carriers under the spin–PS group; c = exp(3πi(B − L)); no spin–G_SM structure; vacuum stabilisers |

The scripts run with the Codex 3.12 runtime (they add `spectral_route_2026-09/scripts/_deps` to the path) or any
Python with numpy and scipy.

## Status

- Nothing here is pre-registered, and the note is not indexed in `START_HERE.md`.
- The agent reports are line-referenced and unrefereed. `SCOPING.md` says which of their items it re-checked.
- It builds on two uncommitted records of 28 Sep: DIP (`RESULTS_2026-09-28_declared_input_predictions.md`) and the
  dynamics brainstorm.
