# Derivations for Test LD and Test FVS (27 Sep 2026)

This is the derivation stage for two frozen protocols:
- `../../RESULTS_2026-09-27_testLD_covariant_majorana.md`, Test LD: Test M with the PS-covariant Majorana carrier
  (Gate 0 of `../majorana_mechanisms_2026-09-27/SYNTHESIS.md`);
- `../../RESULTS_2026-09-27_flux_vacuum_stability.md`, Test FVS: the stability of the two-flux vacuum of S⁵ × S³
  against inhomogeneous modes (Protocol K3 of `../kk_repair_2026-09-27/SYNTHESIS.md`).

## How it ran

- **Derivation workflow** (run `wf_78f2abbc-cbb`, 6 agents). For each test, two independent derivations (A and B)
  and a reconciler with its own check script. They validated formulas on controls only.
- **Blindness.**
  - Test LD stayed blind: no Test-M refit with the new terms was run.
  - Test FVS did not. Method B and the reconciler found det M_(2,0) < 0 for every ρ by hand, so the covering-space
    instability at (2,0) was known before freezing. The FVS protocol discloses this.
- **Pre-freeze review** (run `wf_19564587-e71`, 2 referees). The referees reviewed each protocol and its script
  without running the decisive computation. Their blockers and should-fix items were applied before freezing.

## Files

| file | content |
|---|---|
| `LD_A_report.txt`, `LD_A_*.py` | Test LD, method A: explicit generators and Clebsch tensors, the LWX one-loop formulas on explicit tensors (28/28) |
| `LD_B_report.txt`, `LD_B_*.py` | Test LD, method B: index tensors, Schur's lemma, an independent numeric basis |
| `LD_reconcile.txt` | Test LD reconciliation and the specification (engine units: f = f_Δ/√2; legs 15/4 F, 13/4 F, 9/2 F; W13 class system; rebinding list; controls) |
| `LD_reconcile_check.py` | the reconciler's independent check, 33/33; hash-pinned and run by `scripts/ld_run.py` (K-LD3, K-LD7) |
| `LD_referee_prefreeze.txt` | the pre-freeze review of Test LD |
| `FVS_A_report.txt`, `FVS_A_*.py` | Test FVS, method A: analytic harmonic decomposition, literature controls (DFGHM, BDM, Brown–Dahlen) |
| `FVS_B_report.txt`, `FVS_B_*.py` | Test FVS, method B: symbolic linearisation of the full 12D equations on a zonal ansatz |
| `FVS_reconcile.txt` | Test FVS reconciliation and specification; the blinding disclosure; the corrected S-TL count at Killing vectors |
| `FVS_reconcile_check.py` | R1, the symbolic A = B identity; R2, a gauge-free 12D verification of every sector at comparison points. Hash-pinned and run by `scripts/fvs_run.py` (C3) |
| `FVS_referee_prefreeze.txt` | the pre-freeze review of Test FVS |

`LD_run1_diag_homotopy.py` and `LD_run1_diag_damped.py` (with logs) are the post-run-1 diagnostics, legs off and
not decisive. They show that run 1's failure was numerical, which motivated the declared deviations of Test LD's
runs 2–4.

The `*_output.txt` files are the logs of each script as its author ran it. `FVS_B_derive_run1_killed_output.txt` is a
killed first run, kept.
