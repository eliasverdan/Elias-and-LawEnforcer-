# Dynamics diagnosis (25 September 2026)

Why the programme's dynamics come out "close but off", and where the fix must come from. It is a diagnosis of the
committed results plus one calibration, not a frozen protocol.

**Read:** `DIAGNOSIS.md`:
- §0: the bottom line;
- §1: how close is "close", i.e. the SM's own Planck criticality against Test M;
- §2: the two kinds of miss and their one cause;
- §3: the Dąbrowski–Sitarz Hodge condition, read in full;
- §4: the proposed division of labour;
- §5: what would decide it.

**Next session:** `spectral_route_2026-09/FOLLOW_ON_PROMPT_2026-09-25_dynamics_tests.md` sets out tests T1–T5 as
pre-registered protocols.

| file | what it is |
|---|---|
| `working/sm_criticality_baseline.py` | the SM-only criticality calibration. It imports `scripts/pt_engine.py` unchanged and reads Test M's central values from `results/mp_run.json`. Run it with the Codex 3.12 runtime. |
| `working/sm_criticality_baseline_run1_output.txt` | its log. At 2 loops it reproduces the Planck protocol's S2 (172.47, 128.58) and Q.0 (174.07, 131.97) points. |
| `working/sm_criticality_baseline.json` | the numbers. |
