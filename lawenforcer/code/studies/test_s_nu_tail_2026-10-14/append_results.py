"""Append the results of run 1 below the freeze record of Test S-nu-T (the prefix is checked before and after)."""
import hashlib
import json
import pathlib

SR = pathlib.Path(__file__).resolve().parents[2]
P = SR / 'RESULTS_2026-10-14_testS-nu-T_tail_rule.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED = '8a554651056bce5c91e42fbf37f0c98e9a658726eb3c6d0268dd9370f4c1c023'
data = P.read_bytes()
assert data.count(MARKER) == 1
assert hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest() == EXPECTED
assert b'## Results' not in data
rec = json.loads((SR / 'results' / 'tst_run_run1.json').read_text(encoding='ascii'))
line = rec['verdict_line']
assert line.startswith('Test S-nu-T: EDGE-ROBUST') and not rec['dry'] and not rec['synthetic']
ck = rec['checkpoint_sha256']

text = """
## Results (run 1, 14-15 October 2026)

**Verdict (frozen rules):**

%s

### Run

- tst_controls run 1 (real): ALL PASS, prefix check PASS. tst_run run 1 (real): started 20:20:41, ended 01:57; stage R0
  1609 s, stage A 130 s, stage B 17,950 s (104 cone jobs: 8 in R0, 96 in the re-search; none failed, every worker
  restored), the decisive stages 224 s. Record SR/results/tst_run_run1.json; log tst_run_run1_output.txt; checkpoint
  tst_run_run1_checkpoint.jsonl (sha256 %s).
- **R0 PASS:** grid point 3's eight cone jobs at z_tail = 3 through this test's wrapper reproduce Test S-nu run 1
  exactly (1298 exact points, every recorded number at relative deviation 0).
- **Reproduction PASS:** the 42 carriers at z_tail = 3 reproduce Test S-nu's record exactly (deviation 0; sigma
  recomputed, deviation 0).

### Stage A (the carriers)

- Strict at z_tail 3 / 2.9 / 3/1.4 / 2 / 1: 42 / 21 / 7 / 0 / 0, exactly the carriers whose tail set is unchanged
  (deduction check PASS; sec. 1.4 confirmed). No evaluation error.
- Temperatures (classification held, Test BAU-E's E2): TEMPERATURE-ROBUST in H1 (37 of 38 carriers strict at every
  factor from x/1.4 to x1.4) and in H2 (3 of 4); overall 40 of 42 from x/1.4 to x1.4 and 39 of 42 from x/2 to x2; no
  classification moved; no error.

### Stage B and the decisive stage at z_tail = 2

- Strict passes per grid point: k2 21, k3 18, k4 11, k5 13, k6 13, k7 0 (Test S-nu at z_tail = 3: 41, 37, 20, 14, 11,
  15). The polish followed the new threshold: of the 76 strict passes, the producer's z_start reaches at most 2.0000000,
  70 lie within 0.02 below z_tail and none above (sec. 2.3, referee S5).
- L1-consistent set: 34 entries (15 cells: k2 3, k3 2, k4 4, k5 4, k6 2; 19 converged strict fixed points; no carrier
  stays strict): OVERLAP. At or above sigma_hi: 12 cells (k3-k6, sigma 2.39-35.1, all L-II-U|H1) and 8 fixed points
  (M* = 1.26e13-2.32e13 GeV, sigma 2.38-24.6; L-II-U, 7 in H1 and 1 in H2), all under X-parity P.
- Interior producers (z_start < 1.9 at the W_R mass of the leptogenesis): 16 of the 34; 6 of the 20 at or above sigma_hi.
- Labels: OVERLAP; cells alone OVERLAP (n 15); fixed points alone OVERLAP (19, sigma max 24.55); X-parity P OVERLAP
  (n 24); X-parity P o Z2^L MARGINAL (n 10: fixed points only, at M* >= 2.87e13 GeV, sigma <= 1.35); no flag (not
  CELL-ONLY, no FIXED-POINT flag). Search: 76 chart points, 66 converged, 9 left the range, 1 not converged; grid short:
  no (5 strict passes below the grid, all resolved); search errors 0.

### z_tail = 1 (recorded)

- Strict passes: k2 22, k3 13, k4 1, k5 2, k6 0, k7 0 (producer z_start at most 1.0000000; 33 of 38 within 0.02 below,
  none above); no cell-consistent entry.
- Ten converged strict fixed points, all with interior producers (z_start 0.33-0.71 at their own W_R mass): OVERLAP,
  carried by four (M* = 1.43e13-1.95e13 GeV, sigma 4.74-15.1; L-II-U|H1; X-parity P); FIXED-POINT-CANDIDATES (the cells
  alone do not reach sigma_hi). X-parity P OVERLAP (n 5), P o Z2^L MARGINAL (n 5).

### Reading (secs. 3.3 and 6)

- **EDGE-ROBUST; qualifier "edge-robust at z_tail = 2 and 1".** With no stage beyond z_start = 2 allowed to supply more
  than half of a pass (Test BAU-E's standard, under which Test BAU's own pass was certified), doublet-content spectra
  still make the baryon asymmetry with their leptogenesis at their own link W_R mass and have sigma >= sigma_hi: up to
  35 in a cell and 25 at an exact fixed point, the fixed points at 1.26e13-2.32e13 GeV. At z_tail = 1 the same holds
  through four exact fixed points whose producers are relativistic at the start of the history (z_start <= 0.71).
- Test S-nu's Observation 2 caveat is retired: its OVERLAP does not rest on producers between z_start = 2 (or 1) and 3.
  Test S-nu's P_U SUPERSELECTED stands under X-parity P, with its other caveats (kinematics, not dynamics; the input
  count does not fall; brane-localised X terms; the moduli of K and tunnelling; T0 at the W_R mass; Test BAU-L's scope).
- The carriers themselves do not survive: none stays strict at z_tail 2 or 1, because their producers become tail
  stages. The OVERLAP survives through new passes at the new edge and through fixed points: six interior ones at
  z_tail = 2, and all four at z_tail = 1.

### Observations (recorded; the verdict stands)

1. **The new edge.** The polish again drives the producer to the edge (70 of 76 strict passes within 0.02 below
   z_tail = 2). The head does not rest on that edge alone: 6 of the 20 entries at or above sigma_hi are interior
   (z_start < 1.9), and at z_tail = 1 the four fixed points at or above sigma_hi have z_start <= 0.71.
2. **The lowest W_R mass.** Grid point 7 (9.47e12 GeV) has no strict pass at z_tail = 2 or 1 (Test S-nu found 15 at
   z_tail = 3). The stricter rule removes the passes at the lowest W_R mass; the OVERLAP is carried at 1.26e13-2.32e13
   GeV.
3. **X-parity P o Z2^L.** Under the stricter rule only fixed points below sigma_hi remain (MARGINAL at both
   thresholds). This agrees with Test S-nu's Observation 1 (its P o Z2^L OVERLAP rested on one cell entry): P_U
   SUPERSELECTED is now cited under X-parity P only.
4. **Grid point 2 (added by the referee's M2).** At z_tail = 2 it contributes 3 cell-consistent entries (best sigma
   1.14) and no entry at or above sigma_hi, so the head does not depend on it. At z_tail = 1 one of the four fixed points
   at or above sigma_hi started there.

### Deviations

- None from the frozen rules. Below the marker, before the run: the freeze record's time was corrected
  (20:40 -> 20:15). The orchestrator's keep-awake helper held the machine awake from 20:20 until the run ended; the run
  was not interrupted (its stage times and the kappa tables add up to its wall time).
""" % (line, ck)
text.encode('ascii')
P.write_bytes(data + text.encode('ascii'))
d2 = P.read_bytes()
assert hashlib.sha256(d2[:d2.index(MARKER) + len(MARKER)]).hexdigest() == EXPECTED
print('appended %d bytes; prefix intact' % len(text))
