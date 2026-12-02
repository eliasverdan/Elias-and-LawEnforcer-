"""Append the freeze record below the marker of the frozen protocol (the prefix stays intact; checked)."""
import hashlib
import pathlib

SR = pathlib.Path(__file__).resolve().parents[2]
P = SR / 'RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED = 'f62556eb38337cd220961196f4e5cb43f360b2a00202ada664928866a74666c1'


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


data = P.read_bytes()
assert data.count(MARKER) == 1
assert hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest() == EXPECTED
assert data.endswith(MARKER + b'\n'), 'something already follows the marker'
S = SR / 'scripts'
rec = """
## Freeze record (13 October 2026, about 16:40)

- **Frozen** from NOTES/protocol_draft_v3.txt by NOTES/freeze_tsn.py (the status sentence set). Prefix sha256
  %s (one marker), printed by freeze_tsn.py and confirmed by dry tsn_controls run 16 (prefix source: this file),
  then set as tsn_common.EXPECTED_SHA.
- **Scripts at the freeze (sha256):** tsn_common.py %s (EXPECTED_SHA set; with that line reset to 'TO_BE_FROZEN' it is
  a7e92ee1e49395eb717fe93c21eb6eb26f9aeeb30bd31ef7031ffbe7b52e3856, the file of the dry runs below), tsn_run.py %s,
  tsn_controls.py %s. Pinned imports unchanged (C0 MATCH in every run below).
- **Referee:** NOTES/referee_report.txt (FREEZE AFTER FIXES); dispositions NOTES/referee_disposition.txt (every Major and
  Minor finding adopted; N1 and N2 not adopted, noted).
- **Dry runs of the final code** (NOTES/dry/; synthetic texture and pins, not physics):
  - tsn_controls runs 14, 15 and 16: ALL PASS (C0; R1 (a)-(g); R2 77 rows; R3 with the variant H2-FIXED's inputs and
    the fixed-point thresholds, x to 1e-9; S2N (a)-(k) with 16 hand-built search cases and the unresolved-pass cases).
  - tsn_run run 14 (all eight grid points, primary cap, the variant at grid points 1-4): R0 PASS (303 exact points, max
    deviation 0); 72 jobs (56 grid + 16 variant), none failed; decisive set: 16 chart points searched (mirror starts 9,
    secant 9, bracket 6, downward sweep 24 evaluations, 34 evaluations above the cap), 11 converged, 5 left the range
    at the bottom, unresolved 0, search errors 0; synthetic head OVERLAP; H2-FIXED computed (synthetic EMPTY); timing
    R0 392 s, grid 2352 s, decisive 42 s, search 95 s (tiny sizes, with run 15 running alongside).
  - tsn_run run 15 (grid points 0, 4, 7; TSN_SYNTH_FP_ERROR=1): R0 PASS (303, deviation 0); the forced error recorded
    as status 'error' and counted (search errors 1); synthetic head OVERLAP stands (rule 4); mirror starts, secant,
    bracket, downward sweep and the map fallback exercised; H2-FIXED computed at grid point 4.
  - Not computed end to end: the flat step and the backtrack (not met on the synthetic texture; S2N (k) covers them);
    "INCONCLUSIVE (search errors)" with a FAIL-side head (S2N (f) covers decide_head).
  - tsn_run runs 10 and 11 stopped at the control gate (the controls record of another run number) and run 13 was
    stopped by the orchestrator before its grid stage, to correct the printed implementation notes: no computation;
    logs kept. Synthetic runs 2-9 used earlier code (build report sec. 8 bis and dry run 9 of the draft-v2 code).
- **Superseded:** build report sec. 8 bis's list of final scripts (pre-referee); the draft-v2 freeze plan.
- **Next:** tsn_controls.py --run 1, then tsn_run.py --run 1 (real), Codex CPython 3.12.14, eight workers.
""" % (EXPECTED, sha(S / 'tsn_common.py'), sha(S / 'tsn_run.py'), sha(S / 'tsn_controls.py'))
rec.encode('ascii')
P.write_bytes(data + rec.encode('ascii'))
d2 = P.read_bytes()
assert hashlib.sha256(d2[:d2.index(MARKER) + len(MARKER)]).hexdigest() == EXPECTED
print('appended %d bytes; prefix intact' % len(rec))
