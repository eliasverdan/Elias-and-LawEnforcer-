"""Append the freeze record below the marker of the frozen Test S-nu-T protocol (the prefix is checked before and after)."""
import hashlib
import pathlib

SR = pathlib.Path(__file__).resolve().parents[2]
P = SR / 'RESULTS_2026-10-14_testS-nu-T_tail_rule.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED = '8a554651056bce5c91e42fbf37f0c98e9a658726eb3c6d0268dd9370f4c1c023'


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


data = P.read_bytes()
assert data.count(MARKER) == 1
assert hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest() == EXPECTED
assert data.endswith(MARKER + b'\n'), 'something already follows the marker'
S = SR / 'scripts'
rec = """
## Freeze record (14 October 2026, about 20:40)

- **Frozen** from NOTES/protocol_draft_v3.txt by NOTES/freeze_tst.py (the status sentence set). Prefix sha256
  %s (one marker), printed by freeze_tst.py and confirmed by dry tst_controls run 10 (prefix source: this file), then
  set as tst_common.EXPECTED_SHA.
- **Scripts at the freeze (sha256):** tst_common.py %s (EXPECTED_SHA set; with that line reset to 'TO_BE_FROZEN' it is
  d747d48a0cc8d9e0da63f65f85cf4fbd3fbe4cfb99628ff886ea60b31806c5f6, the file of the dry runs below), tst_controls.py %s,
  tst_run.py %s. Pinned imports unchanged (C0 MATCH in every run below).
- **Referee:** NOTES/referee_report.txt (FREEZE AFTER FIXES: 2 Major, 7 Minor, 12 Notes); dispositions
  NOTES/referee_disposition.txt (every Major and Minor finding adopted, the Notes as wording; M2 by its preferred fix,
  grid point 2 added to the re-search). The builder's three wording calls after the referee (the S3 R_lo text, the
  TEMPERATURE-ROBUST row read as the overall label, "at the other threshold columns") were accepted by the orchestrator.
- **Dry runs of the final code** (NOTES/dry/):
  - tst_controls runs 8, 9 and 10: ALL PASS (C0; T1-T5; S2T). T3 reproduces the 42 real carriers at the frozen rule,
    their sigma included, with deviation 0.
  - tst_run run 8 (synthetic; grid point 3, z_tail 2, every strict pass removed, a forced stage-A error): R0 PASS (298
    points, deviation 0); "INCONCLUSIVE (search errors)" with the stage-A errors printed and the qualifier "z_tail = 2
    undecided" (before the S1 fix this case read EDGE-DEPENDENT).
  - tst_run run 9 (synthetic; grid points 2-7, z_tail 2 and 1, 8 + 96 jobs, 54 min): R0, stage A and the sigma check
    pass; no job failed; z_tail 2 union OVERLAP (strict passes' producer z_start up to 1.999999888, none above 2);
    z_tail 1 OVERLAP; synthetic head EDGE-ROBUST with the graded qualifier.
  - Not run end to end: the N9, N6 and S6 exits, a printed FULL condition, CELL-ONLY, grid short, a deduction failure,
    a crash (S2T and code reading cover them).
- **Next:** tst_controls.py --run 1, then tst_run.py --run 1 (real), Codex CPython 3.12.14, eight workers.
""" % (EXPECTED, sha(S / 'tst_common.py'), sha(S / 'tst_controls.py'), sha(S / 'tst_run.py'))
rec.encode('ascii')
P.write_bytes(data + rec.encode('ascii'))
d2 = P.read_bytes()
assert hashlib.sha256(d2[:d2.index(MARKER) + len(MARKER)]).hexdigest() == EXPECTED
print('appended %d bytes; prefix intact' % len(rec))
