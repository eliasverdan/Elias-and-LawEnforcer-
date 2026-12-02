"""The freeze of Test S-nu-T (protocol sec. 0.5, rule 1): copies the final draft (argument: its file name in this folder)
to SR/RESULTS_2026-10-14_testS-nu-T_tail_rule.md with the status sentence set, and prints the prefix sha256 (the raw
bytes up to and including the marker, as tst_common computes it).  Refuses if the protocol file exists.  A dry
tst_controls run then confirms the sha256 before EXPECTED_SHA is set."""
import hashlib
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
SR = HERE.parent.parent
DST = SR / 'RESULTS_2026-10-14_testS-nu-T_tail_rule.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
STATUS_OLD = b'NOT FROZEN.'
STATUS_NEW = b'Frozen.'                   # the next header sentence says where the prefix sha256 is recorded (referee N10)

src = HERE / sys.argv[1]
data = src.read_bytes()
assert b'\r' not in data, 'CR in the draft'
data.decode('ascii')
assert data.count(MARKER) == 1, 'marker count %d' % data.count(MARKER)
assert data.count(STATUS_OLD) == 1, 'status sentence count %d' % data.count(STATUS_OLD)
data = data.replace(STATUS_OLD, STATUS_NEW)
if DST.exists():
    sys.exit('REFUSED: %s exists' % DST)
DST.write_bytes(data)
print('written %s (%d bytes)' % (DST, len(data)))
print('prefix sha256 %s' % hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest())
