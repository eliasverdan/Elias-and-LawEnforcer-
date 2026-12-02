"""Build report sec. 13 from its three parts and the driver-test text; fills the placeholders, checks them, writes
NOTES/build_report_sec13_DRAFT.txt and (with --append) appends it to NOTES/build_report.txt (LF; once)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import hashlib
import io
import os
import sys

S = os.path.dirname(os.path.abspath(__file__))
N = str(_REPO / "code/studies/test_mj_2026-10-01")
C = os.path.join(N, 'scratchpad_copies')


def rd(p):
    with io.open(p, 'r', encoding='ascii', newline='') as f:
        return f.read()


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


p1, p2, p3 = (rd(os.path.join(S, 'br13_part%d.txt' % i)) for i in (1, 2, 3))
tests = rd(os.path.join(S, 'drive_tests_text.txt'))
bud = tests.split('@@BUDGET\n', 1)[1].rstrip('\n')
run28 = rd(os.path.join(S, 'br13_run28.txt')).rstrip('\n')
p2 = p2.replace('    (f) Run 28, the PASS path forced, fresh: [RUN 28]', run28)
p2 = p2.replace('        Timings are in 13.5\'s budget lines (protocol sec. 6).',
                '    (h) Timings (as in protocol sec. 6):\n' + '\n'.join('    ' + l[4:] if l.startswith('    ') else l
                                                                         for l in bud.split('\n')[1:]))
p3 = p3.replace('<V6SHA>', sha(os.path.join(N, 'protocol_draft_v6.txt')))
p3 = p3.replace('<MAKEV6SHA>', sha(os.path.join(C, 'make_v6.py')))
p3 = p3.replace('<NEGSHA>', sha(os.path.join(C, 'drive_negative_tests.py')))
p3 = p3.replace('<SUMSHA>', sha(os.path.join(C, 'drive_summary.py')))
sec = p1 + p2 + p3
for bad in ('[RUN 28', '<V6SHA>', '<MAKEV6SHA>', '<NEGSHA>', '<SUMSHA>', '[DRIVER', '\r'):
    assert bad not in sec, bad
assert all(ord(c) < 128 for c in sec)
assert sec.startswith('\n====') and sec.endswith('\n')
long_ = [(i + 1, len(l)) for i, l in enumerate(sec.split('\n')) if len(l) > 124]
print('sec. 13: %d lines; lines over 124 chars: %s' % (sec.count('\n'), long_))
with io.open(os.path.join(N, 'build_report_sec13_DRAFT.txt'), 'w', encoding='ascii', newline='\n') as f:
    f.write(sec)
if '--append' in sys.argv:
    br = os.path.join(N, 'build_report.txt')
    old = rd(br)
    assert old.endswith('\n') and '\n13. PHASE 6' not in old, 'sec. 13 already appended'
    with io.open(br, 'a', encoding='ascii', newline='\n') as f:
        f.write(sec)
    new = rd(br)
    assert new == old + sec
    print('appended: build_report.txt %d -> %d lines, sha256 %s' % (old.count('\n'), new.count('\n'), sha(br)))
