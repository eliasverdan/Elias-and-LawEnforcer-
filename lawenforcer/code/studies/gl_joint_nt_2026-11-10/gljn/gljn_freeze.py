"""Test GL-JN: write the freeze witness (once). Checks first: one marker, no carriage returns, no unfilled
placeholder above the marker, lines of at most 118 characters, the pinned files exist. Standard library only.
Usage: python gljn_freeze.py"""
import sys
sys.dont_write_bytecode = True
import gljn_common as CM

PINS = ['gljn/gljn_common.py', 'gljn/gljn_eng.py', 'gljn/gljn_s2.py', 'gljn/gljn_nu.py', 'gljn/gljn_server.py',
        'gljn/gljn_jobs.py', 'gljn/gljn_freeze.py', 'working/GLJN_FRAME_A.json', 'working/GLJN_C_SCALE.txt']
if CM.WITNESS.exists():
    raise SystemExit('ABORT: the witness exists')
data = CM.PROTO.read_bytes()
h, n = CM.prefix_hash()
assert n == 1 and h, 'marker count %s' % n
i = data.index(CM.MARKER) + len(CM.MARKER)
pre = data[:i]
assert b'\r' not in data, 'carriage return in the protocol'
assert b'@@' not in pre, 'unfilled placeholder above the marker'
long = [k + 1 for k, ln in enumerate(pre.decode('utf-8').split('\n')) if len(ln) > 118]
assert not long, 'lines longer than 118 characters: %s' % long
assert data[i:].strip() == b'', 'text below the marker before the freeze'
lines = ['GL-JN FREEZE WITNESS', 'protocol working/GLJN_PROTOCOL.txt, prefix through the marker line (without its newline)',
         'sha256 %s' % h, 'prefix bytes %d' % len(pre), 'UTC %s' % CM.utc(),
         'pins (sha256, two spaces, path relative to N/gl_joint_nt_2026-11-10/):']
for name in PINS:
    lines.append('%s  %s' % (CM.sha256_file(CM.NOTE / name), name))
CM.WITNESS.write_text('\n'.join(lines) + '\n', encoding='utf-8', newline='\n')
print('\n'.join(lines))
