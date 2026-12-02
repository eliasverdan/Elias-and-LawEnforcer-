"""Test GL-JN2: write the freeze witness (once). Checks first: one marker, no carriage returns, no unfilled
placeholder above the marker, lines of at most 118 characters, nothing below the marker, the pinned files exist,
the read-only sources have the listed sha256. Standard library only.
Usage: python gljn2_freeze.py"""
import sys
sys.dont_write_bytecode = True
import gljn2_common as C2

PINS = ['gljn2/gljn2_common.py', 'gljn2/gljn2_eng.py', 'gljn2/gljn2_nu.py', 'gljn2/gljn2_server.py',
        'gljn2/gljn2_summary.py', 'gljn2/gljn2_freeze.py', 'gljn2/stubs/s2.py', 'gljn2/stubs/order.py',
        'gljn2/stubs/margin.py', 'gljn2/run_s1_lane.sh', 'gljn2/run_chain.sh']
if C2.WITNESS.exists():
    raise SystemExit('ABORT: the witness exists')
data = C2.PROTO.read_bytes()
h, n = C2.prefix_hash()
assert n == 1 and h, 'marker count %s' % n
i = data.index(C2.MARKER) + len(C2.MARKER)
pre = data[:i]
assert b'\r' not in data, 'carriage return in the protocol'
assert b'@@' not in pre, 'unfilled placeholder above the marker'
long = [k + 1 for k, ln in enumerate(pre.decode('utf-8').split('\n')) if len(ln) > 118]
assert not long, 'lines longer than 118 characters: %s' % long
assert data[i:].strip() == b'', 'text below the marker before the freeze'
C2.check_sources()
lines = ['GL-JN2 FREEZE WITNESS',
         'protocol working/GLJN2_PROTOCOL.txt, prefix through the marker line (without its newline)',
         'sha256 %s' % h, 'prefix bytes %d' % len(pre), 'UTC %s' % C2.utc(),
         'pins (sha256, two spaces, path relative to N/gl_joint_nt2_2026-11-11/):']
for name in PINS:
    lines.append('%s  %s' % (C2.sha256_file(C2.NOTE / name), name))
lines.append('read-only sources (sha256, two spaces, path relative to N/), all verified at the freeze:')
for k, v in C2.SOURCES.items():
    lines.append('%s  %s' % (v, k))
C2.WITNESS.write_text('\n'.join(lines) + '\n', encoding='utf-8', newline='\n')
print('\n'.join(lines))
