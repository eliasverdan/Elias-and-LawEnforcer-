"""Test GL-JN3: write the freeze witness (once). Checks first: one marker, no carriage returns, no unfilled
placeholder above the marker, lines of at most 118 characters, nothing below the marker, the pinned files exist,
the read-only sources and the copied-from sources have the listed sha256. Standard library only.
Usage: python gljn3_freeze.py"""
import sys
sys.dont_write_bytecode = True
import gljn3_common as C3

PINS = ['gljn3/gljn3_common.py', 'gljn3/gljn3_eng.py', 'gljn3/gljn3_nu.py', 'gljn3/gljn3_server.py',
        'gljn3/gljn3_summary.py', 'gljn3/gljn3_freeze.py', 'gljn3/stubs/s2.py', 'gljn3/stubs/order.py',
        'gljn3/stubs/margin.py', 'gljn3/stubs/fine.py', 'gljn3/stubs/ctl.py', 'gljn3/start_worker.ps1',
        'gljn3/start_nu.ps1', 'working/BRIEF_GLJN3.txt']
if C3.WITNESS.exists():
    raise SystemExit('ABORT: the witness exists')
data = C3.PROTO.read_bytes()
h, n = C3.prefix_hash()
assert n == 1 and h, 'marker count %s' % n
i = data.index(C3.MARKER) + len(C3.MARKER)
pre = data[:i]
assert b'\r' not in data, 'carriage return in the protocol'
assert b'@@' not in pre, 'unfilled placeholder above the marker'
long = [k + 1 for k, ln in enumerate(pre.decode('utf-8').split('\n')) if len(ln) > 118]
assert not long, 'lines longer than 118 characters: %s' % long
assert data[i:].strip() == b'', 'text below the marker before the freeze'
C3.check_sources()
lines = ['GL-JN3 FREEZE WITNESS',
         'protocol working/GLJN3_PROTOCOL.txt, prefix through the marker line (without its newline)',
         'sha256 %s' % h, 'prefix bytes %d' % len(pre), 'UTC %s' % C3.utc(),
         'pins (sha256, two spaces, path relative to N/gl_joint_nt3_2026-11-11/):']
for name in PINS:
    lines.append('%s  %s' % (C3.sha256_file(C3.NOTE / name), name))
lines.append('read-only sources (sha256, two spaces, path relative to N/), all verified at the freeze:')
for k, v in C3.SOURCES.items():
    lines.append('%s  %s' % (v, k))
lines.append('sources copied with changes into gljn3/ (sha256 of the source as copied; verified at the freeze):')
for k, v in C3.COPIED.items():
    lines.append('%s  %s' % (v, k))
C3.WITNESS.write_text('\n'.join(lines) + '\n', encoding='utf-8', newline='\n')
print('\n'.join(lines))
