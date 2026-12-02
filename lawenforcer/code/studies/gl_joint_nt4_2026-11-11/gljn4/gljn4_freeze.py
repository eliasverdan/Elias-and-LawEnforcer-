"""Test GL-JN4: write the freeze witness (once). After GL-JN3's gljn3_freeze.py. Checks first: one marker, no
carriage returns, no unfilled placeholder above the marker, lines of at most 118 characters, nothing below the
marker, the pinned files exist, the read-only sources and the copied-from sources have the listed sha256, the brief
has the sha256 the main session gave, EVERY CONTROL (C1-C8, last run of each) passed AND carries code hashes equal
to the files that are pinned now (so that the controls provably ran with the pinned code), and no output of the
rule or of the chain exists. Standard library only.
Usage: python gljn4_freeze.py   (run inside a worker through stubs/freeze.py)"""
import sys, re
sys.dont_write_bytecode = True
import gljn4_common as C4

BRIEF_SHA = '5433c81a50232b9374fee497d2e2a783830cca08c78d5e80d6833d6e84224902'
STUBS = ['gljn4/stubs/rule.py', 'gljn4/stubs/s2.py', 'gljn4/stubs/order.py', 'gljn4/stubs/margin.py',
         'gljn4/stubs/fine.py', 'gljn4/stubs/compare.py', 'gljn4/stubs/other.py', 'gljn4/stubs/summary.py',
         'gljn4/stubs/freeze.py']
PINS = list(C4.CODE) + STUBS + ['working/BRIEF_GLJN4.txt']
CONTROLS = ('C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7', 'C8')
if C4.WITNESS.exists():
    raise SystemExit('ABORT: the witness exists')
data = C4.PROTO.read_bytes()
h, n = C4.prefix_hash()
assert n == 1 and h, 'marker count %s' % n
i = data.index(C4.MARKER) + len(C4.MARKER)
pre = data[:i]
assert b'\r' not in data, 'carriage return in the protocol'
assert b'@@' not in pre, 'unfilled placeholder above the marker'
assert all(c < 128 for c in pre), 'non-ASCII byte above the marker'
long = [k + 1 for k, ln in enumerate(pre.decode('utf-8').split('\n')) if len(ln) > 118]
assert not long, 'lines longer than 118 characters: %s' % long
assert data[i:].strip() == b'', 'text below the marker before the freeze'
C4.check_sources()
assert C4.sha256_file(C4.WORK / 'BRIEF_GLJN4.txt') == BRIEF_SHA, 'the brief changed'
code = C4.code_hashes()
assert all(code.values()), 'a code file is missing: %s' % code
ctl = {}
for nm in CONTROLS:
    fs = sorted(C4.OUT.glob('%s_run*.json' % nm), key=lambda f: int(re.search(r'_run(\d+)\.json$', f.name).group(1)))
    assert fs, 'control %s has no output' % nm
    d = C4.load(fs[-1])
    assert d.get('ok') is True, 'control %s (%s) did not pass' % (nm, fs[-1].name)
    need = C4.NU_CODE if nm == 'C7' else C4.ENGINE_CODE
    got = d.get('code') or {}
    assert all(got.get(k) == code[k] for k in need), 'control %s (%s) ran with other code: %s' % (nm, fs[-1].name, got)
    ctl[nm] = (fs[-1].name, C4.sha256_file(fs[-1]), d.get('utc'))
early = [f.name for pat in ('RULE_*.json', 'S2_c*.json', 'S3_c*.json', 'O_c*.json', 'M_c*.json', 'F_c*.json',
                            'CMP_c*.json', 'OTHER_*.json') for f in C4.OUT.glob(pat)]
assert not early, 'decisive outputs exist before the freeze: %s' % early
lines = ['GL-JN4 FREEZE WITNESS',
         'protocol working/GLJN4_PROTOCOL.txt, prefix through the marker line (without its newline)',
         'sha256 %s' % h, 'prefix bytes %d' % len(pre), 'UTC %s' % C4.utc(),
         'pins (sha256, two spaces, path relative to N/gl_joint_nt4_2026-11-11/):']
for name in PINS:
    lines.append('%s  %s' % (C4.sha256_file(C4.NOTE / name), name))
lines.append('controls (name, last output, its sha256, its UTC); each passed and carries the code hashes pinned above:')
for nm in CONTROLS:
    lines.append('%s  %s  %s  %s' % (nm, ctl[nm][0], ctl[nm][1], ctl[nm][2]))
lines.append('read-only sources (sha256, two spaces, path relative to N/), all verified at the freeze:')
for k, v in C4.SOURCES.items():
    lines.append('%s  %s' % (v, k))
lines.append('sources copied with changes into gljn4/ (sha256 of the source as copied; verified at the freeze):')
for k, v in C4.COPIED.items():
    lines.append('%s  %s' % (v, k))
C4.WITNESS.write_text('\n'.join(lines) + '\n', encoding='utf-8', newline='\n')
print('\n'.join(lines))
