"""rc1_integrity.py -- referee check R1 (Test HG-L). Hashes, the pre-freeze one-line edit, engine-block identity.
Reads files only; writes nothing but stdout."""
import hashlib, pathlib, re

HERE = pathlib.Path(__file__).resolve().parent
T = HERE.parent.parent            # test folder
N = T.parent                      # notes
SCAN = T / 'working' / 'hgl_scan.py'
SM = N / 'obstruction_audit_2026-10-28' / 'working' / 'U_work' / 'two_step_line_2loop.py'
PS = N.parent / 'scripts' / 'pt_engine.py'

def h(b):
    return hashlib.sha256(b).hexdigest()

files = {'PROTOCOL.txt': T / 'PROTOCOL.txt', 'hgl_scan.py': SCAN, 'two_step_line_2loop.py': SM, 'pt_engine.py': PS,
         'prefreeze out': T / 'working/prefreeze/hgl_controls_prefreeze_output.txt',
         'prefreeze run0': T / 'working/prefreeze/hgl_controls_prefreeze_run0_output.txt'}
for k, p in files.items():
    b = p.read_bytes()
    print('%-24s %s  %6d bytes  CR count %d' % (k, h(b), len(b), b.count(b'\r')))

# pre-freeze edit: restore the PROTO_SHA line
src = SCAN.read_bytes()
old = b"PROTO_SHA = '526806b70ad8c60ec3520cbbdf8b7aa90b6c219b60e1094182b9cc4ec2074eb7'"
new = b"PROTO_SHA = None          # filled in after the freeze (FREEZE.txt)"
print('PROTO_SHA line occurs %d time(s)' % src.count(old))
restored = src.replace(old, new)
print('restored hash %s (FREEZE: 1088f349ba44c614407c9bca29ef3787b0807bc099e497bf31fe8152cee1972a)' % h(restored))
pf = (T / 'working/prefreeze/hgl_controls_prefreeze_output.txt').read_text()
m = re.search(r'sha256 hgl_scan.py\s+([0-9a-f]{64})', pf)
print('hash printed in prefreeze final output: %s' % (m.group(1) if m else None))
pf0 = (T / 'working/prefreeze/hgl_controls_prefreeze_run0_output.txt').read_text()
m0 = re.search(r'sha256 hgl_scan.py\s+([0-9a-f]{64})', pf0)
print('hash printed in prefreeze run0 output:  %s' % (m0.group(1) if m0 else None))
for lab, f in (('final', pf), ('run0', pf0)):
    m1 = re.search(r'sha256 PROTOCOL.txt\s+([0-9a-f]{64})', f)
    print('PROTOCOL hash printed in prefreeze %s: %s' % (lab, m1.group(1) if m1 else None))

# engine blocks, by a different slicing method (splitlines keepends, 1-based line numbers)
def lines(b):
    return b.splitlines(keepends=True)
sl = lines(src)
def block(tag):
    i = next(n for n, l in enumerate(sl) if l.rstrip(b'\n') == b'# >>> ' + tag)
    j = next(n for n, l in enumerate(sl) if l.rstrip(b'\n') == b'# <<< ' + tag)
    return b''.join(sl[i + 1:j])
smb = b''.join(lines(SM.read_bytes())[9:126])     # 1-based lines 10..126
psb = b''.join(lines(PS.read_bytes())[218:330])   # 1-based lines 219..330
print('ENGINE-SM identical to l.10-126: %s (%d bytes, sha %s)' % (block(b'ENGINE-SM') == smb, len(smb), h(smb)[:16]))
print('ENGINE-PS identical to l.219-330: %s (%d bytes, sha %s)' % (block(b'ENGINE-PS') == psb, len(psb), h(psb)[:16]))
# context: what are the boundary lines of each source block?
for lab, b, a, z in (('SM', SM.read_bytes(), 10, 126), ('PS', PS.read_bytes(), 219, 330)):
    L = lines(b)
    print('%s source l.%d: %r' % (lab, a - 1, L[a - 2][:90]))
    print('%s source l.%d: %r' % (lab, a, L[a - 1][:90]))
    print('%s source l.%d: %r' % (lab, z, L[z - 1][:90]))
    print('%s source l.%d: %r' % (lab, z + 1, L[z][:90]))

# diff between the run0 and final prefreeze outputs (control values)
a = [l for l in pf0.splitlines() if l.startswith('[') or l.strip().startswith('KH')]
b = [l for l in pf.splitlines() if l.startswith('[') or l.strip().startswith('KH')]
print('control lines identical between run0 and final: %s (%d vs %d lines)' % (a == b, len(a), len(b)))
for x, y in zip(a, b):
    if x != y:
        print('  run0 : ' + x[:110]); print('  final: ' + y[:110])
