"""Referee check R1 (integrity). Read-only: hashes, pre-freeze / frozen reconstructions, ENGINE block, Part A diff.
Run: python -B r1_integrity.py   (from any folder; paths are absolute from this file)."""
import hashlib, pathlib, itertools

HERE = pathlib.Path(__file__).resolve().parent          # .../working/referee_checks
W = HERE.parent                                         # .../working
T = W.parent                                            # test folder
OA = T.parent / 'obstruction_audit_2026-10-28' / 'working' / 'U_work' / 'two_step_line_2loop.py'

def sha(b):
    return hashlib.sha256(b).hexdigest()

files = {'PROTOCOL.txt': T / 'PROTOCOL.txt', 'working/g5_scan.py': W / 'g5_scan.py',
         'two_step_line_2loop.py': OA, 'prefreeze output': W / 'prefreeze' / 'g5_controls_prefreeze_output.txt',
         'run1 crash log': W / 'g5_scan_run1_crash_output.txt', 'run2 output': W / 'g5_scan_output.txt'}
print('1. sha256 and sizes')
for k, p in files.items():
    b = p.read_bytes()
    print('   %-24s %s  %6d bytes  CRLF: %s' % (k, sha(b), len(b), b'\r\n' in b))

proto = (T / 'PROTOCOL.txt').read_bytes()
print('\n2. PROTOCOL truncated to the frozen 12094 bytes')
print('   sha256 =', sha(proto[:12094]), '(FREEZE: affa4d78c0dc3356...)')
print('   last frozen line :', proto[:12094].split(b'\n')[-2][:60])
print('   appended part starts:', proto[12094:12094 + 40])

scr = (W / 'g5_scan.py').read_bytes()
lines = scr.split(b'\n')          # LF-only file: line i (1-based) is lines[i-1]
print('\n3. current script, lines 23 and 211-212:')
for i in (23, 211, 212):
    print('   %3d: %r' % (i, lines[i - 1]))
pre_line = b'PROTO_SHA = None          # filled in after the freeze (FREEZE.txt)'
pre = lines[:22] + [pre_line] + lines[23:210] + lines[212:]
pre_b = b'\n'.join(pre)
print('   reconstructed pre-freeze script: sha256 =', sha(pre_b), len(pre_b), 'bytes')
print('   FREEZE pre-freeze hash          : fa0a203235aebf58a201a7d1744110668b9b398ff752fb8f11b25a6a36f21f86')
print('   match:', sha(pre_b) == 'fa0a203235aebf58a201a7d1744110668b9b398ff752fb8f11b25a6a36f21f86')

# frozen version: pre-freeze with line 23 replaced by the frozen PROTO_SHA line (comment unknown)
need = 20026 - (len(pre_b) - len(pre_line))
print('\n4. frozen script: line 23 must be %d bytes long' % need)
H = b"'affa4d78c0dc3356a2aa70c3e9750587ecf4b5e6d0e6e6f99ab7edea21b62c50'"
target = 'e636c2217db330ac16bb13c8f6bb65ad4004b0551862d80d13994bee9427cd02'
found = None
comments = [b'# FREEZE.txt', b'# FREEZE.txt, frozen hash', b'# FREEZE.txt (frozen hash)', b'# frozen (FREEZE.txt)',
            b'# frozen hash (FREEZE.txt)', b'# filled in after the freeze (FREEZE.txt)', b'# the frozen hash, FREEZE.txt',
            b'# FREEZE.txt, frozen 09:49', b'# FREEZE.txt, frozen', b'# frozen: FREEZE.txt', b'# sha256 in FREEZE.txt',
            b'# FREEZE.txt, freeze', b'# set at the freeze (FREEZE.txt)', b'# FREEZE.txt, 3 Nov 09:49']
for c, sp in itertools.product(comments, range(0, 12)):
    cand = b'PROTO_SHA = ' + H + b' ' * sp + c
    if len(cand) != need:
        continue
    fb = b'\n'.join(lines[:22] + [cand] + lines[23:210] + lines[212:])
    if sha(fb) == target:
        found = cand
        break
print('   exact frozen line found:', found)
# what can be said without the exact line: the frozen file differs from the pre-freeze file only in line 23 (FREEZE),
# and the current file differs from the pre-freeze file only in line 23 and the two guard lines (shown in 3).

print('\n5. ENGINE block')
eng = OA.read_bytes().split(b'\n')[9:126]          # lines 10-126
mine = lines[37:154]                               # lines 38-154
print('   OA lines 10-126 : %d lines, first %r, last %r' % (len(eng), eng[0], eng[-1]))
print('   g5 lines 38-154 : %d lines, first %r, last %r' % (len(mine), mine[0], mine[-1]))
print('   byte-identical:', b'\n'.join(eng) == b'\n'.join(mine), ' sha256', sha(b'\n'.join(eng))[:16],
      sha(b'\n'.join(mine))[:16])
print('   line 37 / 155:', lines[36], '|', lines[154])

print('\n6. Part A: run 1 log against run 2 output (lines 3-27)')
r1 = (W / 'g5_scan_run1_crash_output.txt').read_bytes().split(b'\n')
r2 = (W / 'g5_scan_output.txt').read_bytes().split(b'\n')
same = r1[2:27] == r2[2:27]
print('   lines 3-27 identical:', same)
if not same:
    for i, (a, b) in enumerate(zip(r1[2:27], r2[2:27])):
        if a != b:
            print('   differs at line', i + 3, a[:80], b[:80])
print('   run-1 header:', r1[0], r1[1])
print('   run-2 header:', r2[0], r2[1])
print('   prefreeze header:', (W / 'prefreeze' / 'g5_controls_prefreeze_output.txt').read_bytes().split(b'\n')[:2])
nrows = sum(1 for l in r2 if l.startswith(b'    (') and b' mu ' in l)
print('   run 2: two-loop rows printed =', nrows)
