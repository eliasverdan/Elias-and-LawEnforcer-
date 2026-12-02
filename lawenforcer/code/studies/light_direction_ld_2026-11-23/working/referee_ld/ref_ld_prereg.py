"""Referee LD, step 1: pre-registration (no engine import).
 - the PROTOCOL_LD prefix sha256 against the witness;
 - file times: protocol / witness / drivers / stdout / JSON;
 - every driver's and import's current sha256 against the provenance recorded in its output JSON;
 - the earlier checks' files that LD reads (bv_run_K1.json, bv_btreat_K1.json, ri_run_k*.json, ref_ri_dir_k*.json,
   vc_c3_diag_run1_output.txt) are listed with their times, to confirm they predate LD.
Writes nothing outside referee_ld/.
"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import datetime
import hashlib
import json
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
LD = W.parent
NOTES = LD.parent
MARK = b'----- marker: everything above this line is frozen -----'


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def mt(p):
    return datetime.datetime.fromtimestamp(pathlib.Path(p).stat().st_mtime).strftime('%Y-%m-%d %H:%M:%S.%f')


print('== 1. protocol prefix')
b = (LD / 'PROTOCOL_LD.txt').read_bytes()
print('CR bytes in protocol:', b.count(b'\r'))
print('marker count:', b.count(MARK))
h = hashlib.sha256(b[:b.index(MARK)]).hexdigest()
wit = (LD / 'FREEZE_WITNESS_LD.txt').read_text(encoding='utf-8')
print('recomputed prefix sha256:', h)
print('witness:', wit.strip().replace('\n', ' | '))
print('MATCH' if h in wit else 'MISMATCH')
print('bytes after marker:', len(b) - b.index(MARK) - len(MARK), repr(b[b.index(MARK) + len(MARK):][:200]))
print('full protocol sha256:', sha(LD / 'PROTOCOL_LD.txt'))

print('\n== 2. file times (local)')
names = ['PROTOCOL_LD.txt', 'FREEZE_WITNESS_LD.txt', 'freeze_witness_ld.py', 'NOTE.md']
for n in names:
    print(f'  {mt(LD / n)}  {n}')
for p in sorted(W.glob('*.py')) + sorted(W.glob('*_output.txt')) + sorted(W.glob('*_stderr.txt')) + sorted((W / 'out').glob('*.json')):
    print(f'  {mt(p)}  {p.relative_to(W)}  ({p.stat().st_size} B)')

print('\n== 3. provenance: current sha256 vs recorded')
src = {
    'ld_dir.py': W / 'ld_dir.py', 'ld_common.py': W / 'ld_common.py', 'ld_x.py': W / 'ld_x.py',
    'ld_bv.py': W / 'ld_bv.py', 'ld_btreat.py': W / 'ld_btreat.py', 'ld_ri.py': W / 'ld_ri.py', 'ld_score.py': W / 'ld_score.py',
    'vc_common.py': NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working' / 'vc_common.py',
    'bv_common.py': NOTES / 'benchmark_check_bv_2026-11-22' / 'working' / 'bv_common.py',
    'bv_lib.py': NOTES / 'benchmark_check_bv_2026-11-22' / 'working' / 'bv_lib.py',
    'bv_flow.py': NOTES / 'benchmark_check_bv_2026-11-22' / 'working' / 'bv_flow.py',
    'ri_common.py': NOTES / 'rg_improved_matching_ri_2026-11-23' / 'working' / 'ri_common.py',
}
cur = {k: sha(v) for k, v in src.items()}
allok = True
for j in sorted((W / 'out').glob('*.json')):
    d = json.loads(j.read_text(encoding='utf-8'))
    prov = d.get('provenance')
    if prov is None:
        print(f'  {j.name}: no provenance field')
        continue
    for k, v in prov.items():
        ok = cur.get(k) == v
        allok &= ok
        print(f'  {j.name}: {k:14s} recorded {v[:16]}... current {cur.get(k, "?")[:16]}... {"OK" if ok else "DIFFERS"}')
print('ALL PROVENANCE MATCH' if allok else 'SOME PROVENANCE DIFFERS')
print('  ld_score.py current sha256 (ld_score.json has no provenance):', cur['ld_score.py'])
print('  vc_common.py current vs DISPOSITIONS_VC record 42aa55e7...:', cur['vc_common.py'][:16],
      'OK' if cur['vc_common.py'].startswith('42aa55e7e637af74') else 'DIFFERS')

print('\n== 4. earlier checks\' inputs read by LD (times)')
ins = [NOTES / 'benchmark_check_bv_2026-11-22' / 'working' / 'out' / 'bv_run_K1.json',
       NOTES / 'benchmark_check_bv_2026-11-22' / 'working' / 'out' / 'bv_btreat_K1.json',
       NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working' / 'vc_c3_diag_run1_output.txt']
ins += sorted((NOTES / 'rg_improved_matching_ri_2026-11-23' / 'working' / 'out').glob('ri_run_k*.json'))
ins += sorted((NOTES / 'rg_improved_matching_ri_2026-11-23' / 'working' / 'referee_ri' / 'out').glob('ref_ri_dir_k*.json'))
ins += [p for p in src.values() if 'light_direction' not in str(p)]
for p in ins:
    print(f'  {mt(p)}  {p.relative_to(NOTES)}  sha {sha(p)[:16]}')

print('\n== 5. driver headers: do they contain results?')
for p in sorted(W.glob('ld_*.py')):
    t = p.read_text(encoding='utf-8')
    doc = t.split('"""')[1] if t.count('"""') >= 2 else ''
    flag = [w for w in ('RESULT', 'RUN 1', 'run 1 result', 'PASS', 'HOLDS:') if w in doc]
    print(f'  {p.name}: header {len(doc)} chars; result-like words: {flag}')

print('\n== 6. stderr files sizes')
for p in sorted(W.glob('*_stderr.txt')):
    print(f'  {p.name}: {p.stat().st_size} B')
