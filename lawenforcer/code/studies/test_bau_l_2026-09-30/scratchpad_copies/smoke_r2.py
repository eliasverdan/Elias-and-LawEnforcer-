"""Development smoke test after the round-2 fixes (synthetic or unit-free only): C0's constants and seeds, C1 (d), C5 (b),
and the new label assembly and verdict line on the SYNTHETIC dry-run-4 job records (checkpoint of run 4; no T0 input)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import os
import sys
import json
import time
os.environ['BAUL_DRY'] = '1'
sys.path.insert(0, str(_REPO / "code/scripts"))
import baul_controls as C
L = C.L
t = time.time()
pc = L.pins_check(lambda *a: None)
print('C0 pins_check:', pc['pass_'], 'constants_ok', pc['constants_ok'], 'seeds_ok', pc['seeds_ok'], flush=True)
r = C.c1d()
print('C1 (d):', r['pass_'], {k: v['pass_'] for k, v in r['parts'].items()}, flush=True)
b = C.c5b()
print('C5 (b):', b['pass_'], b['n'], b['failures'], flush=True)
ck = str(_REPO / "code/studies/test_bau_l_2026-09-30/dry/baul_run_run4_checkpoint.jsonl")
recs = [json.loads(x) for x in open(ck, encoding='utf-8')]
specs = {s[0]: s for s in L.job_specs()}
tasks, results = [], {}
for x in sorted(recs, key=lambda x: x['idx']):
    name, hist = x['name'], x['history']
    sp = specs[name]
    tasks.append((x['idx'], name, sp[1], sp[2], sp[3], L.SIZES_TINY, sp[5], sp[6], sp[7], hist))
    results[x['idx']] = dict(res=x['res'], summary=x['summary'], extra=x['extra'])
V = L.assemble(tasks, results)
print('synthetic run-4 records (NOT T0):')
for k in ('L-II union', 'L-II+', 'V3-L pooled', 'V4-L', 'V-capG pooled', 'V6-L pooled', 'L-II', 'L-II-U', 'L-II-Y'):
    v = V[k]
    print('  %-14s %s%s components %s' % (k, v['label'], L._flags(v), v.get('components')))
print('  doublet content', V['doublet content'])
print('  bests', V['bests'])
print(L.verdict_line(V, {'counts': {'n': 7, 'synthetic': True}}))
print('restored', L.is_restored(), '%.0f s' % (time.time() - t))
