"""Test GL-HS pre-freeze smoke test (machinery only). Runs glhs_run.py's code paths (map, search, refinement, the full
chain with FORCE_SC, GL-H's iteration) on GL-H's X1 record configuration ((1.5e15, (0.4, D), B1) at lambda_N = 1, not
lambda_N = 1e4) with a reduced 6 x 7 grid, and prints only which stages ran, the record kinds and the timings - no
number of the chain is printed. Records go to out/SMOKE_w0.jsonl (moved to prefreeze_diag/ afterwards, unread).
Usage: python glhs_smoke.py -> glhs_smoke_run<N>_output.txt"""
import sys, time, json, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glhs_lib as G
G.assert_frozen = lambda: 'SMOKE-NOT-FROZEN'
src = (HERE / 'glhs_run.py').read_text(encoding='utf-8').split('\nT0 = time.time()\nF8 = ')[0]
sys.argv = ['glhs_run.py', '0', '1', 'SMOKE']
ns = {'__file__': str(HERE / 'glhs_run.py'), '__name__': 'glhs_run_smoke'}
exec(compile(src, 'glhs_run.py', 'exec'), ns)
ns['LN'] = 1.0; ns['FORCE_SC'] = True
st = G.Setting(0.4, 'D'); Lb = 1.5e15; cfg = (1.0, 1.0)
t0 = time.time()
mp = G.build_map(ns['ev'], st, [(Lb, cfg)], yg=(0.3, 0.6, 0.9, 1.2, 1.5, 1.8), sg=(0.003, 0.01, 0.05, 0.2, 0.5, 1.0, 1.5),
                 lN=1.0)
print(f'map (6 x 7, lambda_N 1): ran, {time.time() - t0:.0f} s, admissible fraction {mp["adm"].mean():.2f}', flush=True)
# exercise the search on the reduced grid (module-level grids are only used by the mesh functions' domain)
t0 = time.time()
try:
    sols = ns['search'](st, 'SMOKE', 'X1', Lb, cfg, mp, 0)
    print(f'search + refinement + chain: ran, {time.time() - t0:.0f} s, {len(sols)} refined records', flush=True)
except Exception as ex:
    import traceback; traceback.print_exc(); print('search FAILED', repr(ex), flush=True); sols = []
stages = set()
for r in sols:
    stages |= {k for k in ('ORDER', 'match', 'iv', 'twofield_mu_e') if r.get(k) is not None}
    if r.get('match', {}).get('dl_1loop') is not None:
        stages.add('dl_1loop')
print('chain stages reached:', sorted(stages), flush=True)
t0 = time.time()
for model in (('P', None), ('G', 1.5)):
    rec = ns['iterate_GLH'](st, 'SMOKE', 'X1', Lb, cfg, model)
    print(f'iterate_GLH {model}: ran ({time.time() - t0:.0f} s), record keys {sorted(rec.keys())}', flush=True)
ns['fout'].close()
kinds = {}
for line in open(HERE / 'out' / 'SMOKE_w0.jsonl', encoding='utf-8'):
    k = json.loads(line).get('kind'); kinds[k] = kinds.get(k, 0) + 1
print('record kinds written:', kinds, flush=True)
