"""GL-T pre-freeze smoke test (machinery only). Exercises every stage of the decisive code path (build_map_P1,
search_P1 with the P1 chain: refinement, ORDER multistart, P1 vacuum, matching, variants, (iv), SM side, the higher-scale
multistart) at a non-evaluation point SM = (case (0.2, H), lambda_N = 30, Lambda_b = 3e14 GeV), with force = True (every
stage runs whatever S1-S3 give) on a 6 x 7 map and at most 3 chains. Prints stage completion and timings only; the
records go to prefreeze_diag/SMOKE.jsonl and are not read before the freeze."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import glt_lib as T
G = T.G
(HERE / 'prefreeze_diag').mkdir(exist_ok=True)
fout = open(HERE / 'prefreeze_diag' / 'SMOKE.jsonl', 'w', encoding='utf-8')


def emit(rec):
    fout.write(json.dumps(G.clean(rec)) + '\n'); fout.flush()


hs = G.HS(); ev = G.Evaluator(hs)
CH = T.P1Chain(hs, ev, lN=30.0, cfg=(1.0, 1.0))
st = G.Setting(0.2, 'H', label='m_R'); Lb = 3e14
t0 = time.time()
mp = T.build_map_P1(hs, st, [Lb], lN=30.0, yg=(0.2, 0.5, 0.8, 1.1, 1.4, 1.7), sg=(0.003, 0.012, 0.05, 0.2, 0.5, 0.9, 1.35))
print(f'map stage done ({time.time() - t0:.0f} s); admissible nodes {int(mp["adm"].sum())} of 42', flush=True)
t0 = time.time()
sols = T.search_P1(CH, st, 'SMOKE', Lb, mp, 0, emit, force=True, max_chain=3)
print(f'search stage done ({time.time() - t0:.0f} s); chains run {len(sols)}', flush=True)
stages = []
for r in sols:
    stages.append(dict(S4=r.get('S4'), has_ORDER=('ORDER' in r), has_vac=('vac' in r), has_match=('match' in r),
                       has_variants=bool(r.get('match', {}).get('variants')), has_iv=('iv' in r),
                       has_higher=bool((r.get('ORDER') or {}).get('higher_scales')), sec=r.get('sec')))
print('stages reached per chain:', stages, flush=True)
print('ORDER multistarts run:', len(CH.ORDER), '; higher-scale multistarts run:', len(CH.HIGH), flush=True)
