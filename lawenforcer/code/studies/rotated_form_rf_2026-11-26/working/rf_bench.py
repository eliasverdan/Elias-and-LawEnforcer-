"""RF stage 3 (cheap): the benchmark's stage-1 check (vacuum, scale, spectrum; no ORDER, no re-fit) at the value RF-a
fixes, pS = lambda_N = 1 (q = pS/pF = 1/0.3), everything else at K1 (bsx engine of Test BS, its stored fit m_x/,
imported read-only; nothing is written outside this folder). Lambda_b = 1.3750e15 GeV (benchmark H_b) and 1.5e15.
Usage: py -3.11 -u rf_bench.py"""
import sys, json, time, pathlib, copy
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
BSW = HERE.parents[1] / 'benchmark_sextet_bs_2026-11-25' / 'working'
sys.path.insert(0, str(BSW))
import numpy as np
import bs_eng as BE
C4 = BE.C4
t0 = time.time()
R = BE.make_R('bsx')
print(f'engine bsx loaded in {R.load_sec:.0f} s; K {R.S.K}, n {R.C.n}', flush=True)
fb0, f_in, dK1 = BE.k1_boundary()
print('K1 boundary p:', fb0['p'], 'a:', fb0.get('a'), flush=True)
out = dict(utc=C4.utc(), K1_p=fb0['p'], runs=[])
for Lb in (1.3750292929e15, 1.5e15):
    for tag, q in (('K1 (pS 0.9)', fb0['p']['q']), ('RF-a tie (pS 1.0)', 1.0 / fb0['p']['pF'])):
        fb = copy.deepcopy(fb0); fb['p'] = dict(fb0['p']); fb['p']['q'] = q
        sig = BE.setting(R, f_in, Lb)
        rec, r = BE.record_bs(R, fb, sig, f_in, Lb, log=lambda *a: None)
        line = BE.brief(rec)
        print(f'--- Lb {Lb:.4e}  {tag}  (pS = {q * fb["p"]["pF"]:.3f})\n{line}', flush=True)
        row = dict(Lb=Lb, tag=tag, pS=q * fb['p']['pF'], brief=line)
        if rec.get('adm') and rec.get('gw_ok'):
            sp = rec['spectrum_mu_e']
            row['MWR_over_mR'] = rec['MWR_over_mR']; row['n_neg'] = sp['n_neg']; row['iv'] = rec.get('iv_full')
            row['spectrum_min_per_block'] = {nm: sp[nm][0]['M_over_MWR'] for nm in ('R', 'L', 'P', 'S', 'X') if sp.get(nm)}
            row['hess'] = {k: rec['hess'].get(k) for k in ('nzero', 'n_neg', 'lowest_nonzero', 'ok')} if rec.get('hess') else None
            row['mirror_neg'] = rec['hess_mirror']['n_neg']
            print('   lowest mass per block (M/M_WR):', row['spectrum_min_per_block'], '| negative eigenvalues', sp['n_neg'],
                  '| mirror negative', row['mirror_neg'], flush=True)
        out['runs'].append(row)
out['sec'] = round(time.time() - t0, 1)
(HERE / 'rf_bench_results.json').write_text(json.dumps(C4.clean(out), indent=1, default=str), encoding='utf-8')
print(f'done in {out["sec"]} s', flush=True)
