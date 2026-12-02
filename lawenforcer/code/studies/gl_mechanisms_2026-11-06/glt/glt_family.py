"""GL-T EXPLORATORY reading (deviation D2; written after the freeze; cannot change a frozen verdict): the model-G family
between the frozen tan b values. For every case and grid Lambda_b at which the frozen pass has a self-consistent solution
passing ORDER (a)-(c) with a P1 vacuum, the family reading's S1-and-S2 tan b points (branch +1; out/SCAN_w*.jsonl
'family' records, from GL-HS's contour_G on the interpolant) are split into intervals (gaps > 0.03); in each interval of
width > 0.01, model G is solved exactly at three tan b values (10 %, 50 % and 90 % of the interval; one value, the
midpoint, if narrower) with GL-HS's roots_G / refine_G on the saved map's interpolant, and every root goes through the
P1 chain. The frozen pass's ORDER multistarts (composition-blind, per (case, Lambda_b)) are reused.
Usage: python glt_family.py <worker> <nworkers>  (cases split as in glt_run.py's ASSIGN).
Output: out/FAMILY_w<k>.jsonl and stdout (glt_family_w<k>_run<N>_output.txt)."""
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
FROZEN = T.assert_frozen()
G = T.G
B1 = (1.0, 1.0); LN = 1e4
K_, M_ = int(sys.argv[1]), int(sys.argv[2])
CASES = [(1e-05, 'H'), (0.4, 'D'), (0.5681, 'D'), (0.5681, 'S')]
ASSIGN = {0: [0, 2], 1: [1, 3]}
mine = ASSIGN[K_] if M_ == 2 else list(range(len(CASES)))
recs = T.load_records(sorted((HERE / 'out').glob('SCAN_w*.jsonl')))
fout = open(HERE / 'out' / f'FAMILY_w{K_}.jsonl', 'a', encoding='utf-8')


def emit(rec):
    fout.write(json.dumps(G.clean(rec)) + '\n'); fout.flush()


hs = G.HS(); ev = G.Evaluator(hs)
CH = T.P1Chain(hs, ev, lN=LN, cfg=B1)
for x in recs:                                         # reuse the frozen pass's composition-blind multistarts
    if x.get('kind') == 'search':
        okey = (x['key'], round(math.log(x['Lb']), 9))
        if x.get('ORDER'):
            CH.ORDER[okey] = x['ORDER']
        if x.get('HIGH'):
            CH.HIGH[okey] = x['HIGH']
print(f'GL-T family reading worker {K_}; frozen {FROZEN[:16]}; cases {[CASES[i] for i in mine]}', flush=True)
T0 = time.time()
for ic in mine:
    case = CASES[ic]; key = f'{case[0]}{case[1]}_mR'
    st = G.Setting(case[0], case[1], label='m_R')
    mpz = np.load(HERE / 'maps' / f'{key}.npz', allow_pickle=True)
    mp = {k: mpz[k] for k in mpz.files}
    Lbs = list(mp['Lbs'])
    for k, Lb in enumerate(Lbs):
        here = [r for r in recs if r.get('key') == key and r.get('kind') == 'solution' and abs(r['Lb'] / Lb - 1) < 1e-9]
        if not any(T.sc_order(r) for r in here):
            continue
        fam = [r for r in recs if r.get('kind') == 'family' and r.get('key') == key and abs(r['Lb'] / Lb - 1) < 1e-9
               and r['sig'] == 1]
        if not fam or not fam[0]['tanb_pass']:
            continue
        tp = sorted(fam[0]['tanb_pass'])
        ints = []; a = tp[0]; b = tp[0]
        for t in tp[1:]:
            if t - b > 0.03:
                ints.append((a, b)); a = t
            b = t
        ints.append((a, b))
        tbs = []
        for a, b in ints:
            if b - a > 0.01:
                tbs += [a + 0.1 * (b - a), 0.5 * (a + b), a + 0.9 * (b - a)]
            else:
                tbs.append(0.5 * (a + b))
        ip = G.InterpLocal(mp, k)
        emit(dict(kind='family_plan', key=key, Lb=Lb, intervals=ints, tanb=tbs))
        print(f'{key} Lb {Lb:.4e} ({Lb / T.MR:.2f} m_R): family S1&S2 intervals {[(round(a, 4), round(b, 4)) for a, b in ints]}; '
              f'tan b {[round(t, 4) for t in tbs]}', flush=True)
        for tb in tbs:
            brs = G.roots_G(ip, 1, tb, Lb, st.yt, st.yb, st.ytau, near=2e-3)
            for ua, ub, flag in brs:
                um = math.sqrt(ua * ub)
                yv, sv = G.yt_s_of_u(1, tb, um, st.yb, st.ytau)
                Mu_, Md_ = ip.blocks(np.array([float(yv)]), np.array([float(sv)]))
                ci = G.conditions(Mu_, Md_, np.array([float(yv)]), np.array([float(sv)]), 1, st.yt, st.yb, st.ytau)
                if not (float(ci['S1_margin'][0]) > -1e-4 and float(ci['Enorm'][0]) < 0.0105):
                    continue
                yy = G.refine_G(ev, st, Lb, B1, 1, tb, ua, ub, LN, flag=flag)
                if yy is None:
                    emit(dict(kind='refine_fail', key=key, Lb=Lb, tb=tb)); continue
                rec = CH.run(st, key, Lb, 1, yy[0], yy[1], 'G', tb)
                rec['exploratory'] = 'D2'
                emit(rec)
                m = rec.get('match', {})
                print(f"   tan b {tb:.4f}: y {yy[0]:.5f} s {yy[1]:.5f} SC {rec.get('self_consistent')} |E| {rec.get('Enorm', float('nan')):.4f} "
                      f"adm {rec.get('admissible')} lam {m.get('lam')} Mh {m.get('Mh')} a0 {rec.get('a0', float('nan')):.3f} "
                      f"fail {rec.get('fail')} ({rec.get('sec')} s)", flush=True)
print(f'done {time.time() - T0:.0f} s', flush=True)
