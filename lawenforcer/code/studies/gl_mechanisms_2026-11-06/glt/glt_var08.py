"""GL-T T-5 (protocol s.2.11; a variant, reported, cannot change a verdict): the Majorana case (0.8, D) with F(0.8).
L_cross by root-finding V_4(D5; m_R) = 0 at F(0.8)'s composition (exact evaluations, brentq in ln Lambda_b); the grid
Lambda_top = 1.02 L_cross, spacing 0.4 e-fold, six points; GL-HS's map, search and the P1 chain as in the scan.
Written after the freeze. Output: maps/0.8D_mR.npz, out/VAR08_w0.jsonl and stdout (glt_var08_run<N>_output.txt)."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.optimize import brentq
import glt_lib as T
FROZEN = T.assert_frozen()
G, W = T.G, T.W
B1 = (1.0, 1.0); LN = 1e4
fout = open(HERE / 'out' / 'VAR08_w0.jsonl', 'a', encoding='utf-8')


def emit(rec):
    fout.write(json.dumps(G.clean(rec)) + '\n'); fout.flush()


def log(m):
    print(m, flush=True)


hs = G.HS(); S = hs.S; ev = G.Evaluator(hs)
CH = T.P1Chain(hs, ev, lN=LN, cfg=B1)
st = G.Setting(0.8, 'D', label='m_R'); key = '0.8D_mR'
F = W.fit_by_label('F:0.8')


def lamD5(lnL):
    r = ev.at(st, math.exp(lnL), B1, F['y'], abs(F['s']), want_gw=False, lN=LN)
    if not r['adm']:
        raise ValueError('inadmissible')
    return float(r['c_m'] @ S.vD5)


T0 = time.time()
lo = math.log(1.2e15); flo = lamD5(lo)
Lc = None
for hv in (8e15, 5e15, 4e15, 3e15, 2.5e15, 2e15):
    try:
        hi = math.log(hv); fhi = lamD5(hi)
    except ValueError:
        log(f'{key}: F(0.8) inadmissible at {hv:.2e}'); continue
    log(f'{key}: V_4(D5; m_R) at F(0.8): {flo:+.5f} at {math.exp(lo):.3e}, {fhi:+.5f} at {hv:.3e}')
    if flo * fhi < 0:
        Lc = math.exp(brentq(lamD5, lo, hi, xtol=1e-6))
    break
emit(dict(kind='grid_var', key=key, L_cross_F08=Lc))
if Lc is None:
    log('no L_cross in [1.2e15, 8e15]'); raise SystemExit(0)
Lbs = [1.02 * Lc * math.exp(-0.4 * k) for k in range(6)]
emit(dict(kind='grid', key=key, case=[0.8, 'D'], Lbs=Lbs, Lb_over_mR=[x / T.MR for x in Lbs], L_cross_max=Lc))
log(f'{key}: L_cross(F(0.8)) {Lc:.4e}; grid {Lbs[0]:.4e} .. {Lbs[-1]:.4e}')
mp = T.build_map_P1(hs, st, Lbs, cfg=B1, lN=LN, log=lambda m: log(f'{key} {m}'))
np.savez(HERE / 'maps' / f'{key}.npz', **{k: v for k, v in mp.items() if k != 'info'})
for k, Lb in enumerate(Lbs):
    t2 = time.time()
    sols = T.search_P1(CH, st, key, Lb, mp, k, emit, log=log, cfg=B1)
    nsc = sum(1 for r in sols if r.get('self_consistent')); nad = sum(1 for r in sols if r.get('admissible'))
    nw = sum(1 for r in sols if r.get('window'))
    log(f'{key} Lb {Lb:.4e} ({Lb / T.MR:.2f} m_R): {len(sols)} refined, {nsc} self-consistent, {nad} admissible, {nw} window '
        f'({time.time() - t2:.0f} s)')
log(f'done {time.time() - T0:.0f} s')
