"""GL-T T-4 (protocol s.2.11; reported, not decisive): convergence in lambda_N, 1e3 against 1e4, at one point chosen by the
frozen rule: the admissible window solution nearest 125.2 GeV inside the control region; else outside it; else the
self-consistent solution passing ORDER (a)-(c) with a P1 vacuum and the largest lambda(mu_m). The same root is re-solved
at lambda_N = 1e3 (same Lambda_b, model, branch, tan b) and put through the same chain. Written after the freeze.
Output: out/CONV.jsonl and stdout (glt_conv_run<N>_output.txt)."""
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
B1 = (1.0, 1.0)
recs = T.load_records(sorted((HERE / 'out').glob('SCAN_w*.jsonl')) + sorted((HERE / 'out').glob('REFINE_w*.jsonl')))
sols = [r for r in recs if r.get('kind') == 'solution']
win = [r for r in sols if r.get('window')]
ctl = [r for r in win if abs(r['a0']) <= T.A0_MAX]
if ctl:
    tgt = min(ctl, key=lambda r: abs(r['match']['Mh'] - 125.2)); why = 'controlled window solution nearest 125.2 GeV'
elif win:
    tgt = min(win, key=lambda r: abs(r['match']['Mh'] - 125.2)); why = 'window solution nearest 125.2 GeV (outside the control region)'
else:
    so = [r for r in sols if T.sc_order(r)]
    tgt = max(so, key=lambda r: r['match']['lam']); why = 'self-consistent ORDER solution with the largest lambda(mu_m)'
fout = open(HERE / 'out' / 'CONV.jsonl', 'a', encoding='utf-8')


def emit(rec):
    fout.write(json.dumps(G.clean(rec)) + '\n'); fout.flush()


case = {'1e-05H_mR': (1e-05, 'H'), '0.4D_mR': (0.4, 'D'), '0.5681D_mR': (0.5681, 'D'), '0.5681S_mR': (0.5681, 'S')}[tgt['key']]
st = G.Setting(case[0], case[1], label='m_R')
hs = G.HS(); ev = G.Evaluator(hs)
print(f"T-4 target ({why}): {tgt['key']} Lb {tgt['Lb']:.6e} sig {tgt['sig']} {tgt['model']} tb {tgt.get('tb_grid')} y {tgt['y']:.8f} "
      f"s {tgt['s']:.8f} Mh {tgt['match'].get('Mh')} lam {tgt['match']['lam']:.6f} a0 {tgt['a0']:.4f}", flush=True)
out = dict(kind='conv', why=why, target={k: tgt[k] for k in ('key', 'Lb', 'sig', 'model', 'tb_grid', 'y', 's')},
           at_1e4=dict(lam=tgt['match']['lam'], Mh=tgt['match'].get('Mh'), a0=tgt['a0'], B_rad=tgt['match']['B_rad'],
                       Lam_h=tgt['match']['Lam_h'], K=tgt['match']['K']))
# blocks at the same (y, s), lambda_N = 1e3 against 1e4
r4 = ev.at(st, tgt['Lb'], B1, tgt['y'], tgt['s'], want_gw=False, lN=1e4)
r3 = ev.at(st, tgt['Lb'], B1, tgt['y'], tgt['s'], want_gw=False, lN=1e3)
b4 = np.array(list(r4['Mu']) + list(r4['Md'])); b3 = np.array(list(r3['Mu']) + list(r3['Md']))
out['blocks_rel_change'] = float(np.abs(b3 - b4).max() / np.abs(b4).max())
out['c_rel_change'] = float(np.abs(r3['c_m'] - r4['c_m']).max() / np.abs(r4['c_m']).max())
# re-solve the root at lambda_N = 1e3
if tgt['model'] == 'G':
    XD, YD = G.branch_data(tgt['sig'], st.yb, st.ytau)
    u = (tgt['y'] / tgt['s']) * abs(XD) / YD
    yy = G.refine_G(ev, st, tgt['Lb'], B1, tgt['sig'], tgt['tb_grid'], 0.97 * u, 1.03 * u, 1e3)
else:
    yy = G.refine_P(ev, st, tgt['Lb'], B1, tgt['sig'], tgt['y'], tgt['s'], 1e3)
if yy is None:
    out['resolved'] = False
    print('no root at lambda_N = 1e3 in the bracket', flush=True)
else:
    CH3 = T.P1Chain(hs, ev, lN=1e3, cfg=B1)
    rec = CH3.run(st, tgt['key'] + '_lN1e3', tgt['Lb'], tgt['sig'], yy[0], yy[1], tgt['model'], tgt.get('tb_grid'))
    emit(rec)
    m = rec.get('match', {})
    out.update(resolved=True, y=yy[0], s=yy[1], self_consistent=rec.get('self_consistent'), admissible=rec.get('admissible'),
               at_1e3=dict(lam=m.get('lam'), Mh=m.get('Mh'), a0=rec.get('a0'), B_rad=m.get('B_rad'), Lam_h=m.get('Lam_h'),
                           K=m.get('K')))
    if m.get('lam') is not None:
        out['d_lam'] = m['lam'] - tgt['match']['lam']
        out['d_Mh'] = (m['Mh'] - tgt['match']['Mh']) if (m.get('Mh') is not None and tgt['match'].get('Mh') is not None) else None
    out['d_a0'] = rec.get('a0', float('nan')) - tgt['a0']
emit(out)
print(json.dumps(G.clean({k: v for k, v in out.items() if k != 'kind'}), indent=1), flush=True)
