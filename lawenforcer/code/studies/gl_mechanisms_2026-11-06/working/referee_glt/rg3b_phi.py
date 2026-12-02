"""Referee check 4b (GL-T): ORDER (b) at each window solution's own composition. GL-T ran its multistart once per
(case, Lambda_b), at the first self-consistent solution (composition-blind). rg3_order.py found the pure-Phi direction
(stabiliser 18, Phi proportional to a unitary matrix) 0.39 % above D5 at (1e-5, H) 5.744 m_R. Here, at every window
solution (38 records, 19 distinct), V_4(D5) and V_4 at the unit Phi = 1 direction (the stabiliser-18 orbit; PQ and
SU(2)_L x SU(2)_R make every Phi = unitary direction equivalent), and at Phi_up, Phi_dn (stabiliser 16), at the
solution's own c(m_R). (At the point of rg3_order.py the Phi-block restricted minimum is the Phi = 1 value.)
Usage: python rg3b_phi.py"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.optimize import minimize
import rg_lib as R

Mo = R.Model(); C = Mo.C; N = Mo.N; B = Mo.B
oP = C.off['P']; PB = np.arange(oP, oP + 8)
phi1 = C.assemble({'P': np.eye(2, dtype=complex)}); phi1 /= np.linalg.norm(phi1)
phiu = C.assemble({'P': np.array([[1, 0], [0, 0]], complex)}); phiu /= np.linalg.norm(phiu)
phid = C.assemble({'P': np.array([[0, 0], [0, 1]], complex)}); phid /= np.linalg.norm(phid)
recs = []
for f in ('SCAN_w0.jsonl', 'SCAN_w1.jsonl', 'REFINE_w1.jsonl'):
    recs += [json.loads(l) for l in open(R.GLMF / 'glt' / 'out' / f, encoding='utf-8') if l.strip()]
win = [r for r in recs if r.get('kind') == 'solution' and r.get('window')]
seen = set(); W = []
for r in win:
    k = (r['key'], round(r['Lb']), r['sig'], r['tb_grid'])
    if k not in seen:
        seen.add(k); W.append(r)
W.sort(key=lambda r: (r['key'], r['Lb']))
out = []
rng = np.random.default_rng(3)
for r in W:
    t0 = time.time()
    p = Mo.point(r['key'], r['Lb'], r['y'], r['s'])
    c = p['c']
    vD5 = float(c @ B.val(Mo.n)); vP1 = float(c @ B.val(phi1))
    # the other special Phi-block directions (Phi_up, Phi_dn: stabiliser 16); a full restricted minimisation with
    # B.val (0.2 s per call) was too slow; at (1e-5, H) 5.744 m_R the restricted minimum is the Phi = 1 value (rg3)
    best = min(float(c @ B.val(phiu)), float(c @ B.val(phid)))
    best = min(best, vP1)
    ok = vD5 < best
    print(f"{r['key']} {r['Lb'] / R.MR:.3f} m_R sig {r['sig']:+d} tb {r['tb_grid']} y {r['y']:.5f} s {r['s']:.5f}: V_4(D5) {vD5:.6f} "
          f"V_4(Phi=1) {vP1:.6f} Phi-special min {best:.6f} | Phi - D5 {min(vP1, best) - vD5:+.6f} ({(min(vP1, best) - vD5) / vD5 * 100:+.2f} %) "
          f"ORDER(b) {'holds' if ok else 'FAILS'} | Mh {r['match']['Mh']:.2f} ({time.time() - t0:.0f} s)", flush=True)
    out.append(dict(key=r['key'], Lb=r['Lb'], sig=r['sig'], tb=r['tb_grid'], y=r['y'], s=r['s'], vD5=vD5, vPhi1=vP1, phi_block_min=best,
                    order_b=bool(ok), Mh=r['match']['Mh']))
json.dump(out, open(HERE / 'rg3b_phi.json', 'w'), indent=1)
print(f"ORDER (b) fails at {sum(1 for o in out if not o['order_b'])} of {len(out)} distinct window solutions", flush=True)
print('done', flush=True)
