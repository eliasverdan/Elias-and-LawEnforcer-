"""GL-SQ controls and theory check (pre-freeze; no decisive quantity).
K1 GL-HE idx 134 A point (b from out/A.json, exact): full record, nrand 16 seed 2027 -> M_h vs 126.2122 GeV (1e-6).
K2 the same point through glsq_lib.solve_point (b84 scan + root): b84 and M_h vs A.
K3 GL-HR idx 134 L1 y-line record (B, M_WR at 8 y) on the 191 model.
K4 exact algebra: c0_L1(s = 1) equals the perfect-square expansion.
T1 RG check: project the running c(mu) (idx 134 square boundary, A's (y, s), charged b = 0 and b = A) onto the six
   norm invariants; report the 3x3 norm matrix's square defects and the direction-dependent remainder at several mu.
Usage: python glsq_controls.py  -> glsq_controls_output.json"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glsq_lib as Q
E = Q.E; RL = Q.RL; gr = Q.gr
log = lambda *a: print(time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), *a, flush=True)
t00 = time.time()
R = E.make_HR('191')
log('model built', round(time.time() - t00, 1), 's')
out = {}
P = dict(LN=1.0, pF=0.3, q=3.0, sAF=1.0, sAS=1.0, sFS=1.0, fm=0.4, pat='D', sig=1, t86=1.0)
Q.set_setting(0.4, 'D')
# K4
out['K4'] = dict(square_res=Q.square_residual(R, P), sq_res_other=Q.square_residual(R, dict(P, pF=0.1, q=9.0, LN=3.0)))
log('K4', out['K4'])
# K1
ta = time.time()
b = Q.bvec(Q.BA[84], 1.0)
cc = Q.c0(R, P, b)
lf, r = E.fixed_point(R, cc, 1, *Q.YS_A, tol=1e-11)
rec = E.full_record(R, cc, 1, lf['y'], lf['s'], 'K1', nrand=16, seed=2027)
Mh = rec['match']['Mh']
out['K1'] = dict(Mh=Mh, dev=Mh - 126.21201470321556, ORDER=rec['ORDER'], band=rec['band'], C4=rec['C4'], all=rec['all'],
                 sec=time.time() - ta)
log('K1', out['K1'])
# K2
ta = time.time()
s2 = Q.solve_point(R, P)
out['K2'] = dict(b84=s2.get('b84'), b84_A=Q.BA[84], Mh=s2.get('Mh'), all=s2.get('all'), C123=s2.get('C123'),
                 scan=s2['scan'], sec=time.time() - ta)
log('K2', out['K2'])
# K3
rec3 = None
for f in ('run_w0.jsonl', 'run_w1.jsonl'):
    for l in open(E.GLMF / 'glhr' / 'out' / f):
        dd = json.loads(l)
        if dd.get('idx') == 134:
            rec3 = dd
line = RL.yline(R, E.ST, E.LB, E.c0_L1(R, E.P134))
dev = 0.0
for a_, b_ in zip(line['rows'], rec3['line']):
    dev = max(dev, abs(a_['B'] - b_['B']) / b_['B'], abs(a_['MWR'] - b_['MWR']) / b_['MWR'])
out['K3'] = dict(line_maxreldev=dev)
log('K3', out['K3'])
# T1
cols = np.array([R.A2, R.F2, R.S2, R.AF, R.AS, R.FS]).T


def defects(c):
    x, *_ = np.linalg.lstsq(cols, c[:Q.NN], rcond=None)
    rem = float(np.linalg.norm(cols @ x - c[:Q.NN]) / np.linalg.norm(c[:Q.NN]))
    lA, lF, lS, kAF, kAS, kFS = x
    M = np.array([[lA, kAF, kAS], [kAF, lF, kFS], [kAS, kFS, lS]])
    w = np.linalg.eigvalsh(M)
    sAF = kAF / math.sqrt(abs(lA * lF)) if lA * lF > 0 else None
    sAS = kAS / math.sqrt(abs(lA * lS)) if lA * lS > 0 else None
    sFS = kFS / math.sqrt(abs(lF * lS)) if lF * lS > 0 else None
    return dict(lA=lA, lF=lF, lS=lS, sAF=sAF, sAS=sAS, sFS=sFS, eig=w.tolist(),
                rank1=float(np.sort(np.abs(w))[1] / np.abs(w).max()), dir_dep_remainder=rem)


t1 = {}
for nm, bb in (('b0', np.zeros(Q.KTOT - Q.NN)), ('bA', b)):
    rr = R.at(E.ST, E.LB, Q.c0(R, P, bb), *Q.YS_A, want_gw=False)
    rows = []
    for mu in (E.LB, 1e15, 5e14, 1e14, E.MR):
        c = np.asarray(rr['sd'].sol(math.log(mu)))
        rows.append(dict(mu=mu, **defects(c)))
    t1[nm] = rows
    for x in rows:
        log('T1', nm, f"mu {x['mu']:.3e} sAF {x['sAF']} sAS {x['sAS']} sFS {x['sFS']} rank1 {x['rank1']:.3e} rem {x['dir_dep_remainder']:.3e}")
out['T1'] = t1
out['sec_total'] = time.time() - t00
json.dump(Q.clean(out), open(HERE / 'glsq_controls_output.json', 'w'), indent=1)
log('done', round(out['sec_total'], 1))
