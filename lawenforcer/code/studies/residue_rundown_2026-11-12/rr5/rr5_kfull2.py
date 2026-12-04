"""RR5 K-full, second direction (deviation D2, written before it was run): the main job's K-full fell on up:D5, whose
failure is NO-EXIT, so it did not test a face where another direction comes first. Here the same check on the
tightest such direction at C1 (argument: direction name, default dn:Phi_diag): GL-W's multistart (36 starts,
gtol 1e-10) at the D5 zero of the start at eps*/1.5 (expected: flat first, D5 the minimum on the sphere, which also
looks at the saddle blind spot there) and at 1.5 eps* (expected: not flat first).
Usage: python rr5_kfull2.py [direction] > rr5_kfull2_run1_output.txt"""
import sys, json, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import brentq
import rr5_lib as L
GL = L.GL
print('protocol sha256', L.assert_frozen(), flush=True)
dn = sys.argv[1] if len(sys.argv) > 1 else 'dn:Phi_diag'
b = L.RR5(); d = np.load(L.HERE / 'rr5_setup.npz', allow_pickle=True); b.M = d['M']; b.nNM = float(np.sqrt(b.cN @ b.M @ b.cN))
e = d['named'][[str(x) for x in d['named_names']].index(dn)]
P = json.load(open(L.HERE / 'rr5_setup.json'))['points']['C1']
r = [json.loads(l) for l in open(L.HERE / 'tol_C1.jsonl', encoding='utf-8') if l.strip()]; r = [x for x in r if x['dir'] == dn][0]
out = []
for fac, expect in ((1 / 1.5, True), (1.5, False)):
    eps = r['eps_star'] * fac; c0 = b.start(P['lamN'], e, eps); sol, Lx = b.flow(c0, P['Lb']); xend = float(sol.t[-1])
    grid = np.unique(np.concatenate([[0.0], np.geomspace(1e-9, xend, 400)])); vD = lambda x: float((b.ID5 @ sol.sol(x)).min())
    vals = np.array([vD(x) for x in grid]); k = np.nonzero(vals <= 0)[0]; t0 = time.time()
    if not len(k):
        lab = dict(flat_first=None, note='no D5 zero above m_R')
    else:
        xD = brentq(vD, grid[k[0] - 1], grid[k[0]], xtol=1e-14, rtol=1e-12)
        ff = GL.flat_first(b.glw, sol.sol(xD)); cs = sol.sol(xD); sc = float(np.abs(b.LibI @ cs).mean())
        lab = dict(flat_first=ff['flat_first'], minV=ff['minV'], minV_rel=ff['minV'] / sc, second=ff['second'], info=ff['info'],
                   D5_up_to_doublets=ff['D5_up_to_doublets'], xD5=float(xD))
    agree = (lab['flat_first'] is True) == expect
    out.append(dict(dir=dn, eps=eps, expect_D5=expect, agree=bool(agree), **lab))
    print(f"K-full {dn} eps {eps:.3e} (eps* x {fac:.3f}): GL-W multistart at the D5 zero: {lab}; expected {'flat first' if expect else 'not'}: "
          f"{'agree' if agree else 'DISAGREE'}; sec {time.time() - t0:.0f}", flush=True)
json.dump(out, open(L.HERE / 'kfull2.json', 'w'), indent=1, default=float)
