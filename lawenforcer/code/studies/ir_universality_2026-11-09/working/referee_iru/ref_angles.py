"""Referee: how far does the direction move before the exit? For the 48 verdict-set starts at R = 1 (full flow) and
with the scalar flow alone: the angle (Euclidean in the scaled coordinates y) between c(0) and c(x_exit), ln(|c_exit|/|c0|),
and the exit point of the scalar-only flow rescaled (homogeneity check: x_exit(R) R is R-independent for the scalar flow).
Also the linearised picture at cN: the split of each start's deviation from cN into the three eigenspaces of Gm(cN,.)."""
import sys, json, math
sys.dont_write_bytecode = True
import numpy as np
from ref_common import Ref, verdict_starts, partC_rows, A0
sys.stdout.reconfigure(encoding='utf-8')
u = Ref(); Lc = 1e16; su = u.gauge_yukawa(Lc)
def ang(c1, c2):
    y1 = u.s * c1; y2 = u.s * c2
    return math.acos(max(-1, min(1, (y1 @ y2) / np.linalg.norm(y1) / np.linalg.norm(y2))))
G = np.einsum('mkl,k->ml', u.Gm, u.cN) / A0
ev, V = np.linalg.eig(G); ev = ev.real; V = V.real
Vinv = np.linalg.inv(V)
rows = partC_rows(); res = []
for isig in (1, 2):
    starts, _ = verdict_starts('E0', isig)
    rec = {r['i']: r for r in rows if r['isig'] == isig and r['R'] == 1.0}
    for i, c0 in enumerate(starts):
        xe = rec[i]['x_exit']
        sol = u.flow_full(c0, Lc, su, xmax=1.01 * xe); ce = sol.sol(xe)
        sol2 = u.flow_full(c0, Lc, su, xmax=1.01 * xe, scalar_only=True); ce2 = sol2.sol(xe)
        # decomposition of c0 in the eigenbasis of G at cN (c0 = a cN + harmonic part + trace part)
        co = Vinv @ c0
        harm = V[:, np.abs(ev - 24 / 272) < 1e-6] @ co[np.abs(ev - 24 / 272) < 1e-6]
        tr = V[:, np.abs(ev - 288 / 272) < 1e-6] @ co[np.abs(ev - 288 / 272) < 1e-6]
        ray = V[:, np.abs(ev - 2) < 1e-6] @ co[np.abs(ev - 2) < 1e-6]
        a = (ray @ u.cN) / (u.cN @ u.cN)
        res.append(dict(isig=isig, i=i, label=rec[i]['label'], ang_start_exit=ang(c0, ce), ang_start_cN=ang(c0, u.cN), lnc=math.log(np.linalg.norm(ce) / np.linalg.norm(c0)),
                        gauge_effect=float(np.linalg.norm(ce - ce2) / np.linalg.norm(ce)), a=a,
                        harm_over_ray_lib=float(np.abs(u.LibI @ harm).max() / np.abs(u.LibI @ ray).mean()),
                        harm_min_dir_lib=float((u.LibI @ harm).min() / np.abs(u.LibI @ ray).mean())))
for isig in (1, 2):
    g = [r for r in res if r['isig'] == isig]
    f = lambda k: (min(r[k] for r in g), float(np.median([r[k] for r in g])), max(r[k] for r in g))
    print(f'(E0, isig {isig}) n {len(g)}: angle start-exit (rad, in y) min/median/max %.3f / %.3f / %.3f; angle start-cN %.3f / %.3f / %.3f; ln(|c_exit|/|c0|) %.3f / %.3f / %.3f' % (
        *f('ang_start_exit'), *f('ang_start_cN'), *f('lnc')))
    print('    relative effect of the gauge and Yukawa terms on c(x_exit) at R = 1: %.2e / %.2e / %.2e' % f('gauge_effect'))
    print('    coefficient a of cN in the start (c0 = a cN + ...): %.2f / %.2f / %.2f ; library max of |harmonic part| over the mean of the cN part: %.2f / %.2f / %.2f' % (*f('a'), *f('harm_over_ray_lib')))
json.dump(res, open('ref_angles.json', 'w'))
