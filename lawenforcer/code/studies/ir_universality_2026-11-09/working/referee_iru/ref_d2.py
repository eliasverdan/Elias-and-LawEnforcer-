"""Referee check of deviation D2 ("sinks UNIDENTIFIED"). For Part B's recorded starts: the angular flow integrated
(a) in the full 37 coordinates without projection, as iru_partB.py does, to tau = 20000; (b) projected on the start's
own subspace. Reports alpha at the end point, the distance of the end point from E0 / E, and for (b) the Part A ray
reached (by |c*|/|cN|)."""
import sys, json
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from ref_common import Ref, A0, IRU
sys.stdout.reconfigure(encoding='utf-8')
u = Ref(); nN = np.linalg.norm(u.cN)
def rhsF(tau, x):
    b = u.beta_s(x); return -(b - (x @ b) * x) / A0
for W, isig, idx in (('E0', 0, (0, 1, 5)), ('E0', 1, (0, 1)), ('E0', 2, (3,)), ('E', 0, (0, 3))):
    L = [json.loads(l) for l in open(IRU / f'partB_{W}_{isig}.jsonl', encoding='utf-8') if '"c0"' in l]
    Q = u.Q[W]
    def rhsW(tau, x):
        b = u.beta_s(x); b = Q @ (Q.T @ b); return -(b - (x @ b) * x) / A0
    for i in idx:
        c0 = np.array(L[i]['c0']); x0 = c0 / np.linalg.norm(c0)
        row = [f'{W}/{isig} #{i} recorded sink alpha {L[i]["sink"]["alpha"]:.3f} angle {L[i]["sink"]["angle"]:.2e}']
        for name, rhs in (('unprojected', rhsF), ('projected', rhsW)):
            x = x0
            for seg in ((0, 400.0), (400.0, 20000.0)):
                s = solve_ivp(rhs, seg, x, method='LSODA', rtol=1e-10, atol=1e-13); x = s.y[:, -1]; x /= np.linalg.norm(x)
                if name == 'projected':
                    x = Q @ (Q.T @ x); x /= np.linalg.norm(x)
            b = u.beta_s(x); al = x @ b
            dE0 = np.linalg.norm(x - u.QE0 @ (u.QE0.T @ x)); dE = np.linalg.norm(x - u.QE @ (u.QE.T @ x))
            row.append(f'{name}: alpha {al:.3f}, |c*|/|cN| {A0 / abs(al) / nN:.4f}, distance from E0 {dE0:.2e}, from E {dE:.2e}, rate {np.linalg.norm(rhs(0, x)):.1e}')
        print(' | '.join(row), flush=True)
