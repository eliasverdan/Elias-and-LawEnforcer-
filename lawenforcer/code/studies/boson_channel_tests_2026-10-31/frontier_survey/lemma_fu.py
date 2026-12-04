"""Lemma FU check (31 Oct 2026). Exploratory, unrefereed. [C]

Class: flavour-universal exchange split by a non-increasing function of the PS Casimir,
  c_r = F(C2(r)) for every su(16) channel (Sm has C2 = 0, so c_Sm = F(0)), c_Sp = p in [0, F(0)],
  F(0) >= F(2) >= F(4) >= F(6) > 0.
Write F(6) = f, F(4) = f + u, F(2) = f + u + v, F(0) = f + u + v + w, with u, v, w >= 0.
On the depth model's closed forms (../depth, b = 1; the LL channels L15, L153 and X6 do not enter):
  (ii) f2 + 3 f6 > 4, (iii) f4 + f6 > 2, (i) 2 f4 + f2 > 3 f6 (automatic), Q > 0,
  O: 0 < Ku < Kd, R: Ku^2 < 4 Q min(du, dunit).
Claim checked: W & O & R is empty on the class. Method: dense grid in (f, u, v, w, p) through the record's exact
linear tables (fast_scan.conds), then a constrained maximisation of the depth margin 4 Q dmin - Ku^2 on W & O.
Output: lemma_fu_output.txt
"""
import os, sys, json
import numpy as np
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'depth'))
from fast_scan import conds, CH, Q0, LIN

MEM = json.load(open(os.path.join(HERE, 'membership.json')))
CAS = MEM['casimir']
IX = {k: i for i, k in enumerate(CH)}
OUT = []
def pr(*a):
    s = ' '.join(str(x) for x in a); OUT.append(s); print(s, flush=True)

def Cof(f, u, v, w, p):
    F = {6: f, 4: f + u, 2: f + u + v, 0: f + u + v + w}
    C = np.stack([F[int(CAS[k])] for k in CH], axis=-1)
    C[..., IX['Sp']] = p
    return C

def margin(x):
    """(depth margin, constraint margins) for x = (f, u, v, w, p)."""
    f, u, v, w, p = x
    c = Cof(np.array([f]), np.array([u]), np.array([v]), np.array([w]), np.array([p]))[0]
    q = Q0 + c @ LIN
    Q, Ku, Kd, du, VE, VS, VT, dun = q
    dmin = min(du, dun)
    cons = [Q, VE - Q, VS - Q, VT - Q, Ku, Kd - Ku, dmin]
    return 4*Q*dmin - Ku**2, cons

def main():
    pr('LEMMA FU CHECK -- lemma_fu.py (31 Oct 2026) [C]')
    # 1. dense grid (p in {0, F(0)/2, F(0)} as fractions)
    f = np.linspace(0.5, 1.6, 221); u = np.linspace(0, 0.8, 81); v = np.linspace(0, 1.2, 121); w = np.array([0.0, 0.05, 0.2])
    tot = 0; npass = 0; best = -np.inf
    for frac in (0.0, 0.5, 1.0):
        for wv in w:
            Fg, Ug, Vg = np.meshgrid(f, u, v, indexing='ij')
            Fg, Ug, Vg = Fg.ravel(), Ug.ravel(), Vg.ravel()
            W0 = np.full_like(Fg, wv)
            P = frac*(Fg + Ug + Vg + W0)
            C = Cof(Fg, Ug, Vg, W0, P)
            Wm, O, R, ratio, q = conds(C)
            m = Wm & O
            tot += len(Fg); npass += int((m & R).sum())
            if m.any():
                best = max(best, float(np.nanmax(1/ratio[m])))
            pr(f'  grid p/F(0) = {frac}, w = {wv}: N = {len(Fg)}, W&O = {int(m.sum())}, W&O&R = {int((m & R).sum())},'
               + (f' min ratio on W&O = {float(np.nanmin(ratio[m])):.5f}' if m.any() else ''))
    pr(f'  grid total N = {tot}, passers = {npass}')
    # 2. constrained maximisation of the depth margin over the class (SLSQP, many starts)
    rng = np.random.default_rng(3)
    bestm, bestx = -np.inf, None
    cons = [{'type': 'ineq', 'fun': (lambda x, i=i: margin(x)[1][i] - 1e-12)} for i in range(7)]
    bounds = [(0.3, 2.0), (0, 1.5), (0, 2.0), (0, 1.0), (0, 3.0)]
    cons.append({'type': 'ineq', 'fun': lambda x: (x[0] + x[1] + x[2] + x[3]) - x[4]})   # p <= F(0)
    for s in range(400):
        x0 = np.array([rng.uniform(0.9, 1.3), rng.uniform(0, 0.3), rng.uniform(0, 0.6), rng.uniform(0, 0.1), rng.uniform(0, 0.5)])
        r = minimize(lambda x: -margin(x)[0], x0, method='SLSQP', bounds=bounds, constraints=cons,
                     options={'maxiter': 500, 'ftol': 1e-14})
        if r.success and min(margin(r.x)[1]) > -1e-9:
            mv = margin(r.x)[0]
            if mv > bestm: bestm, bestx = mv, r.x
    if bestx is not None:
        mv, cs = margin(bestx)
        c = Cof(*[np.array([t]) for t in bestx])[0]
        q = Q0 + c @ LIN
        Q, Ku, Kd, du, VE, VS, VT, dun = q
        pr('  max of the depth margin 4 Q dmin - Ku^2 on the closure of W&O within the class:', f'{bestm:.3e}')
        pr('   at (f, u, v, w, p) =', np.round(bestx, 5).tolist(), ' ratio =', f'{Ku**2/(4*Q*min(du, dun)):.5f}',
           ' (Q, Ku, Kd, du, dunit) =', np.round([Q, Ku, Kd, du, dun], 5).tolist())
    else:
        pr('  no feasible point found by SLSQP')
    with open(os.path.join(HERE, 'lemma_fu_output.txt'), 'w', newline='\n') as fh:
        fh.write('\n'.join(OUT) + '\n')

if __name__ == '__main__':
    main()
