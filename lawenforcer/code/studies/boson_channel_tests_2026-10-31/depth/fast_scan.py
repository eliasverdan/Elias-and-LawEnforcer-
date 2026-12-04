"""Fast measure of the depth region. Every tree quantity at fixed direction is linear in the couplings c_r,
so build the linear tables once (from depth_core's matrices), Monte-Carlo the prior box, and verify passers
with the full 80-field checks of depth_scan.evaluate (boundedness + tuned global minimum).
Conditions (b = 1):
  W  D5 strict min on the H sphere: V(E), V(S-dec), V(T) > Q > 0           [ITER_05 theorem (i)-(iii)]
  O  ordering: 0 < Ku < Kd                                                   [Phi spectrum at D5 = two doublets]
  R  depth: Ku^2 < 4 Q dmin, dmin = min(d_rank1, d_unitary) > 0; d_eff = du - Ku^2/(4Q) > 0
  B,G (verified on a subset): V4 > 0 on the 80-sphere [(iv)]; tuned global min is D5.
Usage: python fast_scan.py N seed halfwidth [mode]   mode in {all, noSp, LRfree}
"""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from depth_core import *
from depth_scan import Hstate, V4M, evaluate

def xPhiUnit():
    x = np.zeros(80); x[NH + 0] = 1/np.sqrt(2); x[NH + 6] = 1/np.sqrt(2); return x   # Phi = 1/sqrt2

def quantities(c):
    w = weights(c); co = coeffs(w)
    q = [co['Q'], co['Ku'], co['Kd'], co['du']]
    q += [V4M(Hstate(k), w) for k in ('E', 'S', 'T')]
    q += [V4(xPhiUnit(), w)]
    return np.array(q)
NAMES = ['Q', 'Ku', 'Kd', 'du', 'VE', 'VS', 'VT', 'dunit']
Q0 = quantities({})
LIN = np.array([quantities({ch: 1.0}) - Q0 for ch in CH])   # (10, 8)

def table():
    lines = ['channel  ' + '  '.join(f'{n:>8s}' for n in NAMES), 'spectral ' + '  '.join(f'{v:8.5f}' for v in Q0)]
    for ch, row in zip(CH, LIN):
        lines.append(f'{ch:8s} ' + '  '.join(f'{v:8.5f}' for v in row))
    return '\n'.join(lines)

def conds(C):
    """C: (n, 10) couplings -> boolean masks."""
    q = Q0 + C @ LIN
    Q, Ku, Kd, du, VE, VS, VT, dun = q.T
    W = (Q > 0) & (VE > Q) & (VS > Q) & (VT > Q)
    O = (Ku > 0) & (Kd > Ku)
    dmin = np.minimum(du, dun)
    with np.errstate(divide='ignore', invalid='ignore'):
        ratio = Ku**2/(4*Q*dmin)
    R = (dmin > 0) & (ratio < 1) & (du - Ku**2/(4*Q) > 0)
    return W, O, R, ratio, q

if __name__ == '__main__':
    N, seed, hw = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    mode = sys.argv[4] if len(sys.argv) > 4 else 'all'
    rng = np.random.default_rng(seed)
    print(table())
    C = 10**rng.uniform(-hw, hw, size=(N, len(CH)))
    if mode == 'noSp': C[:, CH.index('Sp')] = 0
    W, O, R, ratio, q = conds(C)
    res = dict(N=N, hw=hw, mode=mode, W=int(W.sum()), WO=int((W & O).sum()), WOR=int((W & O & R).sum()))
    print(json.dumps(res))
    idx = np.where(W & O & R)[0]
    nver = min(len(idx), int(sys.argv[5]) if len(sys.argv) > 5 else 20)
    good = 0
    for i in idx[:nver]:
        c = dict(zip(CH, C[i]))
        r = evaluate(c, rng)
        good += bool(r['pass'])
        print('verify', {k: round(float(v), 3) for k, v in c.items()}, 'ratio', round(float(ratio[i]), 3),
              'B', r.get('B'), 'G', r.get('G'), 'V4min', r.get('V4min_sphere'))
    print(json.dumps(dict(verified=nver, full_pass=good,
                          frac_WOR=res['WOR']/N, frac_WOR_given_WO=res['WOR']/max(res['WO'], 1))))
