"""Test QFP, added check (D5 below the marker): Zimmermann's reduction proper. If c = rho g_a^2 with rho constant
while g_a runs (16 pi^2 dg_a/dt = -b_a g_a^3), then F(c) + 2 b_a g_a^2 c = 0: the frozen-coupling system with
d -> d + 2 b_a g_a^2. The certificate of qfp_certificate.py is repeated with that shift, for a = 4 and a = R (= L),
and for the range of shifts between and beyond them. Usage: python qfp_reduction_check.py"""
import sys, json
import numpy as np
from qfp_lib import QFP, HERE
sys.stdout.reconfigure(encoding='utf-8')
q = QFP(); u = q.u; LibI = u.LibI
print('gauge b coefficients (W1.gauge_b):', {k: round(float(v), 4) for k, v in q.w.b.items()})
As = []
for j in range(len(LibI)):
    A = np.einsum('m,mkl->kl', LibI[j], q.Gm); A = 0.5 * (A + A.T); lam = np.linalg.eigvalsh(A)
    As.append(None if lam[0] <= 1e-10 * lam[-1] else np.linalg.inv(A))
def cert(s, d):
    best = (-1e99, -1)
    for j, Ai in enumerate(As):
        if Ai is None: continue
        p = LibI[j]; b = p * d; m = float(p @ s - 0.5 * b @ Ai @ b)
        if m > best[0]: best = (m, j)
    return best
out = {}
for name in ('P1', 'P2', 'P3', 'P4', 'P0'):
    g, fam = q.couplings(name); s, d = q.system(g, fam); row = {}
    for a in ('4', 'R'):
        delta = 2 * float(q.w.b[a]) * g[a] ** 2; m, j = cert(s, d + delta); row[a] = (delta, m)
    grid = {float(x): cert(s, d + x)[0] for x in (-10, -5, -2, 0, 2, 5, 10, 15, 20, 25)}
    out[name] = dict(by_group=row, grid=grid)
    print(f"{name}: shift for g4 {row['4'][0]:+.3f} -> best m {row['4'][1]:.4f}; shift for gR {row['R'][0]:+.3f} -> best m {row['R'][1]:.4f}; "
          f"grid of uniform shifts -> best m: {{{', '.join(f'{k:+g}: {v:.3f}' for k, v in grid.items())}}}", flush=True)
json.dump(out, open(HERE / 'reduction_check.json', 'w'))
