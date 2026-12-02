# Referee Q, item 1: independent fitter for the tied Pati-Salam family (REPORT_Q4), sub-cases d and a.
# usage: py -3.11 rq_q4.py CASE SCALE NSTART SEED [TAG]
# Chart (mine): M_d = X, M_e = Y, M_u = e^m (X + xi Y).
#   From M_u = A + e^{i f}B, M_d = r(A + rho B), M_e = r(A - 3 rho B): A = (3X + Y)/4r, rho B = (X - Y)/4r, so
#   M_u = [(3 + w) X + (1 - w) Y]/4r with w = e^{i f}/rho. Case d: X, Y real extended textures, r > 0, w any complex
#   number: 4 + 4 + 3 = 11. Case a: X, Y complex, 16 + 4 = 20 coordinates of which 4 are rephasings (16 physical).
#   M_u = e^m (X + xi Y) with m real, xi complex is the same set (overall phase of M_u is unphysical).
# Starts: (E) X, Y with EXACT down and charged-lepton masses (closed form, random family parameter and signs), xi from
#   cancellation heuristics or wide; (H) homotopy: lepton terms weighted by lam, ramped 1e-3 -> 1, from E starts and
#   from quark-only best starts; (W) wide random. Then polish and basin hopping on the best few.
import sys, json
import numpy as np
from rq_core import *

case, scale, nst, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
tag = sys.argv[5] if len(sys.argv) > 5 else ''
rng = np.random.default_rng(seed)
T = tgt(scale)
LAM = 1.0
W = np.ones(13)
SG = np.ones(8)


def mats(x):
    if case == 'd':
        X = V2(*(SG[0:4] * np.exp(x[0:4]))); Y = V2(*(SG[4:8] * np.exp(x[4:8])))
        xi = np.exp(x[9] + 1j * x[10])
    else:
        X = V2(*np.exp(x[0:4] + 1j * x[4:8])); Y = V2(*np.exp(x[8:12] + 1j * x[12:16]))
        xi = np.exp(x[17] + 1j * x[18])
    m = x[8] if case == 'd' else x[16]
    return np.exp(m) * (X + xi * Y), X, Y


def fun(x):
    Mu, Md, Me = mats(x)
    r = res13(obs13(Mu, Md, Me), T) * W
    return r if len(x) <= 13 else np.concatenate([r, np.zeros(len(x) - 13)])   # pad: MINPACK needs m >= n


def setlam(l):
    W[:] = 1.0; W[6:9] = np.sqrt(l)


def start_E():
    """exact down and lepton masses; returns real 4-vectors xv, yv and a complex xi guess"""
    while True:
        xv = real_v2_exact(T[3:6], rng.choice([-1, 1], 3), rng.random())
        yv = real_v2_exact(T[6:9], rng.choice([-1, 1], 3), rng.random())
        if xv is not None and yv is not None:
            break
    xv = xv * rng.choice([-1, 1], 4); yv = yv * rng.choice([-1, 1], 4)
    k = rng.integers(0, 6)
    if k < 4:                       # cancel one coefficient of the up matrix, nearly
        xi = -xv[k] / yv[k] * (1 + rng.normal(scale=10 ** rng.uniform(-5, -0.5)))
    else:
        xi = rng.choice([-1, 1]) * 10 ** rng.uniform(-4, 4)
    ph = rng.normal(scale=10 ** rng.uniform(-3, 0.3))
    return xv, yv, xi * np.exp(1j * ph)


def pack(xv, yv, xi, m=None):
    global SG
    if m is None:                   # scale from m_t
        Mu = V2(*xv) + xi * V2(*yv)
        m = np.log(T[2] / left(Mu)[0][2])
    if case == 'd':
        SG = np.sign(np.real(np.concatenate([xv, yv])))
        SG[SG == 0] = 1
        return np.concatenate([np.log(np.abs(xv) + 1e-300), np.log(np.abs(yv) + 1e-300), [m, np.log(abs(xi)), np.angle(xi)]])
    xv = np.asarray(xv, complex); yv = np.asarray(yv, complex)
    return np.concatenate([np.log(np.abs(xv) + 1e-300), np.angle(xv), np.log(np.abs(yv) + 1e-300), np.angle(yv),
                           [m, np.log(abs(xi)), np.angle(xi)]])


def one_start():
    u = rng.random()
    xv, yv, xi = start_E()
    if u < 0.15:                    # wide
        xv = xv * np.exp(rng.normal(scale=2.0, size=4)); yv = yv * np.exp(rng.normal(scale=2.0, size=4))
    if case == 'a':
        s = rng.choice([0.03, 0.3, 1.5, 3.0])
        xv = xv * np.exp(1j * rng.normal(scale=s, size=4)); yv = yv * np.exp(1j * rng.normal(scale=s, size=4))
    return pack(xv, yv, xi), ('H' if u > 0.6 else 'E')


def solve(x0, kind):
    sg = SG.copy()
    if kind == 'H':                 # homotopy in the weight of the lepton masses
        x = x0
        for l in (1e-3, 1e-2, 0.1, 0.3, 1.0):
            setlam(l)
            s = least_squares(fun, x, method='lm', x_scale='jac', max_nfev=600 if l < 1 else 1500)
            x = s.x
        setlam(1.0)
    else:
        setlam(1.0)
        s = least_squares(fun, x0, method='lm', x_scale='jac', max_nfev=1500)
    return 2 * s.cost, s.x, sg


res = []
for i in range(nst):
    x0, kind = one_start()
    try:
        c, x, sg = solve(x0, kind)
    except Exception:
        continue
    res.append((c, x, sg, kind))
    if (i + 1) % 50 == 0:
        res.sort(key=lambda r: r[0])
        json.dump([dict(chi2=float(r[0]), x=[float(v) for v in r[1]], signs=[float(v) for v in r[2]], kind=r[3])
                   for r in res[:20]], open(f'ckpt_{case}_{scale}_{seed}{tag}.json', 'w'))
        print(f'{case} {scale} start {i+1}: lowest ' + ' '.join(f'{r[0]:.3f}{r[3]}' for r in res[:6]), flush=True)
res.sort(key=lambda r: r[0])
setlam(1.0)
print(f'{case} {scale}: {len(res)} starts; 15 lowest:', ' '.join(f'{r[0]:.3f}{r[3]}' for r in res[:15]), flush=True)
best = None
for c, x, sg, kind in res[:5]:
    SG = sg
    p = polish(fun, x)
    p2 = hop(fun, p[1], rng, n=120 if case == 'd' else 80)
    p2 = polish(fun, p2[1])
    print(f'  polished {c:.5f} -> {p[0]:.6f} -> hop {p2[0]:.6f}', flush=True)
    if best is None or p2[0] < best[0]:
        best = (p2[0], p2[1], sg.copy())
SG = best[2]
Mu, Md, Me = mats(best[1])
o = obs13(Mu, Md, Me)
r = res13(o, T)
print(f'BEST {case} {scale}: chi2 = {best[0]:.6f}')
for k in range(13):
    print(f'  {N13[k]:6s} fit {o[k]:.5e} obs {T[k]:.5e} ratio {abs(o[k])/T[k]:.4f} pull {r[k]:+.2f}')
for nm, M in (('M_u', Mu), ('M_d', Md), ('M_e', Me)):
    print(f'  {nm}: a0/a2 = {M[1,1]/M[0,0]:.5g}  a1/a2 = {M[0,1]/M[0,0]:.5g}  c/a0 = {M[0,2]/M[1,1]:.5g}')
x = best[1]; Jm = np.array([(fun(x + h) - fun(x - h)) / 2e-6 for h in 1e-6 * np.eye(len(x))]).T
print('  Jacobian singular values:', np.array2string(np.linalg.svd(Jm, compute_uv=False), precision=3))
json.dump(dict(case=case, scale=scale, chi2=float(best[0]), x=[float(v) for v in best[1]], signs=[float(v) for v in SG]),
          open(f'best_{case}_{scale}_{seed}{tag}.json', 'w'))
