# Referee Q, item 2: independent quark-only fits. usage: py -3.11 rq_quarks.py FAMILY SCALE NSTART SEED
# FAMILY: B0 (complex ring), V2 (complex extended), V2c (real + one phase), V2r (all real, 9 CP-even), V1g (SO(3,C))
import sys
import numpy as np
from rq_core import *

fam, scale, nst, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(seed)
T = tgt(scale)
SQ2 = np.sqrt(2.0)


def Rot(phi):          # rotation of the positive plane of g: e2 and (e1+e3)/sqrt2; fixes (e1-e3)/sqrt2
    u = np.array([1, 0, 1]) / SQ2; v = np.array([0, 1, 0.0]); w = np.array([1, 0, -1]) / SQ2
    c, s = np.cos(phi), np.sin(phi)
    return (np.outer(w, w) + c * (np.outer(u, u) + np.outer(v, v)) + s * (np.outer(u, v) - np.outer(v, u)))


def cplx(x):           # pairs (log|z|, arg z)
    return np.exp(x[0::2] + 1j * x[1::2])


def build(x):
    if fam == 'V2':
        z = cplx(x); return V2(*z[0:4]), V2(*z[4:8])
    if fam == 'B0':
        z = cplx(x); return V2(z[0], z[1], z[2], z[0]), V2(z[3], z[4], z[5], z[3])
    if fam in ('V2c', 'V2r'):
        a = SG[0:4] * np.exp(x[0:4]); b = SG[4:8] * np.exp(x[4:8])
        g = x[8] if fam == 'V2c' else 0.0
        return V2(*a), V2(b[0], b[1], b[2], b[3] * np.exp(1j * g))
    if fam == 'V1g':
        z = cplx(x[:12]); R = Rot(x[12] + 1j * x[13])
        return V2(z[0], z[1], z[2], z[0]), R.T @ V2(z[3], z[4], z[5], z[3]) @ R


def fun(x):
    Mu, Md = build(x)
    o = obs13(Mu, Md, np.eye(3))
    idx = QIDX[:-1] if fam == 'V2r' else QIDX
    r = res13(o, T, idx)
    return r if len(x) <= len(r) else np.concatenate([r, np.zeros(len(x) - len(r))])   # pad: MINPACK needs m >= n


def exact_pair():
    while True:
        su = rng.choice([-1, 1], 3); sd = rng.choice([-1, 1], 3)
        a = real_v2_exact(T[0:3], su, rng.random()); b = real_v2_exact(T[3:6], sd, rng.random())
        if a is not None and b is not None:
            return a * rng.choice([-1, 1], 4), b * rng.choice([-1, 1], 4)


def ring_guess(m3):
    d = (m3[0] * m3[1] * m3[2]) ** (1 / 3)
    return np.array([d, np.sqrt(m3[1] * m3[2]), m3[2], d])


res = []
SG = np.ones(8)
for i in range(nst):
    wide = rng.random() < 0.3
    if fam in ('V2', 'V2c', 'V2r'):
        a, b = exact_pair()
        if wide:
            a = a * np.exp(rng.normal(scale=2.0, size=4)); b = b * np.exp(rng.normal(scale=2.0, size=4))
    else:
        a = ring_guess(T[0:3]) * np.exp(rng.normal(scale=1.0 + 2 * wide, size=4)) * rng.choice([-1, 1], 4)
        b = ring_guess(T[3:6]) * np.exp(rng.normal(scale=1.0 + 2 * wide, size=4)) * rng.choice([-1, 1], 4)
    if fam in ('V2c', 'V2r'):
        SG = np.sign(np.concatenate([a, b]))
        x0 = np.concatenate([np.log(np.abs(a)), np.log(np.abs(b)), [rng.uniform(0, 2 * np.pi)]])
        if fam == 'V2r':
            x0 = x0[:8]
    elif fam == 'V2':
        z = np.concatenate([a, b]).astype(complex) * np.exp(1j * rng.normal(scale=rng.choice([0.1, 1.0, 3.0]), size=8))
        x0 = np.ravel(np.column_stack([np.log(np.abs(z)), np.angle(z)]))
    else:
        z = np.concatenate([a[:3], b[:3]]).astype(complex) * np.exp(1j * rng.normal(scale=rng.choice([0.1, 1.0, 3.0]), size=6))
        x0 = np.ravel(np.column_stack([np.log(np.abs(z)), np.angle(z)]))
        if fam == 'V1g':
            x0 = np.concatenate([x0, [rng.choice([0, np.pi]) + rng.normal(scale=rng.choice([0.05, 0.3, 1.0])),
                                      rng.normal(scale=rng.choice([0.01, 0.3, 1.0]))]])
    try:
        s = least_squares(fun, x0, method='lm', x_scale='jac', max_nfev=3000)
    except Exception:
        continue
    res.append((2 * s.cost, s.x, SG.copy()))
    if (i + 1) % 100 == 0:
        print(f'{fam} {scale} start {i+1}: best {min(r[0] for r in res):.5f}', flush=True)
res.sort(key=lambda r: r[0])
print(f'{fam} {scale}: {len(res)} starts; ten lowest:', ' '.join(f'{r[0]:.4f}' for r in res[:10]))
best = None
for c, x, sg in res[:4]:
    SG = sg
    p = polish(fun, x)
    p2 = hop(fun, p[1], rng, n=60)
    p2 = polish(fun, p2[1])
    print(f'  polished {c:.5f} -> {p[0]:.6f} -> hop {p2[0]:.6f}', flush=True)
    if best is None or p2[0] < best[0]:
        best = (p2[0], p2[1], sg.copy())
SG = best[2]
Mu, Md = build(best[1])
o = obs13(Mu, Md, np.eye(3))
print(f'BEST {fam} {scale}: chi2 = {best[0]:.6f}')
print('  x =', np.array2string(best[1], precision=10, separator=', ', max_line_width=110), ' signs', SG)
r = res13(o, T)
for k in QIDX:
    print(f'  {N13[k]:6s} fit {o[k]:.5e} obs {T[k]:.5e} ratio {abs(o[k])/T[k]:.4f} pull {r[k]:+.2f}')
# Jacobian rank at the best point (central differences)
x = best[1]; Jm = np.array([(fun(x + h) - fun(x - h)) / 2e-6 for h in 1e-6 * np.eye(len(x))]).T
sv = np.linalg.svd(Jm, compute_uv=False)
print('  singular values of the Jacobian:', np.array2string(sv, precision=3))
