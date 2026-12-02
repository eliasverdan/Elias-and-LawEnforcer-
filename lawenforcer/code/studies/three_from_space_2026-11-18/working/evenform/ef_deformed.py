# Scoping EVENFORM (19 Nov 2026, sub-agent). Script 3: the deformed ring p^3 = q as a quark texture (referee Q-S3 (c)).
# Run: py -3.11 ef_deformed.py FAMILY SCALE NSTART SEED     FAMILY: DQr (all real, CP-even observables only),
#      DQc1 (complex a, b; one REAL q shared by both sectors), DQc (complex q shared), B0 (q = 0, the base ring: control)
# T_q(a) = [[a2, a1, a0], [a1, a0, q a2], [a0, q a2, q a1]],  ONE q for the up and the down sector (it deforms the ring).
# Observables, data and tolerances: the referee's rq_core.py (imported read-only; no bytecode written).
# Pre-registered guess (header of ef_ring.py, P-E2): still fails, chi^2 > 20 at both scales.
import sys
sys.dont_write_bytecode = True
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'referee_q'))
import numpy as np
from rq_core import tgt, obs13, res13, QIDX, N13, polish, hop
from scipy.optimize import least_squares

fam, scale, nst, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(seed)
T = tgt(scale)


def Tq(a0, a1, a2, q):
    return np.array([[a2, a1, a0], [a1, a0, q * a2], [a0, q * a2, q * a1]], dtype=complex)


def build(x):
    if fam == 'DQr':
        a = SG[0:3] * np.exp(x[0:3]); b = SG[3:6] * np.exp(x[3:6]); q = SG[6] * np.exp(x[6])
        return Tq(*a, q), Tq(*b, q)
    z = np.exp(x[0:12:2] + 1j * x[1:12:2])
    if fam == 'B0':
        q = 0.0
    elif fam == 'DQc1':
        q = SG[6] * np.exp(x[12])
    else:
        q = np.exp(x[12] + 1j * x[13])
    return Tq(*z[0:3], q), Tq(*z[3:6], q)


def fun(x):
    Mu, Md = build(x)
    o = obs13(Mu, Md, np.eye(3))
    idx = QIDX[:-1] if fam == 'DQr' else QIDX
    r = res13(o, T, idx)
    return r if len(x) <= len(r) else np.concatenate([r, np.zeros(len(x) - len(r))])


def ring_guess(m3):
    d = (m3[0] * m3[1] * m3[2]) ** (1 / 3)
    return np.array([d, np.sqrt(m3[1] * m3[2]), m3[2]])


res = []
SG = np.ones(7)
for i in range(nst):
    wide = rng.random() < 0.3
    a = ring_guess(T[0:3]) * np.exp(rng.normal(scale=1.0 + 2 * wide, size=3))
    b = ring_guess(T[3:6]) * np.exp(rng.normal(scale=1.0 + 2 * wide, size=3))
    lq = rng.uniform(-14, 2)                                   # log|q|, wide: q is dimensionless in units where p ~ 1
    if fam == 'DQr':
        SG = rng.choice([-1.0, 1.0], 7)
        x0 = np.concatenate([np.log(a), np.log(b), [lq]])
    else:
        ph = rng.normal(scale=rng.choice([0.1, 1.0, 3.0]), size=6)
        x0 = np.ravel(np.column_stack([np.log(np.concatenate([a, b])), ph]))
        if fam == 'DQc1':
            SG = rng.choice([-1.0, 1.0], 7); x0 = np.concatenate([x0, [lq]])
        elif fam == 'DQc':
            x0 = np.concatenate([x0, [lq, rng.uniform(0, 2 * np.pi)]])
    try:
        s = least_squares(fun, x0, method='lm', x_scale='jac', max_nfev=1500)
    except Exception:
        continue
    res.append((2 * s.cost, s.x, SG.copy()))
res.sort(key=lambda r: r[0])
print(f'{fam} {scale}: {len(res)} starts; ten lowest:', ' '.join(f'{r[0]:.4f}' for r in res[:10]), flush=True)
best = None
for c, x, sg in res[:2]:
    SG = sg
    p = polish(fun, x, rounds=1)
    p2 = hop(fun, p[1], rng, n=15)
    p2 = polish(fun, p2[1], rounds=1)
    print(f'  polished {c:.5f} -> {p[0]:.6f} -> hop {p2[0]:.6f}', flush=True)
    if best is None or p2[0] < best[0]:
        best = (p2[0], p2[1], sg.copy())
SG = best[2]
Mu, Md = build(best[1])
o = obs13(Mu, Md, np.eye(3))
print(f'BEST {fam} {scale}: chi2 = {best[0]:.6f}   (observables fitted: {9 if fam == "DQr" else 10}, parameters: {len(best[1])})')
if fam != 'B0':
    qv = SG[6] * np.exp(best[1][-1]) if fam in ('DQr', 'DQc1') else np.exp(best[1][12] + 1j * best[1][13])
    print('  q =', qv)
r = res13(o, T)
for k in QIDX:
    print(f'  {N13[k]:6s} fit {o[k]:.5e} obs {T[k]:.5e} ratio {abs(o[k])/T[k]:.4f} pull {r[k]:+.2f}')
x = best[1]; Jm = np.array([(fun(x + h) - fun(x - h)) / 2e-6 for h in 1e-6 * np.eye(len(x))]).T
sv = np.linalg.svd(Jm, compute_uv=False)
print('  singular values of the Jacobian:', np.array2string(sv, precision=3))
