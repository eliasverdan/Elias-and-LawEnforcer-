# Referee Q, item 2 (REPORT_Q3 section 5.5): REAL extended texture (a3 present) in BOTH lepton matrices.
# Independent construction: both matrices from the closed-form family with exact masses (family parameter t), so the
# charged masses and r hold identically; unknowns (t_e, t_nu, m1/m3) against targets (s12^2, s13^2, s23^2); the sign of
# cos(delta) is read off. Count: 3 unknowns, 3 targets, discrete sign branches -> every target in an open set is reached.
import numpy as np
from scipy.optimize import least_squares
from rq_core import V2
import warnings
warnings.filterwarnings('ignore')
rng = np.random.default_rng(7)
ME = np.array([0.48657, 102.718, 1746.24]); R = 7.49e-5 / 2.513e-3


def fam(m3, signs, lt):
    lam = np.array(m3) * np.array(signs); e1 = lam.sum(); e3 = lam.prod()
    t = -np.sign(e3) * np.exp(lt); q = -np.prod(t - lam) / t
    if q < 0 or -e3 / t < 0:
        return None
    return np.array([t, np.sqrt(q), e1 - t, np.sqrt(-e3 / t)])


def angles(x, br):
    se, sn, fl = br
    a = fam(ME, se, x[0])
    m1 = np.exp(x[2]); m2 = np.sqrt(m1 ** 2 + R * (1 - m1 ** 2)); c = fam([m1, m2, 1.0], sn, x[1])
    if a is None or c is None:
        return None
    c = c * fl
    we, We = np.linalg.eigh(np.real(V2(*a))); wn, Wn = np.linalg.eigh(np.real(V2(*c)))
    We = We[:, np.argsort(np.abs(we))]; Wn = Wn[:, np.argsort(np.abs(wn))]
    U = We.T @ Wn; P = U ** 2
    s13 = P[0, 2]; s12 = P[0, 1] / (1 - s13); s23 = P[1, 2] / (1 - s13)
    den = np.sqrt(max(s12 * (1 - s12) * s23 * (1 - s23) * s13, 1e-300))
    cd = (P[1, 0] - s12 * (1 - s23) - (1 - s12) * s23 * s13) / (2 * den)
    return s12, s13, s23, cd


def res(x, br, tg):
    o = angles(x, br)
    if o is None:
        return np.array([50.0, 50.0, 50.0])
    return np.array([(o[0] - tg[0]) / 0.0115, (o[1] - tg[1]) / 0.00057, (o[2] - tg[2]) / 0.002])


print('real extended texture in both lepton matrices; charged masses and r exact by construction')
for tg in ((0.308, 0.02215, 0.47), (0.308, 0.010, 0.47), (0.308, 0.030, 0.47), (0.308, 0.02215, 0.56), (0.308, 0.040, 0.60)):
    found = {}
    for k in range(1500):
        br = (tuple(rng.choice([-1, 1], 3)), tuple(rng.choice([-1, 1], 3)), np.array([1, rng.choice([-1, 1]), 1, rng.choice([-1, 1])]))
        x0 = np.array([rng.uniform(np.log(1e-4), np.log(1746)), rng.uniform(-9, 0), rng.uniform(-6, -0.5)])
        if angles(x0, br) is None:
            continue
        try:
            s = least_squares(res, x0, args=(br, tg), method='lm', max_nfev=300)
        except Exception:
            continue
        if 2 * s.cost < 1e-6:
            o = angles(s.x, br); sg = int(np.sign(o[3]))
            found.setdefault(sg, []).append((abs(o[3]), np.exp(s.x[2])))
    msg = ', '.join(f'cos(delta) = {"+1" if sg > 0 else "-1"}: {len(v)} hits (|cos d| computed {np.median([q[0] for q in v]):.3f}, '
                    f'm1/m3 {min(q[1] for q in v):.3f}..{max(q[1] for q in v):.3f})' for sg, v in sorted(found.items()))
    print(f'  target s12^2 {tg[0]} s13^2 {tg[1]} s23^2 {tg[2]}: {msg if msg else "NOT reached"}', flush=True)
