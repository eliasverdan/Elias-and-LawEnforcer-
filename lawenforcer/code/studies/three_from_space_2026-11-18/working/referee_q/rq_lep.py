# Referee Q, item 3: the COMPLEX base ring texture in the lepton sector, independent construction.
# usage: py -3.11 rq_lep.py MODE SEED     MODE = grid | s13 | free
# Convention (mine, differs from the note's by a -> a*, which the free phases cover): mass terms eL-bar M_e eR and
# (1/2) nu^T m_nu nu; e_L = We e_m with We from M_e M_e^dagger; nu = Wn nu_m with Wn = conj(eigenvectors of m m^dagger);
# U = We^dagger Wn. delta from the Jarlskog invariant and |U_mu1|^2 (PDG parametrisation).
import sys
import numpy as np
from scipy.optimize import least_squares
import warnings
warnings.filterwarnings('ignore')

mode, seed = sys.argv[1], int(sys.argv[2])
rng = np.random.default_rng(seed)
ME = np.array([0.48657, 102.718, 1746.24]); R = 7.49e-5 / 2.513e-3
S12, E12, S13, E13 = 0.308, 0.0115, 0.02215, 0.00057


def ring(a0, a1, a2=1.0):
    return np.array([[a2, a1, a0], [a1, a0, 0], [a0, 0, 0]], dtype=complex)


def obs(x):
    a0 = np.exp(x[0] + 1j * x[1]); a1 = np.exp(x[2] + 1j * x[3]); c0 = np.exp(x[4] + 1j * x[5]); c1 = np.exp(x[6] + 1j * x[7])
    Me = ring(a0, a1); Mn = ring(c0, c1)
    we, We = np.linalg.eigh(Me @ Me.conj().T); wn, En = np.linalg.eigh(Mn @ Mn.conj().T)
    me = np.sqrt(np.abs(we)); mn = np.sqrt(np.abs(wn))
    U = We.conj().T @ En.conj()
    P = np.abs(U) ** 2
    s13 = P[0, 2]; s12 = P[0, 1] / (1 - s13); s23 = P[1, 2] / (1 - s13)
    J = np.imag(U[0, 0] * U[1, 1] * np.conj(U[0, 1]) * np.conj(U[1, 0]))
    den = np.sqrt(max(s12 * (1 - s12) * s23 * (1 - s23) * s13, 1e-300))
    sd = J / (den * (1 - s13))
    cd = (P[1, 0] - s12 * (1 - s23) - (1 - s12) * s23 * s13) / (2 * den)
    r = (mn[1] ** 2 - mn[0] ** 2) / (mn[2] ** 2 - mn[0] ** 2)
    return me[0] / me[1], me[1] / me[2], r, s12, s13, s23, sd, cd


def five(o, s13t=S13):
    return np.array([np.log(o[0] / (ME[0] / ME[1])) / 0.01, np.log(o[1] / (ME[1] / ME[2])) / 0.01,
                     np.log(max(o[2], 1e-300) / R) / 0.027, (o[3] - S12) / E12, (o[4] - s13t) / E13])


def res_pin(x, d, t23):
    o = obs(x)
    return np.concatenate([five(o), [(o[5] - t23) / 0.002, (o[6] - np.sin(d)) / 0.02, (o[7] - np.cos(d)) / 0.02]])


def res_s13(x, s13t):
    return np.concatenate([five(obs(x), s13t), np.zeros(3)])


XR = np.array([np.log(0.0263), np.pi, np.log(0.1905), 0.0, np.log(0.3245), 0.0, np.log(0.7279), np.pi])
o = obs(XR)
print('real solution of the note in my code: s12^2 %.4f s13^2 %.5f s23^2 %.4f sin d %.4f cos d %.4f' % o[3:8], flush=True)


def best_of(fun, args, warm, n):
    best = None
    starts = [w for w in warm]
    for k in range(n):
        if k % 3 == 0 and warm:
            x0 = warm[rng.integers(len(warm))] + rng.normal(scale=0.2, size=8) * (rng.random(8) < 0.6)
        elif k % 3 == 1:
            x0 = XR + np.concatenate([rng.normal(scale=0.5, size=8)])
        else:
            x0 = np.array([rng.uniform(-7, 1), rng.uniform(0, 6.3), rng.uniform(-5, 1), rng.uniform(0, 6.3),
                           rng.uniform(-4, 1.5), rng.uniform(0, 6.3), rng.uniform(-4, 1.5), rng.uniform(0, 6.3)])
        starts.append(x0)
    for x0 in starts:
        try:
            s = least_squares(fun, x0, args=args, method='lm', x_scale='jac', max_nfev=1500)
        except Exception:
            continue
        c5 = float(np.sum(s.fun[:5] ** 2)); ct = float(np.sum(s.fun ** 2))
        if best is None or ct < best[0]:
            best = (ct, c5, s.x)
    return best


if mode == 'grid':
    t23s = (0.40, 0.42, 0.44, 0.46, 0.47, 0.48, 0.50, 0.52, 0.56, 0.60)
    dels = (0, 10, 20, 30, 40, 45, 50, 60, 80, 120, 180)
    print('total chi^2_min (5 fitted + tight pins on s23^2, sin d, cos d); continuation in delta plus restarts')
    print('delta ' + ''.join(f'{t:>9.2f}' for t in t23s))
    warm = {t: [XR] for t in t23s}
    for d in dels:
        line = f'{d:5d} '
        for t in t23s:
            w = list(warm[t])
            for t2 in t23s:
                if abs(t2 - t) < 0.025 and t2 != t:
                    w += warm[t2][-1:]
            b = best_of(res_pin, (np.radians(d), t), w, 45)
            warm[t].append(b[2]); line += f'{b[0]:9.2f}'
        print(line, flush=True)
elif mode == 's13':
    print('s13^2 pinned (error 0.00057), s23^2 and delta FREE: chi^2_min of the five, then s23^2 and delta reached')
    for s13t in (0.005, 0.010, 0.015, 0.018, 0.020, 0.021, 0.02215, 0.025, 0.030, 0.040, 0.060):
        b = best_of(res_s13, (s13t,), [XR], 150)
        o = obs(b[2]); d = np.degrees(np.arctan2(o[6], o[7]))
        print(f'  s13^2 target {s13t:.5f}: chi2 {b[1]:9.3f}   s13^2 {o[4]:.5f} s12^2 {o[3]:.4f} s23^2 {o[5]:.4f} delta {d:+7.1f}', flush=True)
elif mode == 's13b':
    print('s13^2 AND s23^2 pinned, delta free: chi^2_min of the five (s13^2 error 0.00057) + s23^2 pin; delta reached')
    def res_b(x, s13t, t23):
        o = obs(x); return np.concatenate([five(o, s13t), [(o[5] - t23) / 0.002, 0.0, 0.0]])
    for t23 in (0.44, 0.47, 0.50):
        for s13t in (0.015, 0.018, 0.020, 0.021, 0.02215, 0.0235, 0.025, 0.027, 0.030, 0.040):
            b = best_of(res_b, (s13t, t23), [XR], 90)
            o = obs(b[2]); d = np.degrees(np.arctan2(o[6], o[7]))
            print(f'  s23^2 {t23:.2f} s13^2 target {s13t:.5f}: chi2 {b[0]:9.3f}   s13^2 {o[4]:.5f} s23^2 {o[5]:.4f} delta {d:+7.1f}', flush=True)
else:
    # the set of (s23^2, delta) reached with all five fitted (chi2_5 < 1): random exploration with many starts
    pts = []
    for k in range(1500):
        x0 = XR + rng.normal(scale=rng.choice([0.1, 0.5, 1.5]), size=8)
        try:
            s = least_squares(res_s13, x0, args=(S13,), method='lm', x_scale='jac', max_nfev=1500)
        except Exception:
            continue
        if np.sum(s.fun ** 2) < 1.0:
            o = obs(s.x); pts.append((o[5], np.degrees(np.arctan2(o[6], o[7]))))
    pts = np.array(pts)
    print(f'{len(pts)} of 1500 random starts fit the five observables with chi2 < 1')
    print('  s23^2 range reached: %.4f to %.4f;  |delta| range: %.1f to %.1f degrees' %
          (pts[:, 0].min(), pts[:, 0].max(), np.abs(pts[:, 1]).min(), np.abs(pts[:, 1]).max()))
    for lo, hi in ((0.30, 0.40), (0.40, 0.44), (0.44, 0.47), (0.47, 0.50), (0.50, 0.53), (0.53, 0.60), (0.60, 0.99)):
        m = (pts[:, 0] >= lo) & (pts[:, 0] < hi)
        if m.any():
            print(f'  s23^2 in [{lo:.2f},{hi:.2f}): {m.sum():4d} points, max |delta| {np.abs(pts[m, 1]).max():6.1f}')
        else:
            print(f'  s23^2 in [{lo:.2f},{hi:.2f}): none')
