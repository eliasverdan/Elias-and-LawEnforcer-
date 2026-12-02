# Q3 (19 Nov 2026): the quark-rescuing variant V2 (the missing gauge direction a3 (l n + n l)) applied to the LEPTON sector.
# Charged leptons M_e, light neutrinos m_nu, same flag. Conventions and inputs copied from working/tfs_leptons_delta.py
# (NuFIT 6.0 normal ordering with SK-atm as read by the LEP referee: s12^2 0.308 +- 0.0115, s13^2 0.02215 +- 0.00057,
# dm21 7.49e-5, dm31 2.513e-3; charged masses at M_Z 0.4866, 102.72, 1746.2 MeV, not read at source).
# PRE-REGISTERED (before the first run): P4. With a3 in each sector the real variant has 6 parameters for 6 CP-even
#   observables and the lepton fit survives trivially (a3 = 0 is inside), but ALL lepton predictions are lost: any s13^2
#   in [0.010, 0.040] is reached at fixed s12^2, the upper octant is reached, and with the phase delta = 180 is reached.
#   With a3 in ONE sector only (5 parameters) I expect the s13-s12 relation to be lost and the octant to survive in at
#   most one of the two cases (guess).
# Method: pin some observables on a grid, minimise chi^2 of the rest by multi-start least squares (not a proof).
# Run: py -3.11 q3_leptons.py > q3_leptons_output.txt
import sys, numpy as np
from scipy.optimize import least_squares
from q3_engine import EPS
rng = np.random.default_rng(111920)
E13 = np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], float)
def T(a): return np.array([[a[2], a[1], a[0]], [a[1], a[0], 0], [a[0], 0, 0]], dtype=complex)
ME = np.array([0.4866, 102.72, 1746.2]); R = 7.49e-5 / 2.513e-3
def obs(Me, Mn):
    we, We = np.linalg.eigh(Me @ Me.conj().T); wn, Wn = np.linalg.eigh(Mn @ Mn.conj().T)
    me = np.sqrt(np.abs(we)); mn = np.sqrt(np.abs(wn))
    U = We.T @ Wn.conj(); A = np.abs(U)**2
    s13 = A[0, 2]; s12 = A[0, 1] / (1 - s13); s23 = A[1, 2] / (1 - s13)
    J = np.imag(U[1, 2] * np.conj(U[0, 2]) * U[0, 1] * np.conj(U[1, 1]))
    den = np.sqrt(max(s12 * (1 - s12) * s23 * (1 - s23) * s13, 1e-300))
    sd = J / (den * (1 - s13)); cd = (A[1, 0] - s12 * (1 - s23) - (1 - s12) * s23 * s13) / (2 * den)
    r = (mn[1]**2 - mn[0]**2) / max(mn[2]**2 - mn[0]**2, 1e-300)
    return me, r, s12, s13, s23, sd, cd
# variants: x -> (M_e, M_nu). real coefficients a = x[0:3], c = x[3:6] (plain reals; scales free)
def v_B0r(x): return T(x[0:3]), T(x[3:6])
def v_V2r(x): return T(x[0:3]) + x[6] * E13, T(x[3:6]) + x[7] * E13
def v_V2e(x): return T(x[0:3]) + x[6] * E13, T(x[3:6])
def v_V2n(x): return T(x[0:3]), T(x[3:6]) + x[6] * E13
def v_V2c(x): return T(x[0:3]) + x[6] * E13, T(x[3:6]) + x[7] * np.exp(1j * x[8]) * E13      # one physical phase, as for the quarks
def v_B0c(x): return T(x[0:3] * np.exp(1j * np.array([x[6], x[7], 0]))), T(x[3:6] * np.exp(1j * np.array([x[8], x[9], 0])))
VAR = {'B0r (real base, 4 par)': (v_B0r, 6, False), 'B0c (complex base)': (v_B0c, 10, True), 'V2e (a3 in M_e only, real, 5 par)': (v_V2e, 7, False),
       'V2n (a3 in m_nu only, real, 5 par)': (v_V2n, 7, False), 'V2r (a3 in both, real, 6 par)': (v_V2r, 8, False), 'V2c (a3 in both, real + 1 phase, 7 par)': (v_V2c, 9, True)}
XR = np.array([-0.0263, 0.1905, 1.0, 0.3245, -0.7279, 1.0])
def resid(x, build, pins):
    me, r, s12, s13, s23, sd, cd = obs(*build(x))
    out = [np.log(max(me[0], 1e-300) / me[1] / (ME[0] / ME[1])) / 0.01, np.log(max(me[1], 1e-300) / me[2] / (ME[1] / ME[2])) / 0.01,
           np.log(max(abs(r), 1e-300) / R) / 0.027, (s12 - 0.308) / 0.0115, (s13 - pins.get('s13', 0.02215)) / 0.00057]
    if 's23' in pins: out.append((s23 - pins['s23']) / 0.002)
    if 'delta' in pins: out += [(sd - np.sin(pins['delta'])) / 0.02, (cd - np.cos(pins['delta'])) / 0.02]
    if 'cd' in pins: out.append((cd - pins['cd']) / 0.02)
    out = np.array(out); out[~np.isfinite(out)] = 1e6; return np.clip(out, -1e6, 1e6)
def best(build, n, pins, nst=60):
    b = None
    for k in range(nst):
        x = np.zeros(n)
        if k % 3 == 0: x[:6] = XR * (1 + 0.3 * rng.normal(size=6))
        elif k % 3 == 1: x[:6] = XR * rng.choice([-1, 1], 6) * np.exp(rng.normal(scale=1.0, size=6))
        else: x[:6] = rng.choice([-1, 1], 6) * 10 ** rng.uniform(-3, 0.3, 6)
        x[6:] = rng.choice([-1, 1], n - 6) * 10 ** rng.uniform(-3, 0.5, n - 6) if k % 2 else 0.3 * rng.normal(size=n - 6)
        if n >= 9: x[-1 if n == 9 else slice(6, 10)] = rng.uniform(0, 2 * np.pi, 1 if n == 9 else 4)
        try: s = least_squares(resid, x, args=(build, pins), x_scale='jac', max_nfev=500)
        except Exception: continue
        c = float(np.sum(s.fun**2))
        if b is None or c < b[0]: b = (c, s.x)
        if c < 1e-6: break
    return b
NST = int(sys.argv[1]) if len(sys.argv) > 1 else 60
print('chi^2_min of the remaining observables (two charged ratios, r, s12^2 and whatever is not pinned); 0.00 = reached exactly')
for name, (build, n, cpx) in VAR.items():
    print('-' * 118); print(name)
    c, x = best(build, n, {}, NST); o = obs(*build(x))
    print(f'  nothing pinned beyond s13^2 = 0.02215: chi^2 {c:.2f}   (s23^2 {o[4]:.3f}, cos delta {o[6]:+.2f})')
    line = '  A. s13^2 pinned (s23^2, delta free):        '
    for s13 in (0.010, 0.015, 0.030, 0.040):
        c, x = best(build, n, {'s13': s13}, NST); line += f'  s13^2={s13:.3f}: {c:8.2f}'
    print(line)
    line = '  B. s13^2 observed, s23^2 pinned:            '
    for s23 in (0.30, 0.44, 0.47, 0.56, 0.65):
        c, x = best(build, n, {'s23': s23}, NST); o = obs(*build(x)); line += f'  s23^2={s23:.2f}: {c:8.2f} (cos d {o[6]:+.2f})'
    print(line)
    line = '  C. s13^2 observed, s23^2 and delta pinned:  '
    for s23 in (0.47, 0.56):
        for dd in ((0, 180) if not cpx else (0, 90, 150, 180)):
            c, x = best(build, n, {'s23': s23, 'delta': np.radians(dd)}, NST); line += f'  ({s23:.2f},{dd:3d}): {c:8.2f}'
    print(line)
    sys.stdout.flush()
