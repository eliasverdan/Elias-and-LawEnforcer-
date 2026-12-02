# 19 Nov 2026, main session. The complex ring texture in the lepton sector with the CP phase included
# (author: "run the NuFIT 6.1 check and the complex fit with delta"; this script is the second half).
# Run: py -3.11 tfs_leptons_delta.py > tfs_leptons_delta_output.txt
#
# Question: with complex parameters, does the texture still relate delta to the angles, or is delta free?
# Method: pin (delta, s23^2) on a grid and minimise chi^2 of the other five observables (two charged mass ratios,
# r, s12^2, s13^2). chi^2_min = 0 everywhere means the complex texture predicts neither delta nor the octant.
# Inputs: NuFIT 6.0, normal ordering, with SK-atm, as read at source by the referee (REFEREE_LEP.txt section 2):
# s12^2 0.308 +- 0.0115, s13^2 0.02215 +- 0.00057, dm21 7.49e-5, dm31 2.513e-3. Charged masses at M_Z from memory.
# The sign convention of delta is not fixed by the texture (conjugating all parameters flips it), so the profile is
# symmetric under delta -> -delta by construction; only 0..180 is scanned.
#
# PREDICTION, written before the first run: chi^2_min is zero (below 0.1) over the whole grid, i.e. the complex texture
# does not predict delta or the octant; what remains predicted is the mass scale (m_1, m_bb), which moves with delta.
import numpy as np
from scipy.optimize import least_squares
rng = np.random.default_rng(1119)
def T(a): return np.array([[a[2], a[1], a[0]], [a[1], a[0], 0], [a[0], 0, 0]], dtype=complex)
ME = np.array([0.4866, 102.72, 1746.2]); R = 7.49e-5 / 2.513e-3
def obs(x):
    a = x[:3] * np.exp(1j * x[6:9]); c = x[3:6] * np.exp(1j * x[9:12])
    Me, Mn = T(a), T(c)
    we, We = np.linalg.eigh(Me @ Me.conj().T); wn, Wn = np.linalg.eigh(Mn @ Mn.conj().T)
    me = np.sqrt(np.abs(we)); mn = np.sqrt(np.abs(wn))
    U = We.T @ Wn.conj(); A = np.abs(U)**2
    s13 = A[0, 2]; s12 = A[0, 1] / (1 - s13); s23 = A[1, 2] / (1 - s13)
    J = np.imag(U[1, 2] * np.conj(U[0, 2]) * U[0, 1] * np.conj(U[1, 1]))
    den = np.sqrt(max(s12 * (1 - s12) * s23 * (1 - s23) * s13, 1e-300))
    sd = J / (den * (1 - s13)); cd = (A[1, 0] - s12 * (1 - s23) - (1 - s12) * s23 * s13) / (2 * den)
    r = (mn[1]**2 - mn[0]**2) / (mn[2]**2 - mn[0]**2)
    sc = np.sqrt(2.513e-3 / (mn[2]**2 - mn[0]**2)); mfl = We.conj().T @ (Mn * sc) @ We.conj()
    return me, mn * sc, r, s12, s13, s23, sd, cd, abs(mfl[0, 0])
def resid(x, d, t23):
    me, mn, r, s12, s13, s23, sd, cd, mbb = obs(x)
    return np.array([np.log(me[0] / me[1] / (ME[0] / ME[1])) / 0.01, np.log(me[1] / me[2] / (ME[1] / ME[2])) / 0.01,
                     np.log(abs(r) / R) / 0.027, (s12 - 0.308) / 0.0115, (s13 - 0.02215) / 0.00057,
                     (s23 - t23) / 0.002, (sd - np.sin(d)) / 0.02, (cd - np.cos(d)) / 0.02])
x_real = np.array([0.0263, 0.1905, 1.0, 0.3245, 0.7279, 1.0, np.pi, 0, 0, 0, np.pi, 0])   # the real solution
print('at the real solution: s12^2 %.4f s13^2 %.5f s23^2 %.4f sin(delta) %.3f cos(delta) %.3f' % obs(x_real)[3:8])
print('\nchi^2_min of (two mass ratios, r, s12^2, s13^2) with delta and s23^2 pinned; then m_1 and m_bb in meV')
print('delta  ' + ''.join(f'  s23^2={t:.2f}            ' for t in (0.44, 0.47, 0.50, 0.56)))
worst = 0.0
for ddeg in range(0, 181, 20):
    line = f'{ddeg:5d}  '
    for t23 in (0.44, 0.47, 0.50, 0.56):
        best = None
        for k in range(40):
            if k < 10: x0 = x_real * (1 + 0.2 * rng.normal(size=12)) + np.concatenate([np.zeros(6), 0.5 * rng.normal(size=6)])
            else: x0 = np.concatenate([10 ** rng.uniform(-3, 0, 6), rng.uniform(0, 2 * np.pi, 6)])
            try: s = least_squares(resid, x0, args=(np.radians(ddeg), t23), x_scale='jac', max_nfev=400)
            except Exception: continue
            chi = float(np.sum(s.fun**2))
            if best is None or chi < best[0]: best = (chi, s.x)
        o = obs(best[1]); worst = max(worst, best[0])
        line += f'  {best[0]:7.2f} m1 {o[1][0]*1e3:5.2f} mbb {o[8]*1e3:5.2f}'
    print(line)
print('\nlargest chi^2_min on the grid: %.2f' % worst)
