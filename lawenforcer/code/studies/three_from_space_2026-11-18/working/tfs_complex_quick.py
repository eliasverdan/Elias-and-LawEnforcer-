# Scoping TFS part 5, 19 Nov 2026 (side session). The ring texture with COMPLEX parameters, quark sector.
#   Y_f = [[y2, y1, y0], [y1, y0, 0], [y0, 0, 0]],  f = u, d,  y's complex.
# Physical parameters: 6 magnitudes + 3 phases = 9 (an overall phase per sector and the common grading phase
# diag(1, e^{ib}, e^{2ib}) are removed). Observables: 6 masses, |V_us|, |V_cb|, |V_ub|, Jarlskog J = 10. One prediction.
# PREDICTION written before the first run: no strong expectation; from the real case (V_cb, V_ub too large by 3-4)
# I expect a phase can lower V_cb by cancellation but not both; I guess chi^2 > 10. Left-handed rotations from Y Y^dagger.
# Inputs quoted from memory of standard tables, NOT re-read. Run: py -3.11 tfs_complex.py > tfs_complex_output.txt
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(7)
sets = {
 'M_Z':     dict(m=[1.27e-3, 0.619, 171.7, 2.9e-3, 0.055, 2.89], V=[0.2250, 0.0411, 0.00370], J=3.1e-5),
 '2e16GeV': dict(m=[0.48e-3, 0.235, 74.0, 1.14e-3, 0.022, 1.0], V=[0.2250, 0.0360, 0.00325], J=2.4e-5),
}
relerr = dict(m=[0.30, 0.05, 0.03, 0.15, 0.10, 0.03], V=[0.01, 0.04, 0.08], J=0.08)
def tex(y2, y1, y0): return np.array([[y2, y1, y0], [y1, y0, 0], [y0, 0, 0]], dtype=complex)
def diag(Y):
    w, U = np.linalg.eigh(Y @ Y.conj().T); return np.sqrt(np.abs(w)), U          # ascending
def observables(x):
    a = np.exp(x[:6]); ph = x[6:9]
    Yu = tex(a[0], a[1], a[2] * np.exp(1j * ph[0])); Yd = tex(a[3], a[4] * np.exp(1j * ph[1]), a[5] * np.exp(1j * ph[2]))
    mu, Uu = diag(Yu); md, Ud = diag(Yd); V = Uu.conj().T @ Ud
    J = np.imag(V[0, 1] * V[1, 2] * np.conj(V[0, 2]) * np.conj(V[1, 1]))
    return np.concatenate([mu, md]), np.abs([V[0, 1], V[1, 2], V[0, 2]]), J
def chi2(x, d, parts=False):
    m, V, J = observables(x)
    t = [(np.log(m / np.array(d['m'])) / np.array(relerr['m'])) ** 2, (np.log(V / np.array(d['V'])) / np.array(relerr['V'])) ** 2,
         np.array([((abs(J) - d['J']) / (relerr['J'] * d['J'])) ** 2])]
    return t if parts else sum(float(s.sum()) for s in t)
for name, d in sets.items():
    best = None
    for trial in range(40):
        mu, md = d['m'][:3], d['m'][3:]
        x0 = np.concatenate([np.log([mu[2], np.sqrt(mu[1] * mu[2]), (mu[0] * mu[1] * mu[2]) ** (1 / 3), md[2], np.sqrt(md[1] * md[2]), (md[0] * md[1] * md[2]) ** (1 / 3)]) + rng.normal(scale=0.7, size=6),
                             rng.uniform(0, 2 * np.pi, size=3)])
        r = minimize(chi2, x0, args=(d,), method='Nelder-Mead', options=dict(maxiter=2500, xatol=1e-7, fatol=1e-9))
        r = minimize(chi2, r.x, args=(d,), method='Nelder-Mead', options=dict(maxiter=2500, xatol=1e-9, fatol=1e-11))
        if best is None or r.fun < best.fun: best = r
    m, V, J = observables(best.x); parts = chi2(best.x, d, parts=True)
    print(f'inputs at {name}: best chi^2 = {best.fun:.2f} (10 observables, 9 parameters, 40 starts, quick version)')
    print('   masses fitted/observed:', np.round(m / np.array(d['m']), 3))
    print(f'   |V_us| {V[0]:.4f} ({d["V"][0]})  |V_cb| {V[1]:.4f} ({d["V"][1]})  |V_ub| {V[2]:.5f} ({d["V"][2]})  J {J:.2e} ({d["J"]:.1e})')
    print('   chi^2 parts: masses', np.round(parts[0], 2), ' mixing', np.round(parts[1], 2), ' J', np.round(parts[2], 2))
    a = np.exp(best.x[:6]); print('   |y1/y2|, |y0/y2|: up', f'{a[1] / a[0]:.3e} {a[2] / a[0]:.3e}', ' down', f'{a[4] / a[3]:.3e} {a[5] / a[3]:.3e}', ' phases', np.round(np.mod(best.x[6:9], 2 * np.pi), 3))
    # second-best distinct minima count
    # the same with J left out (9 observables, 9 parameters): can the texture reach the three moduli at all?
    def chi2noJ(x): t = chi2(x, d, parts=True); return float(t[0].sum() + t[1].sum())
    b2 = None
    for trial in range(20):
        x0 = best.x + rng.normal(scale=0.5, size=9)
        r = minimize(chi2noJ, x0, method='Nelder-Mead', options=dict(maxiter=3000, xatol=1e-9, fatol=1e-11))
        if b2 is None or r.fun < b2.fun: b2 = r
    m, V, J = observables(b2.x); print(f'   without J: chi^2 = {b2.fun:.3f}; then J = {J:.2e} (observed {d["J"]:.1e})')
