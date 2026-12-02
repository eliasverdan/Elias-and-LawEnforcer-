# Referee check 3 of section 9: drop the up-quark mass (9 observables, 9 parameters). The system is then solvable
# exactly; list ALL distinct exact solutions found and the up-quark mass each one predicts.
import numpy as np
from scipy.optimize import least_squares
sets = {
 'M_Z':     dict(m=[1.27e-3, 0.619, 171.7, 2.9e-3, 0.055, 2.89], V=[0.2250, 0.0411, 0.00370], J=3.1e-5),
 '2e16GeV': dict(m=[0.48e-3, 0.235, 74.0, 1.14e-3, 0.022, 1.0], V=[0.2250, 0.0360, 0.00325], J=2.4e-5),
}
rel = dict(m=np.array([0.30, 0.05, 0.03, 0.15, 0.10, 0.03]), V=np.array([0.01, 0.04, 0.08]), J=0.08)
def tex(y2, y1, y0): return np.array([[y2, y1, y0], [y1, y0, 0], [y0, 0, 0]], dtype=complex)
def obs(x):
    x = np.clip(x, -40, 40); a = np.exp(x[:6]); ph = x[6:9]
    Yu = tex(a[0], a[1], a[2] * np.exp(1j * ph[0])); Yd = tex(a[3], a[4] * np.exp(1j * ph[1]), a[5] * np.exp(1j * ph[2]))
    su, Uu = np.linalg.eigh(Yu @ Yu.conj().T); sd, Ud = np.linalg.eigh(Yd @ Yd.conj().T); V = Uu.conj().T @ Ud
    J = np.imag(V[0, 1] * V[1, 2] * np.conj(V[0, 2]) * np.conj(V[1, 1]))
    return np.sqrt(np.abs(np.concatenate([su, sd])) + 1e-300), np.abs([V[0, 1], V[1, 2], V[0, 2]]) + 1e-300, J, V
def resid(x, d, use_mu=True):
    m, V, J, _ = obs(x)
    r = list(np.log(m / np.array(d['m'])) / rel['m']) + list(np.log(V / np.array(d['V'])) / rel['V'])
    if not use_mu: r = r[1:]
    r.append((abs(J) - d['J']) / (rel['J'] * d['J']))
    return np.array(r)
for name, d in sets.items():
    rng = np.random.default_rng(5); found = []
    mu, md = d['m'][:3], d['m'][3:]
    base = np.log([mu[2], np.sqrt(mu[1] * mu[2]), (mu[0] * mu[1] * mu[2]) ** (1 / 3), md[2], np.sqrt(md[1] * md[2]), (md[0] * md[1] * md[2]) ** (1 / 3)])
    n_ok = 0
    for t in range(160):
        x0 = np.concatenate([base + rng.normal(scale=1.2, size=6), rng.uniform(0, 2 * np.pi, size=3)])
        x0[2] += rng.uniform(-1, 4)            # let the up-sector y0 (which sets m_u) start anywhere
        try: r = least_squares(resid, x0, args=(d,), kwargs=dict(use_mu=False), method='trf', x_scale='jac', xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=3000)
        except Exception: continue
        if 2 * r.cost < 1e-8:
            n_ok += 1; m, V, J, _ = obs(r.x); found.append(m[0] / d['m'][0])
    found = np.sort(found); distinct = []
    for f in found:
        if not distinct or abs(np.log(f / distinct[-1])) > 1e-3: distinct.append(f)
    print(f'{name}: exact solutions of the 9 conditions (no m_u) in {n_ok} of 160 starts; distinct predicted m_u / observed m_u: {np.round(distinct, 2)}', flush=True)
