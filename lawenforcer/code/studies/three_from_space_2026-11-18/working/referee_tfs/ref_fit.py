# Referee check of sections 8B and 9: the ring texture Y = [[y2,y1,y0],[y1,y0,0],[y0,0,0]].
# Independent code. (1) real texture, all signs; (2) complex texture, 9 parameters, 10 observables, with
# scipy least_squares from many wide random starts, and differential_evolution; (3) the same with J dropped;
# (4) the same with the up-quark mass dropped (what does the texture predict for m_u?); (5) analytic estimate.
import sys, itertools, numpy as np
from scipy.optimize import least_squares, differential_evolution
NST = int(sys.argv[1]) if len(sys.argv) > 1 else 600
sets = {
 'M_Z':     dict(m=[1.27e-3, 0.619, 171.7, 2.9e-3, 0.055, 2.89], V=[0.2250, 0.0411, 0.00370], J=3.1e-5),
 '2e16GeV': dict(m=[0.48e-3, 0.235, 74.0, 1.14e-3, 0.022, 1.0], V=[0.2250, 0.0360, 0.00325], J=2.4e-5),
}
rel = dict(m=np.array([0.30, 0.05, 0.03, 0.15, 0.10, 0.03]), V=np.array([0.01, 0.04, 0.08]), J=0.08)
def tex(y2, y1, y0): return np.array([[y2, y1, y0], [y1, y0, 0], [y0, 0, 0]], dtype=complex)
def obs(x):
    a = np.exp(x[:6]); ph = x[6:9]
    Yu = tex(a[0], a[1], a[2] * np.exp(1j * ph[0])); Yd = tex(a[3], a[4] * np.exp(1j * ph[1]), a[5] * np.exp(1j * ph[2]))
    # mass term  psibar_L Y psi_R :  Y = U_L diag U_R^dagger, so U_L diagonalises Y Y^dagger; V_CKM = U_uL^dagger U_dL
    su, Uu = np.linalg.eigh(Yu @ Yu.conj().T); sd, Ud = np.linalg.eigh(Yd @ Yd.conj().T)
    V = Uu.conj().T @ Ud
    J = np.imag(V[0, 1] * V[1, 2] * np.conj(V[0, 2]) * np.conj(V[1, 1]))
    return np.sqrt(np.abs(np.concatenate([su, sd]))), np.abs([V[0, 1], V[1, 2], V[0, 2]]), J, V
def resid(x, d, useJ=True, use_mu=True):
    m, V, J, _ = obs(x)
    r = list(np.log(m / np.array(d['m'])) / rel['m']) + list(np.log(V / np.array(d['V'])) / rel['V'])
    if not use_mu: r = r[1:]
    if useJ: r.append((abs(J) - d['J']) / (rel['J'] * d['J']))
    return np.array(r)
def run(d, nst, seed, **kw):
    rng = np.random.default_rng(seed); best = None; vals = []
    lo = np.log(min(d['m'])) - 3; hi = np.log(max(d['m'])) + 1
    for t in range(nst):
        x0 = np.concatenate([rng.uniform(lo, hi, size=6), rng.uniform(0, 2 * np.pi, size=3)])
        if t % 2 == 0:      # half the starts hierarchical, as in the note; half fully random
            mu, md = d['m'][:3], d['m'][3:]
            x0[:6] = np.log([mu[2], np.sqrt(mu[1] * mu[2]), (mu[0] * mu[1] * mu[2]) ** (1 / 3), md[2], np.sqrt(md[1] * md[2]), (md[0] * md[1] * md[2]) ** (1 / 3)]) + rng.normal(scale=1.0, size=6)
        try:
            r = least_squares(resid, x0, args=(d,), kwargs=kw, method='trf', x_scale='jac', xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=4000)
        except Exception as e:
            continue
        c = 2 * r.cost; vals.append(c)
        if best is None or c < best[0]: best = (c, r.x)
    return best, np.sort(vals)
def report(tag, d, best, vals):
    c, x = best; m, V, J, _ = obs(x)
    print(f'  [{tag}] best chi^2 = {c:.3f};  five lowest over starts: {np.round(vals[:5], 3)};  starts within 1% of best: {(vals < 1.01 * c + 1e-6).sum()} of {len(vals)}')
    print('      masses fitted/observed (u c t d s b):', np.round(m / np.array(d['m']), 3))
    print(f'      |V_us| {V[0]:.4f}  |V_cb| {V[1]:.4f}  |V_ub| {V[2]:.5f}  J {J:.2e}   targets {d["V"]} {d["J"]:.1e}')
    a = np.exp(x[:6]); print(f'      |y1/y2|,|y0/y2| up {a[1] / a[0]:.3e} {a[2] / a[0]:.3e}  down {a[4] / a[3]:.3e} {a[5] / a[3]:.3e}  phases {np.round(np.mod(x[6:9], 2 * np.pi), 3)}')
print('1. Real texture: independent rerun (masses fixed exactly, all signs)')
def real_solutions(m):
    out = []
    for s in itertools.product([1, -1], repeat=3):
        lam = np.array(s) * np.array(m); e1 = lam.sum(); e2 = lam[0] * lam[1] + lam[0] * lam[2] + lam[1] * lam[2]; e3 = lam.prod()
        y0 = -np.cbrt(e3); y2 = e1 - y0; q = y0 * y2 - y0 ** 2 - e2
        if q < 0: continue
        for sg in (1, -1):
            Y = np.array([[y2, sg * np.sqrt(q), y0], [sg * np.sqrt(q), y0, 0], [y0, 0, 0]]); w, U = np.linalg.eigh(Y); o = np.argsort(abs(w))
            assert np.allclose(abs(w)[o], m, rtol=1e-6); out.append(U[:, o])
    return out
for name, d in sets.items():
    res = []
    for Uu in real_solutions(d['m'][:3]):
        for Ud in real_solutions(d['m'][3:]):
            V = abs(Uu.T @ Ud); res.append((sum(abs(np.log(np.array([V[0, 1], V[1, 2], V[0, 2]]) / np.array(d['V'])))), V[0, 1], V[1, 2], V[0, 2]))
    res.sort(); print(f'  {name}: best (log-distance) |V_us| {res[0][1]:.4f} |V_cb| {res[0][2]:.4f} |V_ub| {res[0][3]:.4f};  smallest |V_ub| over all sign choices: {min(r[3] for r in res):.4f}; smallest |V_cb|: {min(r[2] for r in res):.4f}')
print('2. Analytic estimate (hierarchical limit): delta = |y0/y2| = (m1 m2 / m3^2)^(1/3) is fixed by the masses of a sector;')
for name, d in sets.items():
    mu, md = d['m'][:3], d['m'][3:]
    du = (mu[0] * mu[1] / mu[2] ** 2) ** (1 / 3); dd = (md[0] * md[1] / md[2] ** 2) ** (1 / 3)
    print(f'  {name}: delta_u = {du:.4f}, delta_d = {dd:.4f}; leading |V_ub| ~ |delta_d - e^(i phi) delta_u| >= {dd - du:.4f}  (observed {d["V"][2]}); to cancel one needs delta_u ~ delta_d, i.e. m_u larger by ~ {(dd / du) ** 3:.0f} (full cancellation), or higher-order terms')
print(f'3. Complex texture, least_squares (trf), {NST} wide random starts per case')
for name, d in sets.items():
    print(f' inputs at {name}')
    b, v = run(d, NST, 11); report('10 observables', d, b, v)
    b2, v2 = run(d, NST, 12, useJ=False); report('J dropped (9 obs, 9 par)', d, b2, v2)
    b3, v3 = run(d, NST, 13, use_mu=False); report('m_u dropped (9 obs, 9 par)', d, b3, v3)
    b4, v4 = run(d, NST // 2, 14, use_mu=False, useJ=False); report('m_u and J dropped (8 obs, 9 par)', d, b4, v4)
    # differential evolution as a global cross-check on the full chi^2
    mu, md = d['m'][:3], d['m'][3:]
    bounds = [(np.log(min(d['m'])) - 3, np.log(max(d['m'])) + 1)] * 6 + [(0, 2 * np.pi)] * 3
    for seed in (1, 2, 3):
        r = differential_evolution(lambda x: float((resid(x, d) ** 2).sum()), bounds, seed=seed, popsize=40, maxiter=3000, tol=1e-10, polish=True)
        print(f'  [differential_evolution seed {seed}] chi^2 = {r.fun:.3f}')
