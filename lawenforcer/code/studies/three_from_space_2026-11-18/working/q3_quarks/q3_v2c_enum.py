# Q3 (19 Nov 2026): V2c, enumeration by a closed-form solve of each sector (independent of the least-squares engine).
#   M = [[a2, a1, c], [a1, a0, 0], [c, 0, 0]] real, signed eigenvalues lam:  e1 = a2 + a0,  e2 = a2 a0 - a1^2 - c^2,  e3 = -a0 c^2.
#   With t = a0 free:  a2 = e1 - t,  c^2 = -e3 / t,  a1^2 = (e1 - t) t + e3 / t - e2   (need c^2 > 0, a1^2 >= 0).
#   So each sector with its masses held exactly is a ONE-parameter family (t) times sign patterns; the mixing is
#   V = O_u^T diag(1, sigma, e^{i gamma}) O_d, and (t_u, t_d, gamma) are fixed by |V_us|, |V_cb|, |V_ub|. J is then PREDICTED.
# PRE-REGISTERED before the first run of this script (after q3_v2c.py had shown chi^2 = 0.0094 and several minima):
#   E1. there are many discrete solutions (I guess 10 to 40) and their predicted |J| spread over more than a factor 10,
#       so that hitting J within 8 per cent by one of them is not rare (I guess a chance above 10 per cent).
#   E2. the propagated error on the best solution's J from the input tolerances is larger than 8 per cent.
# Run: py -3.11 q3_v2c_enum.py SCALE > q3_v2c_enum_SCALE.txt
import sys, itertools, numpy as np
from scipy.optimize import least_squares
from q3_engine import sets, rel
scale = sys.argv[1] if len(sys.argv) > 1 else 'M_Z'; d = sets[scale]
PATS = [(1, 1, 1), (-1, 1, 1), (1, -1, 1), (-1, -1, 1)]            # signs of (m1, m2, m3) up to an overall sign
def sector(m, pat, t):
    lam = np.array(pat) * np.array(m); e1 = lam.sum(); e2 = lam[0] * lam[1] + lam[0] * lam[2] + lam[1] * lam[2]; e3 = lam.prod()
    c2 = -e3 / t; a2 = e1 - t; q = a2 * t - c2 - e2
    return a2, q, c2
def trange(m, pat):        # allowed t (a1^2 >= 0, c^2 > 0): scan in log|t| with the sign fixed by e3
    lam = np.array(pat) * np.array(m); sg = -np.sign(lam.prod()); ts = sg * np.exp(np.linspace(np.log(1e-9 * m[2]), np.log(3 * m[2]), 4000))
    ok = np.array([sector(m, pat, t)[1] >= 0 for t in ts]); return ts[ok]
def rot(m, pat, t):
    a2, q, c2 = sector(m, pat, t)
    if q < 0 or c2 <= 0: return None
    M = np.array([[a2, np.sqrt(q), np.sqrt(c2)], [np.sqrt(q), t, 0], [np.sqrt(c2), 0, 0]]); w, U = np.linalg.eigh(M); o = np.argsort(abs(w)); return U[:, o]
def mix(mu, md, pu, pd, sg, x):
    Ou = rot(mu, pu, x[0]); Od = rot(md, pd, x[1])
    if Ou is None or Od is None: return None
    V = Ou.T @ np.diag([1, sg, np.exp(1j * x[2])]) @ Od
    return np.abs([V[0, 1], V[1, 2], V[0, 2]]), np.imag(V[0, 1] * V[1, 2] * np.conj(V[0, 2]) * np.conj(V[1, 1]))
def solve_all(mu, md, Vt, ngrid=7, starts=None):
    sols = []
    for pu, pd, sg in itertools.product(PATS, PATS, (1, -1)):
        tu, td = trange(mu, pu), trange(md, pd)
        if len(tu) == 0 or len(td) == 0: continue
        def res(y):
            x = [np.sign(tu[0]) * np.exp(y[0]), np.sign(td[0]) * np.exp(y[1]), y[2]]; r = mix(mu, md, pu, pd, sg, x)
            if r is None: return np.array([50.0, 50.0, 50.0])
            return np.log(np.maximum(r[0], 1e-300) / Vt)
        lu = np.log(abs(tu)); ld = np.log(abs(td))
        for i in np.linspace(0.03, 0.97, ngrid):
            for j in np.linspace(0.03, 0.97, ngrid):
                for gam in np.linspace(0, 2 * np.pi, 6, endpoint=False):
                    y0 = [np.quantile(lu, i), np.quantile(ld, j), gam + 0.1]
                    try: s = least_squares(res, y0, xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=200)
                    except Exception: continue
                    if np.max(abs(s.fun)) < 1e-9:
                        x = [np.sign(tu[0]) * np.exp(s.x[0]), np.sign(td[0]) * np.exp(s.x[1]), np.mod(s.x[2], 2 * np.pi)]
                        J = mix(mu, md, pu, pd, sg, x)[1]
                        if not any(abs(np.log(abs(J) / abs(q[0]))) < 1e-5 and q[1:4] == (pu, pd, sg) for q in sols): sols.append((J, pu, pd, sg, x))
    return sols
mu, md, Vt = d['m'][:3], d['m'][3:], np.array(d['V'])
print(f'V2c at {scale}: masses and the three moduli held exactly; J predicted (observed {d["J"]:.2e}, tolerance 8 per cent)')
sols = solve_all(mu, md, Vt); sols.sort(key=lambda q: abs(np.log(abs(q[0]) / d['J'])))
print(f'exact solutions found: {len(sols)} (J and -J related by complex conjugation are listed separately only if gamma differs)')
for J, pu, pd, sg, x in sols:
    a2, q, c2 = sector(mu, pu, x[0]); b2, qd, cd2 = sector(md, pd, x[1])
    print(f'  |J|/J_obs = {abs(J) / d["J"]:8.4f}   signs u {pu} d {pd} sigma {sg:+d};  up (a0, a1, c)/a2 = {x[0] / a2:+.3e} {np.sqrt(q) / a2:.3e} {np.sqrt(c2) / a2:.3e};'
          f'  down = {x[1] / b2:+.3e} {np.sqrt(qd) / b2:.3e} {np.sqrt(cd2) / b2:.3e};  gamma = {np.degrees(x[2]):7.2f} deg')
Js = np.array(sorted(abs(q[0]) / d['J'] for q in sols))
if len(Js):
    print('distinct |J|/J_obs:', np.round(np.unique(np.round(Js, 3)), 3))
    u = np.unique(np.round(np.log(Js), 3)); print(f'number of distinct values {len(u)}; range of ln(|J|/J_obs): {u.min():.2f} to {u.max():.2f};'
          f' within 8 per cent: {(abs(u) < 0.08).sum()}, within 16 per cent: {(abs(u) < 0.16).sum()}, within a factor 2: {(abs(u) < np.log(2)).sum()}')
    # crude chance: n values log-uniform over the observed spread, window +-8 per cent (one sigma) and +-16 (two sigma)
    span = max(u.max() - u.min(), 1.0)
    print(f'crude chance that at least one of {len(u)} values, log-uniform over a span {span:.2f}, lands within 8 / 16 per cent of a given J: '
          f'{1 - (1 - 0.16 / span) ** len(u):.2f} / {1 - (1 - 0.32 / span) ** len(u):.2f}')
    # error propagation on the closest solution: Monte Carlo over the inputs (log-normal with the tolerances), re-solving locally
    J0, pu, pd, sg, x0 = sols[0]; rng = np.random.default_rng(5); out = []; fail = 0
    for k in range(300):
        m2 = np.array(d['m']) * np.exp(rng.normal(size=6) * rel['m']); V2 = Vt * np.exp(rng.normal(size=3) * rel['V'])
        def res(y):
            r = mix(m2[:3], m2[3:], pu, pd, sg, [np.sign(x0[0]) * np.exp(y[0]), np.sign(x0[1]) * np.exp(y[1]), y[2]])
            return np.array([50.0, 50.0, 50.0]) if r is None else np.log(np.maximum(r[0], 1e-300) / V2)
        s = least_squares(res, [np.log(abs(x0[0])), np.log(abs(x0[1])), x0[2]], xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=300)
        if np.max(abs(s.fun)) < 1e-8:
            out.append(abs(mix(m2[:3], m2[3:], pu, pd, sg, [np.sign(x0[0]) * np.exp(s.x[0]), np.sign(x0[1]) * np.exp(s.x[1]), s.x[2]])[1]))
        else: fail += 1
    out = np.array(out) / d['J']
    print(f'closest solution, 300 input draws within the tolerances: exact solution continues in {len(out)}, lost in {fail};')
    if len(out) > 5: print(f'   predicted |J|/J_obs: median {np.median(out):.3f}, 16-84 per cent range [{np.quantile(out, 0.16):.3f}, {np.quantile(out, 0.84):.3f}], full range [{out.min():.3f}, {out.max():.3f}]')
