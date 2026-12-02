# Q3 (19 Nov 2026): NULL TEST for V2c. How often does the 9-parameter family fit ten "observables" that are NOT the data?
# Fake data sets: each mass multiplied by a random factor log-uniform in [1/3, 3] (independently), each mixing modulus
# by a factor log-uniform in [1/2, 2], and J = s |V_us||V_cb||V_ub| with s uniform in (0.05, 1) (the data have s = 0.906).
# Same tolerances as the real fit. For each fake set: multi-start least squares (NST starts, ten best polished), chi^2_min.
# The real data are run through the same code as fake set number 0 of seed 0 (control).
# PRE-REGISTERED before the first run: more than 30 per cent of fake sets have chi^2_min < 1 (i.e. the one "prediction" of
# V2c would pass at one sigma for a third of random worlds), so the M_Z fit is not evidence. Less than 5 per cent would
# contradict me and make V2c interesting.
# Run: py -3.11 q3_v2c_null.py SEED NFAKE NST > null/null_SEED.txt
import sys, numpy as np
from scipy.optimize import least_squares
from q3_engine import sets, rel, obs, EPS
def Tm(a0, a1, a2, c): return np.array([[a2, a1, c], [a1, a0, 0], [c, 0, 0]], dtype=complex)
def build(x):
    r = EPS * np.sinh(x[:8]); return Tm(r[0], r[1], r[2], r[3]), Tm(r[4], r[5], r[6], r[7] * np.exp(1j * x[8]))
SIG = np.concatenate([rel['m'], rel['V'], [rel['J']]])
def resid(x, tg):
    m, V, J = obs(*build(x)); o = np.concatenate([np.maximum(m, 1e-300), np.maximum(V, 1e-300)])
    r = np.append(np.log(o / tg[:9]) / SIG[:9], (abs(J) - tg[9]) / (SIG[9] * tg[9])); r[~np.isfinite(r)] = 1e6; return np.clip(r, -1e6, 1e6)
LB = np.array([-18.5] * 8 + [-np.inf]); UB = np.array([18.5] * 8 + [np.inf])
def fit(tg, rng, nst):
    mu, md = tg[:3], tg[3:6]; pool = []
    h0 = np.array([(mu[0] * mu[1] * mu[2]) ** (1 / 3), np.sqrt(mu[1] * mu[2]), mu[2], (mu[0] * mu[1] * mu[2]) ** (1 / 3),
                   (md[0] * md[1] * md[2]) ** (1 / 3), np.sqrt(md[1] * md[2]), md[2], (md[0] * md[1] * md[2]) ** (1 / 3)])
    for t in range(nst):
        x = np.concatenate([rng.uniform(-18.5, 18.5, 8), rng.uniform(0, 2 * np.pi, 1)])
        if t % 2 == 0: x[:8] = np.arcsinh(h0 * np.exp(rng.normal(scale=1.5, size=8)) * rng.choice([-1, 1], size=8) / EPS)
        try: s = least_squares(resid, x, args=(tg,), bounds=(LB, UB), method='trf', x_scale='jac', xtol=1e-10, ftol=1e-10, gtol=1e-10, max_nfev=300)
        except Exception: continue
        pool.append((2 * s.cost, s.x))
        if 2 * s.cost < 1e-4: break
    pool.sort(key=lambda p: p[0]); best = pool[0][0]
    for c0, x0 in pool[:6]:
        s = least_squares(resid, x0, args=(tg,), bounds=(LB, UB), method='trf', x_scale='jac', xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=3000)
        best = min(best, 2 * s.cost)
    return best
seed, nfake, nst = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(1000 + seed)
d = sets['M_Z']; real = np.concatenate([d['m'], d['V'], [d['J']]])
if seed == 0: print(f'REAL {fit(real, rng, nst):.4f}', flush=True)
for k in range(nfake):
    tg = real.copy(); tg[:6] *= np.exp(rng.uniform(-np.log(3), np.log(3), 6)); tg[6:9] *= np.exp(rng.uniform(-np.log(2), np.log(2), 3))
    s = rng.uniform(0.05, 1.0); tg[9] = s * tg[6] * tg[7] * tg[8]
    print(f'FAKE {fit(tg, rng, nst):.4f}  factors {np.round(tg[:9] / real[:9], 2)}  s = {s:.2f}', flush=True)
