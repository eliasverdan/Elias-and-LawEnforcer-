# Q4: optimiser tuning on MODEL-GENERATED targets only (no data). Compares trf/300, trf/2000 and MINPACK lm.
import sys, time, numpy as np
from scipy.optimize import least_squares
from q4_engine import CASES, start, target, obs13, resid, lsb
name = sys.argv[1]; rng = np.random.default_rng(5); tg0 = target('2e16GeV'); build, bnd, cp, nh, lay = CASES[name]; LB, UB = lsb(name)
def rl(x, tg):
    r = resid(np.clip(x, -700, 700), tg, build, cp); return np.concatenate([r, np.zeros(max(0, len(x) - len(r)))])
for k in range(4):
    xt = start(name, tg0, rng, k % 2); o = obs13(*build(xt)[:3]); o[12] = abs(o[12])
    xs = [start(name, o, rng, int(sys.argv[2])) for t in range(60)]
    for tag in ('trf300',):
        t0 = time.time(); cs = []; nf = 0
        for x0 in xs:
            try:
                if tag == 'lm': s = least_squares(rl, x0, args=(o,), method='lm', x_scale='jac', xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=4000)
                else: s = least_squares(resid, x0, args=(o, build, cp), bounds=(LB, UB), method='trf', x_scale='jac', xtol=1e-10, ftol=1e-10, gtol=1e-10, max_nfev=300 if tag == 'trf300' else 2000)
            except Exception as e: continue
            cs.append(2 * s.cost); nf += s.nfev
        cs = np.sort(cs)
        print(f'target {k} {tag:8s}: best {cs[0]:.2e}  five lowest {np.array2string(cs[:5], precision=3)}  <0.01: {(cs < 0.01).sum()}/{len(cs)}  {time.time() - t0:.0f} s', flush=True)
    s = least_squares(rl, xt + 0.05 * rng.normal(size=len(xt)), args=(o,), method='lm', x_scale='jac', xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=4000)
    print(f'   from the true point perturbed by 0.05: {2 * s.cost:.2e}')
