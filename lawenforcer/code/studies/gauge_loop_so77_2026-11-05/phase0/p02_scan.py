"""P0.2 part 2: multi-start maxima of tr M^4 over t = gR^2/g4^2 (g4 = 1), decuplet and Sym^2(C^8).
Also an adversarial search: maximise trM4(H) - trM4(D5) directly is the same; we record the best competitor."""
import sys, json, time
import numpy as np
from scipy.optimize import minimize
sys.stdout.reconfigure(encoding='utf-8')
from pscore import *

rng = np.random.default_rng(7)
B10 = sym_basis('10'); Ball = sym_basis('all')
toH10, tophi10, t10 = real_rep(B10)
toHall, tophiall, tall = real_rep(Ball)

def run(t, n, g4, gR, nstart):
    def obj(p):
        r = np.sqrt(p @ p); q = p / r
        f, gr = trM4_real_grad(q, t, g4, gR)
        gp = (gr - (gr @ q) * q) / r
        return -f + (r * r - 1.0)**2, -gp + 4.0 * (r * r - 1.0) * p
    best = []
    for k in range(nstart):
        s = rng.normal(size=n); s /= np.linalg.norm(s)
        res = minimize(obj, s, jac=True, method='L-BFGS-B', options=dict(maxiter=8000, gtol=1e-13, ftol=1e-16))
        q = res.x / np.linalg.norm(res.x)
        best.append((4.0 * trM4_real(q, t, g4, gR)[0], q))
    best.sort(key=lambda z: -z[0])
    return best

tgrid = [0.02, 0.1, 0.3, 0.5, 0.7, 0.732, 0.8, 1.0, 1.3, 2.0, 3.0, 4.0, 5.0, 5.5, 5.9, 6.1, 7.0, 10.0]
out = []
for space, (t, toH, n) in {'decuplet': (t10, toH10, 60), 'Sym2(C8)': (tall, toHall, 72)}.items():
    for tt in tgrid:
        g4, gR = 1.0, np.sqrt(tt)
        t0 = time.time()
        best = run(t, n, g4, gR, 120)
        vmax, q = best[0]
        H = toH(q); H /= np.linalg.norm(H)
        tv = takagi_values(H); rank = int((tv > 1e-6 * tv.max()).sum())
        d5 = 15 + 12 * tt + 6 * tt * tt; sinv = 15 + 8 * tt * tt
        # second-best distinct value (to see the competitor landscape)
        vals = np.array([b[0] for b in best])
        distinct = sorted(set(np.round(vals, 6)), reverse=True)[:4]
        rec = dict(space=space, t=tt, max=vmax, D5=d5, Sinv=sinv, max_minus_D5=vmax - d5, rank=rank,
                   sextet2=float(np.linalg.norm(P6(H))**2), stab=stabiliser_dim(H), top_values=distinct,
                   frac_at_max=float(np.mean(np.abs(vals - vmax) < 1e-7)), sec=round(time.time() - t0, 1))
        out.append(rec)
        print(f"{space:9s} t={tt:6.3f}: max {vmax:.8f}  D5 {d5:.8f}  S-inv {sinv:.8f}  max-D5 {vmax-d5:+.2e}  "
              f"rank {rank} sextet {rec['sextet2']:.1e} stab {rec['stab']}  top values {distinct}  "
              f"({rec['frac_at_max']*100:.0f}% of starts)", flush=True)
json.dump(out, open('p02_scan_output.json', 'w'), indent=1)
print('written p02_scan_output.json')
