"""Referee check 1c: a search that does not rely on finding a narrow valley when it is shallow.
The scalar part of the flow lowers V at every field point towards the infrared (16 pi^2 dV/dx = -1/2 tr V''^2 <= 0),
so a direction that is negative at x is negative, and deeper, at every later x. Find the local minima of V on the
sphere LATE (at several multiples of the reference point, where valleys are deep and wide: 256 starts, descent, then
L-BFGS), then follow each minimum BACK in x by local re-minimisation, down to 0.98 x_ref. Reports, at each x, the
lowest value, its label, V(D5), and how many distinct tracked minima are negative.
Usage: python ref_track.py <W> <isig> <i> [R]     (x_ref = the recorded x_exit of Part C at that R)"""
import sys, json, time, math, re
sys.dont_write_bytecode = True
import numpy as np
from ref_common import Ref, verdict_starts, partC_rows, HERE, FastV2
from scipy.optimize import minimize
sys.stdout.reconfigure(encoding='utf-8')
W = sys.argv[1]; isig = int(sys.argv[2]); i = int(sys.argv[3]); R = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
u = Ref(); rng = np.random.default_rng(777 + 100 * isig + i)
starts, _ = verdict_starts(W, isig)
r = [q for q in partC_rows() if q['W'] == W and q['isig'] == isig and q['R'] == R and q['i'] == i][0]; xe = r['x_exit']
Lc = 1e16; su = u.gauge_yukawa(Lc); L = math.log(Lc / 4.518e13)
sol = u.flow_full(R * starts[i], Lc, su, xmax=min(L, 40 * xe)); xend = float(sol.t[-1])
print(f'{W}/{isig} #{i} R {R:g}: recorded {r["label"]} {r["sig"]} at x_exit {xe:.6g}; trajectory integrated to {xend / xe:.3f} x_exit', flush=True)
def lb(c, x0):
    fv = FastV2(u.w, c)
    def obj(p):
        rr = np.sqrt(p @ p); q = p / rr
        v, gr = fv.val_grad(q[None, :]); v = v[0]; gr = gr[0]
        gp = (gr - (gr @ q) * q) / rr
        return v + (rr * rr - 1)**2, gp + 4 * (rr * rr - 1) * p
    res = minimize(obj, x0 / np.linalg.norm(x0), jac=True, method='L-BFGS-B', options=dict(maxiter=6000, gtol=1e-9, ftol=1e-14))
    q = res.x / np.linalg.norm(res.x); return float(fv.val_grad(q[None, :])[0][0]), q
facs = [f for f in (3.0, 2.0, 1.5, 1.2, 1.1, 1.05, 1.02, 1.002, 0.98) if f * xe < 0.97 * xend]
tracked = []; out = []; t0 = time.time()
for k, fac in enumerate(facs):
    c = u.norm_c(sol.sol(fac * xe))
    cand = [x for _, x, _ in tracked]
    if k < 2:                                        # fresh multistart at the two latest points
        S = np.vstack([u.lib_starts(c, 24), u.spS, rng.normal(size=(221, u.n))])
        fv = FastV2(u.w, c); X = S / np.linalg.norm(S, axis=1, keepdims=True); eta = np.full(len(X), 0.05); f, g = fv.val_grad(X)
        for it in range(300):
            rg = g - np.sum(g * X, axis=1, keepdims=True) * X; Y = X - eta[:, None] * rg; Y /= np.linalg.norm(Y, axis=1, keepdims=True)
            fy, gy = fv.val_grad(Y); ok = fy <= f; X[ok] = Y[ok]; f[ok] = fy[ok]; g[ok] = gy[ok]
            eta[ok] = np.minimum(eta[ok] * 1.3, 2.0); eta[~ok] *= 0.5
        # distinct end points by value (rounded), lowest 16
        order = np.argsort(f); seen = [];
        for j in order:
            if all(abs(f[j] - s) > 1e-3 * max(1.0, abs(s)) for s in seen):
                seen.append(f[j]); cand.append(X[j])
            if len(seen) >= 16:
                break
    cand += list(u.lib_starts(c, 6)) + [u.spS[0], u.spS[1]]
    mins = []
    for x0 in cand:
        v, q = lb(c, x0)
        lab, sig, _ = u.label(q)
        if all(not (abs(v - m[0]) < 1e-7 * max(1.0, abs(v)) and sig == m[2]) for m in mins):
            mins.append((v, q, sig, lab))
    mins.sort(key=lambda m: m[0])
    tracked = [(m[0], m[1], m[2]) for m in mins[:14]]
    vD5 = float(min(u.LibI[0] @ c, u.LibI[1] @ c))
    neg = [(round(m[0], 6), m[3], m[2]) for m in mins if m[0] < -1e-6]
    out.append(dict(fac=fac, minV=mins[0][0], label=mins[0][3], sig=mins[0][2], VD5=vD5, n_tracked=len(mins), negatives=neg[:8],
                    lowest5=[(round(m[0], 6), m[3], m[2]) for m in mins[:5]]))
    print(f'  x = {fac} x_exit: lowest {mins[0][0]:.4e} {mins[0][3]} {mins[0][2]} | V(D5) {vD5:.4e} | tracked minima {len(mins)}, negative {len(neg)}: {neg[:5]} | lowest five {[(round(m[0], 5), m[2]) for m in mins[:5]]} | sec {time.time() - t0:.0f}', flush=True)
json.dump(out, open(HERE / f'ref_track_{W}_{isig}_{i}_R{R:g}.json', 'w'))
last = out[-1]; first_neg = [o for o in out if o['minV'] < -1e-6]
print(f'TRACK-SUMMARY {W}/{isig} #{i}: at 0.98 x_exit lowest tracked value {last["minV"]:.3e} ({last["label"]} {last["sig"]}); at 1.002 x_exit ' +
      ', '.join(f'{o["minV"]:.3e} {o["label"]} {o["sig"]}' for o in out if o['fac'] == 1.002))
