"""Second referee, rc6d2: where "D5 global at every x" (K11 with chi's scalar loops, s = 1) fails.

rc6d reports some s = 1 parameter sets as "D5 at x = 1 already" with a competitor found at smaller x: the x-dependence
is non-monotone (the tree penalty is linear in x, the scalar-loop advantage quadratic). Here: the D5-global flag on a
fine x grid, the competitor, and the window where D5 is not the global minimum.
"""
import sys
import numpy as np
from scipy.optimize import minimize
import rc6_common as C

NRAND = int(sys.argv[1]) if len(sys.argv) > 1 else 40
rng = np.random.default_rng(5151)
mR = 4.43e13
LK = C.locked_rank2()


def make(x, g2=0.5, fg=1.0, nf=3, s=1, Ms=5e17, log="full"):
    L = 2 * np.log(Ms / mR)
    if log == "full":
        return C.Indicator(x, g2=g2, fg=fg, nf=nf, s=s, L=L)
    dm2 = nf * (fg ** 2 * g2) / (8 * np.pi ** 2)
    tH = min(max(np.log(np.sqrt(max(x, 1e-12)) / dm2), 0.0), L)
    if log == "light":
        return C.Indicator(x, g2=g2, fg=fg, nf=nf, s=s, L=L - tH)
    return C.Indicator(x, g2=g2, fg=fg, nf=nf, s=s, L=L, tH=tH, sH=s)


def gmin(ind):
    f = C.fixed_norm(ind.value_grad)
    starts = []
    for p in list(C.ORB.values()) + [LK]:
        starts.append(p.copy())
        for sc in (0.05, 0.3):
            q = p + sc * C.random_psi(rng)
            starts.append(q / np.linalg.norm(q))
    starts += [C.random_psi(rng) for _ in range(NRAND)]
    best = (np.inf, None)
    for s0 in starts:
        r = minimize(f, s0, jac=True, method="L-BFGS-B", options={"maxiter": 4000, "gtol": 1e-10, "ftol": 1e-15})
        if r.fun < best[0]:
            best = (r.fun, r.x / np.linalg.norm(r.x))
    return best


def name_of(psi):
    t = C.table(psi)
    if t["VD"] > 1.25 - 1e-6:
        return "D5"
    for n, q in list(C.ORB.items()) + [("LK", LK)]:
        tq = C.table(q)
        if all(abs(t[k] - tq[k]) < 1e-5 for k in ("VD", "TV", "SF", "TS")):
            return n
    return f"other(V_D {t['VD']:.3f})"


XS = np.round(np.arange(1.0, -0.001, -0.05), 3)
CASES = [("g2 0.3", dict(g2=0.3)), ("g2 0.35", dict(g2=0.35)), ("g2 0.4", dict(g2=0.4)),
         ("f/g 2.0, n_f 3", dict(fg=2.0)), ("f/g 2.4, n_f 3", dict(fg=2.4)),
         ("f/g 2.0, n_f 1", dict(fg=2.0, nf=1)), ("f/g 2.828, n_f 1", dict(fg=2.828, nf=1)),
         ("M_s 1e17", dict(Ms=1e17)), ("light-mode running only", dict(log="light")),
         ("light only, g2 0.4", dict(log="light", g2=0.4)), ("two-stage (full Hessian above M_H)", dict(log="2stage")),
         ("two-stage, g2 0.3", dict(log="2stage", g2=0.3)), ("record 3 fam f/g 1.633, light only", dict(log="light", fg=1.633))]
print(f"rc6d2  s = 1: D5-global flag on x = 1.00, 0.95, ..., 0.00 ('+' D5 global, letter = competitor: "
      f"L = LK, R = KB-real, K = KB, C = CB, 2 = rank-2, o = other)")
code = {"LK": "L", "KB-real": "R", "KB": "K", "CB": "C", "rank-2": "2", "rank-2-real": "r"}
for lab, kw in CASES:
    flags, comps = [], set()
    for x in XS:
        ind = make(x, s=1, **kw)
        val, psi = gmin(ind)
        if ind(C.ORB["D5"]) <= val + 1e-9:
            flags.append("+")
        else:
            n = name_of(psi)
            comps.add(n)
            flags.append(code.get(n, "o"))
    bad = [x for x, fl in zip(XS, flags) if fl != "+"]
    win = f"not D5 for x in [{min(bad):.2f}, {max(bad):.2f}]" if bad else "D5 at every x"
    print(f"  {lab:38s} {''.join(flags)}   {win}; competitors {sorted(comps) if comps else '-'}", flush=True)
print("\nrc6d2 DONE")
