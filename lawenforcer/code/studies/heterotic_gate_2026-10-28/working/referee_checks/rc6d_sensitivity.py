"""Second referee, rc6d: claim 5 -- sensitivity of K11's threshold (s = 0) and of "D5 global at every x" (s = 1)
to g^2, f/g, n_f and the log L.

For each parameter set: the global minimum of the K11 indicator over the (10,1,3) sphere (reference orbits, LK, their
perturbations, and NRAND random starts; analytic gradients) on a coarse x grid, then bisection on the largest x at
which D5 becomes the global minimum (x*); |B|/|dm^2| = (1/2) sqrt(1/x* - 1).

Log options:
  "full"   L = ln(M_s^2/m_R^2), the note's;
  "light"  only the running below the heavy mode, L - t_H, t_H = ln(M_s^2/M_H^2), M_H^2 = dm^2/sqrt(x),
           dm^2 = (n_f f^2 / 8 pi^2) M_s^2 (the note's estimate with O(1) = 1);
  "2stage" full L for vectors and Majorana; scalars: the full (Delta, Delta-bar) Hessian above M_H, the light mode below
           (consistent leading log; identical to "full" when s = 0).
"""
import sys
import time
import numpy as np
from scipy.optimize import minimize
import rc6_common as C

NRAND = int(sys.argv[1]) if len(sys.argv) > 1 else 50
rng = np.random.default_rng(4242)
mR = 4.43e13
EXTRA = {"LK": C.locked_rank2()}


def make(x, g2=0.5, fg=1.0, nf=3, s=0, Ms=5e17, log="full"):
    L = 2 * np.log(Ms / mR)
    if log == "full":
        return C.Indicator(x, g2=g2, fg=fg, nf=nf, s=s, L=L)
    dm2 = nf * (fg ** 2 * g2) / (8 * np.pi ** 2)          # in units of M_s^2 (f^2 = (f/g)^2 g^2)
    tH = np.log(np.sqrt(max(x, 1e-12)) / dm2) if x > 0 else np.log(1e-6 / dm2)
    tH = min(max(tH, 0.0), L)
    if log == "light":
        return C.Indicator(x, g2=g2, fg=fg, nf=nf, s=s, L=L - tH)
    if log == "2stage":
        return C.Indicator(x, g2=g2, fg=fg, nf=nf, s=s, L=L, tH=tH, sH=s)
    raise ValueError(log)


def global_min(ind, nrand=NRAND):
    f = C.fixed_norm(ind.value_grad)
    starts = []
    for p in list(C.ORB.values()) + list(EXTRA.values()):
        starts.append(p.copy())
        for sc in (0.05, 0.3):
            q = p + sc * C.random_psi(rng)
            starts.append(q / np.linalg.norm(q))
    starts += [C.random_psi(rng) for _ in range(nrand)]
    best = (np.inf, None)
    for s0 in starts:
        res = minimize(f, s0, jac=True, method="L-BFGS-B", options={"maxiter": 4000, "gtol": 1e-10, "ftol": 1e-15})
        if res.fun < best[0]:
            best = (res.fun, res.x / np.linalg.norm(res.x))
    return best


def label(psi):
    t = C.table(psi)
    if t["VD"] > 1.25 - 1e-6:
        return "D5"
    for n, p in list(C.ORB.items()) + list(EXTRA.items()):
        tp = C.table(p)
        if all(abs(t[k] - tp[k]) < 1e-5 for k in ("VD", "TV", "SF", "TS")):
            return n
    return f"other(V_D {t['VD']:.3f}, TrV4 {t['TV']:.2f}, S_F {t['SF']:.3f}, stab {C.stabiliser(psi)[0]})"


def d5_status(x, **kw):
    ind = make(x, **kw)
    val, psi = global_min(ind)
    d5 = ind(C.ORB["D5"])
    return d5 <= val + 1e-9, val, d5, psi


XGRID = (1.0, 0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.02, 0.0)


def scan(**kw):
    stat = {x: d5_status(x, **kw) for x in XGRID}
    flags = [stat[x][0] for x in XGRID]
    comp = {x: label(stat[x][3]) for x in XGRID if not stat[x][0]}
    if all(flags):
        return "D5 at every x", None, comp, flags
    if not any(flags):
        return "D5 at NO x", None, comp, flags
    # largest x on the grid where D5 is global, with everything below also D5?
    idx = [i for i, fl in enumerate(flags) if fl]
    i0 = idx[0]
    monotone = all(flags[i0:])
    if i0 == 0:
        return "D5 at x = 1 already", 1.0, comp, flags
    lo, hi = XGRID[i0], XGRID[i0 - 1]          # D5 at lo, not at hi
    for _ in range(6):
        mid = 0.5 * (lo + hi)
        if d5_status(mid, **kw)[0]:
            lo = mid
        else:
            hi = mid
    xs = 0.5 * (lo + hi)
    return ("threshold" + ("" if monotone else " (NON-MONOTONE in x)")), xs, comp, flags


def report(tag, **kw):
    t0 = time.time()
    res, xs, comp, flags = scan(**kw)
    comps = sorted(set(comp.values()))
    if xs is not None and res.startswith("threshold"):
        rb = 0.5 * np.sqrt(1 / xs - 1) if xs > 0 else np.inf
        msg = f"x* = {xs:.3f}  (|B|/|dm^2| = {rb:.2f})"
    else:
        msg = ""
    print(f"  {tag:46s} {res:24s} {msg:34s} competitors: {', '.join(comps) if comps else '-'}"
          f"   [{time.time() - t0:.0f} s]", flush=True)


print(f"rc6d  sensitivity of K11 ({NRAND} random + 21 orbit starts per point; grid {XGRID})")
for s in (0, 1):
    print(f"\n s = {s}" + ("  (no scalar loops; the note's 0.61-0.76 threshold)" if s == 0 else
                         "  (chi's scalar loops; the note: D5 global at every x)"))
    report("baseline g2 0.5, f = g, n_f 3, M_s 5e17", s=s)
    for g2 in (0.3, 0.4, 0.6, 0.7):
        report(f"g2 {g2}", s=s, g2=g2)
    for fg in (0.5, 1.5, 1.633, 2.0, 2.4):
        report(f"f/g {fg}, n_f 3", s=s, fg=fg)
    for fg in (1.0, 2.0, 2.828):
        report(f"f/g {fg}, n_f 1", s=s, fg=fg, nf=1)
    for Ms in (1e17, 2e17, 1e18):
        report(f"M_s {Ms:.0e}", s=s, Ms=Ms)
    report("light-mode running only (L - t_H)", s=s, log="light")
    report("light only, g2 0.3", s=s, log="light", g2=0.3)
    report("light only, M_s 1e17", s=s, log="light", Ms=1e17)
    report("record 3 fam: f/g 1.633, light only", s=s, log="light", fg=1.633)
    if s == 1:
        report("two-stage (full Hessian above M_H)", s=s, log="2stage")
        report("two-stage, f/g 2.828, n_f 1", s=s, log="2stage", fg=2.828, nf=1)
        report("two-stage, f/g 1.633, n_f 3", s=s, log="2stage", fg=1.633)
print("\nrc6d DONE")
