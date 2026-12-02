"""Post-hoc check for NOTE.md section 3.3 (not part of the pre-registered rule; 9 Oct 2026).

The soldered theory with a logarithmic barrier: V(Phi) = (quartic SO(10)-invariant polynomial) - beta log|det Phi|,
beta = 1. The barrier makes the boundary of the (6,4) sector (det sigma = 0) repulsive, so a vacuum always exists.
Question: is the sector's global minimum Pati-Salam symmetric?
  (a) single-trace potentials p1, p2, p3 (normal), p4 (|normal|): 1000 draws;
  (b) general quartic potentials as in check P7a (eleven normal couplings, quartic part positive on the unit
      sphere): 3000 draws.
Same seed family as soldering_checks.py (SEED + 11, SEED + 12). numpy + scipy from scripts/_deps.
"""
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "scripts" / "_deps"))
from scipy.optimize import minimize  # noqa: E402

sys.stdout.reconfigure(newline="\n")
SEED = 20261009
BETA = 1.0
T_START = time.time()
SCALES = (0.1, 0.3, 1.0, 3.0, 10.0)
SIGNS = np.array([1.0] * 6 + [-1.0] * 4)
EPS = 1e-12
BOUNDS = [(EPS, None)] * 6 + [(None, -EPS)] * 4
OPTS = dict(maxiter=20000, maxfun=40000, ftol=1e-16, gtol=1e-12)
NSTART = 40


def Vg(phi, c):
    p1 = phi.sum(); p2 = phi @ phi; p3 = np.sum(phi ** 3); p4 = np.sum(phi ** 4)
    I = np.array([p1, p2, p1 * p1, p3, p1 * p2, p1 ** 3, p4, p1 * p3, p2 * p2, p1 * p1 * p2, p1 ** 4])
    d1 = np.ones_like(phi); d2 = 2 * phi; d3 = 3 * phi ** 2; d4 = 4 * phi ** 3
    g = (c[0] * d1 + c[1] * d2 + c[2] * 2 * p1 * d1 + c[3] * d3 + c[4] * (p2 * d1 + p1 * d2) + c[5] * 3 * p1 * p1 * d1
         + c[6] * d4 + c[7] * (p3 * d1 + p1 * d3) + c[8] * 2 * p2 * d2 + c[9] * (2 * p1 * p2 * d1 + p1 * p1 * d2)
         + c[10] * 4 * p1 ** 3 * d1)
    return float(c @ I - BETA * np.sum(np.log(np.abs(phi)))), g - BETA / phi


def hess_eig(phi, c):
    n = len(phi)
    H = np.zeros((n, n))
    for i in range(n):
        h = 1e-6 * max(1e-3, abs(phi[i]))
        e = np.zeros(n); e[i] = h
        H[:, i] = (Vg(phi + e, c)[1] - Vg(phi - e, c)[1]) / (2 * h)
    return (H + H.T) / 2


def pattern(vals, rel=1e-5):
    s = np.sort(vals)[::-1]
    scale = max(1.0, np.abs(s).max())
    groups = [[s[0]]]
    for x in s[1:]:
        if abs(x - groups[-1][-1]) <= rel * scale:
            groups[-1].append(x)
        else:
            groups.append([x])
    return tuple((float(np.mean(g)), len(g)) for g in groups)


def sector_type(pat):
    posm = sorted([m for v, m in pat if v > 0], reverse=True)
    negm = sorted([m for v, m in pat if v < 0], reverse=True)
    if posm == [6] and negm == [4]:
        return "PS (6|4)"
    return f"{'+'.join(map(str, posm))}|{'+'.join(map(str, negm))}"


def partitions(n, kmax):
    out = []

    def rec(rem, maxpart, cur):
        if rem == 0:
            out.append(tuple(cur))
            return
        if len(cur) == kmax:
            return
        for p in range(min(rem, maxpart), 0, -1):
            rec(rem - p, p, cur + [p])
    rec(n, n, [])
    return out


PATTERNS = partitions(10, 3)
golden = math.pi * (3 - math.sqrt(5))
NF = 3000
zf = 1 - 2 * (np.arange(NF) + 0.5) / NF
tf = np.linspace(0, 2 * math.pi, 721)
SPH = {1: np.array([[1.0], [-1.0]]),
       2: np.stack([np.cos(tf), np.sin(tf)], 1),
       3: np.stack([np.sqrt(1 - zf ** 2) * np.cos(golden * np.arange(NF)),
                    np.sqrt(1 - zf ** 2) * np.sin(golden * np.arange(NF)), zf], 1)}


def quartic_sphere_min(cq):
    """as in soldering_checks.py: min of the quartic part on the unit sphere (at most three distinct values)."""
    def Qf(phi):
        p1 = phi.sum(); p2 = phi @ phi; p3 = np.sum(phi ** 3); p4 = np.sum(phi ** 4)
        return cq[0] * p4 + cq[1] * p1 * p3 + cq[2] * p2 * p2 + cq[3] * p1 * p1 * p2 + cq[4] * p1 ** 4
    best = []
    for m in PATTERNS:
        mm = np.array(m, float)
        v = SPH[len(m)] / np.sqrt(mm)
        p1 = v @ mm; p2 = (v ** 2) @ mm; p3 = (v ** 3) @ mm; p4 = (v ** 4) @ mm
        q = cq[0] * p4 + cq[1] * p1 * p3 + cq[2] * p2 * p2 + cq[3] * p1 * p1 * p2 + cq[4] * p1 ** 4
        k = int(np.argmin(q))
        best.append((q[k], np.repeat(v[k], m)))
    best.sort(key=lambda t: t[0])
    val = best[0][0]
    for _, x0 in best[:3]:
        r = minimize(lambda x: Qf(x) / (x @ x) ** 2, x0, method="BFGS", options=dict(gtol=1e-12))
        val = min(val, r.fun)
    return val


def analyse(c, rg):
    """local minima in the open (6,4) sector; returns {key: (V, pattern)}, the global one, rejected starts."""
    mins, n_bad = {}, 0
    for k in range(NSTART):
        x0 = SIGNS * (np.abs(rg.normal(size=10)) + 0.05) * SCALES[k % len(SCALES)]
        r = minimize(Vg, x0, args=(c,), jac=True, method="L-BFGS-B", bounds=BOUNDS, options=OPTS)
        phi = r.x
        sc = max(1.0, np.abs(phi).max())
        wH = np.linalg.eigvalsh(hess_eig(phi, c))
        if (sc > 1e4 or np.abs(phi).min() < 1e-9 or np.abs(Vg(phi, c)[1]).max() > 1e-6 * sc ** 3
                or wH.min() < -1e-6 * max(1.0, np.abs(wH).max())):
            n_bad += 1
            continue
        pat = pattern(phi)
        key = tuple((round(v / sc, 4), m) for v, m in pat)
        if key not in mins or r.fun < mins[key][0]:
            mins[key] = (r.fun, pat)
    glob = min(mins.values(), key=lambda t: t[0]) if mins else None
    return mins, glob, n_bad


def run(label, draws):
    n, n_glob_ps, n_none, n_bad = 0, 0, 0, 0
    glob_types, all_types = {}, {}
    for c, rg in draws:
        n += 1
        mins, glob, nb = analyse(c, rg)
        n_bad += nb
        if glob is None:
            n_none += 1
            continue
        t = sector_type(glob[1])
        glob_types[t] = glob_types.get(t, 0) + 1
        n_glob_ps += int(t == "PS (6|4)")
        for _, p in mins.values():
            tt = sector_type(p)
            all_types[tt] = all_types.get(tt, 0) + 1
    n_all = sum(all_types.values())
    print(f"{label}: potentials {n}; with a sector minimum {n - n_none}; global sector minimum PS in {n_glob_ps} "
          f"({n_glob_ps / max(1, n - n_none):.4f})")
    print(f"    global minima by type: {dict(sorted(glob_types.items()))}")
    print(f"    all local minima: {n_all}, PS {all_types.get('PS (6|4)', 0)} ({all_types.get('PS (6|4)', 0) / max(1, n_all):.4f}); "
          f"by type {dict(sorted(all_types.items()))}")
    print(f"    starts rejected as unconverged/saddle: {n_bad}   [{time.time() - T_START:.0f} s]")
    sys.stdout.flush()


print("=" * 116)
print(f"Post-hoc: V = quartic - beta log|det Phi|, beta = {BETA}; minima in the open (6,4) sector, {NSTART} starts each")
rga = np.random.default_rng(SEED + 11)
single = []
for _ in range(1000):
    c = np.zeros(11)
    c[[0, 1, 3]] = rga.normal(size=3)
    c[6] = abs(rga.normal())
    single.append((c, rga))
run("(a) single-trace + barrier", single)
rgb = np.random.default_rng(SEED + 12)
general = []
for _ in range(3000):
    c = rgb.normal(size=11)
    cq = c[[6, 7, 8, 9, 10]]
    if quartic_sphere_min(cq) > 1e-6 * np.abs(cq).sum():
        general.append((c, rgb))
print(f"(b) general quartic: 3000 draws, kept {len(general)}")
run("(b) general quartic + barrier", general)
print("=" * 116)
print(f"done in {time.time() - T_START:.0f} s")
