"""i4b_corner.py -- proton-decay audit (29 Oct 2026): what the m_R-threshold 'corner' of i4 (T2) is made of.

Same formulas as i4 T2 (copied, not imported, because i4 runs its scans at import).  Prints, for K1 and K2 with the
kappa = 3 box:
  - component level: each SM component's (b1, b2, b3), the side (light/heavy) that raises M_U, and the corner's m_R, M_U;
  - multiplet level: one common mass per PS multiplet (5 masses for K2), all 2^n corners, the best one;
  - how many of 20000 log-uniform component draws reach the factor K2 needs (M_* / M_U from i3: 1/0.240).
"""
import itertools
import math
import pathlib
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "record_copies"))
import audit_common as A  # noqa: E402
import pt_engine as E  # noqa: E402

sys.stdout.reconfigure(newline="\n")
PI = math.pi
rng = np.random.default_rng(7)
cpl = E.buttazzo_couplings(E.INPUTS["Mt"], E.INPUTS["Mh"], E.INPUTS["alphas"], E.INPUTS["MW"])
up = solve_ivp(lambda t, y: E.sm_rhs(t, y, loops=2), (math.log(E.INPUTS["Mt"]), math.log(1e17)),
               [cpl["g1"], cpl["g2"], cpl["g3"], cpl["yt"], cpl["lam"]], method="DOP853", rtol=1e-11, atol=1e-13,
               dense_output=True)
rLQ = 1.0506
W_T = {"LQ": np.array([8 / 5, 0.0, 1.0]), "WR": np.array([6 / 5, 0.0, 0.0])}


def heavy_components(content):
    comps = []
    for (r4, rL, rR, n) in A.BASE[content]:
        cs = A.sm_components(r4, rL, rR, float(n))
        for c in cs:
            c["parent"] = f"({r4},{rL},{rR})"
        if (r4, rL, rR) == ("10", "1", "3"):
            cs = [c for c in cs if not ((c["r3"] == "1" and abs(c["Y"] + 1) < 1e-9) or
                                        (c["r3"] == "3" and abs(c["Y"] - 2 / 3) < 1e-9))]
        if (r4, rL, rR) == ("1", "2", "2"):
            cs = cs[1:]
        comps += cs
    return comps


def run(content, logm):
    comps = heavy_components(content)
    D = np.zeros(3)
    for c, lm in zip(comps, logm):
        D += -A.comp_b(c) / (2 * PI) * lm
    for key, r in (("LQ", rLQ), ("WR", 1.0)):
        D += -W_T[key] / (12 * PI) * (1 - 21 * math.log(r))

    def f(t):
        a = 4 * PI / up.sol(t)[:3] ** 2
        return (a[0] - D[0]) - 0.6 * (a[1] - D[1]) - 0.4 * (a[2] - D[2])
    tR = brentq(f, math.log(1e9), math.log(1e17), xtol=1e-12)
    a = 4 * PI / up.sol(tR)[:3] ** 2
    g4, gL = math.sqrt(4 * PI / (a[2] - D[2])), math.sqrt(4 * PI / (a[1] - D[1]))
    b, B = A.as_float(*A.coeffs(A.FERMIONS_PS, A.BASE[content]))

    def ev(t, y, *aa):
        return y[0] - y[1]
    ev.terminal = True
    s = solve_ivp(A.ps_rhs_indep, (tR, math.log(2.435e18)), [g4, gL, gL, up.sol(tR)[3]], args=(b, B, 2, True),
                  method="DOP853", rtol=1e-10, atol=1e-12, events=[ev])
    return math.exp(tR), math.exp(s.t_events[0][0]), D


K = math.log(3.0)
for content in ("K1", "K2"):
    comps = heavy_components(content)
    n = len(comps)
    mr0, mu0, _ = run(content, np.zeros(n))
    print("=" * 110)
    print(f"{content}: {n} components; degenerate point m_R = {mr0:.3e}, M_U = {mu0:.3e}")
    best = np.zeros(n)
    for k, c in enumerate(comps):
        e = np.zeros(n); e[k] = K
        up_ = run(content, e)[1] / mu0
        best[k] = K if up_ > 1 else -K
        bb = A.comp_b(c)
        print(f"  {c['parent']:10s} ({c['r3']:2s},{c['rL']}) Y={c['Y']:+.3f} n={c['n']:.1f}: b = ({bb[0]:.3f}, {bb[1]:.3f}, "
              f"{bb[2]:.3f}); heavy x3 -> M_U x {up_:.3f}; corner side: {'heavy' if best[k] > 0 else 'light'}")
    mrc, muc, Dc = run(content, best)
    print(f"  component corner: m_R = {mrc:.3e} (x {mrc / mr0:.2f}), M_U = {muc:.3e} (x {muc / mu0:.2f}), "
          f"Delta = {np.round(Dc, 3)}")
    # multiplet level
    parents = sorted(set(c["parent"] for c in comps))
    bestm, bestv = None, 0
    for signs in itertools.product((-K, K), repeat=len(parents)):
        lm = np.array([dict(zip(parents, signs))[c["parent"]] for c in comps])
        v = run(content, lm)[1] / mu0
        if v > bestv:
            bestv, bestm = v, dict(zip(parents, signs))
    print(f"  multiplet corner (one mass per PS multiplet, x3 or /3): M_U x {bestv:.3f} with "
          f"{ {k: ('heavy' if s > 0 else 'light') for k, s in bestm.items()} }")
    if content == "K2":
        need = 1 / 0.240
        hits = 0
        vals = []
        for _ in range(20000):
            v = run(content, rng.uniform(-K, K, n))[1] / mu0
            vals.append(v)
            hits += v >= need
        print(f"  20000 component draws in the x3 box: max M_U x {max(vals):.3f}; fraction reaching x {need:.2f} "
              f"(K2's gap to M_*, 2022 W0): {hits / 20000:.4f}")
