"""Joint question 7: twisted-hilltop start for a left-right-odd, low-scale inflaton.

Implements PROTOCOL.md (frozen; sha256 in FREEZE.txt). Reduced Planck units M = 1 unless stated.
Run from this folder: python q7_scan.py > q7_scan.log
"""
import hashlib, pathlib
import numpy as np
import sympy as sp
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).parent
txt = (HERE / "PROTOCOL.md").read_text()
frozen = txt.split("## Results")[0]
h = hashlib.sha256(frozen.encode()).hexdigest()
assert h in (HERE / "FREEZE.txt").read_text(), "frozen part of PROTOCOL.md changed"

# ---------- inputs (protocol s.4) ----------
M_GEV = 2.435e18
M_PHI = 1.35e10 / M_GEV
H_MAX = {"primary": 3.15e9 / M_GEV, "secondary": 1.46e10 / M_GEV}
T_RH, G_RH, T0, GS0 = 5.617e8, 106.75, 2.7255 * 8.617e-14, 3.909
A_S = 2.1e-9
K_STAR = 0.05 * 6.3946e-39                      # GeV
NS = {"primary": (0.9743, 0.0034), "secondary": (0.9649, 0.0042)}
NS_WIN = {k: (m - 2 * e, m + 2 * e) for k, (m, e) in NS.items()}
RATIO_MIN = {k: M_PHI / v for k, v in H_MAX.items()}   # m_phi / H* needed

# ---------- model (protocol s.3) ----------
ph, s_, mu_, xi_ = sp.symbols("phi s mu xi", real=True)
f = 1 + s_ * (ph / mu_) ** 2 - (1 + s_) * (ph / mu_) ** 4
Om2 = 1 - xi_ * ph ** 2
U = f ** 2 / Om2 ** 2                            # V0 = 1; shape only
K = sp.sqrt(Om2 + 6 * xi_ ** 2 * ph ** 2) / Om2  # dchi/dphi
Uc = sp.diff(U, ph) / K                          # dU/dchi
Ucc = sp.diff(Uc, ph) / K                        # d2U/dchi2
fn = {n: sp.lambdify((ph, s_, mu_, xi_), e, "numpy") for n, e in
      {"U": U, "K": K, "Uc": Uc, "Ucc": Ucc}.items()}


def analyse(s, mu, xi):
    """Return dict of predictions for one shape, or None if it does not inflate."""
    U_ = lambda p: fn["U"](p, s, mu, xi)
    Uc_ = lambda p: fn["Uc"](p, s, mu, xi)
    Ucc_ = lambda p: fn["Ucc"](p, s, mu, xi)
    K_ = lambda p: fn["K"](p, s, mu, xi)
    eps = lambda p: 0.5 * (Uc_(p) / U_(p)) ** 2
    eta = lambda p: Ucc_(p) / U_(p)
    if xi > 0 and mu >= np.sqrt(1 / xi):
        return None
    grid = np.linspace(1e-9 * mu, mu * (1 - 1e-9), 40001)
    d = Uc_(grid)
    # top of the roll: phi = 0 if U decreases from 0, else the interior maximum
    top_at_zero = d[1] < 0
    if top_at_zero:
        p_top = 0.0
    else:
        i = np.where((d[:-1] > 0) & (d[1:] <= 0))[0]
        if len(i) == 0:
            return None
        p_top = brentq(Uc_, grid[i[0]], grid[i[0] + 1])
    # end of inflation: last eps = 1 crossing before the vacuum
    g = np.linspace(p_top + 1e-9 * mu, mu * (1 - 1e-7), 200001)
    e = eps(g)
    j = np.where(e >= 1)[0]
    if len(j) == 0 or j[0] == 0:
        return None
    p_end = brentq(lambda p: eps(p) - 1, g[j[0] - 1], g[j[0]])
    # N(phi) from phi to p_end: integrand U/U_chi * dchi/dphi
    gi = np.geomspace(1e-12 * mu, (p_end - p_top), 20001)[::-1]
    pts = p_top + gi                               # from just below p_end towards the top
    pts = pts[pts < p_end]
    integrand = -U_(pts) / Uc_(pts) * K_(pts)      # Uc < 0 on the roll
    Ncum = np.concatenate([[0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * -np.diff(pts))])
    Nmax = Ncum[-1]
    # iterate N* with the reheating history (s.5)
    Nstar = 45.0
    for _ in range(30):
        if Nstar >= Nmax:
            return dict(top_at_zero=top_at_zero, fail="too few e-folds")
        p_star = np.interp(Nstar, Ncum, pts)
        e_s, n_s_eta = eps(p_star), eta(p_star)
        Ustar = 24 * np.pi ** 2 * e_s * A_S        # physical U*, M = 1
        V0 = Ustar / U_(p_star)
        rho_end = 1.5 * V0 * U_(p_end) * M_GEV ** 4
        rho_rh = np.pi ** 2 / 30 * G_RH * T_RH ** 4
        H_gev = np.sqrt(Ustar / 3) * M_GEV
        lnN = (np.log(rho_rh / rho_end) / 3 + np.log(T0 / T_RH) + np.log(GS0 / G_RH) / 3
               + np.log(H_gev / K_STAR))
        if abs(lnN - Nstar) < 1e-4:
            break
        Nstar = lnN
    ns = 1 - 6 * e_s + 2 * n_s_eta
    r = 16 * e_s
    Hs = np.sqrt(Ustar / 3)
    ratio = np.sqrt(V0 * Ucc_(mu * (1 - 1e-12))) / Hs   # m_phi / H*
    # C3: twisted start
    H0 = np.sqrt(V0 * U_(0.0) / 3)
    if top_at_zero:
        m2_top = V0 * Ucc_(1e-9 * mu)
        c3 = abs(m2_top) < 4 * H0 ** 2
        B = 0.0
    else:
        B = 24 * np.pi ** 2 * (1 / (V0 * U_(0.0)) - 1 / (V0 * U_(p_top)))
        c3 = B < 1e3
    # C4: classical roll from the diffusion edge
    ok4 = True
    if top_at_zero:
        Hq = H0
        edge = lambda p: abs(V0 * Uc_(p)) / (3 * Hq ** 2) - Hq / (2 * np.pi)
        try:
            p_q = brentq(edge, 1e-15 * mu, p_end * 0.999)
            ok4 = np.interp(p_q, pts[::-1], Ncum[::-1]) >= Nstar
        except ValueError:
            ok4 = True
    return dict(top_at_zero=top_at_zero, Nstar=Nstar, ns=ns, r=r, H_gev=Hs * M_GEV,
                ratio=ratio, c3=c3, B=B, c4=ok4, fail=None)


def run():
    out = []
    s_grid = np.concatenate([np.linspace(-0.9, -0.1, 17), np.linspace(-0.09, 0.09, 19), np.linspace(0.1, 2, 20)])
    mu_grid = np.geomspace(0.05, 2.4, 40)
    for xi in (0.0, 1 / 6):
        for s in s_grid:
            for mu in mu_grid:
                try:
                    r = analyse(float(s), float(mu), xi)
                except (ValueError, ZeroDivisionError, FloatingPointError):
                    r = None
                if r is not None:
                    out.append((xi, s, mu, r))
    return out


if __name__ == "__main__":
    np.seterr(all="ignore")
    print("protocol sha256", h)
    res = run()
    good = [x for x in res if x[3].get("fail") is None]
    print(f"shapes analysed: {len(res)}; inflating with N* reached: {len(good)}")
    for case, xi in (("(a) xi = 0", 0.0), ("(b) xi = 1/6", 1 / 6)):
        G = [x for x in good if x[0] == xi]
        print(f"\n=== case {case}: {len(G)} shapes")
        if not G:
            continue
        ns = np.array([x[3]["ns"] for x in G]); rat = np.array([x[3]["ratio"] for x in G])
        c3 = np.array([x[3]["c3"] for x in G]); c4 = np.array([x[3]["c4"] for x in G])
        print(f"  n_s range {ns.min():.4f} .. {ns.max():.4f};  m_phi/H* range {rat.min():.3g} .. {rat.max():.3g}")
        print(f"  N* range {min(x[3]['Nstar'] for x in G):.1f} .. {max(x[3]['Nstar'] for x in G):.1f}")
        for lvl in ("primary", "secondary"):
            lo, hi = NS_WIN[lvl]
            c1 = rat >= RATIO_MIN[lvl]; c2 = (ns >= lo) & (ns <= hi)
            print(f"  [{lvl}] C1 (m/H >= {RATIO_MIN[lvl]:.2f}): {c1.sum()}   C2 (n_s in [{lo:.4f},{hi:.4f}]): {c2.sum()}"
                  f"   C3: {c3.sum()}   C4: {c4.sum()}   C1&C2: {(c1&c2).sum()}   all: {(c1&c2&c3&c4).sum()}")
            # best n_s among C1&C3&C4
            sel = c1 & c3 & c4
            if sel.any():
                k = np.argmax(np.where(sel, ns, -1))
                x = G[k]
                print(f"     highest n_s with C1,C3,C4: n_s = {x[3]['ns']:.4f} at s = {x[1]:.3f}, mu = {x[2]:.3f}, "
                      f"N* = {x[3]['Nstar']:.1f}, H* = {x[3]['H_gev']:.2e} GeV, m/H = {x[3]['ratio']:.2f}, r = {x[3]['r']:.1e}")
            sel2 = c2 & c3 & c4
            if sel2.any():
                k = np.argmax(np.where(sel2, rat, -1))
                x = G[k]
                print(f"     largest m/H with C2,C3,C4: m/H = {x[3]['ratio']:.3f} at s = {x[1]:.3f}, mu = {x[2]:.3f}, "
                      f"n_s = {x[3]['ns']:.4f}, H* = {x[3]['H_gev']:.2e} GeV")
        loc = [x for x in G if not x[3]["top_at_zero"]]
        if loc:
            print(f"  phi = 0 a local minimum in {len(loc)} shapes; min Hawking-Moss B = {min(x[3]['B'] for x in loc):.3g}")
