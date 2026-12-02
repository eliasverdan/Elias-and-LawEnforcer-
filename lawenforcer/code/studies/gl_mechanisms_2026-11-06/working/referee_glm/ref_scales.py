"""Referee GL-M, check 1b: scenario A's scales with Sigma in the running, with the referee's own RGE code.
- Two-loop PS running from m_R (W1's matching g4 0.568090, gL = gR 0.540755; W3's y_t = 0.458480 and its one-loop RGE,
  Yukawa term 4 y_t^2), coefficients from ref_coeffs.py (Fractions typed in from its output), integrated with LSODA and
  checked with a fixed-step RK4. M_b where g4 = gL, f = sqrt2 M_b/g_U, R = [1.357 f, 2.507 f], Rs = [1.919 f, 3.545 f].
- One loop in closed form.
- W4 N3 with Sigma: 1/alpha_4 - 1/alpha_L at Lambda = 4 pi f (or 4 pi f/sqrt24) with one-loop b_above (W4's form + c T +
  Sigma), on a dense grid of M_b in [m_R, 5e17] (2000 points) + brentq; c = -5/2, -3.1, -1.9, +7/2, 0.
- Variants: Yukawa term zero; B2 content (controls: W3 M_U 8.6312e14; W4 N3 compact 5.0417e14 / 6.4512e14; class N NDA
  4.6885e13).
Imports nothing from glm/, gls/ or W."""
import math, json
import numpy as np
from fractions import Fraction as Fr
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

PI = math.pi; K = 16 * PI * PI
MR = 4.518e13; G0 = np.array([0.568090, 0.540755, 0.540755]); YT0 = 0.458480
COEF = {
    'B2': (np.array([14 / 3, -11 / 3, -11 / 3]),
           np.array([[1759 / 6, 153 / 2, 153 / 2], [765 / 2, 584 / 3, 3], [765 / 2, 3, 584 / 3]])),
    'Sigma': (np.array([-2 / 3, -26 / 3, -26 / 3]),
              np.array([[3551 / 6, 249 / 2, 249 / 2], [1245 / 2, 779 / 3, 48], [1245 / 2, 48, 779 / 3]])),
}

class Run:
    def __init__(self, content, loops=2, yuk=True):
        self.b, self.B = COEF[content]; self.loops = loops; self.yuk = yuk; self.content = content

    def rhs(self, t, y):
        g = y[:3]; yt = y[3]; g2 = g * g
        dg = -self.b * g ** 3 / K
        if self.loops == 2:
            Y4 = 4.0 * yt * yt if self.yuk else 0.0
            dg = dg + g ** 3 * (self.B @ g2 - Y4) / K ** 2
        dyt = yt * (4.5 * yt * yt - (45 / 4 * g2[0] + 9 / 4 * g2[1] + 9 / 4 * g2[2])) / K
        return np.concatenate([dg, [dyt]])

    def solve(self, tmax=math.log(1e19)):
        s = solve_ivp(self.rhs, (math.log(MR), tmax), np.concatenate([G0, [YT0]]), method='LSODA', rtol=1e-12,
                      atol=1e-14, dense_output=True)
        self.sol = s
        return s

    def at(self, mu):
        return self.sol.sol(math.log(mu))[:3]

    def rk4_at(self, mu, n=20000):
        t0, t1 = math.log(MR), math.log(mu); h = (t1 - t0) / n
        y = np.concatenate([G0, [YT0]]); t = t0
        for _ in range(n):
            k1 = self.rhs(t, y); k2 = self.rhs(t + h / 2, y + h / 2 * k1); k3 = self.rhs(t + h / 2, y + h / 2 * k2)
            k4 = self.rhs(t + h, y + h * k3); y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); t += h
        return y[:3]

    def MU(self):
        fn = lambda t: self.sol.sol(t)[0] - self.sol.sol(t)[1]
        ts = np.linspace(math.log(MR), math.log(1e19), 4000)
        v = [fn(t) for t in ts]
        for a, b, va, vb in zip(ts[:-1], ts[1:], v[:-1], v[1:]):
            if va * vb < 0:
                t = brentq(fn, a, b, xtol=1e-13)
                return math.exp(t), float(self.sol.sol(t)[0])
        return None, None

def b_above(content, c):
    b, _ = COEF[content]
    return (b[0] + 4 * c, b[1] + 6 * c)

def mismatch(run, lnMb, c, nda):
    Mb = math.exp(lnMb); g4, gL, gR = run.at(Mb)
    g = math.sqrt(0.5 * (g4 ** 2 + gL ** 2)); f = math.sqrt(2) * Mb / g
    Lam = 4 * PI * f / (math.sqrt(24) if nda else 1.0); L = math.log(Lam / Mb)
    ba = b_above(run.content, c)
    return (4 * PI / g4 ** 2 + ba[0] / (2 * PI) * L) - (4 * PI / gL ** 2 + ba[1] / (2 * PI) * L), dict(M_b=Mb, g=g, f=f, Lambda=Lam)

def roots(run, c, nda):
    grid = np.linspace(math.log(MR), math.log(5e17), 2000)
    v = [mismatch(run, x, c, nda)[0] for x in grid]
    out = []
    for a, b, va, vb in zip(grid[:-1], grid[1:], v[:-1], v[1:]):
        if va == 0 or va * vb < 0:
            r = brentq(lambda x: mismatch(run, x, c, nda)[0], a, b, xtol=1e-13)
            out.append(mismatch(run, r, c, nda)[1])
    return out, v[0], min(abs(x) for x in v)

def rng(f):
    return dict(R=(1.357 * f, 2.507 * f), Rs=(1.919 * f, 3.545 * f))

OUT = {}
for content in ('B2', 'Sigma'):
    r = Run(content); r.solve()
    MU, gU = r.MU(); f = math.sqrt(2) * MU / gU
    g_rk = r.rk4_at(MU)
    print(f'{content}: two-loop M_b = {MU:.6e} GeV, g_U = {gU:.6f}, f = {f:.6e}; RK4 check at M_b: g4 - gL = {g_rk[0] - g_rk[1]:+.2e}; '
          f'4 pi f = {4 * PI * f:.4e}, NDA = {4 * PI * f / math.sqrt(24):.4e}; R = [{1.357 * f:.4e}, {2.507 * f:.4e}], '
          f'Rs = [{1.919 * f:.4e}, {3.545 * f:.4e}]')
    OUT[content] = dict(M_b=MU, g=gU, f=f, **rng(f))
    # one loop closed form
    b, _ = COEF[content]
    d0 = 4 * PI / G0[0] ** 2 - 4 * PI / G0[1] ** 2
    t1 = math.log(MR) - d0 * 2 * PI / (b[0] - b[1])
    M1 = math.exp(t1); a4 = 4 * PI / G0[0] ** 2 + b[0] / (2 * PI) * (t1 - math.log(MR)); g1 = math.sqrt(4 * PI / a4)
    print(f'   one loop (closed form): M_b = {M1:.6e}, g_U = {g1:.6f}, f = {math.sqrt(2) * M1 / g1:.6e} (x{math.sqrt(2) * M1 / g1 / f:.4f})')
    r0 = Run(content, yuk=False); r0.solve(); MU0, gU0 = r0.MU()
    print(f'   Yukawa term zero: M_b = {MU0:.6e}, f ratio {math.sqrt(2) * MU0 / gU0 / f:.6f}')
    for c in (-2.5, -3.1, -1.9, 3.5, 0.0):
        for nda in (False, True):
            rts, v0, mn = roots(r, c, nda)
            s = '; '.join(f"M_b {x['M_b']:.5e} ({x['M_b'] / MR:.4f} m_R), g {x['g']:.5f}, f {x['f']:.5e}, Lambda {x['Lambda']:.4e}"
                          for x in rts) or 'none'
            print(f"   N3 c = {c:+.2f} {'NDA ' if nda else '4pif'}: b_above {tuple(round(x, 4) for x in b_above(content, c))}; "
                  f"mismatch at m_R {v0:+.4f}; min|mismatch| {mn:.4f}; roots: {s}")
            OUT[f'{content}|N3|c={c}|{"NDA" if nda else "4pif"}'] = dict(roots=rts, v0=v0, minabs=mn)
# where does the class-N NDA root appear/disappear in c (Sigma)?
r = Run('Sigma'); r.solve()
lo, hi = -3.1, -2.5
for _ in range(40):
    mid = 0.5 * (lo + hi)
    if roots(r, mid, True)[0]:
        hi = mid
    else:
        lo = mid
print(f'Sigma: NDA root exists for c >= {hi:.4f} (c = -2.5 has one)')
OUT['Sigma_NDA_root_boundary_c'] = hi
json.dump(OUT, open('ref_scales_output.json', 'w'), indent=1, default=float)
