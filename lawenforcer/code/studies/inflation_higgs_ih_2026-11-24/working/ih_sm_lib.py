"""Check IH, the SM side (PROTOCOL_IH s.2.2-s.2.3): profiles, the curved-space one-loop potential, stationary points,
B(H), H_max and H_cl. glh_lib (GL-W's two-loop SM via GL-H) is imported read-only."""
import math
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ih_common as IC   # noqa: E402
if str(IC.GLH) not in sys.path:
    sys.path.append(str(IC.GLH))
import numpy as np   # noqa: E402
from scipy.integrate import solve_ivp   # noqa: E402
from scipy.optimize import brentq   # noqa: E402
import glh_lib as GH   # noqa: E402  (read-only)

PI = math.pi
K64 = 1.0 / (64 * PI * PI)
K16 = 1.0 / (16 * PI * PI)
MR = GH.MR


# ---------------------------------------------------------------- profiles (s.2.2)
def lam_Mt_observed(Mh, Mt):
    return 0.12604 - 0.00004 * (Mt - 173.34) + 0.00206 * (Mh - 125.15)


def mh_from_lam_Mt(l0, Mt):
    return 125.15 + (l0 - 0.12604 + 0.00004 * (Mt - 173.34)) / 0.00206


class Profile:
    """two-loop SM couplings on [M_t, x m_R] and the one-loop xi from xi(x m_R) downwards."""

    def __init__(self, x, xi_x, way='i', lam_x=None, Mt=IC.MT0, als=IC.ALS0, Mh=IC.MH_OBS):
        self.x = float(x); self.mu1 = self.x * MR; self.Mt = Mt; self.als = als; self.way = way
        self.t0 = math.log(Mt); self.t1 = math.log(self.mu1)
        run = lambda l, dense=False: solve_ivp(GH.beta_sm, (self.t0, self.t1), GH.sm_init(l, Mt=Mt, als=als),
                                               method='DOP853', rtol=1e-11, atol=1e-14, dense_output=dense)
        if way == 'i':
            self.lam_Mt = brentq(lambda l: run(l).y[4, -1] - lam_x, 1e-4, 0.4, xtol=1e-12)
        else:
            self.lam_Mt = lam_Mt_observed(Mh, Mt)
        self.sol = run(self.lam_Mt, True)
        self.lam_x = float(self.sol.y[4, -1])
        self.Mh = mh_from_lam_Mt(self.lam_Mt, Mt)
        self.xi_x = float(xi_x)

        def dxi(t, z):
            g1, g2, g3, yt, lam = self.sol.sol(t)
            return [(z[0] - 1.0 / 6.0) * (12 * lam + 6 * yt * yt - 4.5 * g2 * g2 - 1.5 * 0.6 * g1 * g1) * K16]
        self.xsol = solve_ivp(dxi, (self.t1, self.t0), [self.xi_x], method='DOP853', rtol=1e-11, atol=1e-14,
                              dense_output=True)

    def at(self, t):
        t = np.asarray(t, float)
        if np.any(t > self.t1 + 1e-9) or np.any(t < self.t0 - 1e-9):
            raise ValueError('scale outside the profile')
        g1, g2, g3, yt, lam = self.sol.sol(t)
        xi = self.xsol.sol(t)[0]
        return dict(g2s=g2 * g2, gps=0.6 * g1 * g1, yt2=yt * yt, lam=lam, xi=xi, g1=g1, g2=g2, g3=g3, yt=yt)

    def lambda_I(self):
        """MS-bar lambda(mu) = 0 crossing, Check VC's scan (400 points from ln 172.57 GeV to ln x m_R, brentq)."""
        f = lambda t: float(self.sol.sol(t)[4])
        ts = np.linspace(math.log(172.57), self.t1, 400)
        vals = [f(t) for t in ts]
        for j in range(1, len(ts)):
            if vals[j - 1] > 0 >= vals[j]:
                return math.exp(brentq(f, ts[j - 1], ts[j], xtol=1e-10))
        return None


# ---------------------------------------------------------------- the curved-space one-loop potential (s.2.3)
def species(h2, R, c, curved=True):
    g2s, gps, yt2, lam, xi = c['g2s'], c['gps'], c['yt2'], c['lam'], c['xi']
    G = g2s + gps
    if curved:
        tv, tg, tt, ts = 1.0 / 12.0, -1.0 / 6.0, 1.0 / 12.0, xi - 1.0 / 6.0
    else:
        tv, tg, tt, ts = 0.0, 0.0, 0.0, xi
    return [(2, g2s / 4 * h2 + tv * R, 1.5), (6, g2s / 4 * h2 + tv * R, 5.0 / 6.0), (-2, g2s / 4 * h2 + tg * R, 1.5),
            (1, G / 4 * h2 + tv * R, 1.5), (3, G / 4 * h2 + tv * R, 5.0 / 6.0), (-1, G / 4 * h2 + tg * R, 1.5),
            (-12, yt2 / 2 * h2 + tt * R, 1.5),
            (1, 3 * lam * h2 + ts * R, 1.5), (3, lam * h2 + ts * R, 1.5)]


def v1(h2, R, mu2, c, curved=True):
    tot = 0.0
    for n, M2, cc in species(h2, R, c, curved):
        M2 = np.asarray(M2, float) + 0.0 * np.asarray(mu2, float)
        a = np.abs(M2)
        safe = np.where(a > 0, a, 1.0)
        tot = tot + n * np.where(a > 0, M2 * M2 * (np.log(safe / mu2) - cc), 0.0)
    return K64 * tot


def V(h, H, prof, kmu2=1.0, curved=True):
    """V(h; H) of s.2.3, vectorised in h (GeV)."""
    h = np.asarray(h, float)
    R = 12.0 * H * H
    h2 = h * h
    mu2 = kmu2 * (h2 + R)
    c = prof.at(0.5 * np.log(mu2))
    tree = 0.5 * c['xi'] * R * h2 + 0.25 * c['lam'] * h2 * h2
    return tree + v1(h2, R, mu2, c, curved) - v1(0.0 * h2, R, mu2, c, curved)


def stationary(Vf, h_lo, h_hi, n=IC.N_H, dln=IC.DLN):
    """s.2.3: h_min (0 if dV/dh > 0 at the first grid point, else the first - to + crossing of dV/d ln h) and h_bar (the
    first + to - crossing above it), refined by brentq on the Richardson-combined derivative (DEVIATIONS_IH D1). Returns
    dict with B-relevant values; dV = None for no minimum (classical roll), inf for no barrier in range."""
    ln = np.linspace(math.log(h_lo), math.log(h_hi), n)
    hs = np.exp(ln)
    D = (Vf(hs * math.exp(dln)) - Vf(hs * math.exp(-dln))) / (2 * dln)

    def Dc(l, d):
        return float((Vf(np.array([math.exp(l + d)])) - Vf(np.array([math.exp(l - d)])))[0] / (2 * d))

    def Ds(l):   # DEVIATIONS_IH D1: Richardson refinement, O(step^4)
        return (4 * Dc(l, dln) - Dc(l, 2 * dln)) / 3
    out = dict(h_min=None, h_bar=None, V_min=None, V_bar=None, dV=None, kind=None)
    if D[0] > 0:
        i0 = 0; out['h_min'] = 0.0; out['V_min'] = 0.0
    else:
        i0 = None
        for i in range(n - 1):
            if D[i] < 0 <= D[i + 1]:
                i0 = i + 1
                lm = brentq(Ds, ln[i], ln[i + 1], xtol=1e-12)
                out['h_min'] = math.exp(lm); out['V_min'] = float(Vf(np.array([math.exp(lm)]))[0])
                break
        if i0 is None:
            out['kind'] = 'no minimum (classical roll)'
            return out
    for i in range(i0, n - 1):
        if D[i] > 0 >= D[i + 1]:
            lb = brentq(Ds, ln[i], ln[i + 1], xtol=1e-12)
            out['h_bar'] = math.exp(lb); out['V_bar'] = float(Vf(np.array([math.exp(lb)]))[0])
            out['dV'] = out['V_bar'] - out['V_min']; out['kind'] = 'barrier'
            return out
    out['kind'] = 'no barrier in range'; out['dV'] = float('inf')
    return out


def B_of(H, prof, kmu2=1.0, curved=True):
    h_hi = IC.H_HI_FAC * prof.mu1
    st = stationary(lambda h: V(h, H, prof, kmu2, curved), IC.H_LO_FAC * H, h_hi)
    if st['dV'] is None:
        B = 0.0
    elif math.isinf(st['dV']):
        B = float('inf')
    else:
        B = 8 * PI * PI * st['dV'] / (3 * H ** 4)
    st['B'] = B
    return st


def H_scan(prof, kmu2=1.0, curved=True, Bc=IC.B_CRIT, grid=IC.H_GRID):
    """H_max (largest grid H with B >= Bc, then bisection in ln H to 1e-6) and H_cl (largest H with B > 0)."""
    Hs = np.exp(np.linspace(math.log(grid[0]), math.log(grid[1]), grid[2]))
    Bs = [B_of(H, prof, kmu2, curved)['B'] for H in Hs]
    Bcap = lambda b: 1e300 if math.isinf(b) else b
    mono = all(Bcap(Bs[i + 1]) <= Bcap(Bs[i]) * (1 + 1e-9) + 1e-12 for i in range(len(Bs) - 1))
    res = dict(grid_H=Hs.tolist(), grid_B=Bs, monotonic=mono, flags=[])

    def bisect(pred_ok):
        ok = [i for i in range(len(Hs)) if pred_ok(Bs[i])]
        if not ok:
            return None, 'below grid'
        i = max(ok)
        if i == len(Hs) - 1:
            return None, 'above grid'
        lo, hi = math.log(Hs[i]), math.log(Hs[i + 1])
        while hi - lo > 1e-6:
            mid = 0.5 * (lo + hi)
            if pred_ok(B_of(math.exp(mid), prof, kmu2, curved)['B']):
                lo = mid
            else:
                hi = mid
        return math.exp(0.5 * (lo + hi)), None
    res['H_max'], f1 = bisect(lambda b: b >= Bc)
    res['H_cl'], f2 = bisect(lambda b: b > 0)
    for f, nm in ((f1, 'H_max'), (f2, 'H_cl')):
        if f:
            res['flags'].append(f'{nm} {f}')
    if not mono:
        res['flags'].append('B not monotonic on the grid')
    return res


def lambda_eff_turnover(prof, h_lo=1e6, n=IC.N_H):
    """s.2.6: the lowest h above 1e6 GeV where V(h; R = 0) < 0 at mu = h (flat one-loop)."""
    Vf = lambda h: V(h, 0.0, prof, 1.0, True)
    ln = np.linspace(math.log(h_lo), math.log(IC.H_HI_FAC * prof.mu1), n)
    vals = Vf(np.exp(ln))
    for i in range(1, n):
        if vals[i - 1] >= 0 > vals[i]:
            return math.exp(brentq(lambda l: float(Vf(np.array([math.exp(l)]))[0]), ln[i - 1], ln[i], xtol=1e-12))
    return None


# ---------------------------------------------------------------- controls IH-C4, IH-C6
def beta_lam_1(c):
    lam, yt2, g2s, gps = c['lam'], c['yt2'], c['g2s'], c['gps']
    return K16 * (24 * lam ** 2 - 6 * yt2 ** 2 + 12 * lam * yt2 - 9 * lam * g2s - 3 * lam * gps
                  + 3.0 / 8.0 * (2 * g2s ** 2 + (g2s + gps) ** 2))


def beta_xi_1(c):
    return K16 * (c['xi'] - 1.0 / 6.0) * (12 * c['lam'] + 6 * c['yt2'] - 4.5 * c['g2s'] - 1.5 * c['gps'])


def gamma_1(c):
    return K16 * (3 * c['yt2'] - 2.25 * c['g2s'] - 0.75 * c['gps'])


def c4_checks(seed=2411):
    rng = np.random.default_rng(seed)
    rows = []
    for _ in range(5):
        c = dict(g2s=rng.uniform(0.2, 0.5), gps=rng.uniform(0.1, 0.3), yt2=rng.uniform(0.2, 0.9),
                 lam=rng.uniform(-0.02, 0.13), xi=rng.uniform(-0.1, 0.4))
        h = rng.uniform(0.5, 2.0); R = rng.uniform(0.01, 1.0); mu2 = rng.uniform(0.3, 3.0)
        h2 = h * h
        # (a) R = 0 against the flat CW formula
        a = v1(h2, 0.0, mu2, c, True)
        L = lambda m2: math.log(abs(m2) / mu2)
        mW, mZ, mt, mh, mg = c['g2s'] / 4 * h2, (c['g2s'] + c['gps']) / 4 * h2, c['yt2'] / 2 * h2, 3 * c['lam'] * h2, \
            c['lam'] * h2
        flat = K64 * (6 * mW ** 2 * (L(mW) - 5 / 6) + 3 * mZ ** 2 * (L(mZ) - 5 / 6) - 12 * mt ** 2 * (L(mt) - 1.5)
                      + mh ** 2 * (L(mh) - 1.5) + 3 * mg ** 2 * (L(mg) - 1.5))
        rel_a = abs(a - flat) / abs(flat)

        # (b) RG consistency
        def E(hh2):
            s4 = sum(n * M2 * M2 for n, M2, _ in species(hh2, R, c, True))
            terms = [-2 * K64 * s4, 0.25 * beta_lam_1(c) * hh2 * hh2, 0.5 * beta_xi_1(c) * R * hh2,
                     -gamma_1(c) * (c['xi'] * R * hh2 + c['lam'] * hh2 * hh2)]
            return sum(terms), max(abs(t) for t in terms)
        e1, m1 = E(h2); e0, m0 = E(0.0)
        rel_b = abs(e1 - e0) / max(m1, m0)
        rows.append(dict(c=c, h=h, R=R, mu2=mu2, rel_a=rel_a, rel_b=rel_b))
    return dict(rows=rows, max_rel_a=max(r['rel_a'] for r in rows), max_rel_b=max(r['rel_b'] for r in rows),
                PASS=bool(max(r['rel_a'] for r in rows) <= 1e-12 and max(r['rel_b'] for r in rows) <= 1e-10))


def c6_check():
    Vf = lambda h: -0.5 * h ** 2 + 1.25 * h ** 4 - (2.0 / 3.0) * h ** 6
    st = stationary(Vf, 1e-3, 3.0)
    ok = (st['h_min'] is not None and abs(st['h_min'] - 0.5) <= 1e-9 and st['h_bar'] is not None
          and abs(st['h_bar'] - 1.0) <= 1e-9 and abs(st['dV'] - 27.0 / 192.0) <= 1e-9)
    return dict(st=st, target=dict(h_min=0.5, h_bar=1.0, dV=27.0 / 192.0), PASS=bool(ok))
