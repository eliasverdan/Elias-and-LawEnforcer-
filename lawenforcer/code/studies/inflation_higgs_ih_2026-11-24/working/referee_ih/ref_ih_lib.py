"""Referee IH: the shared functions of ref_ih_sm.py (lines 18-256 copied verbatim by sed, no edits), for the follow-up
sizing script ref_ih_sm2.py. ref_ih_sm.py itself is left as it ran."""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
IHW = HERE.parent
NOTES = IHW.parents[1]
sys.path.append(str(NOTES / 'gl_mechanisms_2026-11-06' / 'glh'))
t00 = time.time()
import numpy as np   # noqa: E402
from scipy.integrate import solve_ivp   # noqa: E402
from scipy.optimize import brentq, minimize_scalar   # noqa: E402
import glh_lib as GH   # noqa: E402  (read-only: beta_sm, sm_init, MR)

PI = math.pi
C64 = 1.0 / (64 * PI * PI)
C16 = 1.0 / (16 * PI * PI)
C32 = 1.0 / (32 * PI * PI)
MR = GH.MR
M_PHI = 1.3494e10
H_K1 = M_PHI / 2
OUTF = HERE / 'out_ref' / 'ref_ih_sm.json'


def jload(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


XE = jload(IHW / 'out' / 'ih_xi.json')['xi_eff']
SMJ = jload(IHW / 'out' / 'ih_sm.json')
RES = {}


def log(m):
    print(f'[{time.time() - t00:6.0f} s] {m}', flush=True)


def save():
    def cl(v):
        if isinstance(v, dict):
            return {str(k): cl(w) for k, w in v.items()}
        if isinstance(v, (list, tuple)):
            return [cl(w) for w in v]
        if isinstance(v, np.ndarray):
            return cl(v.tolist())
        if isinstance(v, (np.floating, np.integer)):
            return v.item()
        if isinstance(v, float) and math.isinf(v):
            return 'inf'
        return v
    OUTF.write_text(json.dumps(cl(RES), indent=1), encoding='utf-8')


def lam_obs(Mh, Mt):
    return 0.12604 - 0.00004 * (Mt - 173.34) + 0.00206 * (Mh - 125.15)


# ---------------------------------------------------------------- running (own)
class Prof:
    def __init__(self, x, xi_x, lam_x=None, lam_Mt=None, Mt=172.57, als=0.1180):
        self.x = float(x); self.Mt = Mt; self.als = als
        self.t0 = math.log(Mt); self.t1 = math.log(self.x * MR)

        def up(l):
            return solve_ivp(GH.beta_sm, (self.t0, self.t1), GH.sm_init(l, Mt=Mt, als=als), method='LSODA',
                             rtol=1e-12, atol=1e-15)
        if lam_Mt is None:
            lam_Mt = brentq(lambda l: up(l).y[4, -1] - lam_x, 0.05, 0.25, xtol=1e-14, rtol=1e-14)
        self.lam_Mt = float(lam_Mt)
        top = [float(v) for v in up(self.lam_Mt).y[:, -1]]
        self.lam_x = top[4]
        self.xi_x = float(xi_x)

        def rhs(t, z):
            g1, g2, g3, yt, lam, xi = z
            b = list(GH.beta_sm(t, z[:5]))
            return b + [C16 * (xi - 1.0 / 6.0) * (12 * lam + 6 * yt * yt - 4.5 * g2 * g2 - 0.9 * g1 * g1)]
        self.dn = solve_ivp(rhs, (self.t1, self.t0), top + [self.xi_x], method='Radau', rtol=1e-11, atol=1e-14,
                            dense_output=True)
        self.Mh = 125.15 + (self.lam_Mt - 0.12604 + 0.00004 * (Mt - 173.34)) / 0.00206

    def c(self, t):
        return self.dn.sol(t)

    def lambda_I(self):
        ts = np.linspace(self.t0 + 1e-9, self.t1 - 1e-9, 4000)
        lam = self.c(ts)[4]
        k = np.where((lam[:-1] > 0) & (lam[1:] <= 0))[0]
        if len(k) == 0:
            return None
        i = k[0]
        return math.exp(brentq(lambda t: float(self.c(t)[4]), ts[i], ts[i + 1], xtol=1e-12))


# ---------------------------------------------------------------- the potential (own)
def V(h, H, P, kmu2=1.0, curved=True, extra=()):
    h = np.atleast_1d(np.asarray(h, float))
    R = 12.0 * H * H
    h2 = h * h
    mu2 = kmu2 * (h2 + R)
    lmu = np.log(mu2)
    g1, g2, g3, yt, lam, xi = P.c(0.5 * lmu)
    gw = g2 * g2; gz = gw + 0.6 * g1 * g1; ty = yt * yt
    if curved:
        sv, sg, sf, ss = R / 12.0, -R / 6.0, R / 12.0, (xi - 1.0 / 6.0) * R
    else:
        sv, sg, sf, ss = 0.0, 0.0, 0.0, xi * R

    def table(q2):
        return [(2, gw * q2 / 4 + sv, 1.5), (6, gw * q2 / 4 + sv, 5.0 / 6.0), (-2, gw * q2 / 4 + sg, 1.5),
                (1, gz * q2 / 4 + sv, 1.5), (3, gz * q2 / 4 + sv, 5.0 / 6.0), (-1, gz * q2 / 4 + sg, 1.5),
                (-12, ty * q2 / 2 + sf, 1.5), (1, 3 * lam * q2 + ss, 1.5), (3, lam * q2 + ss, 1.5)]

    def v1(q2):
        tot = np.zeros_like(h)
        for n, M2, c in table(q2):
            M2 = np.broadcast_to(np.asarray(M2, float), h.shape)
            a = np.abs(M2)
            nz = a > 0
            t = np.zeros_like(h)
            t[nz] = M2[nz] ** 2 * (np.log(a[nz]) - lmu[nz] - c)
            tot = tot + n * t
        return C64 * tot
    out = 0.5 * xi * R * h2 + 0.25 * lam * h2 * h2 + v1(h2) - v1(0.0 * h2)
    if 'a2' in extra:
        # de Sitter a2 remainders beyond the shifted M^4 terms (per real massive vector -33/2160, per Dirac fermion
        # -19/2160 with the fermion sign, per real scalar -1/2160), times R^2 ln(|M^2|/mu^2) / (32 pi^2)
        def a2(q2):
            LW = np.log(np.abs(gw * q2 / 4 + sv)) - lmu
            LZ = np.log(np.abs(gz * q2 / 4 + sv)) - lmu
            LT = np.log(np.abs(ty * q2 / 2 + sf)) - lmu
            LH = np.log(np.abs(3 * lam * q2 + ss)) - lmu
            LG = np.log(np.abs(lam * q2 + ss)) - lmu
            return C32 * R * R / 2160.0 * (-33.0 * (2 * LW + LZ) + 57.0 * LT - (LH + 3 * LG))
        out = out + a2(h2) - a2(0.0 * h2)
    if 'two_top' in extra:
        # leading two-loop top terms of the flat potential (O(g3^2 y_t^4) and O(y_t^6)), ESTIMATE
        mt2 = ty * h2 / 2
        Lt = np.log(mt2) - lmu
        out = out + C16 * C16 * (8 * g3 * g3 * mt2 * mt2 * (3 * Lt * Lt - 8 * Lt + 9)
                                 - 1.5 * ty * mt2 * mt2 * (3 * Lt * Lt - 16 * Lt + 23 + PI * PI / 3))
    return out


# ---------------------------------------------------------------- stationary points from V itself (own)
def extrema(Vf, lo, hi, n=20001):
    lg = np.linspace(math.log(lo), math.log(hi), n)
    v = Vf(np.exp(lg))
    d = np.diff(v)
    out = dict(h_min=None, h_bar=None, V_min=None, V_bar=None, kind=None)
    f1 = lambda q: float(Vf(np.array([math.exp(q)]))[0])
    if d[0] > 0:
        imin = 0; out['h_min'] = 0.0; out['V_min'] = 0.0
    else:
        k = np.where((d[:-1] < 0) & (d[1:] >= 0))[0]
        if len(k) == 0:
            out['kind'] = 'no minimum'
            return out
        imin = k[0] + 1
        r = minimize_scalar(f1, bounds=(lg[imin - 1], lg[imin + 1]), method='bounded', options=dict(xatol=1e-12))
        out['h_min'] = math.exp(r.x); out['V_min'] = float(r.fun)
    k = np.where((d[imin:-1] > 0) & (d[imin + 1:] <= 0))[0]
    if len(k) == 0:
        out['kind'] = 'no barrier'
        return out
    j = imin + k[0] + 1
    r = minimize_scalar(lambda q: -f1(q), bounds=(lg[j - 1], lg[j + 1]), method='bounded', options=dict(xatol=1e-12))
    out['h_bar'] = math.exp(r.x); out['V_bar'] = -float(r.fun); out['kind'] = 'barrier'
    return out


def Bst(H, P, kmu2=1.0, curved=True, extra=(), measure=False):
    st = extrema(lambda h: V(h, H, P, kmu2, curved, extra), 1e-2 * H, 0.2 * P.x * MR)
    if st['kind'] == 'no minimum':
        st['B'] = 0.0
    elif st['kind'] == 'no barrier':
        st['B'] = math.inf
    else:
        st['B'] = 8 * PI * PI * (st['V_bar'] - st['V_min']) / (3 * H ** 4)
        if measure and st['h_min'] > 0:
            st['B'] -= 3 * math.log(st['h_bar'] / st['h_min'])
    return st


def Hscan(P, kmu2=1.0, curved=True, Bc=180.0, extra=(), measure=False, lo=1e8, hi=3e11, n=61):
    Hs = np.exp(np.linspace(math.log(lo), math.log(hi), n))
    Bs = [Bst(H, P, kmu2, curved, extra, measure)['B'] for H in Hs]
    mono = all((Bs[i + 1] <= Bs[i] + 1e-9) or math.isinf(Bs[i]) for i in range(n - 1))
    ok = [i for i in range(n) if Bs[i] >= Bc]
    res = dict(monotonic=mono, flags=[])
    if not ok or max(ok) == n - 1:
        res['flags'].append('H_max outside the scan')
        res['H_max'] = None
    else:
        i = max(ok)
        f = lambda lh: min(Bst(math.exp(lh), P, kmu2, curved, extra, measure)['B'], 1e12) - Bc
        res['H_max'] = math.exp(brentq(f, math.log(Hs[i]), math.log(Hs[i + 1]), xtol=1e-11))
    okc = [i for i in range(n) if Bs[i] > 0]
    if not okc or max(okc) == n - 1:
        res['H_cl'] = None
    else:
        a, b = math.log(Hs[max(okc)]), math.log(Hs[max(okc) + 1])
        while b - a > 1e-9:
            m = 0.5 * (a + b)
            if Bst(math.exp(m), P, kmu2, curved, extra, measure)['B'] > 0:
                a = m
            else:
                b = m
        res['H_cl'] = math.exp(0.5 * (a + b))
    return res


def lambda_eff(P):
    Vf = lambda h: V(h, 0.0, P)
    lg = np.linspace(math.log(1e6), math.log(0.2 * P.x * MR), 8000)
    v = Vf(np.exp(lg))
    k = np.where((v[:-1] >= 0) & (v[1:] < 0))[0]
    if len(k) == 0:
        return None
    i = k[0]
    return math.exp(brentq(lambda q: float(Vf(np.array([math.exp(q)]))[0]), lg[i], lg[i + 1], xtol=1e-12))


def flat_top(P):
    st = extrema(lambda h: V(h, 0.0, P), 1e6, 0.2 * P.x * MR)
    return st['h_bar']


# ---------------------------------------------------------------- profiles of the frozen cases
def prof_case(match='two_x1', way='i', Mt=172.57, als=0.1180, thr=True, xi_override=None, Mh=125.20, dlam=0.0):
    m = XE[match]
    xi = xi_override if xi_override is not None else (m['xi_eff'] if thr else m['xi_tree'])
    if way == 'i':
        return Prof(m['x'], xi, lam_x=m['lam'], Mt=Mt, als=als)
    return Prof(m['x'], xi, lam_Mt=lam_obs(Mh, Mt) + dlam, Mt=Mt, als=als)
