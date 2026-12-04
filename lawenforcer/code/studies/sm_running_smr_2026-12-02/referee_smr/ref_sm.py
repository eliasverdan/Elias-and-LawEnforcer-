"""Referee SMR: own SM-side implementation (no import of the record's libraries).
Two-loop SM RGEs (MS-bar; lambda normalised V = lambda |H|^4 = lambda h^4/4), Buttazzo et al. 2013 NNLO fits at M_t as
the record's input convention, one-loop xi running, the curved-space one-loop potential (Markkanen, Nurmi, Rajantie,
Stopyra 2018, Landau gauge), a stationary-point finder, B = 8 pi^2 dV/(3 H^4), Lambda_I, thermal functions, matter-
dominated reheating and the post-inflation homogeneous evolution of PROTOCOL_SMR Q3(c)."""
import math
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline

PI = math.pi
MR = 4.518e13
MP = 2.435e18
L16 = 1.0 / (16 * PI ** 2)
L64 = 1.0 / (64 * PI ** 2)
MT, ALS, MW = 172.57, 0.1180, 80.3692
GSTAR = 106.75


def couplings_at_mt(lam, Mt=MT, als=ALS, mw=MW):
    # Buttazzo et al. (1307.3536) eq. 58-61 style fits (the record's input convention)
    yt = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
    g2 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (mw - 80.384) / 0.014
    gy = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (mw - 80.384) / 0.014
    g3 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
    return np.array([gy, g2, g3, yt, lam])   # NB hypercharge g' (not GUT normalised) here


def lam_mt_from_mh(Mh, Mt=MT):
    return 0.12604 + 0.00206 * (Mh - 125.15) - 0.00004 * (Mt - 173.34)


def mh_from_lam_mt(l, Mt=MT):
    return 125.15 + (l - 0.12604 + 0.00004 * (Mt - 173.34)) / 0.00206


def betas(t, c):
    """two-loop SM, written in g' (hypercharge) normalisation. Sources: Machacek-Vaughn / Luo-Wang-Xiao, as tabulated in
    Buttazzo et al. App. A (one- and two-loop parts only)."""
    gp, g2, g3, yt, lam = c
    a, b, s, y = gp * gp, g2 * g2, g3 * g3, yt * yt
    k1, k2 = L16, L16 * L16
    # gauge: in GUT normalisation b1 = 41/10, b_ij (199/50 27/10 44/5 / 9/10 35/6 12 / 11/10 9/2 -26), yuk (17/10 3/2 2)
    g1 = math.sqrt(5.0 / 3.0) * gp; g1s = g1 * g1
    b_g1 = k1 * 41 / 10 * g1 ** 3 + k2 * g1 ** 3 * (199 / 50 * g1s + 27 / 10 * b + 44 / 5 * s - 17 / 10 * y)
    b_gp = b_g1 * math.sqrt(3.0 / 5.0)
    b_g2 = -k1 * 19 / 6 * g2 ** 3 + k2 * g2 ** 3 * (9 / 10 * g1s + 35 / 6 * b + 12 * s - 3 / 2 * y)
    b_g3 = -k1 * 7 * g3 ** 3 + k2 * g3 ** 3 * (11 / 10 * g1s + 9 / 2 * b - 26 * s - 2 * y)
    b_yt = k1 * yt * (9 / 2 * y - 8 * s - 9 / 4 * b - 17 / 12 * a) + k2 * yt * (
        -12 * y * y + y * (131 / 16 * a + 225 / 16 * b + 36 * s - 12 * lam) + 6 * lam * lam
        + 1187 / 216 * a * a - 3 / 4 * a * b + 19 / 9 * a * s - 23 / 4 * b * b + 9 * b * s - 108 * s * s)
    b_l1 = 24 * lam ** 2 - 6 * y * y + 12 * lam * y - 9 * lam * b - 3 * lam * a + 3 / 8 * (2 * b * b + (a + b) ** 2)
    b_l2 = (-312 * lam ** 3 - 144 * lam ** 2 * y + 36 * lam ** 2 * (3 * b + a) - 3 * lam * y * y + 80 * lam * s * y
            + lam * y * (45 / 2 * b + 85 / 6 * a) + lam * (-73 / 8 * b * b + 39 / 4 * a * b + 629 / 24 * a * a)
            + 30 * y ** 3 - 32 * s * y * y - 8 / 3 * a * y * y + y * (-9 / 4 * b * b + 21 / 2 * a * b - 19 / 4 * a * a)
            + 305 / 16 * b ** 3 - 289 / 48 * b * b * a - 559 / 48 * b * a * a - 379 / 48 * a ** 3)
    return [b_gp, b_g2, b_g3, b_yt, k1 * b_l1 + k2 * b_l2]


class Prof:
    """couplings on [M_t, x m_R]; way 'i': lambda(x m_R) = lam_x; way 'ii': lambda(M_t) from M_h. xi(mu) run down from
    xi_x at x m_R with the one-loop beta."""

    def __init__(self, x, xi_x, lam_x=None, Mh=None, npts=4000):
        self.mu1 = x * MR; self.t0 = math.log(MT); self.t1 = math.log(self.mu1)
        run = lambda l: solve_ivp(betas, (self.t0, self.t1), couplings_at_mt(l), method='RK45', rtol=1e-10, atol=1e-13,
                                  dense_output=True)
        if lam_x is not None:
            self.lam_mt = brentq(lambda l: run(l).y[4, -1] - lam_x, 0.05, 0.3, xtol=1e-13)
        else:
            self.lam_mt = lam_mt_from_mh(Mh)
        sol = run(self.lam_mt)
        self.Mh = mh_from_lam_mt(self.lam_mt)
        ts = np.linspace(self.t0, self.t1, npts)
        Y = sol.sol(ts)
        self.lam_x = float(Y[4, -1])
        self.sp = [CubicSpline(ts, Y[i]) for i in range(5)]

        def dxi(t, z):
            gp, g2, g3, yt, lam = [f(t) for f in self.sp]
            return [(z[0] - 1 / 6) * L16 * (12 * lam + 6 * yt * yt - 9 / 2 * g2 * g2 - 3 / 2 * gp * gp)]
        xs = solve_ivp(dxi, (self.t1, self.t0), [xi_x], rtol=1e-11, atol=1e-14, dense_output=True)
        self.spx = CubicSpline(ts, xs.sol(ts)[0])
        self.clamped = 0

    def c(self, t):
        t = np.asarray(t, float)
        if np.any(t > self.t1 + 1e-9):
            self.clamped += 1
        t = np.clip(t, self.t0, self.t1)
        gp, g2, g3, yt, lam = [f(t) for f in self.sp]
        return gp * gp, g2 * g2, yt * yt, lam, self.spx(t)

    def lambda_I(self):
        ts = np.linspace(math.log(200.0), self.t1, 2000)
        v = self.sp[4](ts)
        i = np.where((v[:-1] > 0) & (v[1:] <= 0))[0]
        if not len(i):
            return None
        return math.exp(brentq(lambda t: float(self.sp[4](t)), ts[i[0]], ts[i[0] + 1], xtol=1e-12))


def cw(h2, R, mu2, a, b, y, lam, xi):
    """sum_i n_i M_i^4 (ln|M_i^2|/mu^2 - c_i) / (64 pi^2), Markkanen et al. Table 1 (Landau gauge, R^2 log terms dropped).
    a = g'^2, b = g2^2, y = yt^2."""
    mW = b * h2 / 4; mZ = (a + b) * h2 / 4; mt = y * h2 / 2; mh = 3 * lam * h2; mG = lam * h2
    terms = [(2, mW + R / 12, 1.5), (6, mW + R / 12, 5 / 6), (-2, mW - R / 6, 1.5),
             (1, mZ + R / 12, 1.5), (3, mZ + R / 12, 5 / 6), (-1, mZ - R / 6, 1.5),
             (-12, mt + R / 12, 1.5), (1, mh + (xi - 1 / 6) * R, 1.5), (3, mG + (xi - 1 / 6) * R, 1.5)]
    s = 0.0
    for n, M2, cc in terms:
        M2 = np.asarray(M2, float) * np.ones_like(np.asarray(mu2, float))
        A = np.abs(M2); ok = A > 0
        s = s + n * np.where(ok, M2 * M2 * (np.log(np.where(ok, A, 1.0) / mu2) - cc), 0.0)
    return L64 * s


def V(h, R, P, T=0.0, therm=None):
    h = np.asarray(h, float); h2 = h * h
    mu2 = h2 + R + T * T
    mu2 = np.maximum(mu2, MT * MT)
    a, b, y, lam, xi = P.c(0.5 * np.log(mu2))
    v = 0.5 * xi * R * h2 + 0.25 * lam * h2 * h2 + cw(h2, R, mu2, a, b, y, lam, xi) - cw(0 * h2, R, mu2, a, b, y, lam, xi)
    if T > 0 and therm is not None:
        v = v + therm(h2, T, a, b, y, lam) - therm(0 * h2, T, a, b, y, lam)
    return v


def stationary(Vf, hlo, hhi, n=6000):
    ln = np.linspace(math.log(hlo), math.log(hhi), n)
    d = 1e-4
    D = (Vf(np.exp(ln + d)) - Vf(np.exp(ln - d))) / (2 * d)
    Df = lambda l: float((Vf(np.array([math.exp(l + d)])) - Vf(np.array([math.exp(l - d)])))[0] / (2 * d))
    if D[0] > 0:
        i0 = 0; hmin = 0.0; Vmin = 0.0
    else:
        idx = np.where((D[:-1] < 0) & (D[1:] >= 0))[0]
        if not len(idx):
            return dict(kind='no minimum', dV=None)
        i0 = idx[0] + 1; lm = brentq(Df, ln[idx[0]], ln[idx[0] + 1], xtol=1e-12)
        hmin = math.exp(lm); Vmin = float(Vf(np.array([hmin]))[0])
    idx = np.where((D[i0:-1] > 0) & (D[i0 + 1:] <= 0))[0]
    if not len(idx):
        return dict(kind='no barrier', dV=float('inf'), h_min=hmin)
    j = i0 + idx[0]
    lb = brentq(Df, ln[j], ln[j + 1], xtol=1e-12)
    hb = math.exp(lb); Vb = float(Vf(np.array([hb]))[0])
    return dict(kind='barrier', h_min=hmin, V_min=Vmin, h_bar=hb, V_bar=Vb, dV=Vb - Vmin)


def B_of(H, P):
    R = 12 * H * H
    st = stationary(lambda h: V(h, R, P), 1e-2 * H, 0.2 * P.mu1)
    if st['dV'] is None:
        return 0.0, st
    if math.isinf(st['dV']):
        return float('inf'), st
    return 8 * PI ** 2 * st['dV'] / (3 * H ** 4), st


def H_max(P, Bc=180.0, lo=1e8, hi=1e11):
    f = lambda lh: B_of(math.exp(lh), P)[0] - Bc
    # bracket on a coarse grid from below
    ls = np.linspace(math.log(lo), math.log(hi), 41)
    vals = [f(l) for l in ls]
    for i in range(len(ls) - 1):
        if vals[i] >= 0 > vals[i + 1]:
            a, b = ls[i], ls[i + 1]
            while b - a > 1e-7:
                m = 0.5 * (a + b)
                if f(m) >= 0:
                    a = m
                else:
                    b = m
            return math.exp(0.5 * (a + b))
    return None


# ---------------------------------------------------------------- thermal functions (own tables, log-spaced in y)
def _jb(y):
    return quad(lambda u: u * u * math.log1p(-math.exp(-math.sqrt(u * u + y))) if (u * u + y) > 0 else 0.0,
                0, 80, limit=500, epsabs=1e-14)[0]


def _jf(y):
    return quad(lambda u: u * u * math.log1p(math.exp(-math.sqrt(u * u + y))), 0, 80, limit=500, epsabs=1e-14)[0]


class Thermal:
    def __init__(self):
        ys = np.concatenate([[0.0], np.logspace(-6, math.log10(2000), 700)])
        self.ymax = 2000
        self.B = CubicSpline(ys, [_jb(v) for v in ys])
        self.F = CubicSpline(ys, [_jf(v) for v in ys])

    def jb(self, y):
        y = np.clip(y, 0, None); return np.where(y < self.ymax, self.B(np.minimum(y, self.ymax)), 0.0)

    def jf(self, y):
        y = np.clip(y, 0, None); return np.where(y < self.ymax, self.F(np.minimum(y, self.ymax)), 0.0)

    def __call__(self, h2, T, a, b, y, lam):
        T2 = T * T
        mW = b * h2 / 4; mZ = (a + b) * h2 / 4; mt = y * h2 / 2
        mh = np.maximum(3 * lam * h2, 0); mG = np.maximum(lam * h2, 0)
        return T2 * T2 / (2 * PI ** 2) * (6 * self.jb(mW / T2) + 3 * self.jb(mZ / T2) + self.jb(mh / T2)
                                          + 3 * self.jb(mG / T2) - 12 * self.jf(mt / T2))


# ---------------------------------------------------------------- reheating and the post-inflation run
def gamma_of(TRH):
    return math.sqrt(PI ** 2 * GSTAR / 90) * TRH ** 2 / MP


def T_of_N(N, He, TRH):
    G = gamma_of(TRH)
    rho = 0.4 * (G / He) * 3 * MP ** 2 * He ** 2 * (math.exp(-1.5 * N) - math.exp(-4 * N))
    return (30 * max(rho, 0) / (PI ** 2 * GSTAR)) ** 0.25


def Tmax(He, TRH):
    return T_of_N(0.4 * math.log(8 / 3), He, TRH)


def TRH_for_Tmax(He, Tm):
    return math.exp(brentq(lambda lt: math.log(Tmax(He, math.exp(lt)) / Tm), math.log(1e3), math.log(1e16)))


def post_run(P, th, He, xi, h0, TRH, flat, Ncap=12.0, Rfac=3.0, thermal=True, ffall=0.6):
    nu = math.sqrt(max(2.25 - 12 * xi, 0))
    hfall = ffall * P.mu1

    def dV(h, R, T):
        e = 1e-6 * abs(h) + 1.0
        v = V(np.array([h + e, h - e]), R, P, T, th if thermal else None)
        return (v[0] - v[1]) / (2 * e)

    def rhs(N, z):
        H = He * math.exp(-1.5 * N)
        T = T_of_N(N, He, TRH) if thermal else 0.0
        return [z[1], -1.5 * z[1] - dV(z[0], Rfac * H * H, T) / (H * H)]

    def big(N, z):
        return abs(z[0]) - hfall
    big.terminal = True
    z = [h0, -(1.5 - nu) * h0]; N = 0.0
    while N < Ncap:
        s = solve_ivp(rhs, (N, N + 0.5), z, method='RK45', rtol=1e-7, atol=1e-3 * abs(h0), events=big)
        if s.status == 1:
            return 'fell', N
        z = list(s.y[:, -1]); N += 0.5
        H = He * math.exp(-1.5 * N); T = T_of_N(N, He, TRH) if thermal else 0.0
        E = 0.5 * (H * z[1]) ** 2 + float(V(np.array([z[0]]), Rfac * H * H, P, T, th if thermal else None)[0])
        if abs(z[0]) < flat['h_bar'] and E < flat['V_bar']:
            return 'safe', N
    return 'undecided', N


def h_crit(P, th, He, xi, TRH, flat, iters=12, thermal=True, lo=1e10, fhi=0.5):
    hi = fhi * P.mu1
    ff = max(0.6, 1.2 * fhi)
    pr = post_run
    post_run_ = lambda *a, **k: pr(*a, ffall=ff, **k)
    if post_run_(P, th, He, xi, hi, TRH, flat, thermal=thermal)[0] == 'safe':
        return hi, '>=edge'
    if post_run_(P, th, He, xi, lo, TRH, flat, thermal=thermal)[0] != 'safe':
        return lo, '<=lo'
    a, b = math.log(lo), math.log(hi)
    for _ in range(iters):
        m = 0.5 * (a + b)
        if post_run_(P, th, He, xi, math.exp(m), TRH, flat, thermal=thermal)[0] == 'safe':
            a = m
        else:
            b = m
    return math.exp(0.5 * (a + b)), 'bisect'


def flat_barrier(P):
    st = stationary(lambda h: V(h, 0.0, P), 1e3, 0.2 * P.mu1)
    return st
