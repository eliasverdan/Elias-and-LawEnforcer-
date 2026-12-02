"""Scoping FNS: the Standard-Model side with N families (machinery; standard library + numpy/scipy only).

Convention (declared in REPORT.txt): the data are the record's MS-bar couplings at M_t = 172.57 GeV (Buttazzo et al.
fits, as glh_lib.sm_init). A family that is added (N > 3) or removed (N < 3) changes the running above M_Z = 91.188
GeV; between M_Z and M_t this is put in as the one-loop shift of 1/alpha_i by -(N - 3) (2 / 3 pi) ln(M_t / M_Z).
Added families have zero Yukawa couplings. The third family (t, b, tau) is always kept.

Family-number dependence of the two-loop SM beta functions (N = n_g; one Higgs doublet; g1 GUT-normalised,
gp^2 = 3/5 g1^2), checked at N = 3 against glh_lib.beta_sm and p04_matching_scale.py's coefficients:
  one loop    b = (4N/3 + 1/10, 4N/3 - 43/6, 4N/3 - 11)
  two loop    b_ij = diag(0, -136/3, -102) + N [[19/15, 3/5, 44/15], [1/5, 49/3, 4], [11/30, 3/2, 76/3]]
                     + [[9/50, 9/10, 0], [3/10, 13/6, 0], [0, 0, 0]]
  y_t two loop: gp^4 (1/8 + 145 N / 81), -(35/4 - N) g2^4, -(404/3 - 80 N / 9) g3^4
  lambda two loop: lam [-(313/8 - 10 N) g2^4 + (229/24 + 50 N / 9) gp^4],
                   (497/8 - 8 N)/2 g2^6 - (97/24 + 8 N / 3)/2 g2^4 gp^2 - (239/24 + 40 N / 9)/2 g2^2 gp^4
                   - (59/24 + 40 N / 9)/2 gp^6
"""
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

PI = math.pi; k1 = 1 / (16 * PI * PI); K = 16 * PI * PI
MT = 172.57; MZ = 91.1880
MR3 = 4.518000e13
G0_3 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}
V_EW = 174.104
YT3 = 0.458480; YB3 = 1.099884 / V_EW; YTAU3 = 1.700188 / V_EW
PER_FAMILY = 2 / (3 * PI)          # d(1/alpha_i)/d ln mu per family, every factor, one loop


def b1_sm(N):
    return np.array([4 * N / 3 + 1 / 10, 4 * N / 3 - 43 / 6, 4 * N / 3 - 11.0])


def b2_sm(N):
    return (np.diag([0.0, -136 / 3, -102.0]) + N * np.array([[19 / 15, 3 / 5, 44 / 15], [1 / 5, 49 / 3, 4.0],
                                                           [11 / 30, 3 / 2, 76 / 3]])
            + np.array([[9 / 50, 9 / 10, 0.0], [3 / 10, 13 / 6, 0.0], [0.0, 0.0, 0.0]]))


CT = np.array([17 / 10, 3 / 2, 2.0])


def beta_sm_N(t, y, N=3):
    """glh_lib.beta_sm with the family number N (state [g1, g2, g3, yt, lam]); equal to it at N = 3."""
    g1, g2, g3, yt, lam = y
    g12, g22, g32, yt2 = g1 * g1, g2 * g2, g3 * g3, yt * yt; gp2 = 0.6 * g12; k2 = k1 * k1
    b = b1_sm(N); B = b2_sm(N); gsq = np.array([g12, g22, g32])
    b1 = k1 * b[0] * g1 ** 3 + k2 * g1 ** 3 * (B[0] @ gsq - CT[0] * yt2)
    b2 = k1 * b[1] * g2 ** 3 + k2 * g2 ** 3 * (B[1] @ gsq - CT[1] * yt2)
    b3 = k1 * b[2] * g3 ** 3 + k2 * g3 ** 3 * (B[2] @ gsq - CT[2] * yt2)
    byt = k1 * yt * (4.5 * yt2 - 8 * g32 - 2.25 * g22 - 17 / 12 * gp2) + k2 * yt * (
        -12 * yt2 ** 2 + yt2 * (131 / 16 * gp2 + 225 / 16 * g22 + 36 * g32 - 12 * lam) + 6 * lam ** 2
        + (1 / 8 + 145 * N / 81) * gp2 ** 2 - 3 / 4 * gp2 * g22 + 19 / 9 * gp2 * g32 - (35 / 4 - N) * g22 ** 2
        + 9 * g22 * g32 - (404 / 3 - 80 * N / 9) * g32 ** 2)
    bl = k1 * (24 * lam ** 2 - 6 * yt2 ** 2 + 12 * lam * yt2 - 9 * lam * g22 - 3 * lam * gp2
               + 3 / 8 * (2 * g22 ** 2 + (g22 + gp2) ** 2)) \
        + k2 * (-312 * lam ** 3 - 144 * lam ** 2 * yt2 + 36 * lam ** 2 * (3 * g22 + gp2) - 3 * lam * yt2 ** 2
                + 80 * lam * g32 * yt2 + lam * yt2 * (45 / 2 * g22 + 85 / 6 * gp2)
                + lam * (-(313 / 8 - 10 * N) * g22 ** 2 + 39 / 4 * g22 * gp2 + (229 / 24 + 50 * N / 9) * gp2 ** 2)
                + 30 * yt2 ** 3 - 32 * g32 * yt2 ** 2 - 8 / 3 * gp2 * yt2 ** 2
                + yt2 * (-9 / 4 * g22 ** 2 + 21 / 2 * g22 * gp2 - 19 / 4 * gp2 ** 2)
                + (497 / 8 - 8 * N) / 2 * g22 ** 3 - (97 / 24 + 8 * N / 3) / 2 * g22 ** 2 * gp2
                - (239 / 24 + 40 * N / 9) / 2 * g22 * gp2 ** 2 - (59 / 24 + 40 * N / 9) / 2 * gp2 ** 3)
    return [b1, b2, b3, byt, bl]


def sm_init_3(lam, Mt=MT, als=0.1180, MW=80.3692):
    """glh_lib.sm_init, verbatim."""
    yt = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
    g2 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
    gY = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
    g3 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
    return [math.sqrt(5 / 3) * gY, g2, g3, yt, lam]


def sm_init_N(lam, N=3, **kw):
    """the data at M_t with the M_Z -> M_t shift for N != 3 families (None if a coupling has no finite value)."""
    y = sm_init_3(lam, **kw)
    d = -(N - 3) * PER_FAMILY * math.log(MT / MZ)
    out = []
    for g in y[:3]:
        ai = 4 * PI / g ** 2 + d
        if ai <= 0:
            return None
        out.append(math.sqrt(4 * PI / ai))
    return out + y[3:]


def rhs_p04(t, y, N, loops):
    """P0.4's system (two-loop gauge, one-loop y_t), with N families."""
    g = y[:3]; yt = y[3]; g2 = g * g
    dg = b1_sm(N) * g ** 3 / K
    if loops >= 2:
        dg = dg + g ** 3 * (b2_sm(N) @ g2 - CT * yt * yt) / K ** 2
    dyt = yt * (4.5 * yt * yt - 17 / 20 * g2[0] - 9 / 4 * g2[1] - 8 * g2[2]) / K
    return np.array([*dg, dyt])


def blow(t, y, *a):
    return 3.5449 - np.abs(y[:3]).max()          # sqrt(4 pi): alpha = 1


blow.terminal = True


def matching(N, loops=2):
    """m_R(N) from 1/alpha_1 = (3/5)/alpha_2 + (2/5)/alpha_3 (P0.4, inputs B), and the couplings there.
    Returns dict(ok, mR, ainv (1, 2, 3), g0, t_pole (ln mu where a gauge coupling reaches sqrt(4 pi), or None))."""
    y0 = sm_init_N(0.126, N)
    if y0 is None:
        return dict(ok=False, why='a gauge coupling is not finite at M_t')
    y0 = y0[:4]
    sol = solve_ivp(lambda t, y: rhs_p04(t, y, N, loops), (math.log(MT), math.log(1e19)), y0, method='DOP853',
                    rtol=1e-12, atol=1e-14, dense_output=True, events=blow)
    tmax = sol.t[-1]
    tp = float(sol.t_events[0][0]) if len(sol.t_events[0]) else None

    def fn(t):
        g = sol.sol(t)[:3]
        return 1 / g[0] ** 2 - (0.6 / g[1] ** 2 + 0.4 / g[2] ** 2)
    ts = np.linspace(math.log(1e9), min(tmax, math.log(1e18)), 400)
    fv = [fn(t) for t in ts]
    tR = None
    for a, b, fa, fb in zip(ts[:-1], ts[1:], fv[:-1], fv[1:]):
        if fa * fb < 0:
            tR = brentq(fn, a, b, xtol=1e-13); break
    if tR is None:
        return dict(ok=False, why='no matching scale below the pole', t_pole=tp,
                    mu_pole=None if tp is None else math.exp(tp))
    g = sol.sol(tR)
    return dict(ok=True, mR=math.exp(tR), ainv=[float(4 * PI / x ** 2) for x in g[:3]],
                g0={'4': float(g[2]), 'L': float(g[1]), 'R': float(g[1])}, yt_1loop=float(g[3]), t_pole=tp,
                mu_pole=None if tp is None else math.exp(tp))


def yukawas_at(N, mu):
    """y_t(mu) from the two-loop system beta_sm_N (lambda(M_t) = 0.12604 - ...; its effect is two-loop), and the
    one-loop ratios y_b(mu)/y_b(M_t), y_tau(mu)/y_tau(M_t) on that background."""
    y0 = sm_init_N(0.12604 - 0.00004 * (MT - 173.34), N)

    def rhs(t, y):
        d = beta_sm_N(t, y[:5], N)
        g1, g2, g3, yt = y[0], y[1], y[2], y[3]
        dlb = k1 * (1.5 * yt * yt - 8 * g3 * g3 - 2.25 * g2 * g2 - 0.25 * g1 * g1)
        dlt = k1 * (3 * yt * yt - 2.25 * g2 * g2 - 2.25 * g1 * g1)
        return d + [dlb, dlt]
    s = solve_ivp(rhs, (math.log(MT), math.log(mu)), y0 + [0.0, 0.0], method='DOP853', rtol=1e-11, atol=1e-14)
    return dict(yt=float(s.y[3, -1]), ln_yb=float(s.y[5, -1]), ln_ytau=float(s.y[6, -1]),
                g=[float(x) for x in s.y[:3, -1]], lam=float(s.y[4, -1]))


_REF = {}


def point(N, mend='own'):
    """the matching data for N families. mend = 'own': the matching scale m_R(N); a number: that scale (the gauge
    couplings there are g4 = g3, gL = gR = g2 of the N-family two-loop run; the U(1) relation then holds only as
    well as m_R(N) equals that scale). Yukawas: the record's values at N = 3 times the ratio of the N-family and
    3-family runs. At N = 3 with mend = 'own' the record's numbers are returned unchanged (control)."""
    if 3 not in _REF:
        m3 = matching(3); _REF[3] = dict(m=m3, y=yukawas_at(3, m3['mR']))
    m = matching(N)
    if not m['ok']:
        return m
    mu = m['mR'] if mend == 'own' else float(mend)
    yk = yukawas_at(N, mu); r = _REF[3]
    if mend == 'own':
        # gauge couplings: the record's G0 times the ratio of P0.4's couplings (N over 3), so that N = 3 is exact
        g0 = {k: G0_3[k] * m['g0'][k] / r['m']['g0'][k] for k in G0_3}
        mR = MR3 * m['mR'] / r['m']['mR']
    else:
        s = solve_ivp(lambda t, y: rhs_p04(t, y, N, 2), (math.log(MT), math.log(mu)), sm_init_N(0.126, N)[:4],
                      method='DOP853', rtol=1e-12, atol=1e-14)
        s3 = solve_ivp(lambda t, y: rhs_p04(t, y, 3, 2), (math.log(MT), math.log(mu)), sm_init_N(0.126, 3)[:4],
                       method='DOP853', rtol=1e-12, atol=1e-14)
        s3R = r['m']['g0']
        # reference: the record's G0 holds at MR3; at another scale use the N-run directly, rescaled by G0/P0.4 at N=3
        g0 = {'4': float(s.y[2, -1]) * G0_3['4'] / s3R['4'], 'L': float(s.y[1, -1]) * G0_3['L'] / s3R['L']}
        g0['R'] = g0['L']; mR = mu
    y3 = yukawas_at(3, r['m']['mR'])
    return dict(ok=True, N=N, mR=mR, mR_own=MR3 * m['mR'] / r['m']['mR'], g0=g0, ainv=m['ainv'],
                yt=YT3 * yk['yt'] / y3['yt'], yb=YB3 * math.exp(yk['ln_yb'] - y3['ln_yb']),
                ytau=YTAU3 * math.exp(yk['ln_ytau'] - y3['ln_ytau']), raw=dict(matching=m, yuk=yk),
                mu_pole_sm=m['mu_pole'])


if __name__ == '__main__':
    import sys
    sys.stdout.reconfigure(encoding='utf-8')
    m3 = matching(3)
    print('control (P0.4 inputs B, two loop): m_R %.6e (record 4.518000e13); g3 %.6f (0.568090) g2 %.6f (0.540755)'
          % (m3['mR'], m3['g0']['4'], m3['g0']['L']))
    y = np.array([0.46, 0.65, 1.16, 0.93, 0.126])
    print('beta_sm_N at N = 3:', beta_sm_N(0.0, y, 3))
