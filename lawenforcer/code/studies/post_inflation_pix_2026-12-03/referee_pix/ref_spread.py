"""Referee PIX, check 5: own Bunch-Davies spread at the end of a plateau inflation (own background, own mode solver).
m^2 = xi R, R = 6 H^2 (2 - eps). Modes x = k / (a_end H_end) in [1e-4, 1], started at k/(aH) = 300; P(x) = k^3 |h|^2 / 2 pi^2;
sigma^2 = int_{x<1} P dln x (power-law tail below 1e-4). Also: constant-H de Sitter value; the variance-weighted h'/h
(Cov(h, h') / Var(h)) next to the smallest-x mode's h'/h that PIX uses as the patch's initial velocity.
Output: ref_spread_output.txt"""
import math, pathlib
import numpy as np
from scipy.integrate import solve_ivp
HERE = pathlib.Path(__file__).resolve().parent
OUT = []


def log(m):
    print(m, flush=True); OUT.append(m)


def model(kind, alpha):
    if kind == 'E':
        c = math.sqrt(2 / (3 * alpha)); V = lambda p: (1 - math.exp(-c * p)) ** 2; dV = lambda p: 2 * c * math.exp(-c * p) * (1 - math.exp(-c * p))
    elif kind == 'T':
        b = 1 / math.sqrt(6 * alpha); V = lambda p: math.tanh(b * p) ** 2; dV = lambda p: 2 * b * math.tanh(b * p) / math.cosh(b * p) ** 2
    return V, dV


def background(kind, alpha):
    V, dV = model(kind, alpha)
    # start deep on the plateau, integrate to eps = 1, keep the last 25 e-folds
    p0 = math.sqrt(alpha) * 9.0 + 4.0

    def rhs(t, y):
        p, pd, n = y; H = math.sqrt((0.5 * pd * pd + V(p)) / 3); return [pd, -3 * H * pd - dV(p), H]

    def ev(t, y):
        p, pd, _ = y; return 0.5 * pd * pd / ((0.5 * pd * pd + V(p)) / 3) - 1.0
    ev.terminal = True; ev.direction = 1
    H0 = math.sqrt(V(p0) / 3)
    s = solve_ivp(rhs, (0, 1e9), [p0, -dV(p0) / (3 * H0), 0.0], method='DOP853', rtol=1e-11, atol=1e-14, events=ev, dense_output=True)
    Ne = s.y_events[0][0][2]
    assert Ne > 26, Ne
    t = np.linspace(s.t[0], s.t_events[0][0], 200000)
    p, pd, n = s.sol(t)
    H = np.sqrt((0.5 * pd ** 2 + np.array([V(q) for q in p])) / 3)
    eps = 0.5 * pd ** 2 / H ** 2
    N = n - Ne
    k = N > -25
    return N[k], H[k], eps[k]


def spread(N, H, eps, xi, xs):
    He = H[-1]
    lnH = np.log(H)
    Hn = lambda n: math.exp(np.interp(n, N, lnH)); En = lambda n: float(np.interp(n, N, eps))
    P = []; C = []
    for x in xs:
        k = x * He
        q = lambda n: k * math.exp(-n) / Hn(n)
        lo, hi = N[0], 0.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if q(mid) > 300: lo = mid
            else: hi = mid
        Ni = lo
        a = math.exp(Ni); h0 = 1 / (a * math.sqrt(2 * k)); q0 = q(Ni)

        def rhs(n, y):
            e = En(n); qq = q(n); m = qq * qq + xi * 6 * (2 - e)
            return [y[2], y[3], -(3 - e) * y[2] - m * y[0], -(3 - e) * y[3] - m * y[1]]
        s = solve_ivp(rhs, (Ni, 0.0), [h0, 0.0, -h0, -h0 * q0], method='DOP853', rtol=1e-10, atol=1e-40)
        hr, hi_, dr, di = s.y[:, -1]
        P.append(k ** 3 * (hr * hr + hi_ * hi_) / (2 * math.pi ** 2))
        C.append(k ** 3 * (hr * dr + hi_ * di) / (2 * math.pi ** 2))
    P = np.array(P); C = np.array(C); lx = np.log(xs)
    tilt = (math.log(P[1]) - math.log(P[0])) / (lx[1] - lx[0])
    var = P[0] / tilt + np.trapz(P, lx)
    cov = C[0] / tilt + np.trapz(C, lx)
    return math.sqrt(var) / He, tilt, C[0] / P[0], cov / var


xs = np.geomspace(1e-4, 1.0, 41)
# constant H de Sitter
Nd = np.linspace(-25, 0, 2000)
for xi in (0.155, 0.16437):
    s, tl, g0, gw = spread(Nd, np.ones_like(Nd), np.zeros_like(Nd), xi, xs)
    log(f'de Sitter (constant H), xi {xi}: sigma/H {s:.4f}; tilt {tl:.3f}; h\'/h smallest x {g0:+.4f}, variance-weighted {gw:+.4f}')
for kind, alpha, xi in (('E', 1.575, 0.16437), ('E', 1.019, 0.16437), ('E', 1.865, 0.16437), ('E', 1.575, 0.14574),
                        ('T', 1.395, 0.16437)):
    N, H, eps = background(kind, alpha)
    s, tl, g0, gw = spread(N, H, eps, xi, xs)
    i1 = np.argmin(np.abs(N + 1)); i3 = np.argmin(np.abs(N + 3))
    log(f'{kind} alpha {alpha} xi {xi}: H(-1)/H_end {H[i1] / H[-1]:.3f}, H(-3)/H_end {H[i3] / H[-1]:.3f}; sigma_BD/H_end {s:.4f}; '
        f'tilt {tl:.3f}; h\'/h smallest x {g0:+.4f}, variance-weighted {gw:+.4f}')
(HERE / 'ref_spread_output.txt').write_text('\n'.join(OUT) + '\n', encoding='utf-8')
