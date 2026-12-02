"""rc3_escapes.py -- referee checks of the scope of part (d) and of the B3 statement (28 Oct 2026).

  X1  B3 (reflected arena, Delta V = int_0^M f(-u) K(u) du) at the physical M = 3e-4 with an ADMISSIBLE cutoff
      f(u) = (1 + eps) e^{-u} - e^{-2u}  (nu = (1+eps) delta_1 - delta_2), f > 0 on [0, inf), so pi_f > 0 at every q:
      rank one is preferred in the reflected arena for eps < ~M/3, i.e. "empty at M = 3e-4" is a property of generic
      cutoffs (f_0 = O(1)), not of B3.  The price is f_0 = eps, i.e. g^2 = pi^2/(2 f_0) huge.  Critical eps reported.
  X2  a momentum-split regulator, Tr[g(D_M^2) f(D_M^2 + D_F^2)], with g, f >= 0 smooth steps on scale 1 (no tuning to
      M): the H-density is F_h(x) = int u g(u) f(u + x) du, the SU(2)_R form factor (D_F = 0) is pi_{g f} >= 0
      everywhere, and F_h''(0) < 0, so rank one is preferred at M = 3e-4 with a healthy form factor.  (d) needs the
      weights to act trivially on the 4D factor / the regulator to be a function of the total D^2 only.
  X3  the product prescription of MONO eq:seven-seven-jtrace read literally for general f, Tr_X f(D_X^2) * Tr_F f(D_F^2):
      at constant fields the internal density is V(m) = sum_k f(m_k) (no int u du), whose shape is set by f'' not f.
      A Gaussian f > 0 prefers rank one at every small M while pi_f > 0.  (For the heat kernel the product formula is
      an identity; for other f it is not: shown.)
  X4  the bare flat (6,4) vertical operator has an infinite spectral density per unit volume: with a fibre-momentum
      cutoff R, the density of states at fixed w grows like R^8 (so rho is not a locally finite measure and the
      integrability hypothesis of (d) fails without a regularisation).
Run:  python rc3_escapes.py
"""
import numpy as np
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss

res = []


def rep(tag, ok, msg):
    res.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {tag}: {msg}")


xg, wg = leggauss(400)
xi, wxi = 0.5 * (xg + 1), 0.5 * wg


def pi_of(fun, q):
    return 4 * np.sum(wxi * xi * (1 - xi) * fun(xi * (1 - xi) * q))


def K_of(u, M, mp):
    return (M - u) - np.sum(np.maximum(np.asarray(mp)[:, None] - u[None, :], 0.0), axis=0)


M = 3e-4
spreads = {'spread': [M / 8] * 8, 'two-equal': [M / 2, M / 2] + [0] * 6, 'four-equal': [M / 4] * 4 + [0] * 4}
uu = np.linspace(0, M, 20001)

# ---------------------------------------------------------------- X1 B3 at the physical scale with a tuned admissible cutoff


def f_eps(eps):
    return lambda u: (1 + eps) * np.exp(-u) - np.exp(-2 * u)


def dV_refl(fun):
    return {k: np.trapezoid(fun(-uu) * K_of(uu, M, sp), uu) for k, sp in spreads.items()}


eps = 1e-5
fe = f_eps(eps)
dv = dV_refl(fe)
qs = np.linspace(0, 40, 801)
pimin = min(pi_of(fe, q) for q in qs)
# critical eps: largest eps with a reflected rank-one preference against the spread
lo, hi = 0.0, 1e-2
for _ in range(60):
    mid = 0.5 * (lo + hi)
    if min(dV_refl(f_eps(mid)).values()) < 0:
        lo = mid
    else:
        hi = mid
generic = {'heat e^-u': lambda u: np.exp(-u), 'e^-u cos 2u': lambda u: np.exp(-u) * np.cos(2 * u),
           '(1+u)^-3': lambda u: (1 + u) ** -3.0}
gen_dv = {k: min(dV_refl(g).values()) for k, g in generic.items()}
ok1 = min(dv.values()) < 0 and pimin > 0 and all(v > 0 for v in gen_dv.values())
rep('X1 B3 at M = 3e-4', ok1,
    f'f = (1+eps)e^-u - e^-2u, eps = {eps:g}: reflected Delta V = ' + ', '.join(f'{k} {v:+.2e}' for k, v in dv.items())
    + f' (rank one preferred); min pi_f on [0,40] = {pimin:+.3e} > 0; f_0 = eps, so g^2 = pi^2/(2 f_0) = '
    f'{np.pi ** 2 / (2 * eps):.1e}. Gap open for eps < {lo:.2e} (~M/3 = {M / 3:.1e}). Generic cutoffs (f_0 = O(1)): '
    + ', '.join(f'{k} {v:+.2e}' for k, v in gen_dv.items()) + ' (spread preferred: the LLR emptiness)')

# ---------------------------------------------------------------- X2 a momentum-split regulator, untuned


def smooth_step(c, s):
    return lambda v: 0.5 * (1 - np.tanh((np.asarray(v) - c) / s))


g = smooth_step(1.0, 0.3)       # cuts the 4D momenta u = p^2/Lambda^2 at 1
fs = smooth_step(1.0, 0.3)      # the spectral cutoff on the total u + x


def F_h(x):
    return quad(lambda u: u * g(u) * fs(u + x), 0, 12, epsabs=1e-14, epsrel=1e-12, limit=400)[0]


def F_h2(x):          # second derivative under the integral (f'' analytic)
    s, c = 0.3, 1.0

    def fpp(v):
        t = np.tanh((v - c) / s)
        return (1 - t ** 2) * t / s ** 2          # d^2/dv^2 of 0.5(1 - tanh((v-c)/s))
    return quad(lambda u: u * g(u) * fpp(u + x), 0, 12, epsabs=1e-14, epsrel=1e-12, limit=400)[0]


Vr = F_h(M) + 7 * F_h(0.0)
Vs = 8 * F_h(M / 8)
V2 = 2 * F_h(M / 2) + 6 * F_h(0.0)
gf = lambda u: g(u) * fs(u)
pimin2 = min(pi_of(gf, q) for q in np.linspace(0, 40, 801))
Fpp0 = F_h2(0.0)
ok2 = Vr < Vs and Vr < V2 and pimin2 > 0 and Fpp0 < 0
rep('X2 momentum-split regulator', ok2,
    f'g = f = smooth step at 1 (width 0.3), both >= 0: F_h\'\'(0) = {Fpp0:+.4f} < 0; at M = 3e-4 V(rank one) - '
    f'V(spread) = {Vr - Vs:+.3e}, - V(two-equal) = {Vr - V2:+.3e} (rank one preferred); the same functional\'s '
    f'form factor pi_(g f) >= {pimin2:+.3f} > 0 on [0,40] (healthy). Not covered by (d): the regulator is not a '
    f'function of the total D^2')

# ---------------------------------------------------------------- X3 the product prescription (MONO eq:seven-seven-jtrace)
fg = lambda x: np.exp(-np.asarray(x) ** 2)
Vprod = lambda m: np.sum(fg(np.asarray(m)))
ok3_rows = []
for MM in (3e-4, 1e-2, 0.3):
    r1 = Vprod([MM] + [0] * 7)
    sp = Vprod([MM / 8] * 8)
    ok3_rows.append((MM, r1 - sp))
pimin3 = min(pi_of(fg, q) for q in np.linspace(0, 40, 801))
# the product formula is an identity only for exponentials: Tr f(a + b) vs f(a) f(b)
a, b = 0.37, 0.81
heat_id = abs(np.exp(-(a + b)) - np.exp(-a) * np.exp(-b))
gauss_id = abs(fg(a + b) - fg(a) * fg(b))
ok3 = all(d < 0 for _, d in ok3_rows) and pimin3 > 0 and heat_id < 1e-15 and gauss_id > 1e-2
rep('X3 product prescription', ok3,
    'V = sum_k f(m_k) with f = exp(-x^2) > 0: V(rank one) - V(spread) = ' +
    ', '.join(f'{d:+.2e} (M={MM:g})' for MM, d in ok3_rows) + f'; pi_f >= {pimin3:+.3f} > 0. '
    f'f(a+b) = f(a) f(b): heat kernel dev {heat_id:.0e}, Gaussian dev {gauss_id:.2f} (MONO l.15101-15107 holds as an '
    f'identity only for the heat kernel)')

# ---------------------------------------------------------------- X4 density of states of the flat (6,4) vertical operator
# Q(xi) = |xi_+|^2 - |xi_-|^2 on R^{6,4}; with a = |xi_+|^2, b = |xi_-|^2 the measure is ~ a^2 b da db (up to constants);
# the density at Q = w with |xi|^2 = a + b < R^2 is  int a^2 (a - w) da over w <= a <= (R^2 + w)/2.
def dos(w, R):
    top = (R ** 2 + w) / 2
    lo_ = max(w, 0.0)
    if top <= lo_:
        return 0.0
    return quad(lambda aa: aa ** 2 * (aa - w), lo_, top)[0]


Rs = [10, 20, 40, 80]
vals = [dos(0.3, R) for R in Rs]
slopes = [np.log(vals[i + 1] / vals[i]) / np.log(Rs[i + 1] / Rs[i]) for i in range(len(Rs) - 1)]
ok4 = all(abs(s - 8) < 0.05 for s in slopes)
rep('X4 vertical density of states', ok4,
    f'density of states of the flat (6,4) operator at w = 0.3 with |xi| < R grows like R^p, p = '
    + ', '.join(f'{s:.3f}' for s in slopes) + ' (-> 8): no locally finite rho without a fibre regularisation')

print(f'\nSUMMARY rc3: {sum(res)}/{len(res)} pass')
