"""V2 item 4: the Lorentzian lock's hypothesis (RS rem:lockscope (iii) vs LK rem:lorentzian-lock).

One-sided class f(x) = int_0^inf phi(t) exp(-i t x) dt. For phi = t^n e^{-t}: f(x) = n!/(1 + i x)^{n+1}.
Real-part rule g_theta = Re(i e^{i theta} f). Checks:
 (1) int_0^X u |g_theta(u)| du converges iff n >= 2 (phi vanishing to second order), for every theta.
     CONTROL: n = 0 and n = 1 must diverge (growth with X), n = 2 must converge.
 (2) the Lorentzian constant-mass density's proper-time integral int_eps^1 phi(t) t^-2 dt diverges as eps -> 0
     for n = 0, 1 and converges for n = 2 (Lemma W's representation, RESULTS_2026-09-26 sec. 2.1).
 (3) the equal-norm difference int_0^M K(u) g(u) du (thm:lock's form) is finite for n = 0 as well, and is
     unchanged when g is altered beyond M (truncation argument): the lock's conclusion only sees g on [0, M].
"""
import math
import numpy as np
from scipy import integrate

out = []


def p(s=""):
    print(s)
    out.append(s)


def f(x, n):
    return math.factorial(n) / (1 + 1j * x) ** (n + 1)


def g(x, n, th):
    return (1j * np.exp(1j * th) * f(x, n)).real


p("(1) int_0^X u|g_theta(u)| du for X = 1e2, 1e3, 1e4 (theta = 0, pi/4, pi/2):")
for n in (0, 1, 2):
    row = []
    for th in (0.0, math.pi / 4, math.pi / 2):
        vals = []
        for X in (1e2, 1e3, 1e4):
            v, _ = integrate.quad(lambda u: u * abs(g(u, n, th)), 0, X, limit=2000)
            vals.append(v)
        row.append(vals)
    grows = any((r[2] - r[1]) > 0.05 * r[2] for r in row)   # catches log growth per decade too
    p("  n = %d: %s  -> %s" % (n, "; ".join("[%.3g, %.3g, %.3g]" % tuple(r) for r in row),
                               "DIVERGES (hypothesis of thm:lock fails)" if grows else "converges"))
p("  CONTROL: n = 0, 1 must diverge and n = 2 converge (phi(0) = phi'(0) = 0 is the condition)")
p("")
p("(2) Lemma W proper-time integral int_eps^1 phi(t) t^-2 dt, eps = 1e-2, 1e-4, 1e-6:")
for n in (0, 1, 2):
    vals = [integrate.quad(lambda s: math.exp(s) ** n * math.exp(-math.exp(s)) * math.exp(-s), math.log(eps), 0.0, limit=500)[0]
            for eps in (1e-2, 1e-4, 1e-6)]   # t = e^s: int phi(t) t^-2 dt = int phi(e^s) e^-s ds
    p("  n = %d: %s -> %s" % (n, ["%.4g" % v for v in vals],
                              "diverges" if (vals[2] - vals[1]) > 0.05 * vals[2] else "converges"))
p("")
# (3) truncation argument: K(u) = (M - u)_+ - sum_k (m'_k - u)_+ for an equal-norm spread
M = 0.3
mp = np.array([0.1, 0.1, 0.05, 0.05, 0.0, 0.0, 0.0, 0.0])   # sum = 0.3
K = lambda u: max(M - u, 0) - np.sum(np.maximum(mp - u, 0))
for n in (0, 2):
    for th in (0.0, math.pi / 2):
        d1 = integrate.quad(lambda u: K(u) * g(u, n, th), 0, M, points=[0.05, 0.1], limit=200)[0]
        # alter g beyond M (multiply by exp(-(u-M)^2 * 50) there): the difference cannot change
        gt = lambda u: g(u, n, th) * (1.0 if u <= M else math.exp(-50 * (u - M) ** 2))
        d2 = integrate.quad(lambda u: K(u) * gt(u), 0, 5, points=[0.05, 0.1, M], limit=400)[0]
        p("(3) n = %d theta = %.2f: int K g = %+.6e ; with g altered beyond M: %+.6e (equal: %s)"
          % (n, th, d1, d2, abs(d1 - d2) < 1e-12))
p("    K >= 0 on [0, M] and K = 0 beyond M, so the rank-one-minus-spread comparison and pi_g on (0, 4M] see g only on")
p("    [0, M]; replacing g beyond M by a fast-decaying tail makes thm:lock's hypothesis hold without changing either.")

with open(__file__.replace(".py", "_output.txt"), "w") as fh:
    fh.write("\n".join(out) + "\n")
