"""Referee W4: check of the momentum structure used in N1a.
Claim: the log-divergent part of int d^4k k_a (k+p)_b / (k^2 (k+p)^2) is proportional to (p^2 eta_ab + 2 p_a p_b).
(1) Symbolic: Euclidean large-k expansion to O(p^2), averaged over S^3: coefficient of d^4k/k^4.
(2) Numerical: Euclidean shell integral Lambda1 < |k| < Lambda2 (hyperspherical quadrature), with the p-independent part
    subtracted; compare with the predicted -(1/12)(p^2 delta + 2 p p) * 2 pi^2 log(Lambda2/Lambda1).
(3) Wick rotation for spacelike p (argued in the report): the Minkowski log structure is (p^2 eta + 2 p p)."""
import sys, math
import numpy as np
import sympy as sp
sys.stdout.reconfigure(encoding='utf-8')
# (1) symbolic
k = sp.symbols('k0:4', real=True); p = sp.symbols('p0:4', real=True); t = sp.symbols('t', positive=True)
k2 = sum(x * x for x in k); kp = sum(a * b for a, b in zip(k, p)); p2 = sum(x * x for x in p)
res = sp.zeros(4, 4)
for a in range(4):
    for b in range(4):
        expr = k[a] * (k[b] + t * p[b]) / (k2 * (k2 + 2 * t * kp + t * t * p2))
        c2 = sp.diff(expr, t, 2).subs(t, 0) / 2           # O(p^2) term
        res[a, b] = c2
# angular average over S^3 with |k| = 1: use <k_i k_j> = d_ij/4, <k_i k_j k_l k_m> = (dd+dd+dd)/24, <k^6> terms ...
# simplest exact route: average monomials of the polynomial numerator (after setting k2 = 1) by the moment formula
def s3_avg(poly_expr):
    poly = sp.Poly(sp.expand(poly_expr), *k)
    tot = 0
    for mon, coef in poly.terms():
        if any(m % 2 for m in mon):
            continue
        # <prod k_i^{2 n_i}> on S^3 = Gamma(2) prod Gamma(n_i + 1/2) / (Gamma(1/2)^4 Gamma(2 + sum n_i))
        n = [m // 2 for m in mon]
        val = sp.gamma(2) * sp.prod([sp.gamma(ni + sp.Rational(1, 2)) for ni in n]) / (sp.gamma(sp.Rational(1, 2)) ** 4 * sp.gamma(2 + sum(n)))
        tot += coef * val
    return sp.simplify(tot)
# the O(p^2) term scales as |k|^-4; times k2^4 it is a polynomial, equal to the term itself on |k| = 1
avg = sp.zeros(4, 4)
for a in range(4):
    for b in range(4):
        e = sp.expand(sp.cancel(res[a, b] * k2 ** 4))
        assert sp.Poly(e, *k).is_polynomial if hasattr(sp.Poly(e, *k), 'is_polynomial') else True
        avg[a, b] = s3_avg(e)
target = sp.Matrix(4, 4, lambda a, b: -sp.Rational(1, 12) * (p2 * (1 if a == b else 0) + 2 * p[a] * p[b]))
print('(1) symbolic: S^3 average of the O(p^2) term times k^4 equals -(1/12)(p^2 delta + 2 p p):',
      sp.simplify(avg - target) == sp.zeros(4, 4))
# (2) numerical shell integral
def s3_quadrature(n1=24, n2=24, n3=48):
    # hyperspherical: k = (cos c, sin c cos th, sin c sin th cos ph, sin c sin th sin ph), weight sin^2 c sin th
    xc, wc = np.polynomial.legendre.leggauss(n1); c = (xc + 1) * math.pi / 2; wc = wc * math.pi / 2
    xt, wt = np.polynomial.legendre.leggauss(n2); th = (xt + 1) * math.pi / 2; wt = wt * math.pi / 2
    ph = np.arange(n3) * 2 * math.pi / n3; wp = np.full(n3, 2 * math.pi / n3)
    C, TH, PH = np.meshgrid(c, th, ph, indexing='ij')
    W = (wc[:, None, None] * wt[None, :, None] * wp[None, None, :]) * np.sin(C) ** 2 * np.sin(TH)
    pts = np.stack([np.cos(C), np.sin(C) * np.cos(TH), np.sin(C) * np.sin(TH) * np.cos(PH), np.sin(C) * np.sin(TH) * np.sin(PH)], -1)
    return pts.reshape(-1, 4), W.reshape(-1)
pts, W = s3_quadrature()
print(f'   S^3 quadrature total weight {W.sum():.10f} (2 pi^2 = {2 * math.pi ** 2:.10f})')
pv = np.array([0.3, -0.2, 0.5, 0.1])
L1, L2 = 50.0, 400.0
xr, wr = np.polynomial.legendre.leggauss(200)
u = (xr + 1) / 2 * math.log(L2 / L1) + math.log(L1); wu = wr / 2 * math.log(L2 / L1)        # k = e^u
I = np.zeros((4, 4))
for uu, ww in zip(u, wu):
    kk = math.exp(uu) * pts
    kpp = kk + pv
    k2v = (kk * kk).sum(1); kp2v = (kpp * kpp).sum(1)
    f = np.einsum('na,nb->nab', kk, kpp) / (k2v * kp2v)[:, None, None] - np.einsum('na,nb->nab', kk, kk) / (k2v ** 2)[:, None, None]
    I += ww * math.exp(4 * uu) * np.einsum('n,nab->ab', W, f)                 # d^4k = k^3 dk dOmega = k^4 du dOmega
pred = -(1 / 12) * ((pv @ pv) * np.eye(4) + 2 * np.outer(pv, pv)) * 2 * math.pi ** 2 * math.log(L2 / L1)
print('(2) numerical shell integral vs prediction (max relative deviation):', f'{np.abs(I - pred).max() / np.abs(pred).max():.2e}')
print('    numerical:\n', np.round(I, 6), '\n    predicted:\n', np.round(pred, 6))
print('(3) Wick rotation for spacelike p (report): Euclidean -(1/12)(p_E^2 delta + 2pp) -> Minkowski ~ (p^2 eta_ab + 2 p_a p_b).')
