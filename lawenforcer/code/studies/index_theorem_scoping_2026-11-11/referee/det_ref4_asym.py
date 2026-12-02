"""Referee check 4: the normalisation that DET.md leaves out.

A characteristic function's value at 0 is not fixed by its zeros (for order < 1, F(mu) = F(0) prod(1 - mu/mu_i)).
The contour-integral (Kirsten-McKane) form of Gel'fand-Yaglom gives
     log det_zeta = log F(0) - [constant term of the large-M expansion of log F(-M)],
so the 'local factor' of DET.md is exp(c0_C - c0_S).  The referee's leading WKB (see the report) predicts
  S~(-M)   ->  (3/2) rh^2 ks exp((kT + K) ell) / (2 pi sqrt(kT K) R^2 sqrt(f_R)) * kT^2/(M + 2s),
               kT = sqrt(M),  K = sqrt(-L(mu = -M)),
  Cg(-Gam) -> - rh sqrt(ks) exp(Kg ell) / (sqrt(2 pi) Kg^{3/2} R f_R^{3/4}),   Kg = sqrt(-L(g = -Gam)),
with ks = f'(r_h)/2 and ell = int_{r_h}^R dr/sqrt f.  Test: numeric/predicted -> 1 like 1 + O(1/sqrt M).
Then   det L/det G (zeta) = [S~(0)/Cg(0)] * exp(c0_C - c0_S)
                          = I'' * f_R^{3/4} / (rh sqrt(ks)) * const(lambda)     (positive on stable saddles)."""
import sys
import numpy as np
from scipy.integrate import quad
import det_lib as dl

P = lambda *a: (print(*a), sys.stdout.flush())
cases = [(1, 1.0, 1.3), (1, 1.0, 2.0), (1, 0.3, 0.42), (1, 0.3, 0.8), (1, 0.6, 2.5), (1, 2.0, 2.6)]
alphas = (-0.7, -1.0, -1.6)
Ms = (4e2, 1.6e3, 6.4e3, 2.56e4)

for (s, rh, R) in cases:
    m, f, f1 = dl.geom(s, rh)
    ks = f1(rh) / 2
    ell = quad(lambda x: 1 / np.sqrt(f(x)), rh, R, limit=200)[0]
    fR = f(R)
    for al in alphas:
        lam, kappa, sigma = dl.consts(al, s)
        rowS, rowC = [], []
        for M in Ms:
            kT = np.sqrt(M)
            K = np.sqrt((M * sigma - kappa) / (1 + lam))
            St = dl.S(-M, al, s, rh, R, ) / (-M - 2 * s)
            pred = 1.5 * rh ** 2 * ks * np.exp((kT + K) * ell) / (2 * np.pi * np.sqrt(kT * K) * R ** 2 * np.sqrt(fR)) * M / (M + 2 * s)
            rowS.append((St / pred).real)
            Kg = np.sqrt((M / 4 - kappa) / (1 + lam))
            Cv = dl.Cg(-M, al, s, rh, R)
            predC = -rh * np.sqrt(ks) * np.exp(Kg * ell) / (np.sqrt(2 * np.pi) * Kg ** 1.5 * R * fR ** 0.75)
            rowC.append((Cv / predC).real)
        # Richardson in 1/sqrt(M) from the last two points (M ratio 4 -> sqrt ratio 2)
        exS = 2 * rowS[-1] - rowS[-2]
        exC = 2 * rowC[-1] - rowC[-2]
        P('s=%d rh=%.1f R=%.2f a=%+.1f | S~ num/pred: %s -> extrap %.5f | Cg num/pred: %s -> extrap %.5f'
          % (s, rh, R, al, ' '.join('%.4f' % x for x in rowS), exS, ' '.join('%.4f' % x for x in rowC), exC))
P('')
P('Normalised ratio  N := [S~(0)/S~_asym-const] / [Cg(0)/Cg_asym-const]  against  I\'\' f_R^{3/4}/(rh sqrt(ks)) * c(lam):')
for (s, rh, R) in cases + [(1, 0.3, 3.0), (1, 0.6, 6.0)]:
    m, f, f1 = dl.geom(s, rh)
    ks = f1(rh) / 2
    fR = f(R)
    for al in alphas:
        lam, kappa, sigma = dl.consts(al, s)
        nu = np.sqrt(sigma / (1 + lam))
        St0 = (dl.S(0.0, al, s, rh, R) / (-2 * s)).real
        C0 = dl.Cg(0.0, al, s, rh, R).real
        AS = 1.5 * rh ** 2 * ks / (2 * np.pi * np.sqrt(nu) * R ** 2 * np.sqrt(fR))                 # coefficient of M^{-1/2} e^{...}
        AC = -rh * np.sqrt(ks) * (2 * np.sqrt(1 + lam)) ** 1.5 / (np.sqrt(2 * np.pi) * R * fR ** 0.75)   # coefficient of Gam^{-3/4} e^{...}
        Nrm = (St0 / AS) / (C0 / AC)
        clam = 4 * np.sqrt(2 * np.pi) * np.sqrt(nu) * 2 ** 0.5 * (1 + lam) ** (-0.25)
        P('s=%d rh=%.1f R=%.2f a=%+.1f | I\'\' %+.5f | N %+.6f | N / [I\'\' f_R^{3/4}/(rh sqrt ks)] = %.6f | c(lam) = 4 sqrt(pi) 2 sqrt(nu) (1+lam)^(-1/4) = %.6f'
          % (s, rh, R, al, dl.d2I(s, rh, R), Nrm, Nrm / (dl.d2I(s, rh, R) * fR ** 0.75 / (rh * np.sqrt(ks))), clam))
