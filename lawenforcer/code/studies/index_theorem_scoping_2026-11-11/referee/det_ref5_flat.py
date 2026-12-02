"""Referee check 5: the flat limit (s = 0), which DET.md does not code and DERIVATION.md needs (Louko-Whiting is
flat).  At s = 0 the spurious zero is at mu = 0, so S~ = S/mu and S~(0) = S'(0); Cg(0) = lim phi'_L(R)/L
= -(R^3 - r_h^3)/(3 R^2 f(R)).  Checks: zeros of S/mu against the engine; S~(0)/Cg(0) against
-3 f I''/((1+lam) R); continuity from small s."""
import sys
import numpy as np
import det_lib as dl

P = lambda *a: (print(*a), sys.stdout.flush())
for (rh, R, al) in [(1.0, 1.3, -1.0), (1.0, 1.3, -1.6), (1.0, 2.0, -0.7), (1.0, 2.0, -1.4)]:
    s = 0
    lam, kappa, sigma = dl.consts(al, s)
    m, f, f1 = dl.geom(s, rh)
    Sf = lambda z: dl.S(z, al, s, rh, R)
    h = 1e-3
    S0 = Sf(0.0)
    St0 = ((Sf(h) - Sf(-h)) / (2 * h)).real
    C0 = -(R ** 3 - rh ** 3) / (3 * R ** 2 * f(R))
    C0num = dl.Cg(1e-6, al, s, rh, R).real
    claim = -3 * f(R) * dl.d2I(s, rh, R) / ((1 + lam) * R)
    P('\nflat rh=%.1f R=%.2f a=%+.1f : |S(0)| = %.1e ; S~(0) = S\'(0) = %.8f ; Cg(0) closed %.8f, numeric %.8f'
      % (rh, R, al, abs(S0), St0, C0, C0num))
    P('   S~(0)/Cg(0) = %.7f ; -3 f I\'\'/((1+lam)R) = %.7f' % (St0 / C0, claim))
    for se in (1e-2, 1e-3):
        r1 = (dl.S(0.0, al, se, rh, R) / (-2 * se)).real / dl.Cg(0.0, al, se, rh, R).real
        P('   s = %.0e: S~(0)/Cg(0) = %.7f ; formula %.7f' % (se, r1, -3 * dl.geom(se, rh)[1](R) * dl.d2I(se, rh, R) / ((1 + lam) * R)))
    mk, gk = dl.converged(s, rh, R, al)
    worst = 0
    for w in mk[:10]:
        z = dl.newton(lambda x: Sf(x) / x, w)
        worst = max(worst, abs(z - w) / max(1, abs(w)))
    P('   engine lowest: ' + ' '.join('%.5g%+.2gi' % (w.real, w.imag) for w in mk[:5]) + ' ; nearest to 0: %.3g' % np.min(np.abs(mk)))
    P('   first 10 engine eigenvalues vs roots of S/mu: worst rel. diff %.1e' % worst)
    LN = (gk[:3] / 4 + kappa) / (1 + lam)
    P('   gauge: |phi\'/phi| at the engine\'s L (Neumann test): ' + ' '.join('%.1e' % abs(dl.phi(L, s, rh, R)[1] / dl.phi(L, s, rh, R)[0]) for L in LN))
