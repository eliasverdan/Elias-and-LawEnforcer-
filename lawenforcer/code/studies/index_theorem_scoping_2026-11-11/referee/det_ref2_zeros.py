"""Referee check 2: are the zeros of S~ = S/(mu - 2s) exactly the engine's physical eigenvalues, one for one?
Is mu = 2s a (simple) zero of S and not an engine eigenvalue?  Are the gauge eigenvalues 4[(1+lam)L - kappa] on the
NEUMANN spectrum (and not the Dirichlet one)?  D_TT against -2 f I''."""
import sys
import numpy as np
from scipy.optimize import brentq
import det_lib as dl

cases = [(1, 1.0, 2.0, -1.0), (1, 1.0, 4.0, -0.7), (1, 0.3, 0.45, -1.4), (1, 0.3, 0.8, -0.7), (1, 0.3, 0.8, -1.8),
         (1, 0.6, 2.5, -1.0), (1, 0.3, 3.0, -1.0)]
P = lambda *a: (print(*a), sys.stdout.flush())

for (s, rh, R, al) in cases:
    lam, kappa, sigma = dl.consts(al, s)
    m, f, f1 = dl.geom(s, rh)
    P('\n=== s=%d rh=%.2f R=%.2f alpha=%.1f   r*=%.3f   I\'\'=%.5g' % (s, rh, R, al, 1.5 * m, dl.d2I(s, rh, R)))
    # D_TT
    b, c = dl.bc(0.0, s, rh, R)
    q = R * f1(R) / 2 + 2 * f(R)
    DTT = (f(R) * b + q * c).real
    P('D_TT numeric %.10g ; -2 f I\'\' %.10g ; rel diff %.1e' % (DTT, -2 * f(R) * dl.d2I(s, rh, R), abs(DTT + 2 * f(R) * dl.d2I(s, rh, R)) / abs(DTT)))
    # S(0) factorisation and the claimed ratio
    L0 = kappa / (1 + lam)
    S0 = dl.S(0.0, al, s, rh, R)
    dph = dl.phi(L0, s, rh, R)[1]
    St0 = S0 / (0 - 2 * s)
    C0 = dl.Cg(0.0, al, s, rh, R)
    P('S(0) %.8g  vs  phi\'_{L0}(R) D_TT/R %.8g ;  S~(0)/Cg(0) = %.8g  vs  -3 f I\'\'/((1+lam)R) = %.8g ;  signs: S~(0) %+d, Cg(0) %+d'
      % (S0.real, (dph * DTT / R).real, (St0 / C0).real, -3 * f(R) * dl.d2I(s, rh, R) / ((1 + lam) * R), np.sign(St0.real), np.sign(C0.real)))
    # spurious zero
    Sf = lambda z: dl.S(z, al, s, rh, R)
    h = 1e-4
    P('S(2s) = %.2e (scale S(0) = %.2e);  S\'(2s) = %.4g  => simple zero: %s'
      % (abs(Sf(2.0 * s)), abs(S0), ((Sf(2 * s + h) - Sf(2 * s - h)) / (2 * h)).real, abs((Sf(2 * s + h) - Sf(2 * s - h)) / (2 * h)) > 1e-6 * abs(S0)))
    # engine
    mk, gk = dl.converged(s, rh, R, al)
    P('engine: %d converged physical eigenvalues (|mu| up to %.0f), %d converged gauge eigenvalues' % (len(mk), np.max(np.abs(mk)), len(gk)))
    P('   nearest engine eigenvalue to 2s: distance %.3g' % np.min(np.abs(mk - 2 * s)))
    # zero by zero
    worst = 0
    nlow = min(12, len(mk))
    for w in mk[:nlow]:
        z = dl.newton(lambda x: Sf(x) / (x - 2 * s), w)
        worst = max(worst, abs(z - w) / max(1, abs(w)))
    P('   first %d engine eigenvalues (by modulus) vs Newton roots of S~ started there: worst rel. diff %.1e ; complex among them: %d ; Re<0: %d'
      % (nlow, worst, int(np.sum(np.abs(mk[:nlow].imag) > 1e-8)), int(np.sum(mk[:nlow].real < 0))))
    P('   lowest: ' + ' '.join('%.5g%+.3gi' % (w.real, w.imag) for w in mk[:6]))
    # count: zeros of S in a disc = engine eigenvalues in the disc + 1 (if 2s inside)
    mods = np.sort(np.abs(mk))
    for kk in (4, 9):
        if kk + 1 < len(mods):
            rad = 0.5 * (mods[kk] + mods[kk + 1])
            if abs(rad - 2 * s) < 1e-3 or (mods[kk + 1] - mods[kk]) < 1e-3 * rad:
                continue
            cnt, jump = dl.count_zeros(Sf, 0.0, rad, K=600)
            neng = int(np.sum(np.abs(mk) < rad))
            P('   argument principle |mu| < %.4g: zeros of S = %.3f (max phase step %.2f) ; engine eigenvalues inside = %d ; 2s inside: %s'
              % (rad, cnt, jump, neng, 2 * s < rad))
    # ghosts: Neumann vs Dirichlet
    def neu(L):
        return dl.phi(L, s, rh, R)[1].real
    def dirv(L):
        return dl.phi(L, s, rh, R)[0].real
    Ls = np.linspace(1e-3, ((gk[5] / 4 + kappa) / (1 + lam)) * 1.3, 500)
    def roots(fn):
        v = np.array([fn(x) for x in Ls])
        return [brentq(fn, Ls[i], Ls[i + 1], xtol=1e-13) for i in range(len(Ls) - 1) if v[i] * v[i + 1] < 0]
    LN, LD = roots(neu), roots(dirv)
    gN = [4 * ((1 + lam) * x - kappa) for x in LN]
    gD = [4 * ((1 + lam) * x - kappa) for x in LD]
    P('   gauge engine g: ' + ' '.join('%.6f' % x for x in gk[:5]))
    P('   Neumann   4[(1+lam)L-kappa]: ' + ' '.join('%.6f' % x for x in gN[:5]) + '   worst rel diff %.1e' % max(abs(a - b) / b for a, b in zip(gN[:5], gk[:5])))
    P('   Dirichlet 4[(1+lam)L-kappa]: ' + ' '.join('%.6f' % x for x in gD[:5]))
    P('   g at L = 0 would be %.6f ; engine lowest %.6f (L = 0 absent: %s)' % (-4 * kappa, gk[0], abs(gk[0] + 4 * kappa) > 1e-3))
