"""Sharper version of D2/D3 of det_checks.py: the second trace, whose tail converges fast.
   sum 1/mu_i^2 = -(log S~)''(0),   S~ = S/(mu - 2s);   sum 1/g_k^2 = -(log Cg)''(0)."""
import numpy as np
exec(open('det_checks.py').read().split('cases = [')[0])

def d2log(fun, h=0.05):
    K = 16
    z = h * np.exp(2j * np.pi * np.arange(K) / K)
    v = np.array([np.log(fun(zz) / fun(0.0)) for zz in z])
    # unwrap is unnecessary for small h; Taylor coefficient 2
    c2 = np.mean(v / z ** 2)
    return (2 * c2).real

cases = [(1, 1.0, 2.0), (1, 1.0, 4.0), (1, 0.3, 0.45), (1, 0.3, 0.8), (1, 0.6, 2.5), (0, 1.0, 1.3)]
w2 = w3 = 0
for (s, rh, R) in cases:
    for al in (-0.7, -1.0, -1.4, -1.8):
        lam = al / 2; kappa = -3.0 * s
        mus, gev = engine(s, rh, R, al, N=56)
        keep = mus[np.abs(mus) < 0.25 * np.max(np.abs(mus))]
        t2 = np.sum(1 / keep ** 2).real
        gk = gev[: int(0.6 * len(gev))]
        g2 = np.sum(1 / gk ** 2)
        if s == 0:
            # flat: the spurious zero is at mu = 0 and the ghost function's at g = 0; skip (limit not coded)
            continue
        lhs = -d2log(lambda z: S_fun(z, al, s, rh, R) / (z - 2 * s))
        Cg = lambda g: (lambda L: phi_at(L, s, rh, R)[1] / L)((g / 4 + kappa) / (1 + lam))
        lg = -d2log(Cg, h=0.5)
        w2 = max(w2, abs(lhs - t2) / abs(t2)); w3 = max(w3, abs(lg - g2) / abs(g2))
        print('s=%d rh=%.1f R=%.2f a=%+.1f | LMS: %.6f vs sum 1/mu^2 %.6f | ghost: %.7f vs sum 1/g^2 %.7f' % (s, rh, R, al, lhs, t2, lg, g2))
print('worst relative differences: LMS %.1e, ghost %.1e' % (w2, w3))
