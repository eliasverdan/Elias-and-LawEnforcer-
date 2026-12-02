"""Referee check 3: first and second traces, recomputed with own code, and the anatomy of the D2 FAIL.
 (i)  -(log S~)'(0) and -(log S~)''(0) by a Cauchy rule (own integrators);
 (ii) engine sums over eigenvalues that are converged between N = 44 and N = 56, as a function of the cutoff;
 (iii) sensitivity: what the traces would be with the spurious zero NOT removed, or with one eigenvalue missed;
 (iv) what they say about S~(0): nothing (rescale S by any constant or by exp(a mu): zeros and (log S)'' unchanged)."""
import sys
import numpy as np
import det_lib as dl

P = lambda *a: (print(*a), sys.stdout.flush())


def taylor_log(fun, h, K=24):
    z = h * np.exp(2j * np.pi * np.arange(K) / K)
    f0 = fun(0.0)
    v = np.array([np.log(fun(zz) / f0) for zz in z])
    return np.mean(v / z).real, (2 * np.mean(v / z ** 2)).real      # (log F)'(0), (log F)''(0)


cases = [(1, 1.0, 2.0, -1.0), (1, 1.0, 4.0, -1.0), (1, 0.3, 0.8, -0.7), (1, 0.6, 2.5, -1.4), (1, 0.3, 0.45, -1.8)]
for (s, rh, R, al) in cases:
    lam, kappa, sigma = dl.consts(al, s)
    mk, gk = dl.converged(s, rh, R, al)
    hS = 0.4 * min(np.min(np.abs(mk)), 2.0 * s)
    d1, d2 = taylor_log(lambda z: dl.S(z, al, s, rh, R) / (z - 2 * s), hS)
    g1, g2 = taylor_log(lambda z: dl.Cg(z, al, s, rh, R), 0.4 * gk[0])
    t1, t2 = np.sum(1 / mk).real, np.sum(1 / mk ** 2).real
    P('\ns=%d rh=%.1f R=%.2f a=%+.1f : %d converged eigenvalues, largest |mu| %.0f; %d gauge, largest %.0f'
      % (s, rh, R, al, len(mk), np.max(np.abs(mk)), len(gk), gk[-1]))
    P('  LMS   first : -(log S~)\'(0) = %.6f ; engine sum 1/mu = %.6f ; deficit %.2e' % (-d1, t1, -d1 - t1))
    # tail estimate from Weyl: two towers, mu_k ~ (pi k/ell_T)^2 and (pi k/ell_c)^2; fit the deficit vs 1/sqrt(cutoff)
    for cut in (0.1, 0.3, 1.0):
        sel = mk[np.abs(mk) <= cut * np.max(np.abs(mk))]
        P('      cutoff |mu| <= %7.0f : sum 1/mu = %.6f, deficit %.3e, deficit*sqrt(cutoff) = %.4f'
          % (cut * np.max(np.abs(mk)), np.sum(1 / sel).real, -d1 - np.sum(1 / sel).real, (-d1 - np.sum(1 / sel).real) * np.sqrt(cut * np.max(np.abs(mk)))))
    P('  LMS   second: -(log S~)\'\'(0) = %.7f ; engine sum 1/mu^2 = %.7f ; rel diff %.1e' % (-d2, t2, abs(-d2 - t2) / abs(t2)))
    P('      if (mu - 2s) were not divided out: first %.6f, second %.7f   (shift 1/(2s) = %.3f, 1/(2s)^2 = %.3f)'
      % (-d1 + 1 / (2 * s), -d2 + 1 / (2 * s) ** 2, 1 / (2 * s), 1 / (2 * s) ** 2))
    k5 = mk[np.argsort(np.abs(mk))][4]
    P('      second trace with the 5th eigenvalue (%.1f) dropped: rel change %.1e ; with the 15th dropped: %.1e'
      % (abs(k5), abs(1 / k5 ** 2) / abs(t2), abs(1 / mk[np.argsort(np.abs(mk))][14] ** 2) / abs(t2)))
    P('  ghost first : -(log Cg)\'(0) = %.6f ; sum 1/g = %.6f ; deficit %.2e ; deficit*sqrt(gmax) = %.4f' % (-g1, np.sum(1 / gk), -g1 - np.sum(1 / gk), (-g1 - np.sum(1 / gk)) * np.sqrt(gk[-1])))
    P('  ghost second: -(log Cg)\'\'(0) = %.8f ; sum 1/g^2 = %.8f ; rel diff %.1e' % (-g2, np.sum(1 / gk ** 2), abs(-g2 - np.sum(1 / gk ** 2)) / np.sum(1 / gk ** 2)))
