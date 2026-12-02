"""Referee: is the negative extra direction of the nodal constraint surface the singular solution b = K/(r f)
of the constraint (the homogeneous solution excluded in FIRST_PRINCIPLES sec. 3 by finiteness at the bolt)?
Take the extra direction 0 of ufp_t3b_trunc.py, subtract its York component (gamma), and print r f b over the nodes."""
import os, sys
import numpy as np
import scipy.linalg as sla
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ufp_t3_fp as T

for (s, rh, R) in [(0, 1.0, 1.2), (1, 1.0, 4.0)]:
    for N in (24, 48, 96):
        M, dom, rn, fnum, m = T.setup(s, rh, R, N)
        M0 = T.setup(s, rh, R, N, alpha=0.0)[0]
        f, f1, f2 = fnum
        H = M['hess']; N1 = N + 1
        Lc = R - rh; t = (rn - rh) / Lc; prof = 1 - t
        Aint = np.zeros((3 * N1, N - 1))
        for k, j in enumerate(range(1, N)):
            Aint[j, k] = 1
        Bm = np.zeros((3 * N1, N1 + 1))
        for j in range(N1):
            Bm[N1 + j, j] = 1
        Bm[:N1, N] = prof; Bm[2 * N1:, N1] = prof
        K3 = Bm @ sla.null_space(Aint.T @ H @ Bm, rcond=1e-10)
        S = lambda x: (1 - (x - rh) / Lc) + (3 * x * f(x) + x ** 2 * f1(x) / 2) * (-1 / Lc)
        bY = np.array([S(rh) / (rh * f1(rh)) if abs(x - rh) < 1e-13 else quad(S, rh, x, epsabs=1e-14, epsrel=1e-13)[0] / (x * f(x)) for x in rn])
        yc = np.concatenate([bY[N] * prof, bY, prof])
        co = sla.lstsq(K3, yc)[0]
        Q3 = K3.T @ H @ K3
        E = K3 @ sla.null_space((co @ Q3)[None, :])
        Qe = E.T @ H @ E; Ge = E.T @ M0['norm'] @ E
        w, Vv = sla.eigh((Qe + Qe.T) / 2, (Ge + Ge.T) / 2)
        v = E @ Vv[:, 0]
        gam = v[2 * N1 + N]
        v = v - gam * yc                       # remove the York component: now c = 0
        b = v[N1:2 * N1]
        rfb = (rn * f(rn) * b)[:-1]            # all nodes except the bolt
        Kc = np.median(rfb)
        print('s=%g rh=%.1f R=%.1f N=%d: after removing York part, r f b over the nodes (wall -> bolt): median K=%.4g, min/K=%.3f, max/K=%.3f ; near the bolt (5 nodes) r f b/K = %s ; Q/K^2=%.5g'
              % (s, rh, R, N, Kc, rfb.min() / Kc, rfb.max() / Kc, np.array2string(rfb[-5:][::-1] / Kc, precision=3), (v @ H @ v) / Kc ** 2))
