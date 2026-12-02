"""Referee: what are the extra directions of the nodal (engine) constraint surface?  (FIRST_PRINCIPLES sec. 6 item 1)
Areal gauge c = gamma (1-t); a = b(r_h)(1-t) (any interior lapse drops out).  K_int = kernel of the interior lapse rows.
For each geometry and N:
  - the continuum York tangent y_c (b by quadrature from the constraint, sampled at the nodes): its constraint
    residual, Q(y_c), and its overlap with K_int;
  - the Q-orthogonal complement of y_c in K_int (2 directions), diagonalised against L2: eigenvalues, and for each
    eigenvector: gamma, b(r_h), the bolt regularity residual  rho_h = r_h f'(r_h) b(r_h) - [c + r^2 f' c'/2](r_h),
    the wall value b(R), the L2 norm of b alone and of a alone, b at a few nodes, and Q split as
    Q = Q(a-b cross) + Q(b,c).
"""
import os, sys
import numpy as np
import scipy.linalg as sla
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ufp_t3_fp as T    # setup() and d2I() only

def run(out):
    eng = T.eng
    for (s, rh, R) in [(0, 1.0, 1.2), (0, 1.0, 3.0), (1, 1.0, 4.0), (1, 0.3, 3.0)]:
        I2, I1 = T.d2I(s, rh, R)
        out('s=%g rh=%.1f R=%.1f  I\'\'=%+.5f' % (s, rh, R, I2))
        for N in (24, 48, 96):
            M, dom, rn, fnum, m = T.setup(s, rh, R, N)
            M0 = T.setup(s, rh, R, N, alpha=0.0)[0]
            f, f1, f2 = fnum
            H = M['hess']; N1 = N + 1
            P = 4 * np.pi / f1(rh)
            Lc = R - rh
            t = (rn - rh) / Lc; prof = 1 - t
            jh, jw = N, 0
            Aint = np.zeros((3 * N1, N - 1))
            for k, j in enumerate(range(1, N)):
                Aint[j, k] = 1
            Bm = np.zeros((3 * N1, N1 + 1))
            for j in range(N1):
                Bm[N1 + j, j] = 1
            Bm[:N1, jh] = prof
            Bm[2 * N1:, N1] = prof
            K3 = Bm @ sla.null_space(Aint.T @ H @ Bm, rcond=1e-10)
            # continuum York tangent in the areal gauge, gamma = 1
            c0 = lambda x: 1 - (x - rh) / Lc
            S = lambda x: c0(x) + (3 * x * f(x) + x ** 2 * f1(x) / 2) * (-1 / Lc)
            b = np.array([S(rh) / (rh * f1(rh)) if abs(x - rh) < 1e-13 else quad(S, rh, x, epsabs=1e-14, epsrel=1e-13)[0] / (x * f(x)) for x in rn])
            yc = np.concatenate([b[jh] * prof, b, prof])
            res = np.linalg.norm(Aint.T @ H @ yc) / (np.linalg.norm(H @ yc) + 1e-300)
            co = sla.lstsq(K3, yc)[0]
            dist = np.linalg.norm(K3 @ co - yc) / np.linalg.norm(yc)
            qy = yc @ H @ yc
            pred = 32 * np.pi * I2 * (rh / 2) ** 2 / P
            out('  N=%d: York tangent: rel. constraint residual %.1e, distance from K_int %.1e, Q=%.8g (32 pi I\'\' (r_h/2)^2/P = %.8g)' % (N, res, dist, qy, pred))
            yk = K3 @ co
            # Q-orthogonal complement of yk in K3
            Q3 = K3.T @ H @ K3
            comp = sla.null_space((co @ Q3)[None, :])
            E = K3 @ comp
            Qe = E.T @ H @ E; Ge = E.T @ M0['norm'] @ E
            w, Vv = sla.eigh((Qe + Qe.T) / 2, (Ge + Ge.T) / 2)
            Du = dom.Du
            for k in range(2):
                v = E @ Vv[:, k]
                a_, b_, c_ = v[:N1], v[N1:2 * N1], v[2 * N1:]
                sc = b_[jh] if abs(b_[jh]) > 1e-12 else 1.0
                a_, b_, c_ = a_ / sc, b_ / sc, c_ / sc
                v = v / sc
                wq = dom.wq * dom.rq ** 2
                nb = np.sqrt(np.sum(wq * (dom.I @ b_) ** 2)); na = np.sqrt(np.sum(wq * (dom.I @ a_) ** 2))
                cp = (Du @ c_)[jh]
                rho_h = rh * f1(rh) * b_[jh] - (c_[jh] + rh ** 2 * f1(rh) * cp / 2)
                va = np.concatenate([a_, 0 * b_, 0 * c_]); vy = np.concatenate([0 * a_, b_, c_])
                out('     extra direction %d: Q/L2 = %+.6f | normalised b(r_h)=1: gamma=%+.3e  rho_h=%+.4f  b(R)=%+.3e  ||b||_L2=%.3e  ||a||_L2=%.3e  Q=%+.5f = 2Q(a,y) %+.5f + Q(y,y) %+.5f'
                    % (k, w[k], c_[jh], rho_h, b_[jw], nb, na, v @ H @ v, 2 * va @ H @ vy, vy @ H @ vy))
                out('        b at the 6 nodes nearest the bolt: %s ; at the 4 nearest the wall: %s' % (np.array2string(b_[N - 5:][::-1], precision=3), np.array2string(b_[:4], precision=3)))

if __name__ == '__main__':
    lines = []
    run(lambda s_: (print(s_), sys.stdout.flush()))
