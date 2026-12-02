"""Referee tests for FIRST_PRINCIPLES.md, using the 15 Oct engine's Hessian (unchanged) and own profiles.

F1  the lapse rows of the Hessian are  H(u, (0,b,c)) = kappa * int u C[b,c] r^2 dr  with the note's C[b,c]; value of
    kappa; what happens when u does not vanish at the ends (boundary terms)
F2  on continuum solutions of C[b,c] = 0 (own, non-polynomial profiles): Hess = 32 pi I'' (delta r_h)^2 / P, for
    random lapse with a(r_h) = b(r_h), a(R) = 0; and what happens if a(r_h) != b(r_h)
F3  the nodal truncation: kernel of the interior lapse rows modulo gauge (areal gauge c = gamma * profile),
    the Hessian on it, and what the extra directions are
F4  algebra of Re Q on the tilted plane (random finite matrices)
"""
import os, sys
import numpy as np
import scipy.linalg as sla
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'lms_positive_lambda_2026-10-15'))
import lms_lambda_positive_checks as eng

np.set_printoptions(linewidth=200, precision=6)


def setup(s, rh, R, N, alpha=-1.0):
    sec = eng.sector(4, 'sph')
    m = rh * (1 + s * rh ** 2)
    fnum, Lam = eng.background(4, s, m)
    dom = eng.Domain(rh, R, N, kind='r')
    M = sec.build(dom, alpha, Lam, fnum, horizon=0, wall=1)
    rn = rh + (dom.x + 1) * (R - rh) / 2            # rn[0] = R, rn[N] = r_h
    return M, dom, rn, fnum, m


def d2I(s, rh, R):
    """own: I = beta E - S, E = -R sqrt(f(R))/(4 pi), S = r_h^2/4, beta fixed = 4 pi sqrt(f(R))/f'(r_h); I'' wrt r_h."""
    import sympy as sp
    x, b = sp.symbols('x b', positive=True)
    fR = 1 + s * R ** 2 - x * (1 + s * x ** 2) / R
    I = b * (-R * sp.sqrt(fR) / (4 * sp.pi)) - x ** 2 / 4
    fp = 2 * s * x + (1 + s * x ** 2) / x
    breg = 4 * sp.pi * sp.sqrt(fR) / fp
    return float(sp.diff(I, x, 2).subs(b, breg).subs(x, rh)), float(sp.diff(I, x).subs(b, breg).subs(x, rh))



def main():
    geoms = [(0, 1.0, 1.2), (0, 1.0, 3.0), (1, 1.0, 4.0), (1, 0.3, 3.0), (1, 0.3, 0.45), (1, 0.6, 1.5)]

    # ------------------------------------------------------------------------------------------------ F1
    print('F1  lapse rows against  int u C[b,c] r^2 dr')
    rng = np.random.default_rng(3)
    for (s, rh, R) in geoms[:4]:
        N = 40
        M, dom, rn, fnum, m = setup(s, rh, R, N)
        f, f1, f2 = fnum
        H = M['hess']; N1 = N + 1
        Lc = R - rh
        co = rng.normal(size=(2, 5))
        def poly(k, x, d=0):
            t = (x - rh) / Lc
            p = np.polynomial.Polynomial(co[k])
            return p.deriv(d)(t) / Lc ** d if d else p(t)
        bfun = lambda x: poly(0, x); cfun = lambda x, d=0: poly(1, x, d)
        def Cx(x):
            rfb1 = (f(x) + x * f1(x)) * bfun(x) + x * f(x) * poly(0, x, 1)
            return -rfb1 / x ** 2 + cfun(x) / x ** 2 + f(x) * cfun(x, 2) + (3 * f(x) / x + f1(x) / 2) * cfun(x, 1)
        y = np.concatenate([0 * rn, bfun(rn), cfun(rn)])
        out = []
        for name, ufun in (('t^2(1-t)^2', lambda t: t ** 2 * (1 - t) ** 2), ('t(1-t)', lambda t: t * (1 - t)),
                           ('(1-t) [u(r_h)=1]', lambda t: 1 - t), ('t [u(R)=1]', lambda t: t), ('(1-t)^2', lambda t: (1 - t) ** 2)):
            u = np.concatenate([ufun((rn - rh) / Lc), 0 * rn, 0 * rn])
            lhs = u @ H @ y
            rhs = quad(lambda x: ufun((x - rh) / Lc) * Cx(x) * x ** 2, rh, R, epsabs=1e-13, epsrel=1e-13)[0]
            out.append('%s: H(u,y)=%.10g  int=%.10g  ratio=%.10f' % (name, lhs, rhs, lhs / rhs))
        print('  s=%g rh=%.1f R=%.1f:' % (s, rh, R))
        for o in out:
            print('     ' + o)
        # boundary term for u(r_h) = 1: compare H(u,y) - 2 int with candidates
        u = np.concatenate([1 - (rn - rh) / Lc, 0 * rn, 0 * rn])
        diff = u @ H @ y - 2 * quad(lambda x: (1 - (x - rh) / Lc) * Cx(x) * x ** 2, rh, R, epsabs=1e-13, epsrel=1e-13)[0]
        print('     u(r_h)=1: H(u,y) - 2 int = %.10g ;  r_h^2 f\'(r_h) c\'(r_h) = %.10g ; r_h^2 f\' c\'/2 = %.10g ; b,c at bolt %.4g %.4g'
              % (diff, rh ** 2 * f1(rh) * cfun(rh, 1), rh ** 2 * f1(rh) * cfun(rh, 1) / 2, bfun(rh), cfun(rh)))

    # ------------------------------------------------------------------------------------------------ F2
    print()
    print('F2  Hessian on continuum solutions of the constraint (own profiles), against 32 pi I\'\' (delta r_h)^2 / P')
    rng = np.random.default_rng(5)
    worst = 0
    for (s, rh, R) in geoms:
        for N in (48, 64):
            M, dom, rn, fnum, m = setup(s, rh, R, N)
            f, f1, f2 = fnum
            H = M['hess']
            P = 4 * np.pi / f1(rh)
            I2, I1 = d2I(s, rh, R)
            Lc = R - rh
            for trial in range(3):
                gam, k1, k2 = rng.normal(), rng.uniform(0.5, 3), rng.normal()
                # c = gam * cos(k1 t) (1-t) + k2 sin(pi t) exp(-t): c(r_h) = gam, c(R) = 0; non-polynomial
                import sympy as sp
                x_ = sp.Symbol('x'); t_ = (x_ - rh) / Lc
                cs = gam * sp.cos(k1 * t_) * (1 - t_) + k2 * sp.sin(sp.pi * t_) * sp.exp(-t_)
                c0 = sp.lambdify(x_, cs, 'numpy'); c1 = sp.lambdify(x_, sp.diff(cs, x_), 'numpy'); c2 = sp.lambdify(x_, sp.diff(cs, x_, 2), 'numpy')
                S = lambda x: c0(x) + x ** 2 * f(x) * c2(x) + (3 * x * f(x) + x ** 2 * f1(x) / 2) * c1(x)
                b = np.array([S(rh) / (rh * f1(rh)) if abs(x - rh) < 1e-13 else quad(S, rh, x, epsabs=1e-14, epsrel=1e-13, limit=200)[0] / (x * f(x)) for x in rn])
                c = c0(rn); c[0] = 0.0
                t = (rn - rh) / Lc
                a = b[-1] * (1 - t) ** 2 * np.cos(2 * t) + t * (1 - t) * np.exp(rng.normal() * t) * rng.normal()
                h = np.concatenate([a, b, c])
                val = h @ H @ h
                pred = 32 * np.pi * I2 * (gam * rh / 2) ** 2 / P
                err = abs(val - pred) / max(abs(32 * np.pi * I2 / P), 1e-12) / max(gam ** 2, 1e-3)
                worst = max(worst, err)
                # violate smoothness: a(r_h) = b(r_h) + 1
                a2 = a + (1 - t)
                h2 = np.concatenate([a2, b, c])
                val2 = h2 @ H @ h2
            print('  s=%g rh=%.1f R=%.2f N=%d: I\'\'=%+.6f (I\'=%.1e)  last trial: Hess=%.10g pred=%.10g ; with a(r_h)=b(r_h)+1: Hess=%.10g (shift %.6g; gam=%.4f b_h=%.4f)'
                  % (s, rh, R, N, I2, I1, val, pred, val2, val2 - val, gam, b[-1]))
    print('  worst relative error over all trials: %.2e' % worst)

    # ------------------------------------------------------------------------------------------------ F3
    print()
    print('F3  nodal truncation: kernel of the interior lapse rows in the areal gauge c = gamma*(1-t); a = b(r_h)*(1-t) + free interior')
    for (s, rh, R) in [(0, 1.0, 1.2), (0, 1.0, 3.0), (1, 1.0, 4.0), (1, 0.3, 3.0)]:
        I2, I1 = d2I(s, rh, R)
        print('  s=%g rh=%.1f R=%.1f  I\'\'=%+.5f' % (s, rh, R, I2))
        for N in (24, 36, 48, 64, 80):
            M, dom, rn, fnum, m = setup(s, rh, R, N)
            M0 = setup(s, rh, R, N, alpha=0.0)[0]
            f, f1, f2 = fnum
            H = M['hess']; N1 = N + 1
            P = 4 * np.pi / f1(rh)
            t = (rn - rh) / (R - rh); prof = 1 - t
            jh, jw = N, 0
            Aint = np.zeros((3 * N1, N - 1))
            for k, j in enumerate(range(1, N)):
                Aint[j, k] = 1
            Bm = np.zeros((3 * N1, N1 + 1))
            for j in range(N1):
                Bm[N1 + j, j] = 1
            Bm[:N1, jh] = prof                         # a tied to b at the bolt
            Bm[2 * N1:, N1] = prof                     # c = gamma * prof
            K3 = Bm @ sla.null_space(Aint.T @ H @ Bm, rcond=1e-10)
            Q3 = K3.T @ H @ K3; G3 = K3.T @ M0['norm'] @ K3
            w = sla.eigh((Q3 + Q3.T) / 2, (G3 + G3.T) / 2, eigvals_only=True)
            line = '    N=%2d dim K_int=%d  eig(Q|K_int vs L2)=%s   (directions identified in ufp_t3b_trunc.py)' % (N, K3.shape[1], np.array2string(w, precision=5))
            print(line)
            sys.stdout.flush()

    # ------------------------------------------------------------------------------------------------ F4
    print()
    print('F4  tilted plane: a = i alpha + t C y, y = y_r - i t\' C^T alpha;  Q = a.(C y) + Qt(y)')
    rng = np.random.default_rng(9)
    worst_note = worst_mine = 0
    for trial in range(200):
        k, n = 3, 7
        C = rng.normal(size=(k, n)); Qt = rng.normal(size=(n, n)); Qt = (Qt + Qt.T) / 2
        al = rng.normal(size=k); yr = rng.normal(size=n)
        t, tp = rng.uniform(0, 5), rng.uniform(0, 2)
        y = yr - 1j * tp * C.T @ al
        a = 1j * al + t * C @ y
        Q = a @ (C @ y) + y @ Qt @ y
        note = t * (C @ yr) @ (C @ yr) + yr @ Qt @ yr + tp * (C.T @ al) @ (C.T @ al) - tp ** 2 * (C.T @ al) @ Qt @ (C.T @ al)
        mine = note - t * tp ** 2 * (C @ C.T @ al) @ (C @ C.T @ al)
        worst_note = max(worst_note, abs(Q.real - note)); worst_mine = max(worst_mine, abs(Q.real - mine))
    print('  max |Re Q - note formula| = %.3e ;  max |Re Q - (note formula - t t\'^2 |C C^T alpha|^2)| = %.3e' % (worst_note, worst_mine))
    # admissibility: Qt positive on ker C (so the note says: positive definite for t large and t' small)
    k, n = 3, 7
    C = rng.normal(size=(k, n))
    Z = sla.null_space(C)
    Qt = Z @ Z.T * 1.0 - 5.0 * C.T @ C / np.linalg.norm(C, 2) ** 2      # positive on ker C, negative off it
    def reQ_matrix(t, tp):
        # real plane coordinates (alpha, y_r); Re Q is block diagonal
        Qy = t * C.T @ C + Qt
        Qa = tp * C @ C.T - tp ** 2 * C @ Qt @ C.T - t * tp ** 2 * (C @ C.T) @ (C @ C.T)
        return np.linalg.eigvalsh(Qy).min(), np.linalg.eigvalsh(Qa).min()
    print('  ||C C^T|| = %.3f' % np.linalg.norm(C @ C.T, 2))
    for (t, tp) in [(1e1, 1e-1), (1e2, 1e-1), (1e3, 1e-1), (1e3, 1e-2), (1e3, 1e-4), (1e2, 1e-3), (1e1, 1e-3), (1e2, 1e-4), (1e3, 1e-5)]:
        ey, ea = reQ_matrix(t, tp)
        print('  t=%g t\'=%g: min eig of Re Q on y_r block %.3e, on alpha block %.3e  -> %s' % (t, tp, ey, ea, 'admissible' if min(ey, ea) > 0 else 'NOT admissible'))


if __name__ == '__main__':
    main()
