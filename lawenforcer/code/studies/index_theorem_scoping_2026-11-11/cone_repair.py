"""The cone-angle repair of FIRST_PRINCIPLES.md (n = 4, static spherical, Lambda <= 0).

Reduced action with the conical singularity at the bolt included (G = 1), for ds^2 = N^2 dtau^2 + h^2 dr^2 + rho^2 dOmega,
coordinate period P, r in [r_h, R], N(r_h) = 0:

    I = - pi rho(r_h)^2 - (P/4) int N Hd dr - P [N rho rho'/h]_R,
    Hd = -4 rho rho''/h + 4 h' rho rho'/h^2 - 2 rho'^2/h + 2 h + 6 s h rho^2.

It is linear in N with no condition tying N'(r_h) to h(r_h): the cone term cancels the bolt boundary term.
Perturbations: N^2 = f(1 + a), h^2 = (1 + b)/f, rho^2 = r^2 (1 + c);  a(R) = c(R) = 0;  a(r_h), b(r_h) independent.

Truncation V (q = r f/(r - r_h) = 1 + s(r^2 + r r_h + r_h^2)):
    c = (r - R) p_c,  p_c in P_{N-1};   b = p_b/q,  p_b in P_{N+2};   a = (r - R) p_a/q,  p_a in P_{N+2}.
Gauge directions W in V:  xi = r (r - r_h)(r - R) eta,  eta in P_{N-2}.
Tied subspace V_t: a(r_h) = b(r_h) (smooth bolt).

C1  the action: first-order part vanishes; lapse-linear part is kappa0 * a * r^2 * Constraint with no boundary term
C2  exact gauge invariance of the truncated form
C3  constraint surface modulo gauge: dimension, exactness of the constraint, Hessian against (1/2) I''_York
C4  inertia of Q on V/W and V_t/W; the extra direction of the tied truncation
C5  LMS operator on V and on V_t: spectrum, count of Re mu <= 0, comparison with the 15 Oct engine
C6  tilted canonical plane and LMS plane: admissibility in the same truncation
"""
import os
import sys
import numpy as np
import scipy.linalg as sla
import sympy as sp
from numpy.polynomial import Chebyshev as Ch
from numpy.polynomial.legendre import leggauss

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'lms_positive_lambda_2026-10-15'))

NP = NF = 0


def report(name, ok, detail=''):
    global NP, NF
    NP += bool(ok)
    NF += (not ok)
    print('[%s] %s %s' % ('PASS' if ok else 'FAIL', name, detail))
    sys.stdout.flush()


# ------------------------------------------------------------------ symbolic part
r, s_, m_, eps = sp.symbols('r s m epsilon', positive=True)
fa, fb, fc = sp.Function('a')(r), sp.Function('b')(r), sp.Function('c')(r)
A, B, B1, C, C1, C2 = sp.symbols('A B B1 C C1 C2')
f_s = 1 + s_ * r ** 2 - m_ / r
Nn = sp.sqrt(f_s * (1 + eps * fa))
hh = sp.sqrt((1 + eps * fb) / f_s)
rho = r * sp.sqrt(1 + eps * fc)
Hd = (-4 * rho * sp.diff(rho, r, 2) / hh + 4 * sp.diff(hh, r) * rho * sp.diff(rho, r) / hh ** 2
      - 2 * sp.diff(rho, r) ** 2 / hh + 2 * hh + 6 * s_ * hh * rho ** 2)
Lden = -Nn * Hd / 4                                    # times P


def jets(e):
    e = e.doit()
    e = e.subs(sp.Derivative(fc, (r, 2)), C2).subs(sp.Derivative(fc, r), C1).subs(sp.Derivative(fb, r), B1)
    return e.subs({fa: A, fb: B, fc: C})


L0 = sp.simplify(jets(Lden.subs(eps, 0)))
L1 = sp.simplify(jets(sp.diff(Lden, eps).subs(eps, 0)))
L2 = sp.simplify(jets(sp.diff(Lden, eps, 2).subs(eps, 0) / 2))
JET = [A, B, B1, C, C1, C2]
Kmat = sp.Matrix(6, 6, lambda i, j: sp.simplify(sp.diff(L2, JET[i], JET[j]) / 2))
g1 = [sp.simplify(sp.diff(L1, v)) for v in JET]
# wall term  -P N rho rho'/h at R with a = c = 0 there
wall = -sp.sqrt(f_s) * r * (1 + r * eps * C1 / 2) * sp.sqrt(f_s) / sp.sqrt(1 + eps * B)
w1 = sp.simplify(sp.diff(wall, eps).subs(eps, 0))
w2 = sp.simplify(sp.diff(wall, eps, 2).subs(eps, 0) / 2)
Wmat = sp.Matrix(2, 2, lambda i, j: sp.simplify(sp.diff(w2, [B, C1][i], [B, C1][j]) / 2))
wg = [sp.simplify(sp.diff(w1, v)) for v in (B, C1)]
# the constraint of FIRST_PRINCIPLES.md, times r^2, in jets
rf = r * f_s
con = -(sp.diff(rf, r) * B + rf * B1) + C + r ** 2 * f_s * C2 + (3 * r * f_s + r ** 2 * sp.diff(f_s, r) / 2) * C1
alin = sp.simplify(sp.diff(L2, A))                     # coefficient of a in the second-order density
kappa0 = sp.simplify(alin / con)
kappa0 = sp.nsimplify(sp.simplify(sp.powsimp(sp.powdenest(kappa0, force=True), force=True)))
sym_ok = (L0 == 0) and (sp.simplify(sp.diff(L2, A, 2)) == 0) and kappa0.is_number
print('symbolic: background density %s; d2L2/da2 = %s; (coefficient of a)/(r^2 Constraint) = %s' % (
    L0, sp.simplify(sp.diff(L2, A, 2)), kappa0))
K_num = sp.lambdify((r, s_, m_), Kmat, 'numpy')
g1_num = sp.lambdify((r, s_, m_), g1, 'numpy')
W_num = sp.lambdify((r, s_, m_), Wmat, 'numpy')
wg_num = sp.lambdify((r, s_, m_), wg, 'numpy')
con_num = sp.lambdify((r, s_, m_, B, B1, C, C1, C2), con, 'numpy')
xh = sp.symbols('x', positive=True)


def d2I_york(s, rh, R):
    P = 4 * sp.pi * rh / (1 + 3 * s * rh ** 2)
    m0 = rh + s * rh ** 3
    NR = sp.sqrt(1 + s * R ** 2 - m0 / R)
    I = -sp.pi * xh ** 2 - P * NR * R * sp.sqrt(1 + s * R ** 2 - (xh + s * xh ** 3) / R)
    return float(sp.diff(I, xh).subs(xh, rh)), float(sp.diff(I, xh, 2).subs(xh, rh))


# ------------------------------------------------------------------ the truncation
class Trunc:
    def __init__(self, s, rh, R, N, nq=None, da=None, db=None, dc=None, bwall=False):
        self.s, self.rh, self.R, self.N = s, rh, R, N
        da = N + 2 if da is None else da
        db = N + 2 if db is None else db
        dc = N - 1 if dc is None else dc
        self.KT = max(da, db, dc) + 1
        self.bwall = bwall                               # True: b = (r - R) p_b/q, gauge with xi'(R) = 0
        self.m = rh + s * rh ** 3
        self.P = 4 * np.pi * rh / (1 + 3 * s * rh ** 2)
        self.dom = [rh, R]
        nq = nq or (8 * N + 120)
        x, w = leggauss(nq)
        self.x = rh + (x + 1) * (R - rh) / 2
        self.w = w * (R - rh) / 2
        self.na, self.nb, self.nc = da + 1, db + 1, dc + 1
        self.n = self.na + self.nb + self.nc
        self.ia = slice(0, self.na)
        self.ib = slice(self.na, self.na + self.nb)
        self.ic = slice(self.na + self.nb, self.n)
        self.iy = slice(self.na, self.n)
        self.Phi = self.jet(self.x)
        self.build()

    def q(self, x):
        return 1 + self.s * (x ** 2 + x * self.rh + self.rh ** 2)

    def qp(self, x):
        return self.s * (2 * x + self.rh)

    def f(self, x):
        return 1 + self.s * x ** 2 - self.m / x

    def jet(self, x):
        """Six matrices (len(x) by n): a, b, b', c, c', c'' of every basis vector."""
        x = np.atleast_1d(np.asarray(x, float))
        K = self.KT
        T = np.array([Ch.basis(k, domain=self.dom)(x) for k in range(K)]).T
        T1 = np.array([Ch.basis(k, domain=self.dom).deriv(1)(x) for k in range(K)]).T
        T2 = np.array([Ch.basis(k, domain=self.dom).deriv(2)(x) if k >= 2 else 0 * x for k in range(K)]).T
        q, qp = self.q(x)[:, None], self.qp(x)[:, None]
        xr = (x - self.R)[:, None]
        Z = lambda: np.zeros((len(x), self.n))
        Ja, Jb, Jb1, Jc, Jc1, Jc2 = Z(), Z(), Z(), Z(), Z(), Z()
        Ja[:, self.ia] = xr * T[:, :self.na] / q
        if self.bwall:
            Jb[:, self.ib] = xr * T[:, :self.nb] / q
            Jb1[:, self.ib] = (T[:, :self.nb] + xr * T1[:, :self.nb]) / q - xr * T[:, :self.nb] * qp / q ** 2
        else:
            Jb[:, self.ib] = T[:, :self.nb] / q
            Jb1[:, self.ib] = T1[:, :self.nb] / q - T[:, :self.nb] * qp / q ** 2
        n = self.nc
        Jc[:, self.ic] = xr * T[:, :n]
        Jc1[:, self.ic] = T[:, :n] + xr * T1[:, :n]
        Jc2[:, self.ic] = 2 * T1[:, :n] + xr * T2[:, :n]
        return [Ja, Jb, Jb1, Jc, Jc1, Jc2]

    def build(self):
        s, m, P, R, rh = self.s, self.m, self.P, self.R, self.rh
        Kx = np.array([[np.broadcast_to(K_num(xx, s, m)[i][j], ()) for j in range(6)] for i in range(6)] for xx in self.x)
        Kx = np.array([np.array(K_num(xx, s, m), float) for xx in self.x])           # nq, 6, 6
        Q = np.zeros((self.n, self.n))
        for i in range(6):
            for j in range(6):
                if np.any(Kx[:, i, j]):
                    Q += self.Phi[i].T @ ((self.w * Kx[:, i, j])[:, None] * self.Phi[j])
        JR = self.jet([R])
        rowsR = [JR[1][0], JR[4][0]]
        Wm = np.array(W_num(R, s, m), float)
        for i in range(2):
            for j in range(2):
                Q += Wm[i, j] * np.outer(rowsR[i], rowsR[j])
        self.Q = P * (Q + Q.T) / 2
        # first-order functional
        g = np.array([np.array(g1_num(xx, s, m), float) for xx in self.x])           # nq, 6
        lin = sum((self.w * g[:, i]) @ self.Phi[i] for i in range(6))
        wgR = np.array(wg_num(R, s, m), float)
        lin = lin + wgR[0] * rowsR[0] + wgR[1] * rowsR[1]
        Jh = self.jet([rh])
        self.lin_parts = (P * lin, -np.pi * rh ** 2 * Jh[3][0])
        self.a_h, self.b_h, self.c_h = Jh[0][0], Jh[1][0], Jh[3][0]
        self.tie = self.a_h - self.b_h
        # gauge directions
        rC = Ch.identity(domain=self.dom)
        qC = 1 + s * (rC ** 2 + rC * rh + rh ** 2)
        F = 2 * s * rC ** 3 + m
        Wv = []
        for k in range(self.N + 8):
            et = Ch.basis(k, domain=self.dom)
            if self.bwall:
                eta = (rC - R) ** 2 * et
                xi = rC * (rC - rh) * eta
                pa = F * (rC - R) * et
                pb, rem = divmod(2 * qC * xi.deriv() - F * eta, rC - R)
                assert np.max(np.abs(rem.coef)) < 1e-9 * np.max(np.abs(pb.coef))
                pc = 2 * (rC - rh) * (rC - R) * et
            else:
                eta = (rC - R) * et
                xi = rC * (rC - rh) * eta
                pa = F * et
                pb = 2 * qC * xi.deriv() - F * eta
                pc = 2 * (rC - rh) * et
            v = np.zeros(self.n)
            fits = True
            for sl, pp in ((self.ia, pa), (self.ib, pb), (self.ic, pc)):
                co = pp.coef
                if len(co) > sl.stop - sl.start and np.max(np.abs(co[sl.stop - sl.start:])) > 1e-12 * np.max(np.abs(co)):
                    fits = False
                    break
                co = co[:sl.stop - sl.start]
                v[sl.start:sl.start + len(co)] = co
            if not fits:
                break
            Wv.append(v)
        self.W = np.array(Wv).T

    def G(self, lam):
        Ja, Jb, _, Jc, _, _ = self.Phi
        tr = Ja + Jb + 2 * Jc
        wr = (self.w * self.x ** 2)[:, None]
        return Ja.T @ (wr * Ja) + Jb.T @ (wr * Jb) + 2 * Jc.T @ (wr * Jc) + lam * tr.T @ (wr * tr)

    def fields(self, z, x):
        J = self.jet(x)
        return J[0] @ z, J[1] @ z, J[3] @ z


def inertia(Msym, tol=1e-9):
    w = np.linalg.eigvalsh((Msym + Msym.T) / 2)
    sc = np.max(np.abs(w))
    return int(np.sum(w > tol * sc)), int(np.sum(w < -tol * sc)), int(np.sum(np.abs(w) <= tol * sc))


def main():
    global rng
    geoms = [(0, 1.0, 1.2), (0, 1.0, 1.45), (0, 1.0, 2.0), (0, 1.0, 4.0),
             (1, 0.3, 0.45), (1, 0.3, 1.0), (1, 0.6, 2.0), (1, 1.0, 4.0)]
    NS = (8, 12, 16) if 'quick' not in sys.argv else (8,)
    ALPHAS = (-0.55, -1.2, -1.9)      # alpha = -1 exactly is avoided: there G is degenerate on these truncations
    rng = np.random.default_rng(5)

    report('C1a symbolic: background density 0, no a^2 term, lapse-linear density = kappa0 * a * r^2 * Constraint', sym_ok,
           'kappa0 = %s (times P)' % kappa0)

    w_first = w_gauge = 0.0
    rows3, rows4, rows5, rows6 = [], [], [], []
    tally = {(nm_, al_): [0, 0] for nm_ in ('V', 'V_t') for al_ in ALPHAS}
    w_bb = 0.0
    ok3 = ok4 = ok5 = ok6 = True
    for (s, rh, R) in geoms:
        d1, d2 = d2I_york(s, rh, R)
        stable = d2 > 0
        tag = '%s rh=%.2f R=%.2f (I\'\' %s 0)' % ('AdS ' if s else 'flat', rh, R, '>' if stable else '<')
        for N in NS:
            T = Trunc(s, rh, R, N)
            n = T.n
            Q = T.Q
            # C1b first-order part
            bulk, bolt = T.lin_parts
            w_first = max(w_first, np.max(np.abs(bulk + bolt)) / np.max(np.abs(bolt)))
            # C2 gauge invariance
            w_gauge = max(w_gauge, np.linalg.norm(Q @ T.W, 2) / (np.linalg.norm(Q, 2) * np.linalg.norm(T.W, 2)))
            Jb_ = T.Phi[1][:, T.ib]
            ref_ = -(T.P / 8) * Jb_.T @ ((T.w * (1 + 3 * s * T.x ** 2))[:, None] * Jb_)
            w_bb = max(w_bb, np.abs(Q[T.ib, T.ib] - ref_).max() / np.abs(ref_).max())
            # C3 constraint surface in V (cone angle free)
            Cm = Q[T.ia, T.iy]
            Qt = Q[T.iy, T.iy]
            Zy = sla.null_space(Cm, rcond=1e-11)
            Wy = T.W[T.iy]
            dimker = Zy.shape[1]
            # quotient by gauge: the part of the kernel orthogonal to W_y
            Pw = np.eye(Wy.shape[0]) - Wy @ np.linalg.pinv(Wy)
            u, sv, _ = np.linalg.svd(Pw @ Zy, full_matrices=False)
            dimq = int(np.sum(sv > 1e-8))
            ystar = Zy @ np.linalg.lstsq(Pw @ Zy, u[:, 0], rcond=None)[0]
            z = np.zeros(n)
            z[T.iy] = ystar
            z[T.ia] = rng.normal(size=T.na)                 # any lapse, cone angle included
            # exactness of the constraint on the kernel
            xs = np.linspace(rh, R, 41)
            J = T.jet(xs)
            res = con_num(xs, s, T.m, J[1] @ z, J[2] @ z, J[3] @ z, J[4] @ z, J[5] @ z)
            scl = np.max(np.abs(J[3] @ z)) + np.max(np.abs(J[1] @ z))
            cres = np.max(np.abs(res)) / scl
            val = z @ Q @ z
            dr = rh * (T.c_h @ z) / 2
            pred = 0.5 * d2 * dr ** 2
            rel = abs(val - pred) / abs(pred)
            good3 = (dimker == N and dimq == 1 and rel < 1e-6 and cres < 1e-7)
            ok3 &= good3
            # C4 inertia on V/W and on V_t/W
            pV, nV, zV = inertia(Q)
            Et = sla.null_space(T.tie[None, :])
            pT, nT, zT = inertia(Et.T @ Q @ Et)
            # tied constraint surface: multipliers vanishing at the bolt
            A0 = sla.null_space(T.a_h[None, T.ia])
            e = T.a_h[T.ia] / (T.a_h[T.ia] @ T.a_h[T.ia])
            Zt = sla.null_space(A0.T @ Cm, rcond=1e-11)
            bh = T.b_h[T.iy]
            Ft = Qt + np.outer(bh, e @ Cm) + np.outer(e @ Cm, bh)
            G0 = T.G(0.0)[T.iy, T.iy]
            St = sla.null_space((Wy.T @ G0) @ Zt, rcond=1e-11)
            Zs = Zt @ St
            ev = np.sort(sla.eigh(Zs.T @ Ft @ Zs, Zs.T @ G0 @ Zs, eigvals_only=True))
            expV = (N + 3 + (1 if stable else 0), N + 3 + (0 if stable else 1), N - 1)
            good4 = ((pV, nV, zV) == expV and Zs.shape[1] == 2)
            ok4 &= good4
            rows3.append('%s N=%2d: kernel dim %d (= N), modulo gauge %d; constraint residual %.1e; action/((1/2) I\'\' dr_h^2) - 1 = %.1e' % (
                tag, N, dimker, dimq, cres, val / pred - 1))
            rows4.append('%s N=%2d: inertia of Q on V/W (+%d, -%d), expected (+%d, -%d); on V_t/W (+%d, -%d); tied constraint surface mod gauge: dim %d, form eigenvalues %s' % (
                tag, N, pV, nV, expV[0], expV[1], pT, nT, Zs.shape[1], ' '.join('%.4g' % v for v in ev)))
            # C5 LMS operator, cone angle free (V) and tied (V_t)
            for alpha in ALPHAS:
                lam = alpha / 2
                Gm = T.G(lam)
                out = {}
                for name, extra in (('V', None), ('V_t', T.tie)):
                    Acon = T.W.T @ Gm
                    if extra is not None:
                        Acon = np.vstack([Acon, extra[None, :]])
                    Sb = sla.null_space(Acon, rcond=1e-12)
                    Qs, Gs = Sb.T @ Q @ Sb, Sb.T @ Gm @ Sb
                    mu, vec = sla.eig(Qs, Gs)
                    fin = np.isfinite(mu)
                    mu, vec = mu[fin], vec[:, fin]
                    sc = np.median(np.abs(mu))
                    nbad = int(np.sum(mu.real <= 1e-9 * sc))
                    ncplx = int(np.sum(np.abs(mu.imag) > 1e-7 * np.abs(mu)))
                    gp, gn, gz = inertia(Gs)
                    qp_, qn_, qz_ = inertia(Qs)
                    out[name] = dict(mu=mu, vec=Sb @ vec, nbad=nbad, ncplx=ncplx, gneg=gn, qneg=qn_, low=np.sort(mu.real)[:2], Sb=Sb)
                good5 = all(o_['nbad'] >= abs(o_['qneg'] - o_['gneg']) for o_ in out.values())
                ok5 &= good5
                exp_ = 0 if stable else 1
                for nm_ in ('V', 'V_t'):
                    tally[(nm_, alpha)][0] += (out[nm_]['nbad'] == exp_)
                    tally[(nm_, alpha)][1] += 1
                rows5.append('%s N=%2d alpha=%+.2f: V: Re mu <= 0: %d, complex %d, G-negative %d, Q-negative %d, lowest %.6g %.6g | V_t: Re mu <= 0: %d, complex %d, G-negative %d, Q-negative %d, lowest %.6g %.6g' % (
                    tag, N, alpha, out['V']['nbad'], out['V']['ncplx'], out['V']['gneg'], out['V']['qneg'], out['V']['low'][0], out['V']['low'][1],
                    out['V_t']['nbad'], out['V_t']['ncplx'], out['V_t']['gneg'], out['V_t']['qneg'], out['V_t']['low'][0], out['V_t']['low'][1]))
                # C6 admissible planes in V/W
                if alpha == ALPHAS[-1]:
                    # algebraic gauge U: a, b free, c = c0 (R - r)
                    E = np.zeros((n, T.na + T.nb + 1))
                    E[:T.na + T.nb, :T.na + T.nb] = np.eye(T.na + T.nb)
                    E[T.ic.start, -1] = 1.0
                    QU = E.T @ Q @ E
                    na = T.na
                    Cu = QU[:na, na:]
                    Qy = QU[na:, na:]
                    cs = np.linalg.norm(Cu, 2)
                    Cu, Qy = Cu / cs, Qy                      # rescale the lapse coordinate
                    ny = Qy.shape[0]
                    t, found = 1.0, False
                    while t < 1e14:
                        if np.linalg.eigvalsh(2 * t * Cu.T @ Cu + Qy).min() > 0:
                            found = True
                            break
                        t *= 4
                    msg = 'tilted canonical plane: NOT admissible for any t (Q~ < 0 on ker C)'
                    can_ok = False
                    if found:
                        t *= 4
                        tp = 1.0
                        CC = Cu @ Cu.T
                        while tp > 1e-30:
                            Ma = 2 * tp * CC - tp ** 2 * Cu @ Qy @ Cu.T - 2 * t * tp ** 2 * CC @ CC
                            if np.linalg.eigvalsh(Ma).min() > 0:
                                break
                            tp /= 4
                        tp /= 4
                        # explicit frame: columns (a; y)
                        Bf = np.zeros((na + ny, na + ny), complex)
                        Bf[:na, :ny] = t * Cu
                        Bf[na:, :ny] = np.eye(ny)
                        Bf[:na, ny:] = 1j * np.eye(na) - 1j * t * tp * CC
                        Bf[na:, ny:] = -1j * tp * Cu.T
                        Qfull = np.block([[np.zeros((na, na)), Cu], [Cu.T, Qy]])
                        Mc = Bf.T @ Qfull @ Bf
                        wmin = np.linalg.eigvalsh((Mc + Mc.conj().T) / 2)
                        can_ok = wmin.min() > 0 and abs(np.linalg.det(Bf)) > 0
                        msg = 'tilted canonical plane admissible (t = %.1e, t\' = %.1e): Re Q eigenvalues in [%.2e, %.2e]' % (t, tp, wmin.min(), wmin.max())
                    o = out['V']
                    lms_ok = False
                    msg2 = 'LMS (alpha = %.2f): %d eigenvalues with Re mu <= 0, %d complex; plane not built' % (alpha, o['nbad'], o['ncplx'])
                    if o['nbad'] == 0 and o['ncplx'] == 0:
                        Vv = o['vec'].real
                        gn = np.einsum('ij,ij->j', Vv, Gm @ Vv)
                        Vv = Vv / np.sqrt(np.abs(gn))
                        Bl = Vv * np.where(gn > 0, 1.0, 1j)
                        Ml = Bl.T @ Q @ Bl
                        wl = np.linalg.eigvalsh((Ml + Ml.conj().T) / 2)
                        off = np.max(np.abs(Ml - np.diag(np.diag(Ml)))) / np.max(np.abs(np.diag(Ml)))
                        lms_ok = wl.min() > 0
                        msg2 = 'LMS plane admissible: %d rotated directions, Re Q eigenvalues in [%.2e, %.2e], off-diagonal %.1e' % (
                            int(np.sum(gn < 0)), wl.min(), wl.max(), off)
                    good6 = (can_ok == stable) and (lms_ok or not (stable and o['nbad'] == 0 and o['ncplx'] == 0))
                    ok6 &= good6
                    rows6.append('%s N=%2d: %s; %s' % (tag, N, msg, msg2))

    report('C1b first-order part of the action vanishes (bulk + wall against the bolt term -pi r_h^2 c(r_h))', w_first < 1e-9, 'largest relative residual %.1e' % w_first)
    report('C2 the truncated form is exactly gauge invariant', w_gauge < 1e-9, 'largest |Q W| relative %.1e' % w_gauge)
    report('C3 cone angle free: constraint surface modulo gauge is one-dimensional, the constraint holds exactly on it, action = (1/2) I\'\'_York dr_h^2 for a random lapse', ok3)
    for l in rows3:
        print('      ' + l)
    report('C4 inertia of Q on V/W is (N+3 + [I\'\'>0], N+3 + [I\'\'<0]); the tied truncation has a two-dimensional constraint surface', ok4)
    for l in rows4:
        print('      ' + l)
    report('C4b the g_rr block of the form is -(P/8) int (1 + 3 s r^2) b^2 dr: negative definite', w_bb < 1e-9, 'largest relative difference %.1e' % w_bb)
    report('C5 index bookkeeping: #(Re mu <= 0) >= |neg(Q) - neg(G)| on the slice, cone angle free and tied', ok5,
           '; '.join('%s alpha=%.2f: LMS count right in %d of %d' % (k_[0], k_[1], v_[0], v_[1]) for k_, v_ in sorted(tally.items())))
    for l in rows5:
        print('      ' + l)
    report('C6 the tilted canonical plane is admissible in V/W iff I\'\' > 0 (the LMS plane is reported, not asserted)', ok6)
    for l in rows6:
        print('      ' + l)

    # C7 calibration against the 15 Oct engine: same quadratic forms, same lowest eigenvalues
    try:
        import lms_lambda_positive_checks as eng
        import probe_spectrum as ps
        rows7 = []
        ok7 = True
        for (s, rh, R) in [(0, 1.0, 1.2), (0, 1.0, 2.0), (1, 0.3, 1.0), (1, 1.0, 4.0)]:
            N = 16
            T = Trunc(s, rh, R, N)
            alpha = -1.0
            Gm = T.G(alpha / 2)
            sec = eng.sector(4, 'sph')
            fnum, Lam = eng.background(4, s, T.m)
            dom = eng.Domain(rh, R, 48, kind='r')
            M = sec.build(dom, alpha, Lam, fnum, horizon=0, wall=1)
            rn = dom.u1 + (dom.x + 1) * (dom.u2 - dom.u1) / 2
            Et = sla.null_space(T.tie[None, :])
            rH, rG = [], []
            for _ in range(4):
                co = rng.normal(size=Et.shape[1]) / (1 + np.arange(Et.shape[1])) ** 2
                z = Et @ co
                a, b, c = T.fields(z, rn)
                h = np.concatenate([a, b, c])
                rH.append((h @ M['hess'] @ h) / (z @ T.Q @ z))
                rG.append((h @ M['norm'] @ h) / (z @ Gm @ z))
            rH, rG = np.array(rH), np.array(rG)
            Sb = sla.null_space(np.vstack([T.W.T @ Gm, T.tie[None, :]]), rcond=1e-12)
            mu = sla.eig(Sb.T @ T.Q @ Sb, Sb.T @ Gm @ Sb, right=False)
            mu = np.sort(mu[np.isfinite(mu)].real) * rH.mean() / rG.mean()
            Sv = sla.null_space(T.W.T @ Gm, rcond=1e-12)
            muV = sla.eig(Sv.T @ T.Q @ Sv, Sv.T @ Gm @ Sv, right=False)
            muV = np.sort(muV[np.isfinite(muV)].real) * rH.mean() / rG.mean()
            em = sorted(mm['mu'].real for mm in ps.case(4, s, rh, R, alpha, N=48))[:3]
            good = (np.ptp(rH) < 1e-6 * abs(rH.mean()) and np.ptp(rG) < 1e-6 * abs(rG.mean())
                    and np.min(np.abs(mu - em[0])) < 1e-3 * max(1, abs(em[0])))
            ok7 &= good
            rows7.append('%s rh=%.2f R=%.2f: engine/ours Hessian ratio %.8g (spread %.1e; 16/P = %.8g), norm ratio %.8g (spread %.1e); eigenvalue of the tied truncation nearest the engine lowest: %s; cone angle free: %s; engine lowest three: %s' % (
                'AdS ' if s else 'flat', rh, R, rH.mean(), np.ptp(rH) / abs(rH.mean()), 16 / T.P, rG.mean(), np.ptp(rG) / abs(rG.mean()),
                '%.6f' % mu[np.argmin(np.abs(mu - em[0]))], '%.6f' % muV[np.argmin(np.abs(muV - em[0]))], ' '.join('%.6f' % v for v in em)))
        report('C7 on tied fields the cone-inclusive form is the engine Hessian, and the tied truncation reproduces the engine spectrum', ok7)
        for l in rows7:
            print('      ' + l)
    except Exception as ex:                                  # the engine is optional
        report('C7 engine comparison', False, 'not run: %r' % (ex,))
    print('%d passed, %d failed' % (NP, NF))


if __name__ == '__main__':
    main()
