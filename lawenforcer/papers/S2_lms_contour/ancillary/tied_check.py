"""Does the referee's tied truncation with bolt-concentrated functions contradict PROOF.md / ADS2.md / UNSTABLE.md?

Referee of ALPHA.md, M2(a): in the family
    V = {(a,0,0): a in S} + {(0,phi,phi): phi in S} + York's tangent + gauge directions,   tied (a(r_h) = b(r_h)),
with S = (r - R) P_k (k <= 6) plus (r - R) exp(-x/(eps L)), eps = 1/100, 1/1000, the LMS operator has one eigenvalue
with Re mu <= 0 on a STABLE saddle for alpha <= -1.9.  The theorems say the continuum operator on smooth fields has none.

Own code: the form Q is the cone-inclusive density of cone_repair.py evaluated on functions given by their jets
(no polynomial coefficients), so non-polynomial fields and gauge directions are allowed.

V0  validation: gauge invariance, York's Hessian, engine's lowest eigenvalue in the plain polynomial family
E1  reproduce the referee's case
E2  refine: more polynomials, more exponentials, gauge directions that resolve the exponentials
"""
import os
import sys
import numpy as np
import scipy.linalg as sla
from numpy.polynomial import Chebyshev as Ch
from numpy.polynomial.legendre import leggauss
import io
import contextlib

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
with contextlib.redirect_stdout(io.StringIO()):
    import cone_repair as cr


import sympy as sp
_x, _rh = sp.symbols('x r_h', positive=True)


def _exact(e):
    # remove the spurious half-integer powers, then write everything in x = r - r_h so that f = x q/r is exact
    e = sp.powdenest(sp.powsimp(e, force=True), force=True)
    e = e.subs(cr.m_, _rh + cr.s_ * _rh ** 3).subs(cr.r, _rh + _x)
    e = sp.cancel(sp.together(e))
    assert not e.atoms(sp.Pow) or all(p.exp.is_integer for p in e.atoms(sp.Pow)), e
    return e


KX = sp.lambdify((_x, cr.s_, _rh), cr.Kmat.applyfunc(_exact), 'numpy')


class Vec:
    """A perturbation given by callables of x = r - r_h returning the jets (a, b, b', c, c', c'')."""
    def __init__(self, fn):
        self.fn = fn


class Sys:
    def __init__(self, s, rh, R, nq=1000, power=7):
        self.s, self.rh, self.R = s, rh, R
        self.m = rh + s * rh ** 3
        self.L = R - rh
        self.P = 4 * np.pi * rh / (1 + 3 * s * rh ** 2)
        t, w = leggauss(nq)
        t = (t + 1) / 2
        self.x = self.L * t ** power
        self.wr = (w / 2) * self.L * power * t ** (power - 1)
        self.r = rh + self.x
        self.K = np.array([np.array(KX(xx, s, rh), float) for xx in self.x])
        self.Wm = np.array(cr.W_num(R, s, self.m), float)
        self.dom = [rh, R]

    # ---- building blocks, all as functions of x (never of r - r_h formed by subtraction)
    def geom(self, x):
        r = self.rh + x
        q = 1 + self.s * (r ** 2 + r * self.rh + self.rh ** 2)
        qp = self.s * (2 * r + self.rh)
        F = 2 * self.s * r ** 3 + self.m
        Fp = 6 * self.s * r ** 2
        return r, q, qp, F, Fp

    def cheb(self, k, x):
        c = Ch.basis(k, domain=self.dom)
        r = self.rh + x
        return c(r), c.deriv(1)(r), (c.deriv(2)(r) if k >= 2 else 0 * r)

    def profile(self, kind, k, eps, x):
        """w, w', w'' for w = T_k (kind 'p') or T_k exp(-x/(eps L)) (kind 'e')."""
        T, T1, T2 = self.cheb(k, x)
        if kind == 'p':
            return T, T1, T2
        e = np.exp(-x / (eps * self.L))
        d = -1.0 / (eps * self.L)
        return T * e, (T1 + d * T) * e, (T2 + 2 * d * T1 + d * d * T) * e

    def S(self, kind, k, eps):
        """(r - R) w and its first two derivatives."""
        def fn(x):
            w, w1, w2 = self.profile(kind, k, eps, x)
            y = x - self.L                                  # r - R
            return y * w, w + y * w1, 2 * w1 + y * w2
        return fn

    def lapse(self, Sfn):
        return Vec(lambda x: (Sfn(x)[0], 0 * x, 0 * x, 0 * x, 0 * x, 0 * x))

    def trace(self, Sfn):
        def fn(x):
            v, v1, v2 = Sfn(x)
            return (0 * x, v, v1, v, v1, v2)
        return Vec(fn)

    def york(self):
        s, rh, R, m, L = self.s, self.rh, self.R, self.m, self.L

        def fn(x):
            r, q, qp, F, Fp = self.geom(x)
            Pn = R - 2 * (r + rh) - s * (r + rh) * (r ** 2 + rh ** 2) + 2.5 * m
            Pn1 = -2 - s * ((r ** 2 + rh ** 2) + (r + rh) * 2 * r)
            b = Pn / (L * q)
            b1 = (Pn1 * q - Pn * qp) / (L * q ** 2)
            return (0 * x, b, b1, (L - x) / L, -1.0 / L + 0 * x, 0 * x)
        return Vec(fn)

    def gauge(self, kind, k, eps):
        """xi = r x (r - R) w."""
        def fn(x):
            r, q, qp, F, Fp = self.geom(x)
            w, w1, w2 = self.profile(kind, k, eps, x)
            y = x - self.L
            p3, p31, p32 = r * x * y, x * y + r * y + r * x, 2 * (y + x + r)
            xi1 = p31 * w + p3 * w1
            xi2 = p32 * w + 2 * p31 * w1 + p3 * w2
            a = F * y * w / q
            a1 = (Fp * y * w + F * w + F * y * w1) / q - F * y * w * qp / q ** 2
            c = 2 * x * y * w
            c1 = 2 * (y * w + x * w + x * y * w1)
            c2 = 2 * (2 * w + 2 * y * w1 + 2 * x * w1 + x * y * w2)
            return (a, 2 * xi1 - a, 2 * xi2 - a1, c, c1, c2)
        return Vec(fn)

    # ---- forms
    def jets(self, vecs, x):
        return np.array([np.array(v.fn(x)) for v in vecs])          # nvec, 6, npts

    def forms(self, vecs, lam):
        J = self.jets(vecs, self.x)
        Q = np.einsum('aip,pij,bjp->ab', J * self.wr, self.K, J, optimize=True)
        JR = self.jets(vecs, np.array([self.L]))[:, :, 0]
        BR = JR[:, [1, 4]]
        Q = self.P * (Q + BR @ self.Wm @ BR.T)
        Q = (Q + Q.T) / 2
        wr2 = self.wr * self.r ** 2
        A, B, C = J[:, 0], J[:, 1], J[:, 3]
        tr = A + B + 2 * C
        G = lambda l_: (A * wr2) @ A.T + (B * wr2) @ B.T + 2 * (C * wr2) @ C.T + l_ * (tr * wr2) @ tr.T
        J0 = self.jets(vecs, np.array([0.0]))[:, :, 0]
        tie = J0[:, 0] - J0[:, 1]
        ch = J0[:, 3]
        return Q, G, tie, ch


def family(sy, npoly, eps_list, Mpoly, gauge_eps=(), kg=2):
    Sf = [sy.S('p', k, None) for k in range(npoly + 1)] + [sy.S('e', 0, e) for e in eps_list]
    vecs = [sy.lapse(f) for f in Sf] + [sy.trace(f) for f in Sf] + [sy.york()]
    n0 = len(vecs)
    vecs += [sy.gauge('p', k, None) for k in range(Mpoly)]
    for e in gauge_eps:
        vecs += [sy.gauge('e', k, e) for k in range(kg)]
    return vecs, n0, len(Sf)


def lms(sy, vecs, n0, alpha, tied=True):
    Q, G, tie, ch = sy.forms(vecs, alpha / 2)
    Gm = G(alpha / 2)
    Wi = np.arange(n0, len(vecs))
    # L2-orthonormalise the gauge set inside its span to control conditioning
    G0 = G(0.0)
    w, U = np.linalg.eigh(G0[np.ix_(Wi, Wi)])
    keep = w > 1e-11 * w.max()
    Tm = np.zeros((len(vecs), int(keep.sum())))
    Tm[Wi] = U[:, keep] / np.sqrt(w[keep])
    gres = np.linalg.norm(Q @ Tm, 2) / np.linalg.norm(Q, 2)
    # work in span(non-gauge vectors, retained gauge combinations): gauge vectors dropped by the cutoff leave V too
    Eb = np.zeros((len(vecs), n0 + Tm.shape[1]))
    Eb[:n0, :n0] = np.eye(n0)
    Eb[:, n0:] = Tm
    Q, Gm, tie = Eb.T @ Q @ Eb, Eb.T @ Gm @ Eb, tie @ Eb
    Tm = np.vstack([np.zeros((n0, Tm.shape[1])), np.eye(Tm.shape[1])])
    rows = [Tm.T @ Gm]
    if tied:
        rows.append(tie[None, :])
    Sb = sla.null_space(np.vstack(rows), rcond=1e-12)
    Qs, Gs = Sb.T @ Q @ Sb, Sb.T @ Gm @ Sb
    mu, vec = sla.eig(Qs, Gs)
    ok = np.isfinite(mu)
    mu, vec = mu[ok], vec[:, ok]
    sc = np.median(np.abs(mu))
    bad = mu[mu.real <= 1e-9 * sc]
    wg = np.linalg.eigvalsh((Gs + Gs.T) / 2)
    return dict(mu=mu * 16 / sy.P, bad=bad * 16 / sy.P, gres=gres, gneg=int(np.sum(wg < 0)), gcond=np.abs(wg).min() / np.abs(wg).max(),
                rank=int(keep.sum()), Q=Q, tie=tie, ch=ch, dim=Sb.shape[1])


def show(tag, o, ref=None):
    mu = o['mu']
    real_pos = np.sort(mu.real[(mu.real > 0) & (np.abs(mu.imag) < 1e-7 * np.abs(mu))])
    near = '' if ref is None else '; nearest to engine lowest %.6f: %.6f' % (ref, mu.real[np.argmin(np.abs(mu - ref))])
    print('%s: slice dim %d, gauge rank %d, gauge residual %.0e; Re mu <= 0: %d %s; lowest positive %.5f; G-negative %d, |G|min/max %.0e%s' % (
        tag, o['dim'], o['rank'], o['gres'], len(o['bad']), '[' + ' '.join('%.4g' % b.real for b in np.sort(o['bad'])) + ']',
        real_pos[0] if len(real_pos) else np.nan, o['gneg'], o['gcond'], near))
    sys.stdout.flush()


if __name__ == '__main__':
    # "the engine": the local probe_spectrum.py (this folder, on sys.path via HERE), which loads the 15 Oct engine.
    # (13 Nov 2026, referee m4: a dead sys.path line to ../lms_positive_lambda_2026-10-15 was removed here.)
    import probe_spectrum as ps
    s, rh, R = (1, 1.0, 4.0) if 'ads' in sys.argv else (0, 1.0, 1.2)
    sy = Sys(s, rh, R)
    d1, d2 = cr.d2I_york(s, rh, R)
    # V0
    vecs, n0, nS = family(sy, 12, [], 12)
    o = lms(sy, vecs, n0, -1.0001, tied=True)
    yk = vecs[2 * nS]
    Qy, _, _, chy = sy.forms([yk], 0.0)
    print('V0 York tangent: Q/((1/2) I\'\' dr_h^2) - 1 = %.1e' % (Qy[0, 0] / (0.5 * d2 * (rh * chy[0] / 2) ** 2) - 1))
    show('V0 plain polynomial family n = 12, M = 12, tied, alpha = -1.0001', o)
    eng = {}
    for al in (-1.5, -1.9, -1.97):
        em = sorted(mm['mu'].real for mm in ps.case(4, s, rh, R, al, N=48))
        eng[al] = em
        print('engine (nodal, N = 48), alpha = %.2f: eigenvalues with Re mu <= 0: %d; lowest three %s' % (al, sum(e <= 0 for e in em), ' '.join('%.5f' % e for e in em[:3])))
    # E1 reproduce
    print('E1 the referee\'s case: %s rh=%.1f R=%.1f, S = (r-R)P_6 + exp(1/100) + exp(1/1000), polynomial gauge M = 60' % ('AdS' if s else 'flat', rh, R))
    for al in (-1.5, -1.8, -1.9, -1.97):
        vecs, n0, nS = family(sy, 6, [1e-2, 1e-3], 60)
        show('   tied alpha = %.2f' % al, lms(sy, vecs, n0, al, tied=True), ref=eng.get(al, [None])[0])
    # E2 refinements at alpha = -1.97 and -1.9
    for al in (-1.97, -1.9):
        ref = eng[al][0]
        print('E2 refinements, tied, alpha = %.2f (engine lowest %.5f)' % (al, ref))
        for npoly in (6, 12, 20, 30):
            vecs, n0, nS = family(sy, npoly, [1e-2, 1e-3], 60)
            show('   more polynomials: P_%d + 2 exp, gauge M = 60' % npoly, lms(sy, vecs, n0, al), ref)
        for eps_list in ([1e-2], [1e-3], [1e-1, 1e-2, 1e-3], [1e-1, 3e-2, 1e-2, 3e-3, 1e-3], [1e-2, 1e-3, 1e-4]):
            vecs, n0, nS = family(sy, 6, eps_list, 60)
            show('   exponentials %s, P_6, gauge M = 60' % eps_list, lms(sy, vecs, n0, al), ref)
        for gauge_eps, kg in (((1e-2, 1e-3), 1), ((1e-2, 1e-3), 3), ((1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4), 3)):
            vecs, n0, nS = family(sy, 6, [1e-2, 1e-3], 60, gauge_eps=gauge_eps, kg=kg)
            show('   gauge resolving the exponentials: eps %s x %d, P_6 + 2 exp' % (gauge_eps, kg), lms(sy, vecs, n0, al), ref)
        for M in (20, 40, 60):
            vecs, n0, nS = family(sy, 6, [1e-2, 1e-3], M)
            show('   polynomial gauge M = %d, P_6 + 2 exp' % M, lms(sy, vecs, n0, al), ref)
