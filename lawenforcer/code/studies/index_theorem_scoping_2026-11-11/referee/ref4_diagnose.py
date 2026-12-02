"""Referee script 4. Diagnose the failures of ref3 P/X: are they resolution artefacts of the N = 60 collocation?
Uses (i) collocation at increasing N and (ii) my own initial-value integration (scipy DOP853 or Radau, own series start),
neither of which is the authors' integrator."""
import sys
import numpy as np
from ref_util import csolve
import ref3_numerics as r3


def ivp_bc(mu, s, rh, R, e0=1e-4, method='DOP853'):
    m, f = r3.geom(s, rh)
    ph = 1 + 3 * s * rh ** 2
    c1 = (mu * rh ** 2 + 2 * ph + 2) / (rh * ph)        # re-derived by hand in the report
    b1 = (-4 / rh - c1) / 2
    x0 = rh * e0

    def F(x, y):
        fx = 1 + s * x * x - m / x
        u = 1 + 3 * s * x * x
        D = u - 3 * fx
        return [-((fx + u) * y[0] + D * y[1]) / (fx * x), ((mu * x * x - 2 * fx) * y[0] - 2 * (D + 1) * y[1]) / (x * D)]
    y = csolve(F, (rh + x0, R), [1 + b1 * x0, -1 + c1 * x0], method=method)
    return y[0], y[1]


def W_ivp(mu, s, rh, R, **k):
    m, f = r3.geom(s, rh)
    b, c = ivp_bc(mu, s, rh, R, **k)
    fR = f(R)
    q = R * (2 * s * R + m / R ** 2) / 2 + 2 * fR
    return R * (b + 3 * c) / (fR * b + q * c), c / b, (fR, q)


def W_conv(mu, s, rh, R):
    """collocation with N doubled until two successive values agree to 1e-8; returns W, m, N or None"""
    prev = None
    for N in (60, 100, 160, 240):
        W, mm, res, (fR, q) = r3.W_of(mu, s, rh, R, N=N)
        if prev is not None and abs(W - prev) < 1e-8 * abs(W):
            return W, mm, N, (fR, q)
        prev = W
    return None


if __name__ == '__main__':
    geoms = [(0, 1.0, 1.05), (0, 1.0, 1.3), (0, 1.0, 1.48), (1, 1.0, 1.2), (1, 1.0, 2.5), (1, 1.0, 2.95),
             (1, 0.3, 0.4), (1, 0.3, 0.485), (1, 3.0, 10.0), (1, 3.0, 44.0), (0.01, 1.0, 1.5), (25.0, 1.0, 30.0)]
    res_ = np.concatenate([[0.0], np.logspace(-3, 2.7, 16)])
    ims = np.logspace(-4, 2.7, 16)
    tot = 0
    bad = dict(ImW=0, ReW=0, a1=0, j=0, P=0, axis=0)
    unconv = 0
    nsub = 0
    disagree = 0
    jmin = 9
    margin = 9
    for (s, rh, R) in geoms:
        m, f = r3.geom(s, rh)
        W0, m0, (fR, q) = W_ivp(0.0, s, rh, R)
        W0 = W0.real
        nb = dict(bad)
        for x in np.concatenate([[0.0], np.logspace(-3, 3.5, 40)]):
            Wx, mx, _ = W_ivp(-x, s, rh, R)
            ok = (0 < Wx.real < 3 * R / q) and abs(Wx.imag) < 1e-8 and mx.real < -1 / 3
            bad['axis'] += not ok
            tot += 1
        pts = [complex(-re, im) for re in res_ for im in ims] + [complex(re, im) for re in np.logspace(-2, 2, 9) for im in ims[4:]]
        for mu in pts:
            W, mm, _ = W_ivp(mu, s, rh, R)
            tot += 1
            if tot % 9 == 0:                       # converged collocation on a subsample
                nsub += 1
                cv = W_conv(mu, s, rh, R)
                if cv is None:
                    unconv += 1
                elif abs(cv[0] - W) > 1e-6 * abs(W):
                    disagree += 1
            im = mu.imag
            a1 = mm.imag / im
            bad['ImW'] += not W.imag < 0
            bad['a1'] += not a1 > 0
            if mu.real <= 0:
                j = mu.real * a1 - mm.real
                P = fR + 3 * q * abs(mm) ** 2 - (q + 3 * fR) * j + 6 * fR * mu.real * a1
                bad['ReW'] += not W.real >= W0 * (1 - 1e-7)
                bad['j'] += not j > 1 / 3
                bad['P'] += not ((mu * W).imag > 0 and P > 0)
                jmin = min(jmin, j)
                margin = min(margin, W.real / W0 - 1)
        print('s=%g rh=%g R=%g : cumulative failures %s  unconverged-colloc %d  colloc/ivp disagreements %d' % (s, rh, R, bad, unconv, disagree), flush=True)
    print('collocation subsample size %d' % nsub)
    print('points %d ; failures %s ; min j %.4f ; min (Re W/W(0) - 1) %.2e ; collocation not converged at %d points; '
          'converged collocation disagrees with my IVP (>1e-6) at %d points' % (tot, bad, jmin, margin, unconv, disagree))
