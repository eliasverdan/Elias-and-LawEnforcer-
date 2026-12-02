"""Referee, ADS2.md, numerics part (b): search for counterexamples to Theorem A, and the real-axis structure.
Own solvers only (ads2_lib.py: collocation for the TT system, Riccati initial-value problem for Phi).

B1  dichotomy scan on Re mu <= 0 < Im mu beyond r*: (Im m > 0) or (Re m > -1/3); and directly, for three alpha,
    that -W = x_lam fails by sign (Im(-W) < 0 <= Im x  or  Re(-W) < 0 < Re x).  Includes R close to r*, the
    imaginary axis, and a fine patch next to the real axis around the negative eigenvalue of unstable cavities.
B2  argument principle for H(mu) = mu R (b+3c) - 2 Phi (f b + q c) (analytic for Re mu <= 0) on the boundary of
    [-X, 0] x [-Y, Y]: number of eigenvalues in the box (expected 0 stable, 1 unstable).
B3  real mu <= 0, s > 0, beyond r*: events (A) m crosses m_p, (B) b vanishes, along the whole trajectory;
    exclusivity, B_R a down-set, number of poles of m(.;R), monotonic r_0(mu), x_lam increasing in mu,
    roots of Z = Z_lam on the negative axis.
(First version of this file: roots were looked for as sign changes of W + x_lam, which misses the narrow window
 m_p < m < -1/3, and x_lam came from an under-resolved collocation at |L| > 5000.  Both replaced.)
"""
import os
import sys
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ads2_lib import Geo, stable_thermo, interp_matrix, x_lam_ivp, H_sec

which = sys.argv[1:] or ['B1', 'B2', 'B3']
ALPHAS = (-0.6, -1.0, -1.9)


def rs_of(s, rh):
    return 1.5 * rh * (1 + s * rh ** 2)


def mu_cap(g, top=300.0, c=22.0):
    return min(top, (c / (g.R - g.rh)) ** 2)


def Zfun(g, mu):
    b, c, _ = g.solve(mu)
    return (c[-1] / b[-1] + 1 / 3) / (mu - 2 * g.s), b[-1]


def Zlam(g, mu, al):
    x = x_lam_ivp(g, mu, al)
    return x * abs(g.Dl[-1]) / (6 * (3 * g.R + x * g.q) * (2 * g.s - mu))


def neg_roots(g, al, cap, n=140):
    """roots of Z = Z_lam on [-cap, 0): sign changes of Z - Z_lam away from poles of m, refined by brentq."""
    xs = -np.logspace(np.log10(cap), -5, n)
    Zb = [Zfun(g, x) for x in xs]
    d = np.array([zb[0] - Zlam(g, x, al) for zb, x in zip(Zb, xs)])
    bs = np.array([zb[1] for zb in Zb])
    out = []
    for i in range(n - 1):
        if np.sign(d[i]) != np.sign(d[i + 1]) and np.sign(bs[i]) == np.sign(bs[i + 1]):
            out.append(brentq(lambda x: Zfun(g, x)[0] - Zlam(g, x, al), xs[i], xs[i + 1], xtol=1e-11))
    return out


beyond = [(1, 0.3, 0.55), (1, 0.3, 1.0), (1, 0.3, 2.0), (1, 0.45, 0.9), (1, 0.45, 1.1), (1, 0.6, 1.3), (1, 0.6, 2.4), (1, 0.6, 6.0),
          (1, 1.0, 3.2), (1, 1.0, 4.0), (1, 1.0, 8.0), (1, 2.0, 16.0), (0, 1.0, 1.6), (0, 1.0, 3.0), (0, 1.0, 6.0), (0.05, 1.0, 2.0), (4, 0.3, 0.9)]
near = [(s, rh, rs_of(s, rh) * (1 + e)) for (s, rh) in ((1, 0.3), (1, 0.6), (1, 1.0), (0, 1.0)) for e in (1e-3, 1e-2, 5e-2)]

if 'B1' in which:
    print('== B1 dichotomy scan')
    tot = bad = nIm = nRe = 0
    badsec = nsec = 0
    worst_margin = np.inf
    skipped = 0
    npatch = 0
    for (s, rh, R) in beyond + near:
        g = Geo(s, rh, R, 90)
        g2 = Geo(s, rh, R, 130)
        cap = mu_cap(g)
        res = np.concatenate([[0.0], np.logspace(-4, np.log10(cap), 16)])
        ims = np.logspace(-5, np.log10(cap), 18)
        pts = [(complex(-a, b_), False) for a in res for b_ in ims]
        roots = sorted(set(np.round([x0 for al in ALPHAS for x0 in neg_roots(g, al, cap)], 9)))
        for x0 in roots:
            pts += [(complex(x0 * (1 + d), abs(x0) * e), True) for d in (-0.3, -0.1, -0.01, -1e-3, 0, 1e-3, 0.01, 0.1, 0.3) for e in (1e-7, 1e-5, 1e-3, 1e-2, 0.1)]
        for (mu, patch) in pts:
            b, c, _ = g.solve(mu)
            m = c[-1] / b[-1]
            if abs(mu) > 30:      # convergence guard at large |mu|
                b2, c2, _ = g2.solve(mu)
                if abs(c2[-1] / b2[-1] - m) > 1e-6 * abs(m):
                    skipped += 1
                    continue
            tot += 1
            npatch += patch
            A = m.imag > 0
            B = m.real > -1 / 3
            nIm += A
            nRe += (B and not A)
            if not (A or B):
                bad += 1
                print('   VIOLATION s=%g rh=%g R=%g mu=%s m=%s' % (s, rh, R, mu, m))
            W = g.W(b, c)
            worst_margin = min(worst_margin, max(W.imag, W.real) / abs(W))
            if patch or tot % 9 == 0:   # the full sign test against x_lam (my own Phi)
                for al in ALPHAS:
                    x = x_lam_ivp(g, mu, al)
                    nsec += 1
                    okx = x.real > 0 and x.imag > 0
                    okw = (W.imag > 0) or (W.real > 0)
                    if not (okx and okw):
                        badsec += 1
                        print('   SECULAR SIGN FAILURE s=%g rh=%g R=%g mu=%s alpha=%g W=%s x=%s' % (s, rh, R, mu, al, W, x))
        print('   done s=%g rh=%g R=%.4f (thermo-%s); negative-axis roots %s' % (s, rh, R, 'stable' if stable_thermo(s, rh, R) else 'unstable', roots))
        sys.stdout.flush()
    print('   %d points, %d geometries (%d with R within 5%% of r*), %d of the points in patches next to a negative eigenvalue;'
          % (tot, len(beyond + near), len(near), npatch))
    print('   Im m > 0 at %d, else Re m > -1/3 at %d, neither at %d; skipped (unconverged) %d' % (nIm, nRe, bad, skipped))
    print('   min over points of max(Im W, Re W)/|W| = %.3e ; sign tests against x_lam: %d, failures %d' % (worst_margin, nsec, badsec))

if 'B2' in which:
    print('== B2 argument principle: zeros of H in the box [-X, 0] x [-Y, Y]')

    def count(g, alpha, X, Y):
        corners = [complex(0, -Y), complex(0, Y), complex(-X, Y), complex(-X, -Y), complex(0, -Y)]
        total = 0.0
        for a, b_ in zip(corners[:-1], corners[1:]):
            ts = list(np.linspace(0, 1, 31))
            vals = [H_sec(g, a + (b_ - a) * t, alpha) for t in ts]
            i = 0
            while i < len(ts) - 1:
                d = np.angle(vals[i + 1] / vals[i])
                if abs(d) > 0.7 and ts[i + 1] - ts[i] > 1e-9:
                    tm = (ts[i] + ts[i + 1]) / 2
                    ts.insert(i + 1, tm)
                    vals.insert(i + 1, H_sec(g, a + (b_ - a) * tm, alpha))
                    continue
                total += d
                i += 1
        return total / (2 * np.pi)

    cases = [(1, 0.3, 0.495), (1, 0.3, 0.55), (1, 0.3, 1.0), (1, 0.45, 0.9), (1, 0.45, 1.1), (1, 0.6, 1.3), (1, 0.6, 2.4), (1, 0.6, 6.0),
             (1, 1.0, 3.2), (1, 1.0, 8.0), (0, 1.0, 1.6), (0, 1.0, 3.0), (0, 1.0, 1.501), (1, 0.6, rs_of(1, 0.6) * 1.01), (1, 0.2, 0.33)]
    for (s, rh, R) in cases:
        g = Geo(s, rh, R, 100)
        X = Y = min(40.0, 0.5 * mu_cap(g))
        row = ['%+.3f' % count(g, al, X, Y) for al in ALPHAS]
        print('   %-4s rh=%.2f R=%6.3f R/r*=%.3f thermo-%s box %4.1f: zeros (alpha=-0.6,-1.0,-1.9) = %s ; negative-axis roots in the box at alpha=-1: %s'
              % ('flat' if s == 0 else 'AdS', rh, R, R / g.rs, 'stable  ' if stable_thermo(s, rh, R) else 'unstable', X, ' '.join(row),
                 np.round(neg_roots(g, -1.0, X), 5)))
        sys.stdout.flush()

if 'B3' in which:
    print('== B3 real axis, s > 0, beyond r*')
    geos = [(1, 0.2, 0.33), (1, 0.3, 0.495), (1, 0.3, 0.55), (1, 0.3, 1.0), (1, 0.3, 2.0), (1, 0.45, 0.9), (1, 0.45, 1.03), (1, 0.45, 1.1), (1, 0.45, 3.0),
            (1, 0.5, 1.2), (1, 0.5, 1.5), (1, 0.6, 1.3), (1, 0.6, 2.4), (1, 0.6, 6.0), (1, 1.0, 3.2), (1, 1.0, 4.0), (1, 1.0, 8.0),
            (1, 2.0, 16.0), (0.05, 1.0, 2.0), (0.05, 1.0, 4.0), (4, 0.3, 0.9), (4, 0.2, 0.5)]
    allok = True
    for (s, rh, R) in geos:
        g = Geo(s, rh, R, 120)
        gc = Geo(s, rh, R, 170)
        cap = mu_cap(g, top=5000.0, c=30.0)
        mus = -np.concatenate([np.logspace(np.log10(cap), -5, 200), [0.0]])       # increasing in mu, ends at 0
        # keep only the mu at which the wall value m(R) is converged (N = 120 against N = 170) to 1e-7
        keep = []
        for mu in mus:
            b, c, _ = g.solve(mu)
            b2, c2, _ = gc.solve(mu)
            keep.append(abs(c2[-1] / b2[-1] - c[-1] / b[-1]) <= 1e-7 * abs(c2[-1] / b2[-1]))
        keep = np.array(keep)
        first = int(np.argmax(np.cumsum(~keep[::-1])[::-1] == 0))          # drop everything below the last unconverged point
        mus = mus[first:]
        cap = -mus[0]
        rr = np.linspace(g.rs * (1 + 1e-6), R, 1200)
        IM = interp_matrix(g, rr)
        fr = 1 + s * rr ** 2 - g.M / rr
        qr = (1 + 3 * s * rr ** 2 + 3 * fr) / 2
        ev, r0s, mR, bR = [], [], [], []
        both = multi = after_bad = 0
        conv = 0.0
        for j, mu in enumerate(mus):
            b, c, _ = g.solve(mu)
            if j < 6:
                b2, c2, _ = gc.solve(mu)
                conv = max(conv, abs(c2[-1] / b2[-1] - c[-1] / b[-1]) / abs(c2[-1] / b2[-1]))
            bb = IM @ b
            cc = IM @ c
            zb = np.where(np.sign(bb[:-1]) != np.sign(bb[1:]))[0]
            h = fr * bb + qr * cc                       # zero with b != 0  <=>  m = m_p
            zh = np.where(np.sign(h[:-1]) != np.sign(h[1:]))[0]
            if len(zb) > 1 or len(zh) > 1:
                multi += 1
            if len(zb) and len(zh):
                both += 1
            e = 'B' if len(zb) else ('A' if len(zh) else '-')
            ev.append(e)
            r0s.append(rr[zb[0]] if len(zb) else np.nan)
            mm = cc / bb
            if e == 'B' and np.any(mm[zb[0] + 2:] <= 0):
                after_bad += 1
            if e == 'A' and np.any(mm[zh[0] + 2:] <= -fr[zh[0] + 2:] / qr[zh[0] + 2:]):
                after_bad += 1
            mR.append(c[-1] / b[-1])
            bR.append(b[-1])
        ev = np.array(ev)
        mR = np.array(mR)
        bR = np.array(bR)
        r0s = np.array(r0s)
        isB = ev == 'B'
        downset = (not isB.any()) or isB[:np.where(isB)[0].max() + 1].all()
        jump = np.sign(bR[:-1]) != np.sign(bR[1:])
        poles = int(np.sum(jump))
        r0ok = np.all(np.diff(r0s[isB]) >= -1e-9)
        Z = (mR + 1 / 3) / (mus - 2 * s)
        Zmono = np.all(np.diff(Z)[~jump] < 0)
        Wn = g.R * (1 + 3 * mR) / (g.fR + g.q * mR)
        xin = True
        nroots = []
        zlin = True
        for al in ALPHAS:
            xl = np.array([x_lam_ivp(g, x, al) for x in mus[:-1]])
            xin &= bool(np.all(np.diff(xl) > 0) and np.all(xl > 0))
            Zl = xl * abs(g.Dl[-1]) / (6 * (3 * g.R + xl * g.q) * (2 * s - mus[:-1]))
            zlin &= bool(np.all(np.diff(Zl) > 0))
            d = Z[:-1] - Zl
            nroots.append(int(np.sum((np.sign(d[:-1]) != np.sign(d[1:])) & ~jump[:-1])))
        ev0 = ev[-1]
        thermo = stable_thermo(s, rh, R)
        okB = (max(nroots) == 0) if ev0 != 'A' else (max(nroots) <= 1)
        consistent = (ev0 != 'A') == bool(thermo)
        ok = (both == 0 and multi == 0 and after_bad == 0 and downset and poles <= 1 and r0ok and Zmono and xin and zlin and okB)
        allok &= ok
        print('   s=%-4g rh=%.2f R=%6.3f R/r*=%.3f |mu|<=%5.0f (conv %.0e) thermo-%s ev(0)=%s | A:%3d B:%3d -:%3d | both %d multi %d after-bad %d | B down-set %s | poles %d | r0 incr %s | Z decr %s | x_lam incr %s Z_lam incr %s | roots %s | W(0)=%.4g min W=%.4g | %s%s'
              % (s, rh, R, R / g.rs, cap, conv, 'stable  ' if thermo else 'unstable', ev0, np.sum(ev == 'A'), np.sum(isB), np.sum(ev == '-'), both, multi, after_bad,
                 downset, poles, r0ok, Zmono, xin, zlin, nroots, Wn[-1], Wn.min(), 'OK' if ok else 'CHECK', '' if consistent else ' [ev(0) vs thermo MISMATCH]'))
        sys.stdout.flush()
    print('   all structural claims hold on every geometry: %s' % allok)
