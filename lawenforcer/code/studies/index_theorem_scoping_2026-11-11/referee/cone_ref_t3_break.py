"""Referee test 3: attempts to break the headline of CONE.md (no truncation makes both contours admissible).

Families (all with the cone angle free unless 'tied'):
  ISO   gauge-fixed, non-product:  {(a, phi, phi): a, phi in S} + York's exact tangent u0, S = (r-R) P_n [/q];
        optionally with M exact gauge directions adjoined (kind 'w'), so that the LMS slice is a real slice.
  ALG   the note's V modulo W in the algebraic gauge c = c0 (R - r), with M exact gauge directions adjoined
        (M = N-1 is the note's V; M > N-1 leaves the product class but keeps Q on V/W unchanged).
"""
import sys
import numpy as np
import cone_ref_lib as L
from cone_ref_lib import RF


def york_tangent(g):
    """c = (R - r)/(R - r_h) (so c(r_h) = 1), b = regular solution of the constraint: (r - r_h) p_b = int_rh^r [...]"""
    c = (g.R - g.r) / (g.R - g.rh)
    rf = (g.r - g.rh) * g.q
    r2f = g.r * rf
    integrand = c + r2f * c.deriv(2) + (3 * rf + g.F / 2) * c.deriv()
    I = integrand.integ()
    I = I - I(g.rh)
    pb, rem = divmod(I, g.r - g.rh)
    assert np.max(np.abs(rem.coef)) < 1e-10 * np.max(np.abs(pb.coef))
    return RF(g, pb, 1), RF(g, c, 0)


def iso_space(g, n, withq=False, M=0, na=None, wall2=False, u0=True):
    S = L.Space(g)
    z = L.zero(g)
    k_ = 1 if withq else 0
    na = n if na is None else na
    for k in range(na + 1):
        S.add(RF(g, (g.r - g.R) * g.poly(k), k_), z, z, 'a')
    for k in range(n + 1):
        ph = RF(g, (g.r - g.R) * g.poly(k), k_)
        S.add(z, ph, ph, 'y')
    if u0:
        b0, c0 = york_tangent(g)
        S.add(z, b0, c0, 'y')
    for k in range(M):
        S.gauge(g.poly(k), 'w', wall2=wall2)
    return S.finish()


def alg_space(g, N, M):
    S = L.Space(g)
    z = L.zero(g)
    for k in range(N + 3):
        S.add(RF(g, (g.r - g.R) * g.poly(k), 1), z, z, 'a')
    for k in range(N + 3):
        S.add(z, RF(g, g.poly(k), 1), z, 'y')
    S.add(z, z, RF(g, g.R - g.r, 0), 'y')
    for k in range(M):
        S.gauge(g.poly(k), 'w')
    return S.finish()


if __name__ == '__main__':
    AL = (-0.51, -0.55, -0.8, -1.2, -1.6, -1.9, -1.99)
    geoms = [(0, 1.0, 1.2), (0, 1.0, 1.45), (1, 1.0, 4.0), (1, 0.3, 0.45), (0, 1.0, 2.0), (1, 0.3, 1.0)]
    which = sys.argv[1] if len(sys.argv) > 1 else 'iso'
    for (s, rh, R) in geoms:
        g = L.Geom(s, rh, R)
        d1, d2 = g.d2I()
        print('=== %s rh=%.2f R=%.2f  I\'\' = %+.4f (%s)' % ('AdS' if s else 'flat', rh, R, d2, 'stable' if d2 > 0 else 'UNSTABLE'))
        if which == 'iso':
            for withq in (False, True):
                for n in (4, 8, 12, 16):
                    for M in (0, 4, n, 2 * n):
                        o = L.analyse(iso_space(g, n, withq=withq, M=M), alphas=AL)
                        good = o['can_ok'] and all(l['nbad'] == 0 for l in o['lms'])
                        print(L.line('  ISO %s n=%2d M=%2d %s:' % ('/q' if withq else '  ', n, M, 'BOTH-ADMISSIBLE' if good else ''), o))
                        sys.stdout.flush()
        if which == 'alg':
            for N in (6, 10):
                for M in (N - 1, N + 1, N + 3, N + 6, 2 * N + 4, 3 * N + 6):
                    o = L.analyse(alg_space(g, N, M), alphas=AL)
                    good = o['can_ok'] and all(l['nbad'] == 0 for l in o['lms'])
                    print(L.line('  ALG N=%2d M=%2d %s:' % (N, M, 'BOTH-ADMISSIBLE' if good else ''), o))
                    sys.stdout.flush()
