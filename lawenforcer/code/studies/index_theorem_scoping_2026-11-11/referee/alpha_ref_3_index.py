"""Referee: the index of the reduced DeWitt metric on the ISO low-resolution fields.  Own code (alpha_ref_lib).

R-A2  reproduce table A2 (n = 6; polynomial M = 6, 12, 24, 48; M = 6 with ln, ln^2 times 4 polynomials)
R-B1  reproduce B1 (40 polynomial + ln, ln^2, ln^3 times 10; n = 3, 6, 12, 20; grid step 0.005)
R-B2  reproduce B2 (sign change of the reduced norm of (R - r)/L exp(-x/(eps L)))
P1    push: excess = neg(G_red) - dim S across the whole window, n up to 40, rich gauge sets (more logarithmic
      powers, fractional powers x^sigma), bisected threshold, largest excess, behaviour near alpha = -4/3
P2    sensitivity: cutoff of the orthonormalisation, inertia tolerance, quadrature
P3    lapse block of G_red: how many lapse directions have negative reduced norm, bolt-vanishing lapses included
P4    fields concentrated at the bolt added to S
P5    tied subspace with the rich (logarithmic) gauge set
In the P runs S is L2(r^2 dr)-orthonormalised first (York's tangent normalised), so the eigenvalues of G_red are
Rayleigh quotients against L2 and the relative tolerance of the inertia count means something.
"""
import sys
import numpy as np
from scipy.optimize import brentq
import alpha_ref_lib as L

mode = sys.argv[1] if len(sys.argv) > 1 else 'all'


def counts(red, lam, tol=1e-9):
    Gr, wmin = red.red(lam)
    ne, nz, npos, w = L.inertia(Gr, tol)
    return ne, nz, wmin, np.abs(w).min() / np.abs(w).max()


def first_on_grid(red, nexp, grid):
    for al in grid:
        if counts(red, al / 2)[0] > nexp:
            return al
    return None


def bisect_threshold(red, nexp, lo=-1.99, hi=-0.51, it=40, tol=1e-9):
    """largest alpha with neg > nexp, assuming a single switch between hi (not exceeded) and lo (exceeded)."""
    if counts(red, lo / 2, tol)[0] <= nexp:
        return None
    if counts(red, hi / 2, tol)[0] > nexp:
        return hi
    for _ in range(it):
        mid = (lo + hi) / 2
        if counts(red, mid / 2, tol)[0] > nexp:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def fmt(v, d=3):
    return 'none' if v is None else ('%.' + str(d) + 'f') % v


def normalised_low(geo, n, extra=()):
    E0, th = geo.low(n, extra=extra, orth=True)
    nS = (len(E0) - 1) // 2
    y = E0[-1]
    ny = np.sqrt(geo.gram01([y], [y])[0][0, 0])
    E0[-1] = {k: v / ny for k, v in y.items()}
    th = th.copy(); th[-1] /= ny
    return E0, th, nS


GRID = -np.round(np.concatenate([np.arange(0.505, 0.99, 0.02), np.arange(0.99, 1.012, 0.001), np.arange(1.02, 1.999, 0.01)]), 4)

if mode in ('all', 'R'):
    print('=== R-A2 (author: none / -1.38 -1.41 -1.51 -1.47 / -1.11 -1.12 -1.16 -1.14 / -1.03 -1.05 -1.08 -1.07 / -1.01 -1.02 -1.06 -1.05)')
    grid = -np.round(np.arange(0.52, 1.99, 0.01), 2)
    for g in L.GEOMS:
        geo = L.Geo(*g)
        E0, th = geo.low(6)
        out = []
        for (M, logs) in ((6, []), (12, []), (24, []), (48, []), (6, [(1, 4), (2, 4)])):
            W = L.orthonormalise(geo, geo.gauges(M, logs))
            red = L.Reducer(geo, E0, W)
            out.append('M=%d%s (rank %d): %s' % (M, '+log' if logs else '', len(W), fmt(first_on_grid(red, 7, grid), 2)))
        print('  %s: %s' % (L.tag(g), '   '.join(out)))
        sys.stdout.flush()
    print('=== R-B1 (author: flat1.2 -1.010 -1.005 -1.005 -1.005; flat2 -1.050 -1.020 -1.010 -1.005; AdS(1,4) -1.165 -1.060 -1.020 -1.010; AdS(.3,1) -1.125 -1.045 -1.015 -1.005)')
    grid = -np.round(np.arange(0.90, 1.60, 0.005), 3)
    for g in L.GEOMS:
        geo = L.Geo(*g, nq=900, power=6)
        W = L.orthonormalise(geo, geo.gauges(40, [(1, 10), (2, 10), (3, 10)]))
        out = []
        for n in (3, 6, 12, 20):
            E0, th = geo.low(n)
            red = L.Reducer(geo, E0, W)
            out.append('n=%d: grid %s, bisected %s' % (n, fmt(first_on_grid(red, n + 1, grid)), fmt(bisect_threshold(red, n + 1), 4)))
        print('  %s (gauge rank %d): %s' % (L.tag(g), len(W), '   '.join(out)))
        sys.stdout.flush()
    print('=== R-B2 (author: flat1.2 -1.0819 -1.0494 -1.0212 -1.0079 -1.0025; AdS(1,4) -1.4931 -1.3571 -1.1979 -1.0917 -1.0334)')
    for g in L.GEOMS:
        geo = L.Geo(*g, nq=900, power=6)
        W = L.orthonormalise(geo, geo.gauges(40, [(1, 10), (2, 10), (3, 10)]))
        out = []
        for eps in (np.inf, 1 / 3, 1 / 10, 1 / 30, 1 / 100, 1 / 300):
            a0 = (geo.R - geo.r) / geo.L * np.exp(-geo.x / (eps * geo.L))
            red = L.Reducer(geo, [geo.field(a=a0)], W)
            fn = lambda al: red.red(al / 2)[0][0, 0]
            try:
                out.append('eps=%.3g: %.4f' % (eps, brentq(fn, -1.95, -0.55, xtol=1e-7)))
            except ValueError:
                out.append('eps=%.3g: no sign change' % eps)
        print('  %s: %s' % (L.tag(g), '  '.join(out)))
        sys.stdout.flush()

RICH = dict(M=60, logs=[(1, 10), (2, 10), (3, 8), (4, 6)], pows=[(0.5, 6), (0.25, 4), (-0.25, 4), (-0.4, 3)])


def scan(red, nexp, grid=GRID):
    ex, zeros, wm, gap = [], [], np.inf, np.inf
    for al in grid:
        ne, nz, wmin, rel = counts(red, al / 2)
        ex.append(ne - nexp); wm = min(wm, wmin)
        if nz:
            zeros.append(float(al))
    ex = np.array(ex)
    return ex, zeros, wm


def describe(ex, zeros, grid=GRID):
    above = [float(a) for a in grid[(ex > 0) & (grid > -1.0)]]
    neg = [float(a) for a in grid[ex < 0]]
    hole = [float(a) for a in grid[(ex <= 0) & (grid < -1.2)]]
    return 'excess values %s; excess > 0 at alpha > -1: %s; excess < 0 at: %s; excess <= 0 at alpha < -1.2: %s; excess on (-1.45, -1.25): %s; excess on (-1.99, -1.8): %s; alpha with an eigenvalue inside the tolerance band: %s' % (
        sorted(set(ex.tolist())), above, neg, hole, sorted(set(ex[(grid < -1.25) & (grid > -1.45)].tolist())), sorted(set(ex[grid < -1.8].tolist())), zeros)


if mode in ('all', 'P1'):
    print('=== P1 excess = neg(G_red) - dim S across the window (grid: step 0.02 above -0.99, 0.001 on [-1.011, -0.99], 0.01 below);')
    print('    rich gauge: 60 polynomial, ln^1..4, x^(1/2), x^(1/4), x^(-1/4), x^(-0.4)')
    for g in L.GEOMS:
        geo = L.Geo(*g, nq=1200, power=10)
        W = L.orthonormalise(geo, geo.gauges(**RICH))
        for n in (3, 6, 12, 20, 30, 40):
            E0, th, nS = normalised_low(geo, n)
            red = L.Reducer(geo, E0, W)
            ex, zeros, wm = scan(red, nS)
            print('  %s n=%d (dim S %d) gauge rank %d: bisected threshold %s; %s; min eig of G on gauge %.1e' % (
                L.tag(g), n, nS, len(W), fmt(bisect_threshold(red, nS), 5), describe(ex, zeros), wm))
            sys.stdout.flush()

if mode in ('all', 'P2'):
    print('=== P2 sensitivity of the bisected threshold (n = 6 and 20)')
    for g in (L.GEOMS[0], L.GEOMS[2]):
        for (nq, power) in ((700, 5), (1200, 10), (1500, 20)):
            geo = L.Geo(*g, nq=nq, power=power)
            Wraw = geo.gauges(**RICH)
            for cut in (1e-8, 1e-11, 1e-13):
                W = L.orthonormalise(geo, Wraw, cut=cut)
                out = []
                for n in (6, 20):
                    E0, th, nS = normalised_low(geo, n)
                    red = L.Reducer(geo, E0, W)
                    out.append('n=%d: %s (tol 1e-9), %s (1e-12), %s (1e-6)' % (n, fmt(bisect_threshold(red, nS), 5), fmt(bisect_threshold(red, nS, tol=1e-12), 5), fmt(bisect_threshold(red, nS, tol=1e-6), 5)))
                print('  %s nq=%d p=%d cut=%.0e rank %d: %s' % (L.tag(g), nq, power, cut, len(W), '   '.join(out)))
                sys.stdout.flush()

if mode in ('all', 'P3'):
    print('=== P3 lapse block of G_red (rich gauge).  (i) all lapses (r-R) P_k, k <= 20;  (ii) only lapses vanishing at the bolt, x (r-R) P_k, k <= 19')
    print('    (L2-orthonormal bases; "neg m/d" = number of negative eigenvalues of the d-dimensional block)')
    for g in L.GEOMS:
        geo = L.Geo(*g, nq=1200, power=10)
        W = L.orthonormalise(geo, geo.gauges(**RICH))
        n = 20
        Sx = geo.S(n)
        lapA = L.orthonormalise(geo, [geo.field(a=sx[0]) for sx in Sx], cut=1e-12)
        lapB = L.orthonormalise(geo, [geo.field(a=geo.x * sx[0]) for sx in Sx[:-1]], cut=1e-12)
        for nm, lap in (('(i) all', lapA), ('(ii) a(r_h) = 0', lapB)):
            red = L.Reducer(geo, lap, W)
            out = []
            for al in (-0.60, -0.90, -0.98, -1.00, -1.02, -1.10, -1.30, -1.60, -1.90):
                Gr, wmin = red.red(al / 2)
                w = np.linalg.eigvalsh((Gr + Gr.T) / 2)
                out.append('%.2f: min %+.1e max %+.1e neg %d/%d' % (al, w.min(), w.max(), int(np.sum(w < -1e-9 * np.abs(w).max())), len(w)))
            print('  %s %s: %s' % (L.tag(g), nm, '   '.join(out)))
        sys.stdout.flush()

if mode in ('all', 'P4'):
    print('=== P4 S enlarged by (r-R) exp(-x/(eps L)), eps = 1/10, 1/30, 1/100, 1/300 (both lapse and phi), S orthonormalised')
    for g in L.GEOMS:
        geo = L.Geo(*g, nq=1200, power=10)
        W = L.orthonormalise(geo, geo.gauges(**RICH))
        for n in (6, 20):
            E0, th, nS = normalised_low(geo, n, extra=(1 / 10, 1 / 30, 1 / 100, 1 / 300))
            red = L.Reducer(geo, E0, W)
            ex, zeros, wm = scan(red, nS)
            print('  %s n=%d (dim S %d): bisected threshold %s; %s' % (L.tag(g), n, nS, fmt(bisect_threshold(red, nS), 5), describe(ex, zeros)))
            sys.stdout.flush()

if mode in ('all', 'P5'):
    print('=== P5 tied subspace (theta = 0) reduced over the rich gauge set, logarithmic directions included')
    grid = -np.round(np.arange(0.52, 1.99, 0.02), 2)
    for g in L.GEOMS:
        geo = L.Geo(*g, nq=1200, power=10)
        W = L.orthonormalise(geo, geo.gauges(**RICH))
        for n in (6, 20):
            E0, th, nS = normalised_low(geo, n)
            u, sv, vt = np.linalg.svd(th[None, :])
            Nt = vt[1:].T
            red = L.Reducer(geo, E0, W)
            bad = 0; vals = set()
            for al in grid:
                Gr, _ = red.red(al / 2)
                ne = L.inertia(Nt.T @ Gr @ Nt)[0]
                vals.add(ne - nS); bad += (ne != nS)
            print('  %s n=%d: tied index - dim S takes values %s; differs in %d of %d alpha' % (L.tag(g), n, sorted(vals), bad, len(grid)))
            sys.stdout.flush()
