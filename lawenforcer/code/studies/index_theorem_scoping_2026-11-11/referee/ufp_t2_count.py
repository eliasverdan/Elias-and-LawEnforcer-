"""Referee count of eigenvalues with Re mu <= 0 (Theorem C / Corollary of UNSTABLE.md).   usage: ufp_t2_count.py GROUP
Three independent counts per case:
  E  the 15 Oct engine (N = 48 and 60; an eigenvalue is kept if both resolutions agree to 1e-5)
  R  roots on the negative real axis of T~(mu) = [mu R (1+3m) - 2 Phi (f + q m)]/(mu - 2s), m = c/b, Phi = phi'/phi,
     with the referee's IVP solvers (ufp_ivp.py).  T~ has a pole at theta (the zero of b(R;.)); the sign change
     through the pole is not counted.  Scan range (lo, -1e-7), lo = -1.05 x (Lemma W bound) capped at (150/(R-r_h))^2.
  A  argument principle for T~ on the boundary of {Re mu <= 0, |mu| <= M}: zeros = winding + poles inside
     (upper half computed, lower half by reflection)
"""
import os, sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..'))
import ufp_lib as L
import ufp_ivp as V
import probe_spectrum as ps

RT = 1e-9


def winding_half(fun, M, K0=64, maxK=2500):
    """zeros-minus-poles of fun in {Re<=0,|mu|<=M} by the argument principle, using fun(conj z) = conj fun(z).
    Upper half of the contour, traversed CCW:  i0+ -> iM (down-going part reversed) ... we compute the phase change
    along  path P: from mu = i*eps up the imaginary axis to iM, then along the arc to -M.  The full CCW contour is
    (+iM -> arc -> -M -> arc -> -iM -> axis -> +iM); by reflection its total phase change is 2 x [phase change along
    the arc from iM to -M  +  phase change along the axis from 0 to iM]."""
    def path(t):
        # t in [0,1]: first the axis 0 -> iM (length M), then the arc iM -> -M (length pi M / 2)
        tot = M + np.pi * M / 2
        d = t * tot
        return complex(0.0, d) if d <= M else M * np.exp(1j * (np.pi / 2 + (d - M) / M))
    ts = list(np.linspace(0.0, 1.0, K0 + 1))
    ts[0] = 1e-10
    vals = [fun(path(x)) for x in ts]
    nev = len(ts)
    while True:
        ph = np.angle(np.array(vals))
        d = np.diff(ph)
        d = (d + np.pi) % (2 * np.pi) - np.pi
        badi = [i for i in range(len(d)) if abs(d[i]) > 0.5 and (ts[i + 1] - ts[i]) > 1e-9]
        if not badi or nev > maxK:
            return 2 * d.sum() / (2 * np.pi), np.max(np.abs(d)), nev, vals[0], vals[-1]
        for i in reversed(badi):
            tm = 0.5 * (ts[i] + ts[i + 1])
            ts.insert(i + 1, tm)
            vals.insert(i + 1, fun(path(tm)))
            nev += 1


def engine_neg(s, rh, R, alpha):
    res = []
    for N in (48, 60):
        modes = ps.case(4, s, rh, R, alpha, N=N)
        res.append([mm['mu'] for mm in modes if abs(mm['mu']) < 400])
    keep = [w for w in res[0] if min(abs(w - v) for v in res[1]) < 1e-5 * max(1, abs(w))]
    neg = [w for w in keep if w.real <= 0]
    low = sorted(keep, key=lambda z: z.real)[:2]
    return neg, low


groups = {}
groups['flatA'] = ([(0, 1.0, R) for R in (1.501, 1.51, 1.6, 2.0)], 1)
groups['flatB'] = ([(0, 1.0, R) for R in (4.0, 12.0, 40.0)], 1)
for nm, rh in (('ads1', 0.3), ('ads2', 0.45), ('ads3', 0.55)):
    rz = L.Rz(1, rh)
    groups[nm] = ([(1, rh, R) for R in (1.002 * rz, 1.05 * rz, 2 * rz, 8 * rz, 30.0)], 1)
groups['ads4'] = ([(0.01, 1.0, 1.02 * L.Rz(0.01, 1.0)), (25.0, 0.05, 1.5 * L.Rz(25.0, 0.05))], 1)
groups['stable'] = ([(0, 1.0, 1.2), (0, 1.0, 1.495), (1, 0.3, 0.998 * L.Rz(1, 0.3)), (1, 0.45, 0.95 * L.Rz(1, 0.45)),
                     (1, 0.55, 0.9 * L.Rz(1, 0.55)), (1, 0.6, 2.0), (1, 1.0, 4.0), (1, 2.0, 16.0)], 0)
alphas = (-0.55, -1.0, -1.95)

if __name__ == '__main__':
    gname = sys.argv[1]
    lst, expect = groups[gname]
    print('group %s, expected count %d' % (gname, expect))
    bad = 0
    for (s, rh, R) in lst:
        m, f, f1 = L.geom(s, rh); rs = 1.5 * m
        sgn = L.d2I_sign(s, rh, R)
        ell = R - rh
        if R > rs:
            LamR = quad(lambda z: abs(3 * m / z - 2) / (f(z) * z), rs, R, epsabs=1e-13, epsrel=1e-12, limit=200)[0]
            bound = max(2 / rh ** 2, 2 / (rs ** 2 * LamR))
        else:
            bound = 2 / rh ** 2
        lo = -min(1.05 * bound, (150.0 / ell) ** 2)
        grid = -np.logspace(np.log10(-lo), -7, 130)
        parts = [V.Ttilde_parts(x, s, rh, R, RT) for x in grid]
        mv = np.array([p[0].real for p in parts]); bv = np.array([p[1].real for p in parts])
        ib = np.where(np.sign(bv[:-1]) != np.sign(bv[1:]))[0]
        thetas = [brentq(lambda x: V.Ttilde_parts(x, s, rh, R, RT)[1].real, grid[i], grid[i + 1], xtol=1e-13) for i in ib]
        Mr = None
        tcache = {}
        def mwall(z):
            if z not in tcache:
                tcache[z] = V.Ttilde_parts(z, s, rh, R, RT)[0]
            return tcache[z]
        print(' %s s=%-5g rh=%.2f R=%9.5f r*=%.4f R_z=%s I\'\'%s0  Lemma-W bound %.5g, scan (%.5g, -1e-7), poles theta: %s'
              % ('flat' if s == 0 else 'AdS ', s, rh, R, rs, ('%.5f' % L.Rz(s, rh)) if L.Rz(s, rh) else 'none', '>' if sgn > 0 else '<', bound, lo,
                 ','.join('%.7g' % t for t in thetas) if thetas else 'none in scan'))
        for alpha in alphas:
            tv = np.array([V.Ttilde(x, alpha, s, rh, R, mwall=mv[i], rtol=RT).real for i, x in enumerate(grid)])
            it = np.where(np.sign(tv[:-1]) != np.sign(tv[1:]))[0]
            roots = []
            for i in it:
                if any(grid[i] <= th <= grid[i + 1] for th in thetas):
                    # interval contains the pole: look for roots on either side of it
                    th = [t for t in thetas if grid[i] <= t <= grid[i + 1]][0]
                    for (a_, b_) in ((grid[i], th * (1 + 1e-9)), (th * (1 - 1e-9), grid[i + 1])):
                        fa = V.Ttilde(a_, alpha, s, rh, R, rtol=RT).real; fb = V.Ttilde(b_, alpha, s, rh, R, rtol=RT).real
                        if np.sign(fa) != np.sign(fb):
                            roots.append(brentq(lambda x: V.Ttilde(x, alpha, s, rh, R, rtol=RT).real, a_, b_, xtol=1e-13))
                    continue
                roots.append(brentq(lambda x: V.Ttilde(x, alpha, s, rh, R, rtol=RT).real, grid[i], grid[i + 1], xtol=1e-13))
            # also intervals containing the pole without a net sign change
            for th in thetas:
                i = np.where((grid[:-1] <= th) & (th <= grid[1:]))[0]
                if len(i) and i[0] not in it:
                    for (a_, b_) in ((grid[i[0]], th * (1 + 1e-9)), (th * (1 - 1e-9), grid[i[0] + 1])):
                        fa = V.Ttilde(a_, alpha, s, rh, R, rtol=RT).real; fb = V.Ttilde(b_, alpha, s, rh, R, rtol=RT).real
                        if np.sign(fa) != np.sign(fb):
                            roots.append(brentq(lambda x: V.Ttilde(x, alpha, s, rh, R, rtol=RT).real, a_, b_, xtol=1e-13))
            if Mr is None:
                Mr = max([2.0 * abs(t) for t in thetas] + [3.0 * abs(r_) for r_ in roots] + [30.0 / ell ** 2])
                Mr = min(Mr, (60.0 / ell) ** 2)
            fun = lambda z: V.Ttilde(z, alpha, s, rh, R, mwall=mwall(z), rtol=RT)
            wn, step, K, v0, v1 = winding_half(fun, Mr)
            npole = sum(1 for t in thetas if abs(t) < Mr)
            nz = wn + npole
            neg, low = engine_neg(s, rh, R, alpha)
            ok = (len(neg) == expect and len(roots) == expect and abs(nz - expect) < 0.05
                  and (expect == 0 or abs(roots[0] - neg[0].real) < 2e-5 * max(1, abs(roots[0])) + 2e-7))
            bad += (not ok)
            print('    a=%+.2f | E: %d [%s] (two lowest Re: %s) | R: roots %d [%s] | A: M=%.4g zeros=%.3f (winding %.3f + poles %d; max step %.2f, evals=%d; T~(0+)=%.3g, T~(-M)=%.3g)  %s'
                  % (alpha, len(neg), ' '.join('%.8g%+.1gi' % (w.real, w.imag) for w in neg), ' '.join('%.6g' % w.real for w in low),
                     len(roots), ' '.join('%.8g' % r_ for r_ in roots), Mr, nz, wn, npole, step, K, v0.real, v1.real, 'OK' if ok else '*** MISMATCH'))
            sys.stdout.flush()
    print('group %s mismatches: %d' % (gname, bad))
