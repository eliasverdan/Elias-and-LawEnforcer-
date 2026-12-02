"""Referee's own self-consistency solver (item 3): the (y, s) fixed point (y, s) -> up-run -> down-run -> M4 -> h ->
(y, s) by Broyden's method (own implementation, started as the plain iteration), and the amplitude a of b = a bhat
solved for R_G = 0 by bisection-secant (own). Own integrator calls (rb_lib)."""
import math, time
import numpy as np
from rb_lib import (MR, NN, YT, light_block, light_fit, up_run, down_run, log)


class Solver:
    def __init__(self, S, ix, be, st, Lb, sig, lN=1e4, rtol=1e-10, logf=log):
        self.S, self.ix, self.be, self.st, self.Lb, self.sig, self.lN, self.rtol = S, ix, be, st, Lb, sig, lN, rtol
        self.logf = logf; self.nev = 0; self.cache = {}

    def c0(self, bvec):
        c = self.lN * self.S.cN.copy(); c[NN:] = 0.0
        for k, v in bvec.items():
            c[int(k)] = float(v)
        return c

    def fmap(self, y, s, bvec):
        key = (round(y, 13), round(s, 13), tuple(sorted((int(k), round(float(v), 15)) for k, v in bvec.items())))
        if key in self.cache:
            return self.cache[key]
        su = up_run(self.S, self.st, y, s, 1.05 * self.Lb)
        if su.blew or su.status != 0:
            out = None
        else:
            sd = down_run(self.be, su, self.c0(bvec), self.Lb, self.st['mend'], rtol=self.rtol)
            self.nev += 1
            if sd.status != 0 or not np.isfinite(sd.y).all() or np.abs(sd.y[:, -1]).max() > 1e6:
                out = None
            else:
                c_m = sd.sol(math.log(self.st['mend']))
                Vpp = np.tensordot(c_m, self.S.H_D5, axes=1)
                Mu, Md, E, _ = light_block(Vpp, self.ix)
                lf = light_fit(Mu, Md, E, self.sig, self.st.get('yt', YT))
                lf['c_m'] = c_m
                out = lf
        self.cache[key] = out
        return out

    def fixed_point(self, bvec, y0, s0, tol=1e-9, itmax=30):
        x = np.array([y0, s0], float)
        lf = self.fmap(x[0], x[1], bvec)
        if lf is None:
            return None, 'S4'
        if not (0 < lf['y'] < 3.5 and abs(lf['s']) < 3.5):
            return None, f'fit-out (y {lf["y"]:.3g}, s {lf["s"]:.3g})'
        g = np.array([lf['y'], lf['s']]) - x
        Bm = -np.eye(2)
        for it in range(itmax):
            if np.abs(g).sum() < tol:
                lf['iters'] = it; lf['x'] = x.copy(); return lf, 'ok'
            dx = -np.linalg.solve(Bm, g)
            lim = 4 * np.abs(g).sum(); nd = np.abs(dx).sum()
            if nd > lim:
                dx *= lim / nd
            xn = x + dx
            if xn[0] <= 0:
                xn = x + g                                  # plain step
            lfn = self.fmap(xn[0], xn[1], bvec)
            if lfn is None:
                return None, 'S4'
            if not (0 < lfn['y'] < 3.5 and abs(lfn['s']) < 3.5):
                return None, f'fit-out (y {lfn["y"]:.3g}, s {lfn["s"]:.3g})'
            gn = np.array([lfn['y'], lfn['s']]) - xn
            dg = gn - g; ddx = xn - x
            Bm = Bm + np.outer(dg - Bm @ ddx, ddx) / (ddx @ ddx)
            x, g, lf = xn, gn, lfn
        return None, 'noconv'

    def RG_of_a(self, bhat, a, y0, s0):
        bvec = {k: a * v for k, v in bhat.items()}
        lf, why = self.fixed_point(bvec, y0, s0)
        if lf is None:
            self.logf(f'    a {a:.6f}: no fixed point ({why})')
            return None, why
        self.logf(f'    a {a:.6f}: RG {lf["RG"]:+.5e} y {lf["y"]:.6f} s {lf["s"]:.6f} tb {lf["tb"]:.6f} |E| {lf["Enorm"]:.6f} '
                  f'(iters {lf["iters"]}, runs so far {self.nev})')
        return lf, 'ok'

    def solve_amp(self, bhat, a_lo, a_hi, y0, s0, xtol=1e-7):
        """root of R_G(a) on [a_lo, a_hi] given a sign change (Illinois regula falsi, own)."""
        flo, _ = self.RG_of_a(bhat, a_lo, y0, s0); fhi, _ = self.RG_of_a(bhat, a_hi, y0, s0)
        if flo is None or fhi is None or flo['RG'] * fhi['RG'] > 0:
            return None, (flo, fhi)
        # Illinois regula falsi on the bracket [a0, a1] (f0 f1 < 0)
        a0, f0, a1, f1 = a_lo, flo['RG'], a_hi, fhi['RG']
        start = fhi['x']; lf = fhi
        for it in range(60):
            a2 = a1 - f1 * (a1 - a0) / (f1 - f0)
            lf2, _ = self.RG_of_a(bhat, a2, *start)
            if lf2 is None:
                a2 = 0.5 * (a0 + a1); lf2, _ = self.RG_of_a(bhat, a2, y0, s0)
                if lf2 is None:
                    return None, 'fp failed inside the bracket'
            f2 = lf2['RG']; start = lf2['x']; lf = lf2
            if f2 * f1 < 0:
                a0, f0 = a1, f1
            else:
                f0 *= 0.5
            a1, f1 = a2, f2
            if abs(a1 - a0) < xtol or abs(f2) < 1e-12:
                return a2, lf
        return a1, lf
