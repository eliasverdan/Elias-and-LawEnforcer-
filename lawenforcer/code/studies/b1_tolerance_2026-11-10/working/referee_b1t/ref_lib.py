"""Referee library for Test B1T. Imports B1T's, IRU's and W1's code read-only (no bytecode written)."""
import sys, pathlib, json, glob, math, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

RH = pathlib.Path(__file__).resolve().parent
T = RH.parents[1]
sys.path.insert(0, str(T / 'b1t'))
from b1t_lib import B1T, SETS, LB, MR, PATS, Y3, G0, STOP          # noqa: E402
from iru_lib import fmin                                           # noqa: E402
from fastv2 import FastV2                                          # noqa: E402


def load_rows(name):
    rows = {}
    for f in sorted(glob.glob(str(T / 'b1t' / f'tol_{name}_w*.jsonl'))):
        for l in open(f, encoding='utf-8'):
            if l.strip():
                r = json.loads(l); rows[r['dir']] = r
    return rows


class Ref:
    def __init__(self, certs=True):
        self.b = B1T().setup_metric(); b = self.b; self.u = b.u; self.w = b.w
        self.dirs = dict(b.directions())
        self.L = math.log(LB) - math.log(MR)
        # extended library: every certificate vector saved by B1T (all sets) + worstdir has none saved
        self.cX = np.zeros((0, self.u.n)); self.cI = np.zeros((0, self.u.K)); self.cTag = []
        if certs:
            X = []; tags = []
            for name in SETS:
                for d, r in load_rows(name).items():
                    if r.get('cert'):
                        X.append(np.array(r['cert'])); tags.append(f'{name}:{d}')
            self.add(X, tags)

    def add(self, X, tags):
        if not len(X):
            return
        X = np.array(X); X = X / np.linalg.norm(X, axis=1, keepdims=True)
        I = np.array([self.w.M.B.val(x) for x in X])
        self.cX = np.vstack([self.cX, X]); self.cI = np.vstack([self.cI, I]); self.cTag += list(tags)

    def flow(self, c0, fm=0.5, pat='D'):
        return self.b.flow(c0, fm, pat)

    def xD5(self, sol):
        """first zero of min(V(D5_R), V(D5_L)); None if none before the end. Same definition as b1t_lib.outcome."""
        xend = float(sol.t[-1])
        grid = np.unique(np.concatenate([[0.0], np.geomspace(1e-9, xend, 400)]))
        vD = lambda x: float((self.b.ID5 @ sol.sol(x)).min())
        vals = np.array([vD(x) for x in grid]); k = np.nonzero(vals <= 0)[0]
        if not len(k):
            return None
        k = k[0]
        if k == 0:
            return 0.0
        return brentq(vD, grid[k - 1], grid[k], xtol=1e-14, rtol=1e-12)

    def lib_scan(self, sol, xhi, npts=240, x0=0.0):
        """minimum over x in [x0, xhi] (grid) of the relative min V over the IRU library + certificates.
        Returns (min relative value, x at min, index, which)."""
        best = (np.inf, None, None, None)
        for x in np.linspace(x0, xhi, npts):
            c = sol.sol(x); v1 = self.u.LibI @ c; sc = np.abs(v1).mean()
            j = int(np.argmin(v1))
            if v1[j] / sc < best[0]:
                best = (float(v1[j] / sc), float(x), j, 'lib')
            if len(self.cI):
                v2 = self.cI @ c; j = int(np.argmin(v2))
                if v2[j] / sc < best[0]:
                    best = (float(v2[j] / sc), float(x), j, 'cert')
        return best

    def big_search(self, c, rng, nlib=24, nrand=32, ncert=24, extra=(), stop=STOP, gtol=1e-7, ftol=1e-11):
        """larger sign search than b1t_lib.neg_search: 11 special + nlib lowest library + ncert lowest certificates
        + nrand Gaussian + extra. Returns (relative value, x, number of starts used)."""
        u = self.u; v = u.LibI @ c
        starts = list(u.spS) + [u.LibX[i] for i in np.argsort(v)[:nlib]]
        if len(self.cI):
            vc = self.cI @ c
            starts += [self.cX[i] for i in np.argsort(vc)[:ncert]]
        starts += [e for e in extra if e is not None]
        starts += list(rng.normal(size=(nrand, u.n)))
        out = fmin(u, c, np.array(starts), gtol=gtol, ftol=ftol, stop_below=stop)
        return float(out[0][0]), out[0][1], len(starts)

    def polish(self, c, x, gtol=1e-10, ftol=1e-14):
        v, y = fmin(self.u, c, [x], gtol=gtol, ftol=ftol)[0]
        return float(v), y
