"""Check LN, common code. Imports the record's GL-W engine READ-ONLY from its own folder (nothing is written there).
Run with: python -E <script> (3.11 with scipy; the record engine needs scipy)."""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parent.parent
GLWDIR = NOTES / 'gl_mechanisms_2026-11-06' / 'glw'
sys.path.append(str(GLWDIR))
import glw_lib as L                                   # noqa: E402 (record engine, read-only)
from scipy.integrate import solve_ivp                 # noqa: E402
from scipy.optimize import brentq                     # noqa: E402

K16 = 16 * math.pi ** 2
NREAL = 248
B1 = 2 * (NREAL + 8) / K16
B2 = -12 * (3 * NREAL + 14) / K16 ** 2
# b_3..b_5 for n = 248: the record's values, glw_higher_run1_output.txt item (2) (not re-derived here)
BREC = [3.242278, -0.3647632, 0.6112167, -0.5218804, 0.9886442]

# the Step-1 points: (case, fit, which window point) -- extremes of the stored ratio and two centres
POINTS = [((1e-5, 'H'), "F':0.5", 'pt_HI'), ((0.5681, 'D'), 'F:0.8', 'pt_LO'),
          ((1e-5, 'H'), 'F:0.5', 'pt_Lc'), ((0.5681, 'D'), 'F:0.5', 'pt_Lc')]


def stored():
    d = json.load(open(GLWDIR / 'glw_windows.json'))
    return {(tuple(r['case']), r['fit']): r['window'] for r in d['rows']}


class Flow:
    """the record's one-loop flow plus an optional O(n)-symmetric higher-loop norm term
    extra = sum_{k=2..K} b_k lam_eff^(k+1) cN, switched on only where lam_eff < lam1 (lam1 None: everywhere)."""

    def __init__(self, W):
        self.W = W; S = W.S
        self.cN = np.asarray(S.cN, float); self.vD5 = np.asarray(W.vD5, float)
        self.nv = float(self.cN @ self.vD5); self.nn = float(self.cN @ self.cN)

    def lamP(self, c):
        return float(c @ self.cN) / self.nn

    def lamD(self, c):
        return float(c @ self.vD5) / self.nv

    def down(self, su, lN, Lb, K=1, lam1=None, proj='P', mend=L.MR, nsave=400, rtol=1e-9, atol=1e-13, method='RK45',
             db1=0.0):
        """db1: shift of the norm's one-loop coefficient (extra db1 lam_eff^2 cN at every scale), e.g. -16/16pi^2 for the
        leading large-n rate n/8pi^2 in place of (n+8)/8pi^2."""
        FB = self.W.FB; cN = self.cN
        lam = self.lamP if proj == 'P' else self.lamD
        bk = BREC[1:K]

        def rhs(t, c):
            b = FB.beta(c, su.sol(t))
            if db1:
                b = b + db1 * lam(c) ** 2 * cN
            if K > 1:
                x = lam(c)
                if x > 0 and (lam1 is None or x < lam1):
                    b = b + sum(bb * x ** (j + 3) for j, bb in enumerate(bk)) * cN
            return b
        ts = np.linspace(math.log(Lb), math.log(mend), nsave)
        return solve_ivp(rhs, (math.log(Lb), math.log(mend)), lN * cN, method=method, rtol=rtol, atol=atol,
                         t_eval=ts, dense_output=True)

    def gw(self, sd, su, Lb):
        """W1's method 1 exactly as the record does it (GLW.method1 -> GLS.gw)."""
        r = self.W.method1(sd, su)
        if r is None or not (r['B'] > 0) or 'MWR' not in r:
            return None
        return dict(MWR=r['MWR'], v=r['v'], mustar=r['mustar'], tstar=r['tstar'], A=r['A'], B=r['B'],
                    ratio=Lb / r['MWR'], Lrec=math.log(Lb / r['MWR']), c=r['cs'])

    def t_cross(self, sd, target, proj='P'):
        """ln(Lambda_b/mu) at which lam_eff first falls to target (going down), from the dense output."""
        lam = self.lamP if proj == 'P' else self.lamD
        t0, t1 = sd.t[0], sd.t[-1]
        f = lambda t: lam(sd.sol(t)) - target
        if f(t0) <= 0 or f(t1) >= 0:
            return None
        # bracket on a fine log grid near the start (the coupling falls fast there)
        grid = [t0 - (t0 - t1) * (10 ** x) for x in np.linspace(-9, 0, 400)]
        prev = t0
        for g in grid:
            if f(g) <= 0:
                return t0 - brentq(f, g, prev, xtol=1e-12)
            prev = g
        return None
