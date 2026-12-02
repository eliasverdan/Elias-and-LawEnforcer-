"""Referee item 8b (information only). Which bidoublet direction is negative at mu* when the bidoublet's quartic and
portal start at zero (case X0 of ref_item8.py), and how do the cases compare along the PQ-allowed bidoublet directions?

With PQ exact the bidoublet quartics are (Tr Phi^dag Phi)^2 and |det Phi|^2 (Tr (Phi^dag Phi)^2 = (Tr Phi^dag Phi)^2
- 2 |det Phi|^2). Directions (unit, in the Phi block): up column (det = 0), parallel columns (det = 0), and the
identity Phi = 1/sqrt2 diag(1, 1) (orthogonal columns, |det| maximal). V_4 per unit field^4 along each, at m_R, at
mu*, and its minimum over [mu*, Lambda_b], for the cases N, X0, X01, XP at (0.5681, D) and (0.5681, S), lambda_N 1, 30.
Usage: python ref_item8b.py (from working/referee_scope/)."""
import sys, math, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
sys.path.insert(0, str(NOTES / 'gauge_loop_so77_2026-11-05' / 'w1'))
from w1_rg import W1          # noqa: E402

MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480; LB = 1.0e16
PATS = {'S': (0.0, 0.0, 1.0), 'D': (1.0, 1.0, 1.0)}
w = W1(); C = w.C; Bs = w.M.B
o = C.off['P']
e = np.zeros(8); e[6] = 1.0
n = C.assemble({'R': np.outer(e, e).reshape(4, 2, 4, 2).astype(complex)}); n /= np.linalg.norm(n)
valN = Bs.val(n)
dirs = {}
x = np.zeros(C.n); x[o + 0] = 1.0; dirs['up'] = x
x = np.zeros(C.n); x[o + 1] = 1.0; dirs['down'] = x
x = np.zeros(C.n); x[o + 0] = x[o + 1] = 1 / math.sqrt(2); dirs['parallel'] = x
x = np.zeros(C.n); x[o + 0] = x[o + 3] = 1 / math.sqrt(2); dirs['identity'] = x
vals = {k: Bs.val(d) for k, d in dirs.items()}
A2 = w.expand(lambda p: (p[:o] @ p[:o]) ** 2 / 4.0)
P2 = w.expand(lambda p: (p[o:] @ p[o:]) ** 2 / 4.0)
AP = w.expand(lambda p: (p[:o] @ p[:o]) * (p[o:] @ p[o:]) / 4.0)
CASES = {'N': lambda lN: lN * w.cN, 'X0': lambda lN: lN * A2, 'X01': lambda lN: lN * (A2 + 0.1 * (2 * AP + P2)),
         'XP': lambda lN: lN * (A2 + P2)}
for (fm, pat) in ((0.5681, 'D'), (0.5681, 'S')):
    fam0 = [{'f': fm * PATS[pat][i], 'y': (Y3 if i == 2 else 0.0)} for i in range(3)]
    su = w.run_up(MR, G0, fam0, 2.435e18)
    for lN in (1.0, 30.0):
        for name, fc in CASES.items():
            sd = w.run_down(su, fc(lN), LB, MR)
            ts = np.linspace(math.log(LB), math.log(MR), 2001)
            lam = np.array([sd.sol(t) @ valN for t in ts]); kk = np.where(lam <= 0)[0]
            if not len(kk):
                print(f'{pat} lN {lN:<3g} {name:4s} no GW point above m_R (mu* < m_R; see ref_item8c.py)', flush=True); continue
            k = kk[0]
            tstar = brentq(lambda t: sd.sol(t) @ valN, ts[k], ts[k - 1], xtol=1e-12)
            grid = np.linspace(tstar, math.log(LB), 200)
            line = f'{pat} lN {lN:<3g} {name:4s} mu* {math.exp(tstar):.3e} |'
            for dn, vv in vals.items():
                prof = np.array([sd.sol(t) @ vv for t in grid])
                kmin = int(np.argmin(prof))
                line += (f' {dn}: m_R {sd.sol(math.log(MR)) @ vv:+.5f}, mu* {prof[0]:+.5f}, min {prof[kmin]:+.5f} at '
                         f'{math.exp(grid[kmin]):.1e} |')
            print(line, flush=True)
print('done', flush=True)
