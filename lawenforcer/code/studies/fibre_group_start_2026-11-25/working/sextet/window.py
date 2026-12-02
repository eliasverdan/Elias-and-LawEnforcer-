# ADDITION AFTER THE FREEZE (coordinator request): Lambda_b window for which M_WR lies in [0.6, 1.7] m_R, D5 first.
# usage: SX_CONTENT=.. py -3.11 -u window.py MODE
import sys, numpy as np
from scipy.optimize import brentq
import rx, gx
mode = sys.argv[1]; MR = rx.MR
def mwr(Lb, lam, pat, fm):
    r = gx.probe(Lb, lam, rx.pattern(pat, fm), mode, rx.LIB)
    if r['status'] != 'ok' or r['B'] <= 0: return np.nan, r
    gw = r['gw']; g2s = r['run'].cpl(r['t'])[1]
    phi = r['mu']*np.exp(0.5*(-0.5-gw['A']/gw['B']))
    return g2s*phi/np.sqrt(2), r
print("mode", mode, flush=True)
for lam in [1.0, 100.0]:
    for pat, fm in [('D', 0.5681), ('D', 0.3), ('S', 1e-5)]:
        edges = []
        for k in (0.6, 1.7):
            try:
                l = brentq(lambda l: np.log(mwr(10**l, lam, pat, fm)[0]/(k*MR)), 14.3, 16.7, xtol=2e-4)
                M, r = mwr(10**l, lam, pat, fm)
                edges.append((10**l, r['d5'] and not r['saddle'], r['mu']))
            except Exception as e:
                edges.append((np.nan, None, np.nan)); print("  bisection failed", pat, fm, lam, k, e, flush=True)
        print("lamN=%-5g %s %-6g: window Lambda_b in [%.4e, %.4e] GeV  (D5 first & no tachyon at edges: %s, %s; mu* at edges %.3e, %.3e)" % (
            lam, pat, fm, edges[0][0], edges[1][0], edges[0][1], edges[1][1], edges[0][2], edges[1][2]), flush=True)
