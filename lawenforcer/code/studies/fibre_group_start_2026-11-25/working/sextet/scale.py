# EXTRA (not pre-registered): breaking scale vs lamN and Lambda_b (library-only first-flat detection).
# usage: SX_CONTENT=.. py -3.11 -u scale.py MODE
import sys, numpy as np
from scipy.optimize import brentq
import rx, gx
mode = sys.argv[1]
MR = rx.MR
def mwr(Lb, lam, pat='D', fm=0.5681):
    r = gx.probe(Lb, lam, rx.pattern(pat, fm), mode, rx.LIB)
    if r['status'] != 'ok' or r['B'] <= 0: return np.nan, r
    gw = r['gw']; g2s = r['run'].cpl(r['t'])[1]
    phi = r['mu']*np.exp(0.5*(-0.5-gw['A']/gw['B']))
    return g2s*phi/np.sqrt(2), r
print("mode", mode)
for pat, fm in [('D', 0.5681), ('D', 0.3), ('S', 1e-5)]:
    for lam in [1, 3, 10]:
        M, r = mwr(1e16, lam, pat, fm)
        print("Lb=1e16 lamN=%-4g %s %-6g: mu*=%.4e first=%s D5=%s  M_WR=%.4e (%.3f m_R)" % (lam, pat, fm, r.get('mu', np.nan), r.get('first'), r.get('d5'), M, M/MR), flush=True)
for pat, fm in [('D', 0.5681), ('D', 0.3), ('S', 1e-5)]:
    for target, lab in [(1.7*MR, '1.7 m_R'), (6.6211e13, "B2's 6.62e13")]:
        try:
            lLb = brentq(lambda l: np.log(mwr(10**l, 1.0, pat, fm)[0]/target), 14.8, 16.3, xtol=1e-4)
            M, r = mwr(10**lLb, 1.0, pat, fm)
            print("lamN=1 %s %g: M_WR = %s at Lambda_b = %.4e GeV (first %s, D5=%s)" % (pat, fm, lab, 10**lLb, r['first'], r['d5']), flush=True)
        except Exception as e:
            print("lamN=1 %s %g: no solution for %s in Lambda_b 6e14..2e16 (%s)" % (pat, fm, lab, e), flush=True)
