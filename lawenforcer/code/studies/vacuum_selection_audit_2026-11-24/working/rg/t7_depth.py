# Is the first flat direction also the deepest one-loop (Gildener-Weinberg) minimum?  Along a fixed direction n:
#   V(phi n) = phi^4 [ V4(n;mu) + A(n) + B(n) ln(phi^2/mu^2) ],  depth(n) = (B/2) mu^4 exp(-1 - 2 (V4+A)/B)   (needs B>0).
# Evaluated at mu = mu* (D5 flat) on the direction library. A radial minimum deeper than D5's shows D5 is not the one-loop vacuum.
import numpy as np
import rge, scanlib as S
from rge import pattern
for Lb, lam in [(1e16, 0.001), (1e16, 0.003), (1e16, 0.01), (1e16, 0.03), (1e16, 0.1), (1e16, 1.0), (2.435e18, 0.001), (2.435e18, 0.01)]:
    r = S.probe(Lb, lam, pattern('D', 0.3))
    run = r['run']; ts = r['t']; cs = run.c(ts); u = r['u']
    out = []
    for k, x in S.DIRS.items():
        gw = rge.GW(cs, x, u[0], u[1], u[2:5], u[5])
        if gw['B'] <= 0: continue
        lnphi2 = -0.5-(gw['V']+gw['A'])/gw['B']
        depth = 0.5*gw['B']*np.exp(2*lnphi2)
        out.append((depth, k, gw['V'], gw['B'], lnphi2, x))
    d5 = [o for o in out if rge.is_D5(o[5])][0]
    out.sort(key=lambda o: -o[0])
    print("Lb=%.3e lamN=%g: mu*=%.3e first=D5:%s ; D5: B=%.3e ln(phi^2/mu*^2)=%.3f depth=%.3e" % (Lb, lam, r['mu'], r['d5'], d5[3], d5[4], d5[0]), flush=True)
    for dep, k, v, B, lp, x in out[:4]:
        print("     depth/depth(D5)=%.3f  V4(mu*)=%.3e B=%.3e ln(phi^2/mu*^2)=%.2f  '%s'  %s" % (dep/d5[0], v, B, lp, k, '' if rge.is_D5(x) else rge.fmt_desc(x)), flush=True)
print("DONE")
