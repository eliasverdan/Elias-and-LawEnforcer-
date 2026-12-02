import numpy as np
import rge, scanlib as S
from rge import pattern
print("=== bracket of the flip, Lambda_b=1e16 lamN=0.01 pattern D f=0.3 (library-based + D5 Hessian)", flush=True)
for r2 in [3.4, 3.6, 3.75, 3.9, 4.05, 4.2]:
    g2 = rge.G4_0*np.sqrt(r2)
    r = S.probe(1e16, 0.01, pattern('D', 0.3), g2=g2)
    ub, us = r['ub'], r['u']
    print("  g2^2/g4^2 at m_R=%.3f, at mu*=%.3f: %s" % (r2, (us[1]/us[0])**2, S.desc(r)), flush=True)
print("DONE")
