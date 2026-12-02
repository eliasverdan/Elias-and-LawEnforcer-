# T4(d): unphysical control: vary g_R=g_L at m_R at fixed g_4.
import numpy as np
import rge, scanlib as S
from rge import pattern
for (Lb, lam) in [(1e16, 0.01)]:
    print("=== Lambda_b=%.3e lamN=%g pattern D f=0.3" % (Lb, lam), flush=True)
    for r2 in [0.906, 3.0, 4.5, 5.5, 6.0, 6.5, 7.5, 9.0]:
        g2 = rge.G4_0*np.sqrt(r2)
        r = S.robust_probe(Lb, lam, pattern('D', 0.3), g2=g2)
        if r['status'] != 'ok': print("  g2^2/g4^2(m_R)=%.3f: %s" % (r2, S.desc(r)), flush=True); continue
        ub, us = r['ub'], r['u']
        wv = rge.vec_masses(S.DIRS[r['first']], us[0], us[1]); wv = wv[wv > 1e-10]
        print("  g2^2/g4^2 at m_R=%.3f, at mu*=%.3f, at Lb=%.3f: %s | #massive vectors %d" % (r2, (us[1]/us[0])**2, (ub[1]/ub[0])**2, S.desc(r), len(wv)), flush=True)
print("DONE")
