# T4(c) lean: does any direction with Phi != 0 or an R/L mixture go flat before D5, in or near the grid?  Margins.
import numpy as np
import rge, scanlib as S
from rge import pattern, MR, find_mustar, ivals
cases = [(1e16, 0.001, 'D', 0.3, rge.Y_0), (2.435e18, 0.001, 'S', 1e-5, rge.Y_0), (2.435e18, 1.0, 'D', 0.5681, rge.Y_0), (1e16, 1.0, 'H', 0.5681, rge.Y_0),
         (1e16, 3.0, 'D', 0.3, rge.Y_0), (1e16, 10.0, 'D', 0.3, rge.Y_0), (2.435e18, 3.0, 'D', 0.3, rge.Y_0), (2.435e18, 10.0, 'S', 1e-5, rge.Y_0),
         (1e16, 1.0, 'D', 0.3, 0.7), (1e16, 1.0, 'D', 0.3, 1.0), (1e16, 1.0, 'D', 0.3, 1.3),
         (2.435e18, 0.01, 'D', 0.3, 0.7), (2.435e18, 0.01, 'D', 0.3, 1.0), (2.435e18, 0.01, 'D', 0.3, 1.3), (2.435e18, 1.0, 'S', 1e-5, 1.0)]
PHI = {k: v for k, v in S.DIRS.items() if k in ('Phi diag(1,0)', 'Phi identity')}
MIX = {k: v for k, v in S.DIRS.items() if k in ('R+L rank-1 same vector', 'R+L rank-1 orth colour', 'D5 + Phi identity', 'D5 + Phi diag(1,0)', 'D5 + Phi diag(0,1)', 'R+L same + Phi identity')}
nbad = 0
for Lb, lam, pat, fm, y in cases:
    r = S.robust_probe(Lb, lam, pattern(pat, fm), y=y)
    tag = "Lb=%.3e lamN=%-5g %s f=%-6g y(m_R)=%.3f" % (Lb, lam, pat, fm, y)
    if r['status'] != 'ok': print(tag, ":", S.desc(r), flush=True); continue
    if not S.good(r): nbad += 1
    run = r['run']; cs = run.c(r['t'])
    vphi = {k: (ivals(v) @ cs)[0] for k, v in PHI.items()}; vmix = {k: (ivals(v) @ cs)[0] for k, v in MIX.items()}
    kmix = min(vmix, key=vmix.get)
    tphi, nphi = find_mustar(run, PHI)
    s = " | y(mu*)=%.3f | V4 at mu* (unit sphere; start value lamN/4=%.4g): Phi identity %.3e, Phi diag(1,0) %.3e, lowest mixed '%s' %.3e" % (
        r['u'][5], lam/4, vphi['Phi identity'], vphi['Phi diag(1,0)'], kmix, vmix[kmix])
    s += " | Phi crossing: " + ("mu=%.3e (mu*/mu_Phi=%.3g)" % (MR*np.exp(tphi), np.exp(r['t']-tphi)) if tphi is not None else "none down to mu=%.2e" % (MR*np.exp(run.tend)))
    if 'frac_d5' in r: s += " | search: %.0f%% of starts -> D5; best non-D5 local min %s" % (100*r['frac_d5'], ("V=%.3e %s" % r['best_non']) if r['best_non'] else 'none')
    print(tag, ":", S.desc(r), s, flush=True)
print("cases where D5 is not the first flat direction (among those with a crossing):", nbad)
print("DONE")
