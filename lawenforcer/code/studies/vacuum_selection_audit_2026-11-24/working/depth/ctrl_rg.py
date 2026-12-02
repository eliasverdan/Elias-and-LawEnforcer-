# Controls: (1) reproduce mu*, M_WR of rg_report.txt T3; (2) dV4/dt = 2B along D5 at mu* (beta function vs loop masses);
# (3) fixed-order (mu = mu*) versus RG-improved potential along D5 near phi ~ mu*.
import numpy as np
import dlib as D, scanfull as S
from dlib import rge, MR
lib = S.Library()
T3 = [(1e16, 0.01, 'D', 0.3, 6.9751e15, 4.5715e15), (1e16, 0.1, 'D', 0.3, 5.2518e14, 4.5794e14), (1e16, 1, 'D', 0.3, 7.6161e13, 7.8662e13),
      (1e17, 0.01, 'D', 0.3, 6.9247e16, 4.6306e16), (1e17, 0.1, 'D', 0.3, 4.9908e15, 4.4611e15), (1e17, 1, 'D', 0.3, 7.1769e14, 7.5862e14),
      (2.435e18, 0.01, 'D', 0.3, 1.6750e18, 1.1498e18), (2.435e18, 0.1, 'D', 0.3, 1.1564e17, 1.0668e17), (2.435e18, 1, 'D', 0.3, 1.6459e16, 1.7934e16),
      (1e16, 1, 'D', 0.5681, 6.5535e13, 6.6211e13), (1e16, 1, 'S', 1e-5, 7.6937e13, 7.9800e13)]
print("(1) mu* and M_WR (fixed order at mu*) versus rg_report.txt T3")
for Lb, lam, pat, fm, mu_ref, mw_ref in T3:
    o = S.analyse(Lb, lam, pat, fm, lib, full=True)
    phi = Lb*np.exp(o['fo']['lnphi_D5']); mw = o['u_star'][1]*phi/np.sqrt(2)
    fl = D.Flow(Lb, lam, D.pattern(pat, fm), t_lo=-4.0); ts = o['t_star']
    dV = (lib.IV[0] @ fl.c(ts+1e-4)-lib.IV[0] @ fl.c(ts-1e-4))/2e-4
    P = D.QPot(fl.c(ts), fl.u(ts)); v, A, B, parts, m2, nz = P.ABV(rge.XD5)
    s = "  (%g, %g, %s %g): mu*=%.4e (ref %.4e, rel %.1e)  M_WR=%.4e (ref %.4e, rel %.1e) first=%s | (2) dV4/dt(D5,mu*)=%.6e  2B=%.6e rel diff %.1e |" % (
        Lb, lam, pat, fm, o['mu_star'], mu_ref, o['mu_star']/mu_ref-1, mw, mw_ref, mw/mw_ref-1, 'D5' if o['first_D5'] else o['first'], dV, 2*B, dV/(2*B)-1)
    for sch in S.SCHEMES:
        r = o['rg'][(sch, 'R3')]['imin']
        s += " c=%s: phi_min/phi_FO=%.3f V/V_FO=%.3f |" % (sch, np.exp(r['lnphi_D5']-o['fo']['lnphi_D5']), r['V_D5']/o['fo']['V_D5'])
    print(s, flush=True)
print("\n(3) potential along D5 in units mu*^4: fixed order at mu* versus RG-improved, phi/mu* = 0.7 ... 2.5")
for Lb, lam, pat, fm in [(1e16, 0.1, 'D', 0.3), (1e16, 1.0, 'D', 0.5681), (1e16, 0.03, 'D', 0.3), (2.435e18, 0.3, 'S', 0.5681)]:
    o = S.analyse(Lb, lam, pat, fm, lib, full=True); aux = o['aux']; ts = o['t_star']; tf = aux['tf']
    k0 = int(np.argmin(np.abs(tf-ts))); v0, a0, b0 = aux['V4'][0, k0], aux['Af'][0, k0], aux['Bf'][0, k0]
    print("  (%g, %g, %s %g): mu*=%.4e  A=%.4e B=%.4e" % (Lb, lam, pat, fm, o['mu_star'], a0, b0))
    for x in [0.7, 0.85, 1.0, 1.2, 1.5, 1.9, 2.5]:
        lx = np.log(x); fo = x**4*(v0+a0+b0*2*lx)
        s = "     phi/mu*=%.2f  FO %.5e |" % (x, fo)
        for sch in ['1', '0.5', '2']:
            c = float(sch); k = int(np.argmin(np.abs(tf-(ts+lx+np.log(c)))))
            W = aux['V4'][0, k]+aux['Af'][0, k]-aux['Bf'][0, k]*np.log(c*c)
            s += " RG c=%s %.5e (diff/|B|: %+.3f) |" % (sch, x**4*W, (x**4*W-fo)/(x**4*b0))
        # auto: find t with phi(t) = x mu*
        with np.errstate(all='ignore'):
            lnphi = tf-aux['Af'][0]/(2*aux['Bf'][0])
        k = int(np.nanargmin(np.abs(lnphi-(ts+lx))))
        s += " RG auto %.5e (diff/|B|: %+.3f)" % (x**4*aux['V4'][0, k], (x**4*aux['V4'][0, k]-fo)/(x**4*b0))
        print(s)
print("DONE")
