# Extra checks (resumed session).  usage: py -3.11 -u r6_extra.py <part>
#  part a: lambda_N = 0.01, 0.003, 0.001 (1e16, D 0.3): fixed order at mu* (all couplings BELOW Lambda_b) and at Lambda_b:
#          D5 radial minimum, Hessian signature; R=L maximal-rank and colour-rank-one x identity competitors (fixed order at Lb).
#  part b: c_n = exp(A/2B) of D5 at mu* for lambda_N = 0.01 ... 1 ; M_WR at c = 0.15, 0.6 for (1e16, 1, D 0.5681)
#  part c: mu = phi Hessians of D5 at lambda_N = 0.003, 0.001 ; pure-Phi stationary point at lambda_N = 0.01
import sys, time, numpy as np
import r4lib as R
from r4lib import rge, m
from scipy.optimize import brentq
log = lambda s: print(s, flush=True)
part = sys.argv[1]
n5 = R.DIRS['D5']

def tstar_of(fl):
    f = lambda t: R.Point(fl.c(t), fl.u(t)).tree(n5)[0]
    ts = np.linspace(fl.tb, fl.tb-6, 400); vs = np.array([f(t) for t in ts]); i = np.where(vs <= 0)[0][0]
    return brentq(f, ts[i], ts[i-1], xtol=1e-12)

def hess(V, x, label):
    t0 = time.time(); r = np.linalg.norm(x); v, g = V.grad(x); H, asym = V.hessian(x)
    w, U = np.linalg.eigh(H); sm = R.summarize(w, r*r)
    log("      %s: phi/Lb=%.4f V=%.5e |grad|/phi^3=%.1e ; Hessian/phi^2: %d negative, %d zero, smallest positive %.3e, most negative %.3e [%.0fs]" % (
        label, r, v, np.linalg.norm(g)/r**3, sm['n_neg'], sm['n_zero'], sm['min_pos'], sm['neg'][0] if sm['n_neg'] else 0.0, time.time()-t0))
    return sm, w, U

if part in ('a', 'd'):
    for lamN in ((0.01, 0.003, 0.001) if part == 'a' else (0.003, 0.001)):
        fl = R.Flow(1e16, lamN, rge.pattern('D', 0.3), t_lo=-2.0, up=0.5)
        ts = tstar_of(fl)
        log("=== lamN=%g : mu*/Lb = %.5f" % (lamN, np.exp(ts-fl.tb)))
        for nm, tt in ((('fixed order at mu*', ts), ('fixed order at Lb', fl.tb)) if part == 'a' else (('fixed order at Lb', fl.tb),)):
            V = R.VRG(fl, 1.0, fixed_t=tt)
            mins, _, _ = V.radial_min(n5, 0.3, 8.0, ng=90); rD, VD = min(mins, key=lambda a: a[1])
            mv = R.vec_masses(rD*n5, fl.u(tt))
            log("   %s: D5 radial minimum phi/Lb=%.4f V=%.5e heaviest vector/Lb=%.3f" % (nm, rD, VD, np.sqrt(mv[-1])))
            hess(V, rD*n5, 'D5')
            for dn in ('R colour-rank1 x identity', 'R maximal rank (colour-id x id)', 'R=L maximal rank', 'R=L rank one (same vector)'):
                n = R.DIRS[dn]; mins, _, _ = V.radial_min(n, 0.3, 12.0, ng=110)
                if not mins: log("      %-32s no radial minimum" % dn); continue
                r1, v1 = min(mins, key=lambda a: a[1])
                mv = R.vec_masses(r1*n, fl.u(tt)); nz = mv[mv > 1e-10]
                log("      %-32s radial min phi/Lb=%.4f V/V_D5=%.4f ; %d massive vectors %.3f-%.3f Lb" % (dn, r1, v1/VD, len(nz), np.sqrt(nz[0]), np.sqrt(nz[-1])))
                hess(V, r1*n, dn)
elif part == 'b':
    for lamN, pat in ((0.01, 0.3), (0.03, 0.3), (0.1, 0.3), (0.3, 0.3), (1.0, 0.3), (1.0, 0.5681)):
        fl = R.Flow(1e16, lamN, rge.pattern('D', pat), t_lo=-2.5, up=0.3)
        ts = tstar_of(fl)
        tot, det = R.Point(fl.c(ts), fl.u(ts)).val(n5, 0.0, detail=True)
        A = det['lS']+det['lV']+det['lF']
        log("lamN=%g D %g: mu*/Lb=%.5f  A=%.5e B=%.5e (S %.3e V %.3e F %.3e)  A/B=%.4f  c_n=exp(A/2B)=%.4f  max|c_k|(mu*)=%.3f" % (
            lamN, pat, np.exp(ts-fl.tb), A, det['B'], det['lS'], det['lV'], det['lF'], A/det['B'], np.exp(A/(2*det['B'])), np.max(np.abs(fl.c(ts)))))
    fl = R.Flow(1e16, 1.0, rge.pattern('D', 0.5681), t_lo=-2.5, up=0.3)
    ts = tstar_of(fl); us = fl.u(ts)
    V = R.VRG(fl, 1.0, fixed_t=ts); mins, _, _ = V.radial_min(n5, 0.003, 0.6, ng=80); r0, v0 = min(mins, key=lambda a: a[1])
    MFO = us[1]*r0*1e16/np.sqrt(2); log("fixed order M_WR = %.4e" % MFO)
    for c in (0.10, 0.15, 0.20, 0.30, 0.40, 0.60, 0.80):
        V = R.VRG(fl, c); r_lo = max(0.003, 1.02*np.exp(fl.t_bot-fl.tb)/c)
        mins, rs, vv = V.radial_min(n5, r_lo, 0.5, ng=90)
        if not mins: log("  c=%.2f: no minimum in [%.4f, 0.5]" % (c, r_lo)); continue
        mins.sort(); r1, v1 = mins[0]
        log("  c=%.2f: phi/Lb=%.5f M_WR=%.4e  /FO=%.3f  V/V_FO=%.3f" % (c, r1, us[1]*r1*1e16/np.sqrt(2), us[1]*r1*1e16/np.sqrt(2)/MFO, v1/v0))
elif part == 'c':
    for lamN in (0.003, 0.001):
        fl = R.Flow(1e16, lamN, rge.pattern('D', 0.3))
        V = R.VRG(fl, 1.0)
        mins, _, _ = V.radial_min(n5, 0.3, 4.0, ng=80); rD, VD = min(mins, key=lambda a: a[1])
        log("=== lamN=%g mu = phi: D5 radial minimum phi/Lb=%.4f V=%.5e" % (lamN, rD, VD))
        hess(V, rD*n5, 'D5')
    fl = R.Flow(1e16, 0.01, rge.pattern('D', 0.3))
    V = R.VRG(fl, 1.0)
    VD = min(V.radial_min(n5, 0.3, 3.0, ng=70)[0], key=lambda a: a[1])[1]
    nP = R.DIRS['Phi unitary (identity)']
    mins, rs, vv = V.radial_min(nP, 4e-4, 1.0, ng=120)
    log("=== lamN=0.01 mu = phi: pure Phi (unitary) radial minima: %s ; V(phi=Lb)/|V_D5| = %+.4f ; D5: V(phi=Lb)/|V_D5| = %+.4f" % (mins, V.val(nP)/abs(VD), V.val(n5)/abs(VD)))
    if mins:
        r1, v1 = min(mins, key=lambda a: a[1]); log("      V/V_D5 = %.3e" % (v1/VD)); hess(V, r1*nP, 'pure Phi')
log("DONE")
