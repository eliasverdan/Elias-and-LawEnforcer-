# (d) Is the D5 radial minimum of the RG-improved potential a local minimum in all 128 field directions?  Are the
# competing non-D5 stationary points minima or saddles, and how deep are they?
# usage: py -3.11 hess_run.py <tag> <job indices...>
import sys, time, pickle, numpy as np
import dlib as D, vfull as VF
from dlib import rge, MR
JOBS = [(1e16, 0.001, 'D', 0.3, 1.0), (1e16, 0.01, 'D', 0.3, 1.0), (1e16, 0.03, 'D', 0.3, 1.0), (1e16, 0.1, 'D', 0.3, 1.0),
        (1e16, 1.0, 'D', 0.5681, 0.5), (1e16, 1.0, 'D', 0.5681, 1.0), (2.435e18, 0.01, 'D', 0.3, 1.0), (1e16, 0.01, 'D', 0.3, 0.5),
        (1e16, 0.001, 'D', 0.3, 0.5), (1e16, 1.0, 'S', 1e-5, 0.5), (1e16, 1.0, 'D', 0.3, 0.5), (2.435e18, 1.0, 'D', 0.3, 0.5), (1e16, 0.3, 'D', 0.3, 1.0)]
def cands():
    I2 = rge.I2; ll = rge.ll; qq = rge.qq; P_up = rge.P_up; S_x = rge.S_x; dv = rge.dirvec; df = rge.delta_from
    return {'R colour-rank1 x su2 identity': dv(HR=df(ll, I2)),
            'R=L colour-identity x identity': dv(HR=df(np.eye(4), I2), HL=df(np.eye(4), I2)),
            'R=L colour-identity x up': dv(HR=df(np.eye(4), P_up), HL=df(np.eye(4), P_up)),
            'R colour-identity x identity': dv(HR=df(np.eye(4), I2)),
            'R colour-identity x up': dv(HR=df(np.eye(4), P_up)),
            'R+L rank-1 same vector': dv(HR=df(ll, P_up), HL=df(ll, P_up)),
            'Phi identity': dv(Phi=np.eye(2))}
def run(job, log):
    Lb, lam, pat, fm, c = job
    fl = D.Flow(Lb, lam, D.pattern(pat, fm), t_lo=-4.0)
    V = VF.VRG(fl, c)
    s_hi = min(np.log(3.0), fl.t_top-0.05-fl.tb-np.log(c)); s_lo = -7.5
    # perturbative window for couplings
    tt = np.arange(fl.tb, fl.t_bot, -0.02); cm = np.max(np.abs(fl.sd.sol(tt)), axis=0); bad = np.where(cm > 10)[0]
    if len(bad): s_lo = max(s_lo, tt[bad[0]-1]-fl.tb-np.log(c))
    tt = np.arange(fl.tb, fl.t_top, 0.02); cm = np.max(np.abs(fl.sup.sol(tt)), axis=0); bad = np.where(cm > 10)[0]
    if len(bad): s_hi = min(s_hi, tt[bad[0]-1]-fl.tb-np.log(c))
    if lam >= 0.3: s_hi = min(s_hi, np.log(0.5))     # stay away from the strong-coupling region next to Lambda_b (scheme artefact for c >= 1)
    out = dict(job=job, items=[])
    n5 = rge.XD5
    rm = V.radial_min(n5, s_lo, s_hi, ns=140)
    if rm is None: log("   D5: no interior radial minimum for phi <= %.2f Lb" % np.exp(s_hi)); return out
    sD, VD = rm; tD = V.t_of(sD); u = fl.u(tD)
    P = V.pot(tD); v4, A, B, parts, m2, nz = P.ABV(n5)
    log("   D5 radial minimum: phi/Lb=%.5f (phi=%.4e GeV) mu/Lb=%.4f V=%.5e Lb^4 | V4=%.4e A=%.4e B=%.4e (S %.2e V %.2e F %.2e) | M_WR=%.4e GeV, heaviest vector/Lb=%.3f" % (
        np.exp(sD), Lb*np.exp(sD), np.exp(tD-fl.tb), VD, v4, A, B, *parts, u[1]*Lb*np.exp(sD)/np.sqrt(2), np.sqrt(m2)*np.exp(sD)))
    def hess_report(x, label):
        t1 = time.time(); r = np.linalg.norm(x)
        H = V.hessian(x); w, U = np.linalg.eigh(H)
        sm = VF.spectrum_summary(w, r**2)
        log("   %s: full 128x128 Hessian of V_RG / phi^2: %d negative, %d ~zero, min %.3e, smallest positive %.3e, max %.3e  [%.0fs]" % (label, sm['n_neg'], sm['n_zero'], sm['min'], sm['small_pos'], sm['max'], time.time()-t1))
        if sm['n_neg']: log("        negative eigenvalues/phi^2: %s" % np.array2string(sm['w'][:sm['n_neg']], precision=3))
        return sm, w, U
    xD = np.exp(sD)*n5
    # tree-level comparison: tangent Hessian of V4 alone at the same scale
    Ht = P.hess(n5); Pt = np.eye(128)-np.outer(n5, n5); wt = np.sort(np.linalg.eigvalsh(Pt @ Ht @ Pt-4*v4*Pt))
    log("   D5 tree-level tangent Hessian of V4 at that scale: min %.3e, smallest positive %.3e (9 Goldstone + 1 radial zero)" % (wt[0], wt[wt > 1e-9*wt[-1]][0]))
    sm, w, U = hess_report(xD, 'D5 minimum')
    out['D5'] = dict(s=sD, V=VD, hess=sm, v4=v4, A=A, B=B, tree_hess=wt)
    rng = np.random.default_rng(4)
    starts = []
    if sm['n_neg']:
        for sgn in (+1, -1): starts.append(('D5 + neg. mode (%+d)' % sgn, xD+sgn*0.05*np.exp(sD)*U[:, 0]))
    starts.append(('D5 + random 5%', xD+0.05*np.exp(sD)*D.unit(rng.normal(size=128))))
    for nm, n in cands().items():
        r = V.radial_min(n, s_lo, s_hi, ns=100)
        if r is None:
            log("   candidate '%s': no interior radial minimum with V<0 for phi <= %.2f Lb" % (nm, np.exp(s_hi))); continue
        log("   candidate '%s': frozen-direction radial minimum phi/Lb=%.4f V=%.5e (V/V_D5=%.4f)" % (nm, np.exp(r[0]), r[1], r[1]/VD))
        starts.append((nm, np.exp(r[0])*n)); starts.append((nm+' + random 3%', np.exp(r[0])*(n+0.03*D.unit(rng.normal(size=128)))))
    found = []
    for nm, x0 in starts:
        t1 = time.time()
        x, v, gn, info = V.joint_min(x0, maxiter=250)
        r = np.linalg.norm(x); n = x/r
        dup = [f for f in found if abs(f['V']-v) < 1e-5*abs(v) and abs(f['r']-r) < 1e-3*r]
        tag = ''
        if dup: tag = ' (same as "%s")' % dup[0]['from']
        log("   descent from '%s': phi/Lb=%.5f V=%.6e (V/V_D5=%.5f) |grad|/(phi^3)=%.1e  %s%s [%.0fs]" % (nm, r, v, v/VD, gn/r**3, D.cls_str(n, fl.u(info['t'])), tag, time.time()-t1))
        if dup: continue
        item = dict(frm=nm, r=r, V=v, x=x, cls=D.cls_str(n, fl.u(info['t'])), D5=bool(rge.is_D5(n, tol=1e-4)), gn=gn/r**3)
        item['from'] = nm
        if gn/r**3 < 1e-6 and r < 0.98*np.exp(V.t_hi-fl.tb-np.log(c)):
            smi, wi, Ui = hess_report(x, "   stationary point")
            item['hess'] = smi
            m2 = rge.vec_masses(n, fl.u(info['t'])[0], fl.u(info['t'])[1])
            log("        vector masses / Lb: %s" % np.array2string(np.sqrt(m2[m2 > 1e-12])*r, precision=3))
        else:
            log("        not converged to an interior stationary point (boundary of the coupling window phi <= %.2f Lb, or slow)" % np.exp(V.t_hi-fl.tb-np.log(c)))
        found.append(item)
    out['found'] = found
    return out
if __name__ == '__main__':
    tag = sys.argv[1]; idx = [int(a) for a in sys.argv[2:]]
    outs = []
    for j in idx:
        t0 = time.time(); print("=== job %d %s" % (j, JOBS[j]), flush=True)
        try: outs.append(run(JOBS[j], lambda s: print(s, flush=True)))
        except Exception as e:
            import traceback; traceback.print_exc()
        print("   job time %.0fs" % (time.time()-t0), flush=True)
        pickle.dump(outs, open('hess_%s.pkl' % tag, 'wb'))
    print("DONE", flush=True)
