# (e) Gradient flow of the RG-improved potential in the full 128-dim field space from random starts.
# Flow curves of dx/dtau = -grad V(x) are integrated in (s = ln|x|, n = x/|x|) with unit-speed steps (the Euclidean metric
# dx^2 = r^2 (ds^2 + dn^2) is conformal to the (s,n) metric, so the curves are the same).  V = e^{4s} W_c(n; t(s)).
# usage: py -3.11 flow_run.py <tag> <pattern> <fmax> <c> <ntraj> <seed> [lamN] [Lb]
import sys, time, pickle, numpy as np
import dlib as D, vfull as VF
from dlib import rge
def classify_end(n, u):
    return 'D5' if rge.is_D5(n, tol=1e-3) else D.cls_str(n, u)
def flow(V, s0, n0, s_floor, s_top, h0=0.04, maxsteps=1500, log=None):
    s, n, h = s0, n0.copy(), h0
    W, Wt, g = V.val_grad_grid(s, n); Vc = np.exp(4*s)*W
    path = [(s, Vc)]
    for it in range(maxsteps):
        a = 4*W+Wt; N = np.sqrt(a*a+g @ g)
        if N < 1e-12: return 'stationary', s, n, Vc, it
        sm = s-0.5*h*a/N; nm = D.unit(n-0.5*h*g/N)
        if sm < s_floor: return 'floor', s, n, Vc, it
        if sm > s_top: return 'top', s, n, Vc, it
        Wm, Wtm, gm = V.val_grad_grid(sm, nm); am = 4*Wm+Wtm; Nm = np.sqrt(am*am+gm @ gm)
        s2 = s-h*am/Nm; n2 = D.unit(n-h*gm/Nm)
        if s2 < s_floor: return 'floor', s, n, Vc, it
        if s2 > s_top: return 'top', s, n, Vc, it
        W2, Wt2, g2 = V.val_grad_grid(s2, n2); V2 = np.exp(4*s2)*W2
        if V2 > Vc:                       # overshoot: reduce the step
            h *= 0.5
            if h < 2e-3: return 'converged', s, n, Vc, it
            continue
        s, n, W, Wt, g, Vc = s2, n2, W2, Wt2, g2, V2
        path.append((s, Vc))
    return 'maxsteps', s, n, Vc, maxsteps
if __name__ == '__main__':
    tag, pat, fm, c, ntraj, seed = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    lam = float(sys.argv[7]) if len(sys.argv) > 7 else 1.0; Lb = float(sys.argv[8]) if len(sys.argv) > 8 else 1e16
    fl = D.Flow(Lb, lam, D.pattern(pat, fm), t_lo=-6.0); V = VF.VRG(fl, c)
    # allowed window: max|c_k| <= 10 below; upper end phi <= Lb (and mu inside the coupling window)
    tt = np.arange(fl.tb, fl.t_bot, -0.02); cm = np.max(np.abs(fl.sd.sol(tt)), axis=0); bad = np.where(cm > 10)[0]
    t_floor = (tt[bad[0]-1] if len(bad) else fl.t_bot)+0.05
    s_floor = t_floor-fl.tb-np.log(c); s_top = min(0.0, fl.t_top-0.1-fl.tb-np.log(c))
    rm = V.radial_min(rge.XD5, s_floor+0.1, s_top, ns=160); sD, VD = rm
    print("(%g, %g, %s %g) c=%g: D5 minimum phi/Lb=%.5f V=%.5e ; floor phi/Lb=%.3e (mu=%.3e GeV) ; top phi/Lb=%.3f" % (Lb, lam, pat, fm, c, np.exp(sD), VD, np.exp(s_floor), D.MR*np.exp(t_floor), np.exp(s_top)), flush=True)
    rng = np.random.default_rng(seed); outs = []
    s_start_hi = float(sys.argv[9]) if len(sys.argv) > 9 else np.log(0.5)
    for k in range(ntraj):
        t1 = time.time()
        n0 = D.unit(rng.normal(size=128)); s0 = rng.uniform(sD-1.0, min(s_start_hi, s_top-0.05))
        W0 = V.val_grad_grid(s0, n0)[0]
        st, s, n, Vc, it = flow(V, s0, n0, s_floor, s_top)
        end = st; polished = None
        if st in ('converged', 'stationary', 'maxsteps'):
            x, v, gn, info = V.joint_min(np.exp(s)*n, maxiter=200)
            r = np.linalg.norm(x); polished = (r, v, gn/r**3, classify_end(x/r, fl.u(info['t'])))
            end = polished[3]
        outs.append(dict(s0=s0, W0=W0, status=st, s=s, V=Vc, steps=it, polished=polished, n=n, end=end))
        print("traj %2d: start phi/Lb=%.4f (W=%.3e) -> %s after %d steps at phi/Lb=%.5f V=%.4e (V/V_D5=%.4f)%s  [%s]  %.0fs" % (
            k, np.exp(s0), W0, st, it, np.exp(s), Vc, Vc/VD, '' if polished is None else ' | polished: phi/Lb=%.5f V/V_D5=%.5f |g|=%.1e' % (polished[0], polished[1]/VD, polished[2]),
            end if st != 'floor' else 'FLOOR: '+D.cls_str(n, fl.u(V.t_of(s)))[:150], time.time()-t1), flush=True)
        pickle.dump(dict(args=sys.argv, sD=sD, VD=VD, outs=outs), open('flow_%s.pkl' % tag, 'wb'))
    from collections import Counter
    cnt = Counter(o['end'] if o['status'] != 'floor' else 'floor' for o in outs)
    print("END STATES:", dict(cnt), flush=True)
    print("DONE", flush=True)
