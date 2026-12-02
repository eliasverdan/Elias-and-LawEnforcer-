# Controls: timing, gradient check of W_grad, consistency with rge.GW, flow range.
import time, numpy as np
t0 = time.time()
import dlib as D
from dlib import rge, m
print("import %.1fs" % (time.time()-t0), flush=True)
rng = np.random.default_rng(5)
for (Lb, lam, pat, fm) in [(1e16, 1.0, 'D', 0.5681), (1e16, 0.01, 'D', 0.3), (2.435e18, 0.001, 'H', 0.5681)]:
    t1 = time.time()
    fl = D.Flow(Lb, lam, D.pattern(pat, fm))
    print("Flow(%g,%g,%s %g): %.2fs  tb=%.3f t_bot=%.3f (mu=%.3e) t_top=%.3f (mu/Lb=%.3f)" % (Lb, lam, pat, fm, time.time()-t1, fl.tb, fl.t_bot, D.MR*np.exp(fl.t_bot), fl.t_top, np.exp(fl.t_top-fl.tb)), flush=True)
    ts = fl.tb-0.7
    P = D.Pot(fl.c(ts), fl.u(ts))
    # compare with rge.GW
    x = rge.XD5
    t1 = time.time(); v, A, B, parts, mv, nz = P.ABV(x); dt = time.time()-t1
    u = fl.u(ts); gw = rge.GW(fl.c(ts), x, u[0], u[1], u[2:5], u[5])
    print("   D5: V4=%.6e A=%.6e B=%.6e | rge.GW: V=%.6e A=%.6e B=%.6e  (ABV %.3fs) unbroken=%d" % (v, A, B, gw['V'], gw['A'], gw['B'], dt, nz))
    # gradient check at random unit points and at near-symmetric points
    for trial in range(3):
        x = D.unit(rng.normal(size=128)) if trial < 2 else D.unit(rge.XD5+0.05*rng.normal(size=128))
        Lc = [0.0, np.log(4.0), np.log(0.25)][trial]
        t1 = time.time(); val, g = P.W_grad(x, Lc); dt = time.time()-t1
        errs = []
        for k in range(6):
            d = rng.normal(size=128); d /= np.linalg.norm(d); h = 1e-5
            fd = (P.W_grad(x+h*d, Lc, grad=False)-P.W_grad(x-h*d, Lc, grad=False))/(2*h)
            errs.append(abs(fd-g @ d)/max(abs(g @ d), 1e-12))
        # consistency of W with ABV
        v, A, B, parts, mv, nz = P.ABV(x)
        print("   trial %d: W=%.8e  V4+A-B*L=%.8e  max rel grad err (6 dirs)=%.2e  |g|=%.3e  (W_grad %.3fs)" % (trial, val, v+A-B*Lc, max(errs), np.linalg.norm(g), dt), flush=True)
    # scaling check: F(r x) = r^4 [F(x) + B ln r^2]
    x = D.unit(rng.normal(size=128)); r = 1.3
    v, A, B, *_ = P.ABV(x)
    print("   scaling: F(rx)=%.8e  r^4(F+B ln r^2)=%.8e" % (P.W_grad(r*x, 0.0, grad=False), r**4*(v+A+B*np.log(r**2))))
print("total %.1fs" % (time.time()-t0))
