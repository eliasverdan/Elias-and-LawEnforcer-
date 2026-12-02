# QPot versus Pot (slow reference), timing, gradient check; behaviour of W along D5 in t.
import time, numpy as np
import dlib as D
from dlib import rge
rng = np.random.default_rng(8)
fl = D.Flow(1e16, 1.0, D.pattern('D', 0.5681))
ts = fl.tb-0.7
P = D.Pot(fl.c(ts), fl.u(ts)); t1 = time.time(); Qp = D.QPot(fl.c(ts), fl.u(ts)); print("QPot build %.3fs" % (time.time()-t1))
for trial in range(3):
    x = D.unit(rng.normal(size=128)); L = [0, 1.3, -1.3][trial]
    v0, g0 = P.W_grad(x, L); t1 = time.time(); v1, g1 = Qp.W_grad(x, L); dt = time.time()-t1
    errs = []
    for k in range(5):
        d = D.unit(rng.normal(size=128)); h = 1e-5
        fd = (Qp.W_grad(x+h*d, L, grad=False)-Qp.W_grad(x-h*d, L, grad=False))/(2*h)
        errs.append(abs(fd-g1 @ d)/abs(g1 @ d))
    print("trial %d: W Pot %.10e QPot %.10e | max|grad diff| %.2e (|g| %.2e) | FD rel err %.1e | QPot.W_grad %.4fs" % (trial, v0, v1, np.max(np.abs(g0-g1)), np.linalg.norm(g1), max(errs), dt))
t1 = time.time()
for k in range(50): Qp.W_grad(D.unit(rng.normal(size=128)))
print("mean W_grad time %.4fs" % ((time.time()-t1)/50))
t1 = time.time()
for k in range(50): Qp.ABV(D.unit(rng.normal(size=128)))
print("mean ABV time %.4fs" % ((time.time()-t1)/50))
for (Lb, lam, pat, fm) in [(1e16, 1.0, 'D', 0.3), (2.435e18, 1.0, 'D', 0.5681), (1e16, 0.001, 'D', 0.3), (2.435e18, 0.01, 'S', 0.5681), (1e16, 0.1, 'D', 0.3)]:
    fl = D.Flow(Lb, lam, D.pattern(pat, fm), t_lo=-6.0)
    print("\n(%g, %g, %s %g): tb=%.3f t_bot=%.3f t_top=%.3f" % (Lb, lam, pat, fm, fl.tb, fl.t_bot, fl.t_top))
    for t in np.arange(fl.t_top-1e-6, fl.t_bot, -0.4):
        Qp = D.QPot(fl.c(t), fl.u(t)); v, A, B, parts, mv, nz = Qp.ABV(rge.XD5)
        phi = D.MR*np.exp(t)
        print("  t=%7.3f mu/Lb=%9.3e  max|c|=%9.3e  D5: V4=%10.3e A=%10.3e B=%10.3e (S %9.2e V %9.2e F %9.2e)  W1=%10.3e  (mu/Lb)^4*W1=%10.3e" % (t, phi/Lb, np.max(np.abs(fl.c(t))), v, A, B, *parts, v+A, (phi/Lb)**4*(v+A)))
