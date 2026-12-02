# Is the pure-bidoublet (Phi ~ unitary) radial minimum below Lambda_b a local minimum of V_RG or a saddle?  lambda_N = 0.001, 0.003, 0.01.
import numpy as np
import dlib as D, vfull as VF
from dlib import rge
nP = rge.dirvec(Phi=np.eye(2))
for lam in [0.003, 0.001, 0.01]:
    for c in [1.0, 0.5]:
        fl = D.Flow(1e16, lam, D.pattern('D', 0.3), t_lo=-4.0); V = VF.VRG(fl, c)
        rm = V.radial_min(nP, -6.5, 0.0, ns=160)
        rD = V.radial_min(rge.XD5, -6.5, min(np.log(3.0), fl.t_top-0.05-fl.tb-np.log(c)), ns=160)
        Vb = np.exp(0.0)*V.pot(V.t_of(0.0)).W_grad(rge.XD5, V.L, grad=False)
        if rm is None: print("lam=%g c=%g: no interior radial minimum along Phi~identity for phi <= Lb" % (lam, c), flush=True); continue
        s, v = rm; x = np.exp(s)*nP
        H = V.hessian(x); w = np.linalg.eigvalsh(H)/np.exp(2*s); tol = 1e-6*max(abs(w[0]), abs(w[-1]))
        print("lam=%g c=%g: Phi~identity radial minimum at phi/Lb=%.4f V=%.4e (%.2e of the D5 value at phi=Lb, %.2e of the D5 radial-minimum depth) ; Hessian/phi^2: %d negative, %d zero, min %.3e, smallest positive %.3e" % (
            lam, c, np.exp(s), v, v/Vb, v/rD[1] if rD else np.nan, int(np.sum(w < -tol)), int(np.sum(np.abs(w) <= tol)), w[0], w[w > tol][0]), flush=True)
