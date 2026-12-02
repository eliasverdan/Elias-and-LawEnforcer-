# RG-improved one-loop potential on the full field space R^128 (fields in units of Lambda_b), fixed scheme mu = c*phi:
#   V(x) = r^4 W_c(n; t),  r = |x|, n = x/r, t = ln(c r Lambda_b / m_R),  W_c = V4 + A - B ln c^2.
import numpy as np
import dlib as D
from dlib import rge, MR
from scipy.optimize import minimize, brentq

class VRG:
    def __init__(self, fl, c=1.0, t_lo=None, t_hi=None, dt_grid=0.02):
        self.fl, self.c, self.L, self.tb = fl, c, np.log(c*c), fl.tb
        self.t_lo = fl.t_bot+0.02 if t_lo is None else t_lo; self.t_hi = fl.t_top-0.02 if t_hi is None else t_hi
        self._cache = {}; self._order = []; self.dtg = dt_grid
    def pot(self, t, key=None):
        key = round(t, 10) if key is None else key
        if key not in self._cache:
            self._cache[key] = D.QPot(self.fl.c(t), self.fl.u(t)); self._order.append(key)
            if len(self._order) > 24: self._cache.pop(self._order.pop(0), None)
        return self._cache[key]
    def t_of(self, s): return s+self.tb+np.log(self.c)
    # ---- exact (finite difference in t) value and gradient in x-space
    def val_grad(self, x, dt=1e-4):
        r = np.linalg.norm(x); n = x/r; t = self.t_of(np.log(r))
        P = D.QPot(self.fl.c(t), self.fl.u(t))
        W, g = P.W_grad(n, self.L); gt = g-(g @ n)*n
        Wp = D.QPot(self.fl.c(t+dt), self.fl.u(t+dt)).W_grad(n, self.L, grad=False)
        Wm = D.QPot(self.fl.c(t-dt), self.fl.u(t-dt)).W_grad(n, self.L, grad=False)
        Wt = (Wp-Wm)/(2*dt)
        return r**4*W, r**3*((4*W+Wt)*n+gt), dict(W=W, Wt=Wt, gt=gt, t=t)
    def hessian(self, x, h=2e-4):
        r = np.linalg.norm(x); H = np.zeros((128, 128))
        for i in range(128):
            e = np.zeros(128); e[i] = h*r
            H[:, i] = (self.val_grad(x+e)[1]-self.val_grad(x-e)[1])/(2*h*r)
        return 0.5*(H+H.T)
    def tangent_hessian(self, n, t, h=1e-4):
        """Hessian of W_c restricted to the unit sphere at n (projected; includes the -(n.grad) curvature term)."""
        P = self.pot(t); H = np.zeros((128, 128))
        W0, g0 = P.W_grad(n, self.L)
        for i in range(128):
            e = np.zeros(128); e[i] = h
            H[:, i] = (P.W_grad(n+e, self.L)[1]-P.W_grad(n-e, self.L)[1])/(2*h)
        H = 0.5*(H+H.T); Pt = np.eye(128)-np.outer(n, n)
        return Pt @ H @ Pt-(g0 @ n)*Pt, W0, g0
    # ---- radial profile along a fixed direction
    def radial(self, n, s_grid):
        return np.array([np.exp(4*s)*self.pot(self.t_of(s)).W_grad(n, self.L, grad=False) for s in s_grid])
    def radial_min(self, n, s_lo, s_hi, ns=60):
        sg = np.linspace(s_lo, s_hi, ns); v = self.radial(n, sg)
        loc = [i for i in range(1, ns-1) if v[i] < v[i-1] and v[i] <= v[i+1] and v[i] < 0]
        if not loc: return None
        i = min(loc, key=lambda k: v[k])
        f = lambda s: np.exp(4*s)*D.QPot(self.fl.c(self.t_of(s)), self.fl.u(self.t_of(s))).W_grad(n, self.L, grad=False)
        from scipy.optimize import minimize_scalar
        r = minimize_scalar(f, bracket=(sg[i-1], sg[i], sg[i+1]), tol=1e-10)
        return r.x, r.fun
    # ---- t-grid interpolated version (fast, for descent / flow)
    def val_grad_grid(self, s, n):
        """returns W, dW/dt, tangential gradient of W (n unit), with W piecewise linear in t on a grid."""
        t = self.t_of(s); i = int(np.floor(t/self.dtg)); t0 = i*self.dtg; w = (t-t0)/self.dtg
        W0, g0 = self.pot(t0, ('g', i)).W_grad(n, self.L); W1, g1 = self.pot(t0+self.dtg, ('g', i+1)).W_grad(n, self.L)
        W = (1-w)*W0+w*W1; g = (1-w)*g0+w*g1
        return W, (W1-W0)/self.dtg, g-(g @ n)*n
    def joint_min(self, x0, maxiter=300):
        """local minimisation of V over x (L-BFGS on exact gradients, objective rescaled)."""
        v0 = abs(self.val_grad(x0)[0])+1e-300
        s_lo = self.t_lo-self.tb-np.log(self.c); s_hi = self.t_hi-self.tb-np.log(self.c)
        def fg(x):
            r = np.linalg.norm(x); s = np.log(r)
            if s < s_lo or s > s_hi: return 1e6, np.zeros(128)
            v, g, _ = self.val_grad(x)
            return v/v0, g/v0
        res = minimize(fg, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=maxiter, gtol=1e-9, ftol=1e-15))
        v, g, info = self.val_grad(res.x)
        return res.x, v, np.linalg.norm(g), info

def spectrum_summary(w, scale):
    w = np.sort(w)/scale
    tol = 1e-6*max(abs(w[0]), abs(w[-1]))
    return dict(n_neg=int(np.sum(w < -tol)), n_zero=int(np.sum(np.abs(w) <= tol)), min=w[0], small_pos=(w[w > tol][0] if np.any(w > tol) else np.nan), max=w[-1], w=w)
