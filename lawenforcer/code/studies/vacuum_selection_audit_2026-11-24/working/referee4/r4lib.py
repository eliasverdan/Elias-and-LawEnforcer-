# Referee 4: independent implementation of the one-loop / RG-improved potential.
# Imported from the rg engine (validated separately): model (generators, Yukawa matrices), rge.beta_c / yuk_rhs / BG / cN
# (the couplings' running) and FastV (tree quartic and its gradient).
# Written here: flow integration (down and up), loop functions, V_RG evaluated at the actual field point (no unit-norm
# rescaling, no A/B decomposition), its analytic gradient, and Hessians by central differences.
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
RG = os.path.normpath(os.path.join(HERE, '..', 'rg'))
sys.dont_write_bytecode = True
if RG not in sys.path: sys.path.insert(0, RG)
_cwd = os.getcwd(); os.chdir(RG)
import model as m
import rge
from fastv import FastV
os.chdir(_cwd)
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

NX = 128
MR = rge.MR
K16 = 16*np.pi**2
K64 = 64*np.pi**2
TH = np.array(m.THETAS)                      # (21,128,128)
IS4 = np.array([g == '4' for g in m.GROUPS])
E = np.eye(NX)
# Yukawa tensors: M(x) = sum_k x_k Y_k  (48x48), built from model.MF at unit couplings
def _ytens():
    YA = np.zeros((NX, 16, 16), complex); YB = np.zeros((NX, 16, 16), complex)
    for k in range(NX):
        a, b = m.MF_blocks(E[k]); YA[k] = a; YB[k] = b
    return YA, YB
YA, YB = _ytens()

class Flow:
    def __init__(self, Lb, lamN, f0, t_lo=-3.0, up=np.log(8.0)):
        self.Lb, self.lamN = Lb, lamN
        self.tb = np.log(Lb/MR)
        u0 = np.array([rge.G4_0, rge.G2_0, *f0, rge.Y_0], float)
        def ru(t, u):
            bf, by = rge.yuk_rhs(u[0], u[1], u[2:5], u[5])
            return np.array([-rge.BG['4']*u[0]**3, -rge.BG['R']*u[1]**3, *bf, by])/K16
        self.su_up = solve_ivp(ru, [0, self.tb+up+0.1], u0, dense_output=True, rtol=1e-11, atol=1e-14, method='DOP853')
        self.su_dn = solve_ivp(ru, [0, min(t_lo, -0.1)-0.1], u0, dense_output=True, rtol=1e-11, atol=1e-14, method='DOP853')
        c0 = lamN*rge.cN
        rc = lambda t, c: rge.beta_c(c, *(lambda u: (u[0], u[1], u[1], u[2:5], u[5]))(self.u(t)))/K16
        blow = lambda t, c: 1e3-np.max(np.abs(c)); blow.terminal = True
        self.sc_dn = solve_ivp(rc, [self.tb, t_lo], c0, dense_output=True, rtol=1e-10, atol=1e-14, method='DOP853', events=blow)
        self.sc_up = solve_ivp(rc, [self.tb, self.tb+up], c0, dense_output=True, rtol=1e-10, atol=1e-14, method='DOP853', events=blow)
        self.t_bot = self.sc_dn.t[-1]; self.t_top = self.sc_up.t[-1]
    def u(self, t): return self.su_up.sol(t) if t >= 0 else self.su_dn.sol(t)
    def c(self, t): return self.sc_dn.sol(t) if t <= self.tb else self.sc_up.sol(t)

class Point:
    """everything at fixed couplings (c,u): tree quartic, mass matrices, one-loop function with explicit mu."""
    def __init__(self, c, u, parts=(1, 1, 1)):
        self.c = np.array(c); self.u = np.array(u)
        self.F = FastV(rge.basis, self.c)
        _, self.gE = self.F(E)
        self.gv = np.where(IS4, u[0], u[1])
        self.f = self.u[2:5]; self.y = self.u[5]
        self.parts = parts          # switches (scalar, vector, fermion) loops
    def tree(self, x):
        v, g = self.F(x[None, :]); return v[0], g[0]
    def scal_hess(self, x):
        # exact for a quartic: g(x+e)-g(x-e) = 2 H e + 2 g(e)
        _, g = self.F(np.vstack([x+E, x-E]))
        H = ((g[:NX]-g[NX:])/2-self.gE).T
        return 0.5*(H+H.T)
    def masses(self, x):
        H = self.scal_hess(x); wS, US = np.linalg.eigh(H)
        V = self.gv[:, None]*(TH @ x); wV, UV = np.linalg.eigh(V @ V.T)
        A0 = np.tensordot(x, YA, axes=(0, 0)); B0 = np.tensordot(x, YB, axes=(0, 0))
        Ms = [self.f[i]*A0+(self.y*B0 if i == 2 else 0) for i in range(3)]
        fe = [np.linalg.eigh(M @ M.conj().T) for M in Ms]
        return dict(wS=wS, US=US, V=V, wV=wV, UV=UV, Ms=Ms, fe=fe)
    @staticmethod
    def _f(w, k, lmu2):
        aw = np.maximum(np.abs(w), 1e-300)
        return w*w*(np.log(aw)-lmu2-k)
    @staticmethod
    def _fp(w, k, lmu2):
        aw = np.maximum(np.abs(w), 1e-300)
        return 2*w*(np.log(aw)-lmu2-k)+w
    def val(self, x, lmu2, ms=None, detail=False):
        """V4(x) + (1/64pi^2) sum s m^4 (ln|m^2| - ln mu^2 - k)"""
        ms = self.masses(x) if ms is None else ms
        v4 = self.F(x[None, :], grad=False)[0]
        pS, pV, pF = self.parts
        lS = np.sum(self._f(ms['wS'], 1.5, lmu2))/K64
        lV = 3*np.sum(self._f(ms['wV'], 5/6, lmu2))/K64
        lF = -2*sum(np.sum(self._f(e[0], 1.5, lmu2)) for e in ms['fe'])/K64
        tot = v4+pS*lS+pV*lV+pF*lF
        if detail:
            B = (pS*np.sum(ms['wS']**2)+3*pV*np.sum(ms['wV']**2)-2*pF*sum(np.sum(e[0]**2) for e in ms['fe']))/K64
            return tot, dict(v4=v4, lS=lS, lV=lV, lF=lF, B=B)
        return tot
    def val_grad(self, x, lmu2):
        """value and gradient with respect to x at FIXED couplings and FIXED mu."""
        ms = self.masses(x)
        v4, g4 = self.tree(x)
        pS, pV, pF = self.parts
        val = self.val(x, lmu2, ms)
        g = g4.copy()
        if pS:
            U = ms['US'].T
            _, gp = self.F(np.vstack([x+U, x-U]))
            T = gp[:NX]+gp[NX:]-2*g4                      # T[a,k] = d^3V(x, u_a, u_a, e_k) = d m_a^2 / d x_k
            g += pS*(self._fp(ms['wS'], 1.5, lmu2) @ T)/K64
        if pV:
            Fm = (ms['UV']*self._fp(ms['wV'], 5/6, lmu2)) @ ms['UV'].T
            Y = (Fm @ ms['V'])*self.gv[:, None]           # (21,128)
            g += pV*3*2*np.einsum('aik,ai->k', TH, Y)/K64
        if pF:
            gF = np.zeros(NX)
            for i in range(3):
                w, Uf = ms['fe'][i]
                if not np.any(ms['Ms'][i]): continue
                Fm = (Uf*self._fp(w, 1.5, lmu2)) @ Uf.conj().T
                MG = ms['Ms'][i].conj().T @ Fm
                gF += self.f[i]*2*np.real(np.einsum('ba,kab->k', MG, YA))
                if i == 2: gF += self.y*2*np.real(np.einsum('ba,kab->k', MG, YB))
            g += pF*(-2)*gF/K64
        return val, g

class VRG:
    """V_RG(x) = V_1loop(x; couplings at mu, mu = c*|x|), x in units of Lambda_b.  fixed_t: fixed-order potential with
    couplings and mu frozen at t = fixed_t (mu = exp(fixed_t - tb) Lambda_b)."""
    def __init__(self, fl, c=1.0, parts=(1, 1, 1), fixed_t=None):
        self.fl, self.cs, self.parts, self.fixed_t = fl, c, parts, fixed_t
        self._cache = {}
    def t_of(self, r): return self.fl.tb+np.log(self.cs*r)
    def P(self, t):
        key = round(float(t), 12)
        if key not in self._cache:
            if len(self._cache) > 40: self._cache.clear()
            self._cache[key] = Point(self.fl.c(t), self.fl.u(t), self.parts)
        return self._cache[key]
    def U(self, x, t):
        return self.P(t).val(x, 2*(t-self.fl.tb))
    def val(self, x):
        t = self.fixed_t if self.fixed_t is not None else self.t_of(np.linalg.norm(x))
        return self.U(x, t)
    def grad(self, x, dt=2e-4):
        r = np.linalg.norm(x)
        if self.fixed_t is not None:
            return self.P(self.fixed_t).val_grad(x, 2*(self.fixed_t-self.fl.tb))
        t = self.t_of(r)
        v, g = self.P(t).val_grad(x, 2*(t-self.fl.tb))
        Ut = (Point(self.fl.c(t+dt), self.fl.u(t+dt), self.parts).val(x, 2*(t+dt-self.fl.tb))
              - Point(self.fl.c(t-dt), self.fl.u(t-dt), self.parts).val(x, 2*(t-dt-self.fl.tb)))/(2*dt)
        return v, g+Ut*x/r**2
    def hessian(self, x, h=2e-4, log=None):
        r = np.linalg.norm(x); H = np.zeros((NX, NX))
        for i in range(NX):
            e = np.zeros(NX); e[i] = h*r
            H[:, i] = (self.grad(x+e)[1]-self.grad(x-e)[1])/(2*h*r)
            if log is not None and i % 32 == 31: log('      hessian column %d' % (i+1))
        return 0.5*(H+H.T), np.max(np.abs(H-H.T))
    def radial_min(self, n, r_lo, r_hi, ng=60, need_neg=True):
        rs = np.exp(np.linspace(np.log(r_lo), np.log(r_hi), ng)); v = np.array([self.val(r*n) for r in rs])
        loc = [i for i in range(1, ng-1) if v[i] < v[i-1] and v[i] <= v[i+1] and (v[i] < 0 or not need_neg)]
        out = []
        for i in loc:
            res = minimize_scalar(lambda s: self.val(np.exp(s)*n), bracket=(np.log(rs[i-1]), np.log(rs[i]), np.log(rs[i+1])), tol=1e-11)
            out.append((np.exp(res.x), res.fun))
        return out, rs, v

def unit(x): return x/np.linalg.norm(x)
def summarize(w, r2, rel=1e-6):
    w = np.sort(w)/r2; tol = rel*max(abs(w[0]), abs(w[-1]))
    neg = w[w < -tol]; zero = w[np.abs(w) <= tol]; pos = w[w > tol]
    return dict(n_neg=len(neg), n_zero=len(zero), neg=neg, zero=zero, min_pos=(pos[0] if len(pos) else np.nan), max=w[-1], w=w)
def vec_masses(x, u):
    gv = np.where(IS4, u[0], u[1]); V = gv[:, None]*(TH @ x)
    return np.linalg.eigvalsh(V @ V.T)

# named directions (built with the engine's field <-> coordinate map)
I2 = np.eye(2); P_up = np.diag([1.0, 0]); P_dn = np.diag([0, 1.0]); S_x = np.array([[0, 1.0], [1, 0]])
def ec(k): v = np.zeros(4); v[k] = 1; return v
ll = np.outer(ec(3), ec(3)); qq = np.outer(ec(0), ec(0))
dv = rge.dirvec; df = rge.delta_from
DIRS = {
    'D5': dv(HR=df(ll, P_up)),
    'R colour-rank1 x identity': dv(HR=df(ll, I2)),
    'R=L rank one (same vector)': dv(HR=df(ll, P_up), HL=df(ll, P_up)),
    'R maximal rank (colour-id x id)': dv(HR=df(np.eye(4), I2)),
    'R=L maximal rank': dv(HR=df(np.eye(4), I2), HL=df(np.eye(4), I2)),
    'R colour-id x up': dv(HR=df(np.eye(4), P_up)),
    'Phi unitary (identity)': dv(Phi=np.eye(2)),
    'Phi diag(1,0)': dv(Phi=np.diag([1.0, 0])),
}
