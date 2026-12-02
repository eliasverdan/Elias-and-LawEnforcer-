# Depth audit library: RG-improved one-loop effective potential on the 128-dim scalar space of the
# Pati-Salam LR model, built on the audit's independent engine in ..\rg (imported read-only).
#
# Conventions (same as ..\rg):  x in R^128, canonical kinetic terms (sum Tr H^dag H = |x|^2/2),
#   t = ln(mu/m_R),  V4(x; t) = sum_k c_k(t) I_k(x)  (37 invariants; c_k true MS-bar running couplings),
#   fixed-order one loop along unit n:  V(phi n; mu) = phi^4 [ V4(n;mu) + A(n;mu) + B(n;mu) ln(phi^2/mu^2) ],
#   A = (1/64pi^2) sum_i s_i m_i^4 (ln|m_i^2| - k_i),  B = (1/64pi^2) sum_i s_i m_i^4   (masses at unit norm),
#   s = +1 real scalars (k=3/2), +3 vectors (k=5/6), -2 Weyl fermions (k=3/2); Landau gauge.
#   RG-improved: mu = c*phi:  V_RG(phi n) = phi^4 W_c(n; t),  W_c = V4 + A - B ln c^2,  t = ln(c phi/m_R).
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
RG = os.path.normpath(os.path.join(HERE, '..', 'rg'))
if RG not in sys.path: sys.path.insert(0, RG)
_cwd = os.getcwd(); os.chdir(RG)
import model as m
import rge
import scanlib
os.chdir(_cwd)
from scipy.integrate import solve_ivp
from rge import MR, K, pattern, unit, is_D5, fmt_desc, describe, dirvec, delta_from
from fastv import FastV

K64 = 64*np.pi**2
NX = 128
THS = np.array(m.THETAS)                       # (21,128,128) antisymmetric
GRP = np.array(m.GROUPS)
IS4 = (GRP == '4')
E128 = np.eye(NX)
# fermion Yukawa tensors per family block (16x16): M_i = f_i * A(x) + delta_{i3} y * B(x)
_YA = np.zeros((NX, 16, 16), complex); _YB = np.zeros((NX, 16, 16), complex)
for _i in range(NX):
    _a, _b = m.MF_blocks(E128[_i]); _YA[_i] = _a; _YB[_i] = _b

# ------------------------------------------------------------------ flow
class Flow:
    """couplings u=(g4,g2,f1,f2,f3,y)(t) from m_R; quartics c(t) from the norm-only start at t_b, run DOWN to t_lo
    and UP to t_b+up (each stopped where max|c| reaches cmax)."""
    def __init__(self, Lb, lamN, f0, t_lo=-4.0, up=np.log(6.6), rtol=1e-9, cmax=1e3, g4=rge.G4_0, g2=rge.G2_0, y=rge.Y_0):
        self.Lb, self.lamN, self.f0 = Lb, lamN, np.array(f0, float)
        self.tb = np.log(Lb/MR)
        u0 = np.array([g4, g2, *f0, y], float)
        def rhs_u(t, u):
            g4, g2, f, y = u[0], u[1], u[2:5], u[5]
            bf, by = rge.yuk_rhs(g4, g2, f, y)
            return np.array([-rge.BG['4']*g4**3, -rge.BG['R']*g2**3, *bf, by])/K
        ev = lambda t, u: 10.0-np.max(np.abs(u)); ev.terminal = True
        self.su = solve_ivp(rhs_u, [0, self.tb+up+0.05], u0, dense_output=True, rtol=1e-10, atol=1e-13, events=ev)
        self.t_utop = self.su.t[-1]
        self.su_dn = solve_ivp(rhs_u, [0, min(t_lo, -0.01)-0.05], u0, dense_output=True, rtol=1e-10, atol=1e-13)
        self.c0 = lamN*rge.cN
        blow = lambda t, c: cmax-np.max(np.abs(c)); blow.terminal = True
        self.sd = solve_ivp(self.rhs_c, [self.tb, t_lo], self.c0, dense_output=True, rtol=rtol, atol=1e-13, events=blow, method='DOP853')
        self.t_bot = self.sd.t[-1]
        self.sup = solve_ivp(self.rhs_c, [self.tb, min(self.tb+up, self.t_utop-0.05)], self.c0, dense_output=True, rtol=rtol, atol=1e-13, events=blow, method='DOP853')
        self.t_top = self.sup.t[-1]
    def u(self, t):
        return self.su.sol(t) if t >= 0 else self.su_dn.sol(t)
    def rhs_c(self, t, c):
        u = self.u(t)
        return rge.beta_c(c, u[0], u[1], u[1], u[2:5], u[5])/K
    def c(self, t):
        return self.sd.sol(t) if t <= self.tb else self.sup.sol(t)

# ------------------------------------------------------------------ one-loop pieces at a field point
def hess_fast(F, gE, x):
    """exact Hessian of the quartic at x using a prepared FastV F and gE = grad F(e_i)."""
    xp = np.vstack([x+E128, x-E128])
    _, g = F(xp)
    H = ((g[:NX]-g[NX:])/2-gE).T
    return 0.5*(H+H.T)

class Pot:
    """one-loop objects at fixed couplings (c, u)."""
    def __init__(self, c, u):
        self.c = np.array(c); self.u = np.array(u)
        self.F = FastV(rge.basis, self.c)
        _, self.gE = self.F(E128)
        self.gvec = np.where(IS4, u[0], u[1])
        self.f = self.u[2:5]; self.y = self.u[5]
    def V4(self, x):
        return self.F(np.atleast_2d(x), grad=False)
    def spectra(self, x):
        H = hess_fast(self.F, self.gE, x)
        wS, US = np.linalg.eigh(H)
        Vm = self.gvec[:, None]*(THS @ x)                 # (21,128)
        wV, UV = np.linalg.eigh(Vm @ Vm.T)
        A0 = np.tensordot(x, _YA, axes=(0, 0)); B0 = np.tensordot(x, _YB, axes=(0, 0))
        Ms = [self.f[i]*A0 + (self.y*B0 if i == 2 else 0) for i in range(3)]
        fe = [np.linalg.eigh(M @ M.conj().T) for M in Ms]
        return dict(H=H, wS=wS, US=US, Vm=Vm, wV=wV, UV=UV, Ms=Ms, fe=fe)
    def ABV(self, x, sp=None):
        """x unit. returns V4, A, B, (BS,BV,BF), max vector mass^2, n massless vectors."""
        sp = self.spectra(x) if sp is None else sp
        wF = np.concatenate([e[0] for e in sp['fe']])
        def part(w, k):
            w = w[np.abs(w) > 1e-13]
            return np.sum(w**2*(np.log(np.abs(w))-k))
        A = (part(sp['wS'], 1.5)+3*part(sp['wV'], 5/6)-2*part(wF, 1.5))/K64
        BS = np.sum(sp['wS']**2)/K64; BV = 3*np.sum(sp['wV']**2)/K64; BF = -2*np.sum(wF**2)/K64
        v = float(self.V4(x)[0])
        return v, A, BS+BV+BF, (BS, BV, BF), sp['wV'][-1], int(np.sum(sp['wV'] < 1e-10*max(sp['wV'][-1], 1e-300)))
    def W_grad(self, x, L=0.0, grad=True):
        """F(x) = V4(x) + sum_i s_i m_i^4(x)(ln|m_i^2(x)| - k_i - L)/64pi^2 for arbitrary x (not nec. unit), and its
        full gradient in R^128.  On the unit sphere F = W_c with L = ln c^2."""
        sp = self.spectra(x)
        v, g4 = self.F(x); v = v[0]; g4 = g4[0]
        def h(w, k):
            aw = np.maximum(np.abs(w), 1e-300)
            return w**2*(np.log(aw)-k-L)
        def hp(w, k):
            aw = np.maximum(np.abs(w), 1e-300)
            return 2*w*(np.log(aw)-k-L)+w
        wF = [e[0] for e in sp['fe']]
        val = v+(np.sum(h(sp['wS'], 1.5))+3*np.sum(h(sp['wV'], 5/6))-2*sum(np.sum(h(w, 1.5)) for w in wF))/K64
        if not grad: return val
        # scalars: sum_a h'(w_a) T(x,u_a,u_a,.) with T(x,u,u,.) = g(x+u)+g(x-u)-2g(x)
        hS = hp(sp['wS'], 1.5)
        U = sp['US'].T                                     # rows = eigenvectors
        _, gp = self.F(np.vstack([x+U, x-U]))
        TS = gp[:NX]+gp[NX:]-2*g4
        gS = hS @ TS
        # vectors: 2 sum_A theta_A^T (g_A Y_A),  Y = G V,  G = h'(M^2)
        G = (sp['UV']*hp(sp['wV'], 5/6)) @ sp['UV'].T
        Y = (G @ sp['Vm'])*self.gvec[:, None]
        gV = 2*np.einsum('aji,aj->i', THS, Y)
        # fermions
        gF = np.zeros(NX)
        for i in range(3):
            w, Uf = sp['fe'][i]
            if self.f[i] == 0 and not (i == 2 and self.y != 0): continue
            Gf = (Uf*hp(w, 1.5)) @ Uf.conj().T
            MG = sp['Ms'][i].conj().T @ Gf                 # M^dag G
            gF += self.f[i]*2*np.real(np.einsum('ba,mab->m', MG, _YA))
            if i == 2: gF += self.y*2*np.real(np.einsum('ba,mab->m', MG, _YB))
        return val, g4+(gS+3*gV-2*gF)/K64

def classify(x, u=None):
    """gauge-invariant description: norm fractions, singular values, Takagi/colour rank, unbroken generators."""
    x = unit(x); d = describe(x)
    HR, HL, Ph = m.fields(x)
    out = dict(frac=tuple(np.round(d['frac'], 4)))
    def crank(H):
        # colour rank: rank of the 4 x (2*4*2) flattening on the first colour index
        s = np.linalg.svd(H.reshape(4, -1), compute_uv=False); return int(np.sum(s > 1e-3*max(s[0], 1e-300))), s
    def srank(H):
        s = np.linalg.svd(np.transpose(H, (1, 0, 2, 3)).reshape(2, -1), compute_uv=False); return int(np.sum(s > 1e-3*max(s[0], 1e-300))), s
    for nm, H, sv in [('R', HR, d['svR']), ('L', HL, d['svL'])]:
        if np.sum(np.abs(H)**2) > 1e-8:
            out['takagi_'+nm] = int(np.sum(sv > 1e-3*sv[0])); out['sv_'+nm] = np.round(sv, 4)
            out['crank_'+nm] = crank(H)[0]; out['srank_'+nm] = srank(H)[0]
    if d['frac'][2] > 1e-8: out['sv_Phi'] = np.round(d['svP'], 4)
    g4, g2 = (u[0], u[1]) if u is not None else (rge.G4_0, rge.G2_0)
    wV = rge.vec_masses(x, g4, g2)
    out['n_unbroken'] = int(np.sum(wV < 1e-9*wV[-1])); out['mV2'] = np.round(wV[wV > 1e-9*wV[-1]], 5)
    out['D5'] = bool(is_D5(x))
    return out
def cls_str(x, u=None):
    c = classify(x, u)
    s = "frac(R,L,Phi)=%s" % (c['frac'],)
    for nm in 'RL':
        if 'takagi_'+nm in c:
            s += " | %s: Takagi rank %d, colour rank %d, SU(2) rank %d, sv=%s" % (nm, c['takagi_'+nm], c['crank_'+nm], c['srank_'+nm], c['sv_'+nm][:c['takagi_'+nm]])
    if 'sv_Phi' in c: s += " | Phi sv=%s" % c['sv_Phi']
    s += " | unbroken gens %d%s" % (c['n_unbroken'], ' [D5 orbit]' if c['D5'] else '')
    return s

# ------------------------------------------------------------------ sphere optimisation of W_c at fixed scale
from scipy.optimize import minimize
def min_sphere(P, x0, L=0.0, maxiter=300, gtol=1e-9):
    def fg(yv):
        r = np.linalg.norm(yv); x = yv/r
        v, g = P.W_grad(x, L)
        gt = g-(g @ x)*x
        return v, gt/r
    r = minimize(fg, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=maxiter, gtol=gtol, ftol=1e-15))
    x = unit(r.x)
    v, g = P.W_grad(x, L)
    return v, x, np.linalg.norm(g-(g @ x)*x), r.nit

def base_library():
    """pruned copy of the audit's ~60-direction library (scanlib.DIRS) plus a few named extras."""
    d = dict(scanlib.DIRS)
    I2 = rge.I2; ll = rge.ll; qq = rge.qq; P_up = rge.P_up; P_dn = rge.P_dn; S_x = rge.S_x
    d['R=L colour-identity x up'] = dirvec(HR=delta_from(np.eye(4), P_up), HL=delta_from(np.eye(4), P_up))
    d['R=L colour-identity x sigma_x'] = dirvec(HR=delta_from(np.eye(4), S_x), HL=delta_from(np.eye(4), S_x))
    d['R colour-rank2 x identity'] = dirvec(HR=delta_from(ll+qq, I2))
    d['R colour-rank3 x identity'] = dirvec(HR=delta_from(np.eye(4)-ll, I2))
    d['R colour-rank3 x up'] = dirvec(HR=delta_from(np.eye(4)-ll, P_up))
    d['R colour-rank2 x up + L same'] = dirvec(HR=delta_from(ll+qq, P_up), HL=delta_from(ll+qq, P_up))
    d['R max-rank + Phi identity'] = dirvec(HR=delta_from(np.eye(4), I2), Phi=np.eye(2))
    d['R=L max-rank + Phi identity'] = dirvec(HR=delta_from(np.eye(4), I2), HL=delta_from(np.eye(4), I2), Phi=np.eye(2))
    d['R colour-rank1 x identity + Phi identity'] = dirvec(HR=delta_from(ll, I2), Phi=np.eye(2))
    return d

# ------------------------------------------------------------------ fast potential via the sparse quartic tensor (qbuild.py)
import scipy.sparse as _sp
_QD = None
def _load_q():
    global _QD
    if _QD is None:
        z = np.load(os.path.join(HERE, 'qdata.npz'))
        rows = z['rows']; indptr = np.concatenate([[0], np.cumsum(np.bincount(rows, minlength=NX*NX))])
        _QD = dict(cols=z['cols'], indptr=indptr, D=z['D'], Qb=z['Qb'])
    return _QD
def sub_coords(c):
    q = _load_q(); a = q['Qb'].T @ c
    res = np.linalg.norm(c-q['Qb'] @ a)/max(np.linalg.norm(c), 1e-300)
    if res > 1e-8: raise ValueError('coupling vector outside the reachable subspace: %.2e' % res)
    return a
def safe_eigh(H):
    try:
        return np.linalg.eigh(H)
    except np.linalg.LinAlgError:
        import scipy.linalg as _sl
        try:
            return _sl.eigh(H, driver='evr')
        except Exception:
            return _sl.eigh(H+1e-17*np.diag(np.arange(1, len(H)+1)), driver='ev')
class QPot(Pot):
    """same interface as Pot, but Hessian / gradients from the sparse tensor Q(c) = (1/2) d^4 V4."""
    def __init__(self, c, u):
        q = _load_q()
        self.c = np.array(c); self.u = np.array(u)
        a = sub_coords(self.c)
        self.Q = _sp.csr_matrix((q['D'] @ a, q['cols'], q['indptr']), shape=(NX*NX, NX*NX))
        self.gvec = np.where(IS4, u[0], u[1])
        self.f = self.u[2:5]; self.y = self.u[5]
    def hess(self, x):
        return (self.Q @ np.outer(x, x).ravel()).reshape(NX, NX)
    def V4(self, x):
        x = np.atleast_2d(x)
        return np.array([xx @ self.hess(xx) @ xx/12 for xx in x])
    def spectra(self, x):
        H = self.hess(x)
        wS, US = safe_eigh(H)
        Vm = self.gvec[:, None]*(THS @ x)
        wV, UV = np.linalg.eigh(Vm @ Vm.T)
        A0 = np.tensordot(x, _YA, axes=(0, 0)); B0 = np.tensordot(x, _YB, axes=(0, 0))
        Ms = [self.f[i]*A0 + (self.y*B0 if i == 2 else 0) for i in range(3)]
        fe = [np.linalg.eigh(M @ M.conj().T) for M in Ms]
        return dict(H=H, wS=wS, US=US, Vm=Vm, wV=wV, UV=UV, Ms=Ms, fe=fe)
    def ABV(self, x, sp=None):
        sp = self.spectra(x) if sp is None else sp
        wF = np.concatenate([e[0] for e in sp['fe']])
        def part(w, k):
            w = w[np.abs(w) > 1e-13]
            return np.sum(w**2*(np.log(np.abs(w))-k))
        A = (part(sp['wS'], 1.5)+3*part(sp['wV'], 5/6)-2*part(wF, 1.5))/K64
        BS = np.sum(sp['wS']**2)/K64; BV = 3*np.sum(sp['wV']**2)/K64; BF = -2*np.sum(wF**2)/K64
        v = float(x @ sp['H'] @ x/12)
        return v, A, BS+BV+BF, (BS, BV, BF), sp['wV'][-1], int(np.sum(sp['wV'] < 1e-10*max(sp['wV'][-1], 1e-300)))
    def W_grad(self, x, L=0.0, grad=True, parts=False):
        sp = self.spectra(x)
        Hx = sp['H'] @ x
        v = x @ Hx/12; g4 = Hx/3
        def h(w, k):
            aw = np.maximum(np.abs(w), 1e-300)
            return w**2*(np.log(aw)-k-L)
        def hp(w, k):
            aw = np.maximum(np.abs(w), 1e-300)
            return 2*w*(np.log(aw)-k-L)+w
        wF = [e[0] for e in sp['fe']]
        val = v+(np.sum(h(sp['wS'], 1.5))+3*np.sum(h(sp['wV'], 5/6))-2*sum(np.sum(h(w, 1.5)) for w in wF))/K64
        if not grad: return val
        G = (sp['US']*hp(sp['wS'], 1.5)) @ sp['US'].T
        Km = (self.Q @ G.ravel()).reshape(NX, NX)
        gS = 2*Km @ x
        Gv = (sp['UV']*hp(sp['wV'], 5/6)) @ sp['UV'].T
        Y = (Gv @ sp['Vm'])*self.gvec[:, None]
        gV = 2*np.einsum('aji,aj->i', THS, Y)
        gF = np.zeros(NX)
        for i in range(3):
            w, Uf = sp['fe'][i]
            if self.f[i] == 0 and not (i == 2 and self.y != 0): continue
            Gf = (Uf*hp(w, 1.5)) @ Uf.conj().T
            MG = sp['Ms'][i].conj().T @ Gf
            gF += self.f[i]*2*np.real(np.einsum('ba,mab->m', MG, _YA))
            if i == 2: gF += self.y*2*np.real(np.einsum('ba,mab->m', MG, _YB))
        return val, g4+(gS+3*gV-2*gF)/K64
