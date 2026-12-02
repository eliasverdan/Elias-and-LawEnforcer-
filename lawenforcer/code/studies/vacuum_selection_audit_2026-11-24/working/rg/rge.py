# RG engine on the 37-invariant basis + Gildener-Weinberg analysis tools.
import numpy as np, pickle
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize
import model as m

K = 16*np.pi**2
MR = 4.518e13
G4_0, G2_0, Y_0 = 0.568090, 0.540755, 0.458480

basis = [m.Inv(*a) for a in pickle.load(open('basis37.pkl', 'rb'))]
NB = len(basis)
ED = dict(np.load('engine_data.npz'))
YB = dict(np.load('yukawa_beta.npz'))
A3 = ED['A3']; cN = ED['cN']
# clean tiny numerical noise
A3[np.abs(A3) < 1e-9] = 0
# gauge beta coefficients computed from the generators: 16pi^2 dg/dt = -b g^3
def gauge_b():
    out = {}
    for g, CA in [('4', 4.0), ('L', 2.0), ('R', 2.0)]:
        k = m.GROUPS.index(g)
        TS = -np.trace(m.THETAS[k] @ m.THETAS[k])            # sum over real scalars
        TFm = np.real(np.trace(m.TF[k] @ m.TF[k]))           # sum over Weyl
        out[g] = 11/3*CA - 2/3*TFm - 1/6*TS
    return out
BG = gauge_b()

def yuk_rhs(g4, g2, f, y):
    cf, cy = YB['cf'], YB['cy']
    sf = np.sum(f**2)
    bf = f*(cf[0]*f**2 + cf[1]*sf + cf[2]*y**2*np.array([0, 0, 1.0]) + cf[3]*g4**2 + cf[4]*g2**2)
    by = y*(cy[0]*y**2 + cy[1]*f[2]**2 + cy[2]*sf + cy[3]*g4**2 + cy[4]*g2**2)
    return bf, by

def pattern(name, fmax):
    return {'S': np.array([0, 0, fmax]), 'H': np.array([fmax/100, fmax/10, fmax]), 'D': np.array([fmax]*3)}[name]*1.0

class Run:
    """t = ln(mu/m_R).  couplings vector u = (g4, g2, f1, f2, f3, y)."""
    def __init__(self, Lb, lamN, f0, g4=G4_0, g2=G2_0, y=Y_0, extra=None, tmin=None, c_start=None, rtol=1e-9, shift=0.0):
        self.Lb, self.lamN = Lb, lamN
        self.tb = np.log(Lb/MR)
        u0 = np.array([g4, g2, *f0, y], float)
        def rhs_u(t, u):
            g4, g2, f, y = u[0], u[1], u[2:5], u[5]
            bf, by = yuk_rhs(g4, g2, f, y)
            return np.array([-BG['4']*g4**3, -BG['R']*g2**3, *bf, by])/K
        tlo = min(0.0, tmin if tmin is not None else 0.0)
        self.ok = True
        ev = lambda t, u: 10.0-np.max(np.abs(u)); ev.terminal = True
        self.shift = shift
        su = solve_ivp(rhs_u, [0, self.tb+max(shift, 0.0)], u0, dense_output=True, rtol=1e-10, atol=1e-13, events=ev)
        if su.status != 0: self.ok = False; self.fail = 'Yukawa/gauge Landau pole below Lambda_b at t=%.2f' % su.t[-1]; return
        self.su = su
        self.su_dn = None
        if tlo+min(shift, 0.0) < 0:
            self.su_dn = solve_ivp(rhs_u, [0, tlo+min(shift, 0.0)], u0, dense_output=True, rtol=1e-10, atol=1e-13)
        self.tlo = tlo
        c0 = lamN*cN if c_start is None else np.array(c_start, float)
        if extra is not None: c0 = c0+extra
        self.c0 = c0
        blow = lambda t, c: 1e3-np.max(np.abs(c)); blow.terminal = True
        self.sc = solve_ivp(self.rhs_c, [self.tb, tlo], c0, dense_output=True, rtol=rtol, atol=1e-13, events=blow, method='DOP853')
        self.tend = self.sc.t[-1]
    def u(self, t):
        if t >= 0: return self.su.sol(t)
        return self.su_dn.sol(t)
    def rhs_c(self, t, c):
        u = self.u(t+self.shift); g4, g2, f, y = u[0], u[1], u[2:5], u[5]
        return beta_c(c, g4, g2, g2, f, y)/K
    def c(self, t): return self.sc.sol(t)

def beta_c(c, g4, gL, gR, f, y):
    """16 pi^2 dc/dt"""
    g2 = {'4': g4**2, 'L': gL**2, 'R': gR**2}
    out = np.einsum('kmn,m,n->k', A3, c, c)
    out = out + (np.sum(f**2)*ED['Df'] + y**2*ED['Dy'] + g2['4']*ED['D4'] + g2['L']*ED['DL'] + g2['R']*ED['DR']) @ c
    for pr in ['44', 'LL', 'RR', '4L', '4R', 'LR']:
        out = out + 1.5*g2[pr[0]]*g2[pr[1]]*ED['G'+pr]
    out = out - np.sum(f**4)*ED['Y40'] - f[2]**2*y**2*ED['Y22'] - y**4*ED['Y04']
    return out

# ---------------- potential on field space ----------------
def ivals(x):
    x = np.atleast_2d(x)
    return np.array([I.val(x) for I in basis]).T        # (Z, NB)
def V_and_grad(c, x, active=None):
    x = np.atleast_2d(x)
    v = np.zeros(len(x)); g = np.zeros(x.shape)
    for k in (active if active is not None else range(NB)):
        if c[k] == 0: continue
        vk, gk = basis[k].valgrad(x)
        v += c[k]*vk; g += c[k]*gk
    return v, g
E128 = np.eye(m.NX)
from fastv import FastV
def hessian(c, x):
    """exact Hessian of the quartic at x (uses homogeneity: g(x+e)-g(x-e) = 2 H e + 2 g(e))."""
    F = FastV(basis, c)
    _, gE = F(E128)
    xp = np.vstack([x+E128, x-E128])
    _, g = F(xp)
    H = ((g[:m.NX]-g[m.NX:])/2-gE).T
    return 0.5*(H+H.T)
def unit(x): return x/np.linalg.norm(x)

# ---------------- named directions ----------------
def dirvec(HR=None, HL=None, Phi=None):
    z = np.zeros((4, 2, 4, 2), complex)
    x = m.coords(z if HR is None else HR, z if HL is None else HL, np.zeros((2, 2), complex) if Phi is None else Phi)
    return unit(x)
def delta_from(colour, su2):
    """H[a,i,b,j] = colour[a,b]*su2[i,j] (both symmetric)"""
    return np.einsum('ab,ij->aibj', np.asarray(colour, complex), np.asarray(su2, complex))
def e_c(k): v = np.zeros(4); v[k] = 1; return v
P_up = np.array([[1, 0], [0, 0.0]]); P_dn = np.array([[0, 0], [0, 1.0]]); S_x = np.array([[0, 1], [1, 0.0]]); I2 = np.eye(2)
ll = np.outer(e_c(3), e_c(3)); qq = np.outer(e_c(0), e_c(0))
def library():
    d = {}
    d['D5 (R rank-1)'] = dirvec(HR=delta_from(ll, P_up))
    d['D5-parity (L rank-1)'] = dirvec(HL=delta_from(ll, P_up))
    d['R colour-rank1 x su2 identity'] = dirvec(HR=delta_from(ll, I2))
    d['R colour-rank1 x su2 sigma_x'] = dirvec(HR=delta_from(ll, S_x))
    d['R colour-rank2 x up'] = dirvec(HR=delta_from(ll+qq, P_up))
    d['R colour-identity x up'] = dirvec(HR=delta_from(np.eye(4), P_up))
    d['R colour-identity x identity'] = dirvec(HR=delta_from(np.eye(4), I2))
    d['R colour-identity x sigma_x'] = dirvec(HR=delta_from(np.eye(4), S_x))
    d['R ll-up + qq-dn (Takagi rank 2)'] = dirvec(HR=delta_from(ll, P_up)+delta_from(qq, P_dn))
    d['R+L rank-1 same vector'] = dirvec(HR=delta_from(ll, P_up), HL=delta_from(ll, P_up))
    d['R+L rank-1 orth colour'] = dirvec(HR=delta_from(ll, P_up), HL=delta_from(qq, P_up))
    d['Phi diag(1,0)'] = dirvec(Phi=np.array([[1, 0], [0, 0.0]]))
    d['Phi identity'] = dirvec(Phi=np.eye(2))
    for nm, ph in [('diag(1,0)', np.array([[1, 0], [0, 0.0]])), ('diag(0,1)', np.array([[0, 0], [0, 1.0]])), ('identity', np.eye(2)/np.sqrt(2))]:
        d['D5 + Phi '+nm] = dirvec(HR=delta_from(ll, P_up), Phi=ph)
    d['R+L same + Phi identity'] = dirvec(HR=delta_from(ll, P_up), HL=delta_from(ll, P_up), Phi=np.eye(2))
    return d
LIB = library()
XD5 = LIB['D5 (R rank-1)']

def describe(x):
    """gauge-invariant fingerprint of a direction."""
    x = unit(x); HR, HL, Ph = m.fields(x)
    nR = 2*np.sum(np.abs(HR)**2); nL = 2*np.sum(np.abs(HL)**2); nP = 2*np.sum(np.abs(Ph)**2)
    sR = np.linalg.svd(HR.reshape(8, 8), compute_uv=False); sL = np.linalg.svd(HL.reshape(8, 8), compute_uv=False)
    sP = np.linalg.svd(Ph, compute_uv=False)
    return dict(frac=(nR, nL, nP), svR=sR, svL=sL, svP=sP)
def is_D5(x, tol=1e-3):
    d = describe(x)
    for fr, sv in [(d['frac'][0], d['svR']), (d['frac'][1], d['svL'])]:
        if fr > 1-tol and sv[1] < tol*sv[0]*10: return True
    return False
def fmt_desc(x):
    d = describe(x)
    return "norm frac (R,L,Phi)=(%.3f,%.3f,%.3f) svR=%s svL=%s svPhi=%s" % (*d['frac'], np.round(d['svR'][:4], 3), np.round(d['svL'][:4], 3), np.round(d['svP'], 3))

def vec_masses(x, g4, g2):
    gs = [g4]*15+[g2]*6
    V = np.array([g*(th @ x) for th, g in zip(m.THETAS, gs)])
    return np.linalg.eigvalsh(V @ V.T)

# ---------------- global search on the unit sphere ----------------
def batched_lbfgs(F, X0, iters=400, mem=10, gtol=1e-9):
    """minimise f(x)=V(x)/|x|^4 for a batch of starts; returns (f, X unit)."""
    def fg(X):
        r2 = np.sum(X*X, axis=1); v, g = F(X)
        return v/r2**2, g/r2[:, None]**2-(4*v/r2**3)[:, None]*X
    def fonly(X):
        r2 = np.sum(X*X, axis=1); return F(X, grad=False)/r2**2
    X = X0.copy(); Z, n = X.shape
    f, g = fg(X)
    S = []; Y = []; RHO = []
    active = np.ones(Z, bool)
    for it in range(iters):
        gn = np.linalg.norm(g, axis=1)
        active = gn > gtol*np.maximum(1.0, np.abs(f))*0 + gtol
        if not active.any(): break
        # two-loop
        q = g.copy(); al = []
        for s_, y_, r_ in zip(reversed(S), reversed(Y), reversed(RHO)):
            a_ = r_*np.sum(s_*q, axis=1); al.append(a_); q -= a_[:, None]*y_
        if S:
            sy = np.sum(S[-1]*Y[-1], axis=1); yy = np.sum(Y[-1]*Y[-1], axis=1)
            gam = np.where((sy > 0) & (yy > 0), sy/np.maximum(yy, 1e-300), 1.0)
        else:
            gam = 1.0/np.maximum(gn, 1e-300)*0.1
        q *= np.asarray(gam)[:, None] if np.ndim(gam) else gam
        for (s_, y_, r_), a_ in zip(zip(S, Y, RHO), reversed(al)):
            b_ = r_*np.sum(y_*q, axis=1); q += (a_-b_)[:, None]*s_
        d = -q
        dg = np.sum(d*g, axis=1)
        bad = dg >= -1e-14*gn*np.linalg.norm(d, axis=1)
        d[bad] = -g[bad]*(0.1/np.maximum(gn[bad], 1e-300))[:, None]; dg = np.sum(d*g, axis=1)
        # cap step length relative to |x|
        dn = np.linalg.norm(d, axis=1); xn = np.linalg.norm(X, axis=1)
        cap = np.minimum(1.0, 0.5*xn/np.maximum(dn, 1e-300))
        step = cap.copy()
        idx = np.where(active)[0]
        Xn = X.copy(); fn = f.copy(); gnew = g.copy()
        pend = idx
        Xt = X[pend]+step[pend, None]*d[pend]
        ft, gt = fg(Xt)
        ok = ft <= f[pend]+1e-4*step[pend]*dg[pend]
        Xn[pend[ok]] = Xt[ok]; fn[pend[ok]] = ft[ok]; gnew[pend[ok]] = gt[ok]
        pend = pend[~ok]
        for bt in range(25):
            if len(pend) == 0: break
            step[pend] *= 0.5 if bt < 6 else 0.1
            Xt = X[pend]+step[pend, None]*d[pend]
            ft = fonly(Xt)
            ok = ft <= f[pend]+1e-4*step[pend]*dg[pend]
            if ok.any():
                fo, go = fg(Xt[ok]); Xn[pend[ok]] = Xt[ok]; fn[pend[ok]] = fo; gnew[pend[ok]] = go
            pend = pend[~ok]
        s_ = Xn-X; y_ = gnew-g
        sy = np.sum(s_*y_, axis=1)
        good = sy > 1e-12*np.linalg.norm(s_, axis=1)*np.linalg.norm(y_, axis=1)
        r_ = np.where(good, 1.0/np.where(good, sy, 1.0), 0.0)
        s_[~good] = 0; y_[~good] = 0
        S.append(s_); Y.append(y_); RHO.append(r_)
        if len(S) > mem: S.pop(0); Y.pop(0); RHO.pop(0)
        X, f, g = Xn, fn, gnew
        # renormalise occasionally (f is scale invariant; gradients scale as 1/|x|) -> reset memory
        if it % 50 == 49:
            nr = np.linalg.norm(X, axis=1, keepdims=True); X = X/nr; g = g*nr; S = []; Y = []; RHO = []
    nr = np.linalg.norm(X, axis=1, keepdims=True)
    return f, X/nr, np.linalg.norm(g*nr, axis=1)
_FV = [None, None]
def minimise_from(c, x0, maxiter=600):
    if _FV[0] is None or not np.array_equal(_FV[0], c):
        _FV[0] = np.array(c); _FV[1] = FastV(basis, c)
    F = _FV[1]
    def fg(x):
        r2 = x @ x; v, g = F(x)
        v = v[0]; g = g[0]
        return v/r2**2, g/r2**2-4*v*x/r2**3
    r = minimize(fg, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=maxiter, gtol=1e-11, ftol=1e-16))
    return r.fun, unit(r.x)
def structured_starts(rng, n_each=6):
    S = []
    def rc(shape): return rng.normal(size=shape)+1j*rng.normal(size=shape)
    def rsym(n): a = rc((n, n)); return a+a.T
    def rvec(n): return rc(n)
    for _ in range(n_each):
        c1 = rvec(4); s1 = rvec(2)
        S.append(('rank-1 R', dirvec(HR=delta_from(np.outer(c1, c1), np.outer(s1, s1)))))
        S.append(('rank-1 L', dirvec(HL=delta_from(np.outer(c1, c1), np.outer(s1, s1)))))
        S.append(('colour-rank1 x invertible su2 (R)', dirvec(HR=delta_from(np.outer(c1, c1), rsym(2)))))
        S.append(('generic colour x rank1 su2 (R)', dirvec(HR=delta_from(rsym(4), np.outer(s1, s1)))))
        # higher Takagi rank: sum of k rank-one terms
        for k in (2, 3, 4):
            H = sum(delta_from(np.outer(a, a), np.outer(b, b)) for a, b in [(rvec(4), rvec(2)) for _ in range(k)])
            S.append(('Takagi-rank-%d R' % k, dirvec(HR=H)))
        c2 = rvec(4); s2_ = rvec(2)
        HRr = delta_from(np.outer(c1, c1), np.outer(s1, s1)); HLr = delta_from(np.outer(c2, c2), np.outer(s2_, s2_))
        w = rng.uniform(0.2, 1.0)
        S.append(('R+L rank-1 mix', dirvec(HR=HRr, HL=w*HLr)))
        S.append(('R+L same colour mix', dirvec(HR=HRr, HL=w*delta_from(np.outer(c1, c1), np.outer(s2_, s2_)))))
        S.append(('pure Phi', dirvec(Phi=rc((2, 2)))))
        S.append(('Phi + rank-1 R', dirvec(HR=HRr/np.sqrt(np.sum(np.abs(HRr)**2)), Phi=rng.uniform(0.2, 1.5)*rc((2, 2))/2)))
        S.append(('Phi + R + L', dirvec(HR=HRr/np.sqrt(np.sum(np.abs(HRr)**2)), HL=HLr/np.sqrt(np.sum(np.abs(HLr)**2)), Phi=rc((2, 2))/2)))
        S.append(('Phi + generic R', dirvec(HR=delta_from(rsym(4), rsym(2)), Phi=rc((2, 2)))))
    return S
def global_search(c, n_random=60, n_each=5, seed=0, verbose=False, extra_starts=(), iters=400, polish=3):
    rng = np.random.default_rng(seed)
    starts = [('lib:'+k, v) for k, v in LIB.items()]+structured_starts(rng, n_each)
    starts += [('random', unit(rng.normal(size=m.NX))) for _ in range(n_random)]
    # random within blocks
    for _ in range(max(4, n_random//6)):
        x = np.zeros(m.NX); x[:60] = rng.normal(size=60); starts.append(('random R-only', unit(x)))
        x = np.zeros(m.NX); x[120:] = rng.normal(size=8); x[:60] = 0.3*rng.normal(size=60); starts.append(('random Phi+R', unit(x)))
    starts += list(extra_starts)
    X0 = np.array([unit(x0+0.02*rng.normal(size=m.NX)/np.sqrt(m.NX)) for nm, x0 in starts])
    res = []
    for i in range(len(starts)):
        v, x = minimise_from(c, X0[i])
        res.append((v, starts[i][0], x))
    res.sort(key=lambda r: r[0])
    # polish the best few with scipy
    for i in range(min(polish, len(res))):
        v, x = minimise_from(c, res[i][2], maxiter=2000)
        if v < res[i][0]: res[i] = (v, res[i][1], x)
    res.sort(key=lambda r: r[0])
    if verbose:
        for v, nm, x in res: print("   %-34s -> V=%.6e  %s" % (nm, v, fmt_desc(x)))
    return res

# ---------------- GW quantities ----------------
def GW(c, x, g4, g2, f, y):
    x = unit(x)
    H = hessian(c, x)
    wS = np.linalg.eigvalsh(H)
    wV = vec_masses(x, g4, g2)
    M = m.MF(x, f, y); wF = np.linalg.eigvalsh(M @ M.conj().T)
    B = (np.sum(wS**2)+3*np.sum(wV**2)-2*np.sum(wF**2))/(64*np.pi**2)
    def part(w, k):
        w = w[np.abs(w) > 1e-12]
        return np.sum(w**2*(np.log(np.abs(w))-k))
    A = (part(wS, 1.5)+3*part(wV, 5/6)-2*part(wF, 1.5))/(64*np.pi**2)
    # tangent Hessian
    Pt = np.eye(m.NX)-np.outer(x, x)
    v = (V_and_grad(c, x)[0])[0]
    Hs = Pt @ H @ Pt-4*v*Pt
    wt = np.sort(np.linalg.eigvalsh(Hs))
    return dict(B=B, A=A, V=v, hess_tangent=wt, wS=wS, wV=wV, wF=wF,
                BS=np.sum(wS**2)/(64*np.pi**2), BV=3*np.sum(wV**2)/(64*np.pi**2), BF=-2*np.sum(wF**2)/(64*np.pi**2))

def find_mustar(run, dirs=None, ngrid=400):
    """largest t<=tb at which min over the direction library of V hits zero. returns (t*, name)"""
    dirs = LIB if dirs is None else dirs
    names = list(dirs); IV = ivals(np.array([dirs[k] for k in names]))
    ts = np.linspace(run.tb, run.tend, ngrid)
    prev = None
    for i, t in enumerate(ts):
        vals = IV @ run.c(t)
        j = int(np.argmin(vals))
        if vals[j] <= 0:
            if i == 0: return t, names[j]
            # refine: first crossing among all directions in [ts[i], ts[i-1]]
            best = (-np.inf, None)
            for jj in range(len(names)):
                fa = IV[jj] @ run.c(ts[i-1]); fb = IV[jj] @ run.c(t)
                if fa > 0 and fb <= 0:
                    tz = brentq(lambda tt: IV[jj] @ run.c(tt), t, ts[i-1], xtol=1e-12)
                    if tz > best[0]: best = (tz, names[jj])
            return best
    return None, None
