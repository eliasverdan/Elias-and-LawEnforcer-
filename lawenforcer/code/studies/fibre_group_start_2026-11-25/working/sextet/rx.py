# RG engine + Gildener-Weinberg tools for B2 / S2 / S1 (SX_CONTENT).  Adapted from
# vacuum_selection_audit_2026-11-24/working/rg/rge.py (read-only original).
import numpy as np, pickle
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize
import mx as m
from fastv_x import FastV

K = 16*np.pi**2
MR = 4.518e13
G4_0, G2_0, Y_0 = 0.568090, 0.540755, 0.458480
C = m.CONTENT
basis = [m.Inv(*a) for a in pickle.load(open('basis_%s.pkl' % C, 'rb'))]
NB = len(basis)
ED = dict(np.load('engine_%s.npz' % C))
YK = dict(np.load('yukawa_%s.npz' % C))
A3 = ED['A3']; A3[np.abs(A3) < 1e-10] = 0; cN = ED['cN']
MONS = [(4, 0, 0), (3, 1, 0), (2, 2, 0), (1, 3, 0), (0, 4, 0), (2, 0, 2), (1, 1, 2), (0, 2, 2), (0, 0, 4)]
FMV = np.array([ED['FM%d%d%d' % mn] for mn in MONS])
def gauge_b():
    out = {}
    for g, CA in [('4', 4.0), ('L', 2.0), ('R', 2.0)]:
        k = m.GROUPS.index(g)
        TS = -np.trace(m.THETAS[k] @ m.THETAS[k]); TFm = np.real(np.trace(m.TF[k] @ m.TF[k]))
        out[g] = 11/3*CA-2/3*TFm-1/6*TS
    return out
BG = gauge_b()
YCOEF = YK['coef']; MON3 = [tuple(r) for r in YK['mon3']]; NY = int(YK['nY'])
def yvec(fT, fS, y):
    return np.array(list(fT)+list(fS)+[y]) if NY == 7 else np.array(list(fT)+[y])
def yunpack(u):
    if NY == 7: return u[0:3], u[3:6], u[6]
    return u[0:3], np.zeros(3), u[3]
def yuk_rhs(g4, g2, uY):
    ft = np.array([np.prod([uY[i] for i in mm]) for mm in MON3]+list(g4**2*uY)+list(g2**2*uY))
    return ft @ YCOEF
def pattern(name, fmax):
    return {'S': np.array([0, 0, fmax]), 'H': np.array([fmax/100, fmax/10, fmax]), 'D': np.array([fmax]*3)}[name]*1.0

class Run:
    """t = ln(mu/m_R).  u = (g4, g2, Yukawas...).  fS0: sextet Majorana couplings at m_R (S2 only).
    fs_at_Lb: if True, fS is set equal to fT at Lambda_b instead of at m_R (variant)."""
    def __init__(self, Lb, lamN, fT0, fS0=None, g4=G4_0, g2=G2_0, y=Y_0, tmin=-14.0, c_start=None, extra=None,
                 rtol=1e-9, fs_at_Lb=False):
        self.Lb, self.lamN = Lb, lamN
        self.tb = np.log(Lb/MR)
        fS0 = np.zeros(3) if fS0 is None else np.asarray(fS0, float)
        def rhs_u(t, u):
            return np.concatenate([[-BG['4']*u[0]**3, -BG['R']*u[1]**3], yuk_rhs(u[0], u[1], u[2:])])/K
        ev = lambda t, u: 10.0-np.max(np.abs(u)); ev.terminal = True
        u0 = np.array([g4, g2, *yvec(fT0, fS0, y)], float)
        self.ok = True
        if fs_at_Lb and NY == 7:
            # shoot: choose fS(m_R) so that fS(Lb) = fT(Lb)
            for it in range(30):
                su = solve_ivp(rhs_u, [0, self.tb], u0, rtol=1e-10, atol=1e-13)
                ub = su.y[:, -1]
                if np.max(np.abs(ub[5:8]-ub[2:5])) < 1e-10: break
                ub2 = ub.copy(); ub2[5:8] = ub[2:5]
                sd = solve_ivp(rhs_u, [self.tb, 0], ub2, rtol=1e-10, atol=1e-13)
                u0[5:8] = sd.y[5:8, -1]
        su = solve_ivp(rhs_u, [0, self.tb], u0, dense_output=True, rtol=1e-10, atol=1e-13, events=ev)
        if su.status != 0: self.ok = False; self.fail = 'Yukawa/gauge Landau pole below Lambda_b at t=%.2f' % su.t[-1]; return
        self.su = su; self.u0 = u0
        self.su_dn = solve_ivp(rhs_u, [0, tmin], u0, dense_output=True, rtol=1e-10, atol=1e-13, events=ev)
        self.tlo = max(tmin, self.su_dn.t[-1])
        c0 = lamN*cN if c_start is None else np.array(c_start, float)
        if extra is not None: c0 = c0+extra
        self.c0 = c0
        blow = lambda t, c: 1e3-np.max(np.abs(c)); blow.terminal = True
        self.sc = solve_ivp(self.rhs_c, [self.tb, self.tlo], c0, dense_output=True, rtol=rtol, atol=1e-13, events=blow, method='DOP853')
        self.tend = self.sc.t[-1]
    def u(self, t):
        return self.su.sol(t) if t >= 0 else self.su_dn.sol(t)
    def cpl(self, t):
        u = self.u(t); fT, fS, y = yunpack(u[2:]); return u[0], u[1], fT, fS, y
    def rhs_c(self, t, c):
        g4, g2, fT, fS, y = self.cpl(t)
        return beta_c(c, g4, g2, g2, fT, fS, y)/K
    def c(self, t): return self.sc.sol(t)

def beta_c(c, g4, gL, gR, fT, fS, y):
    g2 = {'4': g4**2, 'L': gL**2, 'R': gR**2}
    out = np.einsum('kmn,m,n->k', A3, c, c)
    out = out+(np.sum(fT**2)*ED['DT']+np.sum(fS**2)*ED['DS']+y**2*ED['Dy']+g2['4']*ED['D4']+g2['L']*ED['DL']+g2['R']*ED['DR']) @ c
    for pr in ['44', 'LL', 'RR', '4L', '4R', 'LR']:
        out = out+1.5*g2[pr[0]]*g2[pr[1]]*ED['G'+pr]
    yy = np.array([0, 0, y])
    for i in range(3):
        mons = np.array([fT[i]**a*fS[i]**b*yy[i]**cc for a, b, cc in MONS])
        out = out-mons @ FMV
    return out

# ---------------- potential ----------------
def ivals(x):
    x = np.atleast_2d(x); return np.array([I.val(x) for I in basis]).T
EYE = np.eye(m.NX)
def hessian(c, x):
    F = FastV(basis, c)
    _, gE = F(EYE)
    xp = np.vstack([x+EYE, x-EYE]); _, g = F(xp)
    H = ((g[:m.NX]-g[m.NX:])/2-gE).T
    return 0.5*(H+H.T)
def Vval(c, x):
    return FastV(basis, c)(np.atleast_2d(x), grad=False)
def unit(x): return x/np.linalg.norm(x)

# ---------------- named directions ----------------
Z4 = np.zeros((4, 2, 4, 2), complex)
def dirvec(HR=None, HL=None, Phi=None, S=None):
    x = m.coords(Z4 if HR is None else HR, Z4 if HL is None else HL, np.zeros((2, 2), complex) if Phi is None else Phi,
                 None if (S is None or m.NS == 0) else S)
    return unit(x)
def delta_from(colour, su2):
    return np.einsum('ab,ij->aibj', np.asarray(colour, complex), np.asarray(su2, complex))
def e_c(k): v = np.zeros(4); v[k] = 1; return v
def wedge(a, b): return np.outer(a, b)-np.outer(b, a)
EPS2 = np.array([[0, 1], [-1, 0.0]])
def sext_H(A):
    """sextet inside H: A (4x4 antisym) x eps."""
    return np.einsum('ab,ij->aibj', np.asarray(A, complex), EPS2)
def nrm(T): return T/np.sqrt(np.sum(np.abs(T)**2))
P_up = np.array([[1, 0], [0, 0.0]]); P_dn = np.array([[0, 0], [0, 1.0]]); S_x = np.array([[0, 1], [1, 0.0]]); I2 = np.eye(2)
ll = np.outer(e_c(3), e_c(3)); qq = np.outer(e_c(0), e_c(0))
A_null_lq = wedge(e_c(3), e_c(0)); A_null_qq = wedge(e_c(0), e_c(1)); A_real = wedge(e_c(0), e_c(1))+wedge(e_c(2), e_c(3))
A_gen = wedge(e_c(0), e_c(1))+0.5*wedge(e_c(2), e_c(3))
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
    d['R=L colour-identity x identity'] = dirvec(HR=delta_from(np.eye(4), I2), HL=delta_from(np.eye(4), I2))
    d['R colour-rank1 x identity + L same'] = dirvec(HR=delta_from(ll, I2), HL=delta_from(ll, I2))
    d['R+L rank-1 same + Phi diag(1,0)'] = dirvec(HR=delta_from(ll, P_up), HL=delta_from(ll, P_up), Phi=np.diag([1.0, 0]))
    D5 = nrm(delta_from(ll, P_up))
    if C == 'S2':
        for nm, A in [('null lq', A_null_lq), ('null qq', A_null_qq), ('real (Sp4)', A_real), ('generic', A_gen)]:
            Hs = nrm(sext_H(A))
            d['sextet_R '+nm] = dirvec(HR=Hs)
            d['sextet_R=L '+nm] = dirvec(HR=Hs, HL=Hs)
            d['D5 + sextet_L '+nm] = dirvec(HR=D5, HL=Hs)
            for th in (0.25, 0.5, 0.8):
                d['D5 + sextet_R %s th=%.2f' % (nm, th)] = dirvec(HR=np.cos(th)*D5+np.sin(th)*Hs)
        # sextet partner of D5: rank-one v v^T with entangled v = cos a e_l x up + sin a e_q x dn
        for a in (0.2, 0.5, np.pi/4):
            v = (np.cos(a)*np.kron(e_c(3), [1, 0])+np.sin(a)*np.kron(e_c(0), [0, 1]))
            d['rank-1 entangled vv^T a=%.2f' % a] = dirvec(HR=np.outer(v, v).reshape(4, 2, 4, 2))
            v2 = (np.cos(a)*np.kron(e_c(3), [1, 0])+np.sin(a)*np.kron(e_c(0), [1, 0]))  # product: D5 orbit (control)
        v = (np.kron(e_c(3), [1, 0])+np.kron(e_c(0), [0, 1]))/np.sqrt(2)
        d['rank-1 entangled R + L same'] = dirvec(HR=np.outer(v, v).reshape(4, 2, 4, 2), HL=np.outer(v, v).reshape(4, 2, 4, 2))
        # colour-rank-2 Takagi forms with sextet part
        d['colour-rank2 x up + sextet lq'] = dirvec(HR=nrm(delta_from(ll+qq, P_up))+nrm(sext_H(A_null_lq)))
        d['colour-rank1 x id + sextet lq'] = dirvec(HR=nrm(delta_from(ll, I2))+nrm(sext_H(A_null_lq)))
        d['Takagi rank 2 (ll-up,qq-dn) + sextet lq'] = dirvec(HR=nrm(delta_from(ll, P_up)+delta_from(qq, P_dn))+0.5*nrm(sext_H(A_null_lq)))
        d['full H_R = identity_8'] = dirvec(HR=np.eye(8).reshape(4, 2, 4, 2))
        d['full H_R = J_4 x eps + id'] = dirvec(HR=nrm(np.eye(8).reshape(4, 2, 4, 2))+nrm(sext_H(A_real)))
        d['D5 + Phi + sextet_R'] = dirvec(HR=D5+0.5*nrm(sext_H(A_null_qq)), Phi=0.5*np.eye(2))
    if C == 'S1':
        for nm, A in [('null lq', A_null_lq), ('null qq', A_null_qq), ('real (Sp4)', A_real), ('generic', A_gen)]:
            An = nrm(A)
            d['sextet S '+nm] = dirvec(S=An)
            for th in (0.25, 0.5, 0.8):
                d['D5 + S %s th=%.2f' % (nm, th)] = dirvec(HR=np.cos(th)*D5, S=np.sin(th)*An)
            d['R=L D5 + S '+nm] = dirvec(HR=D5, HL=D5, S=An)
            d['Phi + S '+nm] = dirvec(Phi=np.eye(2)/np.sqrt(2), S=An)
        d['colour-rank1 x id + S real'] = dirvec(HR=nrm(delta_from(ll, I2)), S=nrm(A_real))
    return d
LIB = library()
XD5 = LIB['D5 (R rank-1)']

def sext_frac(x):
    HR, HL, Ph, S = m.fields(x)
    _, SR = m.split_TS(HR); _, SL = m.split_TS(HL)
    return 2*np.sum(np.abs(SR)**2), 2*np.sum(np.abs(SL)**2), 2*np.sum(np.abs(S)**2)
def describe(x):
    x = unit(x); HR, HL, Ph, S = m.fields(x)
    nR = 2*np.sum(np.abs(HR)**2); nL = 2*np.sum(np.abs(HL)**2); nP = 2*np.sum(np.abs(Ph)**2); nS = 2*np.sum(np.abs(S)**2)
    sR = np.linalg.svd(HR.reshape(8, 8), compute_uv=False); sL = np.linalg.svd(HL.reshape(8, 8), compute_uv=False)
    sP = np.linalg.svd(Ph, compute_uv=False); sS = np.linalg.svd(S, compute_uv=False)
    sfR, sfL, _ = sext_frac(x)
    return dict(frac=(nR, nL, nP, nS), svR=sR, svL=sL, svP=sP, svS=sS, sextR=sfR, sextL=sfL)
def is_D5(x, tol=1e-3):
    d = describe(x)
    for fr, sv, sx in [(d['frac'][0], d['svR'], d['sextR']), (d['frac'][1], d['svL'], d['sextL'])]:
        if fr > 1-tol and sv[1] < tol*sv[0]*10 and sx < tol: return True
    return False
def fmt_desc(x):
    d = describe(x)
    s = "norm(R,L,Phi,S1)=(%.3f,%.3f,%.3f,%.3f) sext-in-R/L=(%.3f,%.3f) svR=%s svL=%s svPhi=%s" % (
        *d['frac'], d['sextR'], d['sextL'], np.round(d['svR'][:4], 3), np.round(d['svL'][:4], 3), np.round(d['svP'], 3))
    if m.NS: s += " svS=%s" % np.round(d['svS'], 3)
    return s
def vec_masses(x, g4, g2):
    gs = [g4]*15+[g2]*6
    V = np.array([g*(th @ x) for th, g in zip(m.THETAS, gs)])
    return np.linalg.eigvalsh(V @ V.T)
def unbroken_dim(x, tol=1e-8):
    w = vec_masses(unit(x), 1.0, 1.0); return int(np.sum(w < tol))

# ---------------- global search ----------------
_FV = [None, None]
def minimise_from(c, x0, maxiter=600):
    if _FV[0] is None or not np.array_equal(_FV[0], c):
        _FV[0] = np.array(c); _FV[1] = FastV(basis, c)
    F = _FV[1]
    def fg(x):
        r2 = x @ x; v, g = F(x); v = v[0]; g = g[0]
        return v/r2**2, g/r2**2-4*v*x/r2**3
    r = minimize(fg, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=maxiter, gtol=1e-11, ftol=1e-16))
    return r.fun, unit(r.x)
def structured_starts(rng, n_each=3):
    St = []
    def rc(shape): return rng.normal(size=shape)+1j*rng.normal(size=shape)
    def rsym(n): a = rc((n, n)); return a+a.T
    def rasym(n): a = rc((n, n)); return a-a.T
    for _ in range(n_each):
        c1 = rc(4); s1 = rc(2)
        HRr = nrm(delta_from(np.outer(c1, c1), np.outer(s1, s1)))
        St.append(('rank-1 R', dirvec(HR=HRr)))
        St.append(('rank-1 L', dirvec(HL=delta_from(np.outer(c1, c1), np.outer(s1, s1)))))
        St.append(('colour-rank1 x invertible su2 (R)', dirvec(HR=delta_from(np.outer(c1, c1), rsym(2)))))
        St.append(('generic colour x rank1 su2 (R)', dirvec(HR=delta_from(rsym(4), np.outer(s1, s1)))))
        for k in (2, 3, 4):
            H = sum(delta_from(np.outer(a, a), np.outer(b, b)) for a, b in [(rc(4), rc(2)) for _ in range(k)])
            St.append(('Takagi-rank-%d R' % k, dirvec(HR=H)))
        c2 = rc(4); s2_ = rc(2)
        HLr = nrm(delta_from(np.outer(c2, c2), np.outer(s2_, s2_)))
        St.append(('R+L rank-1 mix', dirvec(HR=HRr, HL=rng.uniform(0.2, 1.0)*HLr)))
        St.append(('pure Phi', dirvec(Phi=rc((2, 2)))))
        St.append(('Phi + rank-1 R', dirvec(HR=HRr, Phi=rng.uniform(0.2, 1.5)*rc((2, 2))/2)))
        St.append(('Phi + R + L', dirvec(HR=HRr, HL=HLr, Phi=rc((2, 2))/2)))
        if C == 'S2':
            v = rc(8)
            St.append(('rank-1 generic vv^T R (entangled)', dirvec(HR=np.outer(v, v).reshape(4, 2, 4, 2))))
            St.append(('random full Sym2 H_R', dirvec(HR=rsym(8).reshape(4, 2, 4, 2))))
            St.append(('random sextet R', dirvec(HR=sext_H(rasym(4)))))
            St.append(('D5-like + small random sextet R', dirvec(HR=HRr+0.3*nrm(sext_H(rasym(4))))))
            St.append(('D5-like + random sextet L', dirvec(HR=HRr, HL=rng.uniform(0.2, 1.0)*nrm(sext_H(rasym(4))))))
            St.append(('random full H_R + H_L', dirvec(HR=rsym(8).reshape(4, 2, 4, 2), HL=rsym(8).reshape(4, 2, 4, 2))))
            w = rc(8)
            St.append(('rank-1 vv^T R + ww^T L', dirvec(HR=np.outer(v, v).reshape(4, 2, 4, 2), HL=np.outer(w, w).reshape(4, 2, 4, 2))))
            St.append(('sextet R + Phi', dirvec(HR=nrm(sext_H(rasym(4))), Phi=rc((2, 2))/2)))
        if C == 'S1':
            St.append(('random S', dirvec(S=rasym(4))))
            St.append(('D5-like + small random S', dirvec(HR=HRr, S=0.3*nrm(rasym(4)))))
            St.append(('D5-like + random S', dirvec(HR=HRr, S=rng.uniform(0.3, 1.5)*nrm(rasym(4)))))
            St.append(('R + L + S', dirvec(HR=HRr, HL=HLr, S=nrm(rasym(4)))))
            St.append(('Phi + S', dirvec(Phi=rc((2, 2))/2, S=nrm(rasym(4)))))
            St.append(('generic R + S', dirvec(HR=nrm(delta_from(rsym(4), rsym(2))), S=nrm(rasym(4)))))
    return St
def global_search(c, n_random=40, n_each=3, seed=0, extra_starts=(), polish=3, verbose=False):
    rng = np.random.default_rng(seed)
    starts = [('lib:'+k, v) for k, v in LIB.items()]+structured_starts(rng, n_each)
    starts += [('random', unit(rng.normal(size=m.NX))) for _ in range(n_random)]
    for _ in range(max(4, n_random//6)):
        x = np.zeros(m.NX); x[m.OR:m.OL] = rng.normal(size=m.OL-m.OR); starts.append(('random H_R-only', unit(x)))
        if m.SEXT_IDX:
            x = np.zeros(m.NX); x[m.SEXT_IDX] = rng.normal(size=len(m.SEXT_IDX)); starts.append(('random sextets-only', unit(x)))
    starts += list(extra_starts)
    X0 = np.array([unit(x0+0.02*rng.normal(size=m.NX)/np.sqrt(m.NX)) for nm, x0 in starts])
    res = []
    for i in range(len(starts)):
        v, x = minimise_from(c, X0[i]); res.append((v, starts[i][0], x))
    res.sort(key=lambda r: r[0])
    for i in range(min(polish, len(res))):
        v, x = minimise_from(c, res[i][2], maxiter=2000)
        if v < res[i][0]: res[i] = (v, res[i][1], x)
    res.sort(key=lambda r: r[0])
    if verbose:
        for v, nm, x in res: print("   %-34s -> V=%.6e  %s" % (nm, v, fmt_desc(x)))
    return res

# ---------------- GW quantities ----------------
def GW(c, x, g4, g2, fT, fS, y):
    x = unit(x)
    H = hessian(c, x)
    wS = np.linalg.eigvalsh(H)
    wV = vec_masses(x, g4, g2)
    M = m.MF(x, fT, fS, y); wF = np.linalg.eigvalsh(M @ M.conj().T)
    B = (np.sum(wS**2)+3*np.sum(wV**2)-2*np.sum(wF**2))/(64*np.pi**2)
    def part(w, k):
        w = w[np.abs(w) > 1e-12]; return np.sum(w**2*(np.log(np.abs(w))-k))
    A = (part(wS, 1.5)+3*part(wV, 5/6)-2*part(wF, 1.5))/(64*np.pi**2)
    Pt = np.eye(m.NX)-np.outer(x, x)
    v = Vval(c, x)[0]
    Hs = Pt @ H @ Pt-4*v*Pt
    wt = np.sort(np.linalg.eigvalsh(Hs))
    # tangent Hessian restricted to sextet coordinates (sextet masses at the point)
    out = dict(B=B, A=A, V=v, hess_tangent=wt, wS=wS, wV=wV, wF=wF,
               BS=np.sum(wS**2)/(64*np.pi**2), BV=3*np.sum(wV**2)/(64*np.pi**2), BF=-2*np.sum(wF**2)/(64*np.pi**2))
    if m.SEXT_IDX:
        Hss = H[np.ix_(m.SEXT_IDX, m.SEXT_IDX)]
        out['sext_block_eigs'] = np.sort(np.linalg.eigvalsh(Hss))
    return out

def find_mustar(run, dirs=None, ngrid=400):
    dirs = LIB if dirs is None else dirs
    names = list(dirs); IV = ivals(np.array([dirs[k] for k in names]))
    ts = np.linspace(run.tb, run.tend, ngrid)
    for i, t in enumerate(ts):
        vals = IV @ run.c(t)
        j = int(np.argmin(vals))
        if vals[j] <= 0:
            if i == 0: return t, names[j]
            best = (-np.inf, None)
            for jj in range(len(names)):
                fa = IV[jj] @ run.c(ts[i-1]); fb = IV[jj] @ run.c(t)
                if fa > 0 and fb <= 0:
                    tz = brentq(lambda tt: IV[jj] @ run.c(tt), t, ts[i-1], xtol=1e-12)
                    if tz > best[0]: best = (tz, names[jj])
            return best
    return None, None
