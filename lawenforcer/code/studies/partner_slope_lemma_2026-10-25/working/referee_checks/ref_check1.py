"""Referee check 1 (independent of psl_run.py): cone and linear-arena spectra, claim E counterexample,
cutoff-family identities, the gauge form factor of E's cutoff, and the y_B = 1 case.
Own composite, own Dirac operator, own P6, own metric. psl_model is imported ONLY in section 0 for a fidelity comparison.
"""
import sys, pathlib, itertools
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

np.set_printoptions(linewidth=200)
rng = np.random.default_rng(7)
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)

# ---------------- own model ----------------
def comp(X):          # H_(Ia,Jb) = X_(J,a) X_(I,b), index 2I+a
    H = np.zeros((8, 8), complex)
    for I, a, J, b in itertools.product(range(4), range(2), range(4), range(2)):
        H[2*I+a, 2*J+b] = X[J, a] * X[I, b]
    return H

def p6(H):
    H4 = H.reshape(4, 2, 4, 2)          # [I,a,J,b]
    A = np.zeros_like(H4)
    for I, a, J, b in itertools.product(range(4), range(2), range(4), range(2)):
        A[I, a, J, b] = 0.25 * (H4[I, a, J, b] - H4[J, a, I, b] - H4[I, b, J, a] + H4[J, b, I, a])
    return A.reshape(8, 8)

def emb():
    L = np.zeros((16, 8)); T = np.zeros((16, 8))
    for i in range(4):
        for a in range(2):
            L[4*i+a, 2*i+a] = 1; T[4*i+2+a, 2*i+a] = 1
    return L, T
Lm, Tm = emb()
def Dop(B, M):
    A = Lm @ B @ Tm.T + Tm @ B.conj().T @ Lm.T
    Mh = Tm @ M @ Tm.T
    return np.block([[A, Mh], [Mh.conj().T, A.conj()]])

class Cut:            # f = e^{-u}(p - p'), g = F_f
    def __init__(s, pc):
        s.p = np.polynomial.Polynomial(pc); s.dp = s.p.deriv()
        s.P = s.p + s.p.deriv(1) + s.p.deriv(2) + s.p.deriv(3)
    def g(s, x): return np.exp(-x) * s.P(x)
    def gp(s, x): return -np.exp(-x) * s.p(x)
    def gpp(s, x): return np.exp(-x) * (s.p(x) - s.dp(x))
    def f(s, x): return np.exp(-x) * (s.p(x) - s.dp(x))

def X_of(v):          # 16 real -> 4x2 complex, ordering (I,a,re/im)
    return (v[0::2] + 1j * v[1::2]).reshape(4, 2)

def Vcone(gobj, sectors):     # = half-mode V up to a constant: sum g(eig MM^dag) + sum t g(eig MB MB^dag)
    def V(v):
        H = comp(X_of(v))
        val = np.sum(gobj.g(np.clip(np.linalg.eigvalsh(H @ H.conj().T), 0, None)))
        for t, yB, c in sectors:
            MB = yB * (H - c * p6(H))
            val += t * np.sum(gobj.g(np.clip(np.linalg.eigvalsh(MB @ MB.conj().T), 0, None)))
        return val
    return V

def metric_cone(v):
    X = X_of(v); J = []
    for k in range(16):
        e = np.zeros(16); e[k] = 1; dX = X_of(e)
        J.append((comp(X + dX) - comp(X) - comp(dX)).ravel())
    J = np.array(J).T
    return 2 * np.real(J.conj().T @ J), J

def hess(f, q, h):
    n = len(q); E = np.eye(n); Hm = np.zeros((n, n)); f0 = f(q)
    for i in range(n):
        Hm[i, i] = (f(q + h*E[i]) - 2*f0 + f(q - h*E[i])) / h**2
        for j in range(i+1, n):
            Hm[i, j] = Hm[j, i] = (f(q+h*E[i]+h*E[j]) - f(q+h*E[i]-h*E[j]) - f(q-h*E[i]+h*E[j]) + f(q-h*E[i]-h*E[j])) / (4*h*h)
    return Hm
def hessR(f, q, h): return (4*hess(f, q, h/2) - hess(f, q, h)) / 3
def grad(f, q, h=1e-4):
    E = np.eye(len(q)); return np.array([(f(q+h*e) - f(q-h*e)) / (2*h) for e in E])

def geneig(Hm, G, tol=1e-10):
    w, U = np.linalg.eigh(G); k = w > tol * w.max(); P = U[:, k] / np.sqrt(w[k])
    return np.sort(np.linalg.eigvalsh(P.T @ Hm @ P))

def x0(r):
    v = np.zeros(16); v[2*(2*3+0)] = r; return v

def gauge_tangents(v):
    X = X_of(v); T = []
    gens4 = []
    for i in range(4):
        for j in range(i+1, 4):
            m = np.zeros((4, 4), complex); m[i, j] = 1; m[j, i] = -1; gens4.append(m)
            m = np.zeros((4, 4), complex); m[i, j] = 1j; m[j, i] = 1j; gens4.append(m)
    for k in range(3):
        d = np.zeros(4, complex); d[:k+1] = 1j; d[k+1] = -1j*(k+1); gens4.append(np.diag(d))
    gens2 = [np.array([[0, 1], [-1, 0]], complex), np.array([[0, 1j], [1j, 0]], complex), np.diag([1j, -1j])]
    for A in gens4:
        dX = A @ X; T.append(np.ravel(np.column_stack([dX.real.ravel(), dX.imag.ravel()])))
    for A in gens2:
        dX = X @ A.T; T.append(np.ravel(np.column_stack([dX.real.ravel(), dX.imag.ravel()])))
    dX = 1j * X; T.append(np.ravel(np.column_stack([dX.real.ravel(), dX.imag.ravel()])))   # global phase
    return np.array(T)

def rand_unitary(n):
    M = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)); Q, R = np.linalg.qr(M)
    return Q @ np.diag(np.diag(R)/abs(np.diag(R)))

# ---------------- 0. fidelity vs psl_model / general_D ----------------
say('=== 0. fidelity')
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[4] / 'scripts'))
import psl_model as pm
X = rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2))
say('composite own vs psl_model max diff', np.max(abs(comp(X) - pm.composite(X))))
H = comp(X); say('H symmetric', np.max(abs(H - H.T)))
F = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2)); S = rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4)); S = S + S.conj().T
Y = [np.array([[v]], complex) for v in (2., 2., 1., 1.)]
B = pm.Bof(F, S, Y); D = Dop(B, H)
K = B.conj().T @ B; HH = H @ H.conj().T
say('TrD2 identity rel err', abs(np.trace(D@D).real - (4*np.trace(K).real + 2*np.sum(abs(H)**2))) / abs(np.trace(D@D)))
say('TrD4 identity rel err', abs(np.trace(D@D@D@D).real - (4*np.trace(K@K).real + 8*np.trace(K@HH).real + 2*np.trace(HH@HH).real)) / abs(np.trace(D@D@D@D)))
lam = np.sort(np.linalg.eigvalsh(Dop(np.zeros((8, 8)), H))**2)
m = np.sort(np.linalg.eigvalsh(HH)); pred = np.sort(np.concatenate([m, m, np.zeros(16)]))
say('F=0: spec D^2 = 2 x spec MM^dag + 16 zeros, max diff', np.max(abs(lam - pred)))
A4 = H.reshape(4, 2, 4, 2)
say('own P6 vs psl formula (transpose form) max diff',
    np.max(abs(p6(H) - (0.25*(A4 - A4.transpose(2, 1, 0, 3) - A4.transpose(0, 3, 2, 1) + A4.transpose(2, 3, 0, 1))).reshape(8, 8))))
say('P6^2=P6', np.max(abs(p6(p6(H)) - p6(H))))
# gauge covariance of composite and P6
U = rand_unitary(4); W = rand_unitary(2); UW = np.kron(U, W)
say('composite(U X W^T) = (U(x)W) H (U(x)W)^T :', np.max(abs(comp(U @ X @ W.T) - UW @ H @ UW.T)))
say('P6 covariant:', np.max(abs(p6(UW @ H @ UW.T) - UW @ p6(H) @ UW.T)))

# ---------------- 1. claim A / B: six shape eigenvalues, p = (1,-1.5) ----------------
say('=== 1. claim A/B, p=(1,-1.5)')
g = Cut((1, -1.5))
for r in ((2/3)**0.25, 1.0):
    V = Vcone(g, []); q = x0(r)
    Hm = 2 * hessR(V, q, 2e-3)           # factor 2: full trace (no 1/2), as in claims A/B
    G, _ = metric_cone(q)
    lam = geneig(Hm, G)
    # six shape coords: X_(j,1), j=0..2, re/im
    sidx = [2*(2*j+1)+p for j in range(3) for p in (0, 1)]
    ls = geneig(Hm[np.ix_(sidx, sidx)], G[np.ix_(sidx, sidx)])
    say('r=%.6f  stationary g\'(r^4)=%.2e  shape 6x6: %s   pred 2g\'(0)=%.6f' % (r, g.gp(r**4), np.round(ls, 7), 2*g.gp(0)))
    say('   full 16 X-block (only meaningful at the stationary r):', np.round(lam, 6))
# exact line identity
r = (2/3)**0.25; V = Vcone(g, [])
for x in (0.1, 0.37, 0.8):
    for j in range(3):
        for ph in (1, 1j):
            Xx = np.zeros((4, 2), complex); Xx[3, 0] = r; Xx[j, 1] = ph*x
            v = np.ravel(np.column_stack([Xx.real.ravel(), Xx.imag.ravel()]))
            lhs = 2*(V(v) - V(x0(r))); rhs = 2*(2*g.g(r*r*x*x) + g.g(x**4) - 3*g.g(0))
            assert abs(lhs - rhs) < 1e-12*max(1, abs(rhs)), (lhs, rhs)
say('line identity V(x)-V(0) = 2[2g(r^2x^2)+g(x^4)-3g(0)]: holds at x=0.1,0.37,0.8, all six lines')

# ---------------- 2. claim E ----------------
say('=== 2. claim E: p=(0.118,-0.971,3.975,-1.238), t=1, yB=1.5, c=3')
pE = (0.118, -0.971, 3.975, -1.238); g = Cut(pE); t, yB, c = 1.0, 1.5, 3.0
say('phi0=f(0)=%.6f  phi2=p(0)=%.6f  f4=F_f(0)=%.6f' % (g.f(0), g.p(0), g.P(0)))
hr = lambda r: g.gp(r**4) + t*yB**2*g.gp(yB**2*r**4)
rr = np.linspace(0.05, 3, 6000); hv = np.array([hr(x) for x in rr])
roots = [brentq(hr, rr[k], rr[k+1], xtol=1e-15) for k in range(len(rr)-1) if hv[k]*hv[k+1] < 0]
V = Vcone(g, [(t, yB, c)])
for r0 in roots:
    kind = 'min' if hr(r0*1.0001) > 0 else 'max'
    say('  radial root r=%.10f (%s), V=%.8f' % (r0, kind, V(x0(r0))))
mins = [r0 for r0 in roots if hr(r0*1.0001) > 0]
r = min(mins, key=lambda x: V(x0(x))); q = x0(r)
say('chosen r = %.10f, r^4 = %.6f, yB^2 r^4 = %.6f' % (r, r**4, yB**2*r**4))
gr = grad(V, q); say('max |grad| (16 X coords) = %.2e' % np.max(abs(gr)))
G, J = metric_cone(q)
Tg = gauge_tangents(q)
say('gauge tangent rank (SU4 x SU2R x U1 at X0):', np.linalg.matrix_rank(Tg, tol=1e-9))
for h in (4e-3, 2e-3, 1e-3):
    Hm = hessR(V, q, h)
    lam = geneig(Hm, G)
    say('  h=%.0e  16 X-block gen. eigenvalues:' % h, np.round(lam, 7))
Hm = hessR(V, q, 2e-3)
say('  |Hess . gauge| / |gauge| max:', np.max([np.linalg.norm(Hm @ v)/np.linalg.norm(v) for v in Tg]))
# complement of the gauge orbit, G-orthogonal
Ug, sg, _ = np.linalg.svd(Tg.T, full_matrices=True); kg = int(np.sum(sg > 1e-9)); N = Ug[:, :kg]
# G-orthogonal complement: vectors w with N^T G w = 0
w_, U_ = np.linalg.eigh(np.eye(16) - N @ np.linalg.solve(N.T @ G @ N, N.T @ G))
Cm = np.linalg.svd(np.eye(16) - N @ np.linalg.solve(N.T @ G @ N, N.T @ G))[0][:, :16-kg]
lc = geneig(Cm.T @ Hm @ Cm, Cm.T @ G @ Cm)
say('  restricted to the G-orthogonal complement of the orbit (%d dims):' % (16-kg), np.round(lc, 7))
# analytic predictions: partner mass^2 = d2V/dx2 / (4 r^2); radial
d2 = 2*r*r*(2*g.gp(0)*(1 + t*yB**2*(1-c/2)**2) + (c*c/2)*t*yB**2*g.gp(yB**2*r**4))
say('  claim-D partner prediction (half-mode V) %.7f / (4 r^2) = %.7f' % (d2, d2/(4*r*r)))
Vr = lambda s: g.g(s**4) + t*g.g(yB**2*s**4)
hh = 1e-4; vrr = (Vr(r+hh) - 2*Vr(r) + Vr(r-hh))/hh**2
say('  radial: d2V/dr2 = %.7f, metric along r: %.4f -> %.7f' % (vrr, G[12, 12], vrr/G[12, 12]))
# direct finite-step test in the complement and gauge invariance
worst = np.inf
for k in range(2000):
    w = Cm @ rng.normal(size=16-kg); w /= np.sqrt(w @ G @ w)
    for s in (0.01, 0.05, 0.15):
        worst = min(worst, (V(q + s*w) - V(q)) / s**2)
say('  min over 2000 random complement directions, s in {0.01,0.05,0.15}, of [V(q+s w)-V(q)]/s^2 = %.5f' % worst)
Xq = X_of(q); dv = []
for k in range(5):
    U = rand_unitary(4); U /= np.linalg.det(U)**0.25; W = rand_unitary(2); W /= np.linalg.det(W)**0.5
    Xn = U @ Xq @ W.T * np.exp(1j*rng.uniform(0, 6.28))
    dv.append(abs(V(np.ravel(np.column_stack([Xn.real.ravel(), Xn.imag.ravel()]))) - V(q)))
say('  finite SU4 x SU2R x U1 invariance, max |dV| =', max(dv))

# ---------------- 2b. y_B = 1 (P4's literal T22 normalisation), same cutoff, c = 3 and c = 4,6 ----------------
say('=== 2b. y_B = 1 (extra sector with the 16\'s overall Yukawa), t = 1')
for cc in (3.0, 4.0, 6.0, -1.0):
    hr1 = lambda r: g.gp(r**4)*(1 + t)
    rs = [brentq(hr1, rr[k], rr[k+1]) for k in range(len(rr)-1) if hr1(rr[k]) < 0 < hr1(rr[k+1])]
    for r1 in rs:
        d2 = 2*r1*r1*(2*g.gp(0)*(1 + t*(1-cc/2)**2) + (cc*cc/2)*t*g.gp(r1**4))
        Vb = Vcone(g, [(t, 1.0, cc)]); e = np.zeros(16); e[2*(2*0+1)] = 1
        hh = 2e-3; num = (Vb(x0(r1)+hh*e) - 2*Vb(x0(r1)) + Vb(x0(r1)-hh*e))/hh**2
        say('  c=%g r=%.6f: shape d2V = %.6f (formula %.6f)' % (cc, r1, num, d2))

# ---------------- 3. linear arena, claim F ----------------
say('=== 3. linear arena (72 real)')
basis = []
for i in range(8):
    for j in range(i, 8):
        for ph in (1, 1j):
            E = np.zeros((8, 8), complex); E[i, j] = ph; E[j, i] = ph; basis.append(E)
Gl = 2*np.array([[np.real(np.vdot(a, b)) for b in basis] for a in basis])
def Vlin(gobj, sectors):
    def V(v):
        H = np.tensordot(v, np.array(basis), 1) + H0[0]
        val = np.sum(gobj.g(np.clip(np.linalg.eigvalsh(H @ H.conj().T), 0, None)))
        for t_, y_, c_ in sectors:
            MB = y_*(H - c_*p6(H)); val += t_*np.sum(gobj.g(np.clip(np.linalg.eigvalsh(MB @ MB.conj().T), 0, None)))
        return val
    return V
H0 = [None]
E0 = np.zeros((8, 8), complex); E0[6, 6] = 1
H0[0] = r*r*E0
Hl = hessR(Vlin(g, [(t, yB, c)]), np.zeros(72), 2e-3)
ll = geneig(Hl, Gl)
sc = np.max(abs(ll))
say('two-sector at E radius: neg %d, zero %d, pos %d' % (np.sum(ll < -1e-5*sc), np.sum(abs(ll) <= 1e-5*sc), np.sum(ll > 1e-5*sc)))
vals, cnt = np.unique(np.round(ll, 4), return_counts=True)
say('  multiplicities:', dict(zip(vals.tolist(), cnt.tolist())))
# single sector, own radius
rs1 = brentq(lambda s: g.gp(s**4), 1.0, 1.6); H0[0] = rs1*rs1*E0
ll1 = 2*geneig(hessR(Vlin(g, []), np.zeros(72), 2e-3), Gl)
vals, cnt = np.unique(np.round(ll1, 5), return_counts=True)
say('single sector (full trace) at r=%.6f: multiplicities' % rs1, dict(zip(vals.tolist(), cnt.tolist())), ' 2g\'(0)=%.6f' % (2*g.gp(0)))

# ---------------- 4. cutoff identities ----------------
say('=== 4. cutoff identities (numerical quadrature), E cutoff and p=(1,-1.5)')
for pc in (pE, (1, -1.5), (2, -5, 1)):
    gg = Cut(pc)
    for x in (0.0, 0.3, 1.7):
        Gf = quad(lambda u: gg.f(u), x, np.inf)[0]
        Ff = quad(lambda u: (u-x)*gg.f(u), x, np.inf)[0]
        assert abs(Gf - np.exp(-x)*gg.p(x)) < 1e-9 and abs(Ff - gg.g(x)) < 1e-9, (pc, x, Gf, Ff)
    say('  p=%s: G_f, F_f identities hold at x=0,0.3,1.7; f0=%.4f f2=%.4f f4=int u f=%.4f' %
        (list(pc), gg.f(0), quad(gg.f, 0, np.inf)[0], quad(lambda u: u*gg.f(u), 0, np.inf)[0]))
# flat-space density: int d^4k/(pi^2) f(k^2+x) = int_0^inf s f(s+x) ds = F_f(x)
x = 0.4; dens = quad(lambda s: s*g.f(s+x), 0, np.inf)[0]
say('  int_0^inf s f(s+x) ds = %.10f ; F_f(x) = %.10f  (x=0.4)' % (dens, g.g(x)))
us = np.linspace(0, 12, 1201); fs = g.f(us)
sgn = np.where(np.diff(np.sign(fs)) != 0)[0]
say('  E cutoff f changes sign at u ~', np.round(us[sgn], 3), '; f(u->inf) sign', np.sign(fs[-1]))

# ---------------- 5. gauge form factor pi_f(q) of E's cutoff ----------------
say('=== 5. gauge form factor pi_f(q) = 4 int xi(1-xi) f(xi(1-xi) q) dxi for E cutoff')
pif = lambda qq: 4*quad(lambda xi: xi*(1-xi)*g.f(xi*(1-xi)*qq), 0, 1)[0]
qs = np.linspace(0, 4*yB**2*r**4*1.5, 400); pv = np.array([pif(x) for x in qs])
say('  pi_f(0) = %.6f (= 2/3 f0 = %.6f)' % (pv[0], 2/3*g.f(0)))
neg = qs[pv < 0]
say('  q range scanned [0, %.3f]; 4 r^4 = %.4f (p = 2 m_R, 16 sector), 4 yB^2 r^4 = %.4f' % (qs[-1], 4*r**4, 4*yB**2*r**4))
say('  pi_f < 0 for q in', (neg.min(), neg.max()) if len(neg) else 'none', '; min pi_f = %.5f at q=%.3f' % (pv.min(), qs[pv.argmin()]))

# ---------------- 6. scan example from the run-1 log: full X block ----------------
say('=== 6. scan example (run-1 log): p=[0.1704..,-0.6615..,3.4852..,-2.7025..], yB=1.5, c=3, d2=0.778')
pS = (0.17045146384312518, -0.6615050154944819, 3.485197115866245, -2.7025067568815544)
gS = Cut(pS); VS = Vcone(gS, [(1.0, 1.5, 3.0)])
hS = lambda r: gS.gp(r**4) + 1.5**2*gS.gp(1.5**2*r**4)
hv = np.array([hS(x) for x in rr])
rS = [brentq(hS, rr[k], rr[k+1]) for k in range(len(rr)-1) if hv[k] < 0 < hv[k+1]]
r_ = min(rS, key=lambda x: VS(x0(x)))
lamS = geneig(hessR(VS, x0(r_), 2e-3), metric_cone(x0(r_))[0])
say('  r=%.6f  16 X-block:' % r_, np.round(lamS, 6))
# c-dependence at fixed (E cutoff, yB=1.5, t=1): partner mass^2 vs c
say('=== 7. partner coefficient vs c at E cutoff, yB=1.5, t=1 (formula D):')
row = []
for cc in (0, 1, 2, 2.5, 3, 4, 6, -1, -3):
    d2 = 2*r*r*(2*g.gp(0)*(1 + t*yB**2*(1-cc/2)**2) + (cc*cc/2)*t*yB**2*g.gp(yB**2*r**4))
    row.append('c=%g:%.3f' % (cc, d2))
say('  ', '  '.join(row), '  (note g\'(yB^2 r^4)=%.4f, g\'(r^4)=%.4f)' % (g.gp(yB**2*r**4), g.gp(r**4)))

pathlib.Path(__file__).with_suffix('.out.txt').write_text('\n'.join(out) + '\n', encoding='utf-8')
