"""Referee check r5: route D's card 1 (one-loop fixed flows of the 54), in three stages.
  Stage 1-2: the 54 truncated to its own two quartics (numerical roots, then an exact resultant and a b0 scan).
  Stage 3: a truncation-independent necessary condition (portal couplings only add positive-semidefinite terms
           to the 54-direction one-loop beta), which closes the card for every b0 > -2.19.

One-loop fixed flows of the traceless 54 of SO(10) with only its own two quartics,
    V = (l1/4) (tr Phi^2)^2 + (l2/4) tr Phi^4,
the gauge coupling running with the full soldered b0 = 34/3 (and, for comparison, other b0), no portals to the 126 or
the 10, no singlet, no Yukawas (the 54 has none: 16 x 16 = 10 + 120 + 126).

General one-loop formula for real scalars (Machacek-Vaughn; Luo-Wang-Xiao), V = (1/4!) lambda_abcd phi^4:
    16 pi^2 beta_abcd = Lambda2_abcd - 3 g^2 Lambda^S_abcd + 3 g^4 A_abcd,
    Lambda2 = sum over the 3 pairings of lambda_abef lambda_efcd,  Lambda^S = sum_legs C2 lambda,
    A = sum over the 3 pairings of sum_{A,B} {th^A, th^B}_ab {th^A, th^B}_cd   (th Hermitian, imaginary).
Control: the SU(2) doublet must give 16 pi^2 beta = 24 l^2 - 9 g^2 l + (9/8) g^4 for V = l (H^dag H)^2.
Fixed flows: l_i = r_i g^2, 16 pi^2 dr_i/dt = g^2 [bhat_i(r) + 2 b0 r_i]; fixed points bhat(r) + 2 b0 r = 0.
"""
import math, itertools
from pathlib import Path
import numpy as np
from scipy.optimize import fsolve

OUT = Path(__file__).resolve().parent / 'r5_taf54_truncated_output.txt'
log = []
def p(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); log.append(s)

def beta_tensor(lam, th, C2):
    T1 = np.tensordot(lam, lam, axes=([2, 3], [0, 1]))           # T1[a,b,c,d] = l_abef l_efcd
    L2 = T1 + np.einsum('acbd->abcd', T1) + np.einsum('adbc->abcd', T1)
    n = lam.shape[0]
    K = np.array([th[A]@th[B] + th[B]@th[A] for A in range(len(th)) for B in range(len(th))]).real   # (nA^2, n, n)
    Kf = K.reshape(len(th)**2, n*n)
    TA = (Kf.T@Kf).reshape(n, n, n, n)
    Agauge = TA + np.einsum('acbd->abcd', TA) + np.einsum('adbc->abcd', TA)
    return L2, 4*C2*lam, Agauge          # Lambda^S = sum over 4 legs of C2 (irreducible rep)

# ---------- control: SU(2) doublet, real basis (u1, u2, v1, v2) for H = u + i v
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
th2 = []
for s in sig:
    t = s/2; tR, tI = t.real, t.imag
    Th = np.block([[-tI, -tR], [tR, -tI]])          # delta phi = eps Th phi  for  delta H = i eps t H
    th2.append(1j*Th)
C2d = np.real(sum(t@t for t in th2))[0, 0]
n = 4
S4 = np.einsum('ab,cd->abcd', np.eye(n), np.eye(n)) + np.einsum('ac,bd->abcd', np.eye(n), np.eye(n)) + np.einsum('ad,bc->abcd', np.eye(n), np.eye(n))
lam = 2*1.0*S4                                         # V = (l/4)(phi.phi)^2 with l = 1  <=>  l (H^dag H)^2
L2, LS, Ag = beta_tensor(lam, th2, C2d)
def coef(T): return np.tensordot(T, S4, axes=4)/np.tensordot(S4, S4, axes=4)/2   # T = 2 c S4  ->  c
p(f'control SU(2) doublet: C2 = {C2d:.4f} (3/4); lambda^2 coeff {coef(L2):.4f} (24); g^2 lambda coeff {-3*coef(LS):.4f} (-9); '
  f'g^4 coeff {3*coef(Ag):.4f} (9/8 = 1.125)')

# ---------- the 54 of SO(10)
N = 10
Xs = []
for i in range(N):
    for j in range(i+1, N):
        X = np.zeros((N, N)); X[i, j] = 1/math.sqrt(2); X[j, i] = -1/math.sqrt(2); Xs.append(X)
tvec = [1j*X for X in Xs]
p(f'T(10) check: tr(t^A t^A)/45 = {np.real(sum(np.trace(t@t) for t in tvec))/45:.4f} (1)')
# orthonormal basis of traceless symmetric matrices
sym = []
for i in range(N):
    for j in range(i, N):
        E = np.zeros((N, N))
        if i == j: E[i, i] = 1
        else: E[i, j] = E[j, i] = 1/math.sqrt(2)
        sym.append(E)
Sm = np.array([E.ravel() for E in sym]).T
trv = np.eye(N).ravel()
Sm = Sm - np.outer(trv, trv@Sm)/N
q, r = np.linalg.qr(Sm); q = q[:, np.abs(np.diag(r)) > 1e-10]
e = [q[:, k].reshape(N, N) for k in range(q.shape[1])]
e = [(E + E.T)/2 for E in e]
d = len(e)
G = np.array([[np.trace(a@b) for b in e] for a in e])
p(f'54 basis: dim {d}, Gram deviation {abs(G - np.eye(d)).max():.1e}')
th54 = []
for X in Xs:
    Th = np.array([[np.trace(e[a]@(X@e[b] - e[b]@X)) for b in range(d)] for a in range(d)])
    th54.append(1j*Th)
T54 = np.real(sum(np.trace(t@t) for t in th54))/45
C254 = np.real(sum(t@t for t in th54))
p(f'T(54) = {T54:.4f} (12); C2(54) = {C254[0,0]:.4f} (10), off-diagonal {abs(C254 - C254[0,0]*np.eye(d)).max():.1e}')
Id = np.eye(d)
Sd = np.einsum('ab,cd->abcd', Id, Id) + np.einsum('ac,bd->abcd', Id, Id) + np.einsum('ad,bc->abcd', Id, Id)
E4 = np.array(e)
Pab = np.einsum('aij,bjk->abik', E4, E4)                                   # (e_a e_b)_{ik}
Tr4 = (Pab.reshape(d*d, N*N) @ Pab.transpose(0, 1, 3, 2).reshape(d*d, N*N).T).reshape(d, d, d, d)   # tr(e_a e_b e_c e_d)
Q2 = 8*(Tr4 + np.einsum('acbd->abcd', Tr4) + np.einsum('abdc->abcd', Tr4))
Q1 = 2*Sd                       # V = (l1/4)(tr Phi^2)^2 -> 2 l1 S ;  V = (l2/4) tr Phi^4 -> (l2/4) Q2
Q2 = Q2/4
basisT = np.array([Q1.ravel(), Q2.ravel()]).T
def project(T):
    c, res, *_ = np.linalg.lstsq(basisT, T.ravel(), rcond=None)
    resid = np.linalg.norm(basisT@c - T.ravel())/max(1e-300, np.linalg.norm(T))
    return c, resid
# beta as a polynomial: evaluate the tensors on the basis
Ag = beta_tensor(np.zeros((d,)*4), th54, C254[0, 0])[2]
cA, rA = project(Ag)
def L2_of(l1, l2):
    lam = l1*Q1 + l2*Q2
    T1 = np.tensordot(lam, lam, axes=([2, 3], [0, 1]))
    return T1 + np.einsum('acbd->abcd', T1) + np.einsum('adbc->abcd', T1)
c11, r11 = project(L2_of(1, 0)); c22, r22 = project(L2_of(0, 1)); cpl, rpl = project(L2_of(1, 1))
c12 = cpl - c11 - c22
p(f'projection residuals: A {rA:.1e}, L2 {max(r11, r22, rpl):.1e}')
p(f'16 pi^2 beta_l1 = {c11[0]:.4f} l1^2 + {c12[0]:.4f} l1 l2 + {c22[0]:.4f} l2^2 - {12*C254[0,0]:.1f} g^2 l1 + {3*cA[0]:.4f} g^4')
p(f'16 pi^2 beta_l2 = {c11[1]:.4f} l1^2 + {c12[1]:.4f} l1 l2 + {c22[1]:.4f} l2^2 - {12*C254[0,0]:.1f} g^2 l2 + {3*cA[1]:.4f} g^4')
C2v = C254[0, 0]
def F(rv, b0):
    r1, r2 = rv
    f1 = c11[0]*r1**2 + c12[0]*r1*r2 + c22[0]*r2**2 - 12*C2v*r1 + 3*cA[0] + 2*b0*r1
    f2 = c11[1]*r1**2 + c12[1]*r1*r2 + c22[1]*r2**2 - 12*C2v*r2 + 3*cA[1] + 2*b0*r2
    return np.array([f1, f2])
def jac(rv, b0, h=1e-7):
    Jm = np.zeros((2, 2))
    for k in range(2):
        dv = np.zeros(2); dv[k] = h
        Jm[:, k] = (F(rv + dv, b0) - F(rv - dv, b0))/(2*h)
    return Jm
xmin, xmax = 1/N, (1 + (N-1)**3)/((N-1)*N**2)
p(f'boundedness of (l1/4)(trPhi^2)^2 + (l2/4)trPhi^4 on traceless Phi: l1 + x l2 > 0 for x in [{xmin:.4f}, {xmax:.4f}]')
rng = np.random.default_rng(77005)
for b0 in (34/3, 2.0, 67/6, 29.33):
    sols = []
    for _ in range(400):
        x0 = rng.normal(scale=3, size=2)
        s, info, ier, msg = fsolve(F, x0, args=(b0,), full_output=True)
        if ier == 1 and np.linalg.norm(F(s, b0)) < 1e-9 and not any(np.linalg.norm(s - t) < 1e-6 for t in sols):
            sols.append(s)
    p(f'--- b0 = {b0:.3f}: {len(sols)} real fixed points')
    for s in sols:
        bounded = (s[0] + xmin*s[1] > 0) and (s[0] + xmax*s[1] > 0)
        ev = np.linalg.eigvals(jac(s, b0))
        p(f'    r1 = {s[0]:+.5f}, r2 = {s[1]:+.5f} (c4 > 0: {s[1] > 0}); bounded: {bounded}; '
          f'stability eigenvalues {np.round(ev, 3)} (negative = UV-attractive)')
OUT.write_text('\n'.join(log) + '\n', encoding='utf-8')

# ---------- stage 2: exact elimination (resultant) and a scan in b0, with the coefficients above as rationals
import sympy as sy
from fractions import Fraction
def rat(x): return sy.Rational(Fraction(float(x)).limit_denominator(1000))
co = {k: rat(v) for k, v in (('a11', c11[0]), ('a12', c12[0]), ('a22', c22[0]), ('b11', c11[1]), ('b12', c12[1]),
                              ('b22', c22[1]), ('A1', 3*cA[0]), ('A2', 3*cA[1]))}
p('stage 2 rational coefficients: ' + ', '.join(f'{k} = {v}' for k, v in co.items()) + f'; 12 C2 = {12*C2v:.0f}')
r1s, r2s, B0 = sy.symbols('r1 r2 B0', real=True)
F1s = co['a11']*r1s**2 + co['a12']*r1s*r2s + co['a22']*r2s**2 - 120*r1s + co['A1'] + 2*B0*r1s
F2s = co['b11']*r1s**2 + co['b12']*r1s*r2s + co['b22']*r2s**2 - 120*r2s + co['A2'] + 2*B0*r2s
def real_fixed_points(b0v):
    f1, f2 = F1s.subs(B0, b0v), F2s.subs(B0, b0v)
    res = sy.Poly(sy.resultant(f1, f2, r1s), r2s)
    out = []
    for rt in res.nroots(n=30):
        if abs(sy.im(rt)) > 1e-12: continue
        r2v = float(sy.re(rt))
        cands = sy.Poly(f2.subs(r2s, r2v), r1s).nroots(n=30) if sy.degree(f2, r1s) > 0 else []
        cands += sy.Poly(f1.subs(r2s, r2v), r1s).nroots(n=30)
        for c in cands:
            if abs(sy.im(c)) > 1e-9: continue
            r1v = float(sy.re(c))
            if abs(float(f1.subs({r1s: r1v, r2s: r2v}))) < 1e-6 and abs(float(f2.subs({r1s: r1v, r2s: r2v}))) < 1e-6:
                if not any(abs(r1v - u) < 1e-6 and abs(r2v - w) < 1e-6 for u, w in out):
                    out.append((r1v, r2v))
    return out
for b0v in (sy.Rational(34, 3), sy.Rational(67, 6), 2, 0, -2, -5, -10, -20):
    fps = real_fixed_points(b0v)
    desc = '; '.join(f'(r1 {u:+.4f}, r2 {w:+.4f}, c4>0 {w > 0}, bounded {(u + xmin*w > 0) and (u + xmax*w > 0)})' for u, w in fps)
    p(f'stage 2 b0 = {float(b0v):+7.3f}: {len(fps)} real fixed points {desc}')
# smallest |b0| at which a real fixed point appears (bisection on the count)
lo, hi = -40.0, 34/3
def count(b): return len(real_fixed_points(sy.Rational(Fraction(b).limit_denominator(10000))))
if count(lo) > 0 and count(hi) == 0:
    for _ in range(30):
        mid = (lo + hi)/2
        if count(mid) > 0: lo = mid
        else: hi = mid
    p(f'stage 2 real fixed points of the truncated 54 system exist only for b0 <= {lo:.3f} (asymptotic freedom of the gauge coupling needs b0 > 0)')
else:
    p(f'stage 2 count at b0 = {lo}: {count(lo)}, at {hi:.3f}: {count(hi)} (no bisection)')
OUT.write_text('\n'.join(log) + '\n', encoding='utf-8')

# ---------- stage 3: a truncation-independent necessary condition
# In any SO(10) theory containing this 54, the one-loop beta of the 54-direction quartic receives, besides the terms
# above, only (1/32 pi^2) Tr_other[(M_other^2(Phi))^2] >= 0 from portal couplings (Tr(V'')^2 over all scalars is a sum
# of squares), and the gauge part is fixed by the 54 and SO(10). Writing B_r(Phi) = (trPhi^2)^2 [F1 + x F2]/4 with
# x = trPhi^4/(trPhi^2)^2 in [xmin, xmax], a fixed flow needs F1 + x F2 + (portal part >= 0) = 0 for every x, hence
# F1(r) + x F2(r) <= 0 for all x in [xmin, xmax]. Test: m(b0) = min_r max_{x in {xmin, xmax}} (F1 + x F2).
from scipy.optimize import minimize
def worst(rv, b0):
    f = F(rv, b0)
    return max(f[0] + xmin*f[1], f[0] + xmax*f[1])
def m_of(b0):
    best = np.inf
    for _ in range(60):
        x0 = rng.normal(scale=2, size=2)
        res = minimize(worst, x0, args=(b0,), method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 20000})
        best = min(best, res.fun)
    return best
def m_dir(b0, x):
    # min over r of F1 + x F2 (a quadratic in r)
    best = np.inf
    for _ in range(20):
        res = minimize(lambda rv: F(rv, b0)[0] + x*F(rv, b0)[1], rng.normal(size=2), method='Nelder-Mead',
                       options={'xatol': 1e-11, 'fatol': 1e-12, 'maxiter': 20000})
        best = min(best, res.fun)
    return best
for b0 in (34/3, 67/6, 2.0, 0.0):
    p(f'stage 3 b0 = {b0:+.3f}: min_r (F1 + xmax F2) = {m_dir(b0, xmax):+.4f}; min_r (F1 + xmin F2) = {m_dir(b0, xmin):+.4f}; '
      f'min_r max_x = {m_of(b0):+.4f}  (> 0 excludes a one-loop fixed flow for ANY portals)')
lo, hi = -10.0, 34/3
for _ in range(50):
    mid = (lo + hi)/2
    if m_of(mid) > 0: hi = mid
    else: lo = mid
p(f'stage 3 the necessary condition fails (no one-loop TAF fixed flow for the 54, whatever else is in the theory) for b0 > {hi:.3f}')
OUT.write_text('\n'.join(log) + '\n', encoding='utf-8')
