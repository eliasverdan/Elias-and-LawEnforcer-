"""Independent check of the referee's M1 (29 Oct 2026, post-referee): do the 54's quartics have a one-loop fixed flow?

Written without reading or importing referee_checks/r5_taf54_truncated.py; only its stated coefficients are compared at
the end. Method: the one-loop beta of the potential from the Landau-gauge Coleman-Weinberg form,
    16 pi^2 beta_V = (1/2) Tr V''^2 + (3/2) Tr M_V^4 - 12 g^2 C2(54) V,
validated first on an SU(2) doublet (expected 24 l^2 - 9 g^2 l + 9 g^4/8). Generators normalised to T(10) = 1.
V = (l1/4)(tr Phi^2)^2 + (l2/4) tr Phi^4 on the real traceless 54. NC convention: dg/dt = -b0 g^3/16pi^2.
"""
import sys, math
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / 'scripts' / '_deps'))
import numpy as np
from scipy.optimize import minimize
import sympy as sp

rng = np.random.default_rng(29102026)
out = []
def p(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

def fit_quartic(fun, basis_funs, dim_sampler, n=12):
    X, y = [], []
    for _ in range(n):
        ph = dim_sampler()
        X.append([b(ph) for b in basis_funs]); y.append(fun(ph))
    X, y = np.array(X), np.array(y)
    c, res, *_ = np.linalg.lstsq(X, y, rcond=None)
    return c, float(np.max(np.abs(X@c - y)) / max(1, np.max(np.abs(y))))

# ---- control: SU(2) doublet as 4 real fields, V = (l/4)(phi^2)^2
def su2_real_generators():
    s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
    gens = []
    for t in s:
        T = t/2                                   # hermitian, on C^2; act on R^4 = (Re, Im)
        A = -1j*T                                  # anti-hermitian: dH = A H
        gens.append(np.block([[A.real, -A.imag], [A.imag, A.real]]))
    return gens
G2 = su2_real_generators()
def beta_doublet(ph):
    l = 1.0; g = 1.0
    n2 = ph@ph
    H = l*(n2*np.eye(4) + 2*np.outer(ph, ph))
    M2 = np.array([[g**2*(Ga@ph)@(Gb@ph) for Gb in G2] for Ga in G2])
    V = l/4*n2**2
    C2 = 0.75
    return 0.5*np.trace(H@H) + 1.5*np.trace(M2@M2) - 12*g**2*C2*V
# separate the l^2, g^2 l, g^4 pieces by evaluating with (l, g) variants
def beta_doublet_lg(ph, l, g):
    n2 = ph@ph
    H = l*(n2*np.eye(4) + 2*np.outer(ph, ph))
    M2 = np.array([[g**2*(Ga@ph)@(Gb@ph) for Gb in G2] for Ga in G2])
    return 0.5*np.trace(H@H) + 1.5*np.trace(M2@M2) - 12*g**2*0.75*(l/4*n2**2)
ph = rng.normal(size=4); q = (ph@ph)**2/4
a1 = beta_doublet_lg(ph, 1, 0)/q; a3 = beta_doublet_lg(ph, 0, 1)/q
a2 = (beta_doublet_lg(ph, 1, 1)/q - a1 - a3)
p(f'control SU(2) doublet: 16pi^2 beta_l = {a1:.4f} l^2 + ({a2:.4f}) g^2 l + {a3:.4f} g^4   (expected 24, -9, 1.125)')

# ---- the 54 of SO(10)
N = 10
basis = []
for i in range(N):
    for j in range(i+1, N):
        E = np.zeros((N, N)); E[i, j] = E[j, i] = 1/math.sqrt(2); basis.append(E)
D = []
for i in range(N-1):
    d = np.zeros(N); d[i] = 1; d[i+1] = -1; D.append(d)
Q, _ = np.linalg.qr(np.array(D).T)                # orthonormal basis of traceless diagonals
for k in range(N-1):
    basis.append(np.diag(Q[:, k]))
B = np.array(basis)                               # 54 x 10 x 10, orthonormal under tr(XY)
assert B.shape[0] == 54 and np.allclose(np.einsum('aij,bji->ab', B, B), np.eye(54))
gens = []
for i in range(N):
    for j in range(i+1, N):
        t = np.zeros((N, N)); t[i, j] = 1/math.sqrt(2); t[j, i] = -1/math.sqrt(2); gens.append(t)
gens = np.array(gens)                             # 45 real antisymmetric, tr(t t^T) = 1  <=>  T(10) = 1
def ad54(t):                                      # matrix of X -> [t, X] on the 54 basis
    return np.einsum('aij,bji->ab', B, np.einsum('ij,bjk->bik', t, B) - np.einsum('bij,jk->bik', B, t))
AD = np.array([ad54(t) for t in gens])
C2 = -np.einsum('Aab,Abc->ac', AD, AD)
p(f'C2(54) from the generators: {np.mean(np.diag(C2)):.6f} (spread {np.ptp(np.diag(C2)):.1e}); expected 10')
def rand54():
    c = rng.normal(size=54); return np.einsum('a,aij->ij', c, B)
def hessians(Phi):
    tP = np.einsum('aij,ji->a', B, Phi)           # tr(Phi E_a)
    n2 = np.trace(Phi@Phi); P2 = Phi@Phi
    H1 = 2*np.outer(tP, tP) + n2*np.eye(54)       # Hessian of (tr Phi^2)^2 / 4
    H2 = (np.einsum('bij,jk,aki->ab', B, P2, B) + np.einsum('ij,bjk,kl,ali->ab', Phi, B, Phi, B)
          + np.einsum('ij,bjk,aki->ab', P2, B, B))  # Hessian of tr Phi^4 / 4
    return H1, H2
def gaugeM2(Phi):
    C = np.einsum('Aij,jk->Aik', gens, Phi) - np.einsum('ij,Ajk->Aik', Phi, gens)
    return np.einsum('Aij,Bji->AB', C, C)         # M^2_AB / g^2 = tr([t_A,Phi][t_B,Phi])
p1 = lambda F: np.trace(F@F)**2/4
p2 = lambda F: np.trace(F@F@F@F)/4
pieces = {
    'l1^2':  lambda F: 0.5*np.trace(hessians(F)[0]@hessians(F)[0]),
    'l1 l2': lambda F: np.trace(hessians(F)[0]@hessians(F)[1]),
    'l2^2':  lambda F: 0.5*np.trace(hessians(F)[1]@hessians(F)[1]),
    'g^4':   lambda F: 1.5*np.trace(gaugeM2(F)@gaugeM2(F)),
}
coef = {}
for k, f in pieces.items():
    c, r = fit_quartic(f, [p1, p2], rand54)
    coef[k] = c
    p(f'  {k:6s}: contributes {c[0]:+9.4f} to 16pi^2 beta_1 and {c[1]:+9.4f} to 16pi^2 beta_2   (fit residual {r:.1e})')
anom = 12*10.0
p(f'  g^2 l_i : -12 C2 = {-anom:.1f} on each')
b1 = lambda r1, r2, b0: coef['l1^2'][0]*r1**2 + coef['l1 l2'][0]*r1*r2 + coef['l2^2'][0]*r2**2 - anom*r1 + coef['g^4'][0]
b2 = lambda r1, r2, b0: coef['l1^2'][1]*r1**2 + coef['l1 l2'][1]*r1*r2 + coef['l2^2'][1]*r2**2 - anom*r2 + coef['g^4'][1]
ref = {'beta1': (124, 44.8, 3.18, 18), 'beta2': (0, 24, 25.4, 60)}
p(f'  referee r5 (as quoted): 16pi^2 b1 = 124 l1^2 + 44.8 l1 l2 + 3.18 l2^2 - 120 g^2 l1 + 18 g^4;'
  f' 16pi^2 b2 = 24 l1 l2 + 25.4 l2^2 - 120 g^2 l2 + 60 g^4')
# fixed flows: F_i = bhat_i + 2 b0 r_i = 0
r1s, r2s, b0s = sp.symbols('r1 r2 b0', real=True)
nz = lambda x: sp.nsimplify(round(float(x), 10), rational=True)
F1 = nz(coef['l1^2'][0])*r1s**2 + nz(coef['l1 l2'][0])*r1s*r2s + nz(coef['l2^2'][0])*r2s**2 + (2*b0s - 120)*r1s + nz(coef['g^4'][0])
F2 = nz(coef['l1^2'][1])*r1s**2 + nz(coef['l1 l2'][1])*r1s*r2s + nz(coef['l2^2'][1])*r2s**2 + (2*b0s - 120)*r2s + nz(coef['g^4'][1])
res = sp.Poly(sp.resultant(F1, F2, r1s), r2s)
def n_real_solutions(b0v):
    R = sp.Poly(res.as_expr().subs(b0s, b0v), r2s)
    cnt = 0
    for rt in np.roots([float(c) for c in R.all_coeffs()]):
        if abs(rt.imag) < 1e-9:
            r2v = rt.real
            f2 = sp.Poly(F2.subs({b0s: b0v, r2s: r2v}), r1s)
            for r1v in np.roots([float(c) for c in f2.all_coeffs()]) if f2.degree() > 0 else []:
                if abs(r1v.imag) < 1e-7 and abs(float(F1.subs({b0s: b0v, r1s: r1v.real, r2s: r2v}))) < 1e-5:
                    cnt += 1
    return cnt
for b0v in (34/3, 67/6, 2.0, 0.0, -2.0, -2.2, -3.0, -7.3333):
    p(f'  b0 = {b0v:+8.4f}: real fixed flows of (r1, r2): {n_real_solutions(b0v)}')
lo, hi = -3.0, -2.0
for _ in range(40):
    mid = (lo + hi)/2
    if n_real_solutions(mid) > 0: lo = mid
    else: hi = mid
p(f'  threshold: real fixed flows exist only for b0 <= {lo:.4f} (referee: -2.187)')
# portal-independent condition: need F1 + x F2 <= 0 for all x in [1/10, 73/90]
def worst(r, b0v):
    f1 = b1(r[0], r[1], b0v) + 2*b0v*r[0]; f2 = b2(r[0], r[1], b0v) + 2*b0v*r[1]
    return max(f1 + 0.1*f2, f1 + 73/90*f2)
for b0v in (34/3, 2.0, 0.0):
    best = min((minimize(lambda r: worst(r, b0v), x0, method='Nelder-Mead',
                         options={'xatol': 1e-10, 'fatol': 1e-10, 'maxiter': 20000}) for x0 in rng.normal(scale=2, size=(40, 2))),
               key=lambda m: m.fun)
    p(f'  b0 = {b0v:+.3f}: min over r of max over x of (F1 + x F2) = {best.fun:+.3f} at r = {np.round(best.x, 4)}')
xs = np.linspace(0.1, 73/90, 5)
p(f'  x range check: tr Phi^4/(tr Phi^2)^2 over random 54s spans {min(np.trace(np.linalg.matrix_power(F,4))/np.trace(F@F)**2 for F in (rand54() for _ in range(2000))):.3f}'
  f'-{max(np.trace(np.linalg.matrix_power(F,4))/np.trace(F@F)**2 for F in (rand54() for _ in range(2000))):.3f} (bounds 0.100-0.811)')
(HERE / 'snc_taf54_check_output.txt').write_text('\n'.join(out) + '\n', encoding='utf-8')
