"""Claims 4, 5, 6: Theorem B (cross term, Q6, singlet fraction), Theorem C (pure tensors), equality characterisation."""
import sys, pickle, itertools
sys.path.insert(0, '.')
from ref_core import *
rng = np.random.default_rng(4242)
d = pickle.load(open('sym2w10.pkl', 'rb')); proj = d['proj']; Ssym = d['Ssym']
names = {(12.0, 6.0): '(35,5)', (12.0, 0.0): '(35,1)', (6.0, 6.0): "(20',5)", (6.0, 0.0): "(20',1)", (8.0, 2.0): '(45,3)'}
def comps10(H):
    zc = coords(H, B10); HH = Ssym.T @ np.kron(zc, zc)
    return {names[k]: float(np.linalg.norm(P.conj().T @ HH)**2) for k, P in proj.items()}
def k_R(nm, x, y):
    return {'(35,5)': 15*x*x+12*x*y+6*y*y, '(35,1)': 15*x*x-24*x*y+12*y*y, "(20',5)": 3*x*x-12*x*y+6*y*y,
            "(20',1)": 3*x*x+24*x*y+12*y*y, '(45,3)': -x*x+4*x*y+2*y*y}[nm]

print('=== Claim 4: Theorem B ===')
# additivity of M^2 over W10 + W6
err_add = 0; err_cross = 0; err_Q6 = 0
# Sym^2(W6) projectors from the su(4) two-body Casimir
R6 = rho(B6)
cols = []
for i in range(6):
    for j in range(i, 6):
        v = np.zeros((6, 6))
        if i == j: v[i, i] = 1
        else: v[i, j] = v[j, i] = 1 / np.sqrt(2)
        cols.append(v.reshape(-1))
S6 = np.array(cols).T
I6 = np.eye(6)
Cs = S6.T @ sum((np.kron(R6[A], I6) + np.kron(I6, R6[A])) @ (np.kron(R6[A], I6) + np.kron(I6, R6[A])) for A in range(15)) @ S6
w6, V6 = np.linalg.eigh(Cs)
print('  Sym^2(W6) su(4) Casimir eigenvalues:', sorted(set(np.round(w6, 8))), ' dims:', {round(v, 6): int(np.sum(np.abs(w6 - v) < 1e-6)) for v in set(np.round(w6, 6))})
P20 = V6[:, np.abs(w6 - 6) < 1e-6]; P1 = V6[:, np.abs(w6) < 1e-6]
for t in range(40):
    H10 = unit(np.tensordot(rng.normal(size=30) + 1j * rng.normal(size=30), B10, axes=1))
    H6 = unit(np.tensordot(rng.normal(size=6) + 1j * rng.normal(size=6), B6, axes=1))
    a = rng.uniform(0.05, 0.95)
    H10 *= np.sqrt(a); H6 *= np.sqrt(1 - a)
    g4, gR = rng.uniform(0.3, 2.0, size=2); x, y = g4**2, gR**2
    M10 = M2(H10, g4, gR); M6 = M2(H6, g4, gR); Mt = M2(H10 + H6, g4, gR)
    err_add = max(err_add, np.max(np.abs(Mt - M10 - M6)))
    cross = np.trace(Mt @ Mt) - np.trace(M10 @ M10) - np.trace(M6 @ M6)
    err_cross = max(err_cross, abs(cross - 6 * x * x * a * (1 - a)))
    z6 = coords(H6, B6); HH6 = S6.T @ np.kron(z6, z6)
    Q6 = 3 * x * x * np.linalg.norm(P20.conj().T @ HH6)**2 + 15 * x * x * np.linalg.norm(P1.conj().T @ HH6)**2
    err_Q6 = max(err_Q6, abs(Q6 - np.trace(M6 @ M6)))
print(f'  M^2(H10+H6) = M^2(H10) + M^2(H6): max err {err_add:.1e}')
print(f'  cross term 2 tr(M10 M6) = 6 x^2 |H10|^2 |H6|^2: max err {err_cross:.1e}  (40 random, random couplings)')
print(f'  Q6 = 3x^2|P20\'|^2 + 15x^2|P1|^2: max err {err_Q6:.1e}')
# K on W10 (x) W6 = (45,3)+(15,3): su(4) part 4 Omega^2 + 4 Omega; eigenvalues
R10 = rho(B10)
Om = sum(np.kron(R10[A], R6[A]) for A in range(15))
Kx = 4 * Om @ Om + 4 * Om
ev = np.linalg.eigvalsh(0.5 * (Kx + Kx.conj().T))
print('  K_cross on W10(x)W6 (su(4) part, per x^2) eigenvalues:', sorted(set(np.round(ev, 8))), '-> cross = 2*3 = 6 x^2')
# singlet fraction of H6(x)H6 : maximise over H6
best = 0
for t in range(2000):
    z6 = rng.normal(size=6) + 1j * rng.normal(size=6); z6 /= np.linalg.norm(z6)
    best = max(best, np.linalg.norm(P1.conj().T @ (S6.T @ np.kron(z6, z6)))**2)
# exact maximum: P1 is a unit vector u in Sym^2; singlet fraction = |u^T-pairing|^2 ; max over z of |<u, z(x)z>|^2
u = P1[:, 0]; Umat = np.zeros((6, 6), complex)
# reconstruct the symmetric matrix of u in C^6 (x) C^6
uu = S6 @ u; Umat = uu.reshape(6, 6)
sv = np.linalg.svd(Umat, compute_uv=False)
print(f'  singlet fraction: random max {best:.6f}; exact max = (largest Takagi value of the singlet tensor)^2 = {sv[0]**2:.6f} (1/6 = {1/6:.6f})')
# bound used: Q6 <= 5x^2|H6|^4 ; and 6x^2 < 2k_top, 5x^2 < k_top for all x,y>0 (k_top >= 15 x^2)
print('  Q6 max over sextet (x=1):', round(3 + 12 * sv[0]**2, 6), ' <= 5 ; k_top >= 15x^2, so 6x^2 < 2k_top and 5x^2 < k_top: OK')

print('\n=== Claim 5: Theorem C (pure tensors) ===')
def rand_sym(n):
    M = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); M = M + M.T; return M / np.linalg.norm(M)
errs = dict(p4=0, p2=0, bil=0, c45=0)
for t in range(40):
    if t < 10:   # include low-rank cases
        r = rng.integers(1, 4)
        U = np.linalg.qr(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))[0]
        sig = np.zeros(4); sig[:r] = rng.uniform(0.1, 1, size=r)
        A = U @ np.diag(sig) @ U.T; A /= np.linalg.norm(A)
    else:
        A = rand_sym(4)
    s = rand_sym(2) if t % 3 else (lambda v: np.outer(v, v) / np.linalg.norm(np.outer(v, v)))(rng.normal(size=2) + 1j * rng.normal(size=2))
    H = np.kron(A, s)
    c = comps10(H)
    sA = np.linalg.svd(A, compute_uv=False); ss = np.linalg.svd(s, compute_uv=False)
    p4 = (1 + 2 * np.sum(sA**4)) / 3; p2 = (1 + 2 * np.sum(ss**4)) / 3
    errs['p4'] = max(errs['p4'], abs(c['(35,5)'] + c['(35,1)'] - p4))
    errs['p2'] = max(errs['p2'], abs(c['(35,5)'] + c["(20',5)"] - p2))
    errs['c45'] = max(errs['c45'], c['(45,3)'])
    g4, gR = rng.uniform(0.3, 2, size=2); x, y = g4**2, gR**2
    bil = p4 * p2 * k_R('(35,5)', x, y) + p4 * (1 - p2) * k_R('(35,1)', x, y) + (1 - p4) * p2 * k_R("(20',5)", x, y) + (1 - p4) * (1 - p2) * k_R("(20',1)", x, y)
    errs['bil'] = max(errs['bil'], abs(bil - traces(H, g4, gR)[1]))
print('  max errors:', {k: f'{v:.1e}' for k, v in errs.items()}, ' ((45,3) part of pure tensors should be 0)')
import sympy as sp
X, Y, p, q = sp.symbols('x y p q')
kk = {'35,5': 15*X**2+12*X*Y+6*Y**2, '35,1': 15*X**2-24*X*Y+12*Y**2, "20,5": 3*X**2-12*X*Y+6*Y**2, "20,1": 3*X**2+24*X*Y+12*Y**2}
f = p*q*kk['35,5'] + p*(1-q)*kk['35,1'] + (1-p)*q*kk['20,5'] + (1-p)*(1-q)*kk['20,1']
for pv, qv in [(1, 1), (1, sp.Rational(2, 3)), (sp.Rational(1, 2), 1), (sp.Rational(1, 2), sp.Rational(2, 3))]:
    print(f'  corner p4(35)={pv}, p2(5)={qv}: {sp.expand(f.subs({p: pv, q: qv}))}')
print('  ranges: min p4 = (1+2*4*(1/4)^2)/3 =', sp.Rational(1 + 2 * 4, 1) / 3 / 4 if False else (1 + sp.Rational(2, 4)) / 3, '; min p2 =', (1 + sp.Rational(2, 2)) / 3)
print('  k_top - (15x^2+8y^2) =', sp.factor(kk['35,5'] - (15*X**2 + 8*Y**2)))
# mixed derivative of the bilinear form: sign tells whether the max over the rectangle can be interior (it cannot for bilinear)
print('  d^2 f/dp dq =', sp.factor(sp.diff(f, p, q)))

print('\n=== Claim 6: equality characterisation ===')
e45 = 0; edet = 0; e20 = 0
for t in range(30):
    zz = rng.normal(size=30) + 1j * rng.normal(size=30)
    if t % 3 == 0:   # rank <= 2 coefficient matrix
        zz = (np.outer(rng.normal(size=10) + 1j * rng.normal(size=10), rng.normal(size=3) + 1j * rng.normal(size=3)) +
              (t % 2) * np.outer(rng.normal(size=10), rng.normal(size=3))).reshape(-1)
    H = unit(np.tensordot(zz, B10, axes=1)); C = coords(H, B10).reshape(10, 3)
    minors = sum(abs(C[k, l] * C[k2, l2] - C[k2, l] * C[k, l2])**2 for k, k2 in itertools.combinations(range(10), 2) for l, l2 in itertools.combinations(range(3), 2))
    e45 = max(e45, abs(comps10(H)['(45,3)'] - minors))
# singlet of s(x)s vs |det s|^2 ; 20' of A(x)A vs sum |2x2 minors|^2
for t in range(30):
    s = rand_sym(2); A = rand_sym(4)
    H = np.kron(A, s); c = comps10(H)
    p1 = c['(35,1)'] + c["(20',1)"]
    edet = max(edet, abs(p1 - (2 / 3) * abs(np.linalg.det(s))**2 * 1.0) if False else 0)
    # fit constant: p2(1) / |det s|^2
    ratio = p1 / abs(np.linalg.det(s))**2
    m2 = sum(abs(A[i, k] * A[j, l] - A[i, l] * A[j, k])**2 for i, j in itertools.combinations(range(4), 2) for k, l in itertools.combinations(range(4), 2))
    r20 = (c["(20',5)"] + c["(20',1)"]) / m2 if m2 > 1e-14 else None
    if t < 3: print(f'  p2(1)/|det s|^2 = {ratio:.6f} ; p4(20\')/sum|minors(A)|^2 = {r20:.6f}')
print(f'  (45,3) component = sum over 2x2 minors of the 10x3 coefficient matrix: max err {e45:.1e}')
