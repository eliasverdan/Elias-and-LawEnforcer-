"""Claims 1 and 2: special-point traces; operator identity; Sym^2(W10) decomposition and k_R table."""
import sys
sys.path.insert(0, '.')
from ref_core import *
import sympy as sp

rng = np.random.default_rng(12345)
print('=== Claim 1: special points at g4 = gR = 1 and D5 polynomial ===')
c3 = e4(3); nu = np.kron(e4(3), e2(0))
D5 = np.outer(nu, nu)
z = (np.kron(e4(0), e2(0)) + np.kron(e4(1), e2(1))) / np.sqrt(2)
E = np.outer(z, z)
S8 = np.eye(8) / np.sqrt(8)
Sinv = unit(np.kron(np.outer(c3, c3), np.eye(2)))
R2c = unit(np.kron(np.outer(e4(0), e4(0)) + np.outer(e4(1), e4(1)), np.outer(e2(0), e2(0))))
for nm, H in [('D5', D5), ('S-inv', Sinv), ('rank-2 colour', R2c), ('S8', S8), ('E', E)]:
    t2, t4 = traces(H)
    h10 = np.linalg.norm(coords(H, B10))**2; h6 = np.linalg.norm(coords(H, B6))**2
    print(f'  {nm:14s} |H|={np.linalg.norm(H):.6f}  trM2={t2:.10f}  trM4={t4:.10f}   |H10|^2={h10:.4f} |H6|^2={h6:.4f}')
# polynomial fit for D5 and S-inv: tr M^4 = a x^2 + b xy + c y^2
for nm, H in [('D5', D5), ('S-inv', Sinv)]:
    rows, rhs = [], []
    for (g4, gR) in [(1, 1), (0.7, 1.3), (1.2, 0.5), (0.9, 2.1), (1.5, 0.3)]:
        x, y = g4**2, gR**2
        rows.append([x * x, x * y, y * y]); rhs.append(traces(H, g4, gR)[1])
    sol, res, *_ = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)
    print(f'  {nm}: tr M^4 = {sol[0]:.10f} x^2 + {sol[1]:.10f} xy + {sol[2]:.10f} y^2 ; residual {np.max(np.abs(np.array(rows)@sol-np.array(rhs))):.1e}')
# D5 mass spectrum
ev = np.linalg.eigvalsh(M2(D5, 1, 1))
print('  D5 M^2 eigenvalues at g=1:', np.round(ev[ev > 1e-9], 8))
for (g4, gR) in [(1.06, 1), (1, 1.2), (1.2, 1)]:
    print(f'  D5 tr M^4 at (g4,gR)=({g4},{gR}): {traces(D5, g4, gR)[1]:.6f}')
# tr M^2 Casimir check on random decuplet / sextet
H10 = unit(np.tensordot(rng.normal(size=30) + 1j * rng.normal(size=30), B10, axes=1))
H6 = unit(np.tensordot(rng.normal(size=6) + 1j * rng.normal(size=6), B6, axes=1))
print('  random decuplet tr M^2 (g=1):', round(traces(H10)[0], 10), ' random sextet:', round(traces(H6)[0], 10))
print('  random decuplet tr M^2 (g4=0.7,gR=1.3): ', round(traces(H10, 0.7, 1.3)[0], 10), ' vs 9x+4y =', 9 * .49 + 4 * 1.69)

print('\n=== Claim 2a: operator identity sum_AB r_A r_B (x) r_B r_A = Omega^2 + (1/2) C_adj Omega ===')
for nm, B in (('su(4)', T4), ('su(2)', T2)):
    f = struct_consts(B)
    Cadj = np.einsum('acd,bcd->ab', f, f)
    print(f'  {nm}: f_acd f_bcd = {np.round(Cadj[0,0],10)} * delta (offdiag max {np.max(np.abs(Cadj - Cadj[0,0]*np.eye(len(B)))):.1e})')
# test the identity in several representations: fundamental (x) fundamental, W10 (x) W10 (su4 part, su2 part), W10 (x) W6
R10 = rho(B10); R6 = rho(B6)
def check_identity(Ra, Rb, idx, Cadj):
    da, db = Ra.shape[1], Rb.shape[1]
    lhs = sum(np.kron(Ra[A] @ Ra[Bi], Rb[Bi] @ Rb[A]) for A in idx for Bi in idx)
    Om = sum(np.kron(Ra[A], Rb[A]) for A in idx)
    rhs = Om @ Om + 0.5 * Cadj * Om
    return np.max(np.abs(lhs - rhs)), np.max(np.abs(lhs - (Om @ Om - 0.5 * Cadj * Om)))
idx4 = list(range(15)); idx2 = list(range(15, 18))
print('  W10(x)W10, su(4): |LHS-RHS(+)| = %.1e, |LHS-RHS(-)| = %.1e' % check_identity(R10, R10, idx4, 4.0))
print('  W10(x)W10, su(2): |LHS-RHS(+)| = %.1e, |LHS-RHS(-)| = %.1e' % check_identity(R10, R10, idx2, 2.0))
print('  W10(x)W6,  su(4): |LHS-RHS(+)| = %.1e, |LHS-RHS(-)| = %.1e' % check_identity(R10, R6, idx4, 4.0))
# Hermiticity of rho
print('  rho_A Hermitian on W10:', all(np.allclose(r, r.conj().T) for r in R10), '; on W6:', all(np.allclose(r, r.conj().T) for r in R6))

print('\n=== Claim 2b: Sym^2(W10) decomposition, multiplicity-freeness, k_R ===')
N = 30
# isometric basis of Sym^2(C^30) in C^900
cols = []
for i in range(N):
    for j in range(i, N):
        v = np.zeros((N, N))
        if i == j: v[i, i] = 1
        else: v[i, j] = v[j, i] = 1 / np.sqrt(2)
        cols.append(v.reshape(-1))
Ssym = np.array(cols).T   # 900 x 465
I30 = np.eye(N)
def total(R, A): return np.kron(R[A], I30) + np.kron(I30, R[A])
Cas4 = Ssym.T @ sum(total(R10, A) @ total(R10, A) for A in idx4) @ Ssym
Cas2 = Ssym.T @ sum(total(R10, A) @ total(R10, A) for A in idx2) @ Ssym
print('  [Cas4, Cas2] commutator max:', np.max(np.abs(Cas4 @ Cas2 - Cas2 @ Cas4)))
w, V = np.linalg.eigh(Cas4 + np.sqrt(7) * Cas2)
groups = {}
for k in range(len(w)):
    v = V[:, k]
    key = (round(float(np.real(v.conj() @ Cas4 @ v)), 6), round(float(np.real(v.conj() @ Cas2 @ v)), 6))
    groups.setdefault(key, []).append(k)
proj = {}
for key, ks in sorted(groups.items()):
    proj[key] = V[:, ks]
    print(f'  (C2_su4, C2_su2) = {key}: dim {len(ks)}')
# irreducible dims: su4 C2 -> 35: 12, 20': 6, 45: 8 ; su2 C2 -> 5: 6, 3: 2, 1: 0
dim4 = {12.0: 35, 6.0: 20, 8.0: 45}; dim2 = {6.0: 5, 2.0: 3, 0.0: 1}
print('  multiplicity-free (isotypic dim = dim of one irrep):', all(len(groups[k]) == dim4[k[0]] * dim2[k[1]] for k in groups))
# K operator directly: K = sum_AB g_A^2 g_B^2 {r_A,r_B}(x){r_A,r_B} restricted to Sym^2
def K_op(x, y):
    g2 = np.where(FAC == 0, x, y)
    K = np.zeros((900, 900), complex)
    acs = {}
    for A in range(18):
        for Bi in range(A, 18):
            ac = R10[A] @ R10[Bi] + R10[Bi] @ R10[A]
            term = g2[A] * g2[Bi] * np.kron(ac, ac)
            K += term if A == Bi else 2 * term
    return Ssym.T @ K @ Ssym
Xs, Ys = sp.symbols('x y')
def kR(c4, c2, x, y):
    w4 = (c4 - 9.0) / 2; w2 = (c2 - 4.0) / 2
    return 4 * (x * w4 + y * w2)**2 + 4 * x * x * w4 + 2 * y * y * w2
for (x, y) in [(1.0, 1.0), (0.49, 1.69), (1.44, 0.25)]:
    K = K_op(x, y)
    out = []
    for key, P in proj.items():
        Kr = P.conj().T @ K @ P
        val = np.real(np.trace(Kr)) / P.shape[1]
        dev = np.max(np.abs(Kr - val * np.eye(P.shape[1])))
        out.append((key, round(val, 9), round(kR(key[0], key[1], x, y), 9), f'{dev:.1e}'))
    print(f'  x={x}, y={y}: (key, K eigenvalue, formula k_R, scalar-deviation):')
    for o in out: print('     ', o)
# symbolic table
names = {(12.0, 6.0): '(35,5)', (12.0, 0.0): '(35,1)', (6.0, 6.0): "(20',5)", (6.0, 0.0): "(20',1)", (8.0, 2.0): '(45,3)'}
for key, nm in names.items():
    w4 = sp.Rational(int(key[0]) - 9, 2); w2 = sp.Rational(int(key[1]) - 4, 2)
    print(f'  k_{nm} = {sp.expand(4*(Xs*w4+Ys*w2)**2 + 4*Xs**2*w4 + 2*Ys**2*w2)}')
# check trM4 = sum k_R |P_R(H(x)H)|^2 on random H at random couplings
maxerr = 0
for t in range(30):
    zz = rng.normal(size=30) + 1j * rng.normal(size=30)
    H = unit(np.tensordot(zz, B10, axes=1)); zc = coords(H, B10)
    HH = Ssym.T @ np.kron(zc, zc)
    g4, gR = rng.uniform(0.3, 2.0, size=2); x, y = g4**2, gR**2
    pred = sum(kR(k[0], k[1], x, y) * np.linalg.norm(P.conj().T @ HH)**2 for k, P in proj.items())
    maxerr = max(maxerr, abs(pred - traces(H, g4, gR)[1]))
print(f'  tr M^4 = sum k_R |P_R(H(x)H)|^2 on 30 random H, random couplings: max err {maxerr:.1e}')
# spectral bound crossing
t = sp.symbols('t', positive=True)
print('  k_top - k_(20\',1) zero at t =', sp.solve(sp.Eq(15 + 12 * t + 6 * t**2, 3 + 24 * t + 12 * t**2), t))
np.save('proj_keys.npy', np.array(list(proj.keys())))
import pickle
pickle.dump({'proj': proj, 'Ssym': Ssym}, open('sym2w10.pkl', 'wb'))
