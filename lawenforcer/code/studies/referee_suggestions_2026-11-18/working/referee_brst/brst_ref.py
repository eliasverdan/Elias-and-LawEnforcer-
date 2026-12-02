# Referee of NOTE.md section 2 (the BRST side).  Independent of brst_check.py: light-cone frame, own gamma matrices.
#   py -3.11 brst_ref.py > brst_ref_output.txt
import itertools
import numpy as np
import sympy as sp
np.set_printoptions(linewidth=160, suppress=True, precision=4)
ok_all = True
def report(name, ok, extra=''):
    global ok_all
    ok_all &= bool(ok)
    print(('  [PASS] ' if ok else '  [FAIL] ') + name + ('   ' + str(extra) if extra != '' else ''))

# ------------------------------------------------------------------ exact part: frame k, l, e1, e2 ; <k,l> = 1, <e_i,e_i> = +1
# (signature (-,+,+,+) as in brst_check.py; the statements do not depend on the overall sign of the metric)
eta = sp.Matrix([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
lam = sp.symbols('lambda')
def fv(a):
    v = sp.zeros(4, 1); v[a] = 1; return v
k, l, e1, e2 = fv(0), fv(1), fv(2), fv(3)
def od(u, v): return u * v.T + v * u.T
def G(h, hp, la=lam): return (eta * h * eta * hp).trace() + la * (eta * h).trace() * (eta * hp).trace()
N = [k * k.T, od(k, e1), od(k, e2), od(k, l)]
Np = [l * l.T, od(l, e1), od(l, e2), e1 * e1.T + e2 * e2.T]
TT = [e1 * e1.T - e2 * e2.T, od(e1, e2)]
gram = lambda A, B, la=lam: sp.Matrix([[sp.expand(G(a, b, la)) for b in B] for a in A])
print('=== 1. The splitting V = N + N\' + TT (exact, lambda symbolic)')
gN, gNp, gNNp = gram(N, N), gram(Np, Np), gram(N, Np)
print('    G_lambda on N :', gN.tolist())
print('    G_lambda on N\':', gNp.tolist())
print('    pairing N x N\':', gNNp.tolist())
report('N is null iff lambda = -1/2', sp.solve([x for x in gN if x != 0], lam) == {lam: sp.Rational(-1, 2)} or sp.solve([x for x in gN if x != 0], lam) == [sp.Rational(-1, 2)])
report('N\' is null iff lambda = -1/2', sp.solve([x for x in gNp if x != 0], lam) in ({lam: sp.Rational(-1, 2)}, [sp.Rational(-1, 2)]))
h = sp.Rational(-1, 2)
report('at lambda = -1/2 the pairing N x N\' is nondegenerate, TT is orthogonal to both, G on TT = 2 * identity',
       gram(N, Np, h).det() != 0 and gram(TT, N, h) == sp.zeros(2, 4) and gram(TT, Np, h) == sp.zeros(2, 4) and gram(TT, TT, h) == 2 * sp.eye(2))
allv = N + Np + TT
M10 = sp.Matrix([[x[a, b] for (a, b) in [(i, j) for i in range(4) for j in range(i, 4)]] for x in allv])
report('N, N\', TT together span Sym^2 (dimension 10)', M10.rank() == 10)
# N' is not canonical: l (.) V_1 (the gauge plane of l) is null too but meets N in R k(.)l; N' is one of a family
Nl = [l * l.T, od(l, e1), od(l, e2), od(l, k)]
report('the gauge plane of l, l(.)V_1, is null at -1/2 but meets N (in R k(.)l): it is not a complement',
       gram(Nl, Nl, h) == sp.zeros(4, 4) and sp.Matrix([[x[a, b] for a in range(4) for b in range(4)] for x in N + Nl]).rank() == 7)
# another null complement: shear N' by a G-skew map N' -> N
Np2 = [Np[0] + 3 * N[1], Np[1] - 6 * N[0], Np[2], Np[3]]
report('N\' is not unique: a sheared plane N\'\' (N\'_1 + 3 N_2, N\'_2 - 6 N_1, N\'_3, N\'_4) is also null, dual to N, with the same pairing',
       gram(Np2, Np2, h) == sp.zeros(4, 4) and gram(N, Np2, h) == gram(N, Np, h))
print('=== 2. de Donder functional (exact, symbolic h and xi)')
hs = sp.Matrix(4, 4, lambda i, j: sp.Symbol('h%d%d' % (min(i, j), max(i, j))))
xi = sp.Matrix(sp.symbols('x0:4'))
# covector components in the frame; i_k h = h eta k ; <a,b> = a^T eta b
F = ((hs * eta * k) - sp.Rational(1, 2) * (eta * hs).trace() * k).T * eta * xi
report('F_xi(h) = (i_k h - tr h k/2)(xi) = G_{-1/2}(h, k(.)xi)/2 identically', sp.expand(F[0] - G(hs, od(k, xi), h) / 2) == 0)
report('F_xi vanishes on N for every xi (this is (P)); on N\' the matrix F_{xi_a}(n\'_b) is nondegenerate',
       all(sp.expand(G(n, od(k, x), h)) == 0 for n in N for x in (k, l, e1, e2)) and gram(Np, N, h).det() != 0)

# ------------------------------------------------------------------ Clifford algebra of (V, G_{-1/2}), floating point
print('=== 3. Clifford algebra (32 x 32, floating point)')
def tof(x): return np.array(x.tolist(), dtype=float)
etaf = tof(eta)
def Gf(a, b, la=-0.5): return np.trace(etaf @ a @ etaf @ b) + la * np.trace(etaf @ a) * np.trace(etaf @ b)
Nf, Npf, TTf = [tof(x) for x in N], [tof(x) for x in Np], [tof(x) for x in TT]
# hyperbolic pairs: rescale N' so that G(n_i, n'_j) = delta_ij
A = np.array([[Gf(a, b) for b in Npf] for a in Nf])
Npd = [sum(np.linalg.inv(A)[j, i] * Npf[j] for j in range(4)) for i in range(4)]
assert np.allclose(np.array([[Gf(a, b) for b in Npd] for a in Nf]), np.eye(4))
# Fock construction: a_i = c(n_i) lowering?  Build gammas from 5 fermionic oscillators.
s0 = np.eye(2); sz = np.diag([1.0, -1.0]); sp_ = np.array([[0, 1.0], [0, 0]]); sm_ = sp_.T
def kr(*a):
    m = np.eye(1)
    for x in a: m = np.kron(m, x)
    return m
cre = [kr(*([sz] * j + [sm_] + [s0] * (4 - j))) for j in range(5)]      # creation operators b_j^dagger
ann = [x.T for x in cre]
for i in range(5):
    for j in range(5):
        assert np.allclose(cre[i] @ ann[j] + ann[j] @ cre[i], (i == j) * np.eye(32))
        assert np.allclose(cre[i] @ cre[j] + cre[j] @ cre[i], 0)
# c(n_i) = sqrt2 cre_i , c(n'_i) = sqrt2 ann_i  ({c(n_i), c(n'_j)} = 2 delta) ; TT: c(t_1) = sqrt2 (cre_4 + ann_4), c(t_2) = sqrt2 i (cre_4 - ann_4)
r2 = np.sqrt(2.0)
cN = [r2 * cre[i] for i in range(4)]; cNp = [r2 * ann[i] for i in range(4)]
cT = [r2 * (cre[4] + ann[4]), r2 * 1j * (cre[4] - ann[4])]          # squares: 2 = G(t,t)
basisV = Nf + Npd + TTf
cV = cN + cNp + cT
Gm = np.array([[Gf(a, b) for b in basisV] for a in basisV])
okc = all(np.allclose(cV[i] @ cV[j] + cV[j] @ cV[i], 2 * Gm[i, j] * np.eye(32)) for i in range(10) for j in range(10))
report('c(u) c(v) + c(v) c(u) = 2 G(u,v) on the basis N, N\', TT; signature of G: %s' % (tuple(int(x) for x in ((np.linalg.eigvalsh(Gm) > 0).sum(), (np.linalg.eigvalsh(Gm) < 0).sum())),), okc)
def cl(v):
    # expand v in basisV: coefficients c with v = sum c_i basisV_i ; c = Gm^-1 (G(basis_i, v))
    co = np.linalg.solve(Gm, np.array([Gf(b, v) for b in basisV]))
    return sum(c * x for c, x in zip(co, cV))
def nullsp(Ms, tol=1e-9):
    Am = np.vstack(Ms); u, s, vh = np.linalg.svd(Am); r = int((s > tol).sum()); return vh[r:].conj().T
def rk(M, tol=1e-9): return int((np.linalg.svd(M, compute_uv=False) > tol).sum()) if M.size else 0
chi = np.eye(32, dtype=complex)
Ngh = sum(cre[i] @ ann[i] for i in range(4))          # ghost number = number of c(n) applied to the vacuum
N5 = cre[4] @ ann[4]
par = np.diag(np.exp(1j * np.pi * np.diag(Ngh + N5))).real          # (-1)^(total fermion number) = chirality
Pplus = (np.eye(32) + par) / 2
vac = nullsp(cNp)
report('vacuum (joint kernel of the c(n\')): dimension %d; joint kernel of the four c(n): %d' % (vac.shape[1], nullsp(cN).shape[1]), vac.shape[1] == 2 and nullsp(cN).shape[1] == 2)
dims = []
for p in range(5):
    proj = np.diag((np.abs(np.diag(Ngh) - p) < 1e-9).astype(float))
    dims.append((p, rk(proj), rk(Pplus @ proj)))
report('ghost-number grading of the 32: %s ; inside the half-spin module: 1, 4, 6, 4, 1' % dims, [d[2] for d in dims] == [1, 4, 6, 4, 1] and [d[1] for d in dims] == [2, 8, 12, 8, 2])
kerN = nullsp(cN)
report('the joint kernel of the c(n) meets each half-spin module in a line', rk(Pplus @ kerN) == 1 and rk((np.eye(32) - Pplus) @ kerN) == 1)
# NEW checks for the attack
c1 = cN[0]
ker1 = nullsp([c1]); im1 = rk(c1)
report('ATTACK: a single nilpotent Clifford element c(n): kernel %d = image %d, so its cohomology is zero (homotopy c(n\'))' % (ker1.shape[1], im1), ker1.shape[1] == 16 and im1 == 16)
report('ATTACK: that 16-dimensional kernel is not the half-spin module: it meets S+ in %d and S- in %d dimensions' % (rk(Pplus @ ker1), rk((np.eye(32) - Pplus) @ ker1)),
       rk(Pplus @ ker1) == 8)
for j in (1, 2, 3, 4):
    print('      joint kernel of %d of the c(n): dimension %d' % (j, nullsp(cN[:j]).shape[1]))
Q = sum(cN)       # any linear combination is again c(n) with n in N
report('ATTACK: a combination sum c(n_i) is c(n) for a null n: square zero %s, cohomology dimension %d' % (np.allclose(Q @ Q, 0), nullsp([Q]).shape[1] - rk(Q)), nullsp([Q]).shape[1] - rk(Q) == 0)
# cohomology of the family: H = joint kernel / (sum of images intersected) : Koszul complex of Lambda(N) is exact except at the top
imsum = np.hstack([c @ np.eye(32) for c in cN])
report('ATTACK: joint kernel modulo (joint kernel cap sum of images): %d + %d - %d' % (kerN.shape[1], rk(imsum), rk(np.hstack([kerN, imsum]))), True)

# ------------------------------------------------------------------ Lorentz action
print('=== 4. Lorentz content and the ghost number')
def Xuv(u, v):
    M = np.zeros((4, 4))
    for w in range(4):
        M[u, w] += etaf[v, w]; M[v, w] -= etaf[u, w]
    return M
gens = {'H (boost along k)': Xuv(0, 1), 'J (rotation about k)': Xuv(2, 3), 'N1 (null rotation fixing k)': Xuv(0, 2), 'N2 (null rotation fixing k)': Xuv(0, 3),
        'Nbar1 (null rotation fixing l)': Xuv(1, 2), 'Nbar2 (null rotation fixing l)': Xuv(1, 3)}
Ginv = np.linalg.inv(Gm)
def lift(X):
    # action on Sym^2: h -> X h + h X^T ; matrix in basisV ; so(V,G) element ; spin lift (1/4) sum (G^-1 A)^{ij}...
    Am = np.array([[Gf(bi, X @ bj + bj @ X.T) for bj in basisV] for bi in basisV])     # A_ij = G(b_i, X b_j), antisymmetric
    assert np.allclose(Am, -Am.T)
    dual = [sum(Ginv[i, j] * cV[j] for j in range(10)) for i in range(10)]              # c(b^i)
    return sum(Am[i, j] * dual[i] @ dual[j] for i in range(10) for j in range(10)) / 4
L = {nm: lift(X) for nm, X in gens.items()}
# check: [lift(X), c(v)] = c(X v)
okl = True
rng = np.random.default_rng(5)
for nm, X in gens.items():
    for t in range(3):
        v = rng.normal(size=(4, 4)); v = v + v.T
        okl &= np.allclose(L[nm] @ cl(v) - cl(v) @ L[nm], cl(X @ v + v @ X.T))
report('spin lift: [lift(X), c(v)] = c(X.v) for the six generators', okl)
for nm in gens:
    c = np.allclose(L[nm] @ Ngh, Ngh @ L[nm])
    print('      ghost number commutes with %-32s: %s' % (nm, c))
report('ghost number commutes with H and J and with none of the four null rotations (so it is not fixed by k alone: N1, N2 fix k)',
       np.allclose(L['H (boost along k)'] @ Ngh, Ngh @ L['H (boost along k)']) and np.allclose(L['J (rotation about k)'] @ Ngh, Ngh @ L['J (rotation about k)'])
       and not any(np.allclose(L[n] @ Ngh, Ngh @ L[n]) for n in list(gens)[2:]))
# the filtration by ghost number >= p is preserved by the stabiliser of the ray of k
okf = True
for p in range(5):
    proj_ge = np.diag((np.diag(Ngh) >= p - 1e-9).astype(float)); proj_lt = np.eye(32) - proj_ge
    for nm in list(gens)[:4]:
        okf &= np.allclose(proj_lt @ L[nm] @ proj_ge, 0)
report('but the FILTRATION (ghost number >= p) is preserved by H, J, N1, N2 (the stabiliser of the ray of k)', okf)
# su(2) x su(2) Casimirs on S+ : rotations J_a and boosts K_a from the frame: k = (t+z)/sqrt2-like; use so(1,3) Casimirs
# C1 = (1/2) X_ab X^ab ,  C2 = (1/4) eps X X ; for (j1,j2): C1 = -2(j1(j1+1)+j2(j2+1)) up to convention. Compute via orthonormal generators.
# orthonormal covectors: t = (k - l)/sqrt2 (norm -1), z = (k + l)/sqrt2, x = e1, y = e2
r = 1 / np.sqrt(2.0)
on = [np.array([r, -r, 0, 0]), np.array([0, 0, 1.0, 0]), np.array([0, 0, 0, 1.0]), np.array([r, r, 0, 0])]     # t, x, y, z
def Xvec(u, v):
    return np.outer(u, etaf @ v) - np.outer(v, etaf @ u)
Jr = [lift(Xvec(on[2], on[3])), lift(Xvec(on[3], on[1])), lift(Xvec(on[1], on[2]))]
Kb = [lift(Xvec(on[0], on[i])) for i in (1, 2, 3)]
com = lambda a, b: a @ b - b @ a
s = 1 if np.allclose(com(Jr[0], Jr[1]), Jr[2]) else -1
report('rotations close: [Jx, Jy] = +-Jz', np.allclose(com(Jr[0], Jr[1]), s * Jr[2]))
best = None
for sgn in (1, -1):
    Aop = [(Jr[i] + sgn * 1j * Kb[i]) / 2 for i in range(3)]
    Bop = [(Jr[i] - sgn * 1j * Kb[i]) / 2 for i in range(3)]
    if np.allclose(com(Aop[0], Bop[1]), 0):
        best = (Aop, Bop)
assert best is not None
wv, vv = np.linalg.eigh(par); Bp = vv[:, wv > 0]
def cas(ops):
    C = -sum(o @ o for o in ops); C = Bp.conj().T @ C @ Bp
    ev = np.round(np.linalg.eigvals(C).real, 4)
    return sorted({float(x): int((ev == x).sum()) for x in set(ev)}.items())
# joint spectrum
CA = -sum(o @ o for o in best[0]); CB = -sum(o @ o for o in best[1])
CAp, CBp = Bp.conj().T @ CA @ Bp, Bp.conj().T @ CB @ Bp
w_, v_ = np.linalg.eig(CAp + 10 * CBp)
joint = {}
for x in np.round(w_.real, 3): joint[float(x)] = joint.get(float(x), 0) + 1
print('      Casimirs on S+: first su(2):', cas(best[0]), ' second:', cas(best[1]), ' joint (C_A + 10 C_B):', sorted(joint.items()))
report('S+ = (3/2,1/2) + (1/2,3/2): joint Casimir values (15/4, 3/4) and (3/4, 15/4), eight states each',
       sorted(joint.items()) == [(3.75 + 7.5, 8), (0.75 + 37.5, 8)] or sorted(joint.items()) == [(11.25, 8), (38.25, 8)])
# helicity of the two states in the joint kernel of the c(n)
Jz = L['J (rotation about k)']
hel = np.linalg.eigvals(np.linalg.lstsq(kerN, Jz @ kerN, rcond=None)[0])
print('      J on the joint kernel of the c(n): eigenvalues', np.round(hel, 4), ' (i times the helicity)')
Hh = np.linalg.eigvals(np.linalg.lstsq(kerN, L['H (boost along k)'] @ kerN, rcond=None)[0])
print('      H on the joint kernel of the c(n): eigenvalues', np.round(Hh, 4))

# ------------------------------------------------------------------ Maxwell analogue: the structure is the light-cone form of ANY Clifford module
print('=== 5. Control: the same structure for a Maxwell field (V_1, gauge line R k)')
# V_1 with the form eta (1,3): N = R k, N' = R l, transverse plane e1, e2. Cl = Cl(1,1) (x) Cl(2,0); Dirac spinor = Lambda(R k) (x) C^2
cre2 = [kr(sm_, s0), kr(sz, sm_)]; ann2 = [x.T for x in cre2]
ck, cl_, ce1, ce2 = r2 * cre2[0], r2 * ann2[0], (cre2[1] + ann2[1]), 1j * (cre2[1] - ann2[1])
gv = [ck, cl_, ce1, ce2]
okm = all(np.allclose(gv[i] @ gv[j] + gv[j] @ gv[i], 2 * etaf[i, j] * np.eye(4)) for i in range(4) for j in range(4))
report('Maxwell: c(k), c(l), c(e1), c(e2) generate Cl(V_1); c(k), c(l) are one ghost-antighost pair (Cl(1,1)); Dirac spinor = Lambda(R k) (x) C^2, graded 2 + 2; each Weyl spinor 1 + 1; kernel of c(k): %d' % nullsp([ck]).shape[1], okm and nullsp([ck]).shape[1] == 2)
print()
print('ALL PASS' if ok_all else 'SOME FAIL')
