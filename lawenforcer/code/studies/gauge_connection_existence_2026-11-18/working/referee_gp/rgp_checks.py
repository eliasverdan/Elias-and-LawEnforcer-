# Referee checks for Scoping GP (18 Nov 2026). Independent of gp_check.py.
# Run: py -3.11 rgp_checks.py > rgp_checks_output.txt
# Construction differs from gp_check.py: gammas from fermionic oscillators, then conjugated by a random unitary
# and with the positive form h NOT assumed to be the identity (h is solved for as a K-invariant Hermitian form).
import itertools, numpy as np
rng = np.random.default_rng(20261118)
np.set_printoptions(linewidth=150, suppress=True)

def nullity(M, tol=1e-8):
    sv = np.linalg.svd(M, compute_uv=False)
    return M.shape[1] - int(np.sum(sv > tol * max(1.0, sv[0])))

def nullspace(M, tol=1e-8):
    assert M.shape[0] >= M.shape[1]
    u, s, vh = np.linalg.svd(M, full_matrices=False)
    r = int(np.sum(s > tol * max(1.0, s[0])))
    return vh[r:].conj().T

# ---------- Clifford algebra from oscillators ----------
n = 5
a2 = np.array([[0, 1], [0, 0]], complex); z2 = np.diag([1, -1]).astype(complex); i2 = np.eye(2, dtype=complex)
def op(k, m):
    out = np.eye(1, dtype=complex)
    for j in range(n):
        out = np.kron(out, z2 if j < k else (m if j == k else i2))
    return out
b = [op(k, a2) for k in range(n)]
G = []
for k in range(n):
    G.append(b[k] + b[k].conj().T)
    G.append(-1j * (b[k] - b[k].conj().T))
# scramble which directions are negative: a random permutation of the ten, first six positive
perm = rng.permutation(10)
G = [G[p] for p in perm]
for x, y in itertools.product(range(10), repeat=2):
    assert np.allclose(G[x] @ G[y] + G[y] @ G[x], 2 * (x == y) * np.eye(32))
chi = np.eye(32, dtype=complex)
for x in range(10): chi = chi @ G[x]
chi = chi / np.sqrt((chi @ chi)[0, 0])          # normalise so chi^2 = 1
assert np.allclose(chi @ chi, np.eye(32))
w, v = np.linalg.eigh((chi + chi.conj().T) / 2)
Bp = v[:, w > 0]; assert Bp.shape[1] == 16
# random (non-unitary!) change of basis of S+, so that the positive form is not the identity matrix
Tm = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16))
Ti = np.linalg.inv(Tm)
def res(M): return Ti @ (Bp.conj().T @ M @ Bp) @ Tm
g = [G[x] if x < 6 else 1j * G[x] for x in range(10)]       # Cl(6,4)
pairs = list(itertools.combinations(range(10), 2))
gen64 = {p: res(g[p[0]] @ g[p[1]] / 2) for p in pairs}       # spin(6,4) on S+
gen10 = {p: res(G[p[0]] @ G[p[1]] / 2) for p in pairs}       # compact spin(10) on S+
blk = [p for p in pairs if (p[0] < 6) == (p[1] < 6)]
mix = [p for p in pairs if p not in blk]
Kg = [gen64[p] for p in blk]

def herm_forms_invariant(gens):
    # Hermitian h with M^dagger h + h M = 0 for all M in gens. Real-linear in h: basis of Herm(16).
    basis = []
    for i in range(16):
        for j in range(i, 16):
            E = np.zeros((16, 16), complex); E[i, j] = 1; E[j, i] = 1; basis.append(E)
            if i != j:
                F = np.zeros((16, 16), complex); F[i, j] = 1j; F[j, i] = -1j; basis.append(F)
    cols = []
    for h in basis:
        col = []
        for M in gens:
            R = M.conj().T @ h + h @ M
            col += [R.real.ravel(), R.imag.ravel()]
        cols.append(np.concatenate(col))
    A = np.array(cols).T
    N = nullspace(A)
    return [sum(c * hb for c, hb in zip(N[:, k].real, basis)) for k in range(N.shape[1])]

print('(A) Hermitian forms on S+ (positive form not assumed)')
hK = herm_forms_invariant(Kg)
hG = herm_forms_invariant(list(gen64.values()))
print('    K-invariant Hermitian forms: real dimension', len(hK))
print('    spin(6,4)-invariant Hermitian forms: real dimension', len(hG))
beta = hG[0]
sig = np.linalg.eigvalsh(beta)
print('    signature of the spin(6,4)-invariant form:', (int(np.sum(sig > 1e-9)), int(np.sum(sig < -1e-9))))
# a positive K-invariant form: find combination of hK that is positive definite
h0 = None
for th in np.linspace(0, 2 * np.pi, 720, endpoint=False):
    cand = np.cos(th) * hK[0] + np.sin(th) * hK[1]
    if np.linalg.eigvalsh(cand).min() > 1e-6:
        h0 = cand; break
assert h0 is not None
print('    a positive definite K-invariant form exists: True; the positive ones form an open cone in a 2-plane')
# which real combinations of the 45 generators of spin(6,4) are anti-Hermitian for h0
keys = pairs
def ah_defect(M, h): return M.conj().T @ h + h @ M
A = np.array([np.concatenate([ah_defect(gen64[k], h0).real.ravel(), ah_defect(gen64[k], h0).imag.ravel()]) for k in keys]).T
print('    real combinations of the 45 that are h-anti-Hermitian: dimension', nullity(A), '(note claims 21)')
A2 = np.array([np.concatenate([ah_defect(gen64[k], h0).real.ravel(), ah_defect(gen64[k], h0).imag.ravel()]) for k in blk]).T
print('    all 21 block-diagonal generators h-anti-Hermitian:', np.allclose(A2, 0, atol=1e-8))
# same for a second positive K-invariant form (different ratio on the two blocks)
h1 = None
for th in np.linspace(0, 2 * np.pi, 720, endpoint=False):
    cand = np.cos(th) * hK[0] + np.sin(th) * hK[1]
    if np.linalg.eigvalsh(cand).min() > 1e-6 and (h0 is None or abs(np.trace(np.linalg.solve(h0, cand)) ** 2 / np.trace(np.linalg.solve(h0, cand) @ np.linalg.solve(h0, cand)) - 16) > 1e-3):
        h1 = cand; break
print('    a second, non-proportional positive K-invariant form exists:', h1 is not None)

raw64 = dict(gen64); raw10 = dict(gen10)
# go to an h0-orthonormal basis from here on
L = np.linalg.cholesky(h0)            # h0 = L L^dagger ; psi' = L^dagger psi
Ld = L.conj().T; Ldi = np.linalg.inv(Ld)
def on(M): return Ld @ M @ Ldi
gen64 = {k: on(M) for k, M in gen64.items()}; gen10 = {k: on(M) for k, M in gen10.items()}
Kg = [gen64[p] for p in blk]
assert all(np.allclose(M, -M.conj().T, atol=1e-8) for M in Kg)
print('    compact spin(10) generators anti-Hermitian for the same form:',
      all(np.allclose(M, -M.conj().T, atol=1e-8) for M in gen10.values()))

print('(B) commutants in gl(16,C)')
def commutant_dim(gens):
    C = np.vstack([np.kron(M, np.eye(16)) - np.kron(np.eye(16), M.T) for M in gens])
    return nullity(C)
print('    of K:', commutant_dim(Kg), '  of spin(6,4):', commutant_dim(list(gen64.values())),
      '  of compact spin(10):', commutant_dim(list(gen10.values())))

print('(C) normalisers inside u(16), X a general anti-Hermitian 16x16 matrix (256 real unknowns)')
ub = []
for i in range(16):
    for j in range(i, 16):
        if i == j:
            E = np.zeros((16, 16), complex); E[i, i] = 1j; ub.append(E)
        else:
            E = np.zeros((16, 16), complex); E[i, j] = 1; E[j, i] = -1; ub.append(E)
            F = np.zeros((16, 16), complex); F[i, j] = 1j; F[j, i] = 1j; ub.append(F)
assert len(ub) == 256
def realvec(M): return np.concatenate([M.real.ravel(), M.imag.ravel()])
def normaliser_dim(gens):
    # [X, g] must lie in the REAL span of gens. Project out the real span.
    S = np.array([realvec(M) for M in gens]).T            # 512 x m, real
    Q, _ = np.linalg.qr(S)
    cols = []
    for X in ub:
        col = []
        for M in gens:
            c = realvec(X @ M - M @ X)
            col.append(c - Q @ (Q.T @ c))
        cols.append(np.concatenate(col))
    return nullity(np.array(cols).T)
print('    of the real algebra spin(6,4):', normaliser_dim(list(gen64.values())), '(note: 22)')
print('    of the real algebra spin(6,4) + i R:', normaliser_dim(list(gen64.values()) + [1j * np.eye(16)]))
print('    of compact spin(10), generic h0 (only its K part is h0-unitary):', normaliser_dim(list(gen10.values())))
print('    of Lie(K) alone:', normaliser_dim(Kg), '(= 21 + 2: both phases)')
for (p, q) in [(8, 2), (2, 8), (4, 6), (10, 0)]:
    gg = [G[x] if x < p else 1j * G[x] for x in range(10)]
    gens = [on(res(gg[x] @ gg[y] / 2)) for x, y in pairs]
    print(f'    real form ({p},{q}) with the GENERIC K-invariant positive form h0: normaliser dimension', normaliser_dim(gens))
# the symmetric member: the positive form invariant under compact spin(10) (unique up to scale)
hS = herm_forms_invariant(list(raw10.values()))
print('    Hermitian forms invariant under compact spin(10): dimension', len(hS))
hs = hS[0] if np.linalg.eigvalsh(hS[0]).min() > 0 else -hS[0]
assert np.linalg.eigvalsh(hs).min() > 0
# is it in the K-invariant 2-plane, and is it different from h0?
Mspan = np.array([realvec(x) for x in hK]).T
coef, resid, *_ = np.linalg.lstsq(Mspan, realvec(hs), rcond=None)
print('    it lies in the 2-plane of K-invariant forms:', np.allclose(Mspan @ coef, realvec(hs), atol=1e-8))
Ls = np.linalg.cholesky(hs); Lsd = Ls.conj().T; Lsdi = np.linalg.inv(Lsd)
def on_s(M): return Lsd @ M @ Lsdi
print('    with this symmetric form hs:')
print('      compact spin(10) anti-Hermitian:', all(np.allclose(on_s(M), -on_s(M).conj().T, atol=1e-8) for M in raw10.values()))
print('      normaliser in u(16,hs) of spin(6,4):', normaliser_dim([on_s(M) for M in raw64.values()]))
print('      normaliser in u(16,hs) of compact spin(10):', normaliser_dim([on_s(M) for M in raw10.values()]))
for (p, q) in [(8, 2), (2, 8), (4, 6), (10, 0)]:
    gg = [G[x] if x < p else 1j * G[x] for x in range(10)]
    gens = [on_s(res(gg[x] @ gg[y] / 2)) for x, y in pairs]
    print(f'      real form ({p},{q}), first p directions positive: normaliser dimension', normaliser_dim(gens))
# stabiliser of the pair (h, beta)
beta_o = Ldi.conj().T @ beta @ Ldi      # beta in the h-orthonormal basis
cols = [realvec(X.conj().T @ beta_o + beta_o @ X) for X in ub]
print('    stabiliser in u(16) of the invariant indefinite form alone (h and beta, no Clifford data):',
      nullity(np.array(cols).T), '(= u(8)+u(8) = 128)')
# does compact so(10) preserve the real form?
S = np.array([realvec(M) for M in gen64.values()]).T; Q, _ = np.linalg.qr(S)
bad = 0
for p in mix:
    for k in pairs:
        c = realvec(gen10[p] @ gen64[k] - gen64[k] @ gen10[p])
        if np.linalg.norm(c - Q @ (Q.T @ c)) > 1e-8: bad += 1
print('    mixed compact generators that fail to normalise spin(6,4): commutators leaving the real span =', bad, 'of', len(mix) * 45)

print('(D) K-invariants in the space of zeroth-order differences')
# u(16) under Ad K: invariants = commutant intersected with u(16)
cols = []
for X in ub:
    cols.append(np.concatenate([realvec(X @ M - M @ X) for M in Kg]))
print('    Ad(K)-invariant elements of u(16):', nullity(np.array(cols).T), '(the two phases)')
print('    so u(16) = Lie(K) [21] + 2 invariants + 233 further directions that are K-covariant vector fields')
# Hermitian 32x32 = sigma^mu (x) Herm(16): the difference term is automatically a one-form
sig4 = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
hb = [1j * X for X in ub]     # Hermitian basis of 16x16
M = np.array([realvec(np.kron(s, H)) for s in sig4 for H in hb]).T
print('    real rank of {sigma^mu (x) Herm(16)} inside Herm(32):', np.linalg.matrix_rank(M, tol=1e-9), 'of', 32 * 32)
# Majorana-type terms: K-invariants and Z4-invariants in Sym^2(16)
sym = []
for i in range(16):
    for j in range(i, 16):
        E = np.zeros((16, 16), complex); E[i, j] = 1; E[j, i] = 1; sym.append(E)
cols = []
for Sm in sym:   # m -> X^T m + m X
    cols.append(np.concatenate([(M_.T @ Sm + Sm @ M_).ravel() for M_ in Kg]))
print('    K-invariant symmetric bilinears on the 16 (mass terms):', nullity(np.array(cols).T), 'of', len(sym))

print('(E) anomalies')
so6 = [gen64[p] for p in blk if p[1] < 6]; so4 = [gen64[p] for p in blk if p[0] >= 6]
Sg = lambda x, y: gen64[(x, y)]
Lg = [(Sg(6, 7) + Sg(8, 9)) / 2, (Sg(6, 8) - Sg(7, 9)) / 2, (Sg(6, 9) + Sg(7, 8)) / 2]
Rg = [(Sg(6, 7) - Sg(8, 9)) / 2, (Sg(6, 8) + Sg(7, 9)) / 2, (Sg(6, 9) - Sg(7, 8)) / 2]
casL = -sum(m @ m for m in Lg); casR = -sum(m @ m for m in Rg)
PL = casL / 0.75; PR = casR / 0.75
assert np.allclose(PL @ PL, PL, atol=1e-8) and np.allclose(PL + PR, np.eye(16), atol=1e-8)
tr = lambda m: np.trace(m).real
print('    ranks:', round(tr(PL)), round(tr(PR)))
T6, TL, TR = so6[0], Lg[0], Rg[0]
Amat = np.array([[tr(-PL @ TL @ TL), tr(-PR @ TL @ TL)], [tr(-PL @ TR @ TR), tr(-PR @ TR @ TR)], [tr(-PL @ T6 @ T6), tr(-PR @ T6 @ T6)]])
print('    rows su2L^2, su2R^2, su4^2; columns phase of block L, phase of block R:'); print(Amat.round(6))
print('    rank of the (su2L^2, su2R^2) part:', np.linalg.matrix_rank(Amat[:2], tol=1e-9), '-> no nonzero combination is free of both')
print('    Tr Q (gravitational) for the two phases:', round(tr(PL)), round(tr(PR)))
# cubic anomaly of K itself: Tr T_a {T_b, T_c} over all triples
mx = 0.0
for A_, B_, C_ in itertools.combinations_with_replacement(Kg, 3):
    mx = max(mx, abs(np.trace(A_ @ (B_ @ C_ + C_ @ B_))))
print('    max |Tr T_a{T_b,T_c}| over K:', round(mx, 10))
# cubic anomaly of su(16): take diag(1,-1,0..)
D = np.zeros((16, 16)); D[0, 0] = 1; D[1, 1] = 1; D[2, 2] = -2
print('    Tr T^3 for a traceless diagonal element of su(16):', np.trace(D @ D @ D), '-> U(16) cannot be gauged on one 16')

print('(F) the central Z4')
om = np.eye(32, dtype=complex)
for x in range(10): om = om @ g[x]
om6 = np.eye(32, dtype=complex)
for x in range(6): om6 = om6 @ g[x]
om4 = np.eye(32, dtype=complex)
for x in range(6, 10): om4 = om4 @ g[x]
oS, o6, o4 = on(res(om)), on(res(om6)), on(res(om4))
print('    omega on S+ is a scalar:', np.allclose(oS, oS[0, 0] * np.eye(16), atol=1e-8), ' value', np.round(oS[0, 0], 6))
print('    omega^2 on S+ = -1:', np.allclose(oS @ oS, -np.eye(16), atol=1e-8), '; order four')
print('    omega_6 (volume element of the six) on the two blocks:', np.round(np.trace(PL @ o6) / 8, 6), np.round(np.trace(PR @ o6) / 8, 6))
print('    omega_4 (volume element of the four) on the two blocks:', np.round(np.trace(PL @ o4) / 8, 6), np.round(np.trace(PR @ o4) / 8, 6))
print('    omega commutes with all 45 generators:', all(np.allclose(oS @ M_, M_ @ oS, atol=1e-8) for M_ in gen64.values()))
# exp(2 pi * S_01) = -1: the 2pi rotation in Spin(6) acts as -1 on S
import scipy.linalg as sla
print('    exp(2 pi S_01) = -1 on S+:', np.allclose(sla.expm(2 * np.pi * gen64[(0, 1)]), -np.eye(16), atol=1e-8))
print('    so omega^2 = the element -1 of Spin(6)xSpin(4), which acts as -1 on every member of the 16.')
print('    Z4 charges: all sixteen equal (charge 1 or all charge 3). Sixteen Weyl fermions of equal odd charge.')
