# Referee script 2 for Scoping FSS (18 Nov 2026). Clifford and exterior-algebra checks for reasons 3 and 4.
# Run: py -3.11 ref_clifford.py > ref_clifford_output.txt
import itertools, numpy as np
np.set_printoptions(linewidth=170, suppress=True, precision=4)
eta = np.diag([-1.0, 1, 1, 1]); etai = np.linalg.inv(eta)
idx = [(i, j) for i in range(4) for j in range(i, 4)]
def Emat(i, j):
    M = np.zeros((4, 4)); M[i, j] = 1; M[j, i] = 1; return M
E = [Emat(i, j) for (i, j) in idx]
def coords(M): return np.array([M[i, j] for (i, j) in idx])           # coordinates of a symmetric matrix in the basis E
G = np.array([[np.trace(etai @ a @ etai @ b) - 0.5 * np.trace(etai @ a) * np.trace(etai @ b) for b in E] for a in E])
ev, U = np.linalg.eigh(G)
order = list(np.argsort(-ev)); ev = ev[order]; U = U[:, order]
B = U / np.sqrt(np.abs(ev))                                           # columns: G-orthonormal basis e_1..e_10 of V, signs (+6, -4)
sg = np.sign(ev); assert list(sg) == [1] * 6 + [-1] * 4
assert np.allclose(B.T @ G @ B, np.diag(sg))
print('G_{-1/2} on Sym^2(R^{1,3}): eigenvalue signs', ''.join('+' if s > 0 else '-' for s in sg))

# --- Cl(6,4) on C^32 -----------------------------------------------------------------------------------------------
s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], dtype=complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0 + 0j, -1])
def kron(*ms):
    out = np.eye(1, dtype=complex)
    for m in ms: out = np.kron(out, m)
    return out
gam = []
for k in range(5):
    gam.append(kron(*([sz] * k + [sx] + [s0] * (4 - k)))); gam.append(kron(*([sz] * k + [sy] + [s0] * (4 - k))))
gam = [gam[i] * (1 if sg[i] > 0 else 1j) for i in range(10)]
for i in range(10):
    for j in range(10):
        assert np.allclose(gam[i] @ gam[j] + gam[j] @ gam[i], 2 * (sg[i] if i == j else 0) * np.eye(32))
def c(v):                                                              # Clifford map of v in V (x) C given in the basis E
    co = np.linalg.solve(B, v); return sum(co[i] * gam[i] for i in range(10))
chi = np.eye(32, dtype=complex)
for g_ in gam: chi = chi @ g_
chi = chi / np.sqrt((chi @ chi)[0, 0]); assert np.allclose(chi @ chi, np.eye(32))
Pp = (np.eye(32) + chi) / 2; Pm = (np.eye(32) - chi) / 2
print('Cl(6,4): spinor module C^32, half-spin modules of dimension', int(round(np.trace(Pp).real)), 'and', int(round(np.trace(Pm).real)))

# --- the Lorentz algebra on V and on the spinors --------------------------------------------------------------------
pairs = list(itertools.combinations(range(4), 2))
def cov_gen(a, b):                                                     # on covectors
    L = np.zeros((4, 4)); L[a, b] = eta[b, b]; L[b, a] = -eta[a, a]; return L
def onV(L):                                                            # h -> L h + h L^T in coordinates
    return np.array([coords(L @ e + e @ L.T) for e in E]).T
def spinrep(X):                                                        # X in so(V,G) as a matrix in the basis E
    Xo = np.linalg.solve(B, X @ B)                                     # in the orthonormal basis
    assert np.allclose(Xo.T @ np.diag(sg) + np.diag(sg) @ Xo, 0, atol=1e-9)
    R = sum(Xo[i, j] * sg[j] * gam[i] @ gam[j] for i in range(10) for j in range(10)) / 4
    for k in range(10):
        assert np.allclose(R @ gam[k] - gam[k] @ R, sum(Xo[i, k] * gam[i] for i in range(10)), atol=1e-9)
    return R
LV = {p: onV(cov_gen(*p)) for p in pairs}; LS = {p: spinrep(LV[p]) for p in pairs}
J = [LS[(2, 3)], -LS[(1, 3)], LS[(1, 2)]]; Kb = [LS[(0, 1)], LS[(0, 2)], LS[(0, 3)]]
def casimirs(J, Kb, P):
    # A = (J + i K)/2, B = (J - i K)/2 up to conventions; report the two sl2 Casimirs on the image of P
    out = []
    for s_ in (1, -1):
        A = [(J[i] + s_ * 1j * Kb[i]) / 2 for i in range(3)]
        C = -sum(a @ a for a in A)
        w = np.linalg.eigvals(P @ C @ P); w = np.round(w.real, 6)
        vals, cnt = np.unique(w[np.abs(w) > 1e-9], return_counts=True); out.append(dict(zip(vals.tolist(), cnt.tolist())))
    return out
cp = casimirs(J, Kb, Pp); cm = casimirs(J, Kb, Pm)
print('so(1,3) inside so(6,4): Casimirs (j(j+1): multiplicity) of the two sl2 factors on the 16 :', cp)
print('                                                                        on the 16-bar:', cm)
print('   reading: j(j+1) = 3.75 is j = 3/2, 0.75 is j = 1/2; a (3/2,1/2) has dimension 8. So each half-spin module is (3/2,1/2) + (1/2,3/2):')
print('   a pair of spacetime TENSOR representations (j1 + j2 integer), not spin 1/2.')
Jz = 1j * J[2]; w = np.round(np.linalg.eigvals(Pp @ Jz @ Pp).real, 6); vals, cnt = np.unique(w, return_counts=True)
print('   rotation weights on the 16 (16 of the 32 listed zeros are the complement):', dict(zip(vals.tolist(), cnt.tolist())))

# --- the oscillator construction with an explicit maximal isotropic W ------------------------------------------------
e = [B[:, i] for i in range(10)]
pairing = [(0, 1), (2, 3), (4, 5), (6, 7), (8, 9)]                     # J e_{2k} = e_{2k+1}: pairs inside V_+ and inside V_-
Wb = [(e[a] - 1j * e[b]) / np.sqrt(2) for a, b in pairing]             # W = +i eigenspace
Gram = np.array([[u @ G @ v for v in Wb] for u in Wb]); Herm = np.array([[u @ G @ v.conj() for v in Wb] for u in Wb])
print('explicit W: G restricted to W is zero:', np.allclose(Gram, 0), '; Hermitian form G(w, wbar) on W has eigenvalues', np.round(np.linalg.eigvalsh(Herm), 6),
      '-> signature (3,2); W cap Wbar = 0 (rank of [W, Wbar] =', np.linalg.matrix_rank(np.array(Wb + [w.conj() for w in Wb])), ')')
cre = [c(w_) for w_ in Wb]; ann = [c(w_.conj()) for w_ in Wb]
for a in range(5):
    for b in range(5):
        assert np.allclose(cre[a] @ cre[b] + cre[b] @ cre[a], 0) and np.allclose(ann[a] @ ann[b] + ann[b] @ ann[a], 0)
        assert np.allclose(cre[a] @ ann[b] + ann[b] @ cre[a], 2 * Herm[a, b] * np.eye(32))
A_ = np.vstack(ann); u_, s_, vh = np.linalg.svd(A_); vac = vh[(s_ > 1e-9).sum():].conj().T
print('   joint kernel of the five annihilators c(wbar): dimension', vac.shape[1])
dims = {}; par = {}
for p in range(6):
    vecs = []
    for S in itertools.combinations(range(5), p):
        v = vac[:, 0]
        for a in S: v = cre[a] @ v
        vecs.append(v)
    M = np.array(vecs).T; dims[p] = np.linalg.matrix_rank(M)
    par[p] = np.round((M.conj().T @ chi @ M).diagonal().real / (M.conj().T @ M).diagonal().real, 6)[0]
print('   Fock degrees Lambda^p(W): dimensions', dims, ' chirality by degree', par)
evn = sum(dims[p] for p in (0, 2, 4)); print('   Lambda^even(W) = 1 + 10 + 5 =', evn, '; it is one eigenspace of the chirality: the half-spin module. Which of the two is fixed by W (the vacuum is a pure spinor of one chirality).')
# a second W in the other family (flip one pair) puts the vacuum in the other half-spin module
Wb2 = [Wb[0].conj()] + Wb[1:]; ann2 = [c(w_.conj()) for w_ in Wb2]; u2, s2, vh2 = np.linalg.svd(np.vstack(ann2)); vac2 = vh2[(s2 > 1e-9).sum():].conj().T
print('   chirality of the vacuum of W:', np.round((vac[:, 0].conj() @ chi @ vac[:, 0]).real, 6), '; of the W with one pair conjugated:', np.round((vac2[:, 0].conj() @ chi @ vac2[:, 0]).real, 6))
# a W mixing V_+ and V_-: real index > 0 (W cap Wbar != 0). Example: pair e_1 with e_7 (opposite signs): e_1 + e_7 is real and null.
Wb3 = [(e[0] + e[6]) / np.sqrt(2), (e[1] + e[7]) / np.sqrt(2)] + [Wb[1][...] * 0 + (e[2] - 1j * e[3]) / np.sqrt(2), (e[4] - 1j * e[5]) / np.sqrt(2), (e[8] - 1j * e[9]) / np.sqrt(2)]
Gram3 = np.array([[u @ G @ v for v in Wb3] for u in Wb3])
r3 = 10 - np.linalg.matrix_rank(np.array(Wb3 + [w.conj() for w in Wb3]))
print('   a maximal isotropic W with real directions: isotropic', np.allclose(Gram3, 0), ', real index dim(W cap Wbar) =', r3, ' (no complex structure; a null structure)')
# Krein form: the so(6,4)-invariant Hermitian form on the spinors is indefinite on each half-spin module
Bk = np.eye(32, dtype=complex)
for i in range(6, 10): Bk = Bk @ gam[i]
Bk = Bk / np.sqrt((Bk @ Bk)[0, 0]) if not np.allclose((Bk @ Bk)[0, 0], 0) else Bk
if not np.allclose(Bk, Bk.conj().T): Bk = 1j * Bk
okinv = all(np.allclose((gam[i] @ gam[j]).conj().T @ Bk + Bk @ (gam[i] @ gam[j]), 0) for i in range(10) for j in range(i + 1, 10))
wk = np.linalg.eigvalsh(Pp @ Bk @ Pp); print('   invariant Hermitian form (product of the four negative gammas): invariant', okinv, ', Hermitian', np.allclose(Bk, Bk.conj().T),
      '; on the 16 its signature is (', int((wk > 1e-9).sum()), ',', int((wk < -1e-9).sum()), ')')

# --- Lambda(V) = S (x) S*: the module of a second-order pair ---------------------------------------------------------
# 10 fermionic oscillators: psi^A = wedge with basis vector A, psibar_A = contraction. Use the hyperbolic basis of V (x) C:
# v_1..v_5 = Wb (scaled), v*_1..v*_5 with G(v_a, v*_b) = delta_ab.
n = 10; N = 1 << n
def wedge(k):
    M = np.zeros((N, N))
    for s in range(N):
        if not (s >> k) & 1:
            sign = (-1) ** bin(s & ((1 << k) - 1)).count('1'); M[s | (1 << k), s] = sign
    return M
ext = [wedge(k) for k in range(n)]; iot = [m.T for m in ext]
# basis vectors f_0..f_4 = v_a, f_5..f_9 = v*_a ; Gh[A,B] = G(f_A, f_B)
Gh = np.zeros((10, 10)); Gh[:5, 5:] = np.eye(5); Gh[5:, :5] = np.eye(5)
def cl(A): return ext[A] + sum(Gh[A, Bq] * iot[Bq] for Bq in range(10))      # c(f_A) = f_A wedge + iota_{G f_A}
def cr(A): return ext[A] - sum(Gh[A, Bq] * iot[Bq] for Bq in range(10))      # right-type action (anticommutes with cl up to the grading)
CL = [cl(A) for A in range(10)]; CR = [cr(A) for A in range(10)]
deg = np.diag([(-1.0) ** bin(s).count('1') for s in range(N)])
ok1 = all(np.allclose(CL[A] @ CL[Bq] + CL[Bq] @ CL[A], 2 * Gh[A, Bq] * np.eye(N)) for A in range(10) for Bq in range(10))
ok2 = all(np.allclose(CR[A] @ CR[Bq] + CR[Bq] @ CR[A], -2 * Gh[A, Bq] * np.eye(N)) for A in range(10) for Bq in range(10))
ok3 = all(np.allclose(CL[A] @ CR[Bq] + CR[Bq] @ CL[A], 0) for A in range(10) for Bq in range(10))
print()
print('Lambda(V), dim', N, ': canonical pair {psi^A, psibar_B} = delta: the Clifford algebra of V + V* (neutral, (10,10)).')
print('   c(v) = v wedge + iota_{Gv} generates Cl(V, G):', ok1, ';  chat(v) = v wedge - iota_{Gv} generates Cl(V, -G):', ok2, '; they anticommute:', ok3)
def Xmat(u, w):                                                         # X_{u,w}(x) = G(w,x) u - G(u,x) w, matrix in the f basis
    X = np.zeros((10, 10))
    for x in range(10): X[u, x] += Gh[w, x]; X[w, x] -= Gh[u, x]
    return X
def diag_rep(X): return sum(X[A, Bq] * ext[A] @ iot[Bq] for A in range(10) for Bq in range(10))
def left_rep(u, w): return (CL[u] @ CL[w] - CL[w] @ CL[u]) / 4
def right_rep(u, w): return -(CR[u] @ CR[w] - CR[w] @ CR[u]) / 4
ok4 = all(np.allclose(diag_rep(Xmat(u, w)), left_rep(u, w) + right_rep(u, w)) for u in range(10) for w in range(u + 1, 10))
print('   the natural (derivation) action of so(V) on forms = left spin action + right spin action:', ok4, ' i.e. Lambda(V) = S (x) S* with so(V) diagonal')
simple = [(a, 5 + a + 1) for a in range(4)] + [(3, 4)]                  # e_a - e_{a+1}: X_{v_a, v*_{a+1}} ; e_4 + e_5: X_{v_4, v_5}
cart = [(a, 5 + a) for a in range(5)]                                  # H_a = X_{v_a, v*_a}
def hw_report(rep, label):
    R = np.vstack([rep(u, w) for (u, w) in simple]); u_, s_, vh = np.linalg.svd(R, full_matrices=False)
    # kernel via eigh of R^T R
    Hm = R.T @ R; evs, Uv = np.linalg.eigh(Hm); Kv = Uv[:, evs < 1e-9]
    Hc = [rep(u, w) for (u, w) in cart]
    # simultaneous diagonalisation of the Cartan on the highest-weight space
    Mix = sum((i + 1.37) ** 2 * (Kv.T @ Hc[i] @ Kv) for i in range(5)); ew, Vw = np.linalg.eig(Mix); Kd = Kv @ Vw
    wts = []
    for col in range(Kd.shape[1]):
        v = Kd[:, col]; wts.append(tuple(np.round([(v.conj() @ (Hc[i] @ v) / (v.conj() @ v)).real for i in range(5)], 3)))
    from collections import Counter
    cnt = Counter(wts)
    print(f'   {label}: number of highest-weight vectors (= number of irreducible summands) = {Kv.shape[1]}')
    for wv, m in sorted(cnt.items(), key=lambda t: (-sum(abs(x) for x in t[0]), t[0])): print('        highest weight', wv, ' multiplicity', m)
hw_report(lambda u, w: diag_rep(Xmat(u, w)), 'so(10,C) acting naturally on Lambda(V)')
print('        key: (0,0,0,0,0) = 1; (1,0,0,0,0) = 10; (1,1,0,0,0) = 45; (1,1,1,0,0) = 120; (1,1,1,1,0) = 210; (1,1,1,1,+-1) = 126, 126-bar;')
print('        a 16 or 16-bar would be (1/2,1/2,1/2,1/2,+-1/2): absent.')
hw_report(left_rep, 'so(10,C) acting by the LEFT Clifford action only (the Kaehler-Dirac spinor index)')
print('        (1/2,...,+1/2) = 16, (1/2,...,-1/2) = 16-bar (or the reverse, by convention): Lambda(V) = 32 copies of (16 + 16-bar) for Cl(V,G).')
# chirality of the left action = a Hodge-type operator on forms; does it preserve Lambda^even / Lambda^odd?
chiL = np.eye(N)
for A in range(5): chiL = chiL @ ((CL[A] @ CL[5 + A] - CL[5 + A] @ CL[A]) / 2)
assert np.allclose(chiL @ chiL, np.eye(N))
print('   left chirality: squares to 1; commutes with form parity (-1)^p:', np.allclose(chiL @ deg, deg @ chiL), '; trace on Lambda^even:', round(np.trace(chiL @ (np.eye(N) + deg) / 2)), ' -> Lambda^even is 16 x 16 + 16bar x 16 as a left module (not chiral)')
pdeg = np.array([bin(s).count('1') for s in range(N)])
mixes = sorted({(int(pdeg[i]), int(pdeg[j])) for i, j in zip(*np.nonzero(np.abs(chiL) > 1e-9))})
print('   left chirality maps Lambda^p to Lambda^(10-p):', all(a + b == 10 for a, b in mixes), ' (it is the Hodge star up to phases); its +1 eigenspace has dimension', int(round((np.trace(chiL) + N) / 2)))
P5 = np.diag((pdeg == 5).astype(float)); w5 = np.linalg.eigvalsh(P5 @ (chiL + chiL.T) / 2 @ P5); print('   on Lambda^5 (252): eigenvalues +1 x', int((w5 > 0.5).sum()), ', -1 x', int((w5 < -0.5).sum()), ' -> the 126 and 126-bar')
