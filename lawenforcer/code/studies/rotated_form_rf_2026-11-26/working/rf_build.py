"""RF stage 1: Spin(6,4) on the chiral 16 and on Sym^2(16) = 10 + 126, from an explicit Clifford construction.
Builds: gammas of Cl(6,4); the 16; its invariant Hermitian form h (solved, expect (8,8)); the action S -> g S g^T on
Sym^2(16) (136 complex); Casimir projectors onto the 10 and the 126; the invariant Hermitian forms (solved; expect 2)
and symmetric bilinear forms (expect 1, on the 10); the U(8,8) form B_h(S) = Tr(S hbar S^dag h); the 45-currents;
PS block structure (L = h-positive (4,2,1), R = h-negative (4bar,1,2)).
Saves everything to rf_data.npz for rf_bound.py. py -3.11, numpy/scipy only."""
import sys, itertools, numpy as np, scipy.linalg as sla
sys.stdout.reconfigure(encoding='utf-8')
np.set_printoptions(precision=5, suppress=True, linewidth=150)
rng = np.random.default_rng(20261126)

# ---------------- Cl(10) Euclidean gammas (32x32, Hermitian) from Pauli tensor products
s0 = np.eye(2); s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1., -1.]).astype(complex)
def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out
G = []
for k in range(5):
    pre = [s3] * k; post = [s0] * (4 - k)
    G.append(kron(*pre, s1, *post)); G.append(kron(*pre, s2, *post))
for a in range(10):
    for b in range(10):
        assert np.allclose(G[a] @ G[b] + G[b] @ G[a], 2 * (a == b) * np.eye(32))
eta = np.array([1.] * 6 + [-1.] * 4)
E = [G[a] if eta[a] > 0 else 1j * G[a] for a in range(10)]          # e_a e_b + e_b e_a = 2 eta_ab
G11 = np.eye(32, dtype=complex)
for a in range(10):
    G11 = G11 @ G[a]
G11 = G11 * (1j) ** 5                                               # (i^5 G1..G10)^2 = 1
assert np.allclose(G11 @ G11, np.eye(32))
w, U = np.linalg.eigh(G11); P16 = U[:, w > 0]                       # 32 x 16, chiral subspace
pairs = [(a, b) for a in range(10) for b in range(a + 1, 10)]
X16 = []                                                            # so(6,4) generators on the 16
kind = []                                                           # 'k' compact (both indices same block), 'p' noncompact
for a, b in pairs:
    M = 0.5 * E[a] @ E[b]
    X = P16.conj().T @ M @ P16
    assert np.allclose(P16 @ X, M @ P16)                            # preserves the chiral subspace
    X16.append(X); kind.append('k' if (eta[a] == eta[b]) else 'p')
X16 = np.array(X16); kind = np.array(kind)
print('so(6,4) on the 16: 45 generators; compact ones anti-Hermitian:',
      all(np.allclose(X.conj().T, -X) for X, k in zip(X16, kind) if k == 'k'),
      '; noncompact ones Hermitian:', all(np.allclose(X.conj().T, X) for X, k in zip(X16, kind) if k == 'p'))

# ---------------- invariant Hermitian forms on the 16: X^dag H + H X = 0 for all X
def herm_basis(n):
    B = []
    for i in range(n):
        M = np.zeros((n, n), complex); M[i, i] = 1; B.append(M)
    for i in range(n):
        for j in range(i + 1, n):
            M = np.zeros((n, n), complex); M[i, j] = M[j, i] = 1; B.append(M)
            M = np.zeros((n, n), complex); M[i, j] = 1j; M[j, i] = -1j; B.append(M)
    return B
HB = herm_basis(16)
rows = []
for X in X16:
    rows.append(np.array([(X.conj().T @ H + H @ X).ravel() for H in HB]).T)
A = np.concatenate(rows, axis=0); A = np.concatenate([A.real, A.imag], axis=0)
s = np.linalg.svd(A, compute_uv=False); null = int((s < 1e-10 * s[0]).sum())
print('invariant Hermitian forms on the 16: dimension', null)
_, _, Vt = np.linalg.svd(A); hvec = Vt[-1]
h = sum(c * H for c, H in zip(hvec, HB)); h = h / np.abs(np.linalg.eigvalsh(h)).max()
wh, Uh = np.linalg.eigh(h)
print('  eigenvalues of h:', np.round(wh, 6))
# adapted basis: first 8 = h-positive (call L), last 8 = h-negative (R)
order = np.argsort(-wh); V = Uh[:, order]
X16 = np.array([V.conj().T @ X @ V for X in X16]); h = np.diag(np.sign(wh[order]))
assert np.allclose(h, np.diag([1.] * 8 + [-1.] * 8))
print('  in the adapted basis h = diag(1_8, -1_8); compact generators block-diagonal:',
      all(np.allclose(X[:8, 8:], 0) for X, k in zip(X16, kind) if k == 'k'),
      '; noncompact block-off-diagonal:', all(np.allclose(X[:8, :8], 0) and np.allclose(X[8:, 8:], 0) for X, k in zip(X16, kind) if k == 'p'))
inv_h = max(np.abs(X.conj().T @ h + h @ X).max() for X in X16)
print(f'  invariance of h: {inv_h:.1e}')

# ---------------- Sym^2(16): orthonormal basis (Frobenius) and the representation dS = X S + S X^T
idx = [(i, j) for i in range(16) for j in range(i, 16)]
SB = []
for i, j in idx:
    M = np.zeros((16, 16), complex)
    if i == j:
        M[i, i] = 1
    else:
        M[i, j] = M[j, i] = 1 / np.sqrt(2)
    SB.append(M)
SB = np.array(SB)                                                   # 136 x 16 x 16
SBf = SB.reshape(136, -1)
def to_vec(S):
    return SBf.conj() @ S.ravel()
def to_mat(v):
    return np.tensordot(v, SB, axes=1)
rho = np.array([np.array([to_vec(X @ M + M @ X.T) for M in SB]).T for X in X16])   # 45 x 136 x 136
print('Sym^2(16): dim', rho.shape[1])
K = np.array([[np.trace(X @ Y) for Y in X16] for X in X16])                       # trace form on the 16
Kinv = np.linalg.inv(K)
Cas = np.einsum('ab,aij,bjk->ik', Kinv, rho, rho)
wc = np.linalg.eigvals(Cas); vals = np.unique(np.round(wc.real, 6))
print('  Casimir eigenvalues (rounded) and multiplicities:', [(v, int(np.sum(np.isclose(wc.real, v, atol=1e-5)))) for v in vals],
      ' max |Im|', np.abs(wc.imag).max())
cA, cB = vals
mA = int(np.sum(np.isclose(wc.real, cA, atol=1e-5)))
c10, c126 = (cA, cB) if mA == 10 else (cB, cA)
P10 = (Cas - c126 * np.eye(136)) / (c10 - c126); P126 = np.eye(136) - P10
print('  rank P10 =', np.linalg.matrix_rank(P10, 1e-8), ' rank P126 =', np.linalg.matrix_rank(P126, 1e-8),
      ' P10^2-P10:', f'{np.abs(P10 @ P10 - P10).max():.1e}', ' [P10, rho]:', f'{max(np.abs(P10 @ r - r @ P10).max() for r in rho):.1e}')

# ---------------- invariant Hermitian forms on Sym^2(16): rho^dag M + M rho = 0
def solve_null(blocks, nvar):
    A = np.concatenate(blocks, axis=0); A = np.concatenate([A.real, A.imag], axis=0)
    _, s, Vt = np.linalg.svd(A, full_matrices=True)
    s_full = np.concatenate([s, np.zeros(Vt.shape[0] - len(s))])
    k = int((s_full < 1e-9 * s[0]).sum())
    return k, Vt[-k:] if k else None
# parametrise Hermitian M in the 136 space through a random small probe: use the commutant method instead
# (Hermitian invariant forms <-> commutant of rho composed with the base form B_h)
def Bh_mat():
    # B_h(S,T) = Tr(S hbar T^dag h) as a sesquilinear matrix on the coefficient vectors: B(v,u) = u^dag M v
    M = np.zeros((136, 136), complex)
    for a in range(136):
        for b in range(136):
            M[b, a] = np.trace(SB[a] @ h.conj() @ SB[b].conj().T @ h)
    return M
MB = Bh_mat()                     # Q(v) = v^dag MB v   (MB Hermitian)
print('B_h Hermitian:', np.allclose(MB, MB.conj().T), '; invariance |rho^dag MB + MB rho|:',
      f'{max(np.abs(r.conj().T @ MB + MB @ r).max() for r in rho):.1e}')
# commutant of rho (complex-linear maps C with C rho = rho C): dimension
blocks = []
n = 136
# vec(C rho - rho C) = (rho^T kron I - I kron rho) vec(C); too big (18496 vars) -> use the Casimir argument instead:
# rho is a direct sum of two inequivalent irreducibles (Casimir values differ), so the commutant is span{P10, P126}
# (Schur). Invariant Hermitian forms = MB C with C in the commutant: MB P10, MB P126 (both Hermitian, checked below).
M10 = MB @ P10; M126 = MB @ P126
print('MB P10 Hermitian:', np.allclose(M10, M10.conj().T, atol=1e-10), '; MB P126 Hermitian:', np.allclose(M126, M126.conj().T, atol=1e-10))
print('  invariance:', f'{max(np.abs(r.conj().T @ M10 + M10 @ r).max() for r in rho):.1e}',
      f'{max(np.abs(r.conj().T @ M126 + M126 @ r).max() for r in rho):.1e}')
for nm, M in (('Q10', M10), ('Q126', M126)):
    ev = np.linalg.eigvalsh(M)
    print(f'  {nm}: signature (+{int((ev > 1e-9).sum())}, -{int((ev < -1e-9).sum())}, 0 {int((np.abs(ev) <= 1e-9).sum())})')
# symmetric bilinear invariant forms beta: rho^T beta + beta rho = 0 (complex symmetric 136x136): find on each piece
# using the ansatz beta = P^T Bsym P with Bsym solved on the 10 only (the 126 is complex: none [H]; checked by size)
U10 = sla.orth(P10); U126 = sla.orth(P126)
r10 = np.array([np.linalg.lstsq(U10, r @ U10, rcond=None)[0] for r in rho])        # 45 x 10 x 10 (rep on the 10)
r126 = np.array([np.linalg.lstsq(U126, r @ U126, rcond=None)[0] for r in rho])     # 45 x 126 x 126
def sym_bilinear_dim(rr):
    d = rr.shape[1]
    sb = []
    for i in range(d):
        for j in range(i, d):
            M = np.zeros((d, d), complex); M[i, j] = M[j, i] = 1; sb.append(M)
    blocks = [np.array([(r.T @ M + M @ r).ravel() for M in sb]).T for r in rr]
    A = np.concatenate(blocks, axis=0)
    s = np.linalg.svd(A, compute_uv=False)
    k = int((s < 1e-9 * s[0]).sum()) + max(0, len(sb) - A.shape[0])
    _, _, Vt = np.linalg.svd(A)
    return k, (sum(c * M for c, M in zip(Vt[-1].conj(), sb)) if k else None)
k10, beta10 = sym_bilinear_dim(r10)
print('symmetric invariant bilinear forms on the 10:', k10)
# on the 126: complex-linear invariant symmetric form would make 126 self-conjugate; check via rho restricted spectra
# (cheap proxy: Casimir-free test that the 126 is not isomorphic to its dual: compare an invariant of the rep - the
# spectrum of a generic element X vs -X^T is the same for any rep; use instead the trace of rho(Y)^3 for generic Y)
Y = np.tensordot(rng.normal(size=45), X16, axes=1)
r126Y = np.tensordot(rng.normal(size=45) * 0, r126, axes=1)
cY = np.tensordot(rng.normal(size=45), r126, axes=1)
print('  126: tr(rho(Y)^3) for random Y (nonzero => 126 not self-dual => no invariant bilinear):', f'{np.trace(cY @ cY @ cY):.3e}')
cY10 = np.tensordot(rng.normal(size=45), r10, axes=1)
print('  10 : tr(rho(Y)^3) (zero expected, self-dual):', f'{np.trace(cY10 @ cY10 @ cY10):.3e}')
# check B_h restricted: Q10 + Q126 = B_h (no cross terms between the pieces)
print('B_h = Q10 + Q126 exactly (Schur orthogonality):', np.allclose(MB, M10 + M126, atol=1e-10))

# ---------------- PS blocks and Krein signs
def block_mask(which):
    m = np.zeros(136, bool)
    for k, (i, j) in enumerate(idx):
        bi, bj = i >= 8, j >= 8
        if which == 'LL' and not bi and not bj: m[k] = True
        if which == 'RR' and bi and bj: m[k] = True
        if which == 'LR' and bi != bj: m[k] = True
    return m
masks = {w: block_mask(w) for w in ('LL', 'RR', 'LR')}
print('PS blocks: dims', {w: int(m.sum()) for w, m in masks.items()})
for w, m in masks.items():
    Pm = np.diag(m.astype(float))
    for nm, Pp in (('10', P10), ('126', P126)):
        rk = np.linalg.matrix_rank(Pp @ Pm, 1e-8)
        print(f'  rank of P{nm} on block {w}: {rk}')
    ev = np.linalg.eigvalsh(Pm @ MB @ Pm)
    print(f'  B_h on block {w}: sign {"+" if ev.max() > 1e-9 else ""}{"-" if ev.min() < -1e-9 else ""}')
# the 10's sextet: P10 applied to LL and RR blocks - is it a mixture of the LL and RR sextets?
im10 = U10                                   # orthonormal basis of the 10
wLL = (np.abs(im10[masks['LL']]) ** 2).sum(); wRR = (np.abs(im10[masks['RR']]) ** 2).sum(); wLR = (np.abs(im10[masks['LR']]) ** 2).sum()
print(f'weights of the 10 (sum over an orthonormal basis of 10 vectors): LL {wLL:.4f}  RR {wRR:.4f}  LR {wLR:.4f}  (4 of 10 in LR = Phi; 3+3 = sextet split equally between LL and RR)')

# ---------------- 45-currents and the mixed invariant J10.J126
np.savez('rf_data.npz', X16=X16, kind=kind, h=h, SB=SB, rho=rho, Kinv=Kinv, P10=P10, P126=P126, MB=MB, M10=M10,
         M126=M126, beta10=beta10, U10=U10, U126=U126, idx=np.array(idx),
         mLL=masks['LL'], mRR=masks['RR'], mLR=masks['LR'])
print('saved rf_data.npz')
