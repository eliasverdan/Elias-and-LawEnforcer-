"""Scoping HB, core computations (one process, threads = 1).
Part A: the DeWitt form on Sym^2 R^(3,1): signature, eigenvalues against the observer majorant, the negative
        directions, the compact symmetry (dimension of so(G) intersect so(majorant)) as a function of lambda.
Part B: Cl(6,4) chiral 16, Sym^2(16) = 10 + 126, invariant forms Q10, Q126 (as in RF's rf_build.py, rebuilt here),
        charge conjugation C, spinor bilinears H_a = Tr(B_a S), Delta_A = Tr(B_A S) (A = 5-index sets);
        (B1) Q10, Q126 against the geometric (DeWitt-induced) forms: proportionality and SIGN;
        (B2) compact norms: Frobenius norm against sum |H|^2, sum |Delta|^2 (252 sets, 126 sets, ordered);
        (B3) rotation conventions (hbar Sbar h and diag(1,i)) and the PS decomposition of the images;
        (B4) record's boundary form recovered from (sqrt(a) N10 + sqrt(lam) N126)^2 with kinetic constants;
        (B5) T3 witness: at the rank-one edge with b = 0 a tied Re(e~ s P10) term makes V negative.
Writes hb_core_output.txt via stdout redirect. py -3.11."""
import os
for v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[v] = '1'
import sys, itertools, numpy as np
sys.stdout.reconfigure(encoding='utf-8')
np.set_printoptions(precision=5, suppress=True, linewidth=150)
rng = np.random.default_rng(20261128)

print('=' * 100)
print('PART A: DeWitt form on Sym^2 T*, n = 4, eta = diag(1,-1,-1,-1)')
n = 4
eta4 = np.diag([1., -1., -1., -1.])
symB = []; names = []
for i in range(n):
    for j in range(i, n):
        M = np.zeros((n, n))
        if i == j:
            M[i, i] = 1.
        else:
            M[i, j] = M[j, i] = 1 / np.sqrt(2)
        symB.append(M); names.append(f'h{i}{j}')
symB = np.array(symB)                       # Frobenius-orthonormal (majorant delta = identity in this frame)
def G_lam(lam):
    G = np.zeros((10, 10))
    for a in range(10):
        for b in range(10):
            ha, hb = symB[a], symB[b]
            G[a, b] = np.trace(eta4 @ ha @ eta4 @ hb) + lam * np.trace(eta4 @ ha) * np.trace(eta4 @ hb)
    return G
# Lorentz generators on Sym^2: dh = L h + h L^T, L in so(3,1) (L^T eta + eta L = 0)
def lorentz_gens():
    gens = []
    for i in range(n):
        for j in range(i + 1, n):
            L = np.zeros((n, n)); L[i, j] = 1; L[j, i] = -1 if (i > 0 and j > 0) else 1   # rotations antisym, boosts sym
            assert np.allclose(L.T @ eta4 + eta4 @ L, 0)
            R = np.array([[np.sum(symB[b] * (L @ symB[a] + symB[a] @ L.T)) for a in range(10)] for b in range(10)])
            gens.append(R)
    return gens
LG = lorentz_gens()
def so_dim(G, M):
    """dim of {X in gl(10): X^T G + G X = 0 and X^T M + M X = 0}"""
    rows = []
    E = np.eye(10)
    basis = [np.outer(E[i], E[j]) for i in range(10) for j in range(10)]
    A = np.array([np.concatenate([(X.T @ G + G @ X).ravel(), (X.T @ M + M @ X).ravel()]) for X in basis]).T
    s = np.linalg.svd(A, compute_uv=False)
    return int((s < 1e-9 * s[0]).sum()) + max(0, 100 - A.shape[0])
for lam in (-1.0, -0.75, -0.5, -0.4, -0.3, 0.0):
    G = G_lam(lam)
    ev, U = np.linalg.eigh(G)
    inv = max(np.abs(R.T @ G + G @ R).max() for R in LG)
    print(f' lambda = {lam:+.2f}: eigenvalues vs Frobenius majorant {np.round(ev, 4)}; signature (+{(ev > 1e-12).sum()}, -{(ev < -1e-12).sum()});'
          f' Lorentz invariance {inv:.1e}; dim[so(G) & so(majorant)] = {so_dim(G, np.eye(10))}')
G = G_lam(-0.5)
ev, U = np.linalg.eigh(G)
neg = U[:, ev < 0]
# projector onto V_- and its content
Pm = neg @ neg.T
trace_mode = np.array([np.sum(symB[a] * eta4) for a in range(10)]); trace_mode /= np.linalg.norm(trace_mode)
shift = [np.array([np.sum(symB[a] * (np.outer(np.eye(4)[0], np.eye(4)[k]) + np.outer(np.eye(4)[k], np.eye(4)[0])) / np.sqrt(2)) for a in range(10)]) for k in (1, 2, 3)]
print(' lambda = -1/2: V_- contains the conformal mode eta:', np.allclose(Pm @ trace_mode, trace_mode),
      '; contains h_0i:', all(np.allclose(Pm @ s, s) for s in shift))
print('  G on eta (unit Frobenius):', round(trace_mode @ G @ trace_mode, 12), '; on h_0i:', [round(s @ G @ s, 12) for s in shift],
      '; 1 + n lambda =', 1 + 4 * (-0.5))
print('  so V_- is equal-norm (G = -majorant there) only at lambda = -1/2; dim so(6)+so(4) = 21 reached above only there.')
print('  [Reading: lambda is used up in making the observer-compact symmetry so(6)+so(4); after that G is the standard (6,4)'
      ' form and carries no further number.]')

print('=' * 100)
print('PART B: Cl(6,4), chiral 16, Sym^2(16)')
s0 = np.eye(2); s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1., -1.]).astype(complex)
def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out
Gm = []
for k in range(5):
    pre = [s3] * k; post = [s0] * (4 - k)
    Gm.append(kron(*pre, s1, *post)); Gm.append(kron(*pre, s2, *post))
eta = np.array([1.] * 6 + [-1.] * 4)
E = [Gm[a] if eta[a] > 0 else 1j * Gm[a] for a in range(10)]
G11 = np.eye(32, dtype=complex)
for a in range(10):
    G11 = G11 @ Gm[a]
G11 = G11 * (1j) ** 5
w, Uc = np.linalg.eigh(G11); P16 = Uc[:, w > 0]
pairs = [(a, b) for a in range(10) for b in range(a + 1, 10)]
X16 = []; kind = []
for a, b in pairs:
    M = 0.5 * E[a] @ E[b]
    X16.append(P16.conj().T @ M @ P16); kind.append('k' if eta[a] == eta[b] else 'p')
X16 = np.array(X16); kind = np.array(kind)
# invariant Hermitian form h on the 16 (unique): solve X^dag h + h X = 0
def herm_basis(m):
    B = []
    for i in range(m):
        M = np.zeros((m, m), complex); M[i, i] = 1; B.append(M)
    for i in range(m):
        for j in range(i + 1, m):
            M = np.zeros((m, m), complex); M[i, j] = M[j, i] = 1; B.append(M)
            M = np.zeros((m, m), complex); M[i, j] = 1j; M[j, i] = -1j; B.append(M)
    return B
HB = herm_basis(16)
A_ = np.concatenate([np.array([(X.conj().T @ H + H @ X).ravel() for H in HB]).T for X in X16], axis=0)
A_ = np.concatenate([A_.real, A_.imag], axis=0)
_, sv, Vt = np.linalg.svd(A_)
print(' invariant Hermitian forms on the 16:', int((sv < 1e-10 * sv[0]).sum()))
h = sum(c * H for c, H in zip(Vt[-1], HB)); h = h / np.abs(np.linalg.eigvalsh(h)).max()
wh, Uh = np.linalg.eigh(h)
order = np.argsort(-wh); V16 = Uh[:, order]
W = P16 @ V16                                   # 32 x 16: adapted basis of the chiral 16 (first 8: h = +1 = L)
X16 = np.array([V16.conj().T @ X @ V16 for X in X16]); h = np.diag(np.sign(wh[order]))
# Sym^2(16)
idx = [(i, j) for i in range(16) for j in range(i, 16)]
SB = []
for i, j in idx:
    M = np.zeros((16, 16), complex)
    if i == j: M[i, i] = 1
    else: M[i, j] = M[j, i] = 1 / np.sqrt(2)
    SB.append(M)
SB = np.array(SB); SBf = SB.reshape(136, -1)
to_vec = lambda S: SBf.conj() @ S.ravel()
to_mat = lambda v: np.tensordot(v, SB, axes=1)
rho = np.array([np.array([to_vec(X @ M + M @ X.T) for M in SB]).T for X in X16])
Kf = np.array([[np.trace(X @ Y) for Y in X16] for X in X16]); Kinv = np.linalg.inv(Kf)
Cas = np.einsum('ab,aij,bjk->ik', Kinv, rho, rho)
wc = np.linalg.eigvals(Cas)
vals = sorted(set(np.round(wc.real, 6)))
c10 = [v for v in vals if np.sum(np.isclose(wc.real, v, atol=1e-5)) == 10][0]
c126 = [v for v in vals if np.sum(np.isclose(wc.real, v, atol=1e-5)) == 126][0]
print(f' Casimir eigenvalues: 10 -> {c10}, 126 -> {c126}; ratio C10/C126 = {c10 / c126:.6f}')
P10 = (Cas - c126 * np.eye(136)) / (c10 - c126); P126 = np.eye(136) - P10
print(' P10 Hermitian (orthogonal in the U(16) norm):', np.allclose(P10, P10.conj().T, atol=1e-10))
MB = np.zeros((136, 136), complex)
for a in range(136):
    for b in range(136):
        MB[b, a] = np.trace(SB[a] @ h.conj() @ SB[b].conj().T @ h)
M10 = MB @ P10; M126 = MB @ P126
U10 = np.linalg.svd(P10)[0][:, :10]; U126 = np.linalg.svd(P126)[0][:, :126]

# ---------------- charge conjugation and the bilinears
def find_C(eps):
    # C G_a = eps G_a^T C for all a (Euclidean gammas; then also for E_a since E_a = i G_a on the negative ones)
    # analytic candidates (the first version solved a 10240 x 1024 system with full SVD: 6 GB, abandoned):
    # C_odd = product of the five antisymmetric gammas, C_even = product of the five symmetric ones; verify.
    anti = [a for a in range(10) if np.allclose(Gm[a].T, -Gm[a])]
    symm = [a for a in range(10) if np.allclose(Gm[a].T, Gm[a])]
    for cand in (anti, symm):
        C = np.eye(32, dtype=complex)
        for a in cand:
            C = C @ Gm[a]
        if all(np.allclose(C @ Gm[a], eps * Gm[a].T @ C, atol=1e-12) for a in range(10)):
            return 1, C
    return 0, None
Cs = {}
for eps in (+1, -1):
    k, C = find_C(eps)
    if k:
        C = C / np.abs(np.linalg.eigvals(C)).max()
        ok = all(np.allclose(C @ Gm[a], eps * Gm[a].T @ C, atol=1e-10) for a in range(10))
        Ba = W.T @ C @ E[0] @ W
        print(f' C with C G_a = {eps:+d} G_a^T C: found (unitary: {np.allclose(C @ C.conj().T, np.eye(32), atol=1e-9)}, check {ok});'
              f' chiral block of C E_1 symmetric: {np.allclose(Ba, Ba.T, atol=1e-10)}, norm {np.linalg.norm(Ba):.4f}')
        Cs[eps] = C
# choose the C whose rank-1 chiral block is symmetric and nonzero
Cch = None
for eps, C in Cs.items():
    Ba = W.T @ C @ E[0] @ W
    if np.linalg.norm(Ba) > 1e-6 and np.allclose(Ba, Ba.T, atol=1e-10):
        Cch = C; print(f' using C with eps = {eps:+d}')
        break
def gprod(ix, Lor=True):
    M = np.eye(32, dtype=complex)
    for a in ix:
        M = M @ (E[a] if Lor else Gm[a])
    return M
B1L = [W.T @ Cch @ gprod([a]) @ W for a in range(10)]
B1E = [W.T @ Cch @ gprod([a], False) @ W for a in range(10)]
sets5 = list(itertools.combinations(range(10), 5))
B5L = [W.T @ Cch @ gprod(A) @ W for A in sets5]
B5E = [W.T @ Cch @ gprod(A, False) @ W for A in sets5]
eta5 = np.array([np.prod(eta[list(A)]) for A in sets5])
print(' rank-5 chiral blocks symmetric:', all(np.allclose(B, B.T, atol=1e-10) for B in B5E),
      '; rank-1 symmetric:', all(np.allclose(B, B.T, atol=1e-10) for B in B1E))
print(' Frobenius norms^2: rank 1', sorted(set(np.round([np.linalg.norm(B) ** 2 for B in B1E], 6))),
      ' rank 5', sorted(set(np.round([np.linalg.norm(B) ** 2 for B in B5E], 6))))
# linear maps from the 136 coefficient vector v (S = to_mat(v)) to bilinears: H_a(S) = Tr(B_a S)
def lin_map(Bs):
    return np.array([[np.trace(B @ SB[k]) for k in range(136)] for B in Bs])   # rows: components; cols: coefficients
H1L = lin_map(B1L); H1E = lin_map(B1E); H5L = lin_map(B5L); H5E = lin_map(B5E)
print(' rank-1 bilinears vanish on the 126:', np.abs(H1E @ U126).max() < 1e-10, '; rank-5 vanish on the 10:', np.abs(H5E @ U10).max() < 1e-10)
print(' rank of the 252 rank-5 bilinears on the 126:', np.linalg.matrix_rank(H5E @ U126, 1e-8), '(self-duality pairs them)')

print('-' * 100)
print('(B1) real-fibre forms against the geometric (DeWitt-induced) forms, on random vectors of each piece')
G10 = H1L.conj().T @ np.diag(eta) @ H1L            # v^dag G10 v = sum_a eta_a |H_a|^2
G126 = H5L.conj().T @ np.diag(eta5) @ H5L          # sum over the 252 sets with the induced signs
def ratio_on(Mq, Mg, Ub, nsamp=6):
    r = []
    for _ in range(nsamp):
        x = Ub @ (rng.normal(size=Ub.shape[1]) + 1j * rng.normal(size=Ub.shape[1]))
        r.append((x.conj() @ Mq @ x).real / (x.conj() @ Mg @ x).real)
    return np.array(r)
r10 = ratio_on(M10, G10, U10); r126 = ratio_on(M126, G126, U126)
print(f'  Q10 / G10   on the 10 : {np.round(r10, 8)}')
print(f'  Q126 / G126 on the 126: {np.round(r126, 8)}')
print('  matrix proportionality on each piece:',
      np.allclose(U10.conj().T @ M10 @ U10, r10[0] * U10.conj().T @ G10 @ U10, atol=1e-9),
      np.allclose(U126.conj().T @ M126 @ U126, r126[0] * U126.conj().T @ G126 @ U126, atol=1e-9))
print('  relative sign of the two proportionality constants:', np.sign(r10[0] * r126[0]))
# invariance of the geometric forms under noncompact generators
inv10 = max(np.abs(r.conj().T @ G10 + G10 @ r).max() for r in rho); inv126 = max(np.abs(r.conj().T @ G126 + G126 @ r).max() for r in rho)
print(f'  Spin(6,4) invariance of the geometric forms: G10 {inv10:.1e}, G126 {inv126:.1e}')

print('-' * 100)
print('(B2) compact norms: Frobenius (U(16), = Tr S S^dag up to the basis normalisation) against the bilinear sums')
N10m = P10; N126m = P126
E10 = H1E.conj().T @ H1E; E126_252 = H5E.conj().T @ H5E
e10 = ratio_on(E10, N10m, U10); e126 = ratio_on(E126_252, N126m, U126)
print(f'  sum_a |H_a|^2 / |S|^2 on the 10       : {np.round(e10, 8)}')
print(f'  sum_252 |Delta_A|^2 / |S|^2 on the 126 : {np.round(e126, 8)}')
print(f'  -> potential (|H|^2 + |Delta|^2_252)^2 with kinetic |S|^2:   pF/lambda_N = (r10/r126)^2 = {(e10[0] / e126[0]) ** 2:.6f}')
print(f'  -> same with 126 independent sets (half the 252 sum):        pF/lambda_N = {(e10[0] / (e126[0] / 2)) ** 2:.6f}')
print(f'  -> same with no 1/5! (ordered indices, 120 x the 252 sum):   pF/lambda_N = {(e10[0] / (120 * e126[0])) ** 2:.3e}')
print(f'  -> reversed (potential |S|^2 squared, kinetic geometric):     pF/lambda_N = {(e126[0] / e10[0]) ** 2:.6f}')
print('  -> both from one structure: pF/lambda_N = 1 identically (the ratio cancels in canonical fields).')
# the rotated geometric forms: Weyl trick B^L_a = i B^E_a on negative a -> eta_a |H^L_a|^2 = -|H^E_a|^2 there
print('  Weyl trick: |H^L_a| = |H^E_a| for every a:', np.allclose(np.abs(H1L), np.abs(H1E)), ' rank 5:', np.allclose(np.abs(H5L), np.abs(H5E)))

print('-' * 100)
print('(B3) rotation conventions and the PS content of the images')
blk = np.array(['LL' if (i < 8 and j < 8) else ('RR' if (i >= 8 and j >= 8) else 'LR') for i, j in idx])
D = np.array([h[i, i].real * h[j, j].real for i, j in idx])                 # Sbar -> hbar Sbar h on SB (real) basis
Rr = np.array([1 if b == 'LL' else (-1 if b == 'RR' else 1j) for b in blk])  # S -> U S U^T, U = diag(1_8, i 1_8)
imgA10 = np.diag(D) @ M10; imgA126 = np.diag(D) @ M126
imgB10 = np.diag(Rr) @ M10 @ np.diag(Rr); imgB126 = np.diag(Rr) @ M126 @ np.diag(Rr)
print('  convention A (hbar Sbar h): Q10 -> P10:', np.allclose(imgA10, P10, atol=1e-10), '; Q126 -> P126:', np.allclose(imgA126, P126, atol=1e-10))
print('  convention B (diag(1,i)): images Hermitian:', np.allclose(imgB10, imgB10.conj().T, atol=1e-10), np.allclose(imgB126, imgB126.conj().T, atol=1e-10),
      '; Q10 -> P10:', np.allclose(imgB10, P10, atol=1e-10), '; sum -> identity:', np.allclose(imgB10 + imgB126, np.eye(136), atol=1e-10))
mLR = blk == 'LR'; mD = blk != 'LR'
for nm, img in (('B: image of Q10 ', imgB10), ('B: image of Q126', imgB126)):
    dLR = np.abs(img[np.ix_(mLR, mLR)] - (P10 if '10 ' in nm else P126)[np.ix_(mLR, mLR)]).max()
    cross = np.abs(img[np.ix_(mLR, mD)]).max()
    print(f'  {nm}: on the LR block (Phi, Sigma) equal to the compact projector: {dLR < 1e-10}; LR-LL/RR cross terms {cross:.1e}')
# LL+RR part: the 6-dim pieces
sub = np.ix_(mD, mD)
PB10 = imgB10[sub]; PA10 = P10[sub]
evB = np.linalg.eigvalsh(PB10); evA = np.linalg.eigvalsh(PA10)
print(f'  on LL+RR: rank of image-B of Q10 {int((evB > 1e-9).sum())} (eigs in [{evB.min():.3f},{evB.max():.3f}]), of P10 {int((evA > 1e-9).sum())};'
      f' overlap Tr(PB10 PA10)/6 = {np.trace(PB10 @ PA10).real / 6:.6f}  (0 => the sextets swap)')
# check that image-B of Q10 on LL+RR equals P126's sextet part: P126 restricted to LL+RR minus the decuplets
# identify the 126's sextet in LL+RR as the complement in the 12-dim sextet space (LL sextet + RR sextet) of the 10's
sext = np.linalg.svd(PA10)[0][:, :6]
# LL sextet and RR sextet spaces: projections of the 10's sextet onto LL and RR
LLm = np.array([b == 'LL' for b in blk[mD]]); RRm = ~LLm
sLL = sext * LLm[:, None]; sRR = sext * RRm[:, None]
sextspace = np.linalg.svd(np.concatenate([sLL, sRR], axis=1))[0][:, :12]
P_sext12 = sextspace @ sextspace.conj().T
T126 = P_sext12 - sext @ sext.conj().T
print('  image-B of Q10 on LL+RR equals the 126 sextet projector:', np.allclose(PB10, T126, atol=1e-9))
print('  [so convention B swaps only T10 <-> T126; Phi, Sigma, Delta_L, Delta_R images unchanged]')

print('-' * 100)
print('(B4) the record\'s boundary from (sqrt(a) N10 + sqrt(lam) N126)^2 with kinetic Z10 N10 + Z126 N126')
# PS projectors in the compact (Frobenius) norm: Phi = LR & 10; Sigma = LR & 126; Delta = (LL+RR) & 126 minus T126; T10
def proj_from(mask_rows, P):
    Pm_ = np.diag(mask_rows.astype(float)) @ P @ np.diag(mask_rows.astype(float))
    return Pm_
PPhi = proj_from(mLR, P10); PSig = proj_from(mLR, P126)
Pext = np.zeros((136, 136), complex); Pext[np.ix_(mD, mD)] = sext @ sext.conj().T          # T10
PT126 = np.zeros((136, 136), complex); PT126[np.ix_(mD, mD)] = T126
PDel = np.zeros((136, 136), complex); PDel[np.ix_(mD, mD)] = np.eye(mD.sum()) - P_sext12
print('  ranks: Phi', np.linalg.matrix_rank(PPhi, 1e-8), 'Sigma', np.linalg.matrix_rank(PSig, 1e-8), 'Delta_L+Delta_R',
      np.linalg.matrix_rank(PDel, 1e-8), 'T10', np.linalg.matrix_rank(Pext, 1e-8), 'T126', np.linalg.matrix_rank(PT126, 1e-8))
print('  N10 = F + |T10|^2:', np.allclose(P10, PPhi + Pext, atol=1e-9), '; N126 = A + S + |T126|^2:', np.allclose(P126, PSig + PDel + PT126, atol=1e-9))
print('  Phi projector = identity on the LR&10 subspace (canonical weight 1, no Clebsch):',
      np.allclose(PPhi @ PPhi, PPhi, atol=1e-9), '; Sigma likewise:', np.allclose(PSig @ PSig, PSig, atol=1e-9))
for (a, lam, Z10, Z126, cfac) in ((0.3, 1.0, 1.0, 1.0, 1.0), (0.3, 1.0, 1.3, 0.8, 1.0), (0.3, 1.0, 1.0, 1.0, 0.9)):
    x = rng.normal(size=136) + 1j * rng.normal(size=136)
    # canonical fields: N10c = Z10 N10(x) means field rescaled; V in terms of canonical norms
    N10c = (x.conj() @ P10 @ x).real; N126c = (x.conj() @ P126 @ x).real
    F = (x.conj() @ PPhi @ x).real; S_ = (x.conj() @ PSig @ x).real; A_n = (x.conj() @ PDel @ x).real
    t10 = (x.conj() @ Pext @ x).real; t126 = (x.conj() @ PT126 @ x).real
    c = cfac * 2 * np.sqrt(a * lam)
    Vd = a * (N10c / Z10) ** 2 + lam * (N126c / Z126) ** 2 + c * (N10c / Z10) * (N126c / Z126)
    lN = lam / Z126 ** 2; pF = a / Z10 ** 2; pS = lam / Z126 ** 2
    s = cfac
    Vr = (lN * (A_n + t126) ** 2 + pF * (F + t10) ** 2 + pS * S_ ** 2 + 2 * s * np.sqrt(lN * pF) * (A_n + t126) * (F + t10)
          + 2 * np.sqrt(lN * pS) * (A_n + t126) * S_ + 2 * s * np.sqrt(pF * pS) * (F + t10) * S_)
    print(f'  a={a}, lam={lam}, Z10={Z10}, Z126={Z126}, c/(2sqrt(a lam))={cfac}: V identical to record form with'
          f' lN={lN:.4f}, pF/lN={pF / lN:.4f} (= (a/lam)(Z126/Z10)^2 = {(a / lam) * (Z126 / Z10) ** 2:.4f}), pS/lN=1, sAS=1,'
          f' sAF=sFS={s}: {np.isclose(Vd, Vr, rtol=1e-12)}')
print('  [sextets: T126 enters with Delta (as H_b\'s sextet); T10 enters with Phi at weight pF: a second sextet H_b lacks]')
# unrotated real-fibre square in compact variables (M4)
x = U10 @ (rng.normal(size=10) + 1j * rng.normal(size=10)) + U126 @ (rng.normal(size=126) + 1j * rng.normal(size=126))
q10 = (x.conj() @ M10 @ x).real; q126 = (x.conj() @ M126 @ x).real
F = (x.conj() @ PPhi @ x).real; S_ = (x.conj() @ PSig @ x).real; A_n = (x.conj() @ PDel @ x).real
t10 = (x.conj() @ Pext @ x).real; t126 = (x.conj() @ PT126 @ x).real
print('  real fibre, no rotation: Q10 = |T10|^2 - F:', np.isclose(q10, t10 - F), '; Q126 = A + |T126|^2 - S:', np.isclose(q126, A_n + t126 - S_),
      ' -> (sqrt(lam) A - sqrt(a) F - sqrt(lam) S)^2 up to sextets: wrong portal signs (SQ C2)')

print('-' * 100)
print('(B5) T3 witness: rank-one edge, b = 0, plus a tied PQ-charged term 2 Re(e~ s P10), s = sqrt(a)Q10 + sqrt(lam)Q126')
beta = H1L.T @ np.diag(eta) @ H1L        # holomorphic P10(v) = v^T beta v = sum_a eta_a H_a^2
inv_b = max(np.abs(r.T @ beta + beta @ r).max() for r in rho)
print(f'  P10 = sum eta_a H_a^2 invariant: {inv_b:.1e}; vanishes on the 126: {np.abs(U126.T @ beta @ U126).max():.1e}')
a, lam = 0.3, 1.0
def parts(v):
    return (v.conj() @ M10 @ v).real, (v.conj() @ M126 @ v).real, v @ beta @ v
found = 0
for trial in range(200):
    x10 = U10 @ (rng.normal(size=10) + 1j * rng.normal(size=10)); x126 = U126 @ (rng.normal(size=126) + 1j * rng.normal(size=126))
    q10, _, _ = parts(x10); _, q126, _ = parts(x126)
    t = np.sqrt(max(-np.sqrt(a) * q10 / (np.sqrt(lam) * q126), 0)) if q126 != 0 else 0
    if t <= 0: continue
    v0 = x10 + t * x126
    q10, q126, p = parts(v0)
    s0 = np.sqrt(a) * q10 + np.sqrt(lam) * q126
    if abs(p) < 1e-3: continue
    e = 0.01; q126_0 = parts(v0)[1]
    Vun = s0 ** 2 + 2 * (-e * np.conj(q126_0 * p) / abs(q126_0 * p) * q126_0 * p).real
    print(f'  untied term e Q126 P10 alone, on the null set (s = {s0:.1e}): V = {Vun:.3e} (< 0: {Vun < 0})')
    for e in (0.1, 0.01):
        # move slightly off the null set and choose the phase of e~ against the sign of s
        v = v0 + 1e-3 * x126
        q10, q126, p = parts(v); s = np.sqrt(a) * q10 + np.sqrt(lam) * q126
        et = -np.sign(s) * e * np.conj(p) / abs(p)
        Vtot = s ** 2 + 2 * (et * s * p).real
        print(f'  witness {found}: s on null set {s0:.1e}; off it s = {s:.3e}, |P10| = {abs(p):.3f}, |e~| = {e}: V = {Vtot:.3e} (< 0: {Vtot < 0})')
    found += 1
    if found >= 2: break
print('  [V is a homogeneous quartic, so V < 0 at one point means unbounded below: at b = 0 the tied b84-type term must vanish]')
print('done')
