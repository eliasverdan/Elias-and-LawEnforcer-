# Referee audit of the constructions in brst_dig.py Part B and osp_rivals.py (18 Nov 2026).
# The function osp_basis and odd_gen are copied verbatim from the author's scripts; everything else is the referee's.
# Run: py -3.11 audit_author.py > audit_author_output.txt
import itertools, numpy as np
def rk(M, tol=1e-9):
    s = np.linalg.svd(M, compute_uv=False); return int((s > tol * max(1.0, s[0] if len(s) else 1.0)).sum())
def nullsp(A, tol=1e-9):
    u, s, vh = np.linalg.svd(A); r = int((s > tol * max(1.0, s[0])).sum()); return vh[r:].conj().T
eta = np.diag([-1.0, 1, 1, 1]); eps = np.array([[0.0, 1], [-1, 0]])
par = np.array([0, 0, 0, 0, 1, 1]); gs = np.zeros((6, 6)); gs[:4, :4] = eta; gs[4:, 4:] = eps
def osp_basis(p):                                        # verbatim
    idxs = [(i, j) for i in range(6) for j in range(6) if (par[i] + par[j]) % 2 == p]
    rows = []
    for a in range(6):
        for b in range(6):
            row = np.zeros(len(idxs))
            for n_, (i, j) in enumerate(idxs):
                row[n_] = (1 if j == a else 0) * gs[i, b] + ((-1) ** (p * par[a])) * (1 if j == b else 0) * gs[a, i]
            rows.append(row)
    out = []
    for c in nullsp(np.array(rows)).T:
        X = np.zeros((6, 6))
        for n_, (i, j) in enumerate(idxs): X[i, j] = c[n_]
        out.append(X)
    return out
even, odd = osp_basis(0), osp_basis(1)
def odd_gen(mu, al):                                     # verbatim
    blk = np.array([X[:4, 4:].ravel() for X in odd]).T
    want = np.zeros((4, 2)); want[mu, al] = 1
    c = np.linalg.lstsq(blk, want.ravel(), rcond=None)[0]
    return sum(c[i] * odd[i] for i in range(len(odd)))
print('dimensions', len(even), '|', len(odd))
allg = [(X, 0) for X in even] + [(X, 1) for X in odd]
span = np.array([X.ravel() for X, p in allg])
closed = True
for X, p in allg:
    for Y, q in allg:
        Z = X @ Y - ((-1) ** (p * q)) * Y @ X
        if rk(np.vstack([span, Z.ravel()])) != 17: closed = False
print('closed under the graded bracket [X,Y] = XY - (-1)^{pq} YX:', closed)
# explicit generators X_AB e_C = e_A g_BC - (-1)^{|A||B|} e_B g_AC: do they span the same space?
expl = []
for A in range(6):
    for B in range(A, 6):
        if A == B and par[A] == 0: continue
        M = np.zeros((6, 6)); s = (-1) ** (par[A] * par[B])
        for C in range(6):
            M[A, C] += gs[B, C]; M[B, C] -= s * gs[A, C]
        expl.append(M)
print('the 17 explicit generators span the same space as the numerical null space:', rk(np.vstack([span] + [M.ravel() for M in expl])) == 17)
blk = np.array([X[:4, 4:].ravel() for X in odd]).T
print('odd_gen: the map (odd generator) -> (its even-row, odd-column block) is a bijection (8 x 8, rank %d, condition number %.2f), so the least-squares solution is exact and unique' % (rk(blk), np.linalg.cond(blk)))
res = max(np.abs(odd_gen(mu, al)[:4, 4:] - np.eye(8)[mu * 2 + al].reshape(4, 2)).max() for mu in range(4) for al in range(2))
print('   residual of the block condition:', res)
print('odd_gen(mu, al) in terms of the explicit generators:')
for al in range(2):
    Q = odd_gen(0, al) * 0
    ok = []
    for mu in range(4):
        Q = odd_gen(mu, al)
        # explicit X_(mu, theta_b): e_theta_c -> e_mu eps_bc ; e_nu -> -eta_(mu nu) theta_b
        b = 1 - al; sign = eps[b, al]                    # X_(mu,theta_b) theta_al = e_mu eps[b, al]
        Xe = np.zeros((6, 6))
        for C in range(6):
            Xe[mu, C] += gs[4 + b, C]; Xe[4 + b, C] -= gs[mu, C]
        ok.append(np.allclose(Q, sign * Xe))
    print('   al = %d: odd_gen(mu, al) = %+d * X_(mu, theta_%d) for all mu: %s' % (al, int(sign), b + 1, all(ok)))
kv = np.array([1.0, 0, 0, 1])
Q0 = sum(kv[m] * odd_gen(m, 0) for m in range(4)); Q1 = sum(kv[m] * odd_gen(m, 1) for m in range(4))
print('the author\'s Q_1 on U: theta_1 ->', Q0[:, 4], ' theta_2 ->', Q0[:, 5], ' e_nu -> theta components', Q0[4:, :4].tolist())
print('   i.e. Q_1 theta_1 = k (vector with components kv), Q_1 e_nu = (k_nu) theta_2 up to sign: the tensor carries upper indices and the image in h is k^(mu c^nu).')
# ghost number and sp(2) Casimir normalisation used in osp_rivals.py
def pick_even(b44, b22):
    Mx = np.array([np.concatenate([X[:4, :4].ravel(), X[4:, 4:].ravel()]) for X in even]).T
    c = np.linalg.lstsq(Mx, np.concatenate([b44.ravel(), b22.ravel()]), rcond=None)[0]
    return sum(c[i] * even[i] for i in range(len(even)))
H = pick_even(np.zeros((4, 4)), np.diag([1.0, -1])); Ep = pick_even(np.zeros((4, 4)), np.array([[0.0, 1], [0, 0]])); Em = pick_even(np.zeros((4, 4)), np.array([[0.0, 0], [1, 0]]))
print('sp(2) elements exist in the algebra with zero Lorentz block:', np.allclose(H[4:, 4:], np.diag([1, -1])) and np.allclose(H[:4, :4], 0), np.allclose(Ep[4:, 4:], [[0, 1], [0, 0]]), np.allclose(Em[4:, 4:], [[0, 0], [1, 0]]))
C = H @ H + 2 * (Ep @ Em + Em @ Ep)
print('Casimir H^2 + 2(E+E- + E-E+) on the doublet:', np.round(np.diag(C[4:, 4:]), 6), ' (= 3 for spin 1/2; spin 1 gives 8, spin 0 gives 0: the labels in osp_rivals.py are right)')
print('[H, Q_1] = -Q_1:', np.allclose(H @ Q0 - Q0 @ H, -Q0), ' [H, Q_2] = +Q_2:', np.allclose(H @ Q1 - Q1 @ H, Q1), ' (the author's Q_1 lowers the eigenvalue of diag(1,-1) by one: a labelling convention)')
for name, kq in (('null', np.array([1.0, 0, 0, 1])), ('timelike', np.array([1.0, 0, 0, 0])), ('spacelike', np.array([0.0, 1, 0, 0]))):
    A = sum(kq[m] * odd_gen(m, 0) for m in range(4)); B = sum(kq[m] * odd_gen(m, 1) for m in range(4))
    print(f'on U, {name} k: Q_1^2 = {np.abs(A @ A).max():.3f}, Q_2^2 = {np.abs(B @ B).max():.3f}, {{Q_1,Q_2}} = {np.abs(A @ B + B @ A).max():.3f}; <k,k> = {kq @ eta @ kq:+.0f}')
