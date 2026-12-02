"""Referee 2, checks (a)-(d), (f), (g) on an independent construction."""
import itertools
import numpy as np
import rc

rng = np.random.default_rng(20261124)
np.set_printoptions(precision=6, suppress=True, linewidth=170)

print('=== construction')
G4 = np.einsum('aij,bji->ab', rc.T16, rc.T16)
print('16: tr T_a T_b = 4 delta ->', np.abs(G4 - 4 * np.eye(45)).max(), ' eigenvalues of T_0:', np.unique(np.round(np.linalg.eigvalsh(rc.T16[0]), 6)))
G126 = np.einsum('aij,bji->ab', rc.T126, rc.T126)
print('126: tr T_a T_b = 70 delta ->', np.abs(G126 - 70 * np.eye(45)).max(), ' Hermitian:', np.abs(rc.T126 - rc.T126.conj().transpose(0, 2, 1)).max())
print('Gamma symmetric:', np.abs(rc.Gam - rc.Gam.transpose(0, 2, 1)).max(),
      ' tr G_a G_b^dag = 16 delta:', np.abs(np.einsum('aij,bji->ab', rc.Gam, rc.Gd) - 16 * np.eye(10)).max())
cl = max(np.abs(rc.Gam[a] @ rc.Gd[b] + rc.Gam[b] @ rc.Gd[a] - 2 * (a == b) * np.eye(16)).max() for a in range(10) for b in range(10))
print('Clifford G_a G_b^dag + G_b G_a^dag = 2 delta:', cl)
# covariance: T G_a + G_a T^T stays in span(G)
worst = 0
for T in rc.T16:
    for a in range(10):
        X = T @ rc.Gam[a] + rc.Gam[a] @ T.T
        worst = max(worst, np.abs(rc.proj126(X)).max())
print('the ten Gamma span an invariant subspace (10): residual', worst)
# sum_a Gamma_a conj(S) Gamma_a = 0 on the 126 (five-form), = -8 conj on the 10 ?
H = rng.normal(size=126) + 1j * rng.normal(size=126); H /= np.linalg.norm(H)
S = rc.S_of(H)
print('sum_a G_a conj(S) G_a on the 126:', np.abs(sum(g @ S.conj() @ g for g in rc.Gam)).max())

Shw = rc.hw_S(); Hhw = rc.H_of(Shw)
print('hw: norm of 126 part', np.linalg.norm(Hhw), ' 10-part', np.abs(np.einsum('ij,aji->a', Shw, rc.Gd)).max())
F, M = rc.F_direct(Hhw)
ev = np.sort(np.linalg.eigvalsh(M))[::-1]
vals, cnt = np.unique(np.round(ev, 6), return_counts=True)
print('F(hw) =', F, ' vector spectrum:', dict(zip(vals, cnt)), ' F via 16x16 matrices:', rc.F_matrix(Shw)[0])

print('\n=== (a) channel form; minimal polynomials')
Psi = np.outer(H, H); Y = Psi.copy()
for w in rc.ES:
    Y = rc.om_s(Y) - w * Y
print('prod_R (Omega_s - w_R) on H(x)H, w = (-15,-7,-1,5): norm', np.linalg.norm(Y))
Phi = np.outer(H, H.conj()); Y = Phi.copy()
for w in rc.ET:
    Y = rc.om_t(Y) - w * Y
print('prod_S (Omega_t - w_S) on H(x)Hbar, w = (-3,3,7,13,17,25): norm', np.linalg.norm(Y))


def sample(i):
    H = rng.normal(size=126) + 1j * rng.normal(size=126)
    if i % 4 == 1:
        H = H * (rng.random(126) < 0.06); H[rng.integers(126)] += 1
    if i % 4 == 2:
        H = Hhw + rng.choice([0.05, 0.3, 1.0]) * H / np.linalg.norm(H)
    if i % 4 == 3:                                   # P_126(chi chi^T) with random spinor
        chi = rng.normal(size=16) + 1j * rng.normal(size=16)
        H = rc.H_of(rc.proj126(np.outer(chi, chi)))
    return H / np.linalg.norm(H)


rows = []
for i in range(24):
    H = sample(i)
    S = rc.S_of(H)
    p = rc.pvec(H); q = rc.qvec(H)
    Fd = rc.F_direct(H)[0]; Fm = rc.F_matrix(S)[0]
    tr2, T2, Tm, rho = rc.invariants(S)
    rows.append((p, q, Fd, Fm, tr2, T2, abs(np.trace(Tm)), np.abs(Tm - Tm.T).max()))
P = np.array([r[0] for r in rows]); Q = np.array([r[1] for r in rows])
Fd = np.array([r[2] for r in rows]); tr2 = np.array([r[4] for r in rows]); T2 = np.array([r[5] for r in rows])
k = np.array([165.0, 21.0, -3.0, 45.0])
print('sum p - 1:', np.abs(P.sum(1) - 1).max(), ' sum q - 1:', np.abs(Q.sum(1) - 1).max(), ' min p', P.min(), ' min q', Q.min())
print('rank of p samples', np.linalg.matrix_rank(P, tol=1e-8), ' cond', np.linalg.cond(P))
print('(a) F - (165,21,-3,45).p : max', np.abs(Fd - P @ k).max(), '   F(126 gens) - F(16x16 matrices):', max(abs(r[2] - r[3]) for r in rows))
kfit = np.linalg.lstsq(P, Fd, rcond=None)[0]
print('    fitted k:', kfit)
print('(b) F - (13 + 32 tr rho^2 + |T|^2): max', np.abs(Fd - (13 + 32 * tr2 + T2)).max())
print('    1 - tr rho^2 = c.p, c =', np.linalg.lstsq(P, 1 - tr2, rcond=None)[0], ' |T|^2 = c.p, c =', np.linalg.lstsq(P, T2, rcond=None)[0])
print('    T traceless:', max(r[6] for r in rows), ' symmetric:', max(r[7] for r in rows))
kt = rc.ET ** 2 - 4 * rc.ET
print('    t-channel form F = sum (w^2 - 4 w) q:', np.abs(Fd - Q @ kt).max(), ' k_t =', kt)
X = np.linalg.lstsq(P, Q, rcond=None)[0].T
print('crossing matrix X (rows t-channel -3,3,7,13,17,25; cols 54,1050,4125,2772), fit residual', np.abs(P @ X.T - Q).max())
print(X)
np.save('X126.npy', X)

print('\n=== (d) exterior-power identity and the off-126 example')
idx = list(itertools.combinations(range(16), 2))
I = np.array([i for i, j in idx]); J = np.array([j for i, j in idx])


def lam2(A, B):
    """polarised second exterior power on Lambda^2 C^16 (120x120): u^v -> (Au^Bv + Bu^Av)/2"""
    t = lambda X, Yy: X[np.ix_(I, I)] * Yy[np.ix_(J, J)] - X[np.ix_(I, J)] * Yy[np.ix_(J, I)]
    return 0.5 * (t(A, B) + t(B, A))


H = sample(0); S = rc.S_of(H)
L2S = lam2(S, S)
Tm = rc.Tmat(S)
Tl = np.array([[-2 * np.trace(L2S @ lam2(rc.Gd[a], rc.Gd[b])) for b in range(10)] for a in range(10)])
tr2 = rc.invariants(S)[0]
print('on the 126: max |T_ab + 2 tr[L2 S . L2(G_a^dag,G_b^dag)]| =', np.abs(Tm - Tl).max(), '  |L2 S|^2 - (1 - tr rho^2)/2 =', np.sum(abs(L2S) ** 2) - (1 - tr2) / 2)
# Gram of the 55 operators L_ab
Ls = {(a, b): lam2(rc.Gam[a], rc.Gam[b]) for a in range(10) for b in range(a, 10)}
print('|L2(G_a,G_a)|^2 =', np.sum(abs(Ls[(0, 0)]) ** 2), ' |L2(G_a,G_b)|^2 (a != b) =', np.sum(abs(Ls[(0, 1)]) ** 2),
      ' <L_00, L_11> =', np.vdot(Ls[(0, 0)], Ls[(1, 1)]), ' <L_00,L_01> =', np.vdot(Ls[(0, 0)], Ls[(0, 1)]))
# off the 126: S = Gamma_v / 4, v null
v = np.zeros(10, complex); v[0] = 1 / np.sqrt(2); v[1] = 1j / np.sqrt(2)
Sv = np.einsum('a,aij->ij', v, rc.Gam) / 4
sv = np.linalg.svd(Sv, compute_uv=False)
tr2v, T2v, Tv, rhov = rc.invariants(Sv)
L2 = lam2(Sv, Sv)
Xl = np.array([[-2 * np.trace(L2 @ lam2(rc.Gd[a], rc.Gd[b])) for b in range(10)] for a in range(10)])
print('S = Gamma_v/4 (v null): singular values', np.round(sv, 4))
print('   tr SS^dag =', np.real(np.trace(Sv @ Sv.conj().T)), ' 32(1 - tr rho^2) =', 32 * (1 - tr2v), ' plain |T|^2 =', T2v,
      ' exterior-power form |X|^2 =', np.sum(abs(Xl) ** 2), ' tr X =', np.trace(Xl), ' 448 |L2 S|^2 =', 448 * np.sum(abs(L2) ** 2))
# is 448 the operator bound (the '54 carries everything' case)?  check 4*|L_ab-projection|^2 <= 448 |Sigma|^2 on random sym Sigma in Lambda^2 S images
# plain-trace form off the 126: rank-one S = chi chi^T with chi not pure
chi = rng.normal(size=16) + 1j * rng.normal(size=16); chi /= np.linalg.norm(chi)
Sx = np.outer(chi, chi)
tr2x, T2x, Tx, _ = rc.invariants(Sx)
print('S = chi chi^T, chi generic (not pure, not in the 126): 1 - tr rho^2 =', 1 - tr2x, ' plain |T|^2 =', T2x, ' -> plain-trace form fails off the 126')
c = np.einsum('i,aij,j->a', chi, rc.Gd, chi)
print('   c = chi^T G^dag chi: |c|^2 =', np.vdot(c, c).real, ' c.c =', np.sum(c * c), ' (|T|^2 = |c|^4 =', np.vdot(c, c).real ** 2, ')')

print('\n=== (f) extremal-weight subspace')
f = np.eye(16, dtype=complex)                       # Fock basis = weight basis
c = np.einsum('ia,kab,jb->ijk', f, rc.Gd, f)        # c_ij in C^10
n2 = np.sum(abs(c) ** 2, axis=2)
print('c_ii = 0:', np.abs(np.diagonal(n2)).max(), ' values of |c_ij|^2:', np.unique(np.round(n2, 8)), ' partners per state:', np.unique((n2 > 1e-9).sum(1)))
W = rc.WEIGHTS
ok = True
dirs = {}
for i in range(16):
    for j in range(i + 1, 16):
        s = W[i] + W[j]
        is_vec = (np.sum(np.abs(s) > 0.5) == 1)
        if is_vec != (n2[i, j] > 1e-9):
            ok = False
        if is_vec:
            dirs.setdefault(tuple(np.round(s).astype(int)), []).append((i, j))
print('c_ij != 0 exactly when the weights add to +-e_k:', ok, ' number of directions:', len(dirs), ' pairs per direction:', sorted(set(len(v) for v in dirs.values())))
units = []
for key, prs in dirs.items():
    i, j = prs[0]
    u = c[i, j] / np.linalg.norm(c[i, j])
    for (a, b) in prs:
        ph = np.vdot(u, c[a, b]) / np.sqrt(2)
        assert abs(abs(ph) - 1) < 1e-9, 'not parallel'
    units.append(u)
U = np.array(units)
print('the ten directions are orthonormal in C^10:', np.abs(U.conj() @ U.T - np.eye(10)).max(), ' each null (u.u):', np.abs(np.sum(U * U, 1)).max())
phases = sorted(set(np.round((np.vdot(units[n], c[a, b]) / np.sqrt(2)) ** 2, 6) for n, (key, prs) in enumerate(dirs.items()) for (a, b) in prs))
print('squared phases of c_ij relative to the first pair of the direction:', phases)
worst = -1e9; worstT = 0
for _ in range(300):
    z = rng.normal(size=16) + 1j * rng.normal(size=16)
    z = z * (rng.random(16) < rng.choice([0.2, 0.5, 1.0])); z[rng.integers(16)] += 0.3
    z /= np.linalg.norm(z)
    S = np.diag(z)
    assert np.abs(np.einsum('ij,aji->a', S, rc.Gd)).max() < 1e-12            # in the 126 automatically
    tr2, T2, Tm, rho = rc.invariants(S)
    a = abs(z) ** 2
    assert abs(tr2 - np.sum(a ** 2)) < 1e-12
    hand = 16 * sum(abs(sum((c[i, j] @ units[n].conj() / np.sqrt(2)) ** 2 * z[i] * z[j] for (i, j) in prs)) ** 2 for n, (key, prs) in enumerate(dirs.items()))
    worstT = max(worstT, abs(hand - T2))
    matched = sum(a[i] * a[j] for prs in dirs.values() for (i, j) in prs)
    worst = max(worst, T2 - 64 * matched, T2 - 32 * (1 - tr2))
print('hand formula for |T|^2 (16 sum_nu |sum_pairs eps^2 z_i z_j|^2): max error', worstT, ';  max of |T|^2 - bound over 300 samples:', worst)
# maximise R and |T|^2 on the subspace
from scipy.optimize import minimize


def Rz(v, what):
    z = v[:16] + 1j * v[16:]; z = z / np.linalg.norm(z)
    tr2, T2, _, _ = rc.invariants(np.diag(z))
    return -(T2 / (32 * (1 - tr2) + 1e-300)) if what == 'R' else -T2


for what in ['R', 'T']:
    best = 0
    for s in range(40):
        r = minimize(Rz, rng.normal(size=32), args=(what,), method='BFGS', options={'gtol': 1e-10})
        if -r.fun > best:
            best = -r.fun; zb = r.x[:16] + 1j * r.x[16:]; zb /= np.linalg.norm(zb)
    S = np.diag(zb); tr2, T2, _, _ = rc.invariants(S)
    Fz, M = rc.F_matrix(S)
    ev = np.sort(np.linalg.eigvalsh(M))[::-1]
    stab = rc.stabiliser(S)
    print(f'max of {"R" if what == "R" else "|T|^2"} on the subspace: {best:.8f};  there |z|^2 = {np.round(np.sort(abs(zb) ** 2)[::-1], 4)}')
    print(f'    tr rho^2 = {tr2:.6f}, |T|^2 = {T2:.6f}, R = {T2 / (32 * (1 - tr2)):.6f}, F = {Fz:.6f}, unbroken dim = {stab.shape[1]}, spectrum = {dict(zip(*np.unique(np.round(ev, 5), return_counts=True)))}')
print('7/13 =', 7 / 13, ' 1/3 =', 1 / 3)

print('\n=== (g) Hessian of F on the unit sphere at hw (exact second variation)')
Ta = rc.T126


def hess_apply(H, d):
    V = Ta @ H; dV = Ta @ d
    M = np.real(V.conj() @ V.T)
    dM = np.real(dV.conj() @ V.T); dM = dM + dM.T
    g1 = 4 * np.einsum('aij,aj->i', Ta, M @ dV)
    g2 = 4 * np.einsum('aij,aj->i', Ta, dM @ V)
    return g1 + g2                                      # derivative of grad (w.r.t. conj H convention: dF = Re<dH, g>)


Hh = Hhw / np.linalg.norm(Hhw)
F0, M0 = rc.F_direct(Hh)
g0 = 4 * np.einsum('aij,aj->i', Ta, M0 @ (Ta @ Hh))
print('gradient check: <H,g> = 4F ->', np.vdot(Hh, g0).real, 4 * F0, ' |tangential gradient| =', np.linalg.norm(g0 - np.vdot(Hh, g0) * Hh))
n = 252
Hess = np.zeros((n, n))
for kk in range(n):
    e = np.zeros(126, complex)
    e[kk % 126] = 1 if kk < 126 else 1j
    hv = hess_apply(Hh, e)
    Hess[:, kk] = np.concatenate([hv.real, hv.imag])
Hess = 0.5 * (Hess + Hess.T)
hr = np.concatenate([Hh.real, Hh.imag])
Pt = np.eye(n) - np.outer(hr, hr)
Hs = Pt @ (Hess - 4 * F0 * np.eye(n)) @ Pt             # Riemannian Hessian on the unit sphere
ev = np.linalg.eigvalsh(Hs)
vals, cnt = np.unique(np.round(ev, 5), return_counts=True)
print('Hessian eigenvalues (value: multiplicity):', dict(zip(vals, cnt)))
# finite-difference cross-check along 3 random tangent directions
for _ in range(3):
    d = rng.normal(size=126) + 1j * rng.normal(size=126); d -= np.vdot(Hh, d).real * Hh; d /= np.linalg.norm(d)
    h = 1e-3
    Fp = rc.F_direct((Hh + h * d) / np.linalg.norm(Hh + h * d))[0]; Fm = rc.F_direct((Hh - h * d) / np.linalg.norm(Hh - h * d))[0]
    dr = np.concatenate([d.real, d.imag])
    print('   second difference', (Fp + Fm - 2 * F0) / h ** 2, ' vs d.Hess.d', dr @ Hs @ dr)
