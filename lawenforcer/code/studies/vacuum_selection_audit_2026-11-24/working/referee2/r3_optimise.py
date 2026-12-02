"""Referee 2, check (h): own optimiser for R = |T|^2 / (32 (1 - tr rho^2)) and for F on the 126, with random and
structured starts; stabiliser Lie algebras of the three named points."""
import sys
import numpy as np
from scipy.optimize import minimize
import rc

rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 77)
np.set_printoptions(precision=6, suppress=True, linewidth=170)
Gam, Gd = rc.Gam, rc.Gd
Nb = rc.N126                                   # (126,16,16)
Nflat = Nb.reshape(126, 256)


def S_from(v):
    H = v[:126] + 1j * v[126:]
    return (H @ Nflat).reshape(16, 16), H


def parts(S):
    """tr rho^2, |T|^2 and their gradients with respect to conj(S) (so that d f = 2 Re tr(dS^dag g))."""
    Sb = S.conj()
    rho = S @ Sb
    t2 = np.real(np.einsum('ij,ji->', rho, rho))
    A = np.einsum('ij,ajk->aik', S, Gd)
    T = np.einsum('aij,bji->ab', A, A)
    TT = float(np.sum(abs(T) ** 2))
    g_t2 = 2 * rho @ S
    K = np.einsum('ab,bij->aij', T, Gam)        # sum_b T_ab Gamma_b
    g_TT = 2 * np.einsum('aij,jk,akl->il', Gam, Sb, K)
    return t2, TT, g_t2, g_TT


def neg_ratio(v):
    S, H = S_from(v)
    n2 = np.real(np.vdot(H, H))
    t2, TT, g1, g2 = parts(S)
    num = TT; den = 32 * (n2 * n2 - t2)
    R = num / den
    gnum = g2; gden = 32 * (2 * n2 * S - g1)
    gS = (gnum - R * gden) / den
    gH = Nflat.conj() @ gS.reshape(256)          # dR = 2 Re <dH, gH>
    return -R, -2 * np.concatenate([gH.real, gH.imag])


def neg_F(v):
    H = v[:126] + 1j * v[126:]
    nrm = np.linalg.norm(H); Hn = H / nrm
    V = rc.T126 @ Hn
    M = np.real(V.conj() @ V.T)
    F = np.sum(M * M)
    g = 4 * np.einsum('aij,aj->i', rc.T126, M @ V)
    g = (g - np.vdot(Hn, g).real * Hn) / nrm
    return -F, -np.concatenate([g.real, g.imag])


def vec(H):
    return np.concatenate([H.real, H.imag])


# gradient check
v0 = rng.normal(size=252)
f0, g0 = neg_ratio(v0); dv = rng.normal(size=252); eps = 1e-6
f1, _ = neg_ratio(v0 + eps * dv); f2, _ = neg_ratio(v0 - eps * dv)
print('gradient check (ratio):', (f1 - f2) / (2 * eps), g0 @ dv)
f0, g0 = neg_F(v0); f1, _ = neg_F(v0 + eps * dv); f2, _ = neg_F(v0 - eps * dv)
print('gradient check (F)    :', (f1 - f2) / (2 * eps), g0 @ dv)


def describe(H, label):
    H = H / np.linalg.norm(H)
    S = rc.S_of(H)
    t2, TT, _, _ = parts(S)
    F, M = rc.F_direct(H)
    ev = np.sort(np.linalg.eigvalsh(M))[::-1]
    spec = dict(zip(*np.unique(np.round(ev[ev > 1e-7], 4), return_counts=True)))
    sv = np.linalg.svd(S, compute_uv=False) ** 2
    R = TT / (32 * (1 - t2)) if t2 < 1 - 1e-10 else float('nan')
    print(f'   {label}: R = {R:.8f}  F = {F:.6f}  tr rho^2 = {t2:.6f}  |T|^2 = {TT:.6f}  unbroken = {int(np.sum(ev < 1e-7))}  spectrum {spec}')
    print(f'       eigenvalues of rho: {dict(zip(*np.unique(np.round(sv, 5), return_counts=True)))}')
    return R, F


def starts():
    out = []
    for i in range(40):                                     # dense random
        out.append(('random', rng.normal(size=126) + 1j * rng.normal(size=126)))
    for i in range(20):                                     # P_126(chi chi^T), chi random spinor
        chi = rng.normal(size=16) + 1j * rng.normal(size=16)
        out.append(('P126(chi chi^T)', rc.H_of(rc.proj126(np.outer(chi, chi)))))
    for i in range(20):                                     # P_126 of rank-2, rank-3 symmetric matrices
        r = rng.integers(2, 5)
        X = sum(np.outer(c, c) for c in (rng.normal(size=(r, 16)) + 1j * rng.normal(size=(r, 16))))
        out.append((f'P126(rank {r})', rc.H_of(rc.proj126(X))))
    for i in range(15):                                     # P_126 of a symmetric unitary
        A = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16)); U, _ = np.linalg.qr(A)
        out.append(('P126(U U^T)', rc.H_of(rc.proj126(U @ U.T))))
    for i in range(15):                                     # extremal-weight subspace, random and equal moduli
        z = rng.normal(size=16) + 1j * rng.normal(size=16)
        if i % 2:
            z = np.exp(2j * np.pi * rng.random(16))
        out.append(('diag(z) + noise', rc.H_of(np.diag(z)) + 0.02 * (rng.normal(size=126) + 1j * rng.normal(size=126))))
    for i in range(15):                                     # sparse
        H = (rng.normal(size=126) + 1j * rng.normal(size=126)) * (rng.random(126) < 0.05); H[rng.integers(126)] += 1
        out.append(('sparse', H))
    for i in range(10):                                     # near hw in a random direction
        out.append(('hw + small', rc.H_of(rc.hw_S()) + 0.05 * (rng.normal(size=126) + 1j * rng.normal(size=126))))
    return out


print('\n=== maximise R')
ends = []
best = (0, None)
for label, H0 in starts():
    H0 = H0 / np.linalg.norm(H0)
    r = minimize(neg_ratio, vec(H0), jac=True, method='L-BFGS-B', options={'maxiter': 6000, 'gtol': 1e-11, 'ftol': 1e-16})
    R = -r.fun
    ends.append((label, R))
    if R > best[0]:
        best = (R, r.x[:126] + 1j * r.x[126:])
vals = np.array([e[1] for e in ends])
print('number of starts:', len(ends), ' largest R:', vals.max(), ' 7/13 =', 7 / 13, ' excess over 7/13:', vals.max() - 7 / 13)
print('distinct end values (rounded 1e-5) and counts:', dict(zip(*np.unique(np.round(vals, 5), return_counts=True))))
for lab in sorted(set(e[0] for e in ends)):
    vv = np.array([e[1] for e in ends if e[0] == lab])
    print(f'   starts "{lab}": n = {len(vv)}, max {vv.max():.8f}, min {vv.min():.8f}')
Hbest = best[1] / np.linalg.norm(best[1])
describe(Hbest, 'best R point')
np.save('H_bestR.npy', Hbest)

print('\n=== maximise F')
endsF = []
for label, H0 in starts()[::4]:
    r = minimize(neg_F, vec(H0 / np.linalg.norm(H0)), jac=True, method='L-BFGS-B', options={'maxiter': 6000, 'gtol': 1e-11, 'ftol': 1e-16})
    endsF.append(-r.fun)
print('starts:', len(endsF), ' end values of F and counts:', dict(zip(*np.unique(np.round(endsF, 5), return_counts=True))))

print('\n=== the three named points')
# hw
Hhw = rc.H_of(rc.hw_S())
describe(Hhw, 'highest weight')
# Spin(7) point = P_126(xi xi^T) with xi the maximally impure spinor: maximise |xi^T G^dag xi|^2 on the unit sphere of the 16
bestc = (0, None)
for s in range(6):
    def f(v):
        chi = v[:16] + 1j * v[16:]; chi = chi / np.linalg.norm(chi)
        c = np.einsum('i,aij,j->a', chi, Gd, chi)
        return -np.vdot(c, c).real
    r = minimize(f, rng.normal(size=32), method='BFGS', options={'gtol': 1e-10})
    if -r.fun > bestc[0]:
        bestc = (-r.fun, r.x[:16] + 1j * r.x[16:])
xi = bestc[1] / np.linalg.norm(bestc[1])
print('max over unit spinors of |xi^T G^dag xi|^2 =', bestc[0])
H7 = rc.H_of(rc.proj126(np.outer(xi, xi)))
describe(H7, 'P_126(xi xi^T), xi maximally impure')
# family P_126(chi chi^T): chi = cos(a) pure + ... sample R along random spinors
Rs = []
for _ in range(200):
    chi = rng.normal(size=16) + 1j * rng.normal(size=16)
    S = rc.proj126(np.outer(chi, chi)); S /= np.linalg.norm(S)
    t2, TT, _, _ = parts(S)
    Rs.append(TT / (32 * (1 - t2)))
print('R on 200 random members of the family P_126(chi chi^T): min', min(Rs), ' max', max(Rs))
# SO(5)xSO(5) point: maximise |T|^2
bestT = (0, None)
def negT(v):
    S, H = S_from(v)
    n2 = np.real(np.vdot(H, H))
    t2, TT, g1, g2 = parts(S)
    val = TT / n2 ** 2
    gS = g2 / n2 ** 2
    gH = Nflat.conj() @ gS.reshape(256) - 2 * val * H / n2 * 0.5 * 2
    return -val, -2 * np.concatenate([gH.real, gH.imag])
for s in range(6):
    r = minimize(negT, rng.normal(size=252), jac=True, method='L-BFGS-B', options={'maxiter': 6000, 'gtol': 1e-11, 'ftol': 1e-16})
    if -r.fun > bestT[0]:
        bestT = (-r.fun, r.x[:126] + 1j * r.x[126:])
print('max |T|^2 found:', bestT[0], ' (10 = 140/14)')
H55 = bestT[1] / np.linalg.norm(bestT[1])
describe(H55, 'maximal pairing')


def lie_report(H, label):
    S = rc.S_of(H / np.linalg.norm(H))
    K = rc.stabiliser(S)                                   # 45 x k real
    k = K.shape[1]
    gens = np.einsum('ak,aij->kij', K, rc.T16)             # Hermitian 16x16 generators of the stabiliser
    # structure: adjoint representation via commutators  [X_i, X_j] = i sum_l f_ijl X_l
    G = np.real(np.einsum('kij,lji->kl', gens, gens))
    Ginv = np.linalg.inv(G)
    f = np.zeros((k, k, k))
    for i in range(k):
        for j in range(k):
            C = gens[i] @ gens[j] - gens[j] @ gens[i]
            f[i, j] = np.real(-1j * np.einsum('lab,ba->l', gens, C)) @ Ginv
    closure = max(np.abs(gens[i] @ gens[j] - gens[j] @ gens[i] - 1j * np.einsum('l,lab->ab', f[i, j], gens)).max() for i in range(k) for j in range(k))
    ad = np.transpose(f, (0, 2, 1))                        # (ad_i)_{l j} = f_{i j l}
    kill = np.einsum('ilj,mjl->im', ad, ad)
    ke = np.linalg.eigvalsh(0.5 * (kill + kill.T))
    centre = k - np.linalg.matrix_rank(f.reshape(k, k * k), tol=1e-8)
    # rank: nullity of ad(x) for generic x
    x = rng.normal(size=k)
    adx = np.einsum('i,ilj->lj', x, ad)
    rank = k - np.linalg.matrix_rank(adx, tol=1e-8)
    # number of simple ideals (for a semisimple algebra): dimension of the commutant of the adjoint representation
    rows = []
    for i in range(k):
        rows.append(np.kron(ad[i], np.eye(k)) - np.kron(np.eye(k), ad[i].T))
    comm = k * k - np.linalg.matrix_rank(np.vstack(rows), tol=1e-7)
    # action on the 10: generators as real antisymmetric 10x10 matrices; commutant dimension over R
    R10 = []
    for kk in range(k):
        r10 = np.zeros((10, 10), complex)
        for a in range(10):
            Xm = gens[kk] @ Gam[a] + Gam[a] @ gens[kk].T
            r10[:, a] = np.einsum('bij,ij->b', Gam.conj(), Xm) / 16
        R10.append(r10)
    R10 = np.array(R10)
    rows = [np.kron(np.eye(10), r) - np.kron(r.T, np.eye(10)) for r in R10]
    A = np.vstack(rows)
    comm10 = 100 - np.linalg.matrix_rank(A, tol=1e-7)
    # invariant vectors in the 10 and in the 16
    inv10 = 10 - np.linalg.matrix_rank(np.vstack(R10), tol=1e-7)
    inv16 = 16 - np.linalg.matrix_rank(np.vstack(gens), tol=1e-7)
    cas10 = np.linalg.eigvalsh(sum(r @ r for r in R10) * (-1) if np.allclose(R10, -R10.transpose(0, 2, 1)) else sum(r.conj().T @ r for r in R10))
    print(f'   {label}: stabiliser dim {k}, closure residual {closure:.1e}, centre dim {centre}, rank {rank}, Killing form signs (-,0,+) = '
          f'({int(np.sum(ke < -1e-8))},{int(np.sum(abs(ke) <= 1e-8))},{int(np.sum(ke > 1e-8))}), commutant of ad: {comm} (= number of simple ideals if semisimple)')
    print(f'       on the 10: complex commutant dim {comm10}, invariant vectors {inv10}; invariant spinors in the 16: {inv16}')
    # sizes of simple ideals via the commutant: eigen-decompose a generic commutant element
    if comm > 1:
        u, s, vh = np.linalg.svd(np.vstack(rows), full_matrices=True)
        null = vh[-comm:]
        Cm = sum(rng.normal() * n.reshape(k, k) for n in null)
        ev = np.linalg.eigvals(Cm)
        print('       ideal dimensions (multiplicities of a generic commuting map):', sorted(np.unique(np.round(ev.real, 6), return_counts=True)[1].tolist()))


print('\n=== stabiliser Lie algebras')
lie_report(Hhw, 'highest weight')
lie_report(H7, 'competitor P_126(xi xi^T)')
lie_report(Hbest, 'best-R point from the optimiser')
lie_report(H55, 'maximal pairing')
