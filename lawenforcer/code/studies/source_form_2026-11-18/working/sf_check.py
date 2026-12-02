# Scoping SF (18 Nov 2026): the referee's routes 4.1 and 4.2 for S8's Theorem A.
# Exploratory, not registered. Run: py -3.11 sf_check.py > sf_check_output.txt
# Conventions: V = R^n with eta = diag(-1,+1,...,+1). Fields h_{mu nu} (lower), sources T^{mu nu} (upper), pairing
# <h,T> = h_{mu nu} T^{mu nu}. G_lam(h,h') = tr(eta^-1 h eta^-1 h') + lam tr(eta^-1 h) tr(eta^-1 h').
# coG_lam(T,T') = tr(eta T eta T') + lam tr(eta T) tr(eta T').  N_k = {k (.) xi}, C_k = Ann(N_k) = {T : T k = 0}.
import itertools, numpy as np
rng = np.random.default_rng(7)
np.set_printoptions(linewidth=150, suppress=True, precision=4)

def setup(n):
    eta = np.diag([-1.0] + [1.0] * (n - 1))
    idx = [(i, j) for i in range(n) for j in range(i, n)]
    E = []
    for (i, j) in idx:
        M = np.zeros((n, n)); M[i, j] = 1; M[j, i] = 1; E.append(M)
    return eta, idx, E
def vec(M, E, Pm):                       # coordinates of a symmetric matrix in the basis E
    return np.linalg.solve(Pm, np.array([np.sum(M * e) for e in E]))
def gram(form, E):
    return np.array([[form(a, b) for b in E] for a in E])
def rank(M, tol=1e-9):
    s = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(s > tol * max(1.0, s[0])))
def null_k(n):
    v = rng.normal(size=n - 1)
    return np.concatenate([[np.linalg.norm(v)], v])        # covector components k_mu, eta^{mu nu} k_mu k_nu = 0
def nullspace(A, tol=1e-10):
    u, s, vh = np.linalg.svd(A)
    r = int(np.sum(s > tol))
    return vh[r:].T

for n in (4, 5, 6):
    eta, idx, E = setup(n)
    d = len(E)
    Pm = np.array([[np.sum(a * b) for b in E] for a in E])            # pairing matrix <E_a as h, E_b as T>
    G = lambda lam: gram(lambda h, hp: np.trace(eta @ h @ eta @ hp) + lam * np.trace(eta @ h) * np.trace(eta @ hp), E)
    coG = lambda lam: gram(lambda T, Tp: np.trace(eta @ T @ eta @ Tp) + lam * np.trace(eta @ T) * np.trace(eta @ Tp), E)
    print(f'===== n = {n}, dim Sym^2 = {d} =====')
    # (E1) inverse
    ok = True
    for lam in (-0.5, -1.0, 0.0, 0.3, -0.3):
        if abs(1 + n * lam) < 1e-9: continue
        Qinv = Pm @ np.linalg.inv(G(lam)) @ Pm
        ok &= np.allclose(Qinv, coG(-lam / (1 + n * lam)))
    print('(E1) inverse of G_lam is coG_lam\' with lam\' = -lam/(1+n lam):', ok,
          '; for lam = -1/2: lam\' =', -(-0.5) / (1 - n / 2), '= -1/(n-2) =', -1 / (n - 2))
    sig = lambda M: (int(np.sum(np.linalg.eigvalsh(M) > 1e-9)), int(np.sum(np.linalg.eigvalsh(M) < -1e-9)))
    print('     signature of G_{-1/2}:', sig(G(-0.5)), ' of coG_{-1/(n-2)}:', sig(coG(-1 / (n - 2))))

    def planes(k):
        Nk = np.array([vec(np.outer(k, x) + np.outer(x, k), E, Pm) for x in np.eye(n)]).T      # d x n, field coords
        # conserved sources: T^{mu nu} k_nu = 0
        A = np.array([[(e @ k)[m] for e in E] for m in range(n)])
        Ck = nullspace(A)                                                                          # d x (d-n), source coords
        return Nk, Ck
    def residue(k):
        # helicity sum: transverse space W = {e : e.k = 0 = e.kbar}, TT polarisations = traceless symmetric on W
        kup = eta @ k
        kbar = kup.copy(); kbar[0] = -kbar[0]                # another null covector direction (raised), not parallel
        kb = eta @ kbar                                       # lower
        Wb = nullspace(np.array([kup, eta @ kb]))             # covectors e_mu with e.k = 0, e.kbar = 0 (contract with raised)
        # orthonormalise W for eta^{-1} (positive definite there)
        Gw = Wb.T @ eta @ Wb
        L = np.linalg.cholesky(Gw); Wo = Wb @ np.linalg.inv(L).T
        m = Wo.shape[1]
        pols = []
        for a in range(m):
            for b in range(a, m):
                P = np.outer(Wo[:, a], Wo[:, b]); P = (P + P.T) / (2 if a == b else np.sqrt(2))
                pols.append(P)
        # remove the trace part and orthonormalise for tr(eta P eta P')
        tr = sum(np.outer(Wo[:, a], Wo[:, a]) for a in range(m)) / np.sqrt(m)
        Pv = np.array([p.ravel() for p in pols]); tv = tr.ravel()
        metric = np.kron(eta, eta)
        Pv = Pv - np.outer(Pv @ metric @ tv, tv)
        q, r = np.linalg.qr(Pv.T)                             # orthonormalise in the Euclidean sense on W (eta = + there)
        keep = [i for i in range(r.shape[0]) if abs(r[i, i]) > 1e-9]
        basis = [q[:, i].reshape(n, n) for i in keep]
        # as linear functionals on sources: T -> e_{mu nu} T^{mu nu}
        F = np.array([[np.sum(e * Eb) for Eb in E] for e in basis])                                 # (#pol) x d
        return F.T @ F, len(basis)

    # (E2) rank of the source form on conserved sources, DeWitt family
    k = null_k(n); Nk, Ck = planes(k)
    print('(E2) dim N_k =', rank(Nk), ' dim C_k =', Ck.shape[1], ' physical helicity states n(n-3)/2 =', n * (n - 3) // 2)
    line = []
    for lam in (-0.5, -0.45, -1.0, 0.0, 0.5):
        Q = Pm @ np.linalg.inv(G(lam)) @ Pm
        nullN = np.allclose(Nk.T @ G(lam) @ Nk, 0, atol=1e-9)
        line.append(f'lam={lam:+.2f}: rank Q|C_k = {rank(Ck.T @ Q @ Ck)}, N_k null: {nullN}')
    print('     ' + ' ; '.join(line))
    # duality lemma on random nondegenerate symmetric forms: rad(Q|C_k) = C_k cap Gflat(N_k); rank = (d-n) - dim of that
    okd = True
    for t in range(20):
        A = rng.normal(size=(d, d)); Gr = A + A.T
        Qr = Pm @ np.linalg.inv(Gr) @ Pm
        GN = np.linalg.solve(Pm, Gr @ Nk)                     # Gflat(N_k) in source coordinates
        inter = Ck.shape[1] + rank(GN) - rank(np.hstack([Ck, GN]))
        okd &= (rank(Ck.T @ Qr @ Ck) == Ck.shape[1] - inter)
    print('     duality lemma, rank Q|C_k = dim C_k - dim(C_k cap Gflat N_k), on 20 random forms:', okd)

    # (E3) uniqueness: arbitrary bilinear Q (d*d unknowns) with Q|C_k = R_k for many null k
    rows, rhs = [], []
    nphys = None
    kb_dep = True
    for t in range(4 * n + 10):
        k = null_k(n); Nk, Ck = planes(k)
        R, nphys = residue(k)
        Rc = Ck.T @ R @ Ck
        for a in range(Ck.shape[1]):
            for b in range(Ck.shape[1]):
                rows.append(np.outer(Ck[:, a], Ck[:, b]).ravel()); rhs.append(Rc[a, b])
    A = np.array(rows); b = np.array(rhs)
    sol, res, rk, sv = np.linalg.lstsq(A, b, rcond=None)
    Qs = sol.reshape(d, d)
    print(f'(E3) arbitrary bilinear Q with Q|C_k = helicity-sum residue for {4*n+10} null k: unknowns {d*d}, rank of the system {rk},',
          'residual %.1e' % np.abs(A @ sol - b).max())
    print('     solution unique:', rk == d * d, '; equals coG_{-1/(n-2)}:', np.allclose(Qs, coG(-1 / (n - 2)), atol=1e-8),
          '; its inverse equals G_{-1/2}:', np.allclose(Pm @ np.linalg.inv(Qs) @ Pm, G(-0.5), atol=1e-7) if rk == d * d else None,
          '; helicity states used:', nphys)
    # the residue restricted to C_k does not depend on the auxiliary null vector: compare coG on C_k with R on C_k
    k = null_k(n); Nk, Ck = planes(k); R, _ = residue(k)
    print('     coG_{-1/(n-2)} = residue on C_k x C_k (so the residue is independent of the auxiliary vector):',
          np.allclose(Ck.T @ coG(-1 / (n - 2)) @ Ck, Ck.T @ R @ Ck, atol=1e-9))
    # same question with the values not imposed: span of C_k (x) C_k over null k
    print('     span of C_k (x) C_k over null k has dimension', rk, 'of', d * d)

# (E5) vector and two-form fields in n = 4: Feynman source forms on conserved sources
n = 4
eta = np.diag([-1.0, 1, 1, 1])
k = null_k(n)
kup = eta @ k
Cv = nullspace(np.array([k]))                                  # J^mu with k_mu J^mu = 0
print('===== n = 4: Maxwell and Kalb-Ramond =====')
print('(E5) Maxwell: dim C_k =', Cv.shape[1], ' rank of eta on C_k =', rank(Cv.T @ eta @ Cv), ' physical states 2; gauge line k null:', abs(k @ eta @ k) < 1e-12)
pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
def wedge(a, b):
    M = np.outer(a, b) - np.outer(b, a); return np.array([M[i, j] for (i, j) in pairs])
form2 = np.array([[eta[i, k2] * eta[j, l] - eta[i, l] * eta[j, k2] for (k2, l) in pairs] for (i, j) in pairs])   # on upper-index two-forms
form2l = form2.copy()                                                                                              # same matrix for lower indices (eta = eta^-1)
Nk2 = np.array([wedge(k, x) for x in np.eye(4)]).T                 # gauge directions k ^ zeta (lower indices)
A = np.array([[sum((1 if (m, j) in pairs else -1) * (1.0 if ((m, j) == p or (j, m) == p) else 0.0) * k[j] for j in range(4) if j != m) for p in pairs] for m in range(4)])
Ck2 = nullspace(A)
print('     Kalb-Ramond: dim gauge plane k^V =', rank(Nk2), ' dim C_k =', Ck2.shape[1], ' rank of the Feynman form on C_k =', rank(Ck2.T @ form2 @ Ck2),
      ' physical states 1; gauge plane null:', np.allclose(Nk2.T @ form2l @ Nk2, 0, atol=1e-9))
print('     pairing check, C_k annihilates the gauge plane:', np.allclose(Ck2.T @ Nk2, 0, atol=1e-9))
