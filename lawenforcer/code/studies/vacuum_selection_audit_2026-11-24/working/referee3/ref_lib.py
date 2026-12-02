"""ref_lib.py -- referee 3: independent constructions (explicit tensors, Clifford algebra, octonion 3-form).
No import from the authors' cen_*.py.
Normalisation: Hermitian generators, sum_a T_a T_a = C_2(V) with long roots of squared length 2
  SU(N): tr_fund T_a T_b = delta_ab;  SO(N): T_ij = i(E_ij - E_ji);  SU(2) spin j: sqrt2 J.
"""
import numpy as np
from scipy.optimize import minimize


# ----------------------------------------------------------------------------------------------- fundamental data
def su_fund(N):
    G = []
    for i in range(N):
        for j in range(i + 1, N):
            A = np.zeros((N, N), complex); A[i, j] = A[j, i] = 1 / np.sqrt(2); G.append(A)
            A = np.zeros((N, N), complex); A[i, j] = -1j / np.sqrt(2); A[j, i] = 1j / np.sqrt(2); G.append(A)
    for k in range(1, N):
        A = np.zeros((N, N), complex)
        for i in range(k):
            A[i, i] = 1
        A[k, k] = -k
        G.append(A / np.sqrt(k * (k + 1)))
    return np.array(G)


def so_vec(N):
    G = []
    for i in range(N):
        for j in range(i + 1, N):
            A = np.zeros((N, N), complex); A[i, j] = 1j; A[j, i] = -1j; G.append(A)
    return np.array(G)


def gammas(n):
    """2n Hermitian gamma matrices of size 2^n (Jordan-Wigner)."""
    sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0 + 0j, -1.0])
    I = np.eye(2, dtype=complex)
    out = []
    for k in range(n):
        for s in (sx, sy):
            m = np.array([[1.0 + 0j]])
            for l in range(n):
                m = np.kron(m, sz if l < k else (s if l == k else I))
            out.append(m)
    return out


def so_spinor(N, chirality=+1):
    """Spinor generators of so(N), N even, same ordering (i<j) and same structure constants as so_vec(N)."""
    n = N // 2
    g = gammas(n)
    chi = np.eye(2 ** n, dtype=complex)
    for m in g:
        chi = chi @ m
    chi = chi * (1j) ** n if not np.allclose((chi @ chi), np.eye(2 ** n)) else chi
    if not np.allclose(chi @ chi, np.eye(2 ** n)):
        chi = chi * 1j
    assert np.allclose(chi @ chi, np.eye(2 ** n))
    w, U = np.linalg.eigh(chi)
    P = U[:, np.abs(w - chirality) < 1e-9]
    V = so_vec(N)
    for sign in (+1, -1):
        S = []
        for i in range(N):
            for j in range(i + 1, N):
                S.append(sign * 0.5j * g[i] @ g[j])
        S = np.array(S)
        # compare one commutator with the vector representation
        if same_structure(V, S):
            return np.array([P.conj().T @ s @ P for s in S])
    raise RuntimeError('spinor sign')


def struct_consts(T):
    """f_abc from [T_a, T_b] = i f_abc T_c using the trace form of the given rep (generators orthogonal, equal norm)."""
    ng = len(T)
    nrm = np.trace(T[0] @ T[0]).real
    C = np.einsum('aij,bjk->abik', T, T)
    C = C - C.transpose(1, 0, 2, 3)
    f = np.einsum('abik,cki->abc', C, T) / (1j * nrm)
    return f.real


def same_structure(T1, T2):
    return np.allclose(struct_consts(T1), struct_consts(T2), atol=1e-9)


def su2_spin(j):
    d = int(round(2 * j + 1))
    m = np.array([j - k for k in range(d)])
    Jz = np.diag(m).astype(complex)
    Jp = np.zeros((d, d), complex)
    for k in range(1, d):
        Jp[k - 1, k] = np.sqrt(j * (j + 1) - m[k] * (m[k] + 1))
    Jx = (Jp + Jp.conj().T) / 2; Jy = (Jp - Jp.conj().T) / (2j)
    return np.sqrt(2) * np.array([Jx, Jy, Jz])


def g2_seven():
    """g2 inside so(7) as the stabiliser of the octonion 3-form; returns 14 Hermitian 7x7 generators, tr T_a T_b = 2 delta."""
    trip = [(1, 2, 3), (1, 4, 5), (1, 7, 6), (2, 4, 6), (2, 5, 7), (3, 4, 7), (3, 6, 5)]
    phi = np.zeros((7, 7, 7))
    for (a, b, c) in trip:
        a, b, c = a - 1, b - 1, c - 1
        for (p, q, r, s) in [(a, b, c, 1), (b, c, a, 1), (c, a, b, 1), (b, a, c, -1), (a, c, b, -1), (c, b, a, -1)]:
            phi[p, q, r] = s
    basis = []
    for i in range(7):
        for j in range(i + 1, 7):
            A = np.zeros((7, 7)); A[i, j] = 1; A[j, i] = -1; basis.append(A)
    rows = []
    for A in basis:
        d = np.einsum('ia,abc->ibc', A, phi) + np.einsum('ib,abc->aic', A, phi) + np.einsum('ic,abc->abi', A, phi)
        rows.append(d.ravel())
    Mx = np.array(rows).T            # 343 x 21
    u, s, vt = np.linalg.svd(Mx)
    null = vt[np.sum(s > 1e-9):]
    assert null.shape[0] == 14, null.shape
    K = [sum(c * A for c, A in zip(v, basis)) for v in null]     # orthonormal coefficient vectors -> tr K_a K_b^T = 2 delta
    return np.array([1j * k for k in K])


# ----------------------------------------------------------------------------------------------- tensor constructions
def dual(T):
    return -T.conj()


def tensor(T1, T2):
    d1, d2 = T1.shape[1], T2.shape[1]
    I1, I2 = np.eye(d1), np.eye(d2)
    return np.array([np.kron(a, I2) + np.kron(I1, b) for a, b in zip(T1, T2)])


def casimir(T):
    return np.einsum('aij,ajk->ik', T, T)


def components(T, tol=1e-7):
    """Casimir eigenspaces of a representation: list of (C2, dim, U)."""
    C = casimir(T)
    C = (C + C.conj().T) / 2
    w, U = np.linalg.eigh(C)
    out = []; i = 0
    while i < len(w):
        j = i
        while j < len(w) and abs(w[j] - w[i]) < tol * max(1, abs(w[i])):
            j += 1
        out.append((w[i:j].mean(), j - i, U[:, i:j]))
        i = j
    return out


def sub(T, C2=None, dim=None):
    """Restrict to the Casimir eigenspace with given Casimir (default: the largest) and (optionally) the given dimension."""
    comps = components(T)
    if C2 is None:
        c = comps[-1]
    else:
        c = min(comps, key=lambda x: abs(x[0] - C2))
        assert abs(c[0] - C2) < 1e-6, (c[0], C2, [(round(x[0], 4), x[1]) for x in comps])
    if dim is not None:
        assert c[1] == dim, (c[1], dim, [(round(x[0], 4), x[1]) for x in comps])
    U = c[2]
    R = np.array([U.conj().T @ t @ U for t in T])
    R = (R + R.conj().transpose(0, 2, 1)) / 2
    return R


def top(T1, T2, dim=None):
    return sub(tensor(T1, T2), None, dim)


def check_rep(T, f, tol=1e-8):
    """commutators close with the structure constants f; Casimir is scalar."""
    C = casimir(T)
    c = np.trace(C).real / len(C)
    e1 = np.abs(C - c * np.eye(len(C))).max()
    ng = len(T)
    e2 = 0
    rng = np.random.default_rng(0)
    for _ in range(40):
        a, b = rng.integers(ng, size=2)
        cm = T[a] @ T[b] - T[b] @ T[a]
        e2 = max(e2, np.abs(cm - 1j * np.einsum('c,cij->ij', f[a, b], T)).max())
    assert e1 < tol and e2 < tol, (e1, e2)
    return c


# ----------------------------------------------------------------------------------------------- the functional
def Mmat(H, T):
    TH = T @ H
    return (TH.conj() @ TH.T).real


def F(H, T):
    H = H / np.linalg.norm(H)
    M = Mmat(H, T)
    return float((M * M).sum())


def F_grad(H, T):
    """F for unnormalised H (degree 4) and g with dF = Re <dH, g>."""
    TH = T @ H
    M = (TH.conj() @ TH.T).real
    Fv = float((M * M).sum())
    AH = M @ TH
    g = 4 * np.einsum('aij,aj->i', T, AH)
    return Fv, g


def mu2(H, T):
    H = H / np.linalg.norm(H)
    mu = np.einsum('i,aij,j->a', H.conj(), T, H).real
    return float(mu @ mu)


def maximise(T, H0, real=False, maxiter=2000, proj=None):
    """L-BFGS ascent of F on the unit sphere from H0.  real=True: real coefficient vector in the given basis.
    proj: optional d x m isometry; the search is restricted to its column space."""
    d = T.shape[1]
    B = proj

    def unpack(x):
        if real:
            c = x.astype(complex)
        else:
            m = len(x) // 2
            c = x[:m] + 1j * x[m:]
        return c if B is None else B @ c

    def fun(x):
        H = unpack(x)
        n2 = np.vdot(H, H).real
        Fv, g = F_grad(H, T)
        f = Fv / n2 ** 2
        gH = g / n2 ** 2 - 4 * Fv * H / n2 ** 3
        if B is not None:
            gH = B.conj().T @ gH
        gx = gH.real if real else np.concatenate([gH.real, gH.imag])
        return -f, -gx

    if B is not None:
        c0 = B.conj().T @ H0
    else:
        c0 = H0
    x0 = c0.real.copy() if real else np.concatenate([c0.real, c0.imag])
    res = minimize(fun, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=maxiter, ftol=1e-15, gtol=1e-10))
    H = unpack(res.x)
    H = H / np.linalg.norm(H)
    return -res.fun, H


def multistart(T, nstart=24, seed=1, real=False, extra=()):
    rng = np.random.default_rng(seed)
    d = T.shape[1]
    best = (-1, None); vals = []
    starts = list(extra)
    for _ in range(nstart):
        h = rng.normal(size=d) + (0 if real else 1j * rng.normal(size=d))
        starts.append(h.astype(complex))
    for h in starts:
        f, H = maximise(T, h, real=real)
        vals.append(f)
        if f > best[0]:
            best = (f, H)
    return best[0], best[1], np.array(vals)


def hw_vector(T, seed=7):
    """An extremal-weight (highest-weight-orbit) vector: top eigenvector of a generic algebra element."""
    rng = np.random.default_rng(seed)
    c = rng.normal(size=len(T))
    h = np.einsum('a,aij->ij', c, T)
    w, U = np.linalg.eigh(h)
    assert w[-1] - w[-2] > 1e-6
    return U[:, -1]


def unbroken(H, T, tol=1e-8):
    M = Mmat(H / np.linalg.norm(H), T)
    w = np.linalg.eigvalsh(M)
    return int(np.sum(w < tol)), w


def spectrum_str(w, tol=1e-6):
    w = np.sort(w)[::-1]
    out = []; i = 0
    while i < len(w):
        j = i
        while j < len(w) and abs(w[j] - w[i]) < tol:
            j += 1
        if w[i] > tol:
            out.append(f'{j - i}x{w[i]:.5g}')
        i = j
    return ', '.join(out)


def t1_residual(H, T, CA):
    """F - <Omega^2 + CA/4 Omega> on H(x)H."""
    H = H / np.linalg.norm(H)
    TH = T @ H
    OP = TH.T @ TH              # Omega Psi as a d x d array
    om2 = float(np.vdot(OP, OP).real)
    return F(H, T) - (om2 + CA / 4 * mu2(H, T))


def hessian_Q(T, v, CA):
    """Second-order form Q on v-perp:  Q(u) = <s|K|s> - 2 k_top |u|^2,  s = v(x)u + u(x)v,  K = Omega^2 + CA/4 Omega."""
    d = T.shape[1]; ng = len(T)
    A = T @ v                                     # (ng, d)
    G = A.conj() @ A.T                            # G_ab = <A_a|A_b>
    # <Omega s_i|Omega s_j> = 2 sum_ab G_ab (T_a T_b)_ij + 2 sum_ab conj(R_ba,i) R_ab,j ,  R_ab,j = (A_a^dag T_b)_j
    GT = np.einsum('ab,bij->aij', G, T)
    term1 = 2 * np.einsum('aik,akj->ij', T, GT)
    R = np.einsum('ai,bij->abj', A.conj(), T)
    term2 = 2 * np.einsum('bai,abj->ij', R.conj(), R)
    # <s_i|Omega|s_j> = 2 sum_a <v|T_a|v> (T_a)_ij + 2 sum_a conj(A_a,i)... = 2 mu.T + 2 sum_a (T_a v)_i conj((T_a v)_j)^*
    mu = np.einsum('i,ai->a', v.conj(), A).real
    o1 = 2 * np.einsum('a,aij->ij', mu, T) + 2 * np.einsum('ai,aj->ij', A, A.conj())
    ktop_vec = F(v, T)
    Q = term1 + term2 + CA / 4 * o1 - 2 * ktop_vec * np.eye(d)
    P = np.eye(d) - np.outer(v, v.conj())
    Q = P @ Q @ P
    Q = (Q + Q.conj().T) / 2
    return Q
