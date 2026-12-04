"""Common code for Test M14 (M14_PROTOCOL.txt, P1-P6). Gamma matrices by Jordan-Wigner, as in
../../ikkt_2026-10/ikkt_split_algebra.py (functions copied, that file is not imported or edited)."""
import itertools

import numpy as np

s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)


def kr(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def euclid_gammas(n):
    """n = 2m Hermitian anticommuting matrices squaring to 1. Even index: real symmetric. Odd: imaginary antisymmetric."""
    m = n // 2
    out = []
    for j in range(m):
        pre = [s3] * j
        post = [I2] * (m - 1 - j)
        out.append(kr(*pre, s1, *post))
        out.append(kr(*pre, s2, *post))
    return out


def signature_gammas(p, q):
    """Protocol P1. Returns (Gammas, eta, assignment). Positives first. Negative directions use the odd (s2)
    generators first, so that i*E_odd is real."""
    n = p + q
    m = n // 2
    E = euclid_gammas(n)
    evens = list(range(0, n, 2))
    odds = list(range(1, n, 2))
    neg = odds[:q] if q <= m else odds + evens[:q - m]
    pos = [a for a in evens + odds if a not in neg]
    Gam = [E[a] for a in pos] + [1j * E[a] for a in neg]
    eta = np.array([1] * p + [-1] * q)
    return Gam, eta, (pos, neg)


def clifford_residual(Gam, eta):
    d = Gam[0].shape[0]
    I = np.eye(d)
    r = 0.0
    for a in range(len(Gam)):
        for b in range(a, len(Gam)):
            r = max(r, np.max(np.abs(Gam[a] @ Gam[b] + Gam[b] @ Gam[a] - 2 * eta[a] * (a == b) * I)))
    return r


def prod(ms, d):
    P = np.eye(d, dtype=complex)
    for g in ms:
        P = P @ g
    return P


def chirality(Gam):
    """Protocol P2: c * product of all gammas, first c in (1, i, -1, -i) with square 1."""
    d = Gam[0].shape[0]
    P = prod(Gam, d)
    for c in (1, 1j, -1, -1j):
        if np.array_equal((c * P) @ (c * P), np.eye(d)):
            return c * P, c
    raise RuntimeError("no phase makes the product square to 1")


def halves(Gstar):
    """Index sets of S+ and S- (Gstar must be diagonal with entries +-1)."""
    d = Gstar.shape[0]
    assert np.array_equal(Gstar, np.diag(np.diag(Gstar))), "chirality not diagonal"
    dg = np.real(np.diag(Gstar))
    assert np.array_equal(np.abs(dg), np.ones(d))
    return np.where(dg > 0)[0], np.where(dg < 0)[0]


def charge_conjugations(Gam):
    """Protocol P3. Returns dict {+1: C_+, -1: C_-} with C Gamma_A C^-1 = (sign) Gamma_A^T, and eps with C^T = eps C."""
    d = Gam[0].shape[0]
    sym = [g for g in Gam if np.array_equal(g.T, g)]
    asym = [g for g in Gam if np.array_equal(g.T, -g)]
    assert len(sym) + len(asym) == len(Gam)
    out = {}
    for name, C in (("Ca", prod(asym, d)), ("Cs", prod(sym, d))):
        Ci = np.linalg.inv(C)
        Ci = np.round(Ci.real) + 1j * np.round(Ci.imag)
        assert np.array_equal(C @ Ci, np.eye(d))
        for sgn in (1, -1):
            if all(np.array_equal(C @ g @ Ci, sgn * g.T) for g in Gam):
                assert sgn not in out, "two matrices with the same sign"
                eps = 1 if np.array_equal(C.T, C) else (-1 if np.array_equal(C.T, -C) else 0)
                assert eps != 0
                out[sgn] = dict(C=C, eps=eps, name=name)
    assert sorted(out) == [-1, 1], "did not find exactly one C_+ and one C_-"
    return out


def real_structures(Gam, Gstar):
    """Protocol P6. For Br (product of real gammas) and Bi (product of imaginary gammas): s with
    B Gamma_A^* B^-1 = s Gamma_A, the sign of B B^*, and whether B Gamma_*^* B^-1 = +Gamma_*."""
    d = Gam[0].shape[0]
    real = [g for g in Gam if np.array_equal(g.imag, np.zeros((d, d)))]
    imag = [g for g in Gam if np.array_equal(g.real, np.zeros((d, d)))]
    assert len(real) + len(imag) == len(Gam)
    res = []
    for name, B in (("Br", prod(real, d)), ("Bi", prod(imag, d))):
        Bi_ = np.linalg.inv(B)
        Bi_ = np.round(Bi_.real) + 1j * np.round(Bi_.imag)
        assert np.array_equal(B @ Bi_, np.eye(d))
        s = None
        for sgn in (1, -1):
            if all(np.array_equal(B @ g.conj() @ Bi_, sgn * g) for g in Gam):
                s = sgn
        BB = B @ B.conj()
        bb = 1 if np.array_equal(BB, np.eye(d)) else (-1 if np.array_equal(BB, -np.eye(d)) else 0)
        chi = B @ Gstar.conj() @ Bi_
        ch = 1 if np.array_equal(chi, Gstar) else (-1 if np.array_equal(chi, -Gstar) else 0)
        res.append(dict(name=name, s=s, BBstar=bb, chir=ch, n_real=len(real), n_imag=len(imag)))
    return res


def uN_basis(N):
    """Hermitian basis of u(N), integer / Gaussian-integer entries, orthogonal under Tr (not normalised):
    E_ii; E_ij + E_ji; i(E_ij - E_ji). Returns list and the list of labels ('d' diagonal, 'o' off-diagonal)."""
    T, lab = [], []
    for i in range(N):
        M = np.zeros((N, N), complex)
        M[i, i] = 1
        T.append(M)
        lab.append("d")
    for i, j in itertools.combinations(range(N), 2):
        M = np.zeros((N, N), complex)
        M[i, j] = M[j, i] = 1
        T.append(M)
        lab.append("o")
        M = np.zeros((N, N), complex)
        M[i, j] = 1j
        M[j, i] = -1j
        T.append(M)
        lab.append("o")
    return T, lab


def random_hermitian_int(rng, N, lo=-3, hi=3):
    A = rng.integers(lo, hi + 1, (N, N)) + 1j * rng.integers(lo, hi + 1, (N, N))
    return A + A.conj().T


def K_of(X, T):
    """K(X)_ab = Tr(T_a [X, T_b]), computed from the matrices."""
    n = len(T)
    K = np.zeros((n, n), complex)
    for b in range(n):
        c = X @ T[b] - T[b] @ X
        for a in range(n):
            K[a, b] = np.trace(T[a] @ c)
    return K
