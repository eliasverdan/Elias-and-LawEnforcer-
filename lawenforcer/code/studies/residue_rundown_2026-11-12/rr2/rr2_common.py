# rr2_common.py - shared construction for item RR2 (residue run-down, 12 Nov 2026). numpy only.
# The Clifford construction (cl_euclid, G6, G4, OMEGA, dirac_model, P6, P4) is a COPY of scripts/fsk_run.py
# l.451-498 (the record's F4 Killing-sector model). fsk_run.py itself is neither imported nor run.
import numpy as np

SX = np.array([[0, 1], [1, 0]], complex); SY = np.array([[0, -1j], [1j, 0]], complex)
SZ = np.array([[1, 0], [0, -1]], complex); I2 = np.eye(2, dtype=complex)


def kron_list(ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def cl_euclid(n):                     # as in fsk_run.py / ndk_run.py: Hermitian generators, square +1
    k = n // 2
    G = []
    for i in range(k):
        pre = [SZ] * i; post = [I2] * (k - i - 1)
        G.append(kron_list(pre + [SX] + post)); G.append(kron_list(pre + [SY] + post))
    return G


def prod(ms):
    out = np.eye(ms[0].shape[0], dtype=complex)
    for m in ms:
        out = out @ m
    return out


G10 = cl_euclid(10)
G6 = prod(G10[0:6]); G4 = prod(G10[6:10]); OMEGA = prod(G10)
I32 = np.eye(32, dtype=complex); I64 = np.eye(64, dtype=complex)
PS_NAMES = {(1, 1): '(4,2,1)', (1, -1): '(4,1,2)', (-1, 1): '(4bar,2,1)', (-1, -1): '(4bar,1,2)'}
GINT = np.kron(I32, SZ)
A_RAD, B_RAD = np.sqrt(2.0), 1.0      # the radii of the record's F4 (a = sqrt2, b = 1)


def P6(s5):
    return (I32 + s5 * (-1j) * G6) / 2


def P4(s3):
    return (I32 + s3 * G4) / 2


def dirac_model(a, b, c5, c3, c8=0.0):
    D5 = -(5.0 / (2 * a)) * (-1j * G6)
    D3 = -(3.0 / (2 * b)) * G4
    return np.kron(D5 + c5 * I32, SX) + np.kron(D3 + c3 * I32, SY) + c8 * GINT


def tuned(s5, s3, a=A_RAD, b=B_RAD):
    return (5.0 * s5 / (2 * a), 3.0 * s3 / (2 * b))


# ---------------------------------------------------------------------------------------------------------------
# linear algebra helpers
# ---------------------------------------------------------------------------------------------------------------
def null_space(A, tol=1e-9):
    if A.shape[0] == 0:
        return np.eye(A.shape[1], dtype=complex)
    # run 1 used full_matrices=True throughout (slow for tall matrices: it builds the full left factor).
    # Changed after rr2_project run 1 was cut off by the time limit; the null space returned is the same.
    u, s, vh = np.linalg.svd(A, full_matrices=(A.shape[0] < A.shape[1]))
    rank = int(np.sum(s > tol * max(1.0, s[0] if len(s) else 1.0)))
    return vh[rank:].conj().T


def joint_invariants(ops, extra_zero=(), dim=64):
    """Joint +1 eigenspace of the operators in ops, intersected with the kernels of the operators in extra_zero."""
    rows = [op - np.eye(dim, dtype=complex) for op in ops] + list(extra_zero)
    if not rows:
        return np.eye(dim, dtype=complex)
    return null_space(np.vstack(rows))


# ---------------------------------------------------------------------------------------------------------------
# Pin(10) words and their vector action (twisted adjoint)
# ---------------------------------------------------------------------------------------------------------------
def rot(i, j, th):
    """Spin lift of a rotation by angle th in the plane (i, j), axes numbered 1..10."""
    return np.cos(th / 2) * I32 - np.sin(th / 2) * (G10[i - 1] @ G10[j - 1])


def ref(i):
    """Pin lift of the reflection of axis i (1..10)."""
    return G10[i - 1].copy()


def word(spec):
    """spec: list of ('rot', i, j, th) and ('ref', i). Returns (U, parity) with parity = number of reflections mod 2."""
    U = I32.copy(); par = 0
    for s in spec:
        if s[0] == 'rot':
            U = U @ rot(s[1], s[2], s[3])
        elif s[0] == 'ref':
            U = U @ ref(s[1]); par ^= 1
        else:
            raise ValueError(s)
    return U, par


def vec_action(U, par):
    """10 x 10 real matrix R with  alpha(U) Gamma_k U^-1 = sum_j R[j,k] Gamma_j  (alpha = grade involution)."""
    Ui = np.linalg.inv(U); s = -1.0 if par else 1.0
    R = np.zeros((10, 10))
    for k in range(10):
        T = s * (U @ G10[k] @ Ui)
        for j in range(10):
            R[j, k] = np.trace(G10[j] @ T).real / 32.0
    # closure check: T must lie in the span of the generators
    chk = sum(R[j, 0] * G10[j] for j in range(10)) - s * (U @ G10[0] @ Ui)
    assert np.max(np.abs(chk)) < 1e-9
    return R


# so(6) + so(4): vector generators E_ij and their spin lifts (uniform convention, fixed by rot())
def so_basis():
    out = []
    pairs = [(i, j) for i in range(1, 7) for j in range(i + 1, 7)] + [(i, j) for i in range(7, 11) for j in range(i + 1, 11)]
    for (i, j) in pairs:
        S = -0.5 * (G10[i - 1] @ G10[j - 1])                 # d/dth rot(i,j,th) at 0
        E = np.zeros((10, 10))
        # vector generator = d/dth vec_action(rot) at 0, computed exactly from the commutator
        for k in range(10):
            T = S @ G10[k] - G10[k] @ S
            for l in range(10):
                E[l, k] = np.trace(G10[l] @ T).real / 32.0
        out.append(((i, j), E, S))
    return out


SO_BASIS = so_basis()


def centraliser(vec_gens, block=None):
    """Basis (coefficient vectors over SO_BASIS) of the subalgebra of so(6)+so(4) commuting with all vec_gens.
    block = 6 or 4 restricts to so(6) or so(4)."""
    idx = [n for n, ((i, j), E, S) in enumerate(SO_BASIS)
           if block is None or (block == 6 and j <= 6) or (block == 4 and i >= 7)]
    rows = []
    for g in vec_gens:
        cols = []
        for n in idx:
            E = SO_BASIS[n][1]
            cols.append((E @ g - g @ E).reshape(-1))
        rows.append(np.array(cols).T)
    if not rows:
        return np.eye(len(idx)), idx
    N = null_space(np.vstack(rows).astype(complex))
    return N, idx


def spin_element(coeffs, idx):
    return sum(c * SO_BASIS[n][2] for c, n in zip(coeffs, idx))


def vec_element(coeffs, idx):
    return sum(np.real(c) * SO_BASIS[n][1] for c, n in zip(coeffs, idx))


def rep_spectrum(Xspin32, V, on64=True):
    """Sorted eigenvalues of -i X on the subspace with orthonormal basis V (columns)."""
    if V.shape[1] == 0:
        return np.zeros(0)
    X = np.kron(Xspin32, I2) if on64 else Xspin32
    Q, _ = np.linalg.qr(V)
    H = Q.conj().T @ (-1j * X) @ Q
    return np.sort(np.linalg.eigvals(H).real)


def same_rep(c_basis, idx, VL, VR, rng, ntry=3, tol=1e-8, on64=True):
    """Equal characters on generic elements of the centraliser algebra (identity component)."""
    if VL.shape[1] != VR.shape[1]:
        return False
    if VL.shape[1] == 0:
        return True
    if c_basis.shape[1] == 0:
        return True
    for _ in range(ntry):
        co = np.real(c_basis) @ rng.standard_normal(c_basis.shape[1])
        X = spin_element(co, idx)
        a = rep_spectrum(X, VL, on64); b = rep_spectrum(X, VR, on64)
        if np.max(np.abs(a - b)) > tol:
            return False
    return True


def self_conjugate(c_basis, idx, V, rng, ntry=3, tol=1e-8, on64=True):
    """Is the representation on V isomorphic to its conjugate (spectrum of -iX symmetric under sign)?"""
    if V.shape[1] == 0 or c_basis.shape[1] == 0:
        return True
    for _ in range(ntry):
        co = np.real(c_basis) @ rng.standard_normal(c_basis.shape[1])
        X = spin_element(co, idx)
        a = rep_spectrum(X, V, on64)
        if np.max(np.abs(a + a[::-1])) > tol:
            return False
    return True
