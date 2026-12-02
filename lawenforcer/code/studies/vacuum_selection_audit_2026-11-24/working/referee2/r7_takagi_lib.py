"""Takagi split used by r8 (as in r7_takagi.py, but with a Takagi factorisation that survives degenerate singular
values: inside a degenerate block W^dag S conj(W) = s * (symmetric unitary) = s * O diag(e^{i theta}) O^T, O real)."""
import numpy as np
import rc

Gd = rc.Gd
_rng = np.random.default_rng(0)


def takagi(S, tol=1e-7):
    W, s, Vh = np.linalg.svd(S)
    D = W.conj().T @ S @ W.conj()
    U = np.zeros_like(W)
    i = 0
    n = len(s)
    while i < n:
        j = i + 1
        while j < n and abs(s[j] - s[i]) < tol:
            j += 1
        blk = D[i:j, i:j]
        if s[i] < tol:
            U[:, i:j] = W[:, i:j]
        else:
            V = blk / s[i]                                   # symmetric unitary
            A, B = V.real, V.imag
            a, b = _rng.normal(size=2)
            w, O = np.linalg.eigh(a * A + b * B)             # real orthogonal, diagonalises A and B together
            ph = np.diagonal(O.T @ V @ O)
            U[:, i:j] = W[:, i:j] @ (O * np.exp(0.5j * np.angle(ph))[None, :])
        i = j
    return U, s


def pieces(S):
    U, s = takagi(S)
    assert np.abs(U @ np.diag(s) @ U.T - S).max() < 1e-7, 'Takagi failed'
    assert np.abs(U.conj().T @ U - np.eye(16)).max() < 1e-7
    c = np.einsum('ki,akl,lj->ija', U, Gd, U)
    w = np.outer(s, s)
    Tfull = np.einsum('ij,ija,ijb->ab', w, c, c)
    Td = np.einsum('i,iia,iib->ab', s ** 2, c, c)
    return s, c, Tfull, Tfull - Td, Td
