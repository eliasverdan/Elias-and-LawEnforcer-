"""SO(10) 126: crossing / LP bound for tr M_V^4.  Also SO(10) 16 and SU(N) two-index tensors as controls."""
import itertools, sys
import numpy as np
sys.path.insert(0, '.')
from crossing import analyse

sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0, -1.0]).astype(complex)
I2 = np.eye(2, dtype=complex)


def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def so10_16():
    gam = []
    for k in range(5):
        gam.append(kron(*([sz] * k + [sx] + [I2] * (4 - k))))
        gam.append(kron(*([sz] * k + [sy] + [I2] * (4 - k))))
    g11 = kron(sz, sz, sz, sz, sz)
    Sig = [(-0.25j) * (gam[i] @ gam[j] - gam[j] @ gam[i]) for i, j in itertools.combinations(range(10), 2)]
    w, U = np.linalg.eigh(g11)
    P16 = U[:, w > 0]
    T16 = [P16.conj().T @ S @ P16 for S in Sig]
    cart = [(-0.25j) * (gam[2 * k] @ gam[2 * k + 1] - gam[2 * k + 1] @ gam[2 * k]) for k in range(5)]
    cart16 = [P16.conj().T @ C @ P16 for C in cart]
    A = sum((k + 1.37) * C for k, C in enumerate(cart16))
    wA, UA = np.linalg.eigh(A)
    return T16, UA[:, -1]


def so10_126(T16, hw16):
    d = 16
    basis = []
    for i in range(d):
        for j in range(i, d):
            v = np.zeros((d, d), complex)
            if i == j:
                v[i, i] = 1
            else:
                v[i, j] = v[j, i] = 1 / np.sqrt(2)
            basis.append(v.ravel())
    B = np.array(basis).T
    TS = [B.conj().T @ (np.kron(T, np.eye(d)) + np.kron(np.eye(d), T)) @ B for T in T16]
    Cas = sum(T @ T for T in TS)
    wc, Uc = np.linalg.eigh(Cas)
    P126 = Uc[:, wc > 0.5 * (wc.min() + wc.max())]
    assert P126.shape[1] == 126
    T126 = [P126.conj().T @ T @ P126 for T in TS]
    hw = P126.conj().T @ (B.conj().T @ np.kron(hw16, hw16))
    return T126, hw / np.linalg.norm(hw)


if __name__ == '__main__':
    T16, hw16 = so10_16()
    analyse(T16, hw16, 'SO(10) 16')
    T126, hw126 = so10_126(T16, hw16)
    # normalise generators so that tr T_a T_b is what it is; analyse needs only orthonormality
    analyse(T126, hw126, 'SO(10) 126', nsample=90)
