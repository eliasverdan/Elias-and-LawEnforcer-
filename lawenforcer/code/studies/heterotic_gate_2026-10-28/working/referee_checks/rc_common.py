"""Referee common module: an independent construction of the (10,1,3) of SU(4) x SU(2)_R and its conjugate.

Choices deliberately different from hg_checks.py:
  * su(4): a non-orthonormal elementary basis, orthonormalised by Gram-Schmidt (Tr T_a T_b = delta/2);
  * the 10 is stored as the 16-dim space of 4x4 matrices restricted to symmetric ones by an isometric embedding,
    with an orthonormal basis built from a QR decomposition, not by hand;
  * SU(2)_R acts on the triplet in the SPHERICAL basis |+1>, |0>, |-1> via J_z, J_+-, so configurations are written
    in that basis (an isotropic vector is |+1>, a real vector is (|+1> - |-1>)/sqrt2 up to phase, etc.).
"""
import numpy as np


def su4_basis_orthonormal():
    raw = []
    for i in range(4):
        for j in range(i + 1, 4):
            m = np.zeros((4, 4), complex); m[i, j] = 1; m[j, i] = 1; raw.append(m)
            m = np.zeros((4, 4), complex); m[i, j] = 1j; m[j, i] = -1j; raw.append(m)
    for k in range(3):
        m = np.zeros((4, 4), complex); m[k, k] = 1; m[k + 1, k + 1] = -1; raw.append(m)
    # Gram-Schmidt in <A,B> = 2 Tr(A^dag B)
    out = []
    for m in raw:
        v = m.copy()
        for o in out:
            v = v - 2 * np.trace(o.conj().T @ v) * o
        v = v / np.sqrt(2 * np.real(np.trace(v.conj().T @ v)))
        out.append(v)
    assert len(out) == 15
    for a in range(15):
        for b in range(15):
            assert abs(np.trace(out[a] @ out[b]) - 0.5 * (a == b)) < 1e-12
            assert np.allclose(out[a], out[a].conj().T)
    return out


T4 = su4_basis_orthonormal()

# orthonormal basis of Sym^2(C^4) inside C^16 (vec of 4x4 matrices, Frobenius), via QR of the symmetriser's range
SYMM = np.zeros((16, 16))
for i in range(4):
    for j in range(4):
        SYMM[i * 4 + j, i * 4 + j] += 0.5
        SYMM[i * 4 + j, j * 4 + i] += 0.5
w, U = np.linalg.eigh(SYMM)
B10 = U[:, w > 0.5]            # 16 x 10, orthonormal columns spanning symmetric matrices
assert B10.shape == (16, 10)


def mat_to_10(S):
    return B10.T @ S.reshape(16)


def ten_to_mat(c):
    return (B10 @ c).reshape(4, 4)


def rep10(T):
    """matrix of S -> T S + S T^T on the 10 (in the B10 basis)."""
    out = np.zeros((10, 10), complex)
    for l in range(10):
        S = ten_to_mat(np.eye(10)[:, l])
        out[:, l] = mat_to_10(T @ S + S @ T.T)
    return out


R10 = [rep10(T) for T in T4]

# SU(2)_R spin 1, spherical basis (m = +1, 0, -1)
s2 = np.sqrt(2)
Jz = np.diag([1.0, 0.0, -1.0]).astype(complex)
Jp = np.array([[0, s2, 0], [0, 0, s2], [0, 0, 0]], complex)
Jm = Jp.conj().T
Jx = (Jp + Jm) / 2
Jy = (Jp - Jm) / (2j)
J3 = [Jx, Jy, Jz]
for a in range(3):
    assert np.allclose(J3[a], J3[a].conj().T)
assert np.allclose(Jx @ Jy - Jy @ Jx, 1j * Jz)
assert np.allclose(sum(j @ j for j in J3), 2 * np.eye(3))

I10, I3 = np.eye(10), np.eye(3)
GEN4 = [np.kron(t, I3) for t in R10]      # index = colour10 * 3 + m
GEN2 = [np.kron(I10, j) for j in J3]
GEN = GEN4 + GEN2

# B-L and hypercharge-type generators on the 4 (not normalised): B-L = diag(1/3,1/3,1/3,-1)
BL4 = np.diag([1 / 3, 1 / 3, 1 / 3, -1.0]).astype(complex)
BL30 = np.kron(rep10(BL4), I3)
T3R30 = np.kron(I10, Jz)
Y30 = T3R30 + 0.5 * BL30                   # Y = T3R + (B-L)/2 (SU(2)_L singlet, so Q = Y here)


def config(A, t):
    """Delta = A (x) t with A a symmetric 4x4 colour matrix and t a spherical-basis triplet vector; unit norm."""
    v = np.kron(mat_to_10(np.asarray(A, complex)), np.asarray(t, complex))
    return v / np.linalg.norm(v)


e = np.eye(4)
A_r1 = np.outer(e[3], e[3])
A_r4 = np.eye(4) / 2
A_r2 = (np.outer(e[2], e[2]) + np.outer(e[3], e[3])) / s2
t_hw = np.array([1, 0, 0], complex)                  # |+1>: isotropic, T3R = +1
t_real = np.array([1, 0, -1], complex) / s2          # (|+1> - |-1>)/sqrt2 = a real Cartesian vector (x-axis)
t_zero = np.array([0, 1, 0], complex)                # |0>: also real (z-axis), T3R = 0
CONF = {
    "D5": config(A_r1, t_hw),
    "CB": config(A_r1, t_real),
    "CB0": config(A_r1, t_zero),
    "KB": config(A_r4, t_hw),
    "KBr": config(A_r4, t_real),
    "R2": config(A_r2, t_hw),
}


def moment(v, gens):
    return np.array([np.real(np.vdot(v, g @ v)) for g in gens])


def VD(v, g4=1.0, gR=1.0, vbar=None):
    """D-term potential; vbar (if given) is the conjugate-rep field, with generators -g^*."""
    m4 = moment(v, GEN4)
    m2 = moment(v, GEN2)
    if vbar is not None:
        m4 = m4 + moment(vbar, [-g.conj() for g in GEN4])
        m2 = m2 + moment(vbar, [-g.conj() for g in GEN2])
    return 0.5 * (g4 ** 2 * m4 @ m4 + gR ** 2 * m2 @ m2)


def stabiliser_dim(v, gens=None, tol=1e-9):
    gens = GEN if gens is None else gens
    cols = np.array([g @ v for g in gens]).T
    M = np.vstack([cols.real, cols.imag])
    s = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(s < tol)), s


def random_unit(rng, n=30):
    v = rng.normal(size=n) + 1j * rng.normal(size=n)
    return v / np.linalg.norm(v)


def orbit_diagnostics(v, vb, f_hw):
    """G-INVARIANT diagnostics of a pair (Delta = v, Delta-bar = conj(vb)):
    hw = weight of Delta (x) Delta in the Cartan component (35,1,5), = 1 iff Delta is on the D5 orbit (Kostant);
    align = |<vb, v>|/(|v||vb|), = 1 iff Delta-bar is proportional to conj(Delta);
    stab = dimension of the joint stabiliser in su(4)+su(2)_R, with the smallest singular values shown (SM type: 9).
    A fixed-embedding Q or colour test is NOT orbit-invariant and must not be used to classify minimisers."""
    nv, nb = np.linalg.norm(v), np.linalg.norm(vb)
    hw = f_hw(v / nv) if nv > 1e-6 else float('nan')
    align = abs(np.vdot(vb, v)) / (nv * nb) if nv > 1e-6 and nb > 1e-6 else float('nan')
    cols = np.array([np.concatenate([g @ v, g @ vb]) for g in GEN]).T
    s = np.sort(np.linalg.svd(np.vstack([cols.real, cols.imag]), compute_uv=False))
    stab = int(np.sum(s < 1e-4))
    return (f"hw {hw:.4f}, align {align:.4f}, |Delta|^2 {nv**2:.3f}, joint stabiliser {stab} "
            f"(sv: {' '.join(f'{x:.0e}' for x in s[:max(stab, 1) + 1])})")
