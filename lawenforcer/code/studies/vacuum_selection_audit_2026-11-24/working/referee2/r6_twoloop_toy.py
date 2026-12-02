"""Referee 2, Part 2: toy check of three coefficients of the two-loop functional (formulas typed from the docstring of
glc/twoloop.py, own code) for a norm-only quartic V = lam (phi.phi)^2/4 on one irreducible multiplet.
Toy model: SU(3) x U(1), complex scalar Delta = symmetric 3x3 (12 real fields), Weyl fermions psi in the 3 with
L = -1/2 f psi^T Delta psi + h.c.;  couplings g3, g1 different."""
import numpy as np

rng = np.random.default_rng(3)
lam, g3, g1, fy = 0.37, 0.9, 0.6, 0.8
KAPPA = 0.5
# SU(3) generators (tr = 1/2)
gm = []
for a in range(3):
    for b in range(a + 1, 3):
        m = np.zeros((3, 3), complex); m[a, b] = m[b, a] = 0.5; gm.append(m)
        m = np.zeros((3, 3), complex); m[a, b] = -0.5j; m[b, a] = 0.5j; gm.append(m)
gm.append(np.diag([1, -1, 0]).astype(complex) / 2); gm.append(np.diag([1, 1, -2]).astype(complex) / np.sqrt(12))
qpsi = 0.5
# complex basis of symmetric matrices
E = []
for i in range(3):
    for j in range(i, 3):
        v = np.zeros((3, 3), complex); v[i, j] = v[j, i] = 1 if i == j else 1 / np.sqrt(2); E.append(v)
E = np.array(E)                                            # (6,3,3)


def real_gen(action):
    """action: Delta -> G Delta (Hermitian on C^6), delta Delta = i G Delta; real fields Delta = (x + i y)/sqrt2."""
    Gc = np.array([[np.einsum('ij,ij->', E[m].conj(), action(E[n])) for n in range(6)] for m in range(6)])
    Gr, Gi = Gc.real, Gc.imag
    return np.block([[-Gi, -Gr], [Gr, -Gi]])


ts = [real_gen(lambda D, T=T: -(T.T @ D + D @ T)) for T in gm]       # psi^T Delta psi invariant
ts.append(real_gen(lambda D: -2 * qpsi * D))
ts = np.array(ts)
gA = np.array([g3] * 8 + [g1])
print('generators real antisymmetric:', np.abs(ts + ts.transpose(0, 2, 1)).max())
C2S = -np.einsum('a,aij,ajk->ik', gA ** 2, ts, ts)
print('C2S (couplings included) is a multiple of 1:', np.abs(C2S - C2S[0, 0] * np.eye(12)).max(), ' value', C2S[0, 0],
      ' expected g3^2 10/3 + g1^2 (2q)^2 =', g3 ** 2 * 10 / 3 + g1 ** 2 * (2 * qpsi) ** 2)
# Yukawa tensors Y^e (3x3 symmetric): M = sum_e Y^e phi_e = f Delta
Y = np.array([fy * E[m] / np.sqrt(2) for m in range(6)] + [1j * fy * E[m] / np.sqrt(2) for m in range(6)])
print('sum_e Y^e* (x) Y^e* = 0:', np.abs(np.einsum('eij,ekl->ijkl', Y.conj(), Y.conj())).max())
# invariance of the Yukawa coupling under the gauge group: M(t_A phi) = -i (T^T M + M T) for each generator
phi = rng.normal(size=12)
worst = 0
for A, T in enumerate(gm + [qpsi * np.eye(3)]):
    M = np.einsum('e,eij->ij', phi, Y); dM = np.einsum('e,eij->ij', ts[A] @ phi, Y)
    worst = max(worst, np.abs(dM - 1j * (-(T.T @ M + M @ T))).max())
print('Yukawa gauge invariance:', worst)

rows = []
gg = np.outer(gA ** 2, gA ** 2)
for _ in range(60):
    phi = rng.normal(size=12); phi /= np.linalg.norm(phi)
    if _ % 3 == 0:                                         # rank-one Delta directions as well
        u = rng.normal(size=3) + 1j * rng.normal(size=3); D = np.outer(u, u); D /= np.linalg.norm(D)
        z = np.einsum('mij,ij->m', E.conj(), D) * np.sqrt(2); phi = np.concatenate([z.real, z.imag]); phi /= np.linalg.norm(phi)
    V2 = lam * (phi @ phi * np.eye(12) + 2 * np.outer(phi, phi))
    U = ts @ phi                                           # u_A
    P = U @ U.T
    SV = np.sum(gg * P * P)
    anti = np.einsum('aij,bjk->abik', ts, ts); anti = anti + anti.transpose(1, 0, 2, 3)     # {t_A, t_B}
    Alam = -2.5 * np.sum(gg * np.einsum('abij,ji->ab', anti, V2) * P)
    w = anti @ phi                                         # (A,B,n)
    Abar = 0.25 * np.sum(gg * np.einsum('abi,ij,abj->ab', w, V2, w))
    Uq = ts @ (C2S @ phi)
    AS = -15.0 * np.sum(gg * P * (Uq @ U.T))
    M = np.einsum('e,eij->ij', phi, Y)
    SF = np.real(np.trace(M @ M.conj().T @ M @ M.conj().T))
    Ae = np.einsum('ij,ejk->eik', M, Y.conj())
    Gef = np.real(np.einsum('eik,fki->ef', Ae, Ae))
    Hlam = 4 * KAPPA * np.sum(V2 * Gef)
    rows.append((SV, SF, Alam, Abar, AS, Hlam))
R = np.array(rows)
SV, SF = R[:, 0], R[:, 1]
print('S_V varies over directions: min, max =', SV.min(), SV.max(), ';  S_F: ', SF.min(), SF.max())


def fit(y, x, name, expect):
    A = np.stack([np.ones_like(x), x], 1)
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    res = np.abs(A @ c - y).max()
    print(f'{name}: const = {c[0]:.6f}, slope = {c[1]:.8f} (expected {expect:.8f}), max residual {res:.1e}')


fit(R[:, 2], SV, 'A^lambda            vs S_V', 10 * lam)
fit(R[:, 3], SV, 'Abar^lambda         vs S_V', 2 * lam)
fit(R[:, 2] + R[:, 3], SV, 'lambda g^4 (sum)    vs S_V', 12 * lam)
fit(R[:, 5], SF, 'Hbar^lambda (lam Y^4) vs S_F', 4 * lam)
fit(R[:, 4], SV, 'A^S                 vs S_V', -15 * C2S[0, 0])
