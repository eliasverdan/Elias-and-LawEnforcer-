"""Referee check r2 (independent of bt_tilt.py): the 'any momentum' lemma WITH the 4D Dirac structure.

For one loop momentum k and external momentum p, the momentum-space operator of D = D_M (x) 1 + gamma5 (x) D_F(x) with
a single Fourier mode of the bidoublet couples the k and k+p sectors:
    B(phi) = [[D_k, G(phi)^dag], [G(phi), D_{k+p}]],  D_k = k_mu gamma^mu (x) 1_32 + gamma5 (x) D_E(0, H),
    G(phi) = gamma5 (x) X(phi),
with X(phi) either the complex-linear part L(phi) of D_E(phi, 0) (a complex single mode) or the Hermitian D_E(phi, 0)
itself.  The phi-Hessian of Tr F(B(phi)^2) at phi = 0 is the k-contribution to the bidoublet's fluctuation operator at
momentum p.  The note's lemma says it is tr[(alpha + beta rho_B) phi^dag phi] for EVERY (k, p, F) on the rank-one orbit.
No divided-difference kernels are used: the Hessian is a finite difference of eigenvalue sums (Richardson-extrapolated).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

rng = np.random.default_rng(777002)
I4 = np.eye(4)
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2)
Z2 = np.zeros((2, 2))
# Euclidean Hermitian gammas (chiral basis)
gam = [np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (s1, s2, s3)] + [np.block([[Z2, I2], [I2, Z2]])]
g5 = gam[0] @ gam[1] @ gam[2] @ gam[3]
cl = max(np.max(np.abs(gam[m] @ gam[n] + gam[n] @ gam[m] - 2 * (m == n) * np.eye(4))) for m in range(4) for n in range(4))
g5ok = max(np.max(np.abs(g5 @ g5 - np.eye(4))), np.max(np.abs(g5 - g5.conj().T)),
           max(np.max(np.abs(g5 @ g + g @ g5)) for g in gam))
print(f"r2: Clifford check {cl:.1e}; gamma5 Hermitian, squares to 1, anticommutes: {g5ok:.1e}")

# finite space in the record's ordering (index 4c + s), built here independently of bt_tilt.py
T = np.zeros((16, 8), complex)
for c in range(4):
    for r in range(2):
        T[4 * c + 2 + r, 2 * c + r] = 1.0


def A1(phi):        # complex-linear R -> L part of A = 1_4 (x) [[0, phi], [phi^dag, 0]]
    W = np.zeros((4, 4), complex); W[0:2, 2:4] = phi
    return np.kron(I4, W)


def L_of(phi):      # complex-linear part of D_E(phi, 0) = diag(A, conj A)
    W = np.zeros((4, 4), complex); W[2:4, 0:2] = phi.T          # conj A = A1(conj phi) + A1(conj phi)^dag
    return np.block([[A1(phi), np.zeros((16, 16))], [np.zeros((16, 16)), np.kron(I4, W)]])


def DE(phi, H):
    A = A1(phi) + A1(phi).conj().T
    M = T @ H @ T.T
    return np.block([[A, M], [M.conj().T, A.conj()]])


def Dk(k, H):
    return sum(k[m] * np.kron(gam[m], np.eye(32)) for m in range(4)) + np.kron(g5, DE(np.zeros((2, 2), complex), H))


BASIS = []
for l in range(2):
    for r in range(2):
        for z in (1.0, 1j):
            E = np.zeros((2, 2), complex); E[l, r] = z; BASIS.append(E)


def make_S(k, p, H, F, mode):
    D1 = Dk(k, H)
    D2 = Dk(k + p, H)

    def S(phi):
        X = L_of(phi) if mode == "complex" else DE(phi, np.zeros((8, 8), complex))
        G = np.kron(g5, X)
        B = np.block([[D1, G.conj().T], [G, D2]])
        e = np.linalg.eigvalsh(B)
        return np.sum(F(e ** 2))
    return S


def fd_hess(S, h):
    s0 = S(np.zeros((2, 2), complex))
    Hs = np.zeros((8, 8))
    for i in range(8):
        Hs[i, i] = (S(h * BASIS[i]) - 2 * s0 + S(-h * BASIS[i])) / h ** 2
        for j in range(i + 1, 8):
            Hs[i, j] = Hs[j, i] = (S(h * (BASIS[i] + BASIS[j])) - S(h * (BASIS[i] - BASIS[j]))
                                   - S(h * (BASIS[j] - BASIS[i])) + S(-h * (BASIS[i] + BASIS[j]))) / (4 * h ** 2)
    return Hs


def hess(S):
    h = 4e-3
    return (4 * fd_hess(S, h / 2) - fd_hess(S, h)) / 3


FS = {"heat": lambda m: np.exp(-m), "rational": lambda m: (1 + m) ** -2 / 6.0,
      "osc": lambda m: np.exp(-m) * np.cos(3 * m)}
worst = 0.0
betas = []
for trial in range(6):
    hh = rng.normal(size=8) + 1j * rng.normal(size=8); hh /= np.linalg.norm(hh)
    w = rng.uniform(0.3, 1.2)
    H = w * np.outer(hh, hh)
    Mr = hh.reshape(4, 2).T @ hh.reshape(4, 2).conj()          # rho_B as in r1
    k = rng.normal(size=4) * 0.6
    p = rng.normal(size=4) * 0.6
    Fname = list(FS)[trial % 3]
    mode = "complex" if trial % 2 == 0 else "hermitian"
    Hs = hess(make_S(k, p, H, FS[Fname], mode))
    M1 = np.array([[2 * np.real(np.trace(BASIS[i].conj().T @ BASIS[j])) for j in range(8)] for i in range(8)])
    Mrho = np.array([[2 * np.real(np.trace(Mr @ BASIS[i].conj().T @ BASIS[j])) for j in range(8)] for i in range(8)])
    Amat = np.stack([M1.ravel(), Mrho.ravel()], axis=1)
    coef, *_ = np.linalg.lstsq(Amat, Hs.ravel(), rcond=None)
    res = np.linalg.norm(Hs.ravel() - Amat @ coef) / np.linalg.norm(Hs.ravel())
    coef1, *_ = np.linalg.lstsq(Amat[:, :1], Hs.ravel(), rcond=None)
    res1 = np.linalg.norm(Hs.ravel() - Amat[:, :1] @ coef1) / np.linalg.norm(Hs.ravel())
    # PQ: phi -> e^{i a} phi invariance of the form (no phi phi terms)
    J = np.zeros((8, 8))
    for j in range(8):
        v = 1j * BASIS[j]
        for i in range(8):
            J[i, j] = np.real(np.trace(BASIS[i].conj().T @ v))
    pq = np.max(np.abs(J.T @ Hs @ J - Hs)) / np.max(np.abs(Hs))
    worst = max(worst, res)
    betas.append(coef[1] / coef[0])
    print(f"  trial {trial}: F = {Fname:8s} mode = {mode:9s} w = {w:.3f} |k| = {np.linalg.norm(k):.2f} "
          f"|p| = {np.linalg.norm(p):.2f}: fit residual {res:.1e} (alpha-only fit {res1:.1e}); beta/alpha = {coef[1] / coef[0]: .4f};"
          f" PQ residual {pq:.1e}")
print(f"  worst residual of the affine-in-rho_B fit: {worst:.1e}  -> {'PASS' if worst < 1e-6 else 'FAIL'}")
print(f"  beta/alpha varies with (k, p, F, w): {np.round(betas, 4).tolist()} (so the test is not trivial)")
