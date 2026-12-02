"""Independent check of one coupling point found by ref5_kk_gamma_verify.py (general copies, NO (1,1,3)):
  K1 (15,1,1) on (v1, v2) = (P151(DD+), P151(SS+)), K13 (15,1,3) on (u1, u2, u3), no singlets, c3 = 0,
couplings as printed in ref5_kk_gamma_verify_run1_output.txt (eps = 0.1), rounded to 4 decimals, with +3e-4 added to the
diagonal entries a22, b22 so that the rounded blocks stay positive semi-definite.
Method different from the LP scripts: minimise the full potential V(H) = -2 t + q + gamma t^2 - W(H) (units b = 2c4 = 1,
c2 = 1) over UNNORMALISED H in Sym^2(C^8) (72 real coordinates, orthonormal basis), with a quasi-Newton method and
numerical gradients from 120 random starts of several sizes; gamma = 0.13 (> W(D5) - 1 ~ 0.1003) and gamma = 0.05 (<).
Expected at gamma = 0.13: every global minimum on the D5 orbit (t = c2/Q(D5), q/t^2 = 1, pA = pB = 1) with depth
-c2^2/(Q(D5) + gamma); at gamma = 0.05: V unbounded below along the D5 ray.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
import time

sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

rng = np.random.default_rng(5171022)
T0 = time.time()


def t4(A):
    return A.reshape(4, 2, 4, 2)


def P_D(A):
    return 0.25 * (A + t4(A).transpose(2, 1, 0, 3).reshape(8, 8) + t4(A).transpose(0, 3, 2, 1).reshape(8, 8) + A.T)


def P_S(A):
    return 0.25 * (A - t4(A).transpose(2, 1, 0, 3).reshape(8, 8) - t4(A).transpose(0, 3, 2, 1).reshape(8, 8) + A.T)


def pieces(G):
    G4 = t4(G)
    t = np.trace(G).real
    A = np.einsum('iaja->ij', G4)
    B = np.einsum('iaib->ab', G4)
    g151 = np.kron(A - t / 4 * np.eye(4), np.eye(2)) / 2
    g13 = np.kron(np.eye(4), B - t / 2 * np.eye(2)) / 4
    g153 = G - t / 8 * np.eye(8) - g151 - g13
    return g151, g13, g153


ip = lambda X, Y: float(np.real(np.vdot(X, Y)))
K1 = np.array([[1.5031, -0.0726], [-0.0726, 0.0036 + 3e-4]])
K13 = np.array([[1.4303, 1.0364, 0.0], [1.0364, 0.7510 + 3e-4, 0.0], [0.0, 0.0, 0.0]])
print("min eigenvalues of the blocks:", np.linalg.eigvalsh(K1).min(), np.linalg.eigvalsh(K13).min())

# orthonormal real basis of Sym^2(C^8)
cols = []
for p in range(8):
    for qq in range(p, 8):
        for ph in (1.0, 1j):
            Bm = np.zeros((8, 8), complex)
            Bm[p, qq] += ph
            Bm[qq, p] += ph
            cols.append(np.concatenate([Bm.real.reshape(64), Bm.imag.reshape(64)]))
U_, s_, _ = np.linalg.svd(np.array(cols).T, full_matrices=False)
BASIS = U_[:, s_ > 1e-9]
assert BASIS.shape[1] == 72


def H_of(x):
    v = BASIS @ x
    return (v[:64] + 1j * v[64:]).reshape(8, 8)


def W_of(H):
    D, S = P_D(H), P_S(H)
    DD, SS, DS = D @ D.conj().T, S @ S.conj().T, D @ S.conj().T
    v = [pieces(DD)[0], pieces(SS)[0]]
    u = [pieces(DD)[2], pieces(DS + DS.conj().T)[2], pieces(1j * (DS - DS.conj().T))[2]]
    return (sum(K1[i, j] * ip(v[i], v[j]) for i in range(2) for j in range(2)) +
            sum(K13[i, j] * ip(u[i], u[j]) for i in range(3) for j in range(3)))


def V_of(x, gamma):
    H = H_of(x)
    G = H @ H.conj().T
    t = np.trace(G).real
    q = np.trace(G @ G).real
    return -2 * t + q + gamma * t ** 2 - W_of(H)


e4, e2 = np.eye(4), np.eye(2)
hD5 = np.kron(e4[3], e2[0]).astype(complex)
D5 = np.outer(hD5, hD5)
WD5 = W_of(D5)
QD5 = 1 - WD5
print(f"W(D5) = {WD5:.6f}, Qhat(D5) = {QD5:+.6f}")


def classify(x):
    H = H_of(x)
    G = H @ H.conj().T
    t = np.trace(G).real
    rho = G / t
    r4 = rho.reshape(4, 2, 4, 2)
    pA = np.trace(np.einsum('iaja->ij', r4) @ np.einsum('iaja->ij', r4)).real
    pB = np.trace(np.einsum('iaib->ab', r4) @ np.einsum('iaib->ab', r4)).real
    return t, np.trace(rho @ rho).real, pA, pB


for gamma in (0.13, 0.05):
    vals = []
    for k in range(120):
        sc = [0.1, 0.5, 1.0, 2.0][k % 4]
        r = minimize(V_of, sc * rng.normal(size=72), args=(gamma,), method='BFGS',
                     options={'maxiter': 20000, 'gtol': 1e-9})
        t, q, pA, pB = classify(r.x)
        vals.append((r.fun, t, q, pA, pB))
    vals = np.array(vals)
    vmin = vals[:, 0].min()
    pred = -1.0 / (QD5 + gamma) if QD5 + gamma > 0 else -np.inf
    glob = vals[np.abs(vals[:, 0] - vmin) < 1e-5 * max(1, abs(vmin))]
    print(f"gamma = {gamma}: lowest V {vmin:.6f} (predicted {pred:.6f}); {len(glob)}/120 starts at the lowest value; their "
          f"(q/t^2, pA, pB) ranges q [{glob[:, 2].min():.6f}, {glob[:, 2].max():.6f}], pA [{glob[:, 3].min():.6f}, "
          f"{glob[:, 3].max():.6f}], pB [{glob[:, 4].min():.6f}, {glob[:, 4].max():.6f}]; t max over all {vals[:, 1].max():.3g}")
    others = vals[vals[:, 0] > vmin + 1e-5 * max(1, abs(vmin))]
    if len(others):
        print(f"   next local minima: V {np.round(np.unique(np.round(others[:, 0], 5))[:6], 5).tolist()}")
print(f"({time.time() - T0:.0f} s)")
