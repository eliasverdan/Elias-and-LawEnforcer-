"""rp5b (orchestrator, after the referee was cut off): re-test Prop 8.2 under its own hypothesis.

rp5's Prop 8.2 test used a generic Hermitian D (spectrum not symmetric), which violates the proposition's
hypothesis that the nonzero eigenvalues come in pairs +-mu_j (true for any gamma_F-odd D_F).  Here:
(a) a gamma_F-odd D (symmetric spectrum): B_1 transform vs sum over pairs L[1 - e^{-t mu^2}] = mu^2/(s(s+mu^2));
(b) the generic Hermitian D of rp5: B_1 transform vs the per-eigenvalue formula sum_i -mu_i/(2 q_i^2 (q_i + mu_i)),
    which is what Lemma 8.1 predicts without the pairing hypothesis;
(c) the physical D_E(0, H) on the 32-dimensional finite space.
The half-line routine is copied verbatim from rp5_boundary.py.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

rng = np.random.default_rng(314)
def rc(*s): return rng.normal(size=s) + 1j*rng.normal(size=s)
sz = np.diag([1., -1]).astype(complex)
I2 = np.eye(2)

def Kmat(D, s):
    ev, V = np.linalg.eigh(D @ D)
    return V @ np.diag(np.sqrt(np.clip(ev, 0, None) + s)) @ V.conj().T
def halfline(D, S, s):
    """Laplace transform of the boundary term of Tr e^{-t D1^2} on x<0 with B_S (copied from rp5)."""
    n = D.shape[0]
    Kc = np.kron(I2, Kmat(D, s)); Ki = np.linalg.inv(Kc)
    Pi = (np.eye(2*n) - np.kron(sz, S))/2
    szD = np.kron(sz, D)
    B = (np.eye(2*n) - Pi) + Pi @ (Kc - szD)
    R = -(np.eye(2*n) - Pi) @ Ki/2 + Pi @ (np.eye(2*n)/2 + szD @ Ki/2)
    Z = np.linalg.solve(B, R)
    return np.trace(Z @ Ki/2).real

def pairs_pred(D, s):
    mus = np.linalg.eigvalsh(D)
    return sum(m*m/(s*(s + m*m)) for m in mus)/2        # each pair +-mu counted once
def per_eig_pred(D, s):
    return sum(-m/(2*(s + m*m)*(np.sqrt(s + m*m) + m)) for m in np.linalg.eigvalsh(D))

# (a) gamma_F-odd D (6x6, grading diag(1,1,1,-1,-1,-1))
X = rc(3, 3)
Dodd = np.block([[np.zeros((3, 3)), X], [X.conj().T, np.zeros((3, 3))]])
print("spectrum of odd D symmetric:", np.allclose(np.sort(np.linalg.eigvalsh(Dodd)), np.sort(-np.linalg.eigvalsh(Dodd))))
for s in (0.3, 1.7):
    print(f"(a) odd D, s={s}: B_1 transform {halfline(Dodd, np.eye(6), s):.10f} vs sum_pairs L[1-e^(-t mu^2)] = {pairs_pred(Dodd, s):.10f}")

# (b) generic Hermitian D as in rp5 (rp5 drew it first from the same seed)
rng2 = np.random.default_rng(314)
Dgen = rng2.normal(size=(6, 6)) + 1j*rng2.normal(size=(6, 6)); Dgen = Dgen + Dgen.conj().T
for s in (0.3, 1.7):
    print(f"(b) generic D, s={s}: B_1 transform {halfline(Dgen, np.eye(6), s):.10f} vs per-eigenvalue Lemma 8.1 sum = "
          f"{per_eig_pred(Dgen, s):.10f}  (pair formula, invalid here: {pairs_pred(Dgen, s):.10f})")

# (c) physical D_E(0, H), random symmetric H
T = np.zeros((16, 8))
for I in range(4):
    for a in range(2):
        T[4*I + 2 + a, 2*I + a] = 1.0
H = rc(8, 8); H = H + H.T
M = T @ H @ T.T
DE = np.block([[np.zeros((16, 16)), M], [M.conj().T, np.zeros((16, 16))]])
for s in (0.3, 1.7):
    print(f"(c) D_E(0,H), s={s}: B_1 transform {halfline(DE, np.eye(32), s):.10f} vs sum_pairs = {pairs_pred(DE, s):.10f}")
