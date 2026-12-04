"""Check the referee's closed-form heavy-basis shares against shares_mp (synthetic inputs only)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys, math, pathlib
SCRIPTS = pathlib.Path(str(_REPO / "code/scripts"))
sys.path.insert(0, str(SCRIPTS))
import bau_sign_common as S
B = S.B
np = B.np
rng = np.random.default_rng(777)


def rand_unitary(r):
    X = r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))
    Q, R = np.linalg.qr(X)
    return Q @ np.diag(np.diag(R) / abs(np.diag(R)))


def closed(G, V, D, w):
    mD = S.dirac(V, D)
    M, mDp, UM = B.heavy_basis_batch(G[None], mD[None], w)
    M, mDp, UM = M[0], mDp[0], UM[0]
    Q = UM.T @ mDp                      # U^T m_D U^*
    X = np.outer(M, M) * (Q ** 2)
    Tb = float(np.real(X.sum())) / w ** 2
    s = M * np.real((M[None, :] * Q ** 2).sum(axis=1)) / (w ** 2 * Tb)
    Ls = float(np.sum(s * np.log(M ** 2)))
    return Tb, s, Ls, M


worst_T = worst_L = 0.0
minshare = 1.0
neg_c = 0
n = 0
for t in range(300):
    V = rand_unitary(rng)
    D = np.array([1e-3, 0.3, 80.0]) * np.exp(0.3 * rng.normal(size=3))
    X = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    G = (X + X.T) / 2 * np.exp(rng.normal(size=()))
    w = B.IN['w']
    Tb_c, s, Ls_c, M = closed(G, V, D, w)
    mD = S.dirac(V, D)
    Ls_m, rc, heavy = S.shares_mp(G, mD, w)
    Tb_tr = float(np.real(S.tb_trace(G, mD)))
    worst_T = max(worst_T, abs(Tb_c - Tb_tr) / Tb_tr)
    worst_L = max(worst_L, abs(Ls_c - Ls_m) / abs(Ls_m))
    minshare = min(minshare, s.min())
    if S.c_eff(Ls_c, S.LAMBDA_U) <= 0:
        neg_c += 1
    n += 1
print('n %d ; max rel |T_b closed - trace| %.2e ; max rel |L_s closed - mp| %.2e ; min share %.3f ; c_eff(Lambda) <= 0: %d'
      % (n, worst_T, worst_L, minshare, neg_c))
