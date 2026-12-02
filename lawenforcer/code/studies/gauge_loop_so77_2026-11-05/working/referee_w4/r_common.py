"""Referee W4 (independent code). Shared constructions.

Clifford algebra Cl(7,7) built in a basis DIFFERENT from w3/w4:
  - each Cl(1,1) slot uses P = diag(1,-1) (square +1), N = [[0,1],[-1,0]] (square -1), grading w = [[0,1],[1,0]];
  - the (positive, negative) pairs are assigned to slots in a different order and pairing than w3/w4;
  - the whole set is conjugated by a random orthogonal 128x128 matrix (seed 20261106).
Physical labels (same abstract generators as w3/w4): e0 (+), e1 e2 e3 (-), v1..v6 (+, V+), s1..s4 (-, V-).
Gamma_A^T = eta_A Gamma_A holds in this basis (checked), so psi^T M psi is the same bilinear form as in w3/w4 up to scale.

Field parametrisations used by both the loop and the tree-level code (so that poles are normalisation-free):
  - so(7,7) element X as a 14x14 matrix X^A_B; lowered X_AB = eta_A X^A_B antisymmetric.
  - spinor representation Sigma(X) = (1/4) sum_{A,B} X_AB Gamma^A Gamma^B (checked to represent X).
  - Lorentz connection: omega_{ab mu} (a<b lowered); axial mode omega_{ab mu} = eps_{ab mu d} S^d, eps_{0123} = +1.
  - mixed connection for one internal direction I: omega_{aI mu} = x_{a mu} (both lower);
    trace mode x = (c/2) eta; antisymmetric modes x_{a0 m0} = -x_{m0 a0} = c/sqrt2; symmetric traceless: complement.
"""
import itertools, math
import numpy as np

LABELS = ['e0', 'e1', 'e2', 'e3', 'v1', 'v2', 'v3', 'v4', 'v5', 'v6', 's1', 's2', 's3', 's4']
IDX = {l: i for i, l in enumerate(LABELS)}
ETA = np.array([1, -1, -1, -1] + [1] * 6 + [-1] * 4, float)
ETA4 = np.diag([1., -1., -1., -1.])
PLANE, VP, VM = list(range(4)), list(range(4, 10)), list(range(10, 14))


def _kron(ms):
    r = np.array([[1.]])
    for m in ms:
        r = np.kron(r, m)
    return r


def build_gammas(seed=20261106, scramble=True):
    P = np.diag([1., -1.]); N = np.array([[0., 1.], [-1., 0.]]); w = np.array([[0., 1.], [1., 0.]]); I2 = np.eye(2)
    slots = [('v3', 's2'), ('e0', 'e3'), ('v1', 's4'), ('v5', 'e1'), ('v2', 's1'), ('v6', 'e2'), ('v4', 's3')]
    G = [None] * 14
    for k, (p, n) in enumerate(slots):
        G[IDX[p]] = _kron([w] * k + [P] + [I2] * (6 - k))
        G[IDX[n]] = _kron([w] * k + [N] + [I2] * (6 - k))
    if scramble:
        rng = np.random.default_rng(seed)
        O, _ = np.linalg.qr(rng.normal(size=(128, 128)))
        G = [O @ g @ O.T for g in G]
    return G


def check_gammas(G):
    dev = 0.0; devT = 0.0
    for a in range(14):
        devT = max(devT, np.abs(G[a].T - ETA[a] * G[a]).max())
        for b in range(14):
            dev = max(dev, np.abs(G[a] @ G[b] + G[b] @ G[a] - 2 * ETA[a] * (a == b) * np.eye(128)).max())
    return dev, devT


def prod(G, idx):
    M = np.eye(G[0].shape[0])
    for i in idx:
        M = M @ G[i]
    return M


def weyl_projector(G):
    Gs = prod(G, range(14))
    assert np.allclose(Gs @ Gs, np.eye(128), atol=1e-9)
    assert np.allclose(Gs, Gs.T, atol=1e-9)
    w, U = np.linalg.eigh(Gs)
    Sp = U[:, w > 0.5]
    assert Sp.shape[1] == 64
    return Sp, Gs


def gen(A, B):
    """elementary generator: X^A_B = 1, X^B_A = -eta_A eta_B (as in the frozen convention)."""
    X = np.zeros((14, 14)); X[A, B] = 1.0; X[B, A] = -ETA[A] * ETA[B]
    return X


def spin_rep(G, X):
    """Sigma(X) = (1/4) sum_AB X_AB Gamma^A Gamma^B, X_AB = eta_A X^A_B, Gamma^A = eta_A Gamma_A."""
    S = np.zeros_like(G[0])
    for A in range(14):
        for B in range(14):
            XAB = ETA[A] * X[A, B]
            if XAB != 0.0:
                S = S + 0.25 * XAB * (ETA[A] * G[A]) @ (ETA[B] * G[B])
    return S


def eps4():
    e = np.zeros((4, 4, 4, 4))
    for perm in itertools.permutations(range(4)):
        e[perm] = np.linalg.det(np.eye(4)[list(perm)])
    return e


EPS = eps4()


# ---------------------------------------------------------------- field parametrisations -> W[mu] (4 x 14 x 14)
def lorentz_components():
    return [(a, b, mu) for a in range(4) for b in range(a + 1, 4) for mu in range(4)]


def W_from_lorentz(vec):
    """vec: dict or array over lorentz_components(), entries omega_{ab mu} (lowered)."""
    W = np.zeros((4, 14, 14))
    for n, (a, b, mu) in enumerate(lorentz_components()):
        o = vec[n]
        if o == 0:
            continue
        W[mu, a, b] += ETA[a] * o           # omega^a_b = eta^aa omega_ab
        W[mu, b, a] += -ETA[b] * o          # omega^b_a = eta^bb omega_ba = -eta^bb omega_ab
    return W


def axial_to_lorentz(S_up):
    """omega_{ab mu} = eps_{ab mu d} S^d (eps_0123 = +1, lower)."""
    vec = np.zeros(24)
    for n, (a, b, mu) in enumerate(lorentz_components()):
        vec[n] = sum(EPS[a, b, mu, d] * S_up[d] for d in range(4))
    return vec


def W_from_mixed(x, I):
    """x[a, mu] = omega_{aI mu} (both lower), one internal direction I."""
    W = np.zeros((4, 14, 14))
    for a in range(4):
        for mu in range(4):
            o = x[a, mu]
            if o == 0:
                continue
            W[mu, a, I] += ETA[a] * o           # omega^a_I = eta^aa omega_aI
            W[mu, I, a] += -ETA[I] * o          # omega^I_a = eta^II omega_Ia = -eta^II omega_aI
    return W


def mixed_modes():
    """orthonormal mode basis (columns, in the 16-dim x[a,mu] space, row-major a*4+mu): trace, antisym x6, sym traceless x9."""
    tr = (0.5 * ETA4).reshape(16)
    anti = []
    for a in range(4):
        for m in range(a + 1, 4):
            x = np.zeros((4, 4)); x[a, m] = 1 / math.sqrt(2); x[m, a] = -1 / math.sqrt(2); anti.append(x.reshape(16))
    anti = np.array(anti).T
    B = np.column_stack([tr, anti])
    # symmetric traceless: complement of trace and antisym among symmetric matrices
    sym = []
    for a in range(4):
        for m in range(a, 4):
            x = np.zeros((4, 4)); x[a, m] = 1; x[m, a] = 1; sym.append(x.reshape(16))
    sym = np.array(sym).T
    sym = sym - np.outer(tr, tr) @ sym
    U, s, _ = np.linalg.svd(sym)
    symb = U[:, :9]
    return tr.reshape(16, 1), anti, symb
