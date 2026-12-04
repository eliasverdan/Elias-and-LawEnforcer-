"""Superspace scoping (27 Oct 2026): numerical checks of the structural lemmas. Scoping checks, NOT a frozen test.

K1  ADM decomposition of the fibre V = Sym^2(R^{1,3}) at eta with the DeWitt form at lambda = -1/2.
K2  The record's observer polarisation (V- = shifts + the negative direction of the (h00, s) block) and PS = so(6)+so(4).
K3  The stabiliser of GR's canonical split (3-metrics V_3 vs lapse/shifts V_ls) in so(6,4) and in PS.
K4  SM transitivity: su(3) on R^6 = C^3 and su(2)_L on R^4 = H have orbits of full sphere dimension, so their invariant
    polynomials of degree 2 and 4 are those of SO(6) and SO(4); with two vectors, U(3) has one more bilinear invariant (J).
K5  Stabilisers in PS of superspace data: a momentum k in V+, in V-, generic; a simple bivector and J in Lambda^2 V+.
"""
import itertools

import numpy as np

np.set_printoptions(linewidth=140, precision=4, suppress=True)
rng = np.random.default_rng(20261027)
TOL = 1e-9


def null_space(M, tol=TOL):
    u, s, vh = np.linalg.svd(M)
    rank = int(np.sum(s > tol * max(1.0, s[0] if len(s) else 1.0)))
    return vh[rank:].conj().T


def sig(M, tol=TOL):
    e = np.linalg.eigvalsh((M + M.T) / 2)
    return int(np.sum(e > tol)), int(np.sum(e < -tol)), int(np.sum(abs(e) <= tol))


def lie_dim(basis):
    """dimension of the span of a list of matrices"""
    if not basis:
        return 0
    A = np.array([b.ravel() for b in basis])
    return int(np.linalg.matrix_rank(A, tol=1e-8))


def algebra_from_constraints(n, constraints):
    """All n x n real X satisfying linear constraints c(X) = 0 (each returns a matrix/vector); returns basis list."""
    cols = []
    for k in range(n * n):
        E = np.zeros(n * n); E[k] = 1.0
        X = E.reshape(n, n)
        cols.append(np.concatenate([np.ravel(c(X)) for c in constraints]))
    M = np.array(cols).T
    N = null_space(M)
    return [N[:, j].reshape(n, n) for j in range(N.shape[1])]


# ---------------------------------------------------------------- K1: the fibre and its ADM split
eta = np.diag([-1.0, 1, 1, 1])
pairs = list(itertools.combinations_with_replacement(range(4), 2))
basis = []
for a, b in pairs:
    h = np.zeros((4, 4)); h[a, b] = h[b, a] = 1.0
    basis.append(h)
gi = np.linalg.inv(eta)
G = np.array([[np.trace(gi @ p @ gi @ q) - 0.5 * np.trace(gi @ p) * np.trace(gi @ q) for q in basis] for p in basis])
I3 = [i for i, (a, b) in enumerate(pairs) if a > 0]          # spatial h_ij: the 3-metric configuration space
ILS = [i for i, (a, b) in enumerate(pairs) if a == 0]        # h_00 (lapse) and h_0i (shifts): the multipliers
print("K1  DeWitt form on V (lambda = -1/2):", sig(G)[:2])
print("    restricted to V_3 (3-metrics):", sig(G[np.ix_(I3, I3)])[:2],
      "  restricted to V_ls (lapse, shifts):", sig(G[np.ix_(ILS, ILS)])[:2])
schur = G[np.ix_(I3, I3)] - G[np.ix_(I3, ILS)] @ np.linalg.inv(G[np.ix_(ILS, ILS)]) @ G[np.ix_(ILS, I3)]
print("    Schur complement on V_3 over V_ls (the reduced WDW velocity metric):", sig(schur)[:2])

# ---------------------------------------------------------------- K2: observer polarisation and PS
i00 = pairs.index((0, 0))
s_vec = np.zeros(10)
for a in (1, 2, 3):
    s_vec[pairs.index((a, a))] = 1.0
u_lapse = np.zeros(10); u_lapse[i00] = 1.0
u_s = s_vec / np.sqrt(3)
B = np.array([u_lapse, u_s]).T                                   # Frobenius-orthonormal basis of the (h00, s) block
Gb = B.T @ G @ B
ev, evec = np.linalg.eigh(Gb)
w_minus = B @ evec[:, 0]                                         # negative direction of the Lorentzian block
w_plus = B @ evec[:, 1]
shifts = [np.eye(10)[pairs.index((0, i))] for i in (1, 2, 3)]
Vm = np.array(shifts + [w_minus]).T
# V+ = G-orthogonal complement of V-
Vp = null_space(Vm.T @ G)
print("\nK2  Gram of G on V- :", np.round(np.diag(Vm.T @ G @ Vm), 4), " eigen-signs", sig(Vm.T @ G @ Vm)[:2],
      "| on V+ :", sig(Vp.T @ G @ Vp)[:2])
P = np.hstack([Vp, Vm])
theta = P @ np.diag([1.0] * 6 + [-1.0] * 4) @ np.linalg.inv(P)
print("    theta^2 = 1:", np.allclose(theta @ theta, np.eye(10)), "  theta G-orthogonal:",
      np.allclose(theta.T @ G @ theta, G))
soG = algebra_from_constraints(10, [lambda X: X.T @ G + G @ X])
PS = algebra_from_constraints(10, [lambda X: X.T @ G + G @ X, lambda X: X @ theta - theta @ X])
print("    dim so(G) =", len(soG), "  dim PS = commutant of theta in so(G) =", len(PS))

# ---------------------------------------------------------------- K3: the canonical split's stabiliser
def block(X, rows, cols):
    return X[np.ix_(rows, cols)]

stab_split = algebra_from_constraints(10, [lambda X: X.T @ G + G @ X,
                                           lambda X: block(X, ILS, I3),      # X maps V_3 into V_3
                                           lambda X: block(X, I3, ILS)])     # X maps V_ls into V_ls
stab_V3 = algebra_from_constraints(10, [lambda X: X.T @ G + G @ X, lambda X: block(X, ILS, I3)])
stab_split_PS = algebra_from_constraints(10, [lambda X: X.T @ G + G @ X, lambda X: X @ theta - theta @ X,
                                              lambda X: block(X, ILS, I3), lambda X: block(X, I3, ILS)])
print("\nK3  stabiliser of the canonical split (V_3, V_ls) in so(6,4): dim", len(stab_split),
      "| of V_3 alone:", len(stab_V3), "| of the split inside PS: dim", len(stab_split_PS))
# fixed vectors of the PS-stabiliser in V+ and in V-
def fixed(alg, Vsub):
    M = np.vstack([X @ Vsub for X in alg])
    return null_space(M).shape[1]
print("    fixed directions of that algebra: in V+", fixed(stab_split_PS, Vp), ", in V-", fixed(stab_split_PS, Vm))
# Killing form signature (compactness) of the PS-stabiliser
def killing_sig(alg):
    n = len(alg)
    A = np.array([X.ravel() for X in alg]).T
    def coords(Y):
        return np.linalg.lstsq(A, Y.ravel(), rcond=None)[0]
    ad = [np.array([coords(X @ Y - Y @ X) for Y in alg]).T for X in alg]
    K = np.array([[np.trace(ad[i] @ ad[j]) for j in range(n)] for i in range(n)])
    return sig(K, tol=1e-7)
print("    Killing form of the PS-stabiliser (+,-,0):", killing_sig(stab_split_PS), " (negative-definite = compact)")
derived = [X @ Y - Y @ X for X, Y in itertools.combinations(stab_split_PS, 2)]
print("    dim of its derived algebra:", lie_dim(derived), "(so(5)+so(3) = 13, semisimple)")
# where does the fixed V+ direction sit? overlap with the lapse/volume block and with the traceless shears
fp = null_space(np.vstack([X @ Vp for X in stab_split_PS]))
u_plus_fixed = Vp @ fp[:, 0]
print("    the fixed V+ direction lies in the (h00, s) block:",
      np.allclose(u_plus_fixed, B @ (B.T @ u_plus_fixed), atol=1e-8))

# ---------------------------------------------------------------- K4: SM transitivity (abstract blocks)
# V+ = R^6 = C^3 with complex structure J; su(3) = {X in so(6): XJ = JX, tr(J X) = 0}
J6 = np.kron(np.eye(3), np.array([[0.0, -1.0], [1.0, 0.0]]))
so6 = algebra_from_constraints(6, [lambda X: X + X.T])
u3 = algebra_from_constraints(6, [lambda X: X + X.T, lambda X: X @ J6 - J6 @ X])
su3 = algebra_from_constraints(6, [lambda X: X + X.T, lambda X: X @ J6 - J6 @ X, lambda X: np.array([np.trace(J6 @ X)])])
print("\nK4  dims: so(6)", len(so6), " u(3)", len(u3), " su(3)", len(su3))
x = rng.normal(size=6); x /= np.linalg.norm(x)
print("    su(3) orbit dimension through a random unit vector of R^6:", lie_dim([X @ x for X in su3]), "(sphere S^5: 5)")
# su(2)_L on R^4 = H: left multiplication by imaginary unit quaternions
def lmul(q):
    a, b, c, d = q
    return np.array([[a, -b, -c, -d], [b, a, -d, c], [c, d, a, -b], [d, -c, b, a]])
su2L = [lmul(e) for e in ([0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1])]
y = rng.normal(size=4); y /= np.linalg.norm(y)
print("    su(2)_L orbit dimension through a random unit vector of R^4:", lie_dim([X @ y for X in su2L]), "(sphere S^3: 3)")

def invariant_poly_dim(gens, n, deg):
    """dimension of gens-invariant homogeneous polynomials of degree deg on R^n (symmetric tensors)."""
    monos = [m for m in itertools.combinations_with_replacement(range(n), deg)]
    idx = {m: i for i, m in enumerate(monos)}
    rows = []
    for X in gens:
        # action of the derivation X on monomials: x_i -> sum_j X_{ij} x_j  (vector field X x . grad)
        M = np.zeros((len(monos), len(monos)))
        for c, m in enumerate(monos):
            for pos in range(deg):
                i = m[pos]
                for j in range(n):
                    if X[i, j] != 0:
                        new = tuple(sorted(m[:pos] + (j,) + m[pos + 1:]))
                        M[idx[new], c] += X[i, j]
        rows.append(M)
    return null_space(np.vstack(rows)).shape[1]

for deg in (2, 3, 4):
    print(f"    invariant polynomials of degree {deg}: SO(6) {invariant_poly_dim(so6, 6, deg)}, "
          f"SU(3) {invariant_poly_dim(su3, 6, deg)};  SO(4) {invariant_poly_dim([np.eye(4)[[i]].T @ np.eye(4)[[j]] - np.eye(4)[[j]].T @ np.eye(4)[[i]] for i in range(4) for j in range(i+1, 4)], 4, deg)}, "
          f"SU(2)_L {invariant_poly_dim(su2L, 4, deg)}")
# two vectors: invariant bilinear forms B(x, p) on R^6 x R^6
def inv_bilinear_dim(gens, n):
    rows = [np.kron(X.T, np.eye(n)) + np.kron(np.eye(n), X.T) for X in gens]  # B -> X^T B + B X (vec, column-major)
    return null_space(np.vstack(rows)).shape[1]
print("    invariant bilinear forms on pairs (x, p) in R^6: SO(6)", inv_bilinear_dim(so6, 6), ", SU(3)",
      inv_bilinear_dim(su3, 6), "(the extra one is x.J.p)")

# ---------------------------------------------------------------- K5: stabilisers in PS of superspace data
def stab_dim(alg, act):
    """dimension of {X in alg : act(X) = 0} (act linear in X)."""
    A = np.array([np.ravel(act(X)) for X in alg]).T
    return len(alg) - np.linalg.matrix_rank(A, tol=1e-8)

kp = Vp @ rng.normal(size=6)
km = Vm @ rng.normal(size=4)
print("\nK5  stabiliser in PS (dim 21) of a momentum k:")
print("    k in V+ :", stab_dim(PS, lambda X: X @ kp), "(so(5)+so(4) = 16)")
print("    k in V- :", stab_dim(PS, lambda X: X @ km), "(so(6)+so(3) = 18)")
print("    generic k:", stab_dim(PS, lambda X: X @ (kp + km)), "(so(5)+so(3) = 13)")
e1, e2 = np.eye(6)[0], np.eye(6)[1]
L = np.outer(e1, e2) - np.outer(e2, e1)
print("    in so(6) acting on V+: stabiliser of a simple bivector x^p:", stab_dim(so6, lambda X: X @ L - L @ X),
      "(s(u(2)+u(2)) = 7);  of J:", stab_dim(so6, lambda X: X @ J6 - J6 @ X), "(u(3) = 9)")
Lsum = sum(np.outer(np.eye(6)[2 * i], np.eye(6)[2 * i + 1]) - np.outer(np.eye(6)[2 * i + 1], np.eye(6)[2 * i])
           for i in range(3))
print("    J is the sum of three simple bivectors of equal size:", np.allclose(Lsum, J6.T) or np.allclose(Lsum, J6))
Lgen = L * 1.0 + 0.7 * (np.outer(np.eye(6)[2], np.eye(6)[3]) - np.outer(np.eye(6)[3], np.eye(6)[2]))
print("    two unequal planes:", stab_dim(so6, lambda X: X @ Lgen - Lgen @ X), "(u(1)+u(1)+so(2) = 3)")
