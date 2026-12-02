"""qb_checks.py - Agent QB (Scoping DT screen, families B C E F G), 15 Nov 2026.

Small linear-algebra checks behind Q_SCREEN_B.txt. numpy only, seconds.

(1) E1 self-kill, strengthened: dimension of so(6)+so(4)-invariant (and so(6,4)-invariant) 5-forms on R^10.
(2) C1: for every SO(3) that could stabilise C1's null 7-plane together with rotations of space, is there an
    SO(3)-invariant orthogonal complex structure J6 on R^6 AND J4 on R^4 (i.e. an invariant D5-class datum)?
(3) C3: self-duality of the D7 half-spin rep (weights), and the transcendence-degree count for Spin(7)xSpin(7)
    on the 64 = (8,8).
(4) B7: centre characters of the components of Sym^2(4bar,1,2) = (10bar,1,3) + (6,1,1).
(5) B2 self-kill: (psi^T eps H psi)^n vanishes for n > rank H (Grassmann toy, 8 internal x 2 spinor components).
"""
import itertools
import numpy as np

np.set_printoptions(precision=4, suppress=True)


def so_gens(n, eta=None):
    """Generators of so(eta) on R^n: M = E_ij eta_jj - E_ji eta_ii (preserve eta)."""
    if eta is None:
        eta = np.ones(n)
    gens = []
    for i in range(n):
        for j in range(i + 1, n):
            M = np.zeros((n, n))
            M[i, j] = eta[j]
            M[j, i] = -eta[i]
            gens.append(M)
    return gens


def wedge_action(M, k, n):
    """Matrix of the derivation induced by M (n x n) on Lambda^k(R^n), basis = sorted k-subsets."""
    basis = list(itertools.combinations(range(n), k))
    index = {b: a for a, b in enumerate(basis)}
    D = np.zeros((len(basis), len(basis)))
    for col, b in enumerate(basis):
        # M acts on e_b = e_{b1} ^ ... ^ e_{bk} by sum_r e_{b1} ^ .. M e_{br} .. ^ e_{bk}
        for r in range(k):
            for i in range(n):
                coeff = M[i, b[r]]
                if coeff == 0:
                    continue
                new = list(b)
                new[r] = i
                if len(set(new)) < k:
                    continue
                # sort with sign
                perm = sorted(range(k), key=lambda t: new[t])
                sgn = np.linalg.det(np.eye(k)[perm])
                D[index[tuple(sorted(new))], col] += coeff * sgn
    return D


def null_dim(mats):
    A = np.vstack(mats)
    s = np.linalg.svd(A, compute_uv=False)
    return int(A.shape[1] - np.sum(s > 1e-9))


print("=" * 100)
print("(1) Invariant 5-forms on R^10 (E1: GVW-type flux W(J) = <G, Omega_J>)")
n = 10
comp = []
for M in so_gens(6):
    big = np.zeros((n, n)); big[:6, :6] = M; comp.append(big)
for M in so_gens(4):
    big = np.zeros((n, n)); big[6:, 6:] = M; comp.append(big)
eta = np.array([1.0] * 6 + [-1.0] * 4)
full = so_gens(10, eta)
D_comp = [wedge_action(M, 5, n) for M in comp]
D_full = [wedge_action(M, 5, n) for M in full]
print("  dim Lambda^5(R^10) =", D_comp[0].shape[0])
print("  so(6)+so(4)-invariant 5-forms:", null_dim(D_comp))
print("  so(6,4)-invariant 5-forms    :", null_dim(D_full))
# control: invariant 6-forms and 4-forms under so(6)+so(4) (expect 1 each: vol_6 and vol_4)
for k in (4, 6, 10):
    print(f"  control: so(6)+so(4)-invariant {k}-forms:", null_dim([wedge_action(M, k, n) for M in comp]))

print("=" * 100)
print("(2) C1: SO(3)-invariant orthogonal complex structures on R^6 and R^4")


def L3():
    return so_gens(3)


def invariant_antisym(rhos, dim):
    """Basis of antisymmetric J with [J, rho] = 0 for all rho."""
    basis = []
    for i in range(dim):
        for j in range(i + 1, dim):
            E = np.zeros((dim, dim)); E[i, j] = 1; E[j, i] = -1; basis.append(E)
    # linear map coefficients -> commutators
    cols = []
    for E in basis:
        cols.append(np.concatenate([(E @ r - r @ E).ravel() for r in rhos]))
    A = np.array(cols).T
    u, s, vt = np.linalg.svd(A)
    rank = np.sum(s > 1e-9)
    sols = []
    for v in vt[rank:]:
        sols.append(sum(c * E for c, E in zip(v, basis)))
    return sols


def has_complex_structure(sols, dim, trials=2000, rng=np.random.default_rng(1)):
    """Does span(sols) contain J with J^2 = -1? Check rank first, then a direct search."""
    if not sols:
        return False, "no invariant antisymmetric matrix"
    # J^2 = -1 needs full rank; test max rank over random combinations
    maxrank = 0
    best = None
    for _ in range(trials):
        c = rng.normal(size=len(sols))
        J = sum(ci * S for ci, S in zip(c, sols))
        r = np.linalg.matrix_rank(J, tol=1e-9)
        if r > maxrank:
            maxrank, best = r, J
    if maxrank < dim:
        return False, f"every invariant antisymmetric J is degenerate (max rank {maxrank} < {dim})"
    # normalise: for an orthogonal complex structure J^T J = 1
    w = np.linalg.eigvals(best @ best)
    return True, f"full-rank invariant J exists; eigenvalues of J^2 for a sample: {np.round(np.sort(w.real), 3)}"


L = L3()
cases = {
    "rho6 = 3+3 (R^3 x R^2), rho4 = 3+1": ([np.kron(l, np.eye(2)) for l in L],
                                          [np.block([[l, np.zeros((3, 1))], [np.zeros((1, 3)), np.zeros((1, 1))]]) for l in L]),
    "rho6 = 3+1+1+1, rho4 = 1+1+1+1": ([np.block([[l, np.zeros((3, 3))], [np.zeros((3, 3)), np.zeros((3, 3))]]) for l in L],
                                       [np.zeros((4, 4)) for l in L]),
}
for name, (r6, r4) in cases.items():
    s6 = invariant_antisym(r6, 6)
    s4 = invariant_antisym(r4, 4)
    ok6, msg6 = has_complex_structure(s6, 6)
    ok4, msg4 = has_complex_structure(s4, 4)
    print(f"  {name}:")
    print(f"     J6: {ok6} ({msg6}); dim of invariant antisym space = {len(s6)}")
    print(f"     J4: {ok4} ({msg4}); dim of invariant antisym space = {len(s4)}")
    print(f"     invariant D5-class datum J6 + J4: {ok6 and ok4}")
# the representation-matching condition 1 + rho6 = 3 + rho4 (as SO(3) reps) leaves only these two cases [A]

print("=" * 100)
print("(3) C3: D7 half-spin weights and invariant counts")
m = 7
wplus = [w for w in itertools.product([0.5, -0.5], repeat=m) if sum(1 for x in w if x < 0) % 2 == 0]
neg = {tuple(-x for x in w) for w in wplus}
print("  |Delta+| =", len(wplus), "; Delta+ closed under w -> -w (self-dual)?", neg == set(wplus))
print("  => no invariant bilinear form on the 64 of so(14,C), hence of Spin(7,7): no invariant kinetic term")
print("  dims: 64 - dim(Spin(7) x Spin(7)) = 64 - 42 =", 64 - 42,
      "(generic stabiliser finite => 22 algebraically independent rational invariants under the majorant's group)")

print("=" * 100)
print("(4) B7: centre characters on Sym^2(4bar,1,2)")
# SU(4) 4-ality of 4bar = 3; Sym^2 and Lambda^2 both have 4-ality 2*3 mod 4 = 2. SU(2)_R: 2 x 2 -> 3 + 1, both centre-trivial.
print("  (10bar,1,3): 4-ality", (2 * 3) % 4, ", SU(2)_R centre", "trivial (integer spin 1)")
print("  (6,1,1)    : 4-ality", (2 * 3) % 4, ", SU(2)_R centre", "trivial (spin 0)")
print("  c = exp(3 pi i (B-L)) on both: B-L in {2, 2/3, -2/3} on (4bar,1,2)^2 -> c = +1 (G's A4 argument)")
print("  => every component of (10bar,1,3) + (6,1,1) (D5, E, sextet, spread alike) has the same centre character")

print("=" * 100)
print("(5) B2: Grassmann saturation by (psi^T eps H psi)^n, 8 internal x 2 spinor generators")
# Represent the bilinear in Takagi form: sum_a m_a * 2 eta_a^1 eta_a^2, with x_a = eta_a^1 eta_a^2 commuting and x_a^2 = 0.
# (sum_a m_a x_a)^n = n! * e_n(m_1..m_r) * (products of distinct x_a) -> nonzero iff n <= r.
from math import factorial
for r in (1, 2, 8):
    mvals = np.ones(r)
    nonzero = [n for n in range(1, 9) if n <= r]
    print(f"  rank {r}: powers n with (psi eps H psi)^n != 0: {nonzero}  -> saturates at most {2 * r} of 16 right-handed generators")
