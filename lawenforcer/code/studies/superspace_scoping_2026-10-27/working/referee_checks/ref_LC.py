"""Referee check of L-C (stabilisers of superspace data) and of the 18:47 paragraph "Why the SM is spinorial data".

C1  Stabilisers in so(6)+so(4) of a vector k in V+, in V-, generic; types identified (compactness, derived algebra,
    centre, simple ideals via the Casimir), and the V+ case mapped to su(4): Sp(2) = stabiliser of the 2-form k.
C2  Stabilisers in so(6) of bivectors with plane magnitudes (a,b,c), and the corresponding su(4) eigenvalue patterns
    (through an explicitly built isomorphism so(6) = su(4) on Lambda^2 C^4).
C3  Scalar harmonics: H_l(R^6) under so(6) and H_l(R^4) under su(2)_L + su(2)_R are irreducible, with Casimirs
    l(l+4) and (l/2)(l/2+1) for both su(2)s; the 10 (Casimir 9, computed on Lambda^3 R^6) and the triplet (0,1) never
    occur. Z2 parity of the (0,1) harmonic.
C4  (10,1,3) + (10bar,1,3) inside Lambda^5 V (x) C: the Majorana breaker is an antisymmetric tensor of V.
C5  Spinor data in the carrier (4,1,2): stabilisers of a product (rank-one) vector, a generic vector, and the
    maximally entangled vector.
"""
import itertools
from collections import defaultdict

import numpy as np

from ref_common import (casimir, centre_dim, commutant_dim, derived_dim, inertia, killing_form, orth_null, say,
                        span_dim, subalgebra, trace_form)

np.set_printoptions(linewidth=150, precision=5, suppress=True)
rng = np.random.default_rng(20271027)


def so_n(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            A = np.zeros((n, n)); A[i, j], A[j, i] = 1.0, -1.0; out.append(A)
    return out


def blockdiag(A, B):
    n, m = A.shape[0], B.shape[0]
    Z = np.zeros((n + m, n + m))
    Z[:n, :n] = A
    Z[n:, n:] = B
    return Z


PS = [blockdiag(A, np.zeros((4, 4))) for A in so_n(6)] + [blockdiag(np.zeros((6, 6)), B) for B in so_n(4)]


def describe(alg, label):
    say("    %-34s dim %2d | trace form %s | derived %2d | centre %d"
        % (label, len(alg), inertia(trace_form(alg)), derived_dim(alg), centre_dim(alg)))


# ------------------------------------------------------------------ C1
say("C1  stabilisers in PS = so(6)+so(4) of a vector k")
kp = np.concatenate([rng.normal(size=6), np.zeros(4)])
km = np.concatenate([np.zeros(6), rng.normal(size=4)])
kg = kp + km
for k, lab in ((kp, "k in V+ (expect so(5)+so(4) = 16)"), (km, "k in V- (expect so(6)+so(3) = 18)"),
               (kg, "generic k (expect so(5)+so(3) = 13)")):
    st = subalgebra(PS, [lambda X, k=k: X @ k])
    describe(st, lab)
    Cs = casimir(st)
    ev = np.round(np.sort(np.linalg.eigvals(Cs).real), 5)
    say("      Casimir spectrum on V:", ev)

# su(4) on Lambda^2 C^4 and the real 6 (same construction as ref_LB, rebuilt here)
def su_n_basis(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            E = np.zeros((n, n), complex); E[i, j], E[j, i] = 1, -1; out.append(E)
            E = np.zeros((n, n), complex); E[i, j], E[j, i] = 1j, 1j; out.append(E)
    for k in range(1, n):
        d = np.zeros(n, complex); d[:k] = 1j; d[k] = -1j * k
        out.append(np.diag(d) / np.sqrt(k * (k + 1)))
    return out


su4 = su_n_basis(4)
L2 = list(itertools.combinations(range(4), 2))


def wedge_action(X):
    M = np.zeros((6, 6), complex)
    for c, (i, j) in enumerate(L2):
        for k in range(4):
            for (a, b), s in (((k, j), X[k, i]), ((i, k), X[k, j])):
                if a == b or s == 0:
                    continue
                if a < b:
                    M[L2.index((a, b)), c] += s
                else:
                    M[L2.index((b, a)), c] -= s
    return M


def perm_sign(p):
    return int(round(np.linalg.det(np.eye(len(p))[list(p)])))


STAR = np.zeros((6, 6))
for c, (i, j) in enumerate(L2):
    k, l = [m for m in range(4) if m not in (i, j)]
    STAR[L2.index((k, l)), c] = perm_sign((i, j, k, l))


def realify(M):
    return np.block([[M.real, -M.imag], [M.imag, M.real]])


SIG = np.block([[STAR, np.zeros((6, 6))], [np.zeros((6, 6)), -STAR]])
EMB = orth_null(SIG - np.eye(12))                          # 12 x 6


def on_V6(X):
    return EMB.T @ realify(wedge_action(X)) @ EMB


IMG = np.array([on_V6(X).ravel() for X in su4]).T          # 36 x 15


def to_su4(B):
    c, *_ = np.linalg.lstsq(IMG, B.ravel(), rcond=None)
    assert np.allclose(IMG @ c, B.ravel(), atol=1e-10)
    return sum(ci * X for ci, X in zip(c, su4))


# the V+ vector k as a complex 2-form Omega on C^4: Sp(2) is its stabiliser in su(4)
kv = EMB @ kp[:6]
w = kv[:6] + 1j * kv[6:]
Om = np.zeros((4, 4), complex)
for c, (i, j) in enumerate(L2):
    Om[i, j], Om[j, i] = w[c], -w[c]
sp_dim = len(subalgebra(su4, [lambda X: (X @ Om + Om @ X.T).real, lambda X: (X @ Om + Om @ X.T).imag]))
say("    k in V+ as a 2-form on C^4: |det Omega| = %.4f (non-degenerate); its stabiliser in su(4): dim %d (sp(2) = 10)"
    % (abs(np.linalg.det(Om)), sp_dim))

# ------------------------------------------------------------------ C2 bivectors
say("\nC2  stabilisers in so(6) of bivectors a e12 + b e34 + c e56 (orthonormal frame of V+), and su(4) eigenvalues")
so6 = so_n(6)


def bivec(a, b, c):
    B = np.zeros((6, 6))
    for (i, j), m in zip(((0, 1), (2, 3), (4, 5)), (a, b, c)):
        B[i, j], B[j, i] = m, -m
    return B


for abc, lab in (((1, 0, 0), "simple (one trajectory's x^p)"), ((1, 0.7, 0), "two unequal planes"),
                 ((1, 1, 0), "two equal planes"), ((1, 1, 0.5), "two equal + one"),
                 ((1, 0.7, 0.3), "generic: three unequal planes"), ((1, 1, 1), "J (three equal planes)"),
                 ((1, -1, 1), "J' (other orientation)")):
    B = bivec(*abc)
    st = subalgebra(so6, [lambda X, B=B: X @ B - B @ X])
    X = to_su4(B)
    ev = np.sort(np.linalg.eigvals(X).imag)
    say("    %-32s %-14s stabiliser dim %d; su(4) element eigenvalues/i %s"
        % (lab, str(abc), len(st), np.round(ev / np.max(np.abs(ev)), 4)))
# a random bivector (generic in so(6)): stabiliser = maximal torus
Br = sum(rng.normal() * A for A in so6)
say("    random bivector: stabiliser dim %d (maximal torus u(1)^3)" % len(subalgebra(so6, [lambda X: X @ Br - Br @ X])))


# ------------------------------------------------------------------ C3 harmonics
def poly_space(n, d):
    mons = [tuple(m) for m in itertools.product(range(d + 1), repeat=n) if sum(m) == d]
    return mons, {m: i for i, m in enumerate(mons)}


def derivation_matrix(A, n, d):
    """matrix of p(x) -> grad p(x) . (A x) on homogeneous degree-d polynomials (monomial basis); A may be complex"""
    mons, idx = poly_space(n, d)
    M = np.zeros((len(mons), len(mons)), dtype=complex if np.iscomplexobj(A) else float)
    for c, m in enumerate(mons):
        for i in range(n):
            if m[i] == 0:
                continue
            for j in range(n):
                if A[i, j] == 0:
                    continue
                new = list(m); new[i] -= 1; new[j] += 1
                M[idx[tuple(new)], c] += m[i] * A[i, j]
    return M


def laplacian_matrix(n, d):
    mons, _ = poly_space(n, d)
    mons2, idx2 = poly_space(n, d - 2)
    L = np.zeros((len(mons2), len(mons)))
    for c, m in enumerate(mons):
        for i in range(n):
            if m[i] >= 2:
                new = list(m); new[i] -= 2
                L[idx2[tuple(new)], c] += m[i] * (m[i] - 1)
    return L


def harmonic_action(gens, n, d):
    if d >= 2:
        H = orth_null(laplacian_matrix(n, d))
    else:
        H = np.eye(len(poly_space(n, d)[0]))
    Hp = np.linalg.pinv(H)
    return H.shape[1], [Hp @ derivation_matrix(A, n, d) @ H for A in gens]


def casimir_values(gens, norm):
    """eigenvalues of -sum_a T_a^2 with T_a orthonormal for the trace form normalised so that the vector rep of so(n)
    gives (n-1) (for so(n) generators e_ij)"""
    C = -sum(T @ T for T in gens) * norm
    return np.unique(np.round(np.linalg.eigvals(C).real, 6))


def root_system(n, cartan, cfun):
    """weight vectors of C^n for a commuting family of real antisymmetric matrices, and the positive root vectors
    E = u v^T - v u^T of so(n, C) (positivity by the generic functional cfun on the weights)."""
    Hmix = sum(c * H for c, H in zip([1.0, np.sqrt(2), np.sqrt(5)][:len(cartan)], cartan))
    ev, U = np.linalg.eig(Hmix)
    weights = [np.array([(np.linalg.pinv(U[:, [k]]) @ H @ U[:, [k]])[0, 0].imag for H in cartan]) for k in range(n)]
    pos = []
    for a in range(n):
        for b in range(a + 1, n):
            w = weights[a] + weights[b]
            if np.linalg.norm(w) < 1e-9:
                continue
            if cfun(w) > 0:
                u, v = U[:, a], U[:, b]
                pos.append(np.outer(u, v) - np.outer(v, u))
    return pos


def highest_weights(n, d, cartan, cfun):
    """highest weight vectors of the harmonic polynomials of degree d on R^n under so(n): their number and weights"""
    if d >= 2:
        H = orth_null(laplacian_matrix(n, d))
    else:
        H = np.eye(len(poly_space(n, d)[0]))
    Hp = np.linalg.pinv(H)
    pos = root_system(n, cartan, cfun)
    raise_ops = [Hp @ derivation_matrix(E, n, d) @ H for E in pos]
    K = orth_null(np.vstack(raise_ops))
    out = []
    for k in range(K.shape[1]):
        x = K[:, k]
        out.append(np.array([((x.conj() @ (Hp @ derivation_matrix(Hc, n, d) @ H) @ x) / (x.conj() @ x)).imag
                             for Hc in cartan]))
    return H.shape[1], len(pos), out


say("\nC3  scalar harmonics")
cart6 = [so6[0], so6[[(i, j) for i in range(6) for j in range(i + 1, 6)].index((2, 3))],
         so6[[(i, j) for i in range(6) for j in range(i + 1, 6)].index((4, 5))]]
for d in range(1, 5):
    dim, acts = harmonic_action(so6, 6, d)
    hd, npos, hws = highest_weights(6, d, cart6, lambda w: w @ np.array([1.0, 0.31, 0.097]))
    say("    S5: degree %d: dim %3d, %d positive roots, highest-weight vectors %d with weights (orthogonal basis) %s;"
        " so(6) Casimir %s, l(l+4) = %d"
        % (d, dim, npos, len(hws), [tuple(np.round(np.abs(h), 4)) for h in hws], casimir_values(acts, 1.0),
           d * (d + 4)))
# the 10: self-dual 3-forms on R^6 = Lambda^3 R^6 (x) C = 10 + 10bar; Casimir in the same normalisation
trip = list(itertools.combinations(range(6), 3))


def lambda3_action(A):
    M = np.zeros((20, 20))
    for c, t in enumerate(trip):
        for pos in range(3):
            i = t[pos]
            for j in range(6):
                if A[j, i] == 0 or j in t:
                    continue
                new = list(t); new[pos] = j
                sgn = perm_sign(np.argsort(new))
                M[trip.index(tuple(sorted(new))), c] += sgn * A[j, i]
    return M


acts3 = [lambda3_action(A) for A in so6]
say("    Lambda^3 R^6 (= 10 + 10bar): so(6) Casimir %s -- not of the form l(l+4)" % casimir_values(acts3, 1.0))
# S3 under su(2)_L + su(2)_R
so4 = so_n(4)
e = {(i, j): A for (i, j), A in zip([(i, j) for i in range(4) for j in range(i + 1, 4)], so4)}
Lg = [0.5 * (e[(0, 1)] + e[(2, 3)]), 0.5 * (e[(0, 2)] - e[(1, 3)]), 0.5 * (e[(0, 3)] + e[(1, 2)])]
Rg = [0.5 * (e[(0, 1)] - e[(2, 3)]), 0.5 * (e[(0, 2)] + e[(1, 3)]), 0.5 * (e[(0, 3)] - e[(1, 2)])]
comm_LR = max(np.linalg.norm(a @ b - b @ a) for a in Lg for b in Rg)
say("    su(2)_L and su(2)_R commute on R^4:", comm_LR < 1e-12)
cart4 = [e[(0, 1)], e[(2, 3)]]
for d in range(1, 7):
    dim, actsL = harmonic_action(Lg, 4, d)
    _, actsR = harmonic_action(Rg, 4, d)
    cL = casimir_values(actsL, 1.0)
    cR = casimir_values(actsR, 1.0)
    _, npos, hws = highest_weights(4, d, cart4, lambda w: w @ np.array([1.0, 0.37]))
    # (j_L, j_R) from the weights (w1, w2) of (e01, e23): j_L = (w1 + w2)/2, j_R = (w1 - w2)/2 in absolute value
    jj = [(abs(h[0] + h[1]) / 2, abs(h[0] - h[1]) / 2) for h in hws]
    say("    S3: degree %d: dim %2d, highest-weight vectors %d, (j_L, j_R) = %s; su(2)_L Casimir %s, su(2)_R Casimir %s;"
        " (d/2)(d/2+1) = %.2f" % (d, dim, len(hws), [tuple(np.round(x, 4)) for x in jj], cL, cR,
                                  (d / 2) * (d / 2 + 1)))
say("    Z2 (x -> -x on both spheres) acts on a bidegree-(l+, l-) harmonic by (-1)^(l+ + l-): the (0,1) bidoublet "
    "harmonic x_- is odd (p(-x) = -p(x)).")

# ------------------------------------------------------------------ C4 the Majorana breaker inside Lambda^5 V
say("\nC4  Lambda^5 of V = R^6 + R^4 (complexified) under so(6) + su(2)_L + su(2)_R")
quint = list(itertools.combinations(range(10), 5))
qidx = {q: i for i, q in enumerate(quint)}


def lambda5_action(A):
    M = np.zeros((252, 252))
    for c, t in enumerate(quint):
        for pos in range(5):
            i = t[pos]
            col = A[:, i]
            for j in np.nonzero(col)[0]:
                if j in t:
                    continue
                new = list(t); new[pos] = j
                sgn = perm_sign(np.argsort(new))
                M[qidx[tuple(sorted(new))], c] += sgn * col[j]
    return M


g6 = [lambda5_action(blockdiag(A, np.zeros((4, 4)))) for A in so6]
gL = [lambda5_action(blockdiag(np.zeros((6, 6)), A)) for A in Lg]
gR = [lambda5_action(blockdiag(np.zeros((6, 6)), A)) for A in Rg]
C6 = -sum(T @ T for T in g6)
CL = -sum(T @ T for T in gL)
CR = -sum(T @ T for T in gR)
# joint eigenspaces: diagonalise a generic combination
Cmix = C6 + np.pi * CL + np.e * CR
vals, vecs = np.linalg.eig(Cmix)
counts = defaultdict(int)
for v in np.round(vals.real, 5):
    counts[v] += 1
labels = []
for v, mult in sorted(counts.items()):
    # recover (c6, cL, cR) on one eigenvector
    i = int(np.argmin(np.abs(vals.real - v)))
    x = vecs[:, i]
    c6 = (x.conj() @ C6 @ x / (x.conj() @ x)).real
    cl = (x.conj() @ CL @ x / (x.conj() @ x)).real
    cr = (x.conj() @ CR @ x / (x.conj() @ x)).real
    labels.append((round(c6, 4), round(cl, 4), round(cr, 4), mult))
for c6, cl, cr, mult in sorted(labels):
    say("    so(6) Casimir %5.2f  su(2)_L %4.2f  su(2)_R %4.2f  multiplicity %3d" % (c6, cl, cr, mult))
say("    (10,1,3) + (10bar,1,3) = so(6) Casimir 9, su(2)_L 0, su(2)_R 2 (j = 1), dimension 60: present above iff a row"
    " (9.00, 0.00, 2.00, 60) appears.")

# ------------------------------------------------------------------ C5 spinor data in the carrier (4,1,2)
say("\nC5  stabilisers in su(4) + su(2)_R of a vector psi in C^4 (x) C^2 (su(2)_L acts trivially on (4,1,2): +3)")
su2 = su_n_basis(2)
gens = [np.kron(X, np.eye(2)) for X in su4] + [np.kron(np.eye(4), X) for X in su2]


def stab_vec(psi):
    return subalgebra(gens, [lambda X: (X @ psi).real, lambda X: (X @ psi).imag])


def has_su3(st):
    """does the stabiliser contain a copy of su(3)? test: derived algebra dimension >= 8 with an 8-dim simple ideal is
    overkill; use dim and the derived-algebra dimension"""
    return len(st), derived_dim(st)


e4 = np.eye(4); f2 = np.eye(2)
prod = np.kron(e4[3], f2[0])
gen = rng.normal(size=8) + 1j * rng.normal(size=8)
ent = (np.kron(e4[0], f2[0]) + np.kron(e4[1], f2[1])) / np.sqrt(2)
for psi, lab in ((prod, "product (rank one, the D5/SM type)"), (gen, "generic (Schmidt rank 2, unequal)"),
                 (ent, "maximally entangled (E type)")):
    st = stab_vec(psi)
    d, dd = has_su3(st)
    say("    %-38s stabiliser dim %2d (+3 for su(2)_L), derived dim %2d" % (lab, d, dd))
# the 4 alone: every non-zero vector has stabiliser su(3)
v = rng.normal(size=4) + 1j * rng.normal(size=4)
st4 = subalgebra(su4, [lambda X: (X @ v).real, lambda X: (X @ v).imag])
say("    a random vector of the 4 alone: stabiliser dim %d, derived %d (su(3) = 8)" % (len(st4), derived_dim(st4)))

# ------------------------------------------------------------------ C6 two supplements
say("\nC6  supplements")
# (a) V-: one trajectory's angular momentum x^p on R^4 is simple, so |SD| = |ASD| and both su(2)s break
Bs = np.zeros((4, 4)); Bs[0, 1], Bs[1, 0] = 1.0, -1.0
Bj = 0.5 * (e[(0, 1)] - e[(2, 3)])                       # anti-self-dual: a J- (T3R direction)
for B, lab in ((Bs, "simple bivector on V- (one trajectory)"), (Bj, "J- (anti-self-dual, the record's T3R)")):
    st = subalgebra(so4, [lambda X, B=B: X @ B - B @ X])
    nL = span_dim([sum(np.sum(X * g) * g for g in Lg) for X in st])
    nR = span_dim([sum(np.sum(X * g) * g for g in Rg) for X in st])
    say("    %-40s stabiliser in so(4): dim %d; su(2)_L part kept: %d of 3, su(2)_R part kept: %d of 3"
        % (lab, len(st), nL, nR))
# (b) operators, not functions: the degree-2 harmonics 20' split under colour into [6]_R (12) + 8; the projector on
#     the 8 is su(3)-invariant (a scalar operator / density matrix) but not so(6)-invariant; its so(6) stabiliser
dim2, acts2 = harmonic_action(so6, 6, 2)
# colour generators acting on V+ in the orthonormal frame used for C2 (any su(3) in so(6) is conjugate; use the
# commutant of a complex structure J0 = e12 + e34 + e56, traceless part)
J0 = bivec(1, 1, 1)
u3 = subalgebra(so6, [lambda X: X @ J0 - J0 @ X])
su3 = [X for X in subalgebra(u3, [lambda X: np.array([np.trace(J0 @ X)])])]
_, acts_c = harmonic_action(su3, 6, 2)
Cc = -sum(T @ T for T in acts_c)
ev, U = np.linalg.eig(Cc)
vals = np.round(ev.real, 6)
uniq = sorted(set(vals))
say("    20' = H_2(R^6) under colour: Casimir values %s with multiplicities %s" % (uniq, [int(np.sum(vals == u)) for u in uniq]))
k8 = [u for u in uniq if int(np.sum(vals == u)) == 8][0]
mask = vals == k8
Uinv = np.linalg.inv(U)
P8 = (U[:, mask] @ Uinv[mask, :]).real                     # spectral projector on the colour octet
say("    P8 is a projector: %s; commutes with colour: %s" % (np.allclose(P8 @ P8, P8, atol=1e-9),
    max(np.linalg.norm(T @ P8 - P8 @ T) for T in acts_c) < 1e-8))
_, acts6 = harmonic_action(so6, 6, 2)


def act_H2(X):
    return sum(np.sum(X * A) / np.sum(A * A) * T6 for A, T6 in zip(so6, acts6))


stP = subalgebra(so6, [lambda X: act_H2(X) @ P8 - P8 @ act_H2(X)])
say("    so(6) stabiliser of the colour-octet projector on 20': dim %d (u(3) = 9): an SU(3)-invariant, non-SO(6)-"
    "invariant scalar OPERATOR / density matrix exists, and it is built from J" % len(stP))
