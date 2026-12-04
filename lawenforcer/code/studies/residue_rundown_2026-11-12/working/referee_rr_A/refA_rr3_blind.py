# Referee A, independent check of the two facts behind RR3's "b1 untwisted is BLIND" (numpy only; own construction,
# nothing imported from rr3/).
# Model (O14's M3 seen from U(2)): G = SO(13) on R^13 = (R^5 (x) R^2) + R^3. Basis: e[a,i] -> index 2a+i... here
# index(a, i) = 5*i + a (a = 0..4 the SO(5) vector index, i = 0, 1 the copy), r_k -> 10 + k (k = 0, 1, 2).
# M3's vacuum: the extension so(6) -> so(13), 13 = 6 + 6 + 1, where the sixth direction of copy i is r_i (i = 0, 1)
# and r_2 is the so(6) singlet. u(3) in so(6) is the stabiliser of the complex structure pairing (0,1), (2,3), (4,5)
# of R^6; u(2) in so(5) is its subalgebra fixing directions 4 and 5.
# Fact 1: g = exp(theta E), E the rotation of e[4,0] (a fifth-direction singlet) with r_2, commutes with rho(u(2)).
# Fact 2: the stabiliser of g.(vacuum) in toy Pati-Salam = so(3)_R (rotations of r_0, r_1, r_2) + u(1)_X (rotation of
#         the two copies) is trivial for theta != 0, and one-dimensional at theta = 0.
import numpy as np


def E(n, i, j):
    M = np.zeros((n, n)); M[i, j] = 1.0; M[j, i] = -1.0
    return M


def expm_skew(A):
    w, v = np.linalg.eig(A)
    return (v @ np.diag(np.exp(w)) @ np.linalg.inv(v)).real


# so(6) basis and the complex structure J6
J6 = E(6, 0, 1) + E(6, 2, 3) + E(6, 4, 5)
so6 = [E(6, i, j) for i in range(6) for j in range(i + 1, 6)]


def null_space(A, tol=1e-10):
    u, s, vt = np.linalg.svd(A)
    return vt[np.sum(s > tol):]


# u(3) = {X in so(6): [X, J6] = 0}
A = np.array([(X @ J6 - J6 @ X).ravel() for X in so6]).T
ns = null_space(A)
u3 = [sum(c * X for c, X in zip(v, so6)) for v in ns]
print("dim u(3) in so(6):", len(u3), "(claim 9)")
# u(2) = elements of u(3) annihilating directions 4 and 5
A = np.array([np.concatenate([X[:, 4], X[:, 5]]) for X in u3]).T
ns = null_space(A)
u2 = [sum(c * X for c, X in zip(v, u3)) for v in ns]
print("dim u(2) (fixing directions 4, 5):", len(u2), "(claim 4)")


def idx(a, i):
    return 5 * i + a


def embed6(X, slots):
    """a 6 x 6 matrix acting on the six basis vectors of R^13 listed in slots."""
    M = np.zeros((13, 13))
    for p in range(6):
        for q in range(6):
            M[slots[p], slots[q]] = X[p, q]
    return M


slots = [[idx(a, i) for a in range(5)] + [10 + i] for i in (0, 1)]


def rho_tilde(X):  # the extension on u(3) (and on all of so(6))
    return embed6(X, slots[0]) + embed6(X, slots[1])


Lam = [rho_tilde(X) for X in u3]          # the vacuum: a Lie homomorphism u(3) -> so(13)
rho_u2 = [rho_tilde(X) for X in u2]       # = rho restricted to u(2) (acts on a = 0..3 of both copies only)
# homomorphism check
err = 0.0
for X in u3:
    for Y in u3:
        err = max(err, np.linalg.norm(rho_tilde(X @ Y - Y @ X) - (rho_tilde(X) @ rho_tilde(Y) - rho_tilde(Y) @ rho_tilde(X))))
print("homomorphism defect of the extension on u(3):", f"{err:.1e}")
# rho(u(2)) touches neither the fifth directions nor R^3
touch = max(np.abs(M[[idx(4, 0), idx(4, 1), 10, 11, 12], :]).max() for M in rho_u2)
print("rho(u(2)) on the five singlet directions (e[4,0], e[4,1], r_0, r_1, r_2): max entry", f"{touch:.1e}")

so13 = [E(13, i, j) for i in range(13) for j in range(i + 1, 13)]


def centraliser_dim(mats, within):
    A = np.array([np.concatenate([(B @ M - M @ B).ravel() for M in mats]) for B in within]).T
    return len(within) - np.linalg.matrix_rank(A, tol=1e-9)


print("dim H = centraliser of rho(u(2)) in so(13):", centraliser_dim(rho_u2, so13), "(RR3: 14 = u(2) + so(5))")
print("unbroken part of H at the vacuum = centraliser of Lambda(u(3)) in so(13):", centraliser_dim(Lam, so13),
      "(RR3: 4)")
so6_img = [rho_tilde(X) for X in so6]
print("centraliser of the full so(6) image (M3's own unbroken algebra, in so(13)):", centraliser_dim(so6_img, so13))

# toy Pati-Salam: so(3)_R on (r_0, r_1, r_2) and u(1)_X rotating the two copies
toy = [E(13, 10, 11), E(13, 10, 12), E(13, 11, 12)]
X_gen = sum(E(13, idx(a, 0), idx(a, 1)) for a in range(5))
toy.append(X_gen)
print("toy PS commutes with rho(u(2)):", max(np.linalg.norm(t @ M - M @ t) for t in toy for M in rho_u2) < 1e-12)

Erot = E(13, idx(4, 0), 12)   # fifth-direction singlet of copy 0 with r_2
print("Fact 1: |[E, rho(u(2))]| max =", f"{max(np.linalg.norm(Erot @ M - M @ Erot) for M in rho_u2):.1e}",
      "(E lies in H);  E in M3's H = span(toy)? ",
      np.linalg.matrix_rank(np.array([t.ravel() for t in toy] + [Erot.ravel()])) == 4)
for th in (0.0, 0.3, np.pi / 4, np.pi / 2, 1.0, 2.0):
    g = expm_skew(th * Erot)
    assert np.allclose(g @ g.T, np.eye(13), atol=1e-10)
    Lg = [g @ M @ g.T for M in Lam]
    # still a homomorphism restricting to rho on u(2) (flat invariant connection)
    restr = max(np.linalg.norm(g @ M @ g.T - M) for M in rho_u2)
    hom = 0.0
    for a, X in enumerate(u3):
        for b, Y in enumerate(u3):
            C = X @ Y - Y @ X
            hom = max(hom, np.linalg.norm(g @ rho_tilde(C) @ g.T - (Lg[a] @ Lg[b] - Lg[b] @ Lg[a])))
    st = centraliser_dim(Lg, toy)
    stH = centraliser_dim(Lg, so13)
    print(f"theta = {th:.4f}: restriction to u(2) moved by {restr:.1e}; homomorphism defect {hom:.1e}; "
          f"stabiliser in toy PS: {st}; unbroken in so(13) (= in H): {stH}")
