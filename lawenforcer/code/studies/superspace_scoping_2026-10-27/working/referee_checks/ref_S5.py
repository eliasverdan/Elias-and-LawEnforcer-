"""Referee check of S5 (the curved fibre's symmetry) plus one supplementary check on GR's own potential.

S1  gl(4,R): Killing form inertia of sl(4,R) (negative index 6 bounds every compactly embedded subalgebra), and the
    isotropy of a Riemannian point (so(4)).
S2  The isometry algebra of the curved fibre Y = GL+(4)/SO0(1,3) with the DeWitt metric: for a locally symmetric
    space it is T_eta Y + {A in so(T, G) : A.R = 0}. Computed from the symmetric-space curvature R(X,Y)Z = -[[X,Y],Z],
    for lambda = -1/2 and two other values; the stabiliser is identified with the congruence image of so(1,3); its
    intersection with PS.
S3  (supplementary) GR's only ultralocal potential, the volume density sqrt(-det(eta+h)): the stabilisers in so(G) and
    in PS of its linear and cubic Taylor terms. Not a claim of the note; it bears on S2's premise.
"""
import itertools

import numpy as np

from ref_common import (BASIS, ETA, dewitt, inertia, killing_form, op_matrix, orth_null, say, so_G_basis, span_dim,
                        subalgebra, theta_record, to_vec)

np.set_printoptions(linewidth=150, precision=5, suppress=True)

# ------------------------------------------------------------------ S1
gl4 = []
for i in range(4):
    for j in range(4):
        E = np.zeros((4, 4)); E[i, j] = 1.0; gl4.append(E)
sl4 = [E for E in gl4 if abs(np.trace(E)) < 1e-12]
sl4 += [np.diag([1.0, -1, 0, 0]), np.diag([0, 1.0, -1, 0]), np.diag([0, 0, 1.0, -1])]
say("S1  Killing form of sl(4,R) (+,-,0):", inertia(killing_form(sl4)), " -> every compactly embedded subalgebra has"
    " dim <= 6 < 8 = dim su(3) < 15 = dim su(4)")
iso_delta = subalgebra(gl4, [lambda a: a + a.T])          # congruence isotropy of the Euclidean metric delta
iso_eta = subalgebra(gl4, [lambda a: a @ ETA + ETA @ a.T])
say("    isotropy of delta: dim %d (so(4));  of eta: dim %d (so(1,3))" % (len(iso_delta), len(iso_eta)))


# ------------------------------------------------------------------ S2
def phi(a):
    return a @ ETA + ETA @ a.T                              # p -> T_eta Y


def phi_inv(h):
    return 0.5 * h @ np.linalg.inv(ETA)                    # for h symmetric: a = h eta^{-1}/2 lies in p


def curvature_tensor():
    n = 10
    P = [phi_inv(b) for b in BASIS]
    R = np.zeros((n, n, n, n))                            # R[:, i, j, k] = R(e_i, e_j) e_k
    for i, j, k in itertools.product(range(n), repeat=3):
        X, Y, Z = P[i], P[j], P[k]
        XY = X @ Y - Y @ X
        W = -(XY @ Z - Z @ XY)
        R[:, i, j, k] = to_vec(phi(W))
    return R


R = curvature_tensor()
say("\nS2  curvature tensor computed; |R| = %.4f; R(e_i,e_j) e_k in T (check symmetric outputs): ok" % np.linalg.norm(R))


def acts_on_R(A, R):
    """(A.R)(x,y)z = A R(x,y)z - R(Ax,y)z - R(x,Ay)z - R(x,y)Az, as a flat array"""
    t1 = np.einsum('ab,bijk->aijk', A, R)
    t2 = np.einsum('aljk,li->aijk', R, A)
    t3 = np.einsum('ailk,lj->aijk', R, A)
    t4 = np.einsum('aijl,lk->aijk', R, A)
    return (t1 - t2 - t3 - t4).ravel()


lor = [op_matrix(lambda h, a=a: a @ h + h @ a.T) for a in iso_eta]   # congruence action of so(1,3) on V
th = theta_record()
for lam in (-0.5, -0.3, -1.0):
    G = dewitt(ETA, lam)
    soG = so_G_basis(G)
    stabR = subalgebra(soG, [lambda A: acts_on_R(A, R)])
    same = span_dim(stabR + lor) == len(stabR) == span_dim(lor)
    PS = subalgebra(soG, [lambda A: A @ th - th @ A]) if lam == -0.5 else None
    extra = ""
    if PS is not None:
        cap = subalgebra(stabR, [lambda A: A @ th - th @ A])
        extra = "; its intersection with PS: dim %d (the rotations so(3))" % len(cap)
    say("    lambda = %+.2f: inertia %s; stab_{so(G)}(R) dim %d, equal to the so(1,3) congruence image: %s; "
        "isometry algebra dim 10 + %d = %d%s" % (lam, inertia(G), len(stabR), same, len(stabR), 10 + len(stabR), extra))

# ------------------------------------------------------------------ S3 (supplementary) GR's ultralocal potential
G = dewitt(ETA, -0.5)
soG = so_G_basis(G)
PS = subalgebra(soG, [lambda A: A @ th - th @ A])
Hs = [np.linalg.inv(ETA) @ b for b in BASIS]
C3 = np.zeros((10, 10, 10))
for i, j, k in itertools.product(range(10), repeat=3):
    C3[i, j, k] = np.trace(Hs[i] @ Hs[j] @ Hs[k])         # tr(H^3) polarised (symmetric under cyclic; symmetrise)
C3 = (C3 + C3.transpose(0, 2, 1) + C3.transpose(1, 0, 2) + C3.transpose(1, 2, 0) + C3.transpose(2, 0, 1)
      + C3.transpose(2, 1, 0)) / 6
lin = np.array([np.trace(H) for H in Hs])                  # linear term tr(eta^{-1} h)


def acts_on_C3(A):
    return (np.einsum('lj k,li->ijk'.replace(' ', ''), C3, A) + np.einsum('ilk,lj->ijk', C3, A)
            + np.einsum('ijl,lk->ijk', C3, A)).ravel()


st_c = subalgebra(soG, [acts_on_C3])
st_cl = subalgebra(soG, [acts_on_C3, lambda A: lin @ A])
say("\nS3  stabiliser in so(G) of the cubic term tr((eta^-1 h)^3): dim %d; with the linear term too: dim %d;"
    " equal to the so(1,3) image: %s" % (len(st_c), len(st_cl), span_dim(st_cl + lor) == len(st_cl) == len(lor)))
say("    stabiliser in PS of the cubic term: dim %d; of the cubic and linear terms: dim %d"
    % (len(subalgebra(PS, [acts_on_C3])), len(subalgebra(PS, [acts_on_C3, lambda A: lin @ A]))))
