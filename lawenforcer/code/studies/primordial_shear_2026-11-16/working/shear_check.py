"""Scoping PSH: what does a primordial (Kasner-type) shear determine on the DeWitt fibre? See ../NOTE.md.

V = symmetric 4x4 tensors, g = diag(-1,1,1,1), u = e_0, DeWitt form at lambda = -1/2:
G(h,k) = tr(g^-1 h g^-1 k) - (1/2) tr(g^-1 h) tr(g^-1 k).
"""
import itertools
import numpy as np

rng = np.random.default_rng(2026111603)
g = np.diag([-1., 1, 1, 1])
gi = np.linalg.inv(g)
LAM = -0.5


def G(h, k):
    return np.trace(gi @ h @ gi @ k) + LAM * np.trace(gi @ h) * np.trace(gi @ k)


def sym(i, j):
    m = np.zeros((4, 4)); m[i, j] += 1; m[j, i] += 1
    return m


uu = np.zeros((4, 4)); uu[0, 0] = 1
ghat = g / 2
lhat = (g + 4 * uu) / np.sqrt(12)
h0 = [sym(0, i) / np.sqrt(2) for i in (1, 2, 3)]                 # h_01, h_02, h_03
bplus = np.diag([0, -1., -1, 2]) / np.sqrt(6)                      # axisymmetric shear about axis 3
bminus = np.diag([0, 1., -1, 0]) / np.sqrt(2)
s23, s31, s12 = (sym(2, 3) / np.sqrt(2), sym(3, 1) / np.sqrt(2), sym(1, 2) / np.sqrt(2))
BASIS = [ghat, h0[0], h0[1], h0[2], lhat, bplus, bminus, s23, s31, s12]
NAMES = ["ghat", "h01", "h02", "h03", "lhat", "b+", "b-", "s23", "s31", "s12"]
Gram = np.array([[G(a, b) for b in BASIS] for a in BASIS])
print("1. Basis: Gram matrix is diag(-1,-1,-1,-1,+1 x 6):",
      np.allclose(Gram, np.diag([-1] * 4 + [1] * 6)))
THETA = np.diag([-1.] * 4 + [1.] * 6)          # observer's majorant theta_u in this basis
Gm = Gram


def rep(R4):
    """Action of a 4x4 Lorentz/rotation matrix on V in BASIS coordinates: h -> R^-T h R^-1."""
    Ri = np.linalg.inv(R4)
    M = np.zeros((10, 10))
    for j, b in enumerate(BASIS):
        img = Ri.T @ b @ Ri
        M[:, j] = [G(a, img) * Gm[i, i] for i, a in enumerate(BASIS)]
    return M


def rot(axis, phi):
    R = np.eye(4)
    i, j = [(2, 3), (3, 1), (1, 2)][axis]
    R[i, i] = R[j, j] = np.cos(phi); R[i, j] = -np.sin(phi); R[j, i] = np.sin(phi)
    return R


def Jmat(pairs):
    """pairs: list of (a, b, eps): J a = eps b, J b = -eps a."""
    J = np.zeros((10, 10))
    for a, b, e in pairs:
        ia, ib = NAMES.index(a), NAMES.index(b)
        J[ib, ia] = e; J[ia, ib] = -e
    return J


def ok(J):
    return (np.allclose(J @ J, -np.eye(10)) and np.allclose(J.T @ Gm @ J, Gm) and np.allclose(J @ THETA, THETA @ J))


print()
print("2. Axisymmetric datum: axis n = e_3, shear b+ about it. Rotations about n have charges")
R3 = rep(rot(2, 0.37))
gen = (rep(rot(2, 1e-6)) - np.eye(10)) / 1e-6
ch = np.round(np.sort(np.abs(np.linalg.eigvals(gen).imag)), 3)
print("   |charge| spectrum on V:", ch, " -> 0 on {ghat,h03,lhat,b+}, 1 on {h01,h02},{s31,s23}, 2 on {b-,s12}")
PAIRING = [("ghat", "h03"), ("h01", "h02"), ("lhat", "b+"), ("s31", "s23"), ("b-", "s12")]
Js = {}
for eps in itertools.product((1, -1), repeat=5):
    J = Jmat([(a, b, e) for (a, b), e in zip(PAIRING, eps)])
    assert ok(J) and np.allclose(R3 @ J, J @ R3)
    Js[eps] = J
print(f"   {len(Js)} complex structures: orthogonal, commuting with theta_u and with every rotation about n.")

# completeness: dimension of the space of theta-commuting, G-antisymmetric maps commuting with the rotation generator
basis_maps = []
for i in range(10):
    for j in range(i + 1, 10):
        if THETA[i, i] == THETA[j, j]:
            A = np.zeros((10, 10)); A[i, j] = 1; A[j, i] = -1
            basis_maps.append(A)
C = np.array([(gen @ A - A @ gen).ravel() for A in basis_maps])
null = len(basis_maps) - np.linalg.matrix_rank(C, tol=1e-4)
print(f"   Rotation-invariant generators of so(6)+so(4): dimension {null} (one so(2) for each of the five 2-planes).")
print("   An invariant J preserves each plane and is a quarter turn on it, so the 32 sign choices are all of them [A].")

print()
print("3. Classes. J_4 class = eps(ghat,h03)*eps(h01,h02); J_6 class = eps(lhat,b+)*eps(s31,s23)*eps(b-,s12).")
classes = {}
for eps in Js:
    key = (eps[0] * eps[1], eps[2] * eps[3] * eps[4])
    classes.setdefault(key, []).append(eps)
for key, v in sorted(classes.items()):
    print(f"   class (J4, J6) = {key}: {len(v)} structures")
# check the class labels are conjugation invariants: Pfaffian-type sign via det of (J restricted) in oriented basis
def pf_sign(J, idx):
    sub = J[np.ix_(idx, idx)]
    n = len(idx)
    # sign of Pfaffian via eigen-decomposition free formula for small n: use recursive Pfaffian
    def pf(M):
        m = M.shape[0]
        if m == 0:
            return 1.0
        tot = 0.0
        for j in range(1, m):
            keep = [k for k in range(m) if k not in (0, j)]
            tot += (-1) ** (j - 1) * M[0, j] * pf(M[np.ix_(keep, keep)])
        return tot
    return int(np.sign(pf(sub)))
agree = all((pf_sign(J, [0, 1, 2, 3]), pf_sign(J, [4, 5, 6, 7, 8, 9])) ==
            (pf_sign(Js[classes[k][0]], [0, 1, 2, 3]), pf_sign(Js[classes[k][0]], [4, 5, 6, 7, 8, 9]))
            for k in classes for J in (Js[e] for e in classes[k]))
print("   Pfaffian signs on V_- and V_+ are constant on each class:", agree)

print()
print("4. Residual symmetries of the datum (axis without arrow, axisymmetric shear):")
Rpi = rep(rot(0, np.pi))            # rotation by pi about axis 1: n -> -n
P = rep(np.diag([1., -1, 1, 1]))    # reflection x1 -> -x1 (a parity): keeps n and b+
orb_rot, orb_par = set(), set()
def key_of(J):
    for e, K in Js.items():
        if np.allclose(J, K):
            return e
    return None
same_class_rot = all((lambda e2: e2 is not None and (e2[0] * e2[1], e2[2] * e2[3] * e2[4]) ==
                      (e[0] * e[1], e[2] * e[3] * e[4]))(key_of(Rpi @ J @ np.linalg.inv(Rpi))) for e, J in Js.items())
flip_par = all((lambda e2: e2 is not None and (e2[0] * e2[1]) == -(e[0] * e[1]))
               (key_of(P @ J @ np.linalg.inv(P))) for e, J in Js.items())
print("   n -> -n (rotation by pi about a perpendicular axis) maps the list to itself and keeps both classes:", same_class_rot)
print("   a spatial reflection maps the list to itself and flips the J4 class (left <-> right):", flip_par)
per = {}
for e, J in Js.items():
    cls = (e[0] * e[1], e[2] * e[3] * e[4])
    rep_e = min(e, key_of(Rpi @ J @ np.linalg.inv(Rpi)))
    per.setdefault(cls, set()).add(rep_e)
print("   structures per class up to n -> -n:", {k: len(v) for k, v in sorted(per.items())})
fixed_sigma = {k: len([e for e in v if e[2] == 1]) for k, v in sorted(per.items())}
print("   of which with J lhat = +b+ (the sign of the shear given):", fixed_sigma)

print()
print("5. Is the rotation about n unbroken by the vacuum that J defines? Its charge on the pure spinor is")
print("   q = (1/2) * sum over the five J-planes of (eps * |charge|) = (eps(h01,h02) + eps(s31,s23) + 2 eps(b-,s12)) / 2.")
vals = {}
for e in Js:
    q = (e[1] * 1 + e[3] * 1 + e[4] * 2) / 2
    vals[q] = vals.get(q, 0) + 1
print("   values of q over the 32 structures:", dict(sorted(vals.items())))
print("   q = 0 means the rotation about n, combined with no gauge rotation, leaves the vacuum invariant.")

print()
print("6. A single shear as a vector of V_+: its stabiliser in so(6) has dimension",
      sum(1 for A in basis_maps if THETA[np.nonzero(A)[0][0], np.nonzero(A)[0][0]] == 1
          and np.allclose(A @ np.eye(10)[:, NAMES.index('b+')], 0)), "(so(5); su(3)+u(1) would be 9).")
