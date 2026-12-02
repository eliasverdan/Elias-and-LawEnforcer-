"""Lead A, A5: the metric fibre Sym^2 T* with G(h,k) = tr(eta h eta k) - (1/2) tr(eta h) tr(eta k).
Run: py -3.11 a5_fibre.py > out_a5.txt
EXPECTATIONS (written before the first run)
 F1 signature (6,4); so(6,4) has dimension 45; rank 5 (su(4)^3 has dimension 45 too but rank 9: not isomorphic).
 F2 centraliser of the Lorentz image so(3,1) in so(6,4): 0.  Centraliser of the rotation so(3) alone in the maximal
    compact so(6)+so(4): 0.  (In the lead the centraliser of su(2)_grav is 21-dimensional.)
 F3 rotation so(3) on the negative 4-space: 3 + 1; on the positive 6-space: 5 + 1.  So inside so(4) = su(2)+su(2)
    the rotations are the DIAGONAL (equal non-zero projections on both ideals), and they also have a component in
    so(6) (su(4) adjoint = J 1 + 2 + 3, i.e. 4 = spin 3/2).  The two su(2) ideals of so(4) are each a J = 1 triplet
    under rotations, not singlets.
 F4 complexified: the self-dual half S_i = (J_i + i K_i)/2 of the Lorentz image has centraliser of complex dimension
    3 in so(10,C) (the anti-self-dual half only), and so(10,C) decomposes under it as J = 0 (x3), 1 (x9), 2 (x3).
    The lead has J = 0 (x21), 1 (x8).  No match: isomorphism of so(6)+so(4) with su(4)+su(2)+su(2) only.
"""
import numpy as np

eta = np.diag([-1.0, 1, 1, 1])
idx = [(m, n) for m in range(4) for n in range(m, 4)]


def vec(h):
    return np.array([h[m, n] * (1.0 if m == n else np.sqrt(2)) for m, n in idx])


def mat(v):
    h = np.zeros((4, 4))
    for (m, n), x in zip(idx, v):
        h[m, n] = h[n, m] = x if m == n else x / np.sqrt(2)
    return h


E = [mat(e) for e in np.eye(10)]        # orthonormal for S(h,k) = tr(hk)
Gm = np.array([[np.trace(eta @ a @ eta @ b) - 0.5 * np.trace(eta @ a) * np.trace(eta @ b) for b in E] for a in E])
ev = np.linalg.eigvalsh(Gm)
print("F1 eigenvalues of G in an S-orthonormal basis:", np.round(ev, 6), " signature (%d,%d)" % ((ev > 0).sum(), (ev < 0).sum()))


def rho(w):          # delta h = -(w^T h + h w)
    return np.array([vec(-(w.T @ e + e @ w)) for e in E]).T


def gen(m, n):       # Lorentz generator: eta w antisymmetric
    a = np.zeros((4, 4)); a[m, n] = 1; a[n, m] = -1
    return eta @ a   # eta^-1 = eta


J = [rho(gen(2, 3)), rho(gen(3, 1)), rho(gen(1, 2))]
K = [rho(gen(0, 1)), rho(gen(0, 2)), rho(gen(0, 3))]
print("   Lorentz image preserves G:", all(np.allclose(X.T @ Gm + Gm @ X, 0) for X in J + K),
      "; rotations preserve S, boosts do not:", all(np.allclose(X.T + X, 0) for X in J), not any(np.allclose(X.T + X, 0) for X in K))
# so(6,4) = Gm^{-1} A, A antisymmetric
Gi = np.linalg.inv(Gm)
so = []
for a in range(10):
    for b in range(a + 1, 10):
        A = np.zeros((10, 10)); A[a, b] = 1; A[b, a] = -1
        so.append(Gi @ A)
B = np.array([x.ravel() for x in so])
print("   dim so(6,4) =", np.linalg.matrix_rank(B))


def coords(X):
    return np.linalg.lstsq(B.T, X.ravel(), rcond=None)[0]


def cent(basis, els, cplx=False):
    rows = []
    for t in els:
        Mx = np.array([(m @ t - t @ m).ravel() for m in basis]).T
        rows.append(Mx)
    Mx = np.vstack(rows)
    sv = np.linalg.svd(Mx, compute_uv=False)
    return len(basis) - int((sv > 1e-9).sum())


print("F2 centraliser of so(3,1) in so(6,4): dim", cent(so, J + K))
comp = [x for x in [Gi @ A for A in []]]
# maximal compact: elements of so(6,4) antisymmetric w.r.t. S  <=> commute with the involution Gm
Mx = np.array([(x + x.T).ravel() for x in so]).T
_, sv, vh = np.linalg.svd(Mx)
kc = vh[(sv > 1e-9).sum():]
kb = [sum(c * x for c, x in zip(row, so)) for row in kc]
print("   maximal compact (S-antisymmetric part): dim", len(kb), "; centraliser of rotations in it: dim", cent(kb, J),
      "; of rotations in so(6,4):", cent(so, J))
w, U = np.linalg.eigh(Gm)
Nn, Pp = U[:, w < 0], U[:, w > 0]
for nm, W in (("negative 4-space", Nn), ("positive 6-space", Pp)):
    C = -sum(W.T @ X @ X @ W for X in J)
    e = np.round(np.linalg.eigvalsh(C), 6)
    print("F3 rotation Casimir j(j+1) on the %s: %s" % (nm, {float(v): int((e == v).sum()) for v in sorted(set(e))}))
# so(4) on the negative space: self-dual / anti-self-dual split of Lambda^2 N
Jn = [Nn.T @ X @ Nn for X in J]
eps = np.zeros((4, 4, 4, 4))
import itertools
for p in itertools.permutations(range(4)):
    sgn = np.linalg.det(np.eye(4)[list(p)])
    eps[p] = sgn
for X in Jn[:1]:
    dual = 0.5 * np.einsum("abcd,cd->ab", eps, X)
    sd, asd = (X + dual) / 2, (X - dual) / 2
    print("   J_1 restricted to the negative space: antisymmetric %s; |self-dual part|^2 = %.4f, |anti-self-dual part|^2 = %.4f"
          % (np.allclose(X, -X.T), (sd ** 2).sum(), (asd ** 2).sum()))
# so(4) ideals under rotations
so4 = []
for a in range(4):
    for b in range(a + 1, 4):
        A = np.zeros((4, 4)); A[a, b] = 1; A[b, a] = -1; so4.append(A)
sdb, asdb = [], []
for A in so4[:3]:
    d = 0.5 * np.einsum("abcd,cd->ab", eps, A)
    sdb.append(A + d); asdb.append(A - d)
for nm, bas in (("self-dual su(2) of so(4)", sdb), ("anti-self-dual su(2) of so(4)", asdb)):
    Bm = np.array([x.ravel() for x in bas])
    C = np.zeros((3, 3))
    for X in Jn:
        ad = np.array([np.linalg.lstsq(Bm.T, (X @ m - m @ X).ravel(), rcond=None)[0] for m in bas]).T
        C -= ad @ ad
    e = np.round(np.linalg.eigvalsh((C + C.T) / 2), 6)
    print("   rotation Casimir j(j+1) on the %s: %s" % (nm, sorted(set(float(v) for v in e))))
Jp = [Pp.T @ X @ Pp for X in J]
so6 = []
for a in range(6):
    for b in range(a + 1, 6):
        A = np.zeros((6, 6)); A[a, b] = 1; A[b, a] = -1; so6.append(A)
Bm = np.array([x.ravel() for x in so6])
C = np.zeros((15, 15))
for X in Jp:
    ad = np.array([np.linalg.lstsq(Bm.T, (X @ m - m @ X).ravel(), rcond=None)[0] for m in so6]).T
    C -= ad @ ad
e = np.round(np.linalg.eigvalsh((C + C.T) / 2), 6)
print("   rotation Casimir j(j+1) on so(6) = su(4): %s" % {float(v): int((e == v).sum()) for v in sorted(set(e))})
# complexified: self-dual half
Sd = [(j + 1j * k) / 2 for j, k in zip(J, K)]
Ad = [(j - 1j * k) / 2 for j, k in zip(J, K)]
print("F4 self-dual half closes as su(2): %s ; commutes with the anti-self-dual half: %s" % (
    np.allclose(Sd[0] @ Sd[1] - Sd[1] @ Sd[0], Sd[2]) or np.allclose(Sd[0] @ Sd[1] - Sd[1] @ Sd[0], -Sd[2]),
    all(np.allclose(a @ b, b @ a) for a in Sd for b in Ad)))
soc = [x.astype(complex) for x in so]
print("   centraliser of the self-dual half in so(10,C): complex dim", cent(soc, Sd))
Bc = np.array([x.ravel() for x in soc])
C = np.zeros((45, 45), dtype=complex)
for X in Sd:
    ad = np.array([np.linalg.lstsq(Bc.T, (X @ m - m @ X).ravel(), rcond=None)[0] for m in soc]).T
    C -= ad @ ad
e = np.round(np.linalg.eigvals(C).real, 5)
out = {}
for v in e:
    Jv = round((-1 + np.sqrt(1 + 4 * v)), 4) / 2
    out[Jv] = out.get(Jv, 0) + 1
print("   so(10,C) under the self-dual half {J: (states, multiplets)}:", {float(k): (n, n / (2 * k + 1)) for k, n in sorted(out.items())})
print("   lead (out_a1): {0: (21, 21), 1: (24, 8)}")
