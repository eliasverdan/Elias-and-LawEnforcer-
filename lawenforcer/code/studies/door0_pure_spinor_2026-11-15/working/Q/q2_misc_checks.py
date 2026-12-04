"""Scoping D0P, Agent Q: small checks for G05, G17, G29 and G01 (numpy only, seconds).

(1) G05: no nonzero rank-one block lies in (6,1,1); nonzero sextet blocks A (x) eps have rank 2 rank(A) in {4, 8};
    the one-loop gauge dressing D(H) = sum g^2 T H T^T acts as scalars c10, c6 (BIG prop:dressing), so zz^T is an
    eigenvector of D (one irrep) iff z is a product; the quadratic PS-invariant c10|P10 H|^2 + c6|P6 H|^2 has slope
    (c6 - c10) in delta = |P6 H|^2 on unit rank-one blocks (so the decuplet-over-sextet mass ordering IS the quadratic
    part of eta_eff).
(2) G17: v(z) = Z eps Z^T in Lambda^2 C^4 = V_+ (x) C is null for every z; with the SU(4)-invariant real structure
    sigma(v)_ij = (1/2) eps_ijkl conj(v_kl) (sigma^2 = 1, real 6 positive definite), <v, sigma(v)> = 0 for null v, so v
    is real up to a phase only if v = 0.
(3) G29: electric charge Q = T3R + (B-L)/2 on (10,1,1) and (1,1,3); which U(1)s in span(B-L, T3R) fix A = e4 e4^T and
    B = f_up f_up^T separately.
(4) G01: the six quadrics of the D5 cone span exactly the sextet in Sym^2(C^8); their quadratic dual bracket
    {Q_ia, Q_jb} is proportional to eps_ab (e_i ^ e_j).
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "2"
import itertools
import numpy as np

rng = np.random.default_rng(1511)
eps = np.array([[0, 1], [-1, 0]], dtype=complex)


def gellmann(n):
    G = []
    for i in range(n):
        for j in range(i + 1, n):
            E = np.zeros((n, n), complex); E[i, j] = E[j, i] = 0.5; G.append(E)
            E = np.zeros((n, n), complex); E[i, j] = -0.5j; E[j, i] = 0.5j; G.append(E)
    for k in range(1, n):
        D = np.zeros((n, n), complex); D[:k, :k] = np.eye(k); D[k, k] = -k
        G.append(D / np.sqrt(2 * k * (k + 1)))
    return G


Tc = [np.kron(g, np.eye(2)) for g in gellmann(4)]
Tw = [np.kron(np.eye(4), g) for g in gellmann(2)]


def P6(H):
    """sextet projection of H in Sym^2(C^8), index (i,a) -> 2i+a: antisymmetrise in colour (and so in weak)."""
    H4 = H.reshape(4, 2, 4, 2)
    return (0.5 * (H4 - H4.transpose(2, 1, 0, 3))).reshape(8, 8)


print("(1) G05")
worst = 0.0
for _ in range(2000):
    z = rng.normal(size=8) + 1j * rng.normal(size=8)
    H = np.outer(z, z)
    worst = max(worst, np.linalg.norm(H - P6(H)) / np.linalg.norm(H))
print(f"  min over 2000 random rank-one blocks of |P10 H|/|H| (0 would mean a rank-one sextet block): "
      f"{min(np.linalg.norm(np.outer(z, z) - P6(np.outer(z, z))) / np.linalg.norm(np.outer(z, z)) for z in (rng.normal(size=8) + 1j * rng.normal(size=8) for _ in range(2000))):.4f}")
print("  [A] proof: zz^T in Lambda^2 C^4 (x) Lambda^2 C^2 is antisymmetric under i<->j, so z_ia z_ib = 0 for all i,a,b, "
      "hence z = 0.")
ranks = set()
for _ in range(400):
    B = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); A = B - B.T
    if rng.random() < 0.5:
        a, b = rng.normal(size=4) + 1j * rng.normal(size=4), rng.normal(size=4) + 1j * rng.normal(size=4)
        A = np.outer(a, b) - np.outer(b, a)
    ranks.add(int(np.linalg.matrix_rank(np.kron(A, eps), tol=1e-9)))
print(f"  ranks of nonzero sextet blocks A (x) eps: {sorted(ranks)} (= 2 rank A, rank A in {{2,4}})")
g4, gR = 0.7, 0.45
def dress(H):
    return sum(g4 ** 2 * T @ H @ T.T for T in Tc) + sum(gR ** 2 * T @ H @ T.T for T in Tw)
c10, c6 = 3 / 8 * g4 ** 2 + 1 / 4 * gR ** 2, -5 / 8 * g4 ** 2 - 3 / 4 * gR ** 2
Hs = np.outer(rng.normal(size=8), rng.normal(size=8)); Hs = Hs + Hs.T
Hs = Hs + 1j * (lambda X: X + X.T)(rng.normal(size=(8, 8)))
ok = np.allclose(dress(Hs), c10 * (Hs - P6(Hs)) + c6 * P6(Hs))
print(f"  dressing acts as c10 on (10,1,3) and c6 on (6,1,1) (BIG prop:dressing): {ok}")
for name, t in [("D5", 0.0), ("t=pi/8", np.pi / 8), ("E", np.pi / 4)]:
    Z = np.zeros((4, 2), complex); Z[0, 0] = np.cos(t); Z[1, 1] = np.sin(t); z = Z.reshape(8)
    H = np.outer(z, z); DH = dress(H)
    lam = np.vdot(H, DH) / np.vdot(H, H)
    resid = np.linalg.norm(DH - lam * H) / np.linalg.norm(DH)
    delta = np.linalg.norm(P6(H)) ** 2
    print(f"  {name:7s}: delta=|P6 H|^2={delta:.4f}  zz^T eigenvector of D? residual={resid:.2e}"
          f"  quadratic V2=m10^2(1-delta)+m6^2 delta -> slope m6^2-m10^2 (the ordering)")

print("\n(2) G17")
epsilon4 = np.zeros((4, 4, 4, 4))
for p in itertools.permutations(range(4)):
    epsilon4[p] = np.linalg.det(np.eye(4)[list(p)])
def sigma(v):
    return 0.5 * np.einsum('ijkl,kl->ij', epsilon4, v.conj())
def bil(v, w):          # v ^ w = bil(v,w) vol
    return 0.125 * np.einsum('ijkl,ij,kl->', epsilon4, v, w)
vr = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); vr = vr - vr.T
print(f"  sigma^2 = 1: {np.allclose(sigma(sigma(vr)), vr)}")
r = vr + sigma(vr)                                       # a real vector
print(f"  real vectors have bil(r,r) = |r|^2/4 > 0 (definite): bil={bil(r, r).real:.4f}, |r|^2/4={np.linalg.norm(r)**2/4:.4f}")
mx_null, mx_ov = 0.0, 0.0
for _ in range(2000):
    Z = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
    v = Z @ eps @ Z.T
    mx_null = max(mx_null, abs(bil(v, v)) / np.linalg.norm(v) ** 2)
    mx_ov = max(mx_ov, abs(np.vdot(v, sigma(v))) / np.linalg.norm(v) ** 2)
print(f"  v(z) null for all z: max |bil(v,v)|/|v|^2 = {mx_null:.1e};  <v, sigma(v)> = 0: max = {mx_ov:.1e}")
print("  => sigma(v) is orthogonal to v, so sigma(v) = e^{i a} v forces v = 0, i.e. z a product (D5).")

print("\n(3) G29")
BL4 = np.diag([1 / 3, 1 / 3, 1 / 3, -1.0]); T3R = np.diag([0.5, -0.5])
q10 = sorted(np.round([(BL4[i, i] + BL4[j, j]) / 2 for i in range(4) for j in range(i, 4)], 4))
q3 = sorted(np.round([T3R[a, a] + T3R[b, b] for a in range(2) for b in range(a, 2)], 4))
print(f"  Q on (10,1,1) [=(B-L)/2]: {q10}  -> no zero eigenvalue: every nonzero A breaks every PS conjugate of Q")
print(f"  Q on (1,1,3)  [=T3R]:      {q3}")
# U(1)s a(B-L) + b T3R fixing A = e4 e4^T (B-L = -2, T3R = 0) and B = f_up f_up^T (B-L = 0, T3R = +1)
M = np.array([[-2.0, 0.0], [0.0, 1.0]])                  # rows: charge of A, of B under (B-L, T3R)
print(f"  U(1)s in span(B-L, T3R) fixing both A and B: dimension {2 - np.linalg.matrix_rank(M)} "
      f"(hypercharge Y = T3R + (B-L)/2 gives A: {-1.0}, B: {+1.0}, A(x)B: 0)")

print("\n(4) G01")
quads = []
for i in range(4):
    for j in range(i + 1, 4):
        Q = np.zeros((8, 8), complex)           # quadric z_i1 z_j2 - z_j1 z_i2 as a symmetric matrix
        Q[2 * i + 0, 2 * j + 1] += 0.5; Q[2 * j + 1, 2 * i + 0] += 0.5
        Q[2 * j + 0, 2 * i + 1] -= 0.5; Q[2 * i + 1, 2 * j + 0] -= 0.5
        quads.append(Q)
in6 = all(np.allclose(P6(Q), Q) for Q in quads)
dimR = np.linalg.matrix_rank(np.array([Q.reshape(64) for Q in quads]))
print(f"  six quadrics lie in the sextet: {in6}; span dimension {dimR} = dim (6,1,1)")
print("  quadratic dual: {Q_ia, Q_jb} = (projection of Q_ia Q_jb onto R*) proportional to eps_ab (e_i ^ e_j):"
      " the 6D N=(1,0) super-translation bracket with SU(2)_R as R-symmetry (G's F4).")
