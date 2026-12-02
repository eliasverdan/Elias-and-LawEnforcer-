"""Referee CF2, K2 items 1-2 (own code). Lambda^2_C (x) C^3 at the Lorentzian self-dual background.
Run: py -3.11 rc_k2.py -> out_rc_k2.txt
Construction differs from the note: the self-dual triple is obtained as the +i eigenspace of the Hodge star, the
stabiliser by solving for the compensating rotation, invariant forms by solving X^T M + M X = 0 directly.
EXPECTATION (hand, before the run):
 A  blocks of complex dims 1,3,5,9; holomorphic invariant symmetric forms 4; real ones on the realification 10.
 B  {k ^ a} totally null for the wedge form for any k (eps(k,a,k,b) = 0).
 C  Q(dSigma(h)) proportional to tr h^2 - (tr h)^2 (lambda = -1); on c5 q5+c3 q3+c1 q1+c9 q9 the null-k condition
    is ONE equation proportional to 2 c3 - 3 c1 + c9; generic k: two equations, solution (c3,c1,c9) ~ (1,1,1).
 D  signatures: metric slice (6,4) up to overall sign; real two-forms (9,9); rotated slice (18,0);
    realified (2,0) block under Im Q: (5,5).
"""
import os, itertools, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
out = open(os.path.join(here, "out_rc_k2.txt"), "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.write(s + "\n")
rng = np.random.default_rng(424242)
eta = np.diag([-1.0, 1, 1, 1])
eps = np.zeros((4,) * 4)
for p in itertools.permutations(range(4)):
    eps[p] = np.linalg.det(np.eye(4)[list(p)])
pairs = [(a, b) for a in range(4) for b in range(a + 1, 4)]
def two(v):                       # 6-vector -> antisymmetric 4x4 (lower indices)
    B = np.zeros((4, 4), dtype=complex)
    for q, (a, b) in enumerate(pairs): B[a, b] = v[q]; B[b, a] = -v[q]
    return B
def six(B): return np.array([B[a, b] for (a, b) in pairs])
# Hodge star on lower-index two-forms: (*B)_ab = (1/2) eps_ab^cd B_cd, indices raised with eta
star = np.zeros((6, 6), dtype=complex)
for q in range(6):
    e = np.zeros(6); e[q] = 1; B = two(e)
    S = 0.5 * np.einsum('abcd,ce,df,ef->ab', eps, eta, eta, B)
    star[:, q] = six(S)
w, V = np.linalg.eig(star)
P("Hodge eigenvalues:", np.round(np.sort_complex(w), 6))
sd = V[:, np.abs(w - 1j) < 1e-8]                      # one chirality (which one is a convention)
# orthonormalise w.r.t. wedge so that Sig^i ^ Sig^j = c delta^ij
wed = np.array([[np.einsum('abcd,ab,cd->', eps, two(np.eye(6)[p]), two(np.eye(6)[q])) for q in range(6)] for p in range(6)])
G = sd.T @ wed @ sd
ev, U = np.linalg.eig(G)                             # complex symmetric: Takagi-free route, G is diagonalisable
# complex-orthogonal diagonalisation
L = np.linalg.cholesky((G + G.T) / 2 / (1j)).astype(complex) if np.allclose(G.imag * 0, 0) and False else None
# simple Gram-Schmidt with the bilinear (not Hermitian) form
cols = []
for q in range(3):
    v = sd[:, q].copy()
    for u in cols: v = v - (u @ wed @ v) / (u @ wed @ u) * u
    cols.append(v)
Sig = [two(c / np.sqrt(c @ wed @ c) * np.sqrt(8j)) for c in cols]   # Sig^i ^ Sig^j = 8i delta (some normalisation)
Gs = np.array([[np.einsum('abcd,ab,cd->', eps, Sig[i], Sig[j]) for j in range(3)] for i in range(3)])
P("wedge Gram of the triple (should be c * identity):", np.round(np.diag(Gs), 6), " offdiag", f"{np.abs(Gs - np.diag(np.diag(Gs))).max():.1e}")

# W = Lambda^2 (x) C^3, coordinates (i, pair)
def vecW(B): return np.concatenate([six(B[i]) for i in range(3)])
def tenW(v): return [two(v[6 * i:6 * i + 6]) for i in range(3)]
B0 = vecW(Sig)
Q = np.kron(np.eye(3), wed)
# Lorentz generators on two-forms (lower indices): (L B)_ab = -L^c_a B_cb - L^c_b B_ac
lor = []
for (a, b) in pairs:
    A = np.zeros((4, 4)); A[a, b] = 1; A[b, a] = -1
    Lm = eta @ A                                     # L^c_a with first index up: so(3,1)
    M6 = np.zeros((6, 6), dtype=complex)
    for q in range(6):
        Bq = two(np.eye(6)[q])
        M6[:, q] = six(-(Lm.T @ Bq) - (Bq @ Lm))
    lor.append(M6)
# check Lm in so(3,1): eta Lm antisymmetric by construction (Lm = eta A, eta Lm = A)
rot = []
for (i, j) in [(0, 1), (0, 2), (1, 2)]:
    R = np.zeros((3, 3), dtype=complex); R[i, j] = 1; R[j, i] = -1; rot.append(R)
gens = []
for M6 in lor:
    X0 = np.kron(np.eye(3), M6)
    A = np.array([np.kron(R, np.eye(6)) @ B0 for R in rot]).T
    c, *_ = np.linalg.lstsq(A, -X0 @ B0, rcond=None)
    X = X0 + sum(ci * np.kron(R, np.eye(6)) for ci, R in zip(c, rot))
    gens.append(X)
P("stabiliser: max |X B0| =", f"{max(np.abs(X @ B0).max() for X in gens):.1e}", "; Q invariant:",
  f"{max(np.abs(X.T @ Q + Q @ X).max() for X in gens):.1e}")

# A: invariant symmetric bilinear forms, holomorphic: M (18x18 complex symmetric) with X^T M + M X = 0
def inv_forms(gs, n, real=False):
    rows = []
    I = np.eye(n)
    for X in gs:
        rows.append(np.kron(X.T, I) + np.kron(I, X.T))    # acts on vec(M) (row-major): (X^T M + M X)
    T = np.eye(n * n)[[i * n + j for j in range(n) for i in range(n)]]
    rows.append(np.eye(n * n) - T)
    A = np.vstack(rows)
    s = np.linalg.svd(A, compute_uv=False)
    return int((s < 1e-9 * s[0]).sum())
P("A  holomorphic invariant symmetric forms on W:", inv_forms(gens, 18))
def realify(X): return np.block([[X.real, -X.imag], [X.imag, X.real]])
P("A  real invariant symmetric forms on the realification (36):", inv_forms([realify(X) for X in gens], 36))
# blocks via the two Casimirs of so(3,1)_C = su(2)+su(2)
Jr = [gens[5], -gens[4], gens[3]]          # rotations (12),(13),(23) -> J_x = (23), J_y = -(13), J_z = (12)
Kb = [gens[0], gens[1], gens[2]]           # boosts (01),(02),(03)
Ap = [(Jr[i] + 1j * Kb[i]) / 2 for i in range(3)]; Am = [(Jr[i] - 1j * Kb[i]) / 2 for i in range(3)]
Cp = -sum(a @ a for a in Ap); Cm = -sum(a @ a for a in Am)
R = Cp * 1.0 + Cm * 0.37
w, V = np.linalg.eig(R)
order = np.argsort(w.real)
blocks = {}
i = 0
ws = w[order]; Vs = V[:, order]
while i < 18:
    j = i
    while j < 18 and abs(ws[j] - ws[i]) < 1e-6: j += 1
    v = Vs[:, i:j]
    cp = np.trace(np.linalg.pinv(v) @ Cp @ v).real / (j - i); cm = np.trace(np.linalg.pinv(v) @ Cm @ v).real / (j - i)
    blocks[j - i] = v
    P(f"   block dim {j - i}: Casimirs ({cp:.3f},{cm:.3f})  [j(j+1) values; which factor is 'left' is a convention]")
    i = j
Vall = np.hstack([blocks[d] for d in (5, 3, 1, 9)]); Vinv = np.linalg.inv(Vall)
proj = {}; o = 0
for d in (5, 3, 1, 9):
    D = np.zeros((18, 18)); D[o:o + d, o:o + d] = np.eye(d); proj[d] = Vall @ D @ Vinv; o += d
q = {d: proj[d].T @ Q @ proj[d] for d in proj}
P("   sum of block forms = Q:", f"{np.abs(sum(q.values()) - Q).max():.1e}")

# gauge directions
def diffeo(k, xi):
    return vecW([np.outer(k, xi @ S) - np.outer(xi @ S, k) for S in Sig])      # k ^ iota_xi Sigma
def kwa(k):
    vs = []
    for i in range(3):
        for a in range(4):
            e = np.zeros(4); e[a] = 1; B = [np.zeros((4, 4), dtype=complex)] * 3; B = list(B)
            B[i] = (np.outer(k, e) - np.outer(e, k)).astype(complex); vs.append(vecW(B))
    return np.array(vs).T
k = rng.normal(size=4)
S9 = kwa(k)
P("B  {k ^ a}, generic k: rank", np.linalg.matrix_rank(S9, 1e-9), "; max |Q| on it", f"{np.abs(S9.T @ Q @ S9).max():.1e}")
def nullk():
    n = rng.normal(size=3); return np.concatenate([[np.linalg.norm(n)], n])
def metric_var(h):                 # h_ab lower symmetric; dSigma_ab = (1/2)(h_a^c S_cb + h_b^c S_ac)
    hm = h @ eta                    # h_a^c
    return vecW([0.5 * (hm @ S + S @ hm.T) for S in Sig])
# C: lambda of Q on metric variations
rowsA = []; rhs = []
for _ in range(12):
    h = rng.normal(size=(4, 4)); h = h + h.T
    v = metric_var(h); hu = eta @ h
    rowsA.append([np.trace(hu @ hu), np.trace(hu) ** 2]); rhs.append(v @ Q @ v)
ab, res, *_ = np.linalg.lstsq(np.array(rowsA, dtype=complex), np.array(rhs), rcond=None)
P("C  Q(dSigma(h)) = a tr h^2 + b (tr h)^2: a =", np.round(ab[0], 6), " b =", np.round(ab[1], 6), " lambda = b/a =", np.round(ab[1] / ab[0], 6))
for d in (5, 3, 1, 9):
    rhs = []
    for _ in range(12):
        pass
# block content of metric variations and of diffeo symbols
h = rng.normal(size=(4, 4)); h = h + h.T
P("   block norms of a metric variation:", {d: round(float(np.linalg.norm(proj[d] @ metric_var(h))), 4) for d in proj})
P("   block norms of a diffeo symbol   :", {d: round(float(np.linalg.norm(proj[d] @ diffeo(nullk(), rng.normal(size=4)))), 4) for d in proj})
def cond_rank(kgen):
    rows = []
    for _ in range(40):
        kk = kgen(); s1 = diffeo(kk, rng.normal(size=4)); s2 = diffeo(kk, rng.normal(size=4))
        rows.append([s1 @ q[d] @ s2 for d in (5, 3, 1, 9)])
    A = np.array(rows); s = np.linalg.svd(A, compute_uv=False)
    r = int((s > 1e-9 * s[0]).sum())
    _, _, Vt = np.linalg.svd(A)
    return r, Vt[:r]
r, Vt = cond_rank(nullk)
P("C  null k: rank of the conditions on (c5,c3,c1,c9):", r, "; condition normalised to c9:", np.round((Vt[0] / Vt[0][3]).real, 6))
r, Vt = cond_rank(lambda: rng.normal(size=4))
ns = np.linalg.svd(Vt)[2][r:]
P("   generic k: rank", r, "; solutions (rows):", np.round(ns.real, 4).tolist(), "[expect span of (1,0,0,0) and (0,1,1,1)]")
# lambda on the metric block for c1 q1 + c9 q9
def lam(c1, c9):
    rowsA = []; rhs = []
    for _ in range(12):
        h = rng.normal(size=(4, 4)); h = h + h.T; v = metric_var(h); hu = eta @ h
        rowsA.append([np.trace(hu @ hu), np.trace(hu) ** 2]); rhs.append(v @ (c1 * q[1] + c9 * q[9]) @ v)
    ab, *_ = np.linalg.lstsq(np.array(rowsA, dtype=complex), np.array(rhs), rcond=None)
    return (ab[1] / ab[0]).real
P("   lambda(c1=1,c9=3) =", round(lam(1, 3), 6), "; lambda(1,1) =", round(lam(1, 1), 6), "; lambda(1, 3-2*1.6) =", round(lam(1, -0.2), 6))
# internal rotation orbit
orb = np.array([np.kron(Rr, np.eye(6)) @ B0 for Rr in rot]).T
P("   internal orbit: block norms", {d: round(float(np.linalg.norm(proj[d] @ orb)), 4) for d in proj}, "; Q Gram diag", np.round(np.diag(orb.T @ Q @ orb), 4))
# D signatures
def sig(M):
    M = (M + M.T) / 2; e = np.linalg.eigvalsh(M.real); s = max(1, abs(e).max())
    return (int((e > 1e-9 * s).sum()), int((e < -1e-9 * s).sum()), int((abs(e) <= 1e-9 * s).sum()))
hb = []
for a in range(4):
    for b in range(a, 4):
        h = np.zeros((4, 4)); h[a, b] = 1; h[b, a] = 1; hb.append(metric_var(h))
Mv = np.array(hb).T
Gq = Mv.T @ Q @ Mv
P("D  metric slice: rank", np.linalg.matrix_rank(Mv, 1e-9), "max|Re Q|", f"{np.abs(Gq.real).max():.1e}", " -Im Q:", sig(-Gq.imag), " Im Q:", sig(Gq.imag))
P("   real two-forms (18): Q signature", sig(Q.real))
Sb = [S.conj() for S in Sig]
sl = []
for i in range(3):
    for j in range(3):
        for (ph, T) in [(np.exp(-1j * np.pi / 4), Sig), (np.exp(1j * np.pi / 4), Sb)]:
            B = [np.zeros((4, 4), dtype=complex) for _ in range(3)]; B[i] = ph * T[j]; sl.append(vecW(B))
Sl = np.array(sl).T; Gs = Sl.T @ Q @ Sl
P("   rotated slice: rank", np.linalg.matrix_rank(Sl, 1e-9), "; phase of Q on it: max|Im|", f"{np.abs(Gs.imag).max():.1e}", "max|Re|", f"{np.abs(Gs.real).max():.1e}",
  " sig Re:", sig(Gs.real), " sig Im:", sig(Gs.imag), " [definite up to a convention-dependent overall phase/sign]")
v5 = blocks[5]; R5 = np.hstack([v5, 1j * v5]); G5 = R5.T @ Q @ R5
P("   realified 5-dim block: Im Q", sig(G5.imag), " Re Q", sig(G5.real))
v3 = blocks[3]; R3 = np.hstack([v3, 1j * v3]); G3 = R3.T @ Q @ R3
P("   realified 3-dim block: Im Q", sig(G3.imag))
# is the metric slice stabiliser-invariant, and are the 5 and 3 blocks without invariant real slice? (hand: (j,0) is
# not of real type for so(3,1)). Numerical: real invariant subspaces <-> antilinear commuting involutions: skipped.
out.close()
