# -*- coding: utf-8 -*-
"""
CHECK B3 (coincidence scan, 19 Nov 2026): triality of the so(4,4) attached to a null covector k.

PRE-REGISTRATION (written before the first run)
  P1  The gauge plane {k (.) xi} is totally null (dimension 4) at DeWitt parameter -1/2.          expect TRUE
  P2  span{k (.) xi, n (.) xi} is 8-dimensional of signature (4,4).                               expect FALSE AS STATED:
      k (.) n lies in both planes, so the span is 7-dimensional and degenerate (3,3,0);
      the (4,4) space is the complement of the physical plane P = that span + the transverse trace.
  P3  Complement of P has signature (4,4); P has (2,0); V has (6,4).                              expect TRUE
  P4  16 of so(6,4) = 8_s(+1/2) + 8_c(-1/2) under so(4,4)+so(2); V = 8_v(0) + 2.                  expect TRUE
  P5  Helicities: 8_v {-1,-1,0,0,0,0,1,1}; the two halves of the 16 shifted by +1 and -1.         expect TRUE
  P6  The stabiliser of a non-null vector and a non-null real spinor is a 14-dim algebra (split G_2),
      each 8 -> 7 + 1; it is not inside K, and meets the Lorentz algebra in at most the boost.     expect TRUE
  P7  Commutant of K and Lorentz on the 16 is the scalars (record).                               expect TRUE
  P8  The boost along k and the so(4,4) part of the helicity have the same spectrum on all three 8s
      (they lie in a triality-fixed torus); the full helicity does not.                           expect TRUE
  VERDICT expected: TRIALITY-CHARGED (the three 8s exist and triality permutes them, but they are one piece of V
      and the two halves of ONE 16, told apart by an so(2) in K and by helicity; triality does not extend to
      so(6,4) and is not Lorentz-blind). Not TRIALITY-FAMILIES.
"""
import numpy as np, itertools
np.set_printoptions(linewidth=140, precision=4, suppress=True)
TOL = 1e-9
checks = []
def chk(name, ok):
    checks.append((name, bool(ok))); print(("   [PASS] " if ok else "   [FAIL] ") + name)
def sig(M, tol=1e-9):
    w = np.linalg.eigvalsh((M + M.T) / 2)
    return (int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum()))
def nullspace(A, tol=1e-9):
    u, s, vh = np.linalg.svd(A, full_matrices=(A.shape[0] < A.shape[1]))
    r = int((s > tol * max(1.0, s[0] if len(s) else 1.0)).sum())
    return vh[r:].conj().T
def rank(A, tol=1e-9):
    s = np.linalg.svd(A, compute_uv=False)
    return int((s > tol * max(1.0, s[0])).sum()) if len(s) else 0

# ------------------------------------------------------------------------------------------------------------------
print("1. V = symmetric 2-tensors, DeWitt form G(h,h') = h^{ab}h'_{ab} + lam tr h tr h'")
eta = np.diag([-1.0, 1, 1, 1])
def Gf(h, hp, lam=-0.5):
    return np.trace(eta @ h @ eta @ hp) + lam * np.trace(eta @ h) * np.trace(eta @ hp)
def sy(a, b):
    return (np.outer(a, b) + np.outer(b, a)) / 2
e = np.eye(4)
Eb = [sy(e[a], e[b]) * (1.0 if a == b else np.sqrt(2.0)) for a in range(4) for b in range(a, 4)]  # tr(hh')-orthonormal
def coords(h):
    return np.array([np.trace(B @ h) for B in Eb])
def gram(vs, lam=-0.5):
    return np.array([[Gf(a, b, lam) for b in vs] for a in vs])
print("   signature of V at lam = -1/2:", sig(gram(Eb)))
chk("V has signature (6,4)", sig(gram(Eb)) == (6, 4, 0))
k = np.array([1.0, 0, 0, 1]); n = np.array([1.0, 0, 0, -1])
print("   k.k =", k @ eta @ k, " n.n =", n @ eta @ n, " k.n =", k @ eta @ n)
Nk = [sy(k, e[a]) for a in range(4)]; Nn = [sy(n, e[a]) for a in range(4)]
for lam in (-0.5, 0.0, -1.0):
    print("   lam = %5.2f : Gram on gauge plane {k(.)xi} has signature %s" % (lam, sig(gram(Nk, lam))))
chk("P1 gauge plane totally null at lam = -1/2 (and dimension 4)",
    np.allclose(gram(Nk), 0) and rank(np.array([coords(h) for h in Nk])) == 4)
chk("   conjugate plane {n(.)xi} totally null", np.allclose(gram(Nn), 0))
span = np.array([coords(h) for h in Nk + Nn])
r = rank(span)
Bs = nullspace(nullspace(span).T)       # orthonormal basis of the row space
Gfull = gram(Eb)
print("   span{k(.)xi, n(.)xi}: dimension", r, " signature (+,-,0):", sig(Bs.T @ Gfull @ Bs))
chk("P2 (expected FALSE as stated): span is 7-dim, signature (3,3,1), NOT (4,4)",
    r == 7 and sig(Bs.T @ Gfull @ Bs) == (3, 3, 1))
kn = coords(sy(k, n))
chk("   the radical of that span is k (.) n", np.allclose(span @ Gfull @ kn, 0))
P = [sy(e[1], e[1]) - sy(e[2], e[2]), 2 * sy(e[1], e[2])]
trT = sy(e[1], e[1]) + sy(e[2], e[2])
print("   physical plane P (transverse traceless): Gram =", gram(P).tolist())
Pc = np.array([coords(h) for h in P])
comp = nullspace(Pc @ Gfull)            # G-orthogonal complement of P, 8-dim
print("   complement of P: dimension", comp.shape[1], " signature:", sig(comp.T @ Gfull @ comp))
chk("P3 complement of P has signature (4,4), P has (2,0)",
    sig(comp.T @ Gfull @ comp) == (4, 4, 0) and sig(gram(P)) == (2, 0, 0))
both = np.vstack([span, coords(trT)])
chk("   complement of P = span{k(.)xi, n(.)xi} + transverse trace (rank 8, orthogonal to P)",
    rank(both) == 8 and np.allclose(both @ Gfull @ Pc.T, 0))
# a conjugate null 4-plane exists, but it is not {n (.) xi}
Nk_c = np.array([coords(h) for h in Nk])
chk("   gauge plane lies in the complement of P (so it is a maximal null subspace of the (4,4) space)",
    np.allclose(Nk_c @ Gfull @ Pc.T, 0))

# ------------------------------------------------------------------------------------------------------------------
print("\n2. Adapted G-orthonormal basis f_0..f_9: f_0,f_1 = P; f_2..f_5 positive, f_6..f_9 negative in the complement;")
print("   all eigenvectors of the Cartan involution of the observer u ~ k + n (so K = so(6) on 0..5 + so(4) on 6..9)")
f = [coords(P[0]) / np.sqrt(Gf(P[0], P[0])), coords(P[1]) / np.sqrt(Gf(P[1], P[1]))]
w, v = np.linalg.eigh(comp.T @ Gfull @ comp)
print("   eigenvalues of G against the Euclidean form on the complement:", np.round(w, 6))
chk("   those eigenvalues are +-1 (the Euclidean form is the observer's Cartan form)", np.allclose(abs(w), 1))
order = [i for i in range(8) if w[i] > 0] + [i for i in range(8) if w[i] < 0]
for i in order:
    f.append(comp @ v[:, i] / np.sqrt(abs(w[i])))
F = np.array(f).T                                   # columns f_a in Eb coordinates
eta10 = np.diag([1.0] * 6 + [-1.0] * 4)
chk("   F^T G F = diag(+6, -4)", np.allclose(F.T @ Gfull @ F, eta10))
Finv = eta10 @ F.T @ Gfull                          # inverse of F
pairs = [(a, b) for a in range(10) for b in range(a + 1, 10)]
def Mvec(a, b):
    M = np.zeros((10, 10)); M[a, b] = eta10[b, b]; M[b, a] = -eta10[a, a]; return M
MV = {p: Mvec(*p) for p in pairs}

# gamma matrices: real Cl(4,4) on R^16, then Cl(6,4) on C^32
s1 = np.array([[0, 1.0], [1, 0]]); s3 = np.diag([1.0, -1]); eps = np.array([[0, 1.0], [-1, 0]]); s2 = np.array([[0, -1j], [1j, 0]])
pos, neg = [s1], [eps]
for _ in range(3):
    d = pos[0].shape[0]
    pos = [np.kron(g, s3) for g in pos] + [np.kron(np.eye(d), s1)]
    neg = [np.kron(g, s3) for g in neg] + [np.kron(np.eye(d), eps)]
g8 = pos + neg                                      # 4 positive, 4 negative, real 16x16
Gam = [np.kron(np.eye(16), s1).astype(complex), np.kron(np.eye(16), s2)] + [np.kron(g, s3).astype(complex) for g in g8]
ok = all(np.allclose(Gam[a] @ Gam[b] + Gam[b] @ Gam[a], 2 * eta10[a, b] * np.eye(32)) for a in range(10) for b in range(10))
chk("   Clifford relations of Cl(6,4) hold (32x32)", ok)
SG = {(a, b): 0.5 * Gam[a] @ Gam[b] for (a, b) in pairs}
ok = True
for (a, b) in pairs:
    for c in range(10):
        lhs = SG[(a, b)] @ Gam[c] - Gam[c] @ SG[(a, b)]
        rhs = sum(MV[(a, b)][d, c] * Gam[d] for d in range(10))
        ok &= np.allclose(lhs, rhs)
chk("   [Sigma_ab, Gamma_c] = Gamma_d (M_ab)_dc : spinor and vector generators correspond", ok)
ch8 = np.eye(16)
for g in g8: ch8 = ch8 @ g
chk("   so(4,4) chirality operator is real with square +1", np.allclose(ch8 @ ch8, np.eye(16)))
wv, vv = np.linalg.eigh((ch8 + ch8.T) / 2) if np.allclose(ch8, ch8.T) else (None, None)
if wv is None:
    wv, vv = np.linalg.eig(ch8); wv = wv.real; vv = np.linalg.qr(vv.real[:, np.argsort(-wv)])[0]; wv = np.sort(wv)[::-1]
Us = vv[:, wv > 0.5]; Uc = vv[:, wv < -0.5]
Us = nullspace((ch8 - np.eye(16))).real; Uc = nullspace((ch8 + np.eye(16))).real
print("   dims of the two real half-spinors of so(4,4):", Us.shape[1], Uc.shape[1])
ch10 = np.eye(32, dtype=complex)
for g in Gam: ch10 = ch10 @ g
c2 = (ch10 @ ch10)[0, 0]; ch10 = ch10 / np.sqrt(c2)
U16 = np.hstack([np.kron(Us, np.array([[1.0], [0]])), np.kron(Uc, np.array([[0], [1.0]]))]).astype(complex)
val = U16.conj().T @ ch10 @ U16
chk("   16 := {8_s (x) up} + {8_c (x) down} is one chirality eigenspace of Cl(6,4)",
    np.allclose(val, val[0, 0] * np.eye(16)) and np.allclose(ch10 @ U16, U16 * val[0, 0]))
def on16(X): return U16.conj().T @ X @ U16
Q = on16(SG[(0, 1)])
print("   so(2)_P generator on the 16: eigenvalues of -i*Sigma_01:", np.round(np.sort(np.linalg.eigvals(-1j * Q).real), 3))
chk("P4 16 = 8_s(+1/2) + 8_c(-1/2): so(2) charge is +1/2 on the 8_s block and -1/2 on the 8_c block",
    np.allclose(-1j * Q, np.diag([0.5] * 8 + [-0.5] * 8)))
chk("   V = 8_v(0) + 2(+-1): M_01 acts only on f_0, f_1", np.allclose(MV[(0, 1)][2:, :], 0) and np.allclose(MV[(0, 1)][:, 2:], 0))
# adjoint: 45 = 28 + 1 + 16, the 16 = generators M_{a b}, a in {0,1}, b in 2..9 = two copies of the VECTOR of so(4,4)
print("   adjoint 45 = 28 (so(4,4)) + 1 (so(2)) + 2 x 8: the 16 mixed generators M_{0b}, M_{1b} carry the index b of 8_v")

# ------------------------------------------------------------------------------------------------------------------
print("\n3. Lorentz algebra inside so(6,4), helicity, boost")
def lor(A):
    """A antisymmetric 4x4; generator w = eta^{-1}A acting on symmetric covariant tensors: dh = w^T h + h w."""
    wm = eta @ A
    D = np.zeros((10, 10))
    for b in range(10):
        h = sum(F[i, b] * Eb[i] for i in range(10))
        D[:, b] = Finv @ coords(wm.T @ h + h @ wm)
    return D
def asym(i, j):
    A = np.zeros((4, 4)); A[i, j] = 1; A[j, i] = -1; return A
LOR = {"J12": asym(1, 2), "J23": asym(2, 3), "J31": asym(3, 1), "K1": asym(0, 1), "K2": asym(0, 2), "K3": asym(0, 3)}
LD = {nm: lor(A) for nm, A in LOR.items()}
chk("   Lorentz generators preserve G (D eta antisymmetric)", all(np.allclose(D @ eta10, -(D @ eta10).T) for D in LD.values()))
def coef(D):
    A = D @ eta10            # D = sum_{a<b} c_ab M_ab with c_ab = (D eta^{-1})_ab
    return np.array([A[a, b] for (a, b) in pairs])
def spin(D):
    c = coef(D); return sum(c[i] * SG[p] for i, p in enumerate(pairs))
ok = all(np.allclose(sum(coef(D)[i] * MV[p] for i, p in enumerate(pairs)), D) for D in LD.values())
chk("   expansion in M_ab reproduces D", ok)
LC = np.array([coef(D) for D in LD.values()])       # 6 x 45
in44 = np.array([1.0 if (a >= 2 and b >= 2) else 0.0 for (a, b) in pairs])
in44so2 = np.array([1.0 if ((a >= 2 and b >= 2) or (a, b) == (0, 1)) else 0.0 for (a, b) in pairs])
ink = np.array([1.0 if ((a < 6 and b < 6) or (a >= 6 and b >= 6)) else 0.0 for (a, b) in pairs])
def dim_inter_coord(L, mask):       # dim of {combinations of rows of L with support in mask}
    return L.shape[0] - rank(L[:, mask < 0.5]) if (mask < 0.5).any() else L.shape[0]
print("   dim(Lorentz ^ so(4,4)) =", dim_inter_coord(LC, in44), "  dim(Lorentz ^ (so(4,4)+so(2))) =", dim_inter_coord(LC, in44so2),
      "  dim(Lorentz ^ K) =", dim_inter_coord(LC, ink))
cK3 = coef(LD["K3"]); cJ = coef(LD["J12"])
chk("   boost along k lies in so(4,4)", np.allclose(cK3 * (1 - in44), 0))
chk("   rotation about k lies in so(4,4)+so(2) but not in so(4,4)", np.allclose(cJ * (1 - in44so2), 0) and not np.allclose(cJ * (1 - in44), 0))
i01 = pairs.index((0, 1)); print("   J12 = J' + (%.3f) M_01, J' in so(4,4)" % cJ[i01])
cJp = cJ.copy(); cJp[i01] = 0
def spec(X, herm):
    ev = np.linalg.eigvals(X)
    return np.round(np.sort((ev.imag if not herm else ev.real)), 3)
def vec8(c): return sum(c[i] * MV[p] for i, p in enumerate(pairs))[2:, 2:]
def sp8(c, U): return U.T @ sum(c[i] * 0.5 * g8[p[0] - 2] @ g8[p[1] - 2] for i, p in enumerate(pairs) if in44[i] > 0.5 and abs(c[i]) > 0) @ U \
    if np.any(np.abs(c * in44) > 0) else np.zeros((8, 8))
print("   helicity (eigenvalues of i x generator; rotation about the k axis):")
hv = spec(vec8(cJp), False); print("     8_v :", hv)
hfull = spec(on16(spin(LD["J12"])), False)
h_s = spec(on16(spin(LD["J12"]))[:8, :8], False); h_c = spec(on16(spin(LD["J12"]))[8:, 8:], False)
print("     8_s half of the 16 (full J12):", h_s); print("     8_c half of the 16 (full J12):", h_c)
print("     P :", spec(LD["J12"][:2, :2], False))
chk("P5 helicities: 8_v {-1,-1,0,0,0,0,1,1}; halves of the 16 are that shifted by +1 and -1 (all integer)",
    np.allclose(hv, [-1, -1, 0, 0, 0, 0, 1, 1]) and
    {tuple(h_s), tuple(h_c)} == {(0, 0, 1, 1, 1, 1, 2, 2), (-2, -2, -1, -1, -1, -1, 0, 0)})
print("   so(4,4) parts only (J' and the boost K3) on the three eights:")
jv, js, jc = spec(vec8(cJp), False), spec(sp8(cJp, Us), False), spec(sp8(cJp, Uc), False)
bv, bs, bc = spec(vec8(cK3), True), spec(sp8(cK3, Us), True), spec(sp8(cK3, Uc), True)
print("     J'  : 8_v", jv, " 8_s", js, " 8_c", jc)
print("     K3  : 8_v", bv, " 8_s", bs, " 8_c", bc)
chk("P8 J' and the boost K3 have the SAME spectrum on 8_v, 8_s, 8_c; the full helicity does not",
    np.allclose(jv, js) and np.allclose(jv, jc) and np.allclose(bv, bs) and np.allclose(bv, bc) and not np.allclose(h_s, hv))

# ------------------------------------------------------------------------------------------------------------------
print("\n4. A triality-fixed subalgebra: g = stabiliser in so(4,4) of a non-null vector v and a non-null real spinor s")
p44 = [(a, b) for (a, b) in pairs if a >= 2 and b >= 2]
MV8 = [MV[p][2:, 2:] for p in p44]
SS = [Us.T @ (0.5 * g8[a - 2] @ g8[b - 2]) @ Us for (a, b) in p44]
SC = [Uc.T @ (0.5 * g8[a - 2] @ g8[b - 2]) @ Uc for (a, b) in p44]
chk("   so(4,4) preserves the two real half-spinor spaces", all(np.allclose(ch8 @ (g8[a - 2] @ g8[b - 2]), (g8[a - 2] @ g8[b - 2]) @ ch8) for (a, b) in p44))
eta8 = eta10[2:, 2:]
def inv_form(mats):         # invariant symmetric bilinear form on an 8
    rows = []
    for X in mats:
        rows.append((np.kron(X.T, np.eye(8)) + np.kron(np.eye(8), X.T)))
    ns = nullspace(np.vstack(rows))
    return ns
Bs_form = inv_form(SS); Bc_form = inv_form(SC)
print("   invariant bilinear forms on 8_s, 8_c: dimension", Bs_form.shape[1], Bc_form.shape[1])
BS = Bs_form[:, 0].reshape(8, 8); BS = (BS + BS.T) / 2; BC = Bc_form[:, 0].reshape(8, 8); BC = (BC + BC.T) / 2
print("   signatures: 8_v", sig(eta8), " 8_s", sig(BS), " 8_c", sig(BC), " (sign of the last two is a convention)")
chk("   all three eights carry an invariant form of signature (4,4)", sig(BS)[:2] == (4, 4) and sig(BC)[:2] == (4, 4))
i44 = [pairs.index(p) for p in p44]
def stab(v, s):
    A = np.vstack([np.array([X @ v for X in MV8]).T, np.array([X @ s for X in SS]).T])
    return nullspace(A)     # columns: coefficient vectors over p44
def analyse(v, s, label):
    print("   --- choice:", label, "  <v,v> = %.3f  <s,s> = %.3f" % (v @ eta8 @ v, s @ BS @ s))
    X = stab(v, s); d = X.shape[1]
    Xv = [sum(X[i, j] * MV8[i] for i in range(28)) for j in range(d)]
    Xs = [sum(X[i, j] * SS[i] for i in range(28)) for j in range(d)]
    Xc = [sum(X[i, j] * SC[i] for i in range(28)) for j in range(d)]
    # closure
    Bm = np.array([m.flatten() for m in Xv]).T
    clo = all(rank(np.hstack([Bm, (Xv[i] @ Xv[j] - Xv[j] @ Xv[i]).flatten()[:, None]])) == d for i in range(d) for j in range(i))
    tf = np.array([[np.trace(a @ b) for b in Xv] for a in Xv])
    inv = [8 - rank(np.vstack(m)) for m in (Xv, Xs, Xc)]
    def commdim(mats):
        rows = [np.kron(np.eye(8), M) - np.kron(M.T, np.eye(8)) for M in mats]
        return nullspace(np.vstack(rows)).shape[1]
    cd = [commdim(m) for m in (Xv, Xs, Xc)]
    mask_k = np.array([ink[pairs.index(p)] for p in p44])
    dk = d - rank(X[mask_k < 0.5, :])
    L44 = np.array([c[i44] for c in LC if True])          # Lorentz coefficients restricted (only valid for elements in so(4,4))
    Lin = nullspace(LC[:, in44 < 0.5].T)                   # combos of Lorentz generators lying in so(4,4)
    Lvec = (Lin.T @ LC)[:, i44] if Lin.shape[1] else np.zeros((0, 28))
    dl = (rank(X) + rank(Lvec) - rank(np.hstack([X, Lvec.T]))) if Lvec.shape[0] else 0
    k3in = rank(np.hstack([X, cK3[i44][:, None]])) == d
    jpin = rank(np.hstack([X, cJp[i44][:, None]])) == d
    print("     dim =", d, " closed:", clo, " trace-form signature (+,-,0):", sig(tf),
          "\n     invariant vectors in (8_v, 8_s, 8_c):", inv, " commutant dims:", cd,
          "\n     dim(g ^ K) =", dk, "  dim(g ^ Lorentz) =", dl, "  boost K3 in g:", k3in, "  J' in g:", jpin)
    return d, clo, sig(tf), inv, cd, dk, dl, k3in, jpin
# adapted choice: v and s in the zero-weight spaces of K3 and J'
K3v, Jpv = vec8(cK3), vec8(cJp); K3s, Jps = sp8(cK3, Us), sp8(cJp, Us)
Zv = nullspace(np.vstack([K3v, Jpv])); Zs = nullspace(np.vstack([K3s, Jps]))
print("   zero-weight spaces of (K3, J'): in 8_v dim", Zv.shape[1], "signature", sig(Zv.T @ eta8 @ Zv),
      "; in 8_s dim", Zs.shape[1], "signature", sig(Zs.T @ BS @ Zs))
res = []
for sv in (+1, -1):
    for ss in (+1, -1):
        wv_, vv_ = np.linalg.eigh(Zv.T @ eta8 @ Zv); ws_, vs_ = np.linalg.eigh(Zs.T @ BS @ Zs)
        v = Zv @ vv_[:, np.argmax(sv * wv_)]; s = Zs @ vs_[:, np.argmax(ss * ws_)]
        res.append(analyse(v, s, "adapted, sign<v,v> = %+d, sign<s,s> = %+d" % (sv, ss)))
rng = np.random.default_rng(20261119)
for t in range(2):
    res.append(analyse(rng.normal(size=8), rng.normal(size=8), "random %d" % t))
chk("P6a every such stabiliser has dimension 14, closes, and has trace-form signature (8,6) = split G_2",
    all(r[0] == 14 and r[1] and r[2] == (8, 6, 0) for r in res))
chk("P6b each 8 -> 7 + 1 (one invariant vector, commutant of dimension 2)", all(r[3] == [1, 1, 1] and r[4] == [2, 2, 2] for r in res))
chk("P6c g is never inside K (dim g ^ K <= 6 < 14)", all(r[5] <= 6 for r in res))
chk("P6d g meets the Lorentz algebra in at most the boost (dim <= 1)", all(r[6] <= 1 for r in res))
chk("P8b adapted choices: the boost K3 and J' both lie in g (a triality-fixed torus)", all(r[7] and r[8] for r in res[:4]))

# ------------------------------------------------------------------------------------------------------------------
print("\n5. Commutants on the 16")
def comm_dim(gens):
    rows = [np.kron(np.eye(16), X) - np.kron(X.T, np.eye(16)) for X in gens]
    return nullspace(np.vstack(rows)).shape[1]
Kg = [on16(SG[p]) for i, p in enumerate(pairs) if ink[i] > 0.5]
Lg = [on16(spin(D)) for D in LD.values()]
S44 = [on16(SG[p]) for p in p44]
dK, dKL, d44, d442 = comm_dim(Kg), comm_dim(Kg + Lg), comm_dim(S44), comm_dim(S44 + [on16(SG[(0, 1)])])
print("   complex dimension of the commutant on the 16: of K:", dK, "; of K + Lorentz:", dKL, "; of so(4,4):", d44, "; of so(4,4)+so(2):", d442)
chk("P7 commutant of K and Lorentz on the 16 is the scalars", dKL == 1)
chk("   commutant of so(4,4) on the 16 is 2-dimensional (8_s and 8_c inequivalent: no map between the halves)", d44 == 2)
# does K preserve the splitting P + complement?  no: only its so(2) x so(4) x so(4) part does
stabK = [i for i, p in enumerate(pairs) if ink[i] > 0.5 and in44so2[i] > 0.5]
print("   dim K = %d; dim of K ^ (so(4,4)+so(2)) = %d (= so(2)+so(4)+so(4)); so(2)_P lies in K: %s" %
      (int(ink.sum()), len(stabK), bool(ink[i01] > 0.5)))
chk("   the so(2) that tells the three eights apart (charges 0, +1/2, -1/2) lies in K", ink[i01] > 0.5)

# ------------------------------------------------------------------------------------------------------------------
print("\n6. Lorentz-blindness: a second null covector k2 gives a different (4,4) space")
k2 = np.array([1.0, 1, 0, 0]); n2 = np.array([1.0, -1, 0, 0])
P2 = np.array([coords(sy(e[2], e[2]) - sy(e[3], e[3])), coords(2 * sy(e[2], e[3]))])
comp2 = nullspace(P2 @ Gfull)
print("   dim(complement(k) ^ complement(k2)) =", 16 - rank(np.hstack([comp, comp2])), " (8 would mean the same subspace)")
chk("   the (4,4) space depends on k", 16 - rank(np.hstack([comp, comp2])) < 8)
# null rotation fixing k moves n, hence P
A = asym(0, 1) + asym(3, 1) * (1.0)     # candidate null rotation; test that it fixes k up to scale
for sgn in (+1, -1):
    A = asym(0, 1) + sgn * asym(3, 1)
    if np.allclose((eta @ A).T @ k, 0) or rank(np.vstack([(eta @ A).T @ k, k])) == 1:
        D = lor(A); break
moves = not np.allclose(D[2:, :2], 0)
print("   a null rotation in the little group of k maps P out of itself:", moves)
chk("   the splitting P + (4,4) is not preserved by the little group of k (needs the extra choice of n)", moves)

print("\nSUMMARY: %d checks, %d pass" % (len(checks), sum(o for _, o in checks)))
for nm, o in checks:
    if not o: print("   FAILED:", nm)
