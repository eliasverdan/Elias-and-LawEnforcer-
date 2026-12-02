"""Referee check of the sign tables: H10 note sec. 3 and min-max note sec. 3. Independent code (ref_common.py).

S1  Lambda^2 V and Lambda^4 V realised as Clifford elements on the Weyl 16 (the su(8,8) real form: (1/2) G_a G_b and
    (i/2) G_I). Norm N(X) = -tr(X^2)/4 (the Killing-form sign; equals the eta-norm prod eta_a on coordinate forms).
    PS decomposition by ad-Casimirs of su(4), su(2)_+, su(2)_- on End(16); signature of N on each piece;
    the commute/anticommute rule with the Krein form A; chi_minus = vol(V4) = +-(P_+ - P_-).
S2  min-max readings, re-derived:
    (a) Lambda^1 V with eta;
    (b) the 126 as Clifford 5-forms that annihilate the 16bar (no Hodge-star code), Hermitian eta-form on coefficients;
    (c) the Krein form A on the 16, on each half, on Sym^2 of each half;
    (d) a third reading: Sym^2(16) = 10 + 126 with the induced form A (x) A, PS pieces and signatures.
Run: py -3.11 -B ref_signs_norms.py > ref_signs_norms_output.txt
"""
import itertools
import numpy as np
from ref_common import Clifford64, V4, V6, ETA, m4, signature

C = Clifford64()
out = []
P = out.append
su4, tp, tm = C.ps_generators()


def blocks_from(c4, cp, cm, herm=True):
    Mx = c4 + 1e2 * cp + 1e4 * cm
    wv, Uv = (np.linalg.eigh(Mx) if herm else np.linalg.eig(Mx))
    keys = np.round(np.real(wv), 6)
    res = []
    for kk in sorted(set(keys)):
        Q = Uv[:, keys == kk]
        Q, _ = np.linalg.qr(Q)
        lab = tuple(round(float(np.mean(np.real(np.diag(np.linalg.pinv(Q) @ M_ @ Q)))), 4) for M_ in (c4, cp, cm))
        res.append((lab, Q))
    return res


# ------------------------------------------------------------------ S1
P("S1  Lambda^2 and Lambda^4 as Clifford elements on the Weyl 16 (V4 = %s)" % V4)
two = list(itertools.combinations(range(10), 2))
four = list(itertools.combinations(range(10), 4))
X2 = [C.r16(0.5 * C.prod(I)) for I in two]
X4 = [C.r16(0.5j * C.prod(I)) for I in four]
rule2 = all(np.isclose(-np.trace(X @ X).real / 4, np.prod(ETA[list(I)])) for X, I in zip(X2, two))
rule4 = all(np.isclose(-np.trace(X @ X).real / 4, np.prod(ETA[list(I)])) for X, I in zip(X4, four))
P(f"  N(X_I) = -tr(X_I^2)/4 equals prod_(a in I) eta_a = (-1)^m4 for all 45 two-forms: {rule2}; all 210 four-forms: {rule4}")
comm_rule = all((np.allclose(X @ C.A, C.A @ X) == (m4(I) % 2 == 0)) and
                (np.allclose(X @ C.A, C.A @ X) or np.allclose(X @ C.A, -C.A @ X)) for X, I in zip(X4, four))
P(f"  four-forms: [X_I, A] = 0 iff m4 even, {{X_I, A}} = 0 iff m4 odd (all 210): {comm_rule}")
in_su88 = all(np.allclose(X.conj().T @ C.A + C.A @ X, 0) for X in X2 + X4)
P(f"  all 255 X_I are A-antiHermitian (in su(8,8)): {in_su88}")


def ps_decompose_real(Xs, tag):
    B = np.array([X.ravel() for X in Xs])           # n x 256
    G = np.real(B.conj() @ B.T)
    Gi = np.linalg.inv(G)

    def rep(T):
        imgs = np.array([(T @ X - X @ T).ravel() for X in Xs])
        return Gi @ np.real(B.conj() @ imgs.T)

    c4 = -sum(rep(T) @ rep(T) for T in su4) / 2.0
    cp = -sum(rep(T) @ rep(T) for T in tp) / 2.0
    cm = -sum(rep(T) @ rep(T) for T in tm) / 2.0
    Nf = np.array([[(-np.trace(X @ Y) / 4).real for Y in Xs] for X in Xs])
    P(f"  {tag}:")
    for lab, Q in blocks_from(c4, cp, cm, herm=True):
        P(f"    labels (C2 su4, j(j+1)_+, j(j+1)_-) {lab}  dim_R {Q.shape[1]:3d}  N-signature {signature(Q.T @ Nf @ Q)}"
          f"  m4 values {sorted(set(m4(I) for I, v in zip(two if len(Xs) == 45 else four, np.abs(Q).sum(axis=1)) if v > 1e-8))}")


ps_decompose_real(X2, "Lambda^2 V (45)")
ps_decompose_real(X4, "Lambda^4 V (210)")
vol4 = C.r16(C.prod(V4))
casp16 = -sum(T @ T for T in tp) / 2.0
P(f"  vol(V4) = G_{tuple(V4)} on the 16 equals A: {np.allclose(vol4, C.A)}; equals -A: {np.allclose(vol4, -C.A)}")
P(f"  su(2)_+ Casimir on the A=+1 half: {np.real(np.trace(C.Wp.conj().T @ casp16 @ C.Wp)) / 8:.4f}; on the A=-1 half: "
  f"{np.real(np.trace(C.Wm.conj().T @ casp16 @ C.Wm)) / 8:.4f}  (A = P_(2,1) - P_(1,2): vol(V4) is the L-R grading)")

# ------------------------------------------------------------------ S2 (a)
P("")
P("S2(a)  Lambda^1 V = V6 + V4 with eta: (6,1,1) on V6, (1,2,2) on V4")
P(f"  eta on V6 = {ETA[V6].tolist()} -> signature (6,0); eta on V4 = {ETA[V4].tolist()} -> signature (0,4)")

# ------------------------------------------------------------------ S2 (b): the 126 as Clifford 5-forms
P("")
P("S2(b)  the 126: complex 5-forms X = sum c_I G_I (on the 32) with X (1 - G11)/2 = 0; Hermitian eta-form on c")
five = list(itertools.combinations(range(10), 5))
F5 = np.array([C.prod(I) for I in five])            # 252 x 32 x 32
F5v = F5.reshape(252, -1)
proj_bar = 0.5 * (np.eye(32) - C.G11)
Mx = np.array([(F @ proj_bar).ravel() for F in F5]).T
u, s, vt = np.linalg.svd(Mx)
null = vt[np.sum(s > 1e-9):].conj()
P(f"  solution space dimension (complex): {null.shape[0]}")
eta5 = np.array([np.prod(ETA[list(I)]) for I in five])


def ad5(T):
    imgs = np.einsum('ij,njk->nik', T, F5) - np.einsum('nij,jk->nik', F5, T)
    return (F5v.conj() @ imgs.reshape(252, -1).T) / 32.0   # column n = coefficients of [T, F_n]


su4_32 = [C.L32[(a, b)] for a, b in itertools.combinations(V6, 2)]
so4_32 = [C.L32[(a, b)] for a, b in itertools.combinations(V4, 2)]
tp32 = [0.5 * (L + L @ C.A32) for L in so4_32]
tm32 = [0.5 * (L - L @ C.A32) for L in so4_32]
N = null.T
Ni = np.linalg.pinv(N)
leak = max(np.linalg.norm(ad5(T) @ N - N @ (Ni @ ad5(T) @ N)) for T in su4_32[:3] + tp32[:2] + tm32[:2])
P(f"  PS preserves the solution space (leak {leak:.1e})")


def cas_on(gens):
    return -sum(np.linalg.matrix_power(Ni @ ad5(T) @ N, 2) for T in gens) / 2.0


c4, cp, cm = cas_on(su4_32), cas_on(tp32), cas_on(tm32)
h5 = N.conj().T @ np.diag(eta5) @ N
for lab, Q in blocks_from(c4, cp, cm, herm=False):
    P(f"    labels {lab}  dim_C {Q.shape[1]:3d}  eta-form signature (+,-,0) {signature(Q.conj().T @ h5 @ Q)}")
P(f"  whole 126: eta-form signature {signature(h5)}")

# ------------------------------------------------------------------ S2 (c)
P("")
P("S2(c)  Krein form A on the 16")
P(f"  A on the 16: {signature(C.A)}; on the A=+1 half: {signature(C.Wp.conj().T @ C.A @ C.Wp)}; on the A=-1 half: "
  f"{signature(C.Wm.conj().T @ C.A @ C.Wm)}")


def sym_basis(d):
    basis = []
    for i in range(d):
        for j in range(i, d):
            v = np.zeros((d, d), complex)
            v[i, j] += 1
            v[j, i] += 1
            basis.append(v / np.linalg.norm(v))
    return basis


for nm, Wh in (("A=+1", C.Wp), ("A=-1", C.Wm)):
    h = Wh.conj().T @ C.A @ Wh
    bs = sym_basis(8)
    H = np.array([[np.trace(b1.conj().T @ h @ b2 @ h.T) for b2 in bs] for b1 in bs])
    P(f"  Sym^2 of the {nm} half (dim_C {len(bs)}): induced form signature {signature(H)}")

# ------------------------------------------------------------------ S2 (d)
P("")
P("S2(d)  Sym^2(16) = 10 + 126 with <S, S'> = tr(S^dag A S' A^T); PS pieces (complex dimensions)")
bs = sym_basis(16)
Bm = np.array([b.ravel() for b in bs])


def rep_sym(T):
    imgs = np.array([(T @ S + S @ T.T).ravel() for S in bs])
    return Bm.conj() @ imgs.T


c4s = -sum(rep_sym(T) @ rep_sym(T) for T in su4) / 2.0
cps = -sum(rep_sym(T) @ rep_sym(T) for T in tp) / 2.0
cms = -sum(rep_sym(T) @ rep_sym(T) for T in tm) / 2.0
Hs = np.array([[np.trace(b1.conj().T @ C.A @ b2 @ C.A.T) for b2 in bs] for b1 in bs])
for lab, Q in blocks_from(c4s, cps, cms, herm=True):
    P(f"    labels {lab}  dim_C {Q.shape[1]:3d}  signature (+,-,0) {signature(Q.conj().T @ Hs @ Q)}")
print("\n".join(out))
