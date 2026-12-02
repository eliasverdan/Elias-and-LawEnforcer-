"""S3-a (vacuum-bit loop, iteration 3), part 1: the 126 of SO(6,4), the components of Sym^2(126), contraction
invariants, the cone points and the closed-orbit representatives.

Post-hoc scoping computation, not pre-registered (no record verdict rests on it). Seed (ITER_02 §5, S3-a): "Does a
bounded, orbit-selecting invariant quartic beyond Q2 exist? Compute the entangled cone point's stabiliser." Kill: no
orbit-selecting bounded quartic, or D5 not the closed-orbit maximum. The boundedness and Hessian tests are in the
companion s3a_projectors.py; this script supplies the set-up checks, the count of invariants, and the representatives.

Set-up.
 - The 126: the Hodge-star eigenspace (eta = diag(1^6, -1^4); star^2 = -1 on 5-forms) that contains the D5 form of
   michel_fibre_group.py (dz1^dz2^dz3^dw1^dw2). Basis b_I = (e_I + beta_I e_{I^c})/sqrt2 over the 126 subsets I with
   0 in I; Q2 = sum eta_I |Delta_I|^2 is diagonal there, Q2(b_I) = eta_I (66 positive, 60 negative).
 - The number of independent Hermitian (2,2) quartic invariants is dim End_G(Sym^2(126)), the number of components
   of Sym^2(126) (multiplicity-free), counted by the Casimir (Arnoldi on Sym^2).
 - Cheap contraction invariants: Q2^2; |P_k|^2_eta with P_k[A;B] = sum_C eta_C Delta_{AC} Delta_{BC} (the
   Delta-Delta contractions, k = 1..4); T_k = tr((D_A M_k)^2) with M_k[A;B] = sum_C eta_C Delta_{AC} conj(Delta_{BC}).
   Cross-checked against the projector invariants J_R of s3a_projectors.py (moment formula, copied).
 - The cone points: H = w w^T with w in (4bar,1,2) = C^4 (x) C^2, product or maximally entangled, mapped to the 126 by
   the Cl(6,4) bilinear psi^T C Gamma^{a1..a5} psi.
Run log: run 1 had the conjugate basis (beta sign) and only these contraction patterns (span 3 of 4); its log is
s3a_quartics_run1_output_basis_bug.txt, and its stabilisers and competitor rows (computed on the 252-vectors, not via
the basis) stand. Run 2 added all 21 dense contraction patterns; it printed the Casimir count and was stopped because
each dense pattern took about 0.4 s (log kept; its K2 failed only on two mislabelled highest weights, fixed here).
"""
import os
import sys
import itertools
import math
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(SR, 'scripts', '_deps'))
import numpy as np                      # noqa: E402

rng = np.random.default_rng(20261017)
checks = []
T0 = time.time()


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


N = 10
ETA = np.array([1] * 6 + [-1] * 4)


def psign(seq):
    a = list(seq)
    s = 1
    for i in range(len(a)):
        for j in range(len(a) - 1 - i):
            if a[j] > a[j + 1]:
                a[j], a[j + 1] = a[j + 1], a[j]
                s = -s
    return s


SUB = {k: list(itertools.combinations(range(N), k)) for k in range(6)}
IDX = {k: {s: i for i, s in enumerate(SUB[k])} for k in range(6)}
ETAS = {k: np.array([int(np.prod(ETA[list(s)])) if s else 1 for s in SUB[k]]) for k in range(6)}

# ---------------------------------------------------------------- the Hodge star and the 126
STAR = np.zeros((252, 252))
for I in SUB[5]:
    Ic = tuple(sorted(set(range(N)) - set(I)))
    STAR[IDX[5][Ic], IDX[5][I]] = psign(I + Ic) * ETAS[5][IDX[5][I]]
check("H1 star^2 = -1 on 5-forms in signature (6,4)", np.allclose(STAR @ STAR, -np.eye(252)))


def form_from_vectors(vecs):
    out = np.zeros(252, complex)
    for I in SUB[5]:
        out[IDX[5][I]] = np.linalg.det(np.array([[v[i] for i in I] for v in vecs]))
    return out


def e(i):
    v = np.zeros(N, complex)
    v[i] = 1
    return v


dz = [e(0) + 1j * e(1), e(2) + 1j * e(3), e(4) + 1j * e(5)]
dw = [e(6) + 1j * e(7), e(8) + 1j * e(9)]
D5 = form_from_vectors(dz + dw)
lamD5 = (D5.conj() @ STAR @ D5) / (D5.conj() @ D5)
check("H2 D5 is a star eigenvector", np.allclose(STAR @ D5, lamD5 * D5), f"eigenvalue {lamD5:.3f}")
lam = 1j if lamD5.imag > 0 else -1j
reps0 = [I for I in SUB[5] if 0 in I]
B = np.zeros((252, 126), complex)
QD = np.zeros(126)
for j, I in enumerate(reps0):
    Ic = tuple(sorted(set(range(N)) - set(I)))
    s = STAR[IDX[5][Ic], IDX[5][I]]
    B[IDX[5][I], j] = 1 / math.sqrt(2)
    B[IDX[5][Ic], j] = -lam * s / math.sqrt(2)          # STAR b = lam b needs beta = -lam s
    QD[j] = ETAS[5][IDX[5][I]]
check("H3 the 126 basis: STAR B = lam B, B orthonormal, Q2 diagonal with 66 + / 60 -",
      np.allclose(STAR @ B, lam * B) and np.allclose(B.conj().T @ B, np.eye(126))
      and (QD > 0).sum() == 66 and (QD < 0).sum() == 60)


# ---------------------------------------------------------------- so(6,4) on 5-forms
def gen_vec(a, b):
    X = np.zeros((N, N))
    X[a, b] = ETA[b]
    X[b, a] = -ETA[a]
    return X


def act5(X):
    M = np.zeros((252, 252))
    for I in SUB[5]:
        col = IDX[5][I]
        for pos, i in enumerate(I):
            for j in range(N):
                if X[j, i] == 0:
                    continue
                new = list(I)
                new[pos] = j
                if len(set(new)) < 5:
                    continue
                M[IDX[5][tuple(sorted(new))], col] += psign(new) * X[j, i]
    return M


GENS = [(a, b) for a in range(N) for b in range(a + 1, N)]
A5 = {g: act5(gen_vec(*g)) for g in GENS}
check("H4 every so(6,4) generator commutes with star", all(np.allclose(A5[g] @ STAR, STAR @ A5[g]) for g in GENS))
COMPACT = [g for g in GENS if (g[0] < 6) == (g[1] < 6)]
NONCOMPACT = [g for g in GENS if (g[0] < 6) != (g[1] < 6)]


def stab_dim(w, gens):
    cols = [A5[g] @ w for g in gens]
    M = np.array([np.concatenate([c.real, c.imag]) for c in cols]).T
    sv = np.linalg.svd(M, compute_uv=False)
    return len(gens) - int((sv > 1e-9 * max(1.0, sv[0])).sum())


def moment_p(w):
    """Kempf-Ness: the noncompact part of the moment map, <X w, w>_Euclid for X in p."""
    return np.array([np.real(np.vdot(w, A5[g] @ w)) for g in NONCOMPACT])


# ---------------------------------------------------------------- the Casimir count of Sym^2(126)
X126 = {g: B.conj().T @ A5[g] @ B for g in GENS}
WG = {g: ETA[g[0]] * ETA[g[1]] for g in GENS}
Cvec = sum(WG[g] * gen_vec(*g) @ gen_vec(*g) for g in GENS)
C126 = sum(WG[g] * X126[g] @ X126[g] for g in GENS)
cv, c126 = Cvec[0, 0], C126[0, 0]
check("K1 the quadratic Casimir is scalar on the 10 and on the 126",
      np.allclose(Cvec, cv * np.eye(N)) and np.allclose(C126, c126 * np.eye(126)),
      f"C(10) = {cv:.4g}, C(126) = {c126.real:.4g} (ratio {c126.real / cv:.4f}; SO(10): 25/9 = {25 / 9:.4f})")


def cas_sym2(V):
    out = np.zeros_like(V)
    for g in GENS:
        Xg = X126[g]
        W = Xg @ V + V @ Xg.T
        out += WG[g] * (Xg @ W + W @ Xg.T)
    return out


V0 = rng.normal(size=(126, 126)) + 1j * rng.normal(size=(126, 126))
V0 = V0 + V0.T
Q = [V0 / np.linalg.norm(V0)]
Hk = np.zeros((10, 9), complex)
m = 9
for j in range(9):
    W = cas_sym2(Q[j])
    for i in range(j + 1):
        Hk[i, j] = np.vdot(Q[i], W)
        W = W - Hk[i, j] * Q[i]
    Hk[j + 1, j] = np.linalg.norm(W)
    if Hk[j + 1, j].real < 1e-8 * np.abs(Hk[:j + 1, :j + 1]).max():
        m = j + 1
        break
    Q.append(W / Hk[j + 1, j])
ratios = np.sort(np.linalg.eigvals(Hk[:m, :m]).real / cv)        # run 3 omitted the "/ cv" and failed K2
print(f"Casimir on Sym^2(126): Krylov space closes at dimension {m}; eigenvalues / C(10) = "
      f"{np.array2string(ratios, precision=4)}")
RHO = np.array([4, 3, 2, 1, 0])


def so10_dim(l):
    lr = np.array(l, float) + RHO
    num = den = 1.0
    for i in range(5):
        for j in range(i + 1, 5):
            num *= (lr[i] ** 2 - lr[j] ** 2)
            den *= (RHO[i] ** 2 - RHO[j] ** 2)
    return round(num / den)


cand = {(2, 0, 0, 0, 0): None, (2, 1, 1, 1, 1): None, (2, 2, 2, 0, 0): None, (2, 2, 2, 2, 2): None,
        (2, 1, 1, 0, 0): None, (2, 2, 2, 1, 1): None, (2, 2, 1, 1, 0): None}
casv = {l: (np.dot(l, l) + 2 * np.dot(l, RHO)) / 9 for l in cand}
print("   SO(10) highest weights, dimension, C/C(10):",
      "; ".join(f"{l} {so10_dim(l)} {v:.4f}" for l, v in casv.items()))
match = sorted(so10_dim(l) for l, v in casv.items() if np.min(np.abs(ratios - v)) < 1e-6 and
               l in ((2, 0, 0, 0, 0), (2, 1, 1, 1, 1), (2, 2, 2, 0, 0), (2, 2, 2, 2, 2)))
check("K2 Sym^2(126) = 54 + 1050 + 2772 + 4125 (four Casimir eigenvalues; dimensions add to 126*127/2 = 8001)",
      m == 4 and match == [54, 1050, 2772, 4125] and sum(match) == 126 * 127 // 2, f"{match}")


# ---------------------------------------------------------------- invariants
def contraction_tables(k):
    rows, cols, tgt, sg = [], [], [], []
    for A in SUB[5 - k]:
        for C in SUB[k]:
            if set(A) & set(C):
                continue
            seq = A + C
            rows.append(IDX[5 - k][A])
            cols.append(IDX[k][C])
            tgt.append(IDX[5][tuple(sorted(seq))])
            sg.append(psign(seq))
    return np.array(rows), np.array(cols), np.array(tgt), np.array(sg, float)


TAB = {k: contraction_tables(k) for k in range(1, 5)}


def Xk(Delta, k):
    r, c, t, s = TAB[k]
    X = np.zeros((len(SUB[5 - k]), len(SUB[k])), complex)
    X[r, c] = s * Delta[t]
    return X


def cheap_invariants(Delta):
    """[Q2^2, |P_1|^2..|P_4|^2, T_1..T_4]; Delta a 252-vector in the 126."""
    q2 = float(np.real(np.sum(ETAS[5] * np.abs(Delta) ** 2)))
    out = [q2 * q2]
    Ts = []
    for k in range(1, 5):
        X = Xk(Delta, k)
        eC, eA = ETAS[k], ETAS[5 - k]
        P = (X * eC) @ X.T
        out.append(float(np.real(np.sum(np.outer(eA, eA) * np.abs(P) ** 2))))
        M = (X * eC) @ X.conj().T
        DM = eA[:, None] * M
        Ts.append(float(np.real(np.trace(DM @ DM))))
    return np.array(out + Ts), q2


NAMES_INV = ['Q2^2'] + [f'|P{k}|^2' for k in range(1, 5)] + [f'T{k}' for k in range(1, 5)]
CVAL = {'54': -20.0, '1050': -36.0, '4125': -48.0, '2772': -60.0}
LAG = {}
for R in CVAL:
    poly = np.array([1.0])
    for R2, c2 in CVAL.items():
        if R2 != R:
            poly = np.convolve(poly, np.array([1.0, -c2])) / (CVAL[R] - c2)
    LAG[R] = poly[::-1]
W2 = np.outer(QD, QD)


def J_proj(c):
    """the projector invariants of s3a_projectors.py (moment formula, copied)."""
    V = np.outer(c, c)
    CV1 = cas_sym2(V)
    CV2 = cas_sym2(CV1)
    h = lambda U, Vv: np.sum(W2 * U.conj() * Vv)
    mm = [h(V, V), h(V, CV1), h(CV1, CV1), h(CV1, CV2)]
    return np.array([float(np.real(sum(LAG[R][k] * mm[k] for k in range(4)))) for R in ('54', '1050', '4125', '2772')])


ok = True
for trial in range(3):
    D = B @ (rng.normal(size=126) + 1j * rng.normal(size=126))
    base = np.abs(cheap_invariants(D)[0]).max()
    for g in [GENS[i] for i in rng.choice(len(GENS), 6, replace=False)]:
        eps = 1e-6
        d1 = cheap_invariants(D + eps * (A5[g] @ D))[0]
        d0 = cheap_invariants(D - eps * (A5[g] @ D))[0]
        ok &= np.max(np.abs(d1 - d0)) / (2 * eps) < 1e-5 * base
check("I1 the nine contraction quartics are so(6,4)-invariant (first-order variation < 1e-5 relative)", ok)
pts = [rng.normal(size=126) + 1j * rng.normal(size=126) for _ in range(24)]
Cm = np.array([cheap_invariants(B @ c)[0] for c in pts])
Jm = np.array([J_proj(c) for c in pts])
coef, *_ = np.linalg.lstsq(Jm, Cm, rcond=None)
resid = np.abs(Jm @ coef - Cm).max() / np.abs(Cm).max()
print("each contraction invariant in the projector basis (rows J_54, J_1050, J_4125, J_2772):")
for i, nm in enumerate(NAMES_INV):
    print(f"   {nm:7s} = " + " + ".join(f"{coef[r, i]:+.5f} J_{R}" for r, R in enumerate(('54', '1050', '4125', '2772'))))
check("I2 every contraction invariant lies in the span of the four projector invariants (residual < 1e-9)",
      resid < 1e-9, f"residual {resid:.1e}")
rk_cheap = np.linalg.matrix_rank(Cm / np.abs(Cm).max(axis=0), tol=1e-8)
check("I3 the contraction invariants alone span only 3 of the 4 dimensions (run 1's finding)", rk_cheap == 3,
      f"rank {rk_cheap}")
check("I4 |P_4|^2 is a multiple of J_54 (P_4 is the 54 projection)",
      np.allclose(coef[[1, 2, 3], 4], 0, atol=1e-8 * np.abs(coef[:, 4]).max()))

# ---------------------------------------------------------------- Cl(6,4), the cone points
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]])
s3 = np.array([[1, 0], [0, -1]], complex)
i2 = np.eye(2)


def kron_all(ms):
    out = np.array([[1.0 + 0j]])
    for mm_ in ms:
        out = np.kron(out, mm_)
    return out


gam = []
for kk in range(5):
    for sm in (s1, s2):
        gam.append(kron_all([s3] * kk + [sm] + [i2] * (4 - kk)))
G = [gam[a] * (1 if a < 6 else 1j) for a in range(N)]
check("C1 Cl(6,4): {Gamma_a, Gamma_b} = 2 eta_ab",
      all(np.allclose(G[a] @ G[b] + G[b] @ G[a], 2 * (ETA[a] if a == b else 0) * np.eye(32))
          for a in range(N) for b in range(N)))
sig3 = [np.real(np.diag(kron_all([i2] * kk + [s3] + [i2] * (4 - kk)))) for kk in range(5)]
SIXTEEN = [n for n in range(32) if np.prod([sig3[kk][n] for kk in range(5)]) > 0]
weights = {n: (0.5 * sig3[0][n], 0.5 * sig3[1][n], 0.5 * sig3[2][n], -0.5 * sig3[3][n], -0.5 * sig3[4][n])
           for n in range(32)}
Gup = [ETA[a] * G[a] for a in range(N)]
Cmat = None
for eps_c in (1, -1):
    Mbig = np.vstack([np.kron(G[a].T, np.eye(32)) - eps_c * np.kron(np.eye(32), G[a].T) for a in range(N)])
    _, sv_, vh = np.linalg.svd(Mbig)
    if sv_[-1] < 1e-9:
        Ccand = vh[-1].conj().reshape(32, 32, order='F')
        G5 = Gup[0] @ Gup[1] @ Gup[2] @ Gup[3] @ Gup[4]
        blk = (Ccand @ G5)[np.ix_(SIXTEEN, SIXTEEN)]
        if np.allclose(blk, blk.T) and np.abs(blk).max() > 1e-9:
            Cmat = Ccand
            break
check("C2 a charge conjugation with a symmetric 5-form bilinear on the 16 exists", Cmat is not None)
GI = {}
for I in SUB[5]:
    M = np.eye(32, dtype=complex)
    for a in I:
        M = M @ Gup[a]
    GI[I] = Cmat @ M


def bilinear(psi):
    return np.array([psi @ GI[I] @ psi for I in SUB[5]])


def weight_vec(x):
    for n in SIXTEEN:
        if np.allclose(weights[n], x):
            v = np.zeros(32, complex)
            v[n] = 1
            return v
    raise ValueError(x)


h = 0.5
Dprod = bilinear(weight_vec((h, h, -h, h, -h)))
Dent = bilinear(weight_vec((h, h, -h, h, -h)) + weight_vec((-h, -h, -h, -h, h)))
check("C3 the product and entangled cone points lie in the chosen 126",
      np.allclose(STAR @ Dprod, lam * Dprod) and np.allclose(STAR @ Dent, lam * Dent))
sp_full, sp_ps = stab_dim(Dprod, GENS), stab_dim(Dprod, COMPACT)
se_full, se_ps = stab_dim(Dent, GENS), stab_dim(Dent, COMPACT)
print(f"stabilisers: product (D5-type) so(6,4) {sp_full}, PS {sp_ps};  entangled so(6,4) {se_full}, PS {se_ps}")
check("C4 the product cone point is D5-type: stabilisers 24 and 12, and pure (|P_k|^2 = 0)",
      sp_full == 24 and sp_ps == 12 and np.allclose(cheap_invariants(Dprod)[0][1:5], 0, atol=1e-9))
check("C5 the entangled cone point's PS stabiliser is the record's 9 (stage-4 s6)", se_ps == 9)
check("C6 the entangled cone point's orbit is closed (noncompact moment map zero)",
      np.linalg.norm(moment_p(Dent)) < 1e-10 * np.linalg.norm(Dent) ** 2)
print(f"S3-a item: the entangled cone point's so(6,4) stabiliser has dimension {se_full}")

# ---------------------------------------------------------------- representatives
plane = form_from_vectors([e(1), e(2), e(3), e(4), e(5)])
vvol = form_from_vectors([e(0), e(6), e(7), e(8), e(9)])
comp = {'D5': D5, 'entangled cone point': Dent,
        'decuplet, S invertible': form_from_vectors(dz + [e(6), e(7)]) + form_from_vectors(dz + [e(8), e(9)])}
for sgn in (1, -1):
    wv = plane + sgn * 1j * vvol
    if np.allclose(STAR @ wv, lam * wv):
        comp['real sextet'] = wv
check("C7 the representatives lie in the chosen 126", all(np.allclose(STAR @ wv, lam * wv) for wv in comp.values()))
print("\nrepresentative            |mu_p|/|x|^2  so(6,4)  PS    Q2      J_R/Q2^2 (54, 1050, 4125, 2772)")
for nm, wv in comp.items():
    q2 = float(np.sum(ETAS[5] * np.abs(wv) ** 2))
    jj = J_proj(B.conj().T @ wv) / q2 ** 2
    print(f"   {nm:24s} {np.linalg.norm(moment_p(wv)) / np.linalg.norm(wv) ** 2:9.2e}   {stab_dim(wv, GENS):3d}  "
          f"{stab_dim(wv, COMPACT):3d}  {q2:+8.3f}   " + "  ".join(f"{x:+.4f}" for x in jj))
print("""
[A] D5 is the closed-orbit maximum. The stabiliser of a closed real orbit is reductive, and its complexification is a
reductive subalgebra of so(10,C) fixing a non-zero vector of 126 + 126bar. Those of dimension > 24 lie in so(9),
so(8) + so(2) or gl(5): so(8) fixes nothing in Lambda^5 (its invariants sit in Lambda^0 and Lambda^8 of the 8), and the
centre of gl(5) acts on the SU(5)-singlet lines of 126 and 126bar with charges -10 and +10. So 24 is the maximum, and
among real forms of sl(5,C) only su(3,2) embeds in so(6,4) (su(5) would need a compact subgroup of dimension 24 > 21;
su(4,1) and sl(5,R) need signatures (8,2) and (5,5)). D5's orbit is the only closed orbit with a 24-dimensional
stabiliser.""")
print(f"\n{sum(checks)}/{len(checks)} checks passed  ({time.time() - T0:.0f} s)")
