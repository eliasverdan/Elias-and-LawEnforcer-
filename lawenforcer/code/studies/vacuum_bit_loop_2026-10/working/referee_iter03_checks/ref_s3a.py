"""Referee check (iteration 3), S3-a: an independent construction of the 126 of SO(6,4), of the four Hermitian quartic
invariants J_R, and of the boundedness and Hessian certificates.

Independence from s3a_quartics.py / s3a_projectors.py:
  - own exterior-algebra code (bitmask subsets, own signs), own basis of the 126 (QR of the star projector, not the
    script's b_I), the eta-form as a full matrix (not diagonal);
  - J_R from GRAM MOMENTS: with V = D (x) D and K = sum_g w_g X_g (x) X_g on 126 (x) 126,
        m0 = Q2^2, m1 = sum_g w_g <D, X_g D>^2, m2 = sum_gh w_g w_h <X_g D, X_h D>^2,
        m3 = sum_ghk w_g w_h w_k <X_g D, X_h X_k D>^2,  m4 = sum_ghkl w^4 <X_h X_g D, X_l X_k D>^2,
    and J_R = sum_n L_R[n] m_n with K's eigenvalues kappa_R = (C_R - 2 C_126)/2 on Sym^2; m4 checks the spectrum.
    No Sym^2 matrices and no Casimir applications on Sym^2 for the J's.
  - the Hessian at D5 by the same Gram-moment idea on L x = D5 (x) x + x (x) D5 (Hermitian forms in x).
Replays the projector script's null-quadric sample (seed 171026, its own basis used ONLY to map coordinates to
5-forms) to check the four printed certificate points with the referee's J; then draws its own sample.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import itertools
import math
import time
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.optimize import linprog

T0 = time.time()
N = 10
SUBS = [s for s in itertools.combinations(range(N), 5)]
POS = {s: i for i, s in enumerate(SUBS)}


def sort_sign(seq):
    seq = list(seq)
    sgn = 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                sgn = -sgn
    return sgn


def wedge5(vecs):
    """components (on SUBS) of v1^...^v5"""
    M = np.array(vecs)            # 5 x 10
    return np.array([np.linalg.det(M[:, list(s)]) for s in SUBS])


def setup(eta):
    eta = np.array(eta, float)
    etaI = np.array([np.prod(eta[list(s)]) for s in SUBS])
    # Hodge star on components: (*e_I) = sign(I, I^c) eta_I e_{I^c}
    STAR = np.zeros((252, 252))
    for s in SUBS:
        c = tuple(x for x in range(N) if x not in s)
        STAR[POS[c], POS[s]] = sort_sign(s + c) * etaI[POS[s]]
    # generators X_ab of so(eta): X e_b = eta_b? use (X)_{ab} = eta_b, (X)_{ba} = -eta_a
    gens, wts = [], []
    for a in range(N):
        for b in range(a + 1, N):
            X = np.zeros((N, N))
            X[a, b] = eta[b]
            X[b, a] = -eta[a]
            gens.append(X)
            wts.append(eta[a] * eta[b])
    # derivation action on 5-forms: X.(e_i1^..^e_i5) = sum_k e_i1^..^(X e_ik)^..^e_i5, X e_i = sum_j X_ji e_j
    A = []
    for X in gens:
        M = np.zeros((252, 252))
        for s in SUBS:
            for k, i in enumerate(s):
                for j in range(N):
                    if X[j, i] == 0 or (j in s and j != i):
                        continue
                    new = list(s)
                    new[k] = j
                    M[POS[tuple(sorted(new))], POS[s]] += sort_sign(new) * X[j, i]
        A.append(M)
    return dict(eta=eta, etaI=etaI, STAR=STAR, gens=gens, wts=np.array(wts), A=A)


def e(i):
    v = np.zeros(N, complex)
    v[i] = 1
    return v


def build126(Sx, D5):
    lam = (D5.conj() @ Sx['STAR'] @ D5) / (D5.conj() @ D5)
    lam = 1j if lam.imag > 0 else -1j
    P = (np.eye(252) + Sx['STAR'] / lam) / 2           # projector onto star = lam (star^2 = -1)
    assert np.allclose(P @ D5, D5)
    rng = np.random.default_rng(5)
    Qm, R = np.linalg.qr(P @ (rng.normal(size=(252, 126)) + 1j * rng.normal(size=(252, 126))))
    B = Qm[:, :126]
    assert np.allclose(P @ B, B)
    QF = B.conj().T @ np.diag(Sx['etaI']) @ B            # eta-Hermitian form in this basis
    X126 = [B.conj().T @ M @ B for M in Sx['A']]
    return lam, B, QF, X126


# ====================================================================================================================
Sx = setup([1] * 6 + [-1] * 4)
dz = [e(0) + 1j * e(1), e(2) + 1j * e(3), e(4) + 1j * e(5)]
dw = [e(6) + 1j * e(7), e(8) + 1j * e(9)]
D5f = wedge5(dz + dw)
lam, B, QF, X126 = build126(Sx, D5f)
print(f"star^2 = -1: {np.allclose(Sx['STAR'] @ Sx['STAR'], -np.eye(252))};  D5 star eigenvalue {lam}")
ev = np.linalg.eigvalsh(QF)
print(f"eta-form on the 126: signature ({(ev > 1e-9).sum()}, {(ev < -1e-9).sum()})")
inv = max(np.abs(X.conj().T @ QF + QF @ X).max() for X in X126)
cm = max(np.abs(Sx['STAR'] @ M - M @ Sx['STAR']).max() for M in Sx['A'])
print(f"generators: eta-anti-self-adjoint on the 126 to {inv:.1e}; commute with star to {cm:.1e}")
W = Sx['wts']
C10 = sum(w * X @ X for w, X in zip(W, Sx['gens']))
C126 = sum(w * X @ X for w, X in zip(W, X126))
c10, c126 = C10[0, 0], C126[0, 0].real
print(f"Casimir: C(10) = {c10:.6g} (scalar: {np.allclose(C10, c10 * np.eye(10))}),  C(126) = {c126:.6g} "
      f"(scalar: {np.allclose(C126, c126 * np.eye(126))}), ratio {c126 / c10:.6f} (25/9 = {25 / 9:.6f})")
CR = {'54': 20, '1050': 36, '4125': 48, '2772': 60}
KAP = {R: (c10 * v / 9 - 2 * c126) / 2 for R, v in CR.items()}
print("K eigenvalues on Sym^2 (from SO(10) Casimirs):", KAP)
RS = ['54', '1050', '4125', '2772']
LAG = {}
for R in RS:
    poly = np.array([1.0])
    for R2 in RS:
        if R2 != R:
            poly = np.convolve(poly, np.array([1.0, -KAP[R2]])) / (KAP[R] - KAP[R2])
    LAG[R] = poly[::-1]


XARR = np.array(X126)


def herm(u, v):
    return u.conj() @ QF @ v


def moments(c, upto=3):
    """Gram moments of V = c (x) c, c in the 126 (coordinates in B)."""
    U = np.array([X @ c for X in X126])                    # 45 x 126
    Gu = U.conj() @ QF @ U.T                               # <X_g c, X_h c>
    q = herm(c, c).real
    m0 = q * q
    m1 = np.sum(W * (np.array([herm(c, u) for u in U])) ** 2)
    m2 = np.sum(np.outer(W, W) * Gu ** 2)
    out = [m0, m1, m2]
    if upto >= 3:
        # w_hk = X_h X_k c ; <X_g c, X_h X_k c>
        WV = np.einsum('hij,kj->hki', XARR, U)              # 45 x 45 x 126: X_h X_k c
        Wf = WV.reshape(2025, 126)
        G3 = ((U.conj() @ QF) @ Wf.T).reshape(45, 45, 45)    # <X_g c, X_h X_k c>
        m3 = np.einsum('g,h,k,ghk->', W, W, W, G3 ** 2)
        out.append(m3)
        if upto >= 4:
            G4 = Wf.conj() @ QF @ Wf.T
            ww = np.outer(W, W).reshape(2025)
            m4 = np.sum(np.outer(ww, ww) * G4 ** 2)
            out.append(m4)
    return np.array(out), q


def Jvec(c):
    m, q = moments(c, 3)
    return {R: float(np.real(sum(LAG[R][k] * m[k] for k in range(4)))) for R in RS}, q


# ---- the spectrum check with m4
rng = np.random.default_rng(42)
worst = 0
for _ in range(3):
    c = rng.normal(size=126) + 1j * rng.normal(size=126)
    m, q = moments(c, 4)
    J = {R: np.real(sum(LAG[R][k] * m[k] for k in range(4))) for R in RS}
    pred4 = sum(J[R] * KAP[R] ** 4 for R in RS)
    worst = max(worst, abs(pred4 - m[4].real) / abs(m[4]))
    imag = max(abs(np.imag(x)) for x in m) / abs(m[0])
print(f"K has exactly the four eigenvalues on V = c(x)c: |sum J_R kappa_R^4 - m4|/|m4| <= {worst:.1e}; "
      f"moments real to {imag:.1e}")
# dimensions of the eigenspaces from traces on Sym^2: tr_Sym2(K^n) = (1/2)[tr(K^n) + tr(K^n o swap)]
t1 = 0.5 * sum(w * (np.trace(X) ** 2 + np.trace(X @ X)) for w, X in zip(W, X126))
t2 = 0.0
for g in range(45):
    for hh in range(45):
        P_ = X126[g] @ X126[hh]
        t2 += W[g] * W[hh] * (np.trace(P_) ** 2 + np.trace(P_ @ P_))
t2 *= 0.5
Mlin = np.array([[1, 1, 1, 1], [KAP[R] for R in RS], [KAP[R] ** 2 for R in RS]], float)
pred = Mlin @ np.array([54, 1050, 4125, 2772])
print(f"traces on Sym^2: dim 8001 (= 126*127/2), tr K = {t1.real:.4f} (predicted by 54+1050+4125+2772: {pred[1]:.1f}), "
      f"tr K^2 = {t2.real:.4f} (predicted {pred[2]:.1f})")

# ---- representatives
def coords(form):
    c = B.conj().T @ form
    assert np.allclose(B @ c, form, atol=1e-9), "not in the 126"
    return c


plane = wedge5([e(1), e(2), e(3), e(4), e(5)])
vvol = wedge5([e(0), e(6), e(7), e(8), e(9)])
sext = [w for w in (plane + 1j * vvol, plane - 1j * vvol) if np.allclose(Sx['STAR'] @ w, lam * w)][0]
dec = wedge5(dz + [e(6), e(7)]) + wedge5(dz + [e(8), e(9)])


# the entangled cone point from Cl(6,4): own gamma matrices (different ordering from the script)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0 + 0j, -1.0]); I2 = np.eye(2)


def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m_ in ms:
        out = np.kron(out, m_)
    return out


# Gamma_{2k} = s3^(x)k (x) s1 (x) 1, Gamma_{2k+1} = s3^(x)k (x) s2 (x) 1 (Euclidean Cl(10)), then i on e6..e9
GE = []
for k in range(5):
    pre = [s3] * k
    post = [I2] * (4 - k)
    GE.append(kron(*(pre + [s1] + post)))
    GE.append(kron(*(pre + [s2] + post)))
G = [GE[a] * (1 if Sx['eta'][a] > 0 else 1j) for a in range(N)]
assert all(np.allclose(G[a] @ G[b] + G[b] @ G[a], 2 * (Sx['eta'][a] if a == b else 0) * np.eye(32))
           for a in range(N) for b in range(N))
# Cartan: rotation generators in the planes (2k, 2k+1): sigma_k = (i/2) GE_{2k} GE_{2k+1} -> diag(s3) on slot k
H = [np.real(np.diag(kron(*([I2] * k + [s3] + [I2] * (4 - k))))) / 2 for k in range(5)]
chir = np.prod(np.array([2 * h for h in H]), axis=0)
# charge conjugation: C G_a C^-1 = eps G_a^T ; find by null space; keep the one with symmetric 5-form on a chirality block
Gup = [Sx['eta'][a] * G[a] for a in range(N)]
OPTS = []
for eps in (1, -1):
    M = np.vstack([np.kron(G[a].T, np.eye(32)) - eps * np.kron(np.eye(32), G[a].T) for a in range(N)])
    u, sv, vh = np.linalg.svd(M)
    if sv[-1] < 1e-9:
        cand = vh[-1].conj().reshape(32, 32, order='F')
        for ch in (1, -1):
            idx = np.where(chir == ch)[0]
            blk = (cand @ Gup[0] @ Gup[1] @ Gup[2] @ Gup[3] @ Gup[4])[np.ix_(idx, idx)]
            if np.abs(blk).max() > 1e-9 and np.allclose(blk, blk.T):
                OPTS.append((cand, ch))


def bil_with(psi, Cm):
    out = np.zeros(252, complex)
    for s in SUBS:
        M = np.eye(32, dtype=complex)
        for a in s:
            M = M @ Gup[a]
        out[POS[s]] = psi @ Cm @ M @ psi
    return out


Cc = CH = None
for cand, ch in OPTS:
    n0 = int(np.where(chir == ch)[0][0])
    v = np.zeros(32, complex); v[n0] = 1
    F = bil_with(v, cand)
    if np.abs(F).max() > 1e-9 and np.allclose(Sx['STAR'] @ F, lam * F):
        Cc, CH = cand, ch
        break
print(f"charge conjugations found: {len(OPTS)} (C, chirality) options; chosen chirality {CH} lands in the 126 of D5")


def bil(psi):
    return bil_with(psi, Cc)


def wvec(x):
    for n in range(32):
        if chir[n] == CH and all(abs(H[k][n] - x[k]) < 1e-9 for k in range(5)):
            v = np.zeros(32, complex); v[n] = 1
            return v
    return None


cands = [tuple(H[k][n] for k in range(5)) for n in range(32) if chir[n] == CH]
ent = None
for x1, x2 in itertools.combinations(cands, 2):
    if abs(x1[3] + x1[4]) > 1e-9 or abs(x2[3] + x2[4]) > 1e-9:          # x4 = -x5: SU(2)_L singlet: (4bar,1,2)
        continue
    if np.allclose(x1[3:], x2[3:]) or np.allclose(x1[:3], x2[:3]):      # different SU(2)_R and SU(4) weights
        continue
    F = bil(wvec(x1) + wvec(x2))
    if np.abs(F).max() > 1e-9 and np.allclose(Sx['STAR'] @ F, lam * F):
        ent, ent_w = F, (x1, x2)
        break
print("entangled cone point: weights", ent_w)
prod_pt = bil(wvec(ent_w[0]))


def stab(form, Sx_, idxs=None):
    A = Sx_['A'] if idxs is None else [Sx_['A'][i] for i in idxs]
    cols = [M @ form for M in A]
    Mt = np.array([np.concatenate([c.real, c.imag]) for c in cols]).T
    sv = np.linalg.svd(Mt, compute_uv=False)
    return len(A) - int((sv > 1e-9 * max(1, sv[0])).sum())


GL = [(a, b) for a in range(N) for b in range(a + 1, N)]
COMP = [i for i, (a, b) in enumerate(GL) if (a < 6) == (b < 6)]
NONC = [i for i, (a, b) in enumerate(GL) if (a < 6) != (b < 6)]


def moment_p(form):
    return np.array([np.real(np.vdot(form, Sx['A'][i] @ form)) for i in NONC])


print("\nrepresentative           so(6,4)  PS  |mu_p|/|x|^2   Q2        J_R/Q2^2 (54, 1050, 4125, 2772)")
for nm, f in (('D5', D5f), ('product cone point', prod_pt), ('entangled cone point', ent),
              ('decuplet, S invertible', dec), ('real sextet', sext)):
    c = coords(f)
    J, q = Jvec(c)
    print(f"   {nm:24s} {stab(f, Sx):3d}   {stab(f, Sx, COMP):3d}   {np.linalg.norm(moment_p(f)) / np.linalg.norm(f) ** 2:9.1e}"
          f"   {q:+8.3f}   " + "  ".join(f"{J[R] / q ** 2:+.5f}" for R in RS))

# ---- replay of the projector script's null-quadric sample (seed 171026)
# its basis: b_I = (e_I - lam s e_{I^c})/sqrt2 for the 126 subsets I containing 0 (used only to map coordinates)
STARs = Sx['STAR']
reps0 = [s for s in SUBS if 0 in s]
Bs = np.zeros((252, 126), complex)
QDs = np.zeros(126)
for j, s in enumerate(reps0):
    cpl = tuple(x for x in range(N) if x not in s)
    sg = STARs[POS[cpl], POS[s]]
    Bs[POS[s], j] = 1 / math.sqrt(2)
    Bs[POS[cpl], j] = -lam * sg / math.sqrt(2)
    QDs[j] = Sx['etaI'][POS[s]]
assert np.allclose(STARs @ Bs, lam * Bs)
c0s = Bs.conj().T @ D5f
POSm = QDs > 0
rr = np.random.default_rng(171026)
_ = rr.normal(size=(126, 126)); _ = rr.normal(size=(126, 126))      # U
_ = rr.normal(size=(126, 126)); _ = rr.normal(size=(126, 126))      # Vt
_ = rr.normal(size=126); _ = rr.normal(size=126)                    # the A3 point
NS, NSpts = [], []
t1 = time.time()
while len(NS) < 500:
    cc = rr.normal(size=126) + 1j * rr.normal(size=126)
    mode = rr.integers(4)
    if mode == 1:
        cc = cc * np.where(POSm, rr.uniform(0.2, 3.0), 1.0)
    elif mode == 2:
        cc = cc * (rr.uniform(size=126) < rr.uniform(0.05, 0.4))
    elif mode == 3:
        cc = c0s / np.linalg.norm(c0s) + rr.uniform(0.0, 1.0) * cc / np.linalg.norm(cc)
    cp, cmn = cc * POSm, cc * (~POSm)
    if np.linalg.norm(cp) < 1e-12 or np.linalg.norm(cmn) < 1e-12:
        continue
    cc = math.sqrt(abs(np.real(cmn.conj() @ (QDs * cmn)) / np.real(cp.conj() @ (QDs * cp)))) * cp + cmn
    cc = cc / np.linalg.norm(cc)
    form = Bs @ cc
    J, q = Jvec(coords(form))
    NS.append([J[R] for R in RS[:3]] + [J['2772'], q])
    NSpts.append(form)
NS = np.array(NS)
print(f"\nreplayed 500 null-quadric points ({time.time() - t1:.0f} s): max |Q2| = {np.abs(NS[:, 4]).max():.1e}; "
      f"max |sum_R J_R| = {np.abs(NS[:, :4].sum(axis=1)).max():.1e}")
printed = np.array([[-0.0009, -0.00012, 0.00594], [4.18475e-04, 1.12790e-05, 2.37892e-03],
                    [2.84745e-05, 4.26046e-03, 2.18943e-03], [-4.25269e-05, -7.65331e-05, -3.65939e-02]])
for p in printed:
    d = np.abs(NS[:, :3] - p).max(axis=1)
    i = int(np.argmin(d))
    print(f"   printed certificate point {np.array2string(p, precision=5)}: nearest replayed point #{i} "
          f"J = {np.array2string(NS[i, :3], precision=6)}  (max deviation {d[i]:.1e})")
frac = [(NS[:, k] < 0).mean() for k in range(3)]
print(f"   fractions with J_R < 0 (54, 1050, 4125): {frac[0]:.2f}, {frac[1]:.2f}, {frac[2]:.2f}")


def stiemke(S):
    res = linprog(np.zeros(len(S)), A_eq=np.vstack([S.T, np.ones((1, len(S)))]),
                  b_eq=np.concatenate([np.zeros(S.shape[1]), [1.0]]), bounds=[(0, None)] * len(S), method='highs')
    if res.status != 0:
        return False, None, None
    # maximise the smallest weight on the support
    sup = np.where(res.x > 1e-10)[0]
    n = len(sup)
    r2 = linprog(np.concatenate([np.zeros(n), [-1.0]]),
                 A_eq=np.hstack([np.vstack([S[sup].T, np.ones((1, n))]), np.zeros((S.shape[1] + 1, 1))]),
                 b_eq=np.concatenate([np.zeros(S.shape[1]), [1.0]]),
                 A_ub=np.hstack([-np.eye(n), np.ones((n, 1))]), b_ub=np.zeros(n),
                 bounds=[(0, None)] * n + [(None, None)], method='highs')
    return True, sup, (r2.x[:n] if r2.status == 0 else res.x[sup])


ok, sup, wts = stiemke(NS[:, :3])
print(f"   Stiemke with the referee's J on the replayed points: found {ok}; support {list(sup)}; weights "
      f"{np.array2string(wts, precision=4)}; rank {np.linalg.matrix_rank(NS[sup, :3])}; "
      f"|sum w J| = {np.abs(wts @ NS[sup, :3]).max():.1e}")
# exact-ish robustness: residual of the combination relative to the vectors' size
print(f"   smallest weight {wts.min():.4g} (normalised to sum 1: {wts.min() / wts.sum():.4g})")

# ---- the referee's own sample (Gaussian on each block, rescaled to Q2 = 0; and near D5)
rg = np.random.default_rng(777)
own = []
evq, Uq = np.linalg.eigh(QF)
Pp, Pm = Uq[:, evq > 0], Uq[:, evq < 0]
for i in range(300):
    a = Pp @ (rg.normal(size=66) + 1j * rg.normal(size=66))
    b = Pm @ (rg.normal(size=60) + 1j * rg.normal(size=60))
    if i % 3 == 1:
        a = a * rg.uniform(0.1, 3)
    if i % 3 == 2:
        cD = coords(D5f) / np.linalg.norm(coords(D5f))
        x = (rg.normal(size=126) + 1j * rg.normal(size=126)) * rg.uniform(0.05, 1)
        a, b = Pp @ (Pp.conj().T @ (cD + x)), Pm @ (Pm.conj().T @ (cD + x))
    qa, qb = herm(a, a).real, herm(b, b).real
    c = a * math.sqrt(-qb / qa) + b
    c = c / np.linalg.norm(c)
    J, q = Jvec(c)
    own.append([J['54'], J['1050'], J['4125']])
own = np.array(own)
ok2, sup2, w2 = stiemke(own)
print(f"\nreferee's own 300 null-quadric points: 0 a strictly positive combination: {ok2}; support size "
      f"{None if sup2 is None else len(sup2)}; rank {None if sup2 is None else np.linalg.matrix_rank(own[sup2])}; "
      f"smallest normalised weight {None if w2 is None else w2.min() / w2.sum():.3g}")
print(f"   fractions with J_R < 0 here: {[(own[:, k] < 0).mean().round(2) for k in range(3)]}  (sample-dependent)")
np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref_s3a_entangled.npy'), ent)
np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref_s3a_basis.npy'), B)
print(f"\n(part 1 done in {time.time() - T0:.0f} s)")
