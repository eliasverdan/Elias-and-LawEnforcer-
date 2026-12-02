# Referee's independent rebuild of RF's decisive mathematics (own construction; does not import rf_*.py).
# py -3.11, single thread.
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from itertools import combinations
from scipy.linalg import null_space
rng = np.random.default_rng(20261126)

# ---------- Cl(10) Euclidean, 32x32 ----------
s0 = np.eye(2); s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1., -1.]).astype(complex)
def kron(*ms):
    out = np.array([[1.]], complex)
    for m in ms: out = np.kron(out, m)
    return out
G = []
for k in range(5):
    pre = [s3] * k; post = [s0] * (4 - k)
    G.append(kron(*pre, s1, *post)); G.append(kron(*pre, s2, *post))
for a in range(10):
    for b in range(10):
        ac = G[a] @ G[b] + G[b] @ G[a]
        assert np.allclose(ac, 2 * (a == b) * np.eye(32))
G11 = np.eye(32, dtype=complex)
for g in G: G11 = G11 @ g
G11 = G11 * (1j ** 5)  # (i^5 G1..G10)^2 = 1
assert np.allclose(G11 @ G11, np.eye(32)) and np.allclose(G11, G11.conj().T)
w, V = np.linalg.eigh(G11); Pch = V[:, w > 0]  # 32x16 chiral basis
# so(6,4): e_a = G_a (a<6), i G_a (a>=6)
eta = np.array([1] * 6 + [-1] * 4)
e = [G[a] if a < 6 else 1j * G[a] for a in range(10)]
gens, kinds, pairs = [], [], []
for a, b in combinations(range(10), 2):
    M = 0.5 * e[a] @ e[b]
    m = Pch.conj().T @ M @ Pch
    assert np.allclose(Pch @ m, M @ Pch)  # preserves chirality
    gens.append(m); pairs.append((a, b)); kinds.append('c' if eta[a] == eta[b] else 'n')
gens = np.array(gens); n16 = 16
print("generators:", len(gens), " compact:", kinds.count('c'), " noncompact:", kinds.count('n'))
print("compact anti-Hermitian:", all(np.allclose(g, -g.conj().T) for g, k in zip(gens, kinds) if k == 'c'),
      " noncompact Hermitian:", all(np.allclose(g, g.conj().T) for g, k in zip(gens, kinds) if k == 'n'))

I16 = np.eye(16)
def solve_inv(eqs_builder, n):
    A = np.vstack([eqs_builder(M) for M in gens])
    return null_space(A, rcond=1e-10)
# (i) sesquilinear invariant forms  M^dag h + h M = 0  (vec column-major: vec(AXB) = (B^T kron A) vec X)
herm = solve_inv(lambda M: np.kron(I16, M.conj().T) + np.kron(M.T, I16), 16)
bil = solve_inv(lambda M: np.kron(I16, M.T) + np.kron(M.T, I16), 16)          # M^T B + B M = 0
# antilinear (real/quaternionic) structure  J conj(M) = M J  ->  J Mbar - M J = 0
antil = solve_inv(lambda M: np.kron(M.conj().T, I16) - np.kron(I16, M), 16)
print("(i) dim invariant sesquilinear forms on 16:", herm.shape[1], "; bilinear:", bil.shape[1], "; antilinear intertwiners 16bar->16:", antil.shape[1])
h = herm[:, 0].reshape(16, 16, order='F'); h = h / np.linalg.norm(h)
# make Hermitian (fix phase)
ph = np.vdot(h.conj().T.flatten(), h.flatten()); h = h * np.exp(-0.5j * np.angle(ph)); h = 0.5 * (h + h.conj().T)
hw, hU = np.linalg.eigh(h); h = h / np.abs(hw).mean(); hw, hU = np.linalg.eigh(h)
print("    eigenvalues of h (normalised):", np.round(hw, 6))
# adapted basis: + block first
order = np.argsort(-hw); U = hU[:, order]
gens = np.array([U.conj().T @ g @ U for g in gens])
h = np.diag(np.sign(hw[order])).astype(float)
inv_err = max(np.abs(g.conj().T @ h + h @ g).max() for g in gens)
blk = max(np.abs(g[:8, 8:]).max() for g, k in zip(gens, kinds) if k == 'c'), max(np.abs(g[:8, :8]).max() + np.abs(g[8:, 8:]).max() for g, k in zip(gens, kinds) if k == 'n')
print("    h invariance %.1e; compact gens off-diag max %.1e; noncompact gens diag max %.1e" % (inv_err, blk[0], blk[1]))

# ---------- Sym^2(16) ----------
basis = []
for i in range(16):
    for j in range(i, 16):
        B = np.zeros((16, 16)); B[i, j] = B[j, i] = 1.0
        if i != j: B /= np.sqrt(2)
        basis.append(B)
basis = np.array(basis); N = len(basis)
def to_mat(s): return np.tensordot(s, basis, axes=1)
def to_vec(S): return np.einsum('kij,ij->k', basis, S)  # basis real orthonormal
rho = np.array([np.array([to_vec(M @ B + B @ M.T) for B in basis]).T for M in gens])
# Casimir with metric s_ab: Sigma_ab^2 = -(1/4) eta_a eta_b  -> C = -sum eta_a eta_b rho^2
C = sum(-eta[a] * eta[b] * (r @ r) for r, (a, b) in zip(rho, pairs))
comm = max(np.abs(C @ r - r @ C).max() for r in rho)
cw = np.linalg.eigvals(C)
vals, cnt = np.unique(np.round(cw.real, 6), return_counts=True)
print("(ii) Sym^2(16): dim", N, "; Casimir [C,rho] %.1e; eigenvalues/mult:" % comm, list(zip(vals, cnt)), " max|Im| %.1e" % np.abs(cw.imag).max())
c10, c126 = (vals[0], vals[1]) if cnt[0] == 10 else (vals[1], vals[0])
P10 = (C - c126 * np.eye(N)) / (c10 - c126); P126 = np.eye(N) - P10
print("    rank P10 %d, |P10^2-P10| %.1e, P10 orthogonal (Hermitian) in U(16) metric: %s" % (np.linalg.matrix_rank(P10, 1e-8), np.abs(P10 @ P10 - P10).max(), np.allclose(P10, P10.conj().T)))
# B_h(S) = Tr(S h S^dag h) = s^dag Gh s ; Gh_kl = Tr(B_l h B_k^dag h)
Gh = np.array([[np.trace(basis[l] @ h @ basis[k].T @ h) for l in range(N)] for k in range(N)])
G10 = P10.conj().T @ Gh @ P10; G126 = P126.conj().T @ Gh @ P126
print("    B_h = Q10 + Q126 (cross terms vanish): %.1e" % np.abs(Gh - G10 - G126).max())
def sig(Gm):
    ev = np.linalg.eigvalsh(0.5 * (Gm + Gm.conj().T)); return (int((ev > 1e-9).sum()), int((ev < -1e-9).sum()))
print("    signatures: B_h", sig(Gh), " Q10", sig(G10), " Q126", sig(G126))
# all invariant Hermitian forms on Sym^2(16), and invariant bilinear forms
I = np.eye(N)
# Schur: 10 and 126 have different Casimirs -> inequivalent -> no cross sesquilinear/bilinear invariant.
# Invariant symmetric bilinear on the 10 (restricted rep, 100 unknowns); self-duality test for the 126.
w10, V10 = np.linalg.eigh(0.5 * (P10 + P10.conj().T)); B10 = V10[:, w10 > 0.5]   # 136x10 orthonormal
r10 = [B10.conj().T @ r @ B10 for r in rho]
I10 = np.eye(10)
bil10 = null_space(np.vstack([np.kron(I10, r.T) + np.kron(r.T, I10) for r in r10]), rcond=1e-9)
print("    invariant bilinear forms on the 10: %d" % bil10.shape[1])
g10 = bil10[:, 0].reshape(10, 10, order='F'); g10 = 0.5 * (g10 + g10.T)
Pb = B10.conj() @ g10 @ B10.conj().T     # P10(S) = s^T Pb s
print("    check Pb invariant on Sym^2: %.1e" % max(np.abs(r.T @ Pb + Pb @ r).max() for r in rho))
Y = sum(rng.normal() * r for r in rho)
w126, V126 = np.linalg.eigh(0.5 * (P126 + P126.conj().T)); B126 = V126[:, w126 > 0.5]
print("    tr rho(Y)^3: on 10 %.1e, on 126 %.3e (nonzero => 126 not self-dual => no bilinear on 126)" % (
    abs(np.trace(np.linalg.matrix_power(B10.conj().T @ Y @ B10, 3))), abs(np.trace(np.linalg.matrix_power(B126.conj().T @ Y @ B126, 3)))))

# ---------- (iii) U(8,8): Tr X, Tr X^2 ----------
def X_of(S): return S @ h @ S.conj().T @ h
def trX(S): return np.trace(X_of(S)).real
def trX2(S): Xm = X_of(S); return np.trace(Xm @ Xm)
# U(8,8) invariance check with a random U(8,8) element g = exp(A), A in u(8,8): A^dag h + h A = 0
from scipy.linalg import expm
Ar = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16)); A = 0.5 * (Ar - h @ Ar.conj().T @ h) * 0.3
g = expm(A); assert np.allclose(g.conj().T @ h @ g, h)
S = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16)); S = S + S.T
Sg = g @ S @ g.T
print("(iii) U(8,8) invariance: Tr X rel %.1e, Tr X^2 rel %.1e; Im Tr X^2 %.1e" % (abs(trX(Sg) - trX(S)) / abs(trX(S)), abs(trX2(Sg) - trX2(S)) / abs(trX2(S)), abs(trX2(S).imag)))
# explicit points on Tr X = 0
def blocks(LL=None, RR=None, LR=None):
    S = np.zeros((16, 16), complex)
    if LL is not None: S[:8, :8] = LL
    if RR is not None: S[8:, 8:] = RR
    if LR is not None: S[:8, 8:] = LR; S[8:, :8] = LR.T
    return S
E11 = np.zeros((8, 8)); E11[0, 0] = 1
pts = {"LL=E11, LR=E11/sqrt2": blocks(LL=E11, LR=E11 / np.sqrt(2)),
       "LL=E11, RR=-E11, LR=E11 (RF's)": blocks(LL=E11, RR=-E11, LR=E11)}
E22 = np.zeros((8, 8)); E22[1, 1] = 1
pts["LL=E11, LR=E22/sqrt2 (disjoint)"] = blocks(LL=E11, LR=E22 / np.sqrt(2))
for k, Sx in pts.items():
    print("    %-34s Tr X = %+.3f   Tr X^2 = %+.3f" % (k, trX(Sx), trX2(Sx).real))
# random search for both signs on Tr X = 0
signs = []
for t in range(2000):
    S1 = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16)); S1 = S1 + S1.T
    S1[:8, :8] *= rng.uniform(0, 2); S1[8:, 8:] *= rng.uniform(0, 2); S1[:8, 8:] *= rng.uniform(0, 2); S1[8:, :8] = S1[:8, 8:].T
    # project onto Tr X = 0 by rescaling the LR block (Tr X = a - b*s^2 with b > 0 for LR part)
    LL_RR = blocks(LL=S1[:8, :8], RR=S1[8:, 8:]); LR = blocks(LR=S1[:8, 8:])
    a_, b_ = trX(LL_RR), -trX(LR)
    # cross terms between diag and off-diag blocks vanish in Tr X
    s_ = np.sqrt(a_ / b_); Sx = LL_RR + s_ * LR; Sx /= np.linalg.norm(Sx)
    signs.append(trX2(Sx).real / 1.0)
signs = np.array(signs)
print("    random points on Tr X = 0 (unit norm): Tr X^2 in [%+.4f, %+.4f]; fraction negative %.3f" % (signs.min(), signs.max(), (signs < 0).mean()))
iP, iN = np.argmax(signs), np.argmin(signs)
for r in (0.05, -0.05, 0.005, -0.005):
    v = min(r * signs[iP], r * signs[iN])
    print("    (Tr X)^2 + r Tr X^2 at r = %+.3f: value %.3e at a unit-norm point with Tr X = 0 (negative => unbounded below)" % (r, v))
# compact image check: S-bar -> h S-bar h maps Tr X -> Tr S S^dag
S = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16)); S = S + S.T
Sbar_img = h @ S.conj() @ h
X_img = S @ h @ Sbar_img.T @ h
print("    image: Tr X -> Tr SS^dag err %.1e ; Tr X^2 -> Tr (SS^dag)^2 err %.1e" % (abs(np.trace(X_img) - np.trace(S @ S.conj().T)), abs(np.trace(X_img @ X_img) - np.trace(S @ S.conj().T @ S @ S.conj().T))))
# equivalence with CQ rotation S -> U S U^T, Sbar -> U Sbar U^T (same phase), U = diag(1, i)
Uq = np.diag([1] * 8 + [1j] * 8)
Xq = (Uq @ S @ Uq.T) @ h @ (Uq @ S.conj() @ Uq.T).T @ h
print("    CQ same-phase rotation U=diag(1,i): Tr X -> Tr SS^dag err %.1e ; Tr X^2 -> Tr(SS^dag)^2 err %.1e" % (abs(np.trace(Xq) - np.trace(S @ S.conj().T)), abs(np.trace(Xq @ Xq) - np.trace(S @ S.conj().T @ S @ S.conj().T))))

# ---------- (iv) RF-a cone pieces ----------
def Q(Gm, s): return np.vdot(s, Gm @ s).real
def P10v(s): return s @ Pb @ s
# kinetic-form image: Sbar -> h Sbar h ; matrix Rh_kl = Tr(B_k h B_l h)
Rh = np.array([[np.trace(basis[k] @ h @ basis[l] @ h) for l in range(N)] for k in range(N)]).real
N10 = Rh.T @ G10; N126 = Rh.T @ G126
print("(vi) image forms: N10 Hermitian %s, == P10 (orthogonal projector) %.1e ; N126 == P126 %.1e ; N10+N126 = 1: %.1e" % (
    np.allclose(N10, N10.conj().T), np.abs(N10 - P10).max(), np.abs(N126 - P126).max(), np.abs(N10 + N126 - I).max()))
print("     N10, N126 PSD: min eig %.1e, %.1e" % (np.linalg.eigvalsh(0.5 * (N10 + N10.conj().T)).min(), np.linalg.eigvalsh(0.5 * (N126 + N126.conj().T)).min()))
# |P10|^2 image: P10 holomorphic in S; conj part with Sbar -> h Sbar h: check Pb invariant under Rh: Rh^T Pb Rh == Pb ?
print("     P10 conj-part under Sbar -> h Sbar h: |Rh^T conj(Pb) Rh - conj(Pb)| = %.1e (0 => |P10|^2 maps to itself)" % np.abs(Rh.T @ Pb.conj() @ Rh - Pb.conj()).max())

# points in the 10 with P10 = 0 and Q10 = +-1, points in the 126 with Q126 = +-1
def null_P10_point(sign):
    for _ in range(500):
        a = P10 @ (rng.normal(size=N) + 1j * rng.normal(size=N)); b = P10 @ (rng.normal(size=N) + 1j * rng.normal(size=N))
        # P(a + z b) = Paa + 2 z Pab + z^2 Pbb = 0
        Paa, Pab, Pbb = a @ Pb @ a, a @ Pb @ b, b @ Pb @ b
        for z in np.roots([Pbb, 2 * Pab, Paa]):
            v = a + z * b; q = Q(G10, v)
            if np.sign(q) == sign and abs(q) > 1e-3:
                return v / np.sqrt(abs(q))
    return None
def p126_point(sign):
    for _ in range(500):
        v = P126 @ (rng.normal(size=N) + 1j * rng.normal(size=N)); q = Q(G126, v)
        if np.sign(q) == sign: return v / np.sqrt(abs(q))
Hp, Hm = null_P10_point(+1), null_P10_point(-1); Fp, Fm = p126_point(+1), p126_point(-1)
print("(iv) witness points: Q10(H+) %.3f P10(H+) %.1e | Q10(H-) %.3f P10(H-) %.1e | Q126(F+) %.3f Q126(F-) %.3f" % (
    Q(G10, Hp), abs(P10v(Hp)), Q(G10, Hm), abs(P10v(Hm)), Q(G126, Fp), Q(G126, Fm)))
def V_cone(s, a, b, lam, c):
    q10, q126 = Q(G10, s), Q(G126, s)
    return a * q10 ** 2 + b * abs(P10v(s)) ** 2 + lam * q126 ** 2 + c * q10 * q126
for (a, lam) in ((0.5, 0.5), (0.3, 1.0), (0.09, 1.0)):
    cmax = 2 * np.sqrt(a * lam)
    for c in (cmax, 1.02 * cmax, -cmax, -1.02 * cmax):
        worst = np.inf
        for H in (Hp, Hm):
            for F in (Fp, Fm):
                for t in np.geomspace(0.05, 20, 200):
                    s = H + np.sqrt(t) * F
                    worst = min(worst, V_cone(s, a, 1.0, lam, c) / np.linalg.norm(s) ** 4)
        print("    a=%.2f lam=%.2f c=%+.4f (c/2sqrt(a lam)=%+.2f): min over witness family %.3e" % (a, lam, c, c / cmax, worst))
# benchmark-like perfect square pF = 0.3: (sqrt(.3) Q10 + Q126)^2 >= 0 identically; random check
vals_ps = []
for _ in range(2000):
    s = rng.normal(size=N) + 1j * rng.normal(size=N); s /= np.linalg.norm(s)
    vals_ps.append((np.sqrt(0.3) * Q(G10, s) + Q(G126, s)) ** 2)
print("    pF = 0.3 perfect square: min over 2000 random unit points %.2e (identically a square => bounded)" % min(vals_ps))

# J10 . J126 (moment maps contracted with the inverse Killing form) on joint-null points
def mu(Gm, Pp, s):
    sp = Pp @ s
    return np.array([(1j * np.vdot(sp, Gm @ (r @ sp))).real for r in rho])
kinv = np.array([-eta[a] * eta[b] for (a, b) in pairs])
def JJ(s): return float(np.sum(kinv * mu(Gh, P10, s) * mu(Gh, P126, s)))
# joint-null points: Q10 = 0, P10 = 0, Q126 = 0
jj = []
for _ in range(300):
    H = (Hp + Hm) * np.exp(1j * rng.uniform(0, 2 * np.pi))  # Q10 = 0 only if cross term vanishes: enforce numerically
    # build Q10-null, P10-null H from random combos
    a = null_P10_point(+1); b = null_P10_point(-1)
    # combination a + z b: Q10 = 1 - |z|^2 + 2 Re(z conj?) ... just scan phase/magnitude for Q10=0 and P10 small
    best = None
    for th in np.linspace(0, 2 * np.pi, 13)[:-1]:
        v = a + np.exp(1j * th) * b
        if best is None or abs(P10v(v)) < abs(P10v(best)): best = v
    F = Fp + Fm * np.exp(1j * rng.uniform(0, 2 * np.pi))
    qF = Q(G126, F)
    F = Fp * np.sqrt(abs(Q(G126, Fm * 1)) ) + Fm  # Q126 ~ 1 - 1 plus cross term
    s = best + F
    jj.append((JJ(s), Q(G10, s), Q(G126, s), abs(P10v(s))))
jj = np.array(jj)
print("    J10.J126 on 300 approx-null points: range [%+.3e, %+.3e]  (|Q10| median %.2e, |Q126| median %.2e)" % (jj[:, 0].min(), jj[:, 0].max(), np.median(np.abs(jj[:, 1])), np.median(np.abs(jj[:, 2]))))
print("    J.J invariance check under a random finite element:")
gS = expm(sum(rng.normal() * 0.3 * r for r in rho))
s = rng.normal(size=N) + 1j * rng.normal(size=N)
print("      JJ rel change %.1e ; Q10 rel %.1e ; |P10| rel %.1e" % (abs(JJ(gS @ s) - JJ(s)) / abs(JJ(s)), abs(Q(G10, gS @ s) - Q(G10, s)) / abs(Q(G10, s)), abs(abs(P10v(gS @ s)) - abs(P10v(s))) / abs(P10v(s))))

# ---------- Z_3 subset U(1)_X (X = h on the 16): does it preserve the 10 ? ----------
om = np.exp(2j * np.pi / 3)
Z = np.diag([om] * 8 + [om.conj()] * 8)
RZ = np.array([to_vec(Z @ B @ Z.T) for B in basis]).T
print("(Z3) |RZ P10 RZ^-1 - P10| = %.3e ; Q10 o Z == Q10 ? %.3e ; P10 o Z == P10 up to phase? %.3e" % (
    np.abs(RZ @ P10 @ np.linalg.inv(RZ) - P10).max(), np.abs(RZ.conj().T @ G10 @ RZ - G10).max(),
    np.abs(np.abs(RZ.T @ Pb @ RZ) - np.abs(Pb)).max()))
nc_X = [np.abs(np.diag(Z).conj()[:, None] * g * np.diag(Z)[None, :] - g).max() for g, k in zip(gens, kinds) if k == 'n']
print("      noncompact generators changed by Ad(Z3): max %.3f (nonzero => Z3 does not commute with Spin(6,4) boosts)" % max(nc_X))
# PS-block composition of the 10 projector: LL-RR cross entries
idx = {}
for k, B in enumerate(basis):
    i, j = np.argwhere(B)[0]
    idx[k] = 'LL' if (i < 8 and j < 8) else ('RR' if (i >= 8 and j >= 8) else 'LR')
LLk = [k for k in range(N) if idx[k] == 'LL']; RRk = [k for k in range(N) if idx[k] == 'RR']; LRk = [k for k in range(N) if idx[k] == 'LR']
print("      P10 weights by block: LL %.3f RR %.3f LR %.3f ; max |P10[LL,RR]| %.3f" % (np.trace(P10[np.ix_(LLk, LLk)]).real, np.trace(P10[np.ix_(RRk, RRk)]).real, np.trace(P10[np.ix_(LRk, LRk)]).real, np.abs(P10[np.ix_(LLk, RRk)]).max()))
np.savez(os.path.join(os.path.dirname(__file__), "ref_rf_data.npz"), P10=P10, Gh=Gh, Pb=Pb, h=h)
print("done")
