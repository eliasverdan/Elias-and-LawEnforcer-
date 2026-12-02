# P3 stage-2: fibre frame algebra so(6,4) at lambda=-1/2, Killing form, compensator forms,
# Lorentz image, CCWZ statements, 54' kinetic signs and degenerate vacuum orbits.
# Standalone; imports nothing from the repo. Writes only next to itself.
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, itertools, json
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
np.set_printoptions(precision=5, suppress=True, linewidth=160)
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

lam = -0.5
eta4 = np.diag([-1., 1., 1., 1.])          # mostly plus, base point g = eta
# symmetric basis of Sym^2(R^4)
pairs = [(i, j) for i in range(4) for j in range(i, 4)]
def E(i, j):
    m = np.zeros((4, 4)); m[i, j] = m[j, i] = 1.0 if i != j else 1.0
    if i != j: m /= np.sqrt(2)
    return m
Vb = [E(i, j) for (i, j) in pairs]
gi = np.linalg.inv(eta4)
def G(h, k): return np.trace(gi @ h @ gi @ k) + lam * np.trace(gi @ h) * np.trace(gi @ k)
Gram = np.array([[G(a, b) for b in Vb] for a in Vb])
ev = np.linalg.eigvalsh(Gram)
P("DeWitt Gram eigenvalues at lambda=-1/2:", np.round(ev, 6), " inertia (+,-) =", (sum(ev > 1e-9), sum(ev < -1e-9)))

# G-orthonormal adapted basis: V+ = 5 traceless spatial shears + positive dir of (h00,s) block;
# V- = 3 shifts + negative dir of (h00,s) block  (observer n = e0 polarisation R_n)
def vec(m): return np.array([m[i, j] * (np.sqrt(2) if i != j else 1.0) for (i, j) in pairs])  # coords in Vb
shears = []
S3 = []
for (i, j) in [(1, 2), (1, 3), (2, 3)]:
    m = np.zeros((4, 4)); m[i, j] = m[j, i] = 1 / np.sqrt(2); S3.append(m)
d1 = np.diag([0, 1, -1, 0]) / np.sqrt(2); d2 = np.diag([0, 1, 1, -2]) / np.sqrt(6)
shears = S3 + [d1, d2]
shifts = []
for j in (1, 2, 3):
    m = np.zeros((4, 4)); m[0, j] = m[j, 0] = 1 / np.sqrt(2); shifts.append(m)
a0 = np.diag([1, 0, 0, 0.]); s0 = np.diag([0, 1, 1, 1.]) / np.sqrt(3)
blk = np.array([[G(a0, a0), G(a0, s0)], [G(s0, a0), G(s0, s0)]])
w, U = np.linalg.eigh(blk)
P("(h00,s) block Gram:", blk.tolist(), "eigs", w)
neg = U[0, 0] * a0 + U[1, 0] * s0; pos = U[0, 1] * a0 + U[1, 1] * s0
basis = shears + [pos] + shifts + [neg]
Bm = np.array([vec(m) for m in basis]).T      # columns = adapted basis in Vb coords
Gad = Bm.T @ Gram @ Bm
P("Gram in adapted basis (should be diag(1^6,-1^4)):", np.round(np.diag(Gad), 10), " offdiag max", np.abs(Gad - np.diag(np.diag(Gad))).max())
eta = np.diag([1.] * 6 + [-1.] * 4)
Binv = np.linalg.inv(Bm)

# so(6,4) basis in adapted frame: X^T eta + eta X = 0
def so_basis(eta):
    n = eta.shape[0]; bas = []
    for a in range(n):
        for b in range(a + 1, n):
            X = np.zeros((n, n)); X[a, b] = 1.0; X[b, a] = -eta[a, a] * eta[b, b]
            # check X^T eta + eta X = 0 -> X = eta*antisym
            bas.append(X)
    return bas
# use X = eta^{-1} A, A antisymmetric
def so_basis2(eta):
    n = eta.shape[0]; bas = []
    for a in range(n):
        for b in range(a + 1, n):
            A = np.zeros((n, n)); A[a, b] = 1; A[b, a] = -1
            bas.append(np.linalg.inv(eta) @ A)
    return bas
L = so_basis2(eta)
assert all(np.abs(X.T @ eta + eta @ X).max() < 1e-12 for X in L)
P("dim so(6,4) =", len(L))
Lmat = np.array([X.ravel() for X in L]).T   # 100 x 45
def coords(X):
    c, res, *_ = np.linalg.lstsq(Lmat, X.ravel(), rcond=None)
    return c
# structure constants and Killing form from ad
def ad(X): return np.array([coords(X @ Y - Y @ X) for Y in L]).T
ADS = [ad(X) for X in L]
Kill = np.array([[np.trace(A @ Bq) for Bq in ADS] for A in ADS])
TrF = np.array([[np.trace(X @ Y) for Y in L] for X in L])
ratio = Kill[np.abs(TrF) > 1e-9] / TrF[np.abs(TrF) > 1e-9]
P("Killing / tr(XY) ratio: min,max =", ratio.min(), ratio.max(), "(expect N-2 = 8)")
kev = np.linalg.eigvalsh(Kill)
P("Killing form signature (+,-,0):", (sum(kev > 1e-8), sum(kev < -1e-8), sum(abs(kev) <= 1e-8)))
# compact k vs p
isk = [bool(np.abs(X - np.linalg.inv(eta) @ X.T @ eta * 0 - X).max() >= 0) for X in L]
theta = eta.copy()
kidx = [i for i, X in enumerate(L) if np.abs(theta @ X @ theta - X).max() < 1e-12]
pidx = [i for i, X in enumerate(L) if np.abs(theta @ X @ theta + X).max() < 1e-12]
P("dim k =", len(kidx), " dim p =", len(pidx))
P("Killing on k: diag sign set", set(np.sign(np.round(np.diag(Kill)[kidx], 8))), "; on p:", set(np.sign(np.round(np.diag(Kill)[pidx], 8))))

# invariant symmetric bilinear forms under a set of generators
def inv_forms(gens_ad, n):
    idx = [(i, j) for i in range(n) for j in range(i, n)]
    rows = []
    for A in gens_ad:
        # (A^T Q + Q A) = 0 ; Q symmetric param by idx
        M = np.zeros((n * n, len(idx)))
        for c, (i, j) in enumerate(idx):
            Q = np.zeros((n, n)); Q[i, j] = Q[j, i] = 1
            M[:, c] = (A.T @ Q + Q @ A).ravel()
        rows.append(M)
    M = np.vstack(rows)
    sv = np.linalg.svd(M, compute_uv=False)
    return int(sum(sv < 1e-9 * sv.max())), sv
rng = np.random.default_rng(1)
gG = [sum(rng.normal() * A for A in ADS) for _ in range(3)]
dG, _ = inv_forms(gG, 45)
P("dim of ad(so(6,4))-invariant symmetric forms on so(6,4):", dG, "(expect 1: Killing, indefinite)")
gK = [sum(rng.normal() * ADS[i] for i in kidx) for _ in range(3)]
dK, _ = inv_forms(gK, 45)
P("dim of ad(k)-invariant symmetric forms on so(6,4) (compensator/unitary gauge):", dK, "(expect 4: su4, su2L, su2R, p)")
# compensator-dressed forms in unitary gauge: tr(XY), tr(X th Y th)
Q1 = TrF; Q2 = np.array([[np.trace(X @ theta @ Y @ theta) for Y in L] for X in L])
P("tr(XY): on k diag", set(np.round(np.diag(Q1)[kidx], 6)), " on p", set(np.round(np.diag(Q1)[pidx], 6)))
P("tr(X th Y th): on k", set(np.round(np.diag(Q2)[kidx], 6)), " on p", set(np.round(np.diag(Q2)[pidx], 6)))
P("=> a tr(FF) + b tr(F th F th): k-coefficient -(2)(a+b)... ; p-coefficient 2(a-b): both negative-definite (healthy YM with L = +c Q) for b<-|a|")
# brackets: [k,p] in p, [p,p] in k
def comp(X):
    c = coords(X); return np.abs(c[kidx]).max(), np.abs(c[pidx]).max()
mx = [0, 0, 0, 0]
for i in kidx:
    for j in pidx:
        a, b = comp(L[i] @ L[j] - L[j] @ L[i]); mx[0] = max(mx[0], a)
for i in pidx:
    for j in pidx:
        a, b = comp(L[i] @ L[j] - L[j] @ L[i]); mx[1] = max(mx[1], b)
P("symmetric pair check: max k-part of [k,p] =", mx[0], "; max p-part of [p,p] =", mx[1])

# ---------------- Lorentz image in so(6,4) --------------
def lorentz_gens():
    gens = []
    for a in range(4):
        for b in range(a + 1, 4):
            A = np.zeros((4, 4)); A[a, b] = 1; A[b, a] = -1
            gens.append(A @ eta4)        # X eta + eta X^T = 0  => X = A eta with A antisym
    return gens
LG = lorentz_gens()
for X in LG: assert np.abs(X @ eta4 + eta4 @ X.T).max() < 1e-12
def act_V(X):   # h -> X h + h X^T  in adapted basis
    M = np.zeros((10, 10))
    for c, m in enumerate(basis):
        dh = X @ m + m @ X.T
        M[:, c] = Binv @ vec(dh)
    return M
LV = [act_V(X) for X in LG]
P("Lorentz image in so(G): max |X^T eta + eta X| =", max(np.abs(M.T @ eta + eta @ M).max() for M in LV))
names = ["K01", "K02", "K03", "J12", "J13", "J23"]
for nm, M in zip(names, LV):
    c = coords(M)
    P(f"  {nm}: |k-part| = {np.linalg.norm(c[kidx]):.4f}, |p-part| = {np.linalg.norm(c[pidx]):.4f}")
# intersection of Lorentz image with k
LVc = np.array([coords(M) for M in LV]).T  # 45 x 6
P("rank of Lorentz image =", np.linalg.matrix_rank(LVc))
Kc = np.eye(45)[:, kidx]
inter = np.linalg.matrix_rank(LVc) + len(kidx) - np.linalg.matrix_rank(np.hstack([LVc, Kc]))
P("dim (Lorentz image  intersect  k) =", inter, "(expect 3: rotations only)")
# Lie algebra generated by Lorentz image and k
def gen_algebra(mats):
    basis_ = []
    def add(M):
        v = coords(M)
        if not basis_: basis_.append(v); return True
        Bq = np.array(basis_).T
        if np.linalg.matrix_rank(np.hstack([Bq, v[:, None]]), tol=1e-8) > Bq.shape[1]:
            basis_.append(v); return True
        return False
    Ms = []
    for M in mats:
        if add(M): Ms.append(M)
    changed = True
    while changed:
        changed = False
        cur = list(Ms)
        for A in cur:
            for Bq in cur:
                C = A @ Bq - Bq @ A
                if add(C): Ms.append(C); changed = True
        if len(Ms) >= 45: break
    return len(basis_)
P("dim Lie algebra generated by Lorentz image + k =", gen_algebra(LV + [L[i] for i in kidx]))
# centraliser of Lorentz image in so(6,4)
Mc = np.vstack([np.array([coords(M @ X - X @ M) for X in L]).T for M in LV])
sv = np.linalg.svd(Mc, compute_uv=False)
P("dim centraliser of Lorentz image in so(6,4) =", int(sum(sv < 1e-9)))
# centraliser of rotations only
Mr = np.vstack([np.array([coords(M @ X - X @ M) for X in L]).T for M in LV[3:]])
sv = np.linalg.svd(Mr, compute_uv=False)
P("dim centraliser of rotation image so(3) in so(6,4) =", int(sum(sv < 1e-9)))

# ------------- CCWZ for GL(4)/SO(1,3): Maurer-Cartan decomposition ------------
# coset rep L(x) = exp(phi(x)) with phi eta-selfadjoint (phi^T = eta phi eta ... ) ; check L^-1 dL split
from scipy.linalg import expm
def eta_sym(m):  # p-part of gl(4) w.r.t. eta: X with (eta X)^T = eta X
    return 0.5 * (m + np.linalg.inv(eta4) @ m.T @ eta4)
def eta_asym(m): return 0.5 * (m - np.linalg.inv(eta4) @ m.T @ eta4)
phi0 = eta_sym(rng.normal(size=(4, 4))); dphi = eta_sym(rng.normal(size=(4, 4)))
eps = 1e-6
L0 = expm(phi0); L1 = expm(phi0 + eps * dphi)
MC = np.linalg.inv(L0) @ (L1 - L0) / eps
om = eta_asym(MC); pp = eta_sym(MC)
P("CCWZ: omega = so(1,3) part of L^-1 dL: |omega eta + eta omega^T| =", np.abs(om @ eta4 + eta4 @ om.T).max())
# transformation: g L = L' h ; check that omega transforms as an so(1,3) connection (h in SO(1,3))
g = expm(0.3 * rng.normal(size=(4, 4)))
def coset_decomp(Mx):   # Mx = expm(phi) h, phi eta-symmetric, h in SO(1,3): polar decomposition w.r.t. eta
    # Mx eta Mx^T = expm(phi) eta expm(phi)^T -> with phi eta-symmetric: expm(phi) eta expm(phi)^T = expm(2 phi) eta
    from scipy.linalg import logm
    Y = Mx @ eta4 @ Mx.T @ np.linalg.inv(eta4)
    ph = 0.5 * np.real(logm(Y))
    h = np.linalg.inv(expm(ph)) @ Mx
    return ph, h
ph0, h0 = coset_decomp(g @ L0)
ph1, h1 = coset_decomp(g @ L1)
P("  compensator h in SO(1,3): |h eta h^T - eta| =", np.abs(h0 @ eta4 @ h0.T - eta4).max())
MCp = np.linalg.inv(expm(ph0)) @ (expm(ph1) - expm(ph0)) / eps
omp = eta_asym(MCp); ppp = eta_sym(MCp)
dh = (h1 - h0) / eps
lhs_om = omp; rhs_om = h0 @ om @ np.linalg.inv(h0) - dh @ np.linalg.inv(h0)
P("  omega' = h omega h^-1 - dh h^-1 :", np.abs(lhs_om - rhs_om).max(), " ; p' = h p h^-1:", np.abs(ppp - h0 @ pp @ np.linalg.inv(h0)).max())
P("  => only the isotropy SO(1,3) acts on matter; the connection seen by matter is so(1,3)-valued (numerical, finite-difference)")

# ------------- 54' of so(6,4): eta-selfadjoint traceless S --------------
# S = eta^{-1} Sigma, Sigma symmetric, tr S = 0
Sb = []
for a in range(10):
    for b in range(a, 10):
        Sg = np.zeros((10, 10)); Sg[a, b] = Sg[b, a] = 1.0
        Sb.append(np.linalg.inv(eta) @ Sg)
# remove trace
Sm = np.array([S.ravel() for S in Sb]).T
tr = np.array([np.trace(S) for S in Sb])
# basis of traceless subspace
U_, s_, Vt = np.linalg.svd(tr[None, :])
N = Vt[1:].T
S54 = [(Sm @ N[:, k]).reshape(10, 10) for k in range(N.shape[1])]
P("dim 54' =", len(S54))
KinS = np.array([[np.trace(A @ Bq) for Bq in S54] for A in S54])
ke = np.linalg.eigvalsh(KinS)
P("invariant kinetic form tr(dS dS) on 54': signature (+,-) =", (sum(ke > 1e-9), sum(ke < -1e-9)))
# which directions negative: the off-diagonal (6,4) block
offd = [S for S in S54]
# direct: block B
Bblk = np.zeros((10, 10)); Bblk[0, 6] = Bblk[6, 0] = 1.0; SB = np.linalg.inv(eta) @ Bblk
P("  tr(S_B^2) for an off-diagonal (6,4)-block element:", np.trace(SB @ SB), "(negative = ghost); these are the (6,2,2) Goldstones")
# invariant forms on 54' under so(6,4): uniqueness
def adS(X):
    return np.array([np.linalg.lstsq(np.array([S.ravel() for S in S54]).T, (X @ S - S @ X).ravel(), rcond=None)[0] for S in S54]).T
gS = [adS(sum(rng.normal() * X for X in L)) for _ in range(2)]
d54, _ = inv_forms(gS, 54)
P("dim so(6,4)-invariant symmetric forms on 54':", d54)

# ------------- degenerate vacuum orbits with spectrum (a^6, b^4) ----------------
a_, b_ = 2.0, -3.0
res = []
for p in range(2, 7):
    # 6-eigenspace: p positive + (6-p) negative basis vectors; rest to b
    pos_idx = list(range(6)); neg_idx = list(range(6, 10))
    six = pos_idx[:p] + neg_idx[:6 - p]
    diag = np.array([a_ if i in six else b_ for i in range(10)])
    S = np.diag(diag)
    # eta-selfadjoint? diag commutes with eta -> yes
    assert np.abs(S.T @ eta - eta @ S).max() < 1e-12
    Mx = np.array([(X @ S - S @ X).ravel() for X in L]).T
    U2, sv2, Vt2 = np.linalg.svd(Mx)
    ker = Vt2[sv2.size - sum(sv2 < 1e-9):] if sum(sv2 < 1e-9) else np.zeros((0, 45))
    kerdim = 45 - np.linalg.matrix_rank(Mx)
    # nullspace
    _, s3, V3 = np.linalg.svd(Mx)
    nb = V3[np.linalg.matrix_rank(Mx):]
    Kst = nb @ Kill @ nb.T
    kk = np.linalg.eigvalsh(Kst)
    t = [np.trace(np.linalg.matrix_power(S, k)) for k in (2, 3, 4)]
    sig6 = (p, 6 - p); sig4 = (6 - p, p - 2)
    res.append((p, sig6, sig4, kerdim, (int(sum(kk > 1e-8)), int(sum(kk < -1e-8))), t))
    P(f"orbit p={p}: 6-eigenspace sig {sig6}, 4-eigenspace sig {sig4}; stabiliser dim {kerdim}; Killing on stabiliser (+,-) = {(int(sum(kk > 1e-8)), int(sum(kk < -1e-8)))}; (t2,t3,t4) = {t}")
P("=> all five orbits have identical invariants t2,t3,t4 (identical potential); only p=6 (PS) has a compact (Killing negative-definite) stabiliser")

open(__file__.replace(".py", "_output.txt"), "w").write("\n".join(out))
