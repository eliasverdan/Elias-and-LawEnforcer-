# REFEREE CHECK 1 (items 1, 2a, 3): invariant connections on F = GL(4)/O(1,3), holonomy, no polarisation.
# EXPECTATIONS written before the first run:
#  E1 dim Hom_h(m(x)m,m) = 5, b1..b5 a basis.
#  E2 G_{-1/2}-metric members: one-dimensional, = t (A^1); torsion = -t(1+4lam)(trB A - trA B) up to sign convention.
#  E3 holonomy: canonical 6 (= Lorentz image); t != 0: 45.  Checked two ways: Nomizu/KN algebraic formula,
#     and curvature of the connection in the linear chart on metrics (finite differences of a closed form).
#  E4 REFEREE'S ADDITION (not in the reports): the Levi-Civita connection of the DENSITISED DeWitt form
#     |det g|^s G_lam (s = 1/2 is DeWitt's own supermetric) is an invariant TORSION-FREE connection, not the
#     canonical one, lies in the conformal-metric family t(A^1) + c b3, and I EXPECT holonomy 45 (cone over
#     SL(4)/SO(1,3)).  If so, REPORT_A 1.5 "Inside so(6,4): exactly the metric family" is incomplete.
#  E5 commutant dim 2; so(6,4) = 9 + 6 + 30 (Casimir), no invariant; half-spin modules: no invariant vector.
import numpy as np
from refcommon import *

rng = np.random.default_rng(20261120)
LAM = -0.5
Ls = lorentz_gens()
m_basis = [ETA @ s for s in SB]  # A with eta A symmetric
Mflat = np.array([a.ravel() for a in m_basis]).T  # 16 x 10


def mcoord(A):
    c, res, *_ = np.linalg.lstsq(Mflat, A.ravel(), rcond=None)
    assert np.linalg.norm(Mflat @ c - A.ravel()) < 1e-9
    return c


def adm(X):
    return np.array([mcoord(X @ a - a @ X) for a in m_basis]).T


adL = [adm(X) for X in Ls]
GMm = np.array([[np.trace(a @ b) + LAM * np.trace(a) * np.trace(b) for b in m_basis] for a in m_basis])
ev = np.linalg.eigvalsh(GMm)
print("E0 signature of G_{-1/2} on m:", int((ev > 0).sum()), int((ev < 0).sum()),
      "; ad(Lorentz) G-skew:", all(np.allclose(x.T @ GMm + GMm @ x, 0) for x in adL))

# ---- E1: equivariant bilinear maps
# unknown alpha[k,i,j]: alpha(e_i,e_j) = sum_k alpha[k,i,j] e_k ; condition X.alpha = 0
rows = []
I10 = np.eye(10)
for x in adL:
    # (x alpha)(i,j) - alpha(x i, j) - alpha(i, x j) = 0 ; as linear operator on alpha (1000-vector)
    Op = (np.einsum('ka,ib,jc->kijabc', x, I10, I10) - np.einsum('ka,bi,jc->kijabc', I10, x, I10)
          - np.einsum('ka,ib,cj->kijabc', I10, I10, x)).reshape(1000, 1000)
    rows.append(Op)
Op = np.vstack(rows)
sv = np.linalg.svd(Op, compute_uv=False)
nul = int((sv < 1e-9 * sv[0]).sum())
print("E1 dim Hom_so(1,3)(m(x)m, m) =", nul, " (gap: smallest nonzero sv %.2e)" % sv[sv > 1e-9 * sv[0]].min())


def bil(f):
    T = np.zeros((10, 10, 10))
    for i, a in enumerate(m_basis):
        for j, b in enumerate(m_basis):
            T[:, i, j] = mcoord(f(a, b))
    return T


one = np.eye(4)
b = [bil(lambda A, B: np.trace(A) * np.trace(B) * one), bil(lambda A, B: np.trace(A @ B) * one),
     bil(lambda A, B: np.trace(A) * B), bil(lambda A, B: np.trace(B) * A), bil(lambda A, B: A @ B + B @ A)]
print("   b1..b5 equivariant:", all(np.linalg.norm(Op @ t.ravel()) < 1e-9 for t in b),
      "; rank:", np.linalg.matrix_rank(np.array([t.ravel() for t in b])))
P = np.diag([1.0, -1, -1, -1])  # parity is in O(1,3): the formulae are manifestly O(1,3)-equivariant

# ---- E2: metric members
# G(alpha(A,B),C) + G(B,alpha(A,C)) = 0
cond = []
for t in b:
    c = np.einsum('kij,kl->ijl', t, GMm)  # G(alpha(i,j), l)
    cond.append((c + c.transpose(0, 2, 1)).ravel())
cond = np.array(cond).T
u, s, vt = np.linalg.svd(cond)
nm = int((s < 1e-9).sum()) + (5 - len(s))
dirn = vt[-1] / vt[-1][1]
print("E2 dim of G-metric members:", nm, "; direction (b1..b5):", np.round(dirn, 6))
one_c = mcoord(one)
w = np.zeros((10, 10, 10))
for i in range(10):
    e = np.zeros(10); e[i] = 1
    w[:, i, :] = wedge(e, one_c, GMm)  # Lambda(e_i) = e_i ^ 1
print("   equals -(A ^ 1) [with (a^b)w = G(b,w)a - G(a,w)b]:",
      np.allclose(sum(c * t for c, t in zip(dirn, b)), -w))
tors = w - w.transpose(0, 2, 1)
tt = bil(lambda A, B: np.trace(B) * A - np.trace(A) * B)
print("   torsion of (A^1): alpha(A,B)-alpha(B,A) = (1+4lam)(trB A - trA B):", np.allclose(tors, (1 + 4 * LAM) * tt),
      "; nonzero:", np.abs(tors).max() > 0.5)


# ---- E3: holonomy, Nomizu / Kobayashi-Nomizu II X.4.1
def hol_alg(alpha, label):
    Lam = [alpha[:, i, :] for i in range(10)]
    R0 = []
    for i in range(10):
        for j in range(i + 1, 10):
            brk = m_basis[i] @ m_basis[j] - m_basis[j] @ m_basis[i]  # in h
            R0.append(Lam[i] @ Lam[j] - Lam[j] @ Lam[i] - adm(brk))
    R0 = [r for r in R0 if np.linalg.norm(r) > 1e-12]
    if not R0:
        print("   %-46s hol dim 0" % label)
        return 0, []
    # smallest subspace containing R0 and stable under [Lam(A), .]; then check it is a Lie algebra
    B = span_basis(R0)
    while True:
        cur = [x.reshape(10, 10) for x in B]
        new = list(cur)
        for L in Lam:
            for a in cur:
                new.append(L @ a - a @ L)
        B2 = span_basis(new)
        if B2.shape[0] == B.shape[0]:
            break
        B = B2
    cur = [x.reshape(10, 10) for x in B]
    d2, bas = lie_closure(cur)
    inso = all(np.allclose(x.T @ GMm + GMm @ x, 0, atol=1e-8) for x in bas)
    inL = all(in_span(x, adL) for x in bas)
    ks = killing_signature(bas) if d2 <= 45 else None
    print("   %-46s hol dim %2d (Lie closure %2d) in so(6,4): %s ; inside Lorentz image: %s ; Killing (neg,0,pos): %s"
          % (label, B.shape[0], d2, inso, inL, ks))
    return d2, bas


print("E3 holonomy algebras (algebraic formula)")
hol_alg(np.zeros((10, 10, 10)), "canonical")
for t in (0.3, 1.0, -2.0):
    hol_alg(t * w, "metric with torsion, t = %g" % t)
# E4: conformal-metric family: t (A^1) + c b3 ; torsion-free iff c*(trA B - trB A) + t(1+4lam)(trB A - trA B) = 0
for t in (0.3, 1.0):
    c = t * (1 + 4 * LAM)
    al = t * w + c * b[2]
    tf = np.allclose(al, al.transpose(0, 2, 1))
    hol_alg(al, "t(A^1)+c b3, c=t(1+4lam), t=%g torsion-free:%s" % (t, tf))
hol_alg(0.7 * b[2], "c b3 only")

# ---- chart check: connections on the cone of Lorentzian metrics, linear chart
print("E3/E4 chart check (curvature at a random Lorentzian g by central differences of a closed-form Gamma)")
GMcache = {}


def Gam(g, l, k, t=0.0, s=0.0):
    gi = np.linalg.inv(g)
    out = -(l @ gi @ k + k @ gi @ l) / 2
    if t != 0.0:
        out = out + t * (Gform(g, k, g, LAM) * l - Gform(l, k, g, LAM) * g)
    if s != 0.0:
        # Levi-Civita of e^{2 phi} G, phi = (s/2) log|det g| : + dphi(l)k + dphi(k)l - G(l,k) grad phi
        out = out + (s / 2) * (np.trace(gi @ l) * k + np.trace(gi @ k) * l) - Gform(l, k, g, LAM) * s * g / (2 * (1 + 4 * LAM))
    return out


def rand_lorentz():
    A = np.eye(4) + 0.3 * rng.standard_normal((4, 4))
    return A.T @ ETA @ A


def check_metric(g, t, s, eps=1e-6):
    """max |D_l (|det g|^s G(h,k)) - G'(Gam(l,h),k) - G'(h,Gam(l,k))| and torsion"""
    err = 0.0
    for _ in range(12):
        l, h, k = [mat(rng.standard_normal(10)) for _ in range(3)]
        f = lambda gg: abs(np.linalg.det(gg)) ** s * Gform(h, k, gg, LAM)
        d = (f(g + eps * l) - f(g - eps * l)) / (2 * eps)
        sc = abs(np.linalg.det(g)) ** s
        r = d - sc * (Gform(Gam(g, l, h, t, s), k, g, LAM) + Gform(h, Gam(g, l, k, t, s), g, LAM))
        err = max(err, abs(r))
    return err


def curv_ops(g, t, s, eps=1e-5):
    """list of 10x10 curvature operators R(e_i,e_j) at g"""
    def Gop(gg, i):
        return np.array([vec(Gam(gg, SB[i], SB[j], t, s)) for j in range(10)]).T
    G0 = [Gop(g, i) for i in range(10)]
    dG = [[(Gop(g + eps * SB[a], i) - Gop(g - eps * SB[a], i)) / (2 * eps) for i in range(10)] for a in range(10)]
    out = []
    for a in range(10):
        for c in range(a + 1, 10):
            out.append(dG[a][c] - dG[c][a] + G0[a] @ G0[c] - G0[c] @ G0[a])
    return out


for (t, s, lab) in [(0.0, 0.0, "canonical = LC of G_lam"), (0.7, 0.0, "LC + t(.^g), metric, torsion"),
                    (0.0, 0.5, "LC of |det g|^(1/2) G  (DeWitt's densitised supermetric)"),
                    (0.0, -0.3, "LC of |det g|^(-0.3) G")]:
    g = rand_lorentz()
    me = check_metric(g, t, s)
    ops = [r for r in curv_ops(g, t, s) if np.linalg.norm(r) > 1e-6]
    GMg = Gmat(g, LAM)
    d, bas = lie_closure(ops, tol=1e-5) if ops else (0, [])
    inso = all(np.allclose(x.T @ GMg + GMg @ x, 0, atol=1e-4) for x in bas)
    # torsion: symmetric in (l,k)?
    l, k = mat(rng.standard_normal(10)), mat(rng.standard_normal(10))
    tor = np.abs(Gam(g, l, k, t, s) - Gam(g, k, l, t, s)).max()
    print("   %-58s metricity residual %.1e ; torsion %.2f ; Lie algebra generated by R at one point: %d ; in so(G_g): %s"
          % (lab, me, tor, d, inso))

# ---- E5: polarisation obstructions
print("E5")
rL = [rho(X) for X in Ls]
GM = Gmat()
print("   ad on m equivalent to rho on Sym^2 (same Casimir spectrum):",
      np.allclose(np.sort(np.linalg.eigvals(sum(x @ x for x in adL[:3]) - sum(x @ x for x in adL[3:])).real),
                  np.sort(np.linalg.eigvals(sum(x @ x for x in rL[:3]) - sum(x @ x for x in rL[3:])).real)))
Op = np.vstack([np.kron(x, np.eye(10)) - np.kron(np.eye(10), x.T) for x in rL])
sv = np.linalg.svd(Op, compute_uv=False)
print("   dim commutant of rho(so(1,3)) in gl(10):", int((sv < 1e-9).sum()))
sob = so_basis(GM)
Bso = np.array([x.ravel() for x in sob]).T


def ad_so(x):
    return np.array([np.linalg.lstsq(Bso, (x @ y - y @ x).ravel(), rcond=None)[0] for y in sob]).T


adso = [ad_so(x) for x in rL]
C = -sum(a @ a for a in adso[:3]) + sum(a @ a for a in adso[3:])  # J^2 - K^2
evc = np.round(np.linalg.eigvals(C).real, 6)
vals, cnt = np.unique(evc, return_counts=True)
print("   Casimir (J^2-K^2) on so(6,4): eigenvalue: multiplicity", dict(zip(vals, cnt)))
sv = np.linalg.svd(np.vstack(adso), compute_uv=False)
print("   invariants of Lorentz in so(6,4):", int((sv < 1e-9).sum()))
# invariant subspaces: commutant 2-dim with real spectrum => invariant subspaces 0,1,9,10 (Schur); no 6-plane.

# half-spin modules: Cl(6,4) on C^32
s1 = np.array([[0, 1], [1, 0]], dtype=complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0 + 0j, -1.0])
I2 = np.eye(2, dtype=complex)


def kron(*a):
    out = np.array([[1.0 + 0j]])
    for x in a:
        out = np.kron(out, x)
    return out


E = []
for kk in range(5):
    E.append(kron(*([s3] * kk + [s1] + [I2] * (4 - kk))))
    E.append(kron(*([s3] * kk + [s2] + [I2] * (4 - kk))))
# orthonormal basis of (Sym^2, G): diagonalise
evG, U = np.linalg.eigh(GM)
fr = U / np.sqrt(np.abs(evG))  # columns f_a with G(f_a,f_b) = sign_a delta
sg = np.sign(evG)
Gam_ = [E[a] if sg[a] > 0 else 1j * E[a] for a in range(10)]  # Gamma_a^2 = sign_a
chi = kron(s3, s3, s3, s3, s3)


def spin_lift(X):
    # X in so(G) in coordinates; components X^a_b in the frame; lift = (1/4) sum X_ab Gamma^a Gamma^b
    Xf = np.linalg.inv(fr) @ X @ fr
    out = np.zeros((32, 32), dtype=complex)
    for a in range(10):
        for b_ in range(10):
            out += 0.25 * Xf[a, b_] * sg[a] * Gam_[a] @ Gam_[b_] * sg[a] * sg[b_] / sg[a]
    return out


def spin_lift2(X):
    Xf = np.linalg.inv(fr) @ X @ fr  # X f_b = sum_a Xf[a,b] f_a
    out = np.zeros((32, 32), dtype=complex)
    for a in range(10):
        for b_ in range(10):
            # generator with [S, Gamma_c] = sum_a Xf[a,c] Gamma_a : S = (1/4) sum_{a,b} Xf[a,b] sg[b] Gamma_a Gamma_b
            out += 0.25 * Xf[a, b_] * sg[b_] * Gam_[a] @ Gam_[b_]
    return out


S = [spin_lift2(x) for x in rL]
okv = all(np.allclose(S[i] @ Gam_[c] - Gam_[c] @ S[i], sum((np.linalg.inv(fr) @ rL[i] @ fr)[a, c] * Gam_[a] for a in range(10)))
          for i in range(6) for c in range(10))
print("   spin lift is the vector action on the Gammas:", okv,
      "; [S(J1),S(J2)] = +-S(J3):", np.allclose(S[0] @ S[1] - S[1] @ S[0], S[2]) or np.allclose(S[0] @ S[1] - S[1] @ S[0], -S[2]))
for sign in (+1, -1):
    Pc = (np.eye(32) + sign * chi) / 2
    cols = np.linalg.svd(Pc)[0][:, :16]
    Sr = [cols.conj().T @ x @ cols for x in S]
    sv = np.linalg.svd(np.vstack(Sr), compute_uv=False)
    Cas = -sum(x @ x for x in Sr[:3]) + sum(x @ x for x in Sr[3:])
    print("   half-spin module chi=%+d: invariant vectors: %d ; Casimir eigenvalues:" % (sign, int((sv < 1e-9).sum())),
          np.unique(np.round(np.linalg.eigvals(Cas).real, 6)))
