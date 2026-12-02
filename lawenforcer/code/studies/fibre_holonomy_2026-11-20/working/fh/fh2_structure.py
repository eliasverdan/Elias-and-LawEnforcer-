# fh2_structure.py : H2, spinors and invariant forms on (F, |det g|^s G_lam), lam = -1/2.  Output: out_fh2.txt
# EXPECTED (written before the first run):
#  S0 Cl(6,4) on C^32: rho_S is a homomorphism and [rho_S(X), gamma(v)] = gamma(Xv).
#  S1 parallel spinors: the common kernel of rho_S(R(A,B)) on C^32 is 0 for s = 0 (MAS: no Lorentz-invariant
#     spinor) and for every s != 0 sampled (the curvature at a point spans so(6,3) or generates it).
#  S2 Killing spinors on the base N = SL(4,R)/SO(1,3) (metric tr, signature (6,3), Ric = -tr): integrability
#     (R_N(A,B) + c A^B) psi = 0 on m0; common kernel 0 for all c on a grid, including the Einstein value c = 1/8
#     (the cone statement: parallel spinor on the cone <=> Killing spinor on the base) and c = 0, 3/4.
#     Killing spinors on F itself reduce to parallel ones (the trace direction is in the nullity): none.
#  S3 twistor spinors: necessary condition W(A,B).phi = 0; W = R at kappa = 1/8; common kernel 0. So none, for
#     every s (the Weyl tensor does not depend on s).
#  S4 Lorentz-invariant forms on m0: degrees 0, 4, 5, 9 only, one each (Poincare polynomial (1+t^4)(1+t^5) of the
#     compact dual SU(4)/SO(4)); on m: times (1+t).  The first Pontryagin form tr(R^R) of the tautological R^4
#     bundle and of TF vanishes identically (any s); the Euler (Pfaffian) 4-form of the tautological bundle is
#     nonzero and spans the invariant 4-forms.  No invariant 2-form (no symplectic / Kaehler structure), no
#     invariant 3-form.
import itertools
import numpy as np
from fhcommon import *

out = open('out_fh2.txt', 'w')


def P(*a):
    print(*a)
    print(*a, file=out)
    out.flush()


rng = np.random.default_rng(3)
eta = np.diag([1.0, -1.0, -1.0, -1.0])
F = Fibre(eta, -0.5)
E = np.eye(10)
pairs = [(i, j) for i in range(10) for j in range(i + 1, 10)]


def hm(entries):
    h = np.zeros((4, 4))
    for (i, j), val in entries.items():
        h[i, j] = val
        h[j, i] = val
    return F.vec(h)


Vp = [hm({(1, 2): 1}), hm({(1, 3): 1}), hm({(2, 3): 1}), hm({(1, 1): 1, (2, 2): -1}),
      hm({(1, 1): 1, (2, 2): 1, (3, 3): -2}), hm({(0, 0): 1, (1, 1): 1 / 3, (2, 2): 1 / 3, (3, 3): 1 / 3})]
Vm = [hm({(0, 1): 1}), hm({(0, 2): 1}), hm({(0, 3): 1}), F.vec(eta)]
frame = [v / np.sqrt(abs(v @ F.GM @ v)) for v in Vp + Vm]
eps = np.array([1] * 6 + [-1] * 4)
Gf = np.array([[a @ F.GM @ b for b in frame] for a in frame])
assert np.abs(Gf - np.diag(eps)).max() < 1e-12
FR = np.array(frame).T  # columns = frame vectors

# gamma matrices
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]])
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)


def kron(*ms):
    o = np.array([[1.0 + 0j]])
    for m in ms:
        o = np.kron(o, m)
    return o


gam = []
for k in range(5):
    gam.append(kron(*([s3] * k + [s1] + [I2] * (4 - k))))
    gam.append(kron(*([s3] * k + [s2] + [I2] * (4 - k))))
gam = [gam[a] if eps[a] > 0 else 1j * gam[a] for a in range(10)]
ok = max(np.abs(gam[a] @ gam[b] + gam[b] @ gam[a] - 2 * (eps[a] if a == b else 0) * np.eye(32)).max() for a in range(10) for b in range(10))
gup = [eps[a] * gam[a] for a in range(10)]


def rhoS(X):
    Xf = np.diag(eps) @ np.linalg.solve(FR, X @ FR)  # X_ab = G(e_a, X e_b)
    o = np.zeros((32, 32), dtype=complex)
    for a in range(10):
        for b in range(10):
            if abs(Xf[a, b]) > 1e-14:
                o += 0.25 * Xf[a, b] * gup[a] @ gup[b]
    return o


def gamma_v(v):
    c = np.linalg.solve(FR, v)
    return sum(c[a] * gam[a] for a in range(10))


X1 = F.wedge(rng.normal(size=10), rng.normal(size=10))
X2 = F.wedge(rng.normal(size=10), rng.normal(size=10))
v = rng.normal(size=10)
P('S0 Clifford relations %.1e ; homomorphism %.1e ; vector covariance %.1e'
  % (ok, np.abs(rhoS(X1 @ X2 - X2 @ X1) - (rhoS(X1) @ rhoS(X2) - rhoS(X2) @ rhoS(X1))).max(),
     np.abs(rhoS(X1) @ gamma_v(v) - gamma_v(v) @ rhoS(X1) - gamma_v(X1 @ v)).max()))


def common_kernel(ops):
    M = np.vstack(ops)
    sv = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(sv < 1e-9 * sv[0])), sv[-1] / sv[0]


# S1
for sval in [0.0, 0.5, 1 / np.sqrt(8), np.sqrt(0.75), 1.0]:
    ops = [rhoS(F.R(E[i], E[j], sval)) for (i, j) in pairs]
    d, r = common_kernel(ops)
    P('S1 s=%.4f : dim of the common kernel of rho_S(R(A,B)) on C^32 = %d (smallest/largest singular value %.3f)' % (sval, d, r))

# S2
m0 = [F.traceless(E[i]) for i in range(10)]
Rs = {(i, j): F.Rsym(m0[i], m0[j]) for (i, j) in pairs}
Ws = {(i, j): F.wedge(m0[i], m0[j]) for (i, j) in pairs}
RsS = {p: rhoS(Rs[p]) for p in pairs}
WsS = {p: rhoS(Ws[p]) for p in pairs}
worst = (None, 1e9)
dims = set()
grid = sorted(set(list(np.linspace(-2, 2, 81)) + [0.125, 0.75, 0.0]))
for c in grid:
    d, r = common_kernel([RsS[p] + c * WsS[p] for p in pairs])
    dims.add(d)
    if r < worst[1]:
        worst = (c, r)
P('S2 Killing-spinor integrability on N, (R_N + c A^B) psi = 0, c on a grid of %d values in [-2,2] incl. 0, 1/8, 3/4:' % len(grid))
P('   kernel dimensions found: %s ; smallest relative singular value %.4f at c = %.3f' % (sorted(dims), worst[1], worst[0]))
for c in (0.0, 0.125, 0.75):
    d, r = common_kernel([RsS[p] + c * WsS[p] for p in pairs])
    P('   c = %.3f : kernel dim %d (rel. s.v. %.4f) ; span of the operators R_N + c A^B: %d' % (c, d, r, dim_span([Rs[p] + c * Ws[p] for p in pairs])))

# S3  Weyl
Ric = np.zeros((10, 10))
Rm = [[F.R(E[i], E[j], 0.5) for j in range(10)] for i in range(10)]
for b in range(10):
    for c in range(10):
        Ric[b, c] = sum(Rm[a][b][a, c] for a in range(10))
Gi = np.linalg.inv(F.GM)
Sch = (Gi @ Ric - np.trace(Gi @ Ric) / 18.0 * np.eye(10)) / 8.0
Wl = {(i, j): Rm[i][j] - F.wedge(Sch @ E[i], E[j]) - F.wedge(E[i], Sch @ E[j]) for (i, j) in pairs}
d, r = common_kernel([rhoS(Wl[p]) for p in pairs])
P('S3 twistor-spinor condition W(A,B) phi = 0: kernel dim %d (rel. s.v. %.4f) ; span of W(A,B): %d ; W = R at kappa = 1/8: %.1e'
  % (d, r, dim_span(list(Wl.values())), max(np.abs(Wl[p] - F.R(E[p[0]], E[p[1]], 1 / np.sqrt(8))).max() for p in pairs)))

# S4 invariant forms
LG = lorentz_gens(eta)
rhoL = [F.ad(X) for X in LG]
# restrict to m0: basis of m0 (9) in coordinates
B0 = span_basis([F.traceless(E[i]) for i in range(10)]).T  # 10 x 9 orthonormal (Euclidean) columns
B0p = np.linalg.pinv(B0)
L9 = [B0p @ r_ @ B0 for r_ in rhoL]
Par9 = B0p @ F.op_from_A(lambda A: np.diag([1.0, -1, -1, -1]) @ A @ np.diag([1.0, -1, -1, -1])) @ B0
Tim9 = B0p @ F.op_from_A(lambda A: np.diag([-1.0, 1, 1, 1]) @ A @ np.diag([-1.0, 1, 1, 1])) @ B0


def ext_derivation(L, k):
    n_ = L.shape[0]
    subs = list(itertools.combinations(range(n_), k))
    pos = {s_: i for i, s_ in enumerate(subs)}
    M = np.zeros((len(subs), len(subs)))
    for s_ in subs:
        for slot, i in enumerate(s_):
            for j in range(n_):
                if abs(L[j, i]) < 1e-14:
                    continue
                new = list(s_)
                new[slot] = j
                if len(set(new)) < k:
                    continue
                perm = np.argsort(new)
                sign = np.linalg.det(np.eye(k)[perm])
                M[pos[tuple(sorted(new))], pos[s_]] += sign * L[j, i]
    return M


def ext_power(Mx, k):
    n_ = Mx.shape[0]
    subs = list(itertools.combinations(range(n_), k))
    return np.array([[np.linalg.det(Mx[np.ix_(a, b)]) for b in subs] for a in subs])


res = []
for k in range(10):
    if k == 0:
        res.append((1, 1, 1))
        continue
    M = np.vstack([ext_derivation(L, k) for L in L9])
    u_, sv, vt = np.linalg.svd(M)
    nul = vt[int(np.sum(sv > 1e-9 * sv[0])):]
    d = nul.shape[0]
    dP = dT = 0
    if d > 0:
        EP = ext_power(Par9, k)
        ET = ext_power(Tim9, k)
        dP = sum(1 for v_ in nul if np.abs(EP @ v_ - v_).max() < 1e-8)
        dT = sum(1 for v_ in nul if np.abs(ET @ v_ - v_).max() < 1e-8)
    res.append((d, dP, dT))
P('S4 dim of SO_0(1,3)-invariants in Lambda^k m0 (vectors; forms are dual), k = 0..9:', [r_[0] for r_ in res])
P('   of these, invariant also under spatial parity:', [r_[1] for r_ in res], ' ; under time reflection:', [r_[2] for r_ in res])


def four_form(Q):
    """antisymmetrisation of a pair-pair symmetric bilinear Q[(a,b),(c,d)] over 4 slots, on the m0 basis"""
    vals = []
    for (a, b, c, d) in itertools.combinations(range(9), 4):
        vals.append(Q(a, b, c, d) - Q(a, c, b, d) + Q(a, d, b, c))
    return np.array(vals)


b0 = [B0[:, i] for i in range(9)]
Om = [[-0.25 * ((F.gi @ F.mat(x)) @ (F.gi @ F.mat(y)) - (F.gi @ F.mat(y)) @ (F.gi @ F.mat(x))) for y in b0] for x in b0]  # so(1,3)-valued curvature on R^4
p1_taut = four_form(lambda a, b, c, d: np.trace(Om[a][b] @ Om[c][d]))
lev = np.zeros((4, 4, 4, 4))
for perm in itertools.permutations(range(4)):
    lev[perm] = np.linalg.det(np.eye(4)[list(perm)])
low = lambda X: eta @ X
eul = four_form(lambda a, b, c, d: np.einsum('ijkl,ij,kl->', lev, low(Om[a][b]), low(Om[c][d])))
P('S4 tautological (R^4, g) bundle: max |p1 form| = %.1e ; max |Euler (Pfaffian) 4-form| = %.3f' % (np.abs(p1_taut).max(), np.abs(eul).max()))
for sval in (0.0, 0.5):
    RR = [[F.R(x, y, sval) for y in b0] for x in b0]
    p1_TF = four_form(lambda a, b, c, d: np.trace(RR[a][b] @ RR[c][d]))
    P('S4 p1 form tr(R^R) of TF restricted to m0, s=%.1f : max %.1e' % (sval, np.abs(p1_TF).max()))
# is the Euler form the invariant 4-form?  (invariance of eul under the derivations on Lambda^4 dual)
M4 = np.vstack([ext_derivation(-L.T, 4) for L in L9])
P('S4 Euler 4-form is Lorentz-invariant: %.1e (relative)' % (np.abs(M4 @ eul).max() / np.abs(eul).max()))
out.close()
