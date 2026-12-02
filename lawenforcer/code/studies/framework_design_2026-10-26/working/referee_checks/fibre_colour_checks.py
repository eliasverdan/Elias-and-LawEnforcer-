"""Referee checks for framework_design_2026-10-26 NOTE.md section 8.3.

V = Sym^2(R^{1,3})^* (lower-index symmetric h_{mu nu}), eta = diag(-1,1,1,1),
G_lam(h,k) = tr(eta h eta k) + lam tr(eta h) tr(eta k), lam = -1/2.

Checks
 C1 inertia (6,4); standard majorant V- = span(h_0i, eta), V+ = G-complement.
 C2 TT modes of a wave along z (h11-h22, h12) lie in V+ of the standard majorant;
    for boosted majorants they acquire V- components (frame dependence), but their
    V+ component never vanishes (positive norm, gauge null and G-orthogonal).
 C3 so(6)=so(V+) contains su(3) (commutant of a complex structure J, J-trace zero);
    su(3) has no invariant vector in V+ (several random J).
 C4 su(3) does not preserve the on-shell polarisation space of the wave
    (TT + pure gauge for null k): colour "triplet" of physical modes is ill-defined.
 C5 matter source T^{mu nu} = u^mu u^nu as a linear functional on V:
    is T a singlet under the fibre su(3) (T o X = 0 for all X)?  For u = e0 and random u.
    G-dual of T has positive norm (1+lam) so it has a V+ component for EVERY majorant.
 C6 static Newtonian perturbation h_N ~ diag(1,1,1,1) with spatial wave vector:
    can a gauge transformation put it into V- (colour singlet part)?
"""
import numpy as np

rng = np.random.default_rng(20261026)
lam = -0.5
eta = np.diag([-1.0, 1, 1, 1])

# basis of symmetric 4x4
basis = []
for a in range(4):
    for b in range(a, 4):
        E = np.zeros((4, 4))
        if a == b:
            E[a, a] = 1.0
        else:
            E[a, b] = E[b, a] = 1.0
        basis.append(E)
N = len(basis)


def G(h, k):
    return np.trace(eta @ h @ eta @ k) + lam * np.trace(eta @ h) * np.trace(eta @ k)


def coords(h):
    # h_ab for a<=b
    return np.array([h[a, b] for a in range(4) for b in range(a, 4)])


def mat(c):
    return sum(ci * Bi for ci, Bi in zip(c, basis))


M = np.array([[G(Bi, Bj) for Bj in basis] for Bi in basis])
ev = np.linalg.eigvalsh(M)
print("C1 inertia (pos,neg):", (ev > 1e-12).sum(), (ev < -1e-12).sum())


def majorant(Lam):
    """V- = Lam . (shifts, eta) under congruence h -> Lam^{-T} h Lam^{-1}; returns
    G-orthonormal bases W+ (10x6), W- (10x4) in coordinates."""
    Li = np.linalg.inv(Lam)
    act = lambda h: Li.T @ h @ Li
    vm = [act(basis[i]) for i in range(N) if i in (1, 2, 3)] + [act(eta)]
    Wm = np.array([coords(h) for h in vm]).T
    # G-orthocomplement
    C = Wm.T @ M  # 4x10
    _, s, vt = np.linalg.svd(C)
    Wp = vt[4:].T
    # orthonormalise
    Gp = Wp.T @ M @ Wp
    Wp = Wp @ np.linalg.inv(np.linalg.cholesky(Gp)).T
    Gm = -(Wm.T @ M @ Wm)
    Wm = Wm @ np.linalg.inv(np.linalg.cholesky(Gm)).T
    assert np.allclose(Wp.T @ M @ Wp, np.eye(6), atol=1e-9)
    assert np.allclose(Wm.T @ M @ Wm, -np.eye(4), atol=1e-9)
    assert np.allclose(Wp.T @ M @ Wm, 0, atol=1e-9)
    return Wp, Wm


def split(c, Wp, Wm):
    """coefficients of c along V+ and V-."""
    a = Wp.T @ M @ c
    b = -(Wm.T @ M @ c)
    return a, b


Wp, Wm = majorant(np.eye(4))
lapse = coords(np.diag([1, 1 / 3, 1 / 3, 1 / 3]))
a, b = split(lapse, Wp, Wm)
print("C1 lapse-like diag(1,1/3,1/3,1/3): |V- part| =", np.linalg.norm(b))
traceless_spatial = coords(np.diag([0, 1, -1, 0]))
print("C1 spatial traceless: |V- part| =", np.linalg.norm(split(traceless_spatial, Wp, Wm)[1]))

# C2
tt1 = coords(np.diag([0, 1.0, -1, 0]))
E12 = np.zeros((4, 4)); E12[1, 2] = E12[2, 1] = 1.0
tt2 = coords(E12)
for name, t in (("h11-h22", tt1), ("h12", tt2)):
    a, b = split(t, Wp, Wm)
    print(f"C2 standard majorant {name}: |V+|={np.linalg.norm(a):.4f} |V-|={np.linalg.norm(b):.2e} G-norm={t@M@t:.3f}")


def boost(axis, r):
    L = np.eye(4)
    c, s = np.cosh(r), np.sinh(r)
    L[0, 0] = L[axis, axis] = c
    L[0, axis] = L[axis, 0] = s
    return L


def random_lorentz():
    # random boost times random rotation
    v = rng.normal(size=3)
    v = v / np.linalg.norm(v) * rng.uniform(0.1, 2.5)
    r = np.linalg.norm(v)
    n = v / r
    L = np.eye(4)
    L[0, 0] = np.cosh(r)
    L[0, 1:] = L[1:, 0] = np.sinh(r) * n
    L[1:, 1:] = np.eye(3) + (np.cosh(r) - 1) * np.outer(n, n)
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    R = np.eye(4); R[1:, 1:] = Q
    return L @ R


minVp = 1e9
maxVm = 0
for trial in range(200):
    Lam = random_lorentz()
    Wpb, Wmb = majorant(Lam)
    for t in (tt1, tt2):
        a, b = split(t, Wpb, Wmb)
        minVp = min(minVp, np.linalg.norm(a))
        maxVm = max(maxVm, np.linalg.norm(b))
Wpx, Wmx = majorant(boost(1, 0.7))
a, b = split(tt1, Wpx, Wmx)
print(f"C2 boost along x (r=0.7): h11-h22 |V-| = {np.linalg.norm(b):.4f} (nonzero => 'lies in V+' is frame-dependent)")
print(f"C2 200 random majorants: max |V-| of TT = {maxVm:.3f}; min |V+| of TT = {minVp:.3f} (>0 always)")

# gauge directions for null k along z, lower index k = (-1,0,0,1)
k = np.array([-1.0, 0, 0, 1])
gauge = []
for m in range(4):
    xi = np.zeros(4); xi[m] = 1
    gauge.append(coords(np.outer(k, xi) + np.outer(xi, k)))
gauge = np.array(gauge).T
print("C2 gauge plane Gram (should be 0):", np.abs(gauge.T @ M @ gauge).max(),
      " G(TT, gauge) max:", np.abs(np.array([tt1, tt2]) @ M @ gauge).max())

# C3 so(6) on V+, su(3) for a complex structure
def su3_basis(J):
    # antisymmetric 6x6 A with AJ=JA and tr(JA)=0
    antis = []
    for i in range(6):
        for j in range(i + 1, 6):
            A = np.zeros((6, 6)); A[i, j] = 1; A[j, i] = -1
            antis.append(A)
    rows = []
    for A in antis:
        rows.append(np.concatenate([(A @ J - J @ A).ravel(), [np.trace(J @ A)]]))
    R = np.array(rows).T  # constraints x 15
    _, s, vt = np.linalg.svd(R)
    null = vt[(s > 1e-10).sum():]
    return [sum(c * A for c, A in zip(v, antis)) for v in null]


J0 = np.zeros((6, 6))
for i in range(3):
    J0[2 * i, 2 * i + 1] = -1; J0[2 * i + 1, 2 * i] = 1
for trial in range(5):
    Q, _ = np.linalg.qr(rng.normal(size=(6, 6)))
    J = Q @ J0 @ Q.T if trial else J0
    S = su3_basis(J)
    stack = np.vstack(S)
    inv = 6 - np.linalg.matrix_rank(stack, tol=1e-9)
    print(f"C3 complex structure #{trial}: dim su(3) = {len(S)}, invariant vectors in V+ = {inv}")

S = su3_basis(J0)


def X_on_V(A, Wp=Wp):
    # h -> W+ A W+^T M h (acts on V+, kills V-)
    return Wp @ A @ Wp.T @ M


Xs = [X_on_V(A) for A in S]

# Lorentz generators on V and commutation
def lorentz_gens():
    gens = []
    for (a, b) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]:
        L = np.zeros((4, 4))
        if a == 0:
            L[0, b] = L[b, 0] = 1
        else:
            L[a, b] = 1; L[b, a] = -1
        # action on lower-index h: h -> -(L^T h + h L)
        Xl = np.array([coords(-(L.T @ mat(e) + mat(e) @ L)) for e in np.eye(N)]).T
        gens.append(Xl)
    return gens


Lg = lorentz_gens()
comm = max(np.abs(X @ Y - Y @ X).max() for X in Xs for Y in Lg)
print(f"C3 max |[su(3), Lorentz]| on V = {comm:.3f} (nonzero: H6 second way)")

# C4 on-shell polarisations for null k: E(eps)=0, lin. Ricci for plane wave
etai = eta
def ricci_lin(h):
    ku = etai @ k  # upper
    kh = h @ ku  # (k.h)_mu
    trh = np.trace(etai @ h)
    return np.outer(k, kh) + np.outer(kh, k) - np.outer(k, k) * trh  # k^2 = 0
R = np.array([coords(ricci_lin(mat(e))) for e in np.eye(N)]).T
_, s, vt = np.linalg.svd(R)
onshell = vt[(s > 1e-10).sum():].T
print("C4 dim on-shell polarisation space (TT + gauge) =", onshell.shape[1])
P = np.column_stack([tt1, tt2])
img = np.column_stack([X @ P for X in Xs])
Q, _ = np.linalg.qr(onshell)
out = img - Q @ (Q.T @ img)
print(f"C4 rank of su(3).TT = {np.linalg.matrix_rank(img, 1e-9)}; "
      f"max component outside on-shell space = {np.abs(out).max():.3f}; "
      f"rank outside = {np.linalg.matrix_rank(out, 1e-9)}")

# C5 matter source
def T_functional(u):
    return np.array([u @ mat(e) @ u for e in np.eye(N)])  # T(h) = u^mu u^nu h_munu


def singlet_defect(Tf):
    return max(np.abs(Tf @ X).max() for X in Xs)


u0 = np.array([1.0, 0, 0, 0])
print(f"C5 dust at rest: max |T(X h)| over su(3), basis h = {singlet_defect(T_functional(u0)):.4f} (0 iff colour singlet)")
worst = 1e9
for trial in range(200):
    v = rng.normal(size=3) * rng.uniform(0, 1.5)
    gam = np.sqrt(1 + v @ v)
    u = np.concatenate([[gam], v])
    worst = min(worst, singlet_defect(T_functional(u)))
print(f"C5 200 random timelike u: min singlet defect = {worst:.4f}")
# radiation (null) source and pure pressure source
un = np.array([1.0, 0, 0, 1])
print(f"C5 null dust (radiation) along z: singlet defect = {singlet_defect(T_functional(un)):.4f}")
# G-dual norm of dust T
Tf = T_functional(u0)
Tflat = np.linalg.solve(M, Tf)
print(f"C5 G-norm of G-dual of u u (expect 1+lam = {1+lam}): {Tflat @ M @ Tflat:.4f} "
      "(positive => nonzero V+ part for every majorant)")
Tg = T_functional(np.array([1.0, 0, 0, 0]))
# a source proportional to the inverse metric (vacuum energy) T^{mu nu} = -rho eta^{mu nu}
Tvac = np.array([np.trace(etai @ mat(e)) for e in np.eye(N)])  # eta^{mu nu} h_{mu nu}
print(f"C5 vacuum-energy source eta^(mu nu): singlet defect = {singlet_defect(Tvac):.2e}")

# C6 static Newtonian field, spatial wave vector along z
hN = coords(np.diag([1.0, 1, 1, 1]))
ks = np.array([0.0, 0, 0, 1])
gs = []
for m in range(4):
    xi = np.zeros(4); xi[m] = 1
    gs.append(coords(np.outer(ks, xi) + np.outer(xi, ks)))
gs = np.array(gs).T
# minimise |V+ part of hN + gs xi|
Ap = Wp.T @ M @ gs
bp = Wp.T @ M @ hN
xi, *_ = np.linalg.lstsq(Ap, -bp, rcond=None)
res = np.linalg.norm(Ap @ xi + bp)
print(f"C6 Newtonian diag(1,1,1,1): |V+ part| = {np.linalg.norm(bp):.4f}; "
      f"min over gauge = {res:.4f} (>0: cannot be gauged into V-)")

# C7 weak-only fibre action: so(4) = so(V-) acting on V-, trivial on V+.
# (a) TT modes (majorant frame) are so(4)-neutral; (b) can the Newtonian field be gauged into V+?
Am = Wm.T @ M @ gs  # V- coefficients of gauge directions (up to sign)
bm = Wm.T @ M @ hN
xi2, *_ = np.linalg.lstsq(Am, -bm, rcond=None)
print(f"C7 Newtonian diag(1,1,1,1): |V- part| = {np.linalg.norm(bm):.4f}; min over gauge = {np.linalg.norm(Am @ xi2 + bm):.2e}")
# (c) dust at rest as functional: does it kill V-?  T(W- basis)
print("C7 dust-at-rest T on V- basis:", np.round(T_functional(u0) @ Wm, 4))
print("C7 TT modes V- part (standard majorant):", np.linalg.norm(split(tt1, Wp, Wm)[1]), np.linalg.norm(split(tt2, Wp, Wm)[1]))
