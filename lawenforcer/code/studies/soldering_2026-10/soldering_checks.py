"""Checks for the soldered SO(10) field theory (NOTE.md in this folder, section 1; 9 Oct 2026).

Set-up. V = Sym^2(R^4) (metric fluctuations at a point), basis of symmetric matrices orthonormal for tr(h k).
DeWitt form G_g(h,k) = tr(g^-1 h g^-1 k) + lam tr(g^-1 h) tr(g^-1 k). Internal E = R^10 with the SO(10) metric delta.
Soldering sigma: V -> E (10 x 10, invertible). Composite Phi = sigma G_g^-1 sigma^T (symmetric 10 x 10, 1 + 54).
  P1 absorption        P2 inertia (Sylvester)        P3 reference potential: vacua and spectrum
  P4 kinetic terms     P5 parity dictionary          P6 trace image T = sigma(g)
  P8 redundancy and Lorentz action                   P7 random-potential scan (scipy from scripts/_deps)
"""
import itertools
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "scripts" / "_deps"))
from scipy.optimize import minimize  # noqa: E402

sys.stdout.reconfigure(newline="\n")
SEED = 20261009
rng = np.random.default_rng(SEED)
T_START = time.time()

# ---------------------------------------------------------------- V = Sym^2(R^4)
basis = []
for i in range(4):
    for j in range(i, 4):
        E = np.zeros((4, 4))
        E[i, j] = E[j, i] = 1.0
        if i != j:
            E /= np.sqrt(2)
        basis.append(E)


def vec(h):
    return np.array([np.sum(b * h) for b in basis])


def rho(L):
    """Action h -> L h L^T on Sym^2, as a 10 x 10 matrix in the basis above."""
    return np.array([vec(L @ b @ L.T) for b in basis]).T


def drho(l):
    """Infinitesimal action h -> l h + h l^T."""
    return np.array([vec(l @ b + b @ l.T) for b in basis]).T


def dewitt(g, lam):
    gi = np.linalg.inv(g)
    G = np.zeros((10, 10))
    for a, ha in enumerate(basis):
        for b, hb in enumerate(basis):
            G[a, b] = np.trace(gi @ ha @ gi @ hb) + lam * np.trace(gi @ ha) * np.trace(gi @ hb)
    return G


def inertia(M, tol=1e-9):
    w = np.linalg.eigvalsh((M + M.T) / 2)
    s = max(1.0, np.max(np.abs(w)))
    return int(np.sum(w > tol * s)), int(np.sum(w < -tol * s)), int(np.sum(np.abs(w) <= tol * s))


eta4 = np.diag([1.0, -1.0, -1.0, -1.0])
eta10 = np.diag([1.0] * 6 + [-1.0] * 4)

# symmetric 10 x 10 basis, orthonormal for tr(X Y); kinetic term 1/2 tr(dPhi dPhi) = 1/2 sum (dphi_k)^2
sym_basis = []
for i in range(10):
    for j in range(i, 10):
        E = np.zeros((10, 10))
        E[i, j] = E[j, i] = 1.0
        if i != j:
            E /= np.sqrt(2)
        sym_basis.append(E)
so10 = []
for i, j in itertools.combinations(range(10), 2):
    T = np.zeros((10, 10))
    T[i, j], T[j, i] = 1.0, -1.0
    so10.append(T)


def sym_coords(X):
    return np.array([np.sum(B * X) for B in sym_basis])


def ps_projectors():
    """Orthonormal bases (55-dim coordinates) of the PS pieces of Sym^2(R^6 + R^4)."""
    I6 = np.zeros((10, 10)); I6[:6, :6] = np.eye(6) / np.sqrt(6)
    I4 = np.zeros((10, 10)); I4[6:, 6:] = np.eye(4) / np.sqrt(4)
    blocks = {"(6,2,2)": [], "(20',1,1)": [], "(1,3,3)": [], "singlets": [I6, I4]}
    for E in sym_basis:
        i, j = np.argwhere(np.abs(E) > 0)[0]
        if (i < 6) != (j < 6):
            blocks["(6,2,2)"].append(E)
        elif i < 6:
            blocks["(20',1,1)"].append(E - np.sum(E * I6) * I6)
        else:
            blocks["(1,3,3)"].append(E - np.sum(E * I4) * I4)
    out = {}
    for k, mats in blocks.items():
        M = np.array([sym_coords(B) for B in mats])
        _, s, Vt = np.linalg.svd(M, full_matrices=False)
        out[k] = Vt[: int(np.sum(s > 1e-9))].T
    return out


PR = ps_projectors()

print("=" * 116)
print("P1  absorption: G_{L g L^T} = rho(L)^-T G_g rho(L)^-1 (random Lorentzian g, random L in GL(4))")
worst = 0.0
for lam in (-0.5, -0.25, 0.3):
    for _ in range(5):
        A = rng.normal(size=(4, 4))
        g = A @ eta4 @ A.T
        L = rng.normal(size=(4, 4))
        lhs = dewitt(L @ g @ L.T, lam)
        R = rho(L)
        rhs = np.linalg.inv(R).T @ dewitt(g, lam) @ np.linalg.inv(R)
        worst = max(worst, np.max(np.abs(lhs - rhs)) / max(1.0, np.max(np.abs(lhs))))
print(f"  max relative residual over 15 cases: {worst:.1e}")
assert worst < 1e-9
print("  => Phi(L g L^T, sigma) = Phi(g, sigma rho(L)): a change of metric is a change of variables of sigma")

print("=" * 116)
print("P2  inertia of Phi = sigma G^-1 sigma^T for random invertible sigma (lambda = -1/4: inertia of G itself)")
for lam in (-1.0, -0.5, -0.3, -0.25, -0.2, 0.0, 0.5):
    G = dewitt(eta4, lam)
    if abs(lam + 0.25) < 1e-12:
        print(f"  lambda = {lam:+.2f}: G is degenerate, inertia (+,-,0) = {inertia(G)}; Phi undefined")
        continue
    ins = {inertia(S @ np.linalg.inv(G) @ S.T) for S in (rng.normal(size=(10, 10)) for _ in range(5))}
    print(f"  lambda = {lam:+.2f}: inertia (+,-,0) of Phi over 5 random sigma: {sorted(ins)}   [1 + 4 lambda = {1 + 4 * lam:+.2f}]")

print("=" * 116)
print("P3  reference potential V = k1/4 (tr Phi^2 - 10 a^2)^2 + k2/4 tr(Phi^2 - a^2)^2 on the 55 components")


def Vref(Phi, k1, k2, a):
    P2 = Phi @ Phi
    D = P2 - a * a * np.eye(10)
    return k1 / 4 * (np.trace(P2) - 10 * a * a) ** 2 + k2 / 4 * np.trace(D @ D)


def hessian55(f, Phi0, h=1e-4):
    n = len(sym_basis)
    H = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            Ei, Ej = sym_basis[i], sym_basis[j]
            H[i, j] = H[j, i] = (f(Phi0 + h * Ei + h * Ej) - f(Phi0 + h * Ei - h * Ej) - f(Phi0 - h * Ei + h * Ej)
                                 + f(Phi0 - h * Ei - h * Ej)) / (4 * h * h)
    return H


a = 1.0
for (k1, k2) in ((1.0, 0.5), (1.0, 0.0)):
    vals = ", ".join(f"({p},{10 - p}): {Vref(a * np.diag([1.0] * p + [-1.0] * (10 - p)), k1, k2, a):.1e}" for p in (6, 7, 10))
    print(f"  k1={k1}, k2={k2}: V at a * eta_(p,q): {vals}")
    H = hessian55(lambda P: Vref(P, k1, k2, a), a * eta10)
    w = np.linalg.eigvalsh(H)
    print(f"  k1={k1}, k2={k2}: Hessian at the (6,4) vacuum: {int(np.sum(np.abs(w) < 1e-5))} zero modes; distinct nonzero m^2: "
          f"{sorted(set(np.round(w[np.abs(w) >= 1e-5], 5)))}")
    for k, B in PR.items():
        ev = np.linalg.eigvalsh(B.T @ H @ B)
        print(f"      {k:10s} dim {B.shape[1]:2d}: m^2 in [{ev.min():.5f}, {ev.max():.5f}]")
print(f"  expected: (6,2,2) zero; (20',1,1), (1,3,3) at 2 k2 a^2; singlets 2 k2 a^2 and 2 k2 a^2 + 20 k1 a^2")

print("=" * 116)
print("P4  kinetic terms at Phi0 = diag(a 1_6, -b 1_4), a = 1, b = 1.5")
a_, b_ = 1.0, 1.5
Phi0 = np.diag([a_] * 6 + [-b_] * 4)
P0i = np.linalg.inv(Phi0)
K_flat = np.array([[np.sum(X * Y) for Y in sym_basis] for X in sym_basis])
K_geo = np.array([[np.trace(P0i @ X @ P0i @ Y) for Y in sym_basis] for X in sym_basis])
w, U = np.linalg.eigh(K_geo)
Uneg = U[:, w < 0]
ov = np.linalg.norm(PR["(6,2,2)"].T @ Uneg) ** 2 / max(1, Uneg.shape[1])
print(f"  flat metric tr(dPhi dPhi): inertia {inertia(K_flat)}")
print(f"  geometric metric tr(Phi^-1 dPhi Phi^-1 dPhi) of GL(10)/O(6,4): inertia {inertia(K_geo)}; "
      f"overlap of its negative space with the (6,2,2): {ov:.6f}")
C = [T @ Phi0 - Phi0 @ T for T in so10]
M_flat = np.array([[np.trace(Ci @ Cj) for Cj in C] for Ci in C])
M_geo = np.array([[np.trace(P0i @ Ci @ P0i @ Cj) for Cj in C] for Ci in C])
wf = np.linalg.eigvalsh(M_flat)
wg = np.linalg.eigvalsh(M_geo)
print(f"  so(10) vector mass matrix, flat kinetic term: inertia {inertia(M_flat)}, nonzero values "
      f"{sorted(set(np.round(wf[np.abs(wf) > 1e-9], 6)))}  [2(a+b)^2 = {2 * (a_ + b_) ** 2}]")
print(f"  so(10) vector mass matrix, geometric kinetic term: inertia {inertia(M_geo)}, nonzero values "
      f"{sorted(set(np.round(wg[np.abs(wg) > 1e-9], 6)))}  [-2(a+b)^2/(ab) = {-2 * (a_ + b_) ** 2 / (a_ * b_):.6f}]")
G = dewitt(eta4, -0.5)
print(f"  sigma kinetic term contracted with delta (x) G^-1: inertia {inertia(np.kron(np.eye(10), np.linalg.inv(G)))}")

print("=" * 116)
print("P5  parity dictionary: rho(P) for P = diag(1,-1,-1,-1), transported by a vacuum soldering (lambda = -1/2)")
w, U = np.linalg.eigh(G)
pos, neg = U[:, w > 0], U[:, w < 0]
RP = rho(np.diag([1.0, -1.0, -1.0, -1.0]))
print(f"  rho(P) preserves G: {np.allclose(RP.T @ G @ RP, G)}; det on V+ = {np.linalg.det(pos.T @ RP @ pos):+.3f}, "
      f"det on V- = {np.linalg.det(neg.T @ RP @ neg):+.3f}")
sigma0_inv = np.hstack([pos / np.sqrt(w[w > 0]), neg / np.sqrt(-w[w < 0])])   # columns: images of the E basis in V
sigma0 = np.linalg.inv(sigma0_inv)
print(f"  vacuum soldering gives Phi0 = sigma0 G^-1 sigma0^T = diag(+1 x6, -1 x4): "
      f"{np.allclose(sigma0 @ np.linalg.inv(G) @ sigma0.T, eta10)}")
PE = sigma0 @ RP @ sigma0_inv
print(f"  transported parity P_E in O(6) x O(4): {np.allclose(PE[:6, 6:], 0) and np.allclose(PE[6:, :6], 0)}; "
      f"det on E+ = {np.linalg.det(PE[:6, :6]):+.3f}, det on E- = {np.linalg.det(PE[6:, 6:]):+.3f}")


def hodge(M):
    out = np.zeros((4, 4))
    for (i, j), (k, l) in (((0, 1), (2, 3)), ((0, 2), (3, 1)), ((0, 3), (1, 2)),
                           ((2, 3), (0, 1)), ((3, 1), (0, 2)), ((1, 2), (0, 3))):
        out[i, j] += M[k, l]
        out[j, i] -= M[k, l]
    return out


so4 = [T[6:, 6:] for T in so10 if np.allclose(T[:6, :], 0) and np.allclose(T[:, :6], 0)]
SD = [(M + hodge(M)) / 2 for M in so4]
Q4 = PE[6:, 6:]
img = [Q4 @ M @ Q4.T for M in SD]
sd_left = max(np.max(np.abs((X + hodge(X)) / 2)) for X in img)
asd_part = max(np.max(np.abs((X - hodge(X)) / 2)) for X in img)
print(f"  self-dual so(4) generators conjugated by P_E: self-dual part {sd_left:.1e}, anti-self-dual part {asd_part:.2f}"
      f" -> su(2)_L and su(2)_R exchanged: {sd_left < 1e-9 and asd_part > 0.1}")
print("  rho(P) preserves G, so it lies in the redundancy O(G): in the reduced theory this is a dictionary only")

print("=" * 116)
print("P6  trace image T = sigma(g): T^T Phi^-1 T = G(g,g) = 4(1 + 4 lambda) for every sigma")
gv = vec(eta4)
for lam in (-0.5, -0.3, 0.2):
    Gl = dewitt(eta4, lam)
    res = []
    for _ in range(5):
        S = rng.normal(size=(10, 10))
        Phi = S @ np.linalg.inv(Gl) @ S.T
        T = S @ gv
        res.append(T @ np.linalg.solve(Phi, T))
    print(f"  lambda = {lam:+.2f}: T^T Phi^-1 T over 5 random sigma in [{min(res):+.10f}, {max(res):+.10f}]; "
          f"4(1+4 lambda) = {4 * (1 + 4 * lam):+.10f}")
lor = []
for (i, j) in itertools.combinations(range(4), 2):
    for s in (1.0, -1.0):
        l = np.zeros((4, 4)); l[i, j] = 1.0; l[j, i] = s
        if np.allclose(l @ eta4 + eta4 @ l.T, 0):          # L eta L^T = eta, infinitesimally
            lor.append(l)
print(f"  {len(lor)} Lorentz generators; g is invariant in V: max |drho(l) vec(g)| = "
      f"{max(np.linalg.norm(drho(l) @ gv) for l in lor):.1e}")
T0 = np.zeros(10); T0[6] = 2 * np.sqrt(b_)
print(f"  vacuum Phi0 = diag(1 x6, -1.5 x4), T0 = (0 | 2 sqrt(b), 0, 0, 0): T0^T Phi0^-1 T0 = {T0 @ P0i @ T0:+.6f}")
Mjoint = np.array([np.concatenate([(T @ Phi0 - Phi0 @ T).ravel(), T @ T0]) for T in so10])
Mphi = np.array([(T @ Phi0 - Phi0 @ T).ravel() for T in so10])
print(f"  stabiliser dimension in so(10): of Phi0 {45 - np.linalg.matrix_rank(Mphi)} (so(6)+so(4) = 21); "
      f"of (Phi0, T0) {45 - np.linalg.matrix_rank(Mjoint)} (so(6)+so(3) = 18)")

print("=" * 116)
print("P8  redundancy: rank of sigma -> Phi at random sigma (lambda = -1/2); Lorentz generators act inside the fibre")
Gi = np.linalg.inv(G)
S = rng.normal(size=(10, 10))
J = []
for i in range(10):
    for j in range(10):
        dS = np.zeros((10, 10)); dS[i, j] = 1.0
        J.append(sym_coords(dS @ Gi @ S.T + S @ Gi @ dS.T))
J = np.array(J).T
rk = np.linalg.matrix_rank(J)
print(f"  Jacobian 55 x 100: rank {rk} -> fibre dimension {100 - rk} (dim O(6,4) = 45)")
worst = max(np.max(np.abs((-S @ drho(l)) @ Gi @ S.T + S @ Gi @ (-S @ drho(l)).T)) for l in lor)
print(f"  {len(lor)} Lorentz generators l: max |dPhi| under sigma -> sigma (1 - drho(l)) = {worst:.1e}")
print(f"  [checks P1-P6, P8 done in {time.time() - T_START:.0f} s]")

# ======================================================================================================== P7
print("=" * 116)
print("P7  random-potential scan")
SCALES = (0.1, 0.3, 1.0, 3.0, 10.0)
SIGNS = np.array([1.0] * 6 + [-1.0] * 4)
BOUNDS = [(0.0, None)] * 6 + [(None, 0.0)] * 4
OPTS = dict(maxiter=20000, maxfun=40000, ftol=1e-16, gtol=1e-12)
print("  invariants: p1, p2, p1^2, p3, p1p2, p1^3, p4, p1p3, p2^2, p1^2p2, p1^4 (p_k = tr Phi^k); single-trace: p1..p4")


def Vg(phi, c):
    p1 = phi.sum(); p2 = phi @ phi; p3 = np.sum(phi ** 3); p4 = np.sum(phi ** 4)
    I = np.array([p1, p2, p1 * p1, p3, p1 * p2, p1 ** 3, p4, p1 * p3, p2 * p2, p1 * p1 * p2, p1 ** 4])
    d1 = np.ones_like(phi); d2 = 2 * phi; d3 = 3 * phi ** 2; d4 = 4 * phi ** 3
    g = (c[0] * d1 + c[1] * d2 + c[2] * 2 * p1 * d1 + c[3] * d3 + c[4] * (p2 * d1 + p1 * d2) + c[5] * 3 * p1 * p1 * d1
         + c[6] * d4 + c[7] * (p3 * d1 + p1 * d3) + c[8] * 2 * p2 * d2 + c[9] * (2 * p1 * p2 * d1 + p1 * p1 * d2)
         + c[10] * 4 * p1 ** 3 * d1)
    return float(c @ I), g


def hess_eig(phi, c):
    n = len(phi)
    H = np.zeros((n, n))
    for i in range(n):
        h = 1e-6 * max(1.0, abs(phi[i]))
        e = np.zeros(n); e[i] = h
        H[:, i] = (Vg(phi + e, c)[1] - Vg(phi - e, c)[1]) / (2 * h)
    return (H + H.T) / 2


def pattern(vals, rel=1e-5):
    s = np.sort(vals)[::-1]
    scale = max(1.0, np.abs(s).max())
    groups = [[s[0]]]
    for x in s[1:]:
        if abs(x - groups[-1][-1]) <= rel * scale:
            groups[-1].append(x)
        else:
            groups.append([x])
    return tuple((float(np.mean(g)), len(g)) for g in groups)


def partitions(n, kmax):
    out = []

    def rec(rem, maxpart, cur):
        if rem == 0:
            out.append(tuple(cur))
            return
        if len(cur) == kmax:
            return
        for p in range(min(rem, maxpart), 0, -1):
            rec(rem - p, p, cur + [p])
    rec(n, n, [])
    return out


PATTERNS = partitions(10, 3)
golden = math.pi * (3 - math.sqrt(5))
NF = 3000
zf = 1 - 2 * (np.arange(NF) + 0.5) / NF
tf = np.linspace(0, 2 * math.pi, 721)
SPH = {1: np.array([[1.0], [-1.0]]),
       2: np.stack([np.cos(tf), np.sin(tf)], 1),
       3: np.stack([np.sqrt(1 - zf ** 2) * np.cos(golden * np.arange(NF)),
                    np.sqrt(1 - zf ** 2) * np.sin(golden * np.arange(NF)), zf], 1)}


def quartic_sphere_min(cq):
    """min of the quartic part on the unit sphere; its extremal points have at most three distinct values (Lagrange)."""
    def Qf(phi):
        p1 = phi.sum(); p2 = phi @ phi; p3 = np.sum(phi ** 3); p4 = np.sum(phi ** 4)
        return cq[0] * p4 + cq[1] * p1 * p3 + cq[2] * p2 * p2 + cq[3] * p1 * p1 * p2 + cq[4] * p1 ** 4
    best = []
    for m in PATTERNS:
        mm = np.array(m, float)
        v = SPH[len(m)] / np.sqrt(mm)
        p1 = v @ mm; p2 = (v ** 2) @ mm; p3 = (v ** 3) @ mm; p4 = (v ** 4) @ mm
        q = cq[0] * p4 + cq[1] * p1 * p3 + cq[2] * p2 * p2 + cq[3] * p1 * p1 * p2 + cq[4] * p1 ** 4
        k = int(np.argmin(q))
        best.append((q[k], np.repeat(v[k], m)))
    best.sort(key=lambda t: t[0])
    val = best[0][0]
    for _, x0 in best[:3]:
        r = minimize(lambda x: Qf(x) / (x @ x) ** 2, x0, method="BFGS", options=dict(gtol=1e-12))
        val = min(val, r.fun)
    return val


def analyse_sector(c, nstart, rg):
    """interior local minima in the closed (6,4) sector (L-BFGS-B with sign bounds), and the best boundary value."""
    mins, n_bad = {}, 0
    best_int, best_bdy = math.inf, math.inf
    for k in range(nstart):
        x0 = SIGNS * (np.abs(rg.normal(size=10)) + 0.05) * SCALES[k % len(SCALES)]
        r = minimize(Vg, x0, args=(c,), jac=True, method="L-BFGS-B", bounds=BOUNDS, options=OPTS)
        phi = r.x
        sc = max(1.0, np.abs(phi).max())
        if sc > 1e4:
            n_bad += 1
            continue
        if np.abs(phi).min() <= 1e-7 * sc:
            best_bdy = min(best_bdy, r.fun)
            continue
        wH = np.linalg.eigvalsh(hess_eig(phi, c))
        if np.abs(Vg(phi, c)[1]).max() > 1e-6 * sc ** 3 or wH.min() < -1e-6 * max(1.0, np.abs(wH).max()):
            n_bad += 1
            continue
        best_int = min(best_int, r.fun)
        pat = pattern(phi)
        key = tuple((round(v / sc, 4), m) for v, m in pat)
        if key not in mins or r.fun < mins[key][0]:
            mins[key] = (r.fun, pat)
    return mins, best_int, best_bdy, n_bad


def sector_type(pat):
    posm = sorted([m for v, m in pat if v > 0], reverse=True)
    negm = sorted([m for v, m in pat if v < 0], reverse=True)
    if posm == [6] and negm == [4]:
        return "PS (6|4)"
    if posm == [5, 1] and negm == [4]:
        return "exc (5+1|4)"
    if posm == [6] and negm == [3, 1]:
        return "exc (6|3+1)"
    return f"OTHER {posm}|{negm}"


def global_unconstrained(c, nstart, rg):
    best = None
    for k in range(nstart):
        r = minimize(Vg, rg.normal(size=10) * SCALES[k % len(SCALES)], args=(c,), jac=True, method="L-BFGS-B",
                     options=OPTS)
        if best is None or r.fun < best.fun:
            best = r
    return best.fun, pattern(best.x), best.x


def mult_label(pat, x):
    if np.abs(x).max() < 1e-6:
        return "unbroken (Phi = 0)"
    ms = tuple(sorted((m for v, m in pat), reverse=True))
    if ms == (10,):
        return "SO(10) (Phi = c 1)"
    if ms == (6, 4):
        return "PS {6,4}"
    return "{" + ",".join(map(str, ms)) + "}"


# ---------------------------------------------------------------- P7a general quartic potentials
NDRAW, NSTART = 3000, 40
rg7 = np.random.default_rng(SEED + 7)
kept, n_rej = [], 0
for _ in range(NDRAW):
    c = rg7.normal(size=11)
    cq = c[[6, 7, 8, 9, 10]]
    if quartic_sphere_min(cq) > 1e-6 * np.abs(cq).sum():
        kept.append(c)
    else:
        n_rej += 1
print(f"P7a general quartic potentials: draws {NDRAW}, kept {len(kept)} (quartic part > 1e-6 sum|c_q| on the unit "
      f"sphere), rejected {n_rej}; c4 = coeff of tr Phi^4 > 0 in {sum(c[6] > 0 for c in kept)} kept "
      f"[{time.time() - T_START:.0f} s]")
sys.stdout.flush()
stats = dict(with_int=0, all_ps=0, some_exc=0, inf_int=0, inf_bdy_with_int=0, no_int=0, bad=0, c4neg_int=0,
             c4pos_no_int=0)
min_types, glob_types, records = {}, {}, []
for idx, c in enumerate(kept):
    mins, bi, bb, nb = analyse_sector(c, NSTART, rg7)
    stats["bad"] += nb
    types = sorted(sector_type(p) for _, p in mins.values())
    for t in types:
        min_types[t] = min_types.get(t, 0) + 1
    if mins:
        stats["with_int"] += 1
        stats["c4neg_int"] += int(c[6] < 0)
        if all(t == "PS (6|4)" for t in types):
            stats["all_ps"] += 1
        else:
            stats["some_exc"] += 1
        if bi <= bb + 1e-9 * max(1.0, abs(bi)):
            stats["inf_int"] += 1
        else:
            stats["inf_bdy_with_int"] += 1
    else:
        stats["no_int"] += 1
        stats["c4pos_no_int"] += int(c[6] > 0)
    _, gp, gx = global_unconstrained(c, NSTART, rg7)
    gl = mult_label(gp, gx)
    glob_types[gl] = glob_types.get(gl, 0) + 1
    records.append((types, gl))
    if (idx + 1) % 100 == 0:
        print(f"    progress: {idx + 1}/{len(kept)} [{time.time() - T_START:.0f} s]")
        sys.stdout.flush()
n_min = sum(min_types.values())
n_ps = min_types.get("PS (6|4)", 0)
print(f"  potentials with an interior (6,4) local minimum: {stats['with_int']} of {len(kept)}"
      f" (of these with c4 < 0: {stats['c4neg_int']}; Lemma L3 says 0)")
print(f"    every interior minimum PS: {stats['all_ps']}; at least one exceptional: {stats['some_exc']}")
print(f"    closed-sector infimum interior: {stats['inf_int']}; infimum at the boundary although an interior minimum "
      f"exists: {stats['inf_bdy_with_int']}")
print(f"  potentials with no interior minimum (the soldering would degenerate): {stats['no_int']} "
      f"(of these with c4 > 0: {stats['c4pos_no_int']})")
print(f"  distinct interior local minima found: {n_min}; by type: {dict(sorted(min_types.items()))}")
print(f"  PS fraction of interior minima: {n_ps / max(1, n_min):.4f}; starts rejected as unconverged/saddle: {stats['bad']}")
print(f"  unconstrained global minimum of the same potentials (no soldering): {dict(sorted(glob_types.items()))}")
others = [t for t in min_types if t.startswith("OTHER")]
if n_min == 0:
    grade = "NO-DATA"
elif n_ps == n_min:
    grade = "FORCED"
elif n_ps / n_min >= 0.9 and not others:
    grade = "GENERIC"
else:
    grade = "WINDOW"
print(f"  GRADE (pre-registered): {grade}")
sys.stdout.flush()

# ---------------------------------------------------------------- P7b single-trace control
NSINGLE = 1000
rgs = np.random.default_rng(SEED + 8)
s_with, s_allps, s_types = 0, 0, {}
for _ in range(NSINGLE):
    c = np.zeros(11)
    c[[0, 1, 3]] = rgs.normal(size=3)
    c[6] = abs(rgs.normal())
    mins, bi, bb, nb = analyse_sector(c, NSTART, rgs)
    types = [sector_type(p) for _, p in mins.values()]
    for t in types:
        s_types[t] = s_types.get(t, 0) + 1
    if mins:
        s_with += 1
        s_allps += all(t == "PS (6|4)" for t in types)
print(f"P7b single-trace control: {NSINGLE} draws (p1, p2, p3 normal, p4 coefficient |normal|): with an interior minimum "
      f"{s_with}; all interior minima PS: {s_allps}; minima by type {dict(sorted(s_types.items()))} "
      f"[{time.time() - T_START:.0f} s]")
sys.stdout.flush()

# ---------------------------------------------------------------- P7c ordinary traceless 54
Bt = np.linalg.svd(np.eye(10) - np.ones((10, 10)) / 10)[0][:, :9]


def V54(x, c):
    phi = Bt @ x
    p2 = phi @ phi; p3 = np.sum(phi ** 3); p4 = np.sum(phi ** 4)
    g = c[0] * 2 * phi + c[1] * 3 * phi ** 2 + c[2] * 4 * phi ** 3 + c[3] * 4 * p2 * phi
    return float(c[0] * p2 + c[1] * p3 + c[2] * p4 + c[3] * p2 * p2), Bt.T @ g


rgb = np.random.default_rng(SEED + 9)
b_types, b_kept = {}, 0
for _ in range(NDRAW):
    c = rgb.normal(size=4)
    m = 1e-6 * (abs(c[2]) + abs(c[3]))
    if not (c[3] + 0.1 * c[2] > m and c[3] + 73 / 90 * c[2] > m):     # p4 in [1/10, 73/90] on the traceless sphere
        continue
    b_kept += 1
    best = None
    for k in range(NSTART):
        r = minimize(V54, rgb.normal(size=9) * SCALES[k % len(SCALES)], args=(c,), jac=True, method="L-BFGS-B",
                     options=OPTS)
        if best is None or r.fun < best.fun:
            best = r
    phi = Bt @ best.x
    lab = mult_label(pattern(phi), phi)
    b_types[lab] = b_types.get(lab, 0) + 1
n_broken = b_kept - b_types.get("unbroken (Phi = 0)", 0)
print(f"P7c ordinary traceless 54 (p2, p3, p4, p2^2 normal): draws {NDRAW}, bounded below {b_kept}; global minimum: "
      f"{dict(sorted(b_types.items()))}")
print(f"    PS {{6,4}} fraction of broken cases: {b_types.get('PS {6,4}', 0) / max(1, n_broken):.4f} ({n_broken} broken) "
      f"[{time.time() - T_START:.0f} s]")
sys.stdout.flush()

# ---------------------------------------------------------------- P7d reliability control
rgr = np.random.default_rng(SEED + 10)
dis_int, dis_glob = 0, 0
for idx, c in enumerate(kept[:100]):
    mins, bi, bb, nb = analyse_sector(c, 200, rgr)
    types = sorted(sector_type(p) for _, p in mins.values())
    _, gp, gx = global_unconstrained(c, 200, rgr)
    dis_int += int(types != records[idx][0])
    dis_glob += int(mult_label(gp, gx) != records[idx][1])
print(f"P7d reliability (first 100 kept, 200 starts): interior-minimum type lists differ in {dis_int}; "
      f"unconstrained global pattern differs in {dis_glob}")
print("=" * 116)
print(f"done in {time.time() - T_START:.0f} s")
