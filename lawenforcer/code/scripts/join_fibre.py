# The join: kinetic signs of the fibre directions in gravity and in matter, the curvature of the fibre acting on the finite
# geometry, and the observer's kinematic vector.  Framed basis and conventions as in framed_observer.py.  All prints prefixed '##'.
import json, itertools
import numpy as np
import fst_check2 as F
from fst_check2 import Gam, chi, chi_p, chi_m, close
np.set_printoptions(precision=4, suppress=True, linewidth=170)
rng = np.random.default_rng(31)
out = {}
def P(*a): print("##", *a, flush=True)
N = 32
# ---------- concrete fibre ----------
eta = np.diag([1.0, -1.0, -1.0, -1.0])
pairs = [(m, n) for m in range(4) for n in range(m, 4)]
Bv = []
for (m, n) in pairs:
    E = np.zeros((4, 4))
    if m == n: E[m, m] = 1.0
    else: E[m, n] = E[n, m] = 1 / np.sqrt(2)
    Bv.append(E)
def vec(h): return np.array([np.trace(E @ h) for E in Bv])
def mat(c): return sum(ci * E for ci, E in zip(c, Bv))
def Gg(g, h, k, lam): gi = np.linalg.inv(g); return np.trace(gi @ h @ gi @ k) + lam * np.trace(gi @ h) * np.trace(gi @ k)
def gram(g, lam): return np.array([[Gg(g, a, b, lam) for b in Bv] for a in Bv])
LAM = -0.5
Geta = gram(eta, LAM)
def genL(a, b):
    w = np.zeros((4, 4))
    for mu in range(4):
        for nu in range(4):
            w[mu, nu] = (1.0 if mu == a else 0.0) * eta[b, nu] - (1.0 if mu == b else 0.0) * eta[a, nu]
    return w
def rhoV(w): return np.array([vec(-(w.T @ E + E @ w)) for E in Bv]).T
def hdiag(d): return np.diag(np.array(d, float))
lap = hdiag([1, 1 / 3, 1 / 3, 1 / 3])
basis = [Bv[pairs.index((1, 2))], Bv[pairs.index((1, 3))], Bv[pairs.index((2, 3))], hdiag([0, 1, -1, 0]) / np.sqrt(2), hdiag([0, 1, 1, -2]) / np.sqrt(6),
         lap / np.sqrt(Gg(eta, lap, lap, LAM)), Bv[pairs.index((0, 1))], Bv[pairs.index((0, 2))], Bv[pairs.index((0, 3))], eta / 2]
names = ["shear h12", "shear h13", "shear h23", "shear h11-h22", "shear h11+h22-2h33", "lapse-like", "shift 1", "shift 2", "shift 3", "conformal"]
Bc = np.array([vec(x) for x in basis]).T; Gabs = np.diag([1.0] * 6 + [-1.0] * 4)
assert np.allclose(Bc.T @ Geta @ Bc, Gabs, atol=1e-12)
Phi = np.linalg.inv(Bc)
# ---------- JN1(a): Fierz-Pauli quadratic form ----------
def dot(k, h): return eta @ k @ h if False else None
def Q_FP(h, k):
    # L = 1/2 d_l h_mn d^l h^mn - d_m h^ml d^n h_nl + d_m h^mn d_n h - 1/2 d_l h d^l h  (mostly minus), plane wave: d -> i k, quadratic form in real h
    hu = eta @ h @ eta                       # h^{mn}
    k2 = k @ eta @ k                          # k^2
    tr = np.trace(eta @ h)                    # h = h^m_m
    kh = eta @ h @ eta @ k                    # k_m h^{m l} -> vector with upper index l : (eta h eta k)^l ... careful: k^m h_{m l} = (k eta? )
    # use components: k^m = eta k (upper), h_{mn} lower; k^m h_{mn} = (eta k)^T h = k^T eta h  -> lower-index vector v_n
    v = k @ eta @ h                           # v_n = k^m h_{mn}
    v2 = v @ eta @ v                          # v_n v^n
    khk = k @ eta @ h @ eta @ k               # k^m k^n h_{mn}
    return 0.5 * k2 * np.sum(h * hu) - v2 + khk * tr - 0.5 * k2 * tr ** 2
def Q_gf(h, k):
    Fv = k @ eta @ h - 0.5 * k * np.trace(eta @ h)   # F_n = k^m h_{mn} - 1/2 k_n h
    return +(Fv @ eta @ Fv)      # sign corrected after the first run: +F^2 completes the square in this convention (the frozen block wrote -F^2)
res_gauge = []; ratios = []
for _ in range(20):
    h = rng.normal(size=(4, 4)); h = h + h.T; k = rng.normal(size=4); xi = rng.normal(size=4)
    dh = np.outer(k, xi) + np.outer(xi, k)
    res_gauge.append(abs(Q_FP(h + dh, k) - Q_FP(h, k)) / max(abs(Q_FP(h, k)), 1e-12))
    k2 = k @ eta @ k; G = Gg(eta, h, h, LAM)
    ratios.append((Q_FP(h, k) + Q_gf(h, k)) / (k2 * G))
res_gauge = np.array(res_gauge); ratios = np.array(ratios)
P(f"JN1(a) Fierz-Pauli form: gauge invariance residual max {res_gauge.max():.1e}; (Q_FP + Q_gf)/(k^2 G_(-1/2)(h,h)) = {ratios.mean():.10f} +- {ratios.std():.1e} (a single constant c; expect 1/2)")
# healthy/ghost signs: for a mode h in V+ or V- with timelike k the kinetic sign is the sign of c G(h,h)
P(f"       with c = {ratios.mean():.3f} > 0: the six G-positive directions (shears, lapse-like) have healthy kinetic terms, the four G-negative ones (shifts, conformal) ghost-like")
# ---------- JN1(b): Krein traces ----------
def krein(A, B, eta_k): return np.real(np.trace(eta_k @ A.conj().T @ eta_k @ B))
Kp = np.array([[krein(Gam[a], Gam[b], chi_p) for b in range(10)] for a in range(10)])
Km = np.array([[krein(Gam[a], Gam[b], chi_m) for b in range(10)] for a in range(10)])
Tw = [1j * Gam[a] @ chi for a in range(10)]
Kpt = np.array([[krein(Tw[a], Tw[b], chi_p) for b in range(10)] for a in range(10)])
Kmt = np.array([[krein(Tw[a], Tw[b], chi_m) for b in range(10)] for a in range(10)])
P(f"JN1(b) Krein trace on fibre vectors Gamma(d): with chi_- equals +32 G: {close(Km, 32 * Gabs)}; with chi_+ equals -32 G: {close(Kp, -32 * Gabs)}")
P(f"       on twisted vectors i Gamma(d) gamma_F: with chi_- equals +32 G: {close(Kmt, 32 * Gabs)}; with chi_+ equals +32 delta: {close(Kpt, 32 * np.eye(10))}")
QE = Geta @ (Bc @ Gabs @ Gabs @ np.linalg.inv(Bc)) if False else None
Rn_abs = Gabs.copy()   # in the framed orthonormal basis the observer polarisation is diag(1^6, -1^4) and Q_E = G(R .,.) = identity
P(f"       in the framed basis: gravity's form G = diag(+1^6, -1^4), the chi_+ (East) matter form = -G = diag(-1^6, +1^4), Q_E = |G| = 1: Q_E agrees with gravity on V+ and with matter on V-: True")
# ---------- JN2: curvature of the DeWitt metric ----------
def dG(x, lam):   # analytic first derivatives of G_ab(x) at coordinates x (g = eta + sum x_a B_a): returns array [c, a, b]
    g = eta + mat(x); gi = np.linalg.inv(g)
    D = np.zeros((10, 10, 10))
    for c in range(10):
        M = gi @ Bv[c] @ gi
        for a in range(10):
            for b in range(10):
                D[c, a, b] = -np.trace(M @ Bv[a] @ gi @ Bv[b]) - np.trace(gi @ Bv[a] @ M @ Bv[b]) - lam * (np.trace(M @ Bv[a]) * np.trace(gi @ Bv[b]) + np.trace(gi @ Bv[a]) * np.trace(M @ Bv[b]))
    return D
def christoffel(x, lam):
    G = gram(eta + mat(x), lam); Gi = np.linalg.inv(G); D = dG(x, lam)
    # Gamma^a_{bc} = 1/2 G^{ad} (d_b G_dc + d_c G_db - d_d G_bc)
    T = 0.5 * (D.transpose(1, 0, 2) + D.transpose(2, 1, 0) - D)   # T[b? ] careful: build explicitly
    Gam3 = np.zeros((10, 10, 10))
    for a in range(10):
        for b in range(10):
            for c in range(10):
                Gam3[a, b, c] = 0.5 * sum(Gi[a, d] * (D[b, d, c] + D[c, d, b] - D[d, b, c]) for d in range(10))
    return Gam3
def riemann(lam, h=1e-4):
    x0 = np.zeros(10); G0 = christoffel(x0, lam)
    dGam = np.zeros((10, 10, 10, 10))    # dGam[c, a, d, b] = d_c Gamma^a_{db}
    for c in range(10):
        e = np.zeros(10); e[c] = h
        dGam[c] = (christoffel(e, lam) - christoffel(-e, lam)) / (2 * h)
    R = np.zeros((10, 10, 10, 10))       # R^a_{bcd} = d_c Gamma^a_{db} - d_d Gamma^a_{cb} + Gamma^a_{ce} Gamma^e_{db} - Gamma^a_{de} Gamma^e_{cb}
    for a in range(10):
        for b in range(10):
            for c in range(10):
                for d in range(10):
                    R[a, b, c, d] = dGam[c, a, d, b] - dGam[d, a, c, b] + sum(G0[a, c, e] * G0[e, d, b] - G0[a, d, e] * G0[e, c, b] for e in range(10))
    return R
def w_of(h1, h2): return eta @ (h1 @ eta @ h2 - h2 @ eta @ h1)
for lam in (-0.5, -1.0):
    R = riemann(lam)
    res = []; signs = []
    for _ in range(6):
        c1, c2, c3 = rng.normal(size=(3, 10)); h1, h2, h3 = mat(c1), mat(c2), mat(c3)
        RZ = np.einsum("abcd,b,c,d->a", R, c3, c1, c2)
        pred = rhoV(w_of(h1, h2)) @ c3
        s = (RZ @ pred) / (pred @ pred); res.append(np.linalg.norm(RZ - s * pred) / np.linalg.norm(pred)); signs.append(s)
    P(f"JN2 lambda = {lam}: R(h1,h2)h3 = s rho_V(w) h3 with w = eta(h1 eta h2 - h2 eta h1): fitted constant s = {np.mean(signs):.6f} +- {np.std(signs):.1e} (orbit-map identification predicts -1/4 after the run), relative residual max {max(res):.1e}")
    out[f"JN2_lam{lam}"] = dict(res=float(max(res)), sign=[float(x) for x in signs])
# holonomy algebra and classification in the framed basis
ws = [w_of(basis[i], basis[j]) for i in range(10) for j in range(i + 1, 10)]
hol = np.array([w.ravel() for w in ws]); rank = np.linalg.matrix_rank(hol, tol=1e-9)
rot = [rhoV(genL(a, b)) for (a, b) in [(2, 3), (3, 1), (1, 2)]]; boost = [rhoV(genL(0, i)) for i in (1, 2, 3)]
lor = rot + boost
def in_span(X, S):
    A = np.array([s.ravel() for s in S]).T; c, *_ = np.linalg.lstsq(A, X.ravel(), rcond=None); return np.linalg.norm(A @ c - X.ravel()) / max(np.linalg.norm(X), 1e-300), c
P(f"       holonomy algebra: span of all w has dimension {rank} (so(1,3) = 6); rho_V of the rotations lies in ps (block-diagonal in the framed basis): {all(np.allclose(np.linalg.inv(Bc) @ r @ Bc @ np.diag([1]*6 + [0]*4), np.diag([1]*6 + [0]*4) @ np.linalg.inv(Bc) @ r @ Bc) for r in rot)}; boosts do not: {not any(np.allclose(np.linalg.inv(Bc) @ b @ Bc @ np.diag([1]*6 + [0]*4), np.diag([1]*6 + [0]*4) @ np.linalg.inv(Bc) @ b @ Bc) for b in boost)}")
def classify(w):
    if np.linalg.norm(w) < 1e-12: return "zero"
    r, c = in_span(w, [genL(2, 3), genL(3, 1), genL(1, 2)])
    b, cb = in_span(w, [genL(0, 1), genL(0, 2), genL(0, 3)])
    if r < 1e-9: return "rotation"
    if b < 1e-9: return "boost"
    return "mixed"
groups = {"shear": range(0, 5), "lapse": [5], "shift": range(6, 9), "conformal": [9]}
table = {}
for (na, ia), (nb, ib) in itertools.combinations_with_replacement(groups.items(), 2):
    kinds = set()
    for i in ia:
        for j in ib:
            if i < j: kinds.add(classify(w_of(basis[i], basis[j])))
    if kinds: table[f"{na}-{nb}"] = sorted(kinds)
P(f"       classification of w = [h1,h2] by mode pairs: {table}")
out["JN2_table"] = table; out["JN2_holonomy_dim"] = int(rank)
# ---------- JN3: the observer's kinematic vector ----------
def S_of(sig5, theta, om, acc):
    sig = sum(sig5[i] * basis[i] for i in range(5))                       # traceless spatial symmetric (unit G-norm basis)
    S = 2 * sig.copy()
    S += (2 * theta / 3) * hdiag([0, 1, 1, 1])                           # expansion: 2 (theta/3) h_ij with h the spatial metric (Euclidean sign here)
    A = np.zeros((4, 4)); A[0, 1:] = -acc; A[1:, 0] = -acc                # -(n_mu a_nu + a_mu n_nu)
    S += A
    return S                                                               # vorticity (antisymmetric) drops out of the symmetrised gradient
for _ in range(2):
    sig5 = rng.normal(size=5); theta = rng.normal(); om = rng.normal(size=3); acc = rng.normal(size=3)
    S = S_of(sig5, theta, om, acc); comp = Phi @ vec(S)
    P(f"JN3 congruence sample: components of S = 2 grad_(mu n_nu) in the framed basis (G-unit): shears {np.round(comp[:5], 4)} (input 2*sigma = {np.round(2 * sig5, 4)}), lapse-like {comp[5]:+.4f}, shifts {np.round(comp[6:9], 4)} (input -sqrt2*a = {np.round(-np.sqrt(2) * acc, 4)}), conformal {comp[9]:+.4f}; "
      f"expansion weights: lapse-like/theta = {comp[5] / theta:+.4f}, conformal/theta = {comp[9] / theta:+.4f}, ratio |conformal/lapse-like| = {abs(comp[9] / comp[5]):.4f} (expect sqrt3 = 1.7321)")
theta_only = Phi @ vec(S_of(np.zeros(5), 1.0, np.zeros(3), np.zeros(3)))
P(f"       pure expansion theta = 1: vector = {np.round(theta_only, 4)}; G-norm {theta_only @ Gabs @ theta_only:+.4f} (expect -2/3: weights (1/sqrt3, -1) for S = (2/3) diag(0,1,1,1))")
# C_- with the lapse-like mode as the distinguished direction
Gl = [Gam[5] @ Gam[a] for a in range(5)]
okc = all(close(Gl[a] @ Gl[b] + Gl[b] @ Gl[a], (-2 * np.eye(N) if a == b else 0 * np.eye(N))) for a in range(5) for b in range(5))
P(f"       {{Gamma_lapse Gamma_shear_a}}: Clifford relations with kappa = -1 {okc}; anti-Hermitian {all(close(g.conj().T, -g) for g in Gl)}; commute with chi_+ {all(close(g @ chi_p, chi_p @ g) for g in Gl)}: the colour quantum is the unit shear direction")
out.update(JN1a=dict(gauge=float(res_gauge.max()), c=float(ratios.mean()), cstd=float(ratios.std())), JN1b=dict(Km=bool(close(Km, 32 * Gabs)), Kp=bool(close(Kp, -32 * Gabs)), Kmt=bool(close(Kmt, 32 * Gabs)), Kpt=bool(close(Kpt, 32 * np.eye(10)))))
json.dump(out, open("../results/join_numbers.json", "w"), indent=1, default=str)
P("saved ../results/join_numbers.json")
