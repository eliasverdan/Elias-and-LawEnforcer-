"""Referee R1(d): the locks that kill the stage-3 candidates, re-derived with own code.
(a) separability lock on the composite cone (B7): H = partial transpose (on C^2_R) of x x^T, x = vec(X);
    singular values {s1^2, s1 s2, s1 s2, s2^2}; any single trace sum v(sigma^2) has global min on the spread ray.
(b) Higgs-mechanism lock (K headline 2): vector mass^2 of broken PS generators = (Majorana-block norm of [T_a, H]) / (vector norm);
    Krein sign of the Majorana block => sign of all 9 broken-vector masses.
(c) Morse index of the rank-one orbit for q = tr(H^dag H)^2 on the unit sphere of X (O-F4): expect 6 negative, 9 zero,
    negative directions = (quark, R-down) = d_R-type components; local lock slope = -int_0^M F.
(d) family Krein (2,1) theorem (K3 iv): tr(W P) > 0 and tr(W P^2) < 0 compatible iff n+ >= 2, n- >= 1.
(e) CCvS entropy function h(x) = x/(1+e^x) + log(1+e^-x): Taylor coefficients (O-F8 correction of BRIEF3's 1/192).
(f) statistics: fermion-induced per-eigenvalue G(m) minus a bosonic partner shifted by s: convexity sign (not in any lens).
(g) cone single-trace shape Tr D^4 ~ (T^2 - 2d)^2 = T^4 - 4 T^2 d + 4 d^2 => (1,-4,4); boundary quartic -(1/2) Tr D^4 => (-1,4,-4).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[6]  # public repository root
import sys; sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
rng = np.random.default_rng(20260923)

def comp(X):  # H_(i a),(j b) = X_(j a) X_(i b): index 2*i + a
    x = X.reshape(-1)          # x_(i a) = X[i, a], index 2 i + a
    xx = np.outer(x, x).reshape(4, 2, 4, 2)   # [i, a, j, b] = X_ia X_jb
    return xx.transpose(0, 3, 2, 1).reshape(8, 8)   # [i, b, j, a] -> want H[(i a),(j b)] = X_ja X_ib : swap a<->b

print("(a) separability lock")
for k in range(3):
    X = rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2))
    s = np.linalg.svd(X, compute_uv=False)
    sv = np.sort(np.linalg.svd(comp(X), compute_uv=False))[::-1][:4]
    pred = np.sort([s[0]**2, s[0]*s[1], s[0]*s[1], s[1]**2])[::-1]
    print(f"   X#{k}: sv(H) top4 = {np.round(sv, 5)}  predicted = {np.round(pred, 5)}  rank(H) = {np.sum(np.linalg.svd(comp(X), compute_uv=False) > 1e-9)}")
# global minimum of a single trace over the (s1, s2) quadrant
for name, v in (('mexican hat -x + x^2/2', lambda x: -x + x*x/2), ('dip -x + 0.6 x^1.5', lambda x: -x + 0.6*x**1.5),
                ('boundary-like +concave  1-e^-x', lambda x: 1 - np.exp(-x)), ('bulk+boundary 0.8(e^-x) - ... ', lambda x: np.exp(-x)*0.8 - 1.0*np.exp(-x) + 0.3*(1-np.exp(-x))*0 + 0.1*x*x - 0.5*x)):
    grid = np.linspace(0, 3, 301)
    S1, S2 = np.meshgrid(grid, grid)
    V = v(S1**4) + 2*v(S1**2*S2**2) + v(S2**4) - 4*v(0.0)
    i = np.unravel_index(np.argmin(V), V.shape)
    print(f"   {name:34s}: global min V = {V[i]:+.4f} at (s1, s2) = ({S1[i]:.2f}, {S2[i]:.2f});  best rank-one {np.min(v(grid**4) - v(0)):+.4f}")

print("\n(b) Higgs-mechanism lock: broken PS vectors at the nu_R vacuum H = w w^T, w = e_lepton (x) e_up")
def su(n):
    G = []
    for i in range(n):
        for j in range(i+1, n):
            A = np.zeros((n, n), complex); A[i, j] = 1; A[j, i] = 1; G.append(A)
            A = np.zeros((n, n), complex); A[i, j] = -1j; A[j, i] = 1j; G.append(A)
    for k in range(1, n):
        A = np.zeros((n, n), complex); A[:k, :k] = np.eye(k); A[k, k] = -k; G.append(A/np.sqrt(k*(k+1)/2))
    return G
gens = [np.kron(t, np.eye(2)) for t in su(4)] + [np.kron(np.eye(4), t) for t in su(2)]   # hermitian, tr T^2 = 2*(2 or 4)
w = np.zeros(8, complex); w[2*3 + 0] = 1
H0 = np.outer(w, w)
dH = [T @ H0 + H0 @ T.T for T in gens]
Mk = np.array([[np.real(np.trace(a.conj().T @ b)) for b in dH] for a in dH])
norms = np.array([np.real(np.trace(T @ T)) for T in gens])
ev = np.linalg.eigvalsh(Mk / np.sqrt(np.outer(norms, norms)))
print("   eigenvalues of <[T,H],[T,H]> (positive majorant):", np.round(np.sort(ev), 4))
print("   number of broken generators:", np.sum(ev > 1e-9), " (expect 9 = 6 leptoquark + W_R+- + Z')")
for sK in (+1, -1):
    print(f"   Majorana-block Krein sign {sK:+d}: broken-vector M^2 signs =", np.unique(np.sign(np.round(sK*ev[ev > 1e-9], 9))), "(vector kinetic term kept positive)")

print("\n(c) Morse index of the rank-one orbit for q = tr (H^dag H)^2 on |X| = 1 (real coordinates of X)")
def q_of(xr):
    X = (xr[:8] + 1j*xr[8:]).reshape(4, 2)
    H = comp(X); return np.real(np.trace((H.conj().T @ H) @ (H.conj().T @ H)))
X0 = np.zeros((4, 2), complex); X0[3, 0] = 1
x0 = np.concatenate([X0.real.reshape(-1), X0.imag.reshape(-1)])
n = 16; eps = 1e-4
# tangent basis of the unit sphere at x0
B = np.linalg.qr(np.column_stack([x0] + [np.eye(n)[:, k] for k in range(n)]))[0][:, 1:n]
def f_sph(y):
    z = x0 + B @ y; return q_of(z/np.linalg.norm(z))
Hs = np.zeros((n-1, n-1))
for i in range(n-1):
    for j in range(n-1):
        e_i = np.eye(n-1)[i]*eps; e_j = np.eye(n-1)[j]*eps
        Hs[i, j] = (f_sph(e_i+e_j) - f_sph(e_i-e_j) - f_sph(-e_i+e_j) + f_sph(-e_i-e_j))/(4*eps*eps)
evh, U = np.linalg.eigh(Hs)
print("   Hessian eigenvalues:", np.round(evh, 3))
neg = B @ U[:, evh < -1e-3]
lab = []
for c in range(4):
    for a in range(2):
        idx = 2*c + a
        wgt = np.sum(np.abs(neg[idx, :])**2 + np.abs(neg[8+idx, :])**2)
        lab.append(((['q1', 'q2', 'q3', 'lep'][c], ['up', 'down'][a]), round(float(wgt), 3)))
print("   weight of negative eigenspace on X components:", lab)
# local lock: V = sum G(m_i), G'' = F; slope along the slice per weight moved = G'(0) - G'(M) = -int_0^M F
for Fname, F, Gp in (('heat e^-u', lambda u: np.exp(-u), lambda m: -np.exp(-m)),):
    for Mv in (0.01, 0.3, 1.0):
        epsl = 1e-6
        N = Mv
        G = lambda m: np.exp(-m)
        dV = G(N*(1-epsl)**2) + 2*G(N*epsl*(1-epsl)) + G(N*epsl**2) - G(N) - 3*G(0)
        print(f"   local lock {Fname}, M = {Mv}: dV/(2 N eps) = {dV/(2*N*epsl):+.6f}   -int_0^M F = {-(1-np.exp(-Mv)):+.6f}")

print("\n(d) family Krein theorem: random W = diag(1_n+, -1_n-), P = K K^dag")
for (npl, nmi) in ((1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (3, 1)):
    nf = npl + nmi; W = np.diag([1]*npl + [-1]*nmi)
    hits = 0; N = 20000
    for _ in range(N):
        K = rng.normal(size=(nf, nf)) + 1j*rng.normal(size=(nf, nf))
        K = K*np.exp(rng.normal(size=(1, nf)))
        P = K @ K.conj().T
        if np.real(np.trace(W @ P)) > 0 and np.real(np.trace(W @ P @ P)) < 0: hits += 1
    print(f"   (n+, n-) = ({npl},{nmi}): fraction satisfying both = {hits/N:.4f}")
print("   analytic (2,1), P = diag(a,a,b): conditions 2a > b and 2a^2 < b^2 -> sqrt2 a < b < 2a; in eigenvalues r3/r in (2^(1/4), sqrt 2)")

print("\n(e) h(x) = x/(1+e^x) + log(1+e^-x): Taylor coefficients")
import sympy as sp
x = sp.symbols('x')
h = x/(1+sp.exp(x)) + sp.log(1+sp.exp(-x))
ser = sp.series(h, x, 0, 8).removeO()
print("   ", sp.nsimplify(sp.expand(ser)))
g = sp.diff(h.subs(x, sp.sqrt(sp.Symbol('u', positive=True))), sp.Symbol('u', positive=True), 2)
uu = np.linspace(1e-3, 50, 400)
gf = sp.lambdify(sp.Symbol('u', positive=True), g, 'numpy')
print("    min over u in [1e-3, 50] of d^2/du^2 h(sqrt u) =", float(np.min(gf(uu))), "(> 0: convex, Schur-convex trace)")

print("\n(f) statistics: fermion G(m) = int u F(u+m) du minus a bosonic partner G(m+s) (induced actions of opposite sign)")
from scipy.integrate import quad
for Fn, F in (('heat', lambda u: np.exp(-u)), ('smooth step', lambda u: 1/(1+np.exp((u-1)/0.1)))):
    Gf = lambda m: quad(lambda u: u*F(u+m), 0, 60, limit=200)[0]
    for s in (0.2, -0.2):
        ms = np.linspace(0.05, 2.0, 9)
        net = np.array([Gf(m) - Gf(m + s) if m + s > 0 else np.nan for m in ms])
        d2 = np.diff(net, 2)
        print(f"   {Fn:11s} s = {s:+.1f} (boson heavier if s>0): second differences of net per-eigenvalue function: sign(s) =",
              np.unique(np.sign(np.round(d2[~np.isnan(d2)], 12))), "-> convex (wall side)" if np.all(d2[~np.isnan(d2)] > 0) else "-> concave (Li side)")
print("   gauge kinetic: fermion (Dirac) and complex-scalar loops both screen (b-coefficients 4/3 T(R) and 1/3 T(R)): no sign flip [E, textbook]")

print("\n(g) cone single-trace shape")
rows, vals, vb = [], [], []
for _ in range(12):
    X = np.zeros((4, 2), complex); X[3, 0] = rng.uniform(0.3, 1.4); X[0, 1] = rng.uniform(0.3, 1.4)
    Hh = comp(X); s2 = np.linalg.svd(Hh, compute_uv=False)**2
    T = np.sum(np.abs(X)**2); d = np.abs(np.linalg.det(X.conj().T @ X))
    rows.append([T**4, T*T*d, d*d]); vals.append(np.sum(s2**2))
sol = np.linalg.lstsq(np.array(rows), np.array(vals), rcond=None)[0]
print("   sum sigma^4 = alpha T^4 + eta T^2 d + kappa d^2 with (alpha, eta, kappa) =", np.round(sol, 6), " (T = tr X^dag X, d = det X^dag X)")
