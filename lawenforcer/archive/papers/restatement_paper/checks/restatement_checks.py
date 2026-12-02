"""Quick checks for the restatement paper (orchestrator)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.special import ive
from scipy.optimize import brentq

rng = np.random.default_rng(7)

# ---- 1. signature table of G_lambda on Sym^2 for Lorentzian / Euclidean base
def basis_sym(n=4):
    B = []
    for i in range(n):
        for j in range(i, n):
            E = np.zeros((n, n)); E[i, j] = E[j, i] = 1.0; B.append(E)
    return B
def G(g, lam):
    gi = np.linalg.inv(g); B = basis_sym()
    M = np.array([[np.trace(gi@h@gi@k) + lam*np.trace(gi@h)*np.trace(gi@k) for k in B] for h in B])
    ev = np.linalg.eigvalsh(M); return (int((ev > 1e-12).sum()), int((ev < -1e-12).sum()))
eta = np.diag([1., -1, -1, -1]); dl = np.eye(4)
print("1. inertia:", {(b, l): G(g, l) for b, g in (("Lor", eta), ("Euc", dl)) for l in (-0.5, -0.3, 0.0, 0.5)})

# ---- 2. centraliser of the Lorentz image in so(V, G) is zero
lam = -0.5; B = basis_sym(); gi = np.linalg.inv(eta)
Gm = np.array([[np.trace(gi@h@gi@k) + lam*np.trace(gi@h)*np.trace(gi@k) for k in B] for h in B])
def coords(h):  # coordinates of symmetric h in basis B (off-diagonal basis elements have two entries)
    c = []
    for i in range(4):
        for j in range(i, 4):
            c.append(h[i, j])
    return np.array(c)
lor = []
for a in range(4):
    for b in range(a+1, 4):
        w = np.zeros((4, 4)); w[a, b] = 1; w[b, a] = -1
        w = w @ eta   # element of so(1,3): w^T eta + eta w = 0 ?
        lor.append(w)
lor = [w for w in lor]
gens = []
for w in lor:
    X = np.array([coords(w.T@h + h@w) for h in B]).T   # action h -> w^T h + h w on bilinear forms
    gens.append(X)
# check they are G-antisymmetric
print("2. Lorentz image G-antisymmetric:", max(np.abs(Gm@X + X.T@Gm).max() for X in gens) < 1e-12)
# centraliser inside so(V,G): X with G X + X^T G = 0 and [X, L] = 0 for all L
n = 10; rows = []
for k in range(n*n):
    pass
import itertools
def vec(X): return X.reshape(-1)
Ms = []
for L in gens:
    Ms.append(np.kron(np.eye(n), L.T) - np.kron(L, np.eye(n)))   # vec(XL - LX) = (I (x) L^T - L (x) I) vec(X) for row-major
Ms.append(np.kron(Gm, np.eye(n)) + np.kron(np.eye(n), Gm) @ np.eye(n*n)[[j*n+i for i in range(n) for j in range(n)]])  # G X + X^T G
A = np.vstack(Ms)
sv = np.linalg.svd(A, compute_uv=False)
print("2. centraliser dimension:", int((sv < 1e-9).sum()))

# ---- 3. dressing: rank of zz^T + kappa P6(zz^T)
def P6(T):
    T4 = T.reshape(4, 2, 4, 2)   # (i, alpha, j, beta)
    S = 0.25*(T4 - T4.transpose(2, 1, 0, 3) - T4.transpose(0, 3, 2, 1) + T4.transpose(2, 3, 0, 1))
    return S.reshape(8, 8)
for name, Z in (("product", np.outer(rng.normal(size=4)+1j*rng.normal(size=4), rng.normal(size=2)+1j*rng.normal(size=2))),
                ("entangled", rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)))):
    z = Z.reshape(-1); T = np.outer(z, z)
    for kap in (0.1, -0.3):
        sv = np.linalg.svd(T + kap*P6(T), compute_uv=False)
        print(f"3. {name:9s} kappa={kap:+.1f}: rank {int((sv > 1e-10*sv[0]).sum())}; |P6|/|T| = {np.linalg.norm(P6(T))/np.linalg.norm(T):.3e}")
# check P6 is the Lambda^2 (x) Lambda^2 projector: minors formula
Z = rng.normal(size=(4, 2)); z = Z.reshape(-1); T = np.outer(z, z)
minor = lambda i, j: Z[i, 0]*Z[j, 1] - Z[j, 0]*Z[i, 1]
print("3. P6 entry (i0,j1) = minor/2:", np.isclose(P6(T)[2*0+0, 2*1+1], 0.5*minor(0, 1)))

# ---- 4. phi(m) = e^{-m/2} I0(m/2) - e^{-m}: concavity threshold
phi = lambda m: ive(0, m/2) - np.exp(-m)          # ive(0,x) = e^{-x} I0(x)
d2 = lambda m, h=1e-4: (phi(m+h) - 2*phi(m) + phi(m-h))/h**2
mstar = brentq(d2, 1.0, 6.0)
print(f"4. phi''(m) = 0 at m* = {mstar:.4f}; phi'' at 0.5, 2, 3.5, 4.5: {[round(d2(x), 5) for x in (0.5, 2, 3.5, 4.5)]}")
print("   phi small m:", phi(1e-3)/1e-3, "(expect ~1/2)")

# ---- 5. doublet split at the nu_R vacuum: exact eigen-sums, heat kernel F(m) = e^{-m}
def spec_sum(Dm, F):
    ev = np.linalg.eigvalsh(Dm); return sum(F(e*e) for e in ev)
F = lambda m: np.exp(-m)   # heat-kernel F(m)=int_0^inf u e^{-(u+m)} du = e^{-m}
w = 0.8
def up_block(m): return np.array([[0, m, 0, 0], [m, 0, w, 0], [0, w, 0, m], [0, 0, m, 0]], float)
def dn_block(m): return np.array([[0, m, 0, 0], [m, 0, 0, 0], [0, 0, 0, m], [0, 0, m, 0]], float)
eps = 1e-3
cu = (spec_sum(up_block(eps), F) - spec_sum(up_block(0), F))/eps**2
cd = (spec_sum(dn_block(eps), F) - spec_sum(dn_block(0), F))/eps**2
Fp = lambda m: -np.exp(-m)
print(f"5. m^2 coefficients: up {cu:.6f} (predict 4F'(w^2) = {4*Fp(w*w):.6f}), down {cd:.6f} (predict 4F'(0) = {4*Fp(0):.6f});"
      f" up-down = {cu-cd:.6f}, 4 int_0^w^2 f = {4*(1-np.exp(-w*w)):.6f}")
