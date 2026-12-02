"""B2: boundary vs bulk finite functionals on the composite cone and at the doublet portal (all-active boundary,
i.e. J-compatible chi_F = 1 in the gamma5 frame; on the pure-Majorana cone chi_F = chi_- gives the same because the
bidoublet vanishes there).

Per unit volume (bulk)  : Lambda^4 (4pi)^-2 * 4 * sum_j G(m_j),  G(m) = int_0^inf u F(u+m) du      (G'' = F >= 0: convex)
Per unit area (boundary): Lambda^3 (4pi)^-3/2 *   sum_j B(m_j),  B(m) = (1/Gamma(3/2)) int_0^inf u^{1/2} [F(u) - F(u+m)] du
                          (B'' = (1/(2 Gamma(3/2))) int u^{-1/2} F'(u+m) du <= 0 for decreasing F: concave)
m_j = lambda_j^2/Lambda^2 over ALL eigenvalues j of D_F (both signs); 4-spinor included.
Consistency: bulk cone quartic shape (1,-4,4) (single trace); P1 portal up 8 / down 0.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys; sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from math import gamma, pi, exp, sqrt
from scipy.integrate import quad
from fractions import Fraction
from b_common import *

rng = np.random.default_rng(5)
cutoffs = {
    'heat e^-x': lambda x: np.exp(-x),
    'gauss e^-x^2': lambda x: np.exp(-x*x),
    'smooth step 1/(1+e^{(x-1)/0.1})': lambda x: 1.0/(1.0 + np.exp((x-1)/0.1)),
}
def Gfun(F, m):
    return quad(lambda u: u*F(u+m), 0, np.inf, limit=200)[0]
def Bfun(F, m):
    return quad(lambda u: u**0.5*(F(u) - F(u+m)), 0, np.inf, limit=200)[0]/gamma(1.5)

# ---- (1) cone quartic shapes: bulk t^2 coefficient +(1/2) Tr D^4 ; boundary t^{1/2} coefficient -(1/2) Tr D^4
def fit_shape(fun, n=14):
    rows, vals = [], []
    for _ in range(n):
        x, y = rng.uniform(0.3, 1.4, 2); zz, d = x*x + y*y, x*x*y*y
        rows.append([zz**4, zz*zz*d, d*d]); vals.append(fun(x, y))
    sol, *_ = np.linalg.lstsq(np.array(rows), np.array(vals), rcond=None)
    return sol, np.max(np.abs(np.array(rows)@sol - np.array(vals)))
tr4 = lambda x, y: np.trace(np.linalg.matrix_power(DE(np.zeros((2, 2)), composite(cone_X(x, y))), 4)).real
sol, res = fit_shape(tr4)
print("CONSISTENCY cone Tr D_F^4 shape (alpha,eta,kappa) =", [str(Fraction(v).limit_denominator(64)) for v in sol], f"resid {res:.1e}  (expect 2(1,-4,4))")
print("=> bulk heat-trace quartic  (4pi t)^-2 * 4 * (t^2/2) Tr D^4 : shape +(1,-4,4)  (spread preferred)")
print("=> boundary heat-trace quartic (4pi t)^-3/2 * (-(t^2/2)) Tr D^4 : shape -(1,-4,4) = (-1, 4, -4): LI SIGN (eta > 0)")
# portal from Tr D^4 (P1 convention): up 8, down 0
Hnu = composite(cone_X(1, 0))
def tr4_mixed(p):
    return np.trace(np.linalg.matrix_power(DE(p, Hnu), 4) - np.linalg.matrix_power(DE(p, 0*Hnu), 4) - np.linalg.matrix_power(DE(0*p, Hnu), 4)).real
t_ = 1e-3
pu = np.zeros((2, 2), complex); pu[0, 0] = t_; pd = np.zeros((2, 2), complex); pd[1, 1] = t_
print(f"CONSISTENCY portal Tr D^4 cross term: up {tr4_mixed(pu)/t_**2:.3f}  down {tr4_mixed(pd)/t_**2:.3f}  (expect 8, 0)")
print("=> boundary quartic portal = -(1/2) x (8, 0) = (-4, 0): the up-type doublet made LIGHTER, down untouched")

# ---- (2) exact functionals: rank one vs spread at fixed norm (fixed sum m_j)
def spec_m(X, scale):
    D = DE(np.zeros((2, 2)), composite(X))
    ev = np.linalg.eigvalsh(D)
    return scale*ev**2
def norm_X(X):
    D = DE(np.zeros((2, 2)), composite(X)); return np.trace(D@D).real
Xr = np.zeros((4, 2), complex); Xr[3, 0] = 1.0              # rank one, nu_R slot (SM-preserving)
Xs = np.zeros((4, 2), complex); Xs[0, 0] = Xs[1, 1] = 1.0   # spread: two colours x two R-slots
Xrand = [rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)) for _ in range(3)]
print("\nExact flat functionals, rank one minus spread at equal Tr D_F^2 (Delta<0 means rank one preferred):")
print("cutoff                              Mtot    DeltaBulk(sum G)   DeltaBdy(sum B)")
for cname, F in cutoffs.items():
    for Mtot in (0.05, 0.5, 2.0):
        out = []
        for Xo in [Xs] + Xrand:
            sr = spec_m(Xr, Mtot/norm_X(Xr)); so = spec_m(Xo, Mtot/norm_X(Xo))
            dG = sum(Gfun(F, m) for m in sr) - sum(Gfun(F, m) for m in so)
            dB = sum(Bfun(F, m) for m in sr) - sum(Bfun(F, m) for m in so)
            out.append((dG, dB))
        s = "  ".join(f"({a:+.2e},{b:+.2e})" for a, b in out)
        print(f"{cname:34s} {Mtot:5.2f}  {s}")
print("(first pair: vs the (2 colour x 2 R) spread; then three random cone points)")

# ---- (3) exact portal at the nu_R vacuum: second derivative of sum B (boundary) and sum G (bulk) in phi_up, phi_down
print("\nExact doublet mass^2 from the flat functionals at the nu_R vacuum (w^2 = Tr-normalised Majorana scale):")
print("cutoff                              w2     bulk up     bulk down   | bdy up      bdy down   (bdy: up-down)")
def sumf(fun, F, p, H):
    ev = np.linalg.eigvalsh(DE(p, H)); return sum(fun(F, e*e) for e in ev)
for cname, F in cutoffs.items():
    for w2 in (0.1, 0.5, 1.5):
        H = w2*Hnu; eps = 2e-2
        res_ = []
        for fun in (Gfun, Bfun):
            for col in (0, 1):
                p = np.zeros((2, 2), complex); p[col, col] = eps
                v0 = sumf(fun, F, 0*p, H); v1 = sumf(fun, F, p, H); v2 = sumf(fun, F, 2*p, H)
                # fit v = v0 + c eps^2 + d eps^4
                c = (16*(v1 - v0) - (v2 - v0))/(12*eps*eps)
                res_.append(c)
        print(f"{cname:34s} {w2:4.2f}  {res_[0]:+.5f}  {res_[1]:+.5f}  | {res_[2]:+.5f}  {res_[3]:+.5f}  ({res_[2]-res_[3]:+.5f})")
print("(bulk: up - down = portal, expected >0 = up heavier (the f0 lock); boundary: expected up lighter)")
