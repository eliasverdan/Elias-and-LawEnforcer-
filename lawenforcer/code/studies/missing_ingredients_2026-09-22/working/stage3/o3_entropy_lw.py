"""O lens, O2(c) maximum entropy / free energy / Legendre, and O2(d) Lee-Wick versus the lock theorem's escape.
Setting: fixed Tr D_F^2 (fixed norm), finite eigenvalues u_i = (lambda_i/Lambda)^2.  For a separable spectral functional
Phi = sum_i g(u_i), Schur: Phi is Schur-convex (rank one = fixed-norm MAXIMUM, maximally spread = MINIMUM) iff g is convex.
4D version (referee R1-12): Tr F(D^2/Lambda^2) ~ sum G(m_i), G'' = F, so F > 0 already gives G convex.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
import sympy as sp
from scipy.integrate import quad
np.set_printoptions(precision=6, suppress=True, linewidth=160)

x, u = sp.symbols('x u', positive=True)
h = sp.log(1 + sp.exp(-x)) + x/(1 + sp.exp(x))          # CCvS entropy function (entropy of a fermion mode of energy x)
print("=== O2(c) entropy function h(x) = log(1+e^-x) + x/(1+e^x) ===")
print("  series:", sp.series(h, x, 0, 7).removeO())
hp = sp.simplify(sp.diff(h, x))
print("  h'(x) =", hp, " ; equals -x/(4 cosh^2(x/2)):", sp.simplify(hp + x/(4*sp.cosh(x/2)**2)) == 0 or
      abs(float((hp + x/(4*sp.cosh(x/2)**2)).subs(x, 1.37))) < 1e-14)
g = h.subs(x, sp.sqrt(u))
gp = sp.diff(g, u)
print("  g(u) = h(sqrt u):  g'(u) + 1/(8 cosh^2(sqrt(u)/2)) at u = 0.3, 2.7:",
      [float((gp + 1/(8*sp.cosh(sp.sqrt(u)/2)**2)).subs(u, val)) for val in (0.3, 2.7)])
gpp = sp.lambdify(u, sp.diff(g, u, 2), 'numpy')
ug = np.logspace(-4, 2.5, 400)
print("  g''(u) > 0 on u in [1e-4, 316]:", bool(np.all(gpp(ug) > 0)), " (min %.3e)" % gpp(ug).min())

# functionals of the finite spectrum
def hn(y): return np.log1p(np.exp(-y)) + y/(1 + np.exp(y))
def kn(y): return np.log1p(np.exp(-y))                         # thermal (normal-ordered) log Z per mode
def fulln(y): return np.log(2*np.cosh(y/2))                     # log Z including zero-point: y/2 + log(1+e^-y)
FUN = {
    'S  = Tr h(|D|)  (CCvS entropy = spectral action with h)': lambda s: np.sum(hn(s)),
    '-S (maximum-entropy principle, minimised)': lambda s: -np.sum(hn(s)),
    'F_th = -Tr log(1+e^-|D|)  (normal-ordered free energy)': lambda s: -np.sum(kn(s)),
    'F_full = -Tr log(2cosh(|D|/2)) (incl. Dirac-sea zero point)': lambda s: -np.sum(fulln(s)),
    'Gamma_E = -Tr log|D| (Grassmann determinant, cut at |D| < 1)': lambda s: -np.sum(np.log(np.clip(s, 1e-300, 1))),
}
# cone: X = e_lep e_up + r e_q3 e_dn, singular values of H(X) at fixed ||H|| (fixed Tr D_F^2 of the Majorana block)
def composite(X): return np.einsum('ja,ib->iajb', X, X).reshape(8, 8)
e = np.eye(4); f = np.eye(2)
print("\n  On the composite cone at fixed ||H|| (Majorana block, each singular value counted twice as in D_F):")
for scale in (0.5, 2.0, 6.0):
    print("   ||H||/Lambda = %.1f :" % scale)
    for name, Fn in FUN.items():
        vals = []
        for r in (0.0, 0.25, 0.5, 0.75, 1.0):
            X = np.outer(e[3], f[0]) + r*np.outer(e[2], f[1]) + 0j
            H = composite(X); H = scale*H/np.linalg.norm(H)
            s = np.linalg.svd(H, compute_uv=False)
            vals.append(Fn(np.concatenate([s, s])))
        vals = np.array(vals); d = vals - vals[0]
        print("     %-62s F(r)-F(0) for s2/s1 = .25,.5,.75,1: %s  -> rank one is the fixed-norm %s"
              % (name, np.round(d[1:], 5), "MINIMUM" if np.all(d[1:] > 0) else ("MAXIMUM" if np.all(d[1:] < 0) else "mixed")))

# gauge form factor (referee R1-12 formula, re-implemented): pi(q) = 4 int xi(1-xi) F(xi(1-xi) q) dxi, F(u) = cutoff at D^2 = u
def pi_of(F, q):
    return 4*quad(lambda xi: xi*(1 - xi)*F(xi*(1 - xi)*q), 0, 1, limit=200)[0]
Fh = lambda uu: hn(np.sqrt(uu))
print("\n  gauge form factor of the same functional, pi(q) (q = p^2/Lambda^2); pi(0) = (2/3) F(0):")
for name, F in (("S (h)", Fh), ("-S (MaxEnt)", lambda uu: -Fh(uu)), ("F_th (-k)", lambda uu: -kn(np.sqrt(uu)))):
    print("    %-12s pi(q) at q = 0, 0.1, 1, 10, 100: %s" % (name, np.round([pi_of(F, q) for q in (0, 0.1, 1, 10, 100)], 5)))
print("  CHECK pi(0) = (2/3) log 2 = %.5f for h" % (2/3*np.log(2)))
print("  => MaxEnt / normal-ordered free energy put the SM at the fixed-norm MINIMUM and have pi(q) < 0 at ALL Euclidean q:")
print("     the lock theorem in thermodynamic form (entropy increases with |F|^2, so e^{+S} drives gauge fields to large field strength).")

# Legendre duality does not flip majorization: conjugates of convex (concave) separable spectral functions are convex (concave)
print("\n=== Legendre check: W(lam) = sum log lam_i (Grassmann log det, concave, Schur-concave); concave conjugate")
print("    W_*(sig) = inf_lam [sig.lam - W(lam)] = sum (1 + log sig_i): again Schur-concave. Numerical check of the conjugate:")
from scipy.optimize import minimize
def Wstar(sig):
    res = minimize(lambda l: sig@np.exp(l) - np.sum(l), np.zeros(len(sig)), method='BFGS')   # lam = e^l > 0
    return res.fun
for sig in (np.array([1.0, 1.0, 1.0]), np.array([2.5, 0.3, 0.2])):
    print("    sig = %s : numeric W_* = %.6f  analytic sum(1+log sig) = %.6f" % (sig, Wstar(sig), np.sum(1 + np.log(sig))))
print("    at fixed sum sig = 3: spread (1,1,1) gives %.4f > concentrated (2.5,.3,.2) %.4f : same order as W. No flip." %
      (np.sum(1 + np.log([1, 1, 1.])), np.sum(1 + np.log([2.5, .3, .2]))))

# ---------------- O2(d) Lee-Wick vs a negative Euclidean form factor ----------------
print("\n=== O2(d) Lee-Wick versus the lock escape ===")
M = 1.0
print("  Lee-Wick gauge kinetic function (GOW-type higher-derivative term): Z(p^2) = 1 - p^2/M^2 (Minkowski).")
print("  Euclidean p^2 = -p_E^2: Z_E = 1 + p_E^2/M^2 at p_E^2/M^2 = 0, 1, 10:", [1 + t for t in (0, 1, 10)],
      " -> POSITIVE in the whole Euclidean region; the ghost pole is timelike (p^2 = M^2).")
F_lock = lambda uu: (1 - uu/1e-4)*np.exp(-uu/3e-4)             # referee r6 cutoff with Delta V < 0 (rank one preferred)
qs = np.linspace(0, 3e-3, 301); pis = np.array([pi_of(F_lock, q) for q in qs])
iz = np.where(np.diff(np.sign(pis)) != 0)[0]
print("  lock-escaping cutoff F = (1-u/1e-4) e^{-u/3e-4} (referee r6, Delta V < 0): pi(0) = %.3e, Euclidean zero(s) of pi at q = %s,"
      " min pi = %.3e" % (pis[0], np.round(qs[iz], 6), pis.min()))
print("  => if the spectral functional is the WHOLE gauge kinetic term, q*pi(q) vanishes at a Euclidean q* > 0: a pole at SPACELIKE")
print("     momentum = a tachyonic vector (worse than Lee-Wick, not Lee-Wick). With an independent Yang-Mills term Z_YM (separated")
print("     reading) the total Z_YM + pi(q) stays positive iff Z_YM > %.3e (in these units), while Delta V is unchanged." % (-pis.min()))
print("DONE")
