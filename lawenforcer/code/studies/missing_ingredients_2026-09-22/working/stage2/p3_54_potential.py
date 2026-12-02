# P3 stage-2: renormalisable potential of the symmetric-traceless 54 (compact SO(10)) versus its
# non-compact analogue 54' of SO(6,4) (eta-selfadjoint traceless S).
# V(S) = -(1/2) t2 + (c/3) t3 + (l1/4) t2^2 + (l2/4) t4 ,  t_k = tr S^k  (mu^2 = 1)
# Question: for which couplings is the (6,4) split [stabiliser PS] the GLOBAL minimum, and is that
# compatible with boundedness below on the non-compact 54' (complex-conjugate eigenvalue pairs)?
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.optimize import minimize
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

def tau(n):
    a = 1.0; b = -n * a / (10 - n)
    x = np.array([a] * n + [b] * (10 - n))
    t2 = (x**2).sum(); return (x**3).sum() / t2**1.5, (x**4).sum() / t2**2
P("two-eigenvalue spectra (n copies of a, 10-n of b): tau3 = t3/t2^1.5, tau4 = t4/t2^2")
for n in range(1, 10):
    t3, t4 = tau(n); P(f"  n={n}: tau3={t3:+.5f} tau4={t4:.5f}")

def V_spec(x, c, l1, l2):
    t2 = (x**2).sum(); t3 = (x**3).sum(); t4 = (x**4).sum()
    return -0.5 * t2 + c / 3 * t3 + l1 / 4 * t2**2 + l2 / 4 * t4

def min_two(c, l1, l2):
    # closed form: base spectrum normalised to t2 = 1, V(r) = -r^2/2 + (c/3) t3 r^3 + (Q/4) r^4, Q = l1 + l2 t4
    best = None
    for n in range(1, 10):
        for sgn in (1, -1):
            t3, t4 = tau(n); t3 *= sgn
            Q = l1 + l2 * t4
            if Q <= 0: return (-np.inf, n, np.inf)
            r = (-c * t3 + np.sqrt(c * c * t3 * t3 + 4 * Q)) / (2 * Q)
            v = -0.5 * r * r + c / 3 * t3 * r**3 + Q / 4 * r**4
            nn = n if sgn > 0 else 10 - n
            if best is None or v < best[0] - 1e-12: best = (v, nn, r)
    return best

def min_general(c, l1, l2, rng, starts=60):
    # minimise over traceless real 10-spectra
    Pm = np.eye(10) - np.ones((10, 10)) / 10
    f = lambda y: V_spec(Pm @ y, c, l1, l2)
    best = None
    for _ in range(starts):
        y0 = rng.normal(size=10) * rng.uniform(0.1, 2)
        r = minimize(f, y0, method="BFGS")
        if best is None or r.fun < best[0]: best = (r.fun, Pm @ r.x)
    return best

def classify(x, tol=1e-3):
    xs = np.sort(x); groups = []
    for v in xs:
        if groups and abs(v - groups[-1][0]) < tol: groups[-1][1] += 1
        else: groups.append([v, 1])
    return [(round(g[0], 4), g[1]) for g in groups]

rng = np.random.default_rng(7)
# ---------- compact 54: map of the global minimum ----------
P("\nCompact SO(10) 54: global minimum type over a grid (l1 = 1 fixed; bounded iff l1 + tau4max*l2 > 0 and l1+0.1 l2>0)")
tau4max = max(tau(n)[1] for n in range(1, 10)); tau4min = min(tau(n)[1] for n in range(1, 10))
ps_window = []
for l2 in [-0.8, -0.5, -0.2, -0.05, 0.05, 0.2, 0.5, 1.0, 2.0, 4.0]:
    row = []
    for c in [0.0, -0.1, -0.3, -0.6, -1.0, -1.5, -2.5]:
        v2, n2, r2 = min_two(c, 1.0, l2)
        row.append(n2)
        if n2 in (6, 4): ps_window.append((l2, c, n2))
    P(f"  l2={l2:+.2f}: n(c) for c in [0,-.1,-.3,-.6,-1,-1.5,-2.5] = {row}")
P("  (6,4)-type global minima found at (l2, c, n):", ps_window)
# confirm a few with general minimisation (catch 3-eigenvalue minima)
checks = ps_window[:4] + [(-0.5, -1.0, None), (-0.2, -0.6, None)]
for (l2, c, n2) in checks:
    vg, xg = min_general(c, 1.0, l2, rng)
    v2, nn, r2 = min_two(c, 1.0, l2)
    P(f"  check l2={l2}, c={c}: two-eig min V={v2:.6f} (n={nn}); general min V={vg:.6f}, spectrum {classify(xg)}")

# ---------- non-compact 54': complex-conjugate pairs ----------
# eta-selfadjoint S on R^{6,4}: up to 4 complex pairs (each in a (1,1) plane). Boundedness family:
# eigenvalues z, zbar, -zbar, -z with z = a(1+i): t2 = 0, t3 = 0, t4 = -16 a^4.
P("\nNon-compact 54' of SO(6,4): the family {a(1+i), a(1-i), -a(1+i), -a(1-i), 0^6} (two (1,1)-planes)")
for a in [1.0, 2.0]:
    z = np.array([a * (1 + 1j), a * (1 - 1j), -a * (1 + 1j), -a * (1 - 1j)] + [0] * 6)
    P(f"  a={a}: t2={np.sum(z**2).real:+.3f} t3={np.sum(z**3).real:+.3f} t4={np.sum(z**4).real:+.3f}  -> V = (l2/4) t4 = {-4*a**4:.1f} * l2")
P("  => V unbounded below along an eta-selfadjoint (real) 54' direction whenever l2 > 0; boundedness needs l2 <= 0")
# explicit real matrix realising it, as a check
eta = np.diag([1.] * 6 + [-1.] * 4)
def plane_block(a, b, i, j):   # eta-selfadjoint 2x2 on (e_i positive, e_j negative) with eigenvalues a +- i b
    S = np.zeros((10, 10)); S[i, i] = a; S[j, j] = a; S[i, j] = b; S[j, i] = -b; return S
S = plane_block(1.0, 1.0, 0, 6) + plane_block(-1.0, 1.0, 1, 7)
P("  explicit S: eta-selfadjoint:", np.abs(S.T @ eta - eta @ S).max() < 1e-12, " traceless:", abs(np.trace(S)) < 1e-12,
  " eigenvalues:", np.round(np.sort_complex(np.linalg.eigvals(S)), 6)[:4], " tr S^2, S^3, S^4 =",
  [round(np.trace(np.linalg.matrix_power(S, k)), 6) for k in (2, 3, 4)])
# kinetic sign along this direction with the invariant form tr(S S):
P("  invariant kinetic norm tr(S^2) along it =", np.trace(S @ S), "(null: mixes the ghost (6,2,2) block with the healthy diagonal)")

# ---------- decisive: with l2 <= 0, is the (6,4) split ever the global minimum? ----------
P("\nDecisive scan: l2 <= 0 (required by boundedness of 54'), l1 in {0.5,1,2,5}, c in [-5,5]")
found = []
for l1 in [0.5, 1.0, 2.0, 5.0]:
    for l2 in [-0.01, -0.05, -0.1, -0.2, -0.4, -0.6]:
        if l1 + tau4max * l2 <= 0: continue
        for c in np.linspace(-5, 5, 101):
            v2, n2, r2 = min_two(c, l1, l2)
            if n2 in (4, 6): found.append((l1, l2, round(c, 2), n2))
P("  (6,4)-type global minima with l2<0 (two-eigenvalue candidates):", found if found else "NONE")
# analytic support: tau3 and tau4 both maximal in magnitude at n=1/9
P("  |tau3| ordering:", sorted(range(1, 10), key=lambda n: -abs(tau(n)[0])), " tau4 ordering:", sorted(range(1, 10), key=lambda n: -tau(n)[1]))
# general minimisation spot checks with l2<0 (includes 3-eigenvalue spectra)
for (l1, l2, c) in [(1.0, -0.2, -1.0), (1.0, -0.05, -3.0), (2.0, -0.4, 2.0), (0.5, -0.1, 0.5)]:
    vg, xg = min_general(c, l1, l2, rng)
    P(f"  l1={l1}, l2={l2}, c={c}: general min V={vg:.5f}, spectrum {classify(xg)}")
# and with complex spectra allowed: sample random eta-selfadjoint S, compare to the real min
def rand_S(rng):
    Sg = rng.normal(size=(10, 10)); Sg = Sg + Sg.T
    S = np.linalg.inv(eta) @ Sg; S -= np.trace(S) / 10 * np.eye(10); return S
def V_mat(S, c, l1, l2):
    t = [np.trace(np.linalg.matrix_power(S, k)).real for k in (2, 3, 4)]
    return -0.5 * t[0] + c / 3 * t[1] + l1 / 4 * t[0]**2 + l2 / 4 * t[2]
for (l1, l2, c) in [(1.0, -0.2, -1.0), (1.0, 0.3, -1.0)]:
    vbest = min(V_mat(s * rand_S(rng), c, l1, l2) for _ in range(3000) for s in [0.05, 0.2, 0.5, 1.0])
    P(f"  random eta-selfadjoint sampling l1={l1}, l2={l2}, c={c}: min V found = {vbest:.4f}")
    # along the unbounded family
    Sfam = S
    P(f"     along the complex-pair family at scale 5: V = {V_mat(5*Sfam, c, l1, l2):.2f}")

open(__file__.replace(".py", "_output.txt"), "w").write("\n".join(out))
