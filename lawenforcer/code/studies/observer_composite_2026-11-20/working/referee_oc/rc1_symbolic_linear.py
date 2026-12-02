# rc1_symbolic_linear.py  (referee OC, 20 Nov 2026).  Run: py -3.11 rc1_symbolic_linear.py > rc1_output.txt
# Exact (SymPy) first-order computation about (eta, u0 = d_t), from the DEFINITION
#     D_mu W = nabla-bar_mu W + Gamma^F_g(nabla-bar_mu g, W),  nabla-bar = LC(g - c w (x) w),
# with h_ab(x) and v^i(x) ARBITRARY functions and s, lam, c symbols.  The fibre Christoffels come from the Koszul formula
# with exact derivatives of |det g|^s G_lam (no closed form used on the definition side).  Own code; imports nothing
# from oc_common.py (only my rc_common.py for the numeric adapted basis in part S5).
#
# PREDICTIONS (written before the first run):
#  S1 Koszul Christoffel at g = eta equals the report's closed form identically in (s, lam).
#  S2 c = 2: F_lin lies in rho(so(3)) + span(W_j), W_j := (w0 (.) e^j) ^ eta, identically in (h, v, s, lam); its W-part
#     vanishes at s = 0 (so the s = 0 field strength is rotation-valued, with h as well).
#  S3 h = 0: rotation part rho(X_i) in (0i) with (X_i)^k_j = -d_i(d_k v^j - d_j v^k), zero in (ik); W-part
#     2t (d_mu beta_nu,j - d_nu beta_mu,j) W_j, beta_0j = -d_0 v^j, beta_ij = +d_j v^i, t = s/(2(1+4 lam)).  With h:
#     the same W formula with the report's beta = B - S^0 (B_mu j as printed in REPORT_OC Sec. 2).
#     Normalisation: W_j = 2 sqrt2 sqrt(-(1+4lam)) T_j with T_j unit, so "4 sqrt2 t" holds at lam = -1/2 only.
#  S4 first-order polarisation defect D R_pol (c symbolic) is (c - 2) x (something nonzero), independent of s and lam.
#  S5 numeric values (random 2-jets, s = 1/2, lam = -1/2): span 6, Lie closure 9, ranks 3 (V_+) and 6 (V_-), inside
#     so(3)_+ + so(V_-).
import itertools
import time
import numpy as np
import sympy as sp

T0 = time.time()
X = sp.symbols('x0:4', real=True)
s, lam, c, eps = sp.symbols('s lam c eps')
ETA = sp.diag(1, -1, -1, -1)
PAIRS = [(a, a) for a in range(4)] + [(a, b) for a in range(4) for b in range(a + 1, 4)]


def Emat(A):
    a, b = PAIRS[A]
    M = sp.zeros(4, 4)
    M[a, b] = 1
    M[b, a] = 1
    return M


EB = [Emat(A) for A in range(10)]
IDX = {p: A for A, p in enumerate(PAIRS)}


def coords(W):
    return sp.Matrix([W[a, b] for (a, b) in PAIRS])


def opmat(f):
    return sp.Matrix.hstack(*[coords(f(E)) for E in EB])


def G0(gi, h, k):
    return (gi * h * gi * k).trace() + lam * (gi * h).trace() * (gi * k).trace()


def iszero(e):
    e = sp.expand(sp.together(sp.expand(e)))
    if e == 0:
        return True
    return sp.simplify(e) == 0


def allzero(M):
    return all(iszero(x) for x in M)


# ------------------------------------------------------------------ S1
print("=== S1: fibre Christoffel at g = eta, Koszul (exact derivatives) vs the report's closed form ===")
GM = sp.Matrix(10, 10, lambda A, B: G0(ETA, EB[A], EB[B]))       # density factor = 1 at eta
GMi = GM.inv()
dG = []
for D in range(10):
    gD = ETA + eps * EB[D]
    giD = gD.inv()
    f = (-gD.det()) ** s
    M = sp.zeros(10, 10)
    for A in range(10):
        for B in range(A, 10):
            dv = sp.diff(f * G0(giD, EB[A], EB[B]), eps).subs(eps, 0)
            M[A, B] = M[B, A] = sp.simplify(dv)
    dG.append(M)
Gam = [[[sp.simplify(sp.Rational(1, 2) * sum(GMi[A, D] * (dG[B][D, C] + dG[C][D, B] - dG[D][B, C]) for D in range(10)))
         for C in range(10)] for B in range(10)] for A in range(10)]


def closed(h, k):
    return (-sp.Rational(1, 2) * (h * ETA * k + k * ETA * h) + s / 2 * ((ETA * h).trace() * k + (ETA * k).trace() * h)
            - s / (2 * (1 + 4 * lam)) * G0(ETA, h, k) * ETA)


bad = 0
for B in range(10):
    for C in range(10):
        cl = coords(closed(EB[B], EB[C]))
        for A in range(10):
            if not iszero(cl[A] - Gam[A][B][C]):
                bad += 1
print(f"  entries Gamma^A_BC (1000) differing from the closed form: {bad}   [{time.time() - T0:.0f}s]")


def GamF(h):
    hc = coords(h)
    return sp.Matrix(10, 10, lambda A, B: sum(Gam[A][C][B] * hc[C] for C in range(10)))


def rho(Xm):
    return opmat(lambda W: -(Xm.T * W + W * Xm))


def wedge(a, b):          # at g = eta, with G0 = G_lam(eta)
    return opmat(lambda W: G0(ETA, b, W) * a - G0(ETA, a, W) * b)


# ------------------------------------------------------------------ first-order connection from the definition
hf = {p: sp.Function(f'h{p[0]}{p[1]}')(*X) for p in PAIRS}
H = sp.Matrix(4, 4, lambda a, b: hf[(min(a, b), max(a, b))])
vf = [sp.Integer(0)] + [sp.Function(f'v{i}')(*X) for i in (1, 2, 3)]
U = sp.Matrix([1, eps * vf[1], eps * vf[2], eps * vf[3]])
g = ETA + eps * H
n2 = (U.T * g * U)[0, 0]
u = U / sp.sqrt(n2)
w = g * u
u0 = sp.Matrix([1, 0, 0, 0])
w0 = sp.Matrix([1, 0, 0, 0])
u1 = sp.simplify(u.diff(eps).subs(eps, 0))
w1 = sp.simplify(w.diff(eps).subs(eps, 0))
print("\n  first-order u1 =", list(u1), "\n  first-order w1 =", list(w1))
gc0 = ETA - c * w0 * w0.T
gc1 = H - c * (w1 * w0.T + w0 * w1.T)
gc0i = gc0.inv()
Gb1, nbg1 = [], []
for m in range(4):
    M = sp.zeros(4, 4)
    for e, a in itertools.product(range(4), repeat=2):
        M[e, a] = sp.Rational(1, 2) * sum(gc0i[e, d] * (gc1[a, d].diff(X[m]) + gc1[m, d].diff(X[a]) - gc1[m, a].diff(X[d]))
                                          for d in range(4))
    Gb1.append(M)
    nbg1.append(H.diff(X[m]) - (M.T * ETA + ETA * M))
N1c = [rho(Gb1[m]) + GamF(nbg1[m]) for m in range(4)]          # c symbolic
print(f"  N_1 built (c symbolic)   [{time.time() - T0:.0f}s]")

# ------------------------------------------------------------------ S4 (needs c symbolic)
print("\n=== S4: first-order polarisation preservation, c symbolic ===")
gi_lin = ETA - eps * ETA * H * ETA                               # Neumann series, exact to first order


def Rpol_map(W):
    sig = W * u - ((u.T * W * u)[0, 0]) * w
    return W - 2 * (w * sig.T + sig * w.T + (gi_lin * W).trace() / 4 * g)


Rfull = opmat(Rpol_map)
R0 = Rfull.subs(eps, 0)
R1 = Rfull.diff(eps).subs(eps, 0)
R1 = R1.applyfunc(sp.simplify)
print("  R0^2 = 1:", allzero(R0 * R0 - sp.eye(10)), "; trace R0 =", R0.trace())
defect_entries = []
for m in range(4):
    Dm = R1.diff(X[m]) + N1c[m] * R0 - R0 * N1c[m]
    defect_entries += list(Dm)
nz = [e for e in defect_entries if not iszero(e)]
print(f"  nonzero defect entries (c symbolic): {len(nz)} of {len(defect_entries)}")
at2 = all(iszero(e.subs(c, 2)) for e in nz)
sdep = any(not iszero(sp.diff(e, s)) for e in nz)
ldep = any(not iszero(sp.diff(e, lam)) for e in nz)
print(f"  all vanish at c = 2: {at2};  any s-dependence: {sdep};  any lam-dependence: {ldep}")
# the c-dependence: show one entry factored, then evaluate at other values of c
ex = sp.factor(sp.together(nz[0])) if nz else 0
print("  example defect entry, factored:", ex)
for cv in [0, sp.Rational(1, 2), sp.Rational(3, 2), 3, -1]:
    still = sum(1 for e in nz if not iszero(e.subs(c, cv)))
    print(f"    c = {cv}: nonzero defect entries {still}")
print(f"   [{time.time() - T0:.0f}s]")

# ------------------------------------------------------------------ S2: F_lin at c = 2
print("\n=== S2: linear field strength at c = 2 from the definition; decomposition ===")
N1 = [M.subs(c, 2) for M in N1c]
F = {}
for m, n in itertools.combinations(range(4), 2):
    F[(m, n)] = (N1[n].diff(X[m]) - N1[m].diff(X[n])).applyfunc(sp.expand)
Jv = []
for (i, j) in [(2, 3), (3, 1), (1, 2)]:
    Jm_ = sp.zeros(4, 4)
    Jm_[i, j] = -1
    Jm_[j, i] = 1
    Jv.append(Jm_)
RJ = [rho(Jm_) for Jm_ in Jv]
Wj = [wedge(EB[IDX[(0, j)]], ETA) for j in (1, 2, 3)]


def find_entry(target, others):
    for r, cc in itertools.product(range(10), repeat=2):
        if target[r, cc] != 0 and all(o[r, cc] == 0 for o in others):
            return r, cc
    raise RuntimeError("no isolating entry")


eW = [find_entry(Wj[j], [Wj[i] for i in range(3) if i != j] + RJ) for j in range(3)]
eR = [find_entry(RJ[k], [RJ[i] for i in range(3) if i != k] + Wj) for k in range(3)]


def decompose(Fm):
    b = [sp.simplify(Fm[eW[j]] / Wj[j][eW[j]]) for j in range(3)]
    a = [sp.simplify(Fm[eR[k]] / RJ[k][eR[k]]) for k in range(3)]
    res = Fm - sum((a[k] * RJ[k] for k in range(3)), sp.zeros(10, 10)) - sum((b[j] * Wj[j] for j in range(3)), sp.zeros(10, 10))
    return a, b, res


DEC = {}
ok_all, ok_s0 = True, True
for key, Fm in F.items():
    a, b, res = decompose(Fm)
    DEC[key] = (a, b)
    ok = allzero(res)
    ok0 = all(iszero(bj.subs(s, 0)) for bj in b)
    ok_all &= ok
    ok_s0 &= ok0
    print(f"  F_{key}: residual outside rho(so(3)) + span(W) zero: {ok};  W-part zero at s = 0: {ok0}")
print(f"  ALL: inside rho(so(3)) + span(W): {ok_all};  s = 0 rotation-valued: {ok_s0}   [{time.time() - T0:.0f}s]")

# ------------------------------------------------------------------ S3: explicit formulas
print("\n=== S3: explicit formulas ===")
t = s / (2 * (1 + 4 * lam))
zero_h = {hf[p]: 0 for p in PAIRS}
d = lambda f, *mus: sp.diff(f, *[X[m] for m in mus])
# h = 0
ok_rot, ok_T = True, True
for (m, n), (a, b) in DEC.items():
    a0 = [sp.simplify(ak.subs(zero_h).doit()) for ak in a]
    b0 = [sp.simplify(bj.subs(zero_h).doit()) for bj in b]
    # report: rotation part
    Xr = sp.zeros(4, 4)
    if m == 0:
        i = n
        for k, j in itertools.product((1, 2, 3), repeat=2):
            Xr[k, j] = -d(d(vf[j], k) - d(vf[k], j), i)
    rot_mine = sum((a0[k] * RJ[k] for k in range(3)), sp.zeros(10, 10))
    ok_rot &= allzero(rot_mine - rho(Xr))
    # report: W part, beta_0j = -d0 v^j, beta_ij = d_j v^i
    def beta(mu, j):
        return -d(vf[j], 0) if mu == 0 else d(vf[mu], j)
    for j in (1, 2, 3):
        pred = 2 * t * (d(beta(n, j), m) - d(beta(m, j), n))
        ok_T &= iszero(b0[j - 1] - pred)
print(f"  h = 0: rotation part = rho(X) of the report: {ok_rot};  W-part = 2t d(beta) of the report: {ok_T}")

# with h: the report's B and S^0 and beta
Gam0 = lambda a_, b_: sp.Rational(1, 2) * ETA[0, 0] * (d(H[b_, 0], a_) + d(H[a_, 0], b_) - d(H[a_, b_], 0))
Bm = sp.Matrix(4, 4, lambda a_, b_: d(w1[b_], a_) - Gam0(a_, b_))          # B_ab = nabla_a w_b, first order
ok_Bprint = all(iszero(Bm[mu, j] - (sp.Rational(1, 2) * (d(H[0, j], mu) - d(H[mu, 0], j) + d(H[mu, j], 0)) - d(vf[j], mu)))
                for mu in range(4) for j in (1, 2, 3))
print(f"  report's printed B_mu j = (1/2)(d_mu h_0j - d_j h_mu0 + d_0 h_mu j) - d_mu v^j: {ok_Bprint};"
      f"  B_a0 = 0: {allzero(Bm[:, 0])}")
cc = 2
w0v = [1, 0, 0, 0]
S0 = sp.Matrix(4, 4, lambda a_, b_: -sp.Rational(cc, 2) * sum(gc0i.subs(c, cc)[0, dd] * (
    (Bm[a_, b_] + Bm[b_, a_]) * w0v[dd] + w0v[b_] * (Bm[a_, dd] - Bm[dd, a_]) + w0v[a_] * (Bm[b_, dd] - Bm[dd, b_]))
    for dd in range(4)))                                                     # S^0_{ab}
betaH = sp.Matrix(4, 4, lambda mu, j: Bm[mu, j] - S0[mu, j])
ok_TH = True
for (m, n), (a, b) in DEC.items():
    for j in (1, 2, 3):
        pred = 2 * t * (d(betaH[n, j], m) - d(betaH[m, j], n))
        ok_TH &= iszero(b[j - 1] - pred)
print(f"  with h: W-part = 2t d(beta), beta = B - S^0 (report's formulas): {ok_TH}")
print("  beta_{0j} - B_{0j} zero:", allzero(sp.Matrix([betaH[0, j] - Bm[0, j] for j in (1, 2, 3)])),
      "; beta_{ij} + B_{ji} zero:", allzero(sp.Matrix([betaH[i, j] + Bm[j, i] for i in (1, 2, 3) for j in (1, 2, 3)])))
# normalisation of W_j against unit T_j
M4 = ETA / (2 * sp.sqrt(-(1 + 4 * lam)))
Ms = [EB[IDX[(0, j)]] / sp.sqrt(2) for j in (1, 2, 3)]
Tu = [wedge(Ms[k], M4) for k in range(3)]
fac = sp.simplify(Wj[0][eW[0]] / Tu[0][eW[0]])
print(f"  W_j / T_j (unit) = {fac}  (at lam = -1/2: {sp.nsimplify(fac.subs(lam, -sp.Rational(1, 2)))}); "
      f"proportional: {allzero(Wj[0] - fac * Tu[0])}")
print(f"   [{time.time() - T0:.0f}s]")

# ------------------------------------------------------------------ S5: numeric algebra from random 2-jets
print("\n=== S5: algebra of F_lin values from random 2-jets (s = 1/2, lam = -1/2) ===")
import sys
sys.path.insert(0, '.')
from rc_common import generators, span, lie_closure, resid, ETA as ETAn

rng = np.random.default_rng(2611201)
atoms = set()
for Fm in F.values():
    atoms |= Fm.atoms(sp.Derivative)
atoms = sorted(atoms, key=str)
print(f"  distinct second derivatives in F_lin: {len(atoms)}")
Fnum = {k: sp.lambdify([s, lam] + atoms, Fm, 'numpy') for k, Fm in F.items()}
rot, Tn, Jm, Bn = generators(ETAn, np.array([1.0, 0, 0, 0]), -0.5)
Bi = np.linalg.inv(Bn)
gens9 = [Bi @ G_ @ Bn for G_ in rot + Tn + Jm]
for label, hscale in [("v only", 0.0), ("h and v", 1.0)]:
    vals = []
    for trial in range(5):
        vals_dict = {}
        for at in atoms:
            nm = str(at.expr.func)
            vals_dict[at] = rng.normal() * (hscale if nm.startswith('h') else 1.0)
        arg = [0.5, -0.5] + [vals_dict[at] for at in atoms]
        for k in Fnum:
            vals.append(Bi @ np.array(Fnum[k](*arg), dtype=float) @ Bn)
    sp_ = span(vals)
    cl = lie_closure(vals)
    print(f"  {label:8s}: span {len(sp_)}; Lie closure {len(cl)}; V_+ block rank {len(span([q[:6, :6] for q in cl]))};"
          f" V_- block rank {len(span([q[6:, 6:] for q in cl]))}; mixed {max(np.abs(q[:6, 6:]).max() for q in cl):.1e};"
          f" closure outside the 9: {max(resid(q, gens9)[0] for q in cl):.1e}")
print(f"  [{time.time() - T0:.0f}s total]")
