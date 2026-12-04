"""DMJ: the main session's checks of referee A's MUST items (11 Nov 2026), with the note's own functions.
 M1  counterexamples to DJ4: an inert (15,1,1) with a d-type G-channel portal; a (1,1,3) with a (1,5) portal.
 M2  the dark-matter cone for the (10,1,3) moment-map portal: referee A's example (+0.2, +0.2, -2) and the six
     inequalities.
 M3  referee A's gamma = 0 points X1 and X2 (Lambda/w = 10): fixed-norm margins against the five test configurations
     plus (1_4 x uu^T)/2, the radial condition, the D5 ray up to the S-condensation edge, and a random-H scan.
 M4  the S-condensation edge u_max = 1 + floor/|E_X| and the tree bound lambda_S >= E_X^2/(4(b+gamma)) at the note's
     windows.
Run: python main_check_refA.py"""
import sys, io, contextlib
import numpy as np

sys.stdout.reconfigure(encoding="utf-8")
src = open("structure_checks.py", encoding="utf-8").read()
body = src[:src.index('print("P5  Size')].replace('sys.stdout.reconfigure(encoding="utf-8")', "")
ns = {}
with contextlib.redirect_stdout(io.StringIO()):
    exec(body, ns)
exec(src[src.index("b_spec = 0.4365"):src.index("for Lam in (10.0, 12.0):\n    scan(")], ns)
exec(src[src.index("def radial(pars, gam):"):src.index("for Lam in (10.0, 12.0):\n    for pattern in")], ns)
g = ns
t4, t2, T8, R8 = g["t4"], g["t2"], g["T8"], g["R8"]
CONFIGS, M_portal, V_S, V_tot, margins, radial, b = (g["CONFIGS"], g["M_portal"], g["V_S"], g["V_tot"], g["margins"],
                                                       g["radial"], g["b_spec"])
normalise_H = g["normalise_H"]
rng = np.random.default_rng(1111)
I2, I4 = np.eye(2), np.eye(4)

print("M1a  inert (15,1,1) with the d-type portal  lambda_d sum_a tr(G T_a) {T_a, S} (traceless part), at D5, lambda_d = -1")
G = CONFIGS["D5"] @ CONFIGS["D5"].conj().T
coef = [np.trace(G @ T).real for T in T8]
# S in the adjoint: basis t4 (15 Hermitian traceless, tr t t = 1/2). Matrix of S -> {X, S} - (2/4) tr({X,S}) 1 with
# X = sum_a coef_a t_a, in the orthonormal basis sqrt(2) t_a.
X = sum(c * t for c, t in zip(coef, t4))
B = [np.sqrt(2) * t for t in t4]
Md = np.zeros((15, 15))
for j, Bj in enumerate(B):
    Y = X @ Bj + Bj @ X
    Y = Y - np.trace(Y) / 4 * I4
    for i, Bi in enumerate(B):
        Md[i, j] = np.trace(Bi @ Y).real
Md = -1.0 * Md   # lambda_d = -1
ev, vec = np.linalg.eigh(Md)
print("   eigenvalues:", np.round(ev, 4))
low = vec[:, 0]
S_low = sum(c * Bb for c, Bb in zip(low, B))
print("   lightest state = colour-singlet B-L direction?",
      np.allclose(S_low / S_low[3, 3] * (-3), np.diag([1, 1, 1, -3]), atol=1e-8) or
      np.allclose(S_low / S_low[3, 3] * (-3), -np.diag([1, 1, 1, -3]), atol=1e-8),
      "  (degeneracy of the lowest level:", int(np.sum(np.abs(ev - ev[0]) < 1e-9)), ")")

print("M1b  inert (1,1,3) with a (1,5) portal: quadrupole of the condensate's weak state on S")
# At D5 the weak state of H is |T=1, T3=+1>; its quadrupole Q = 3 T3^2 - T(T+1) has <Q> = 1 there. A (1,5) portal
# couples S^dag Q_S S to that quadrupole: masses proportional to (3 T3^2 - 2) on S's T3 = +1, 0, -1.
for lam5 in (+1.0, -1.0):
    m = {t3: lam5 * (3 * t3 ** 2 - 2) for t3 in (1, 0, -1)}
    lightest = min(m, key=m.get)
    print(f"   lambda_5 = {lam5:+.0f}: masses {m}; lightest T3 = {lightest} (neutral: {lightest == 0})")

print("M2  the (10,1,3) moment-map dark-matter cone")
def E(b_, t_, lA, lB, lAB):
    return -3 / 8 * lA * b_ + 0.5 * lB * t_ - 3 / 16 * lAB * b_ * t_
W = [(bb, tt) for bb in (-2, -2 / 3, 2 / 3) for tt in (1, 0, -1)]
def in_cone(lA, lB, lAB):
    Es = {w: E(*w, lA, lB, lAB) for w in W}
    return all(Es[(-2, 1)] < v - 1e-12 for w, v in Es.items() if w != (-2, 1))
def ineq(lA, lB, lAB):
    return all(x < 0 for x in (4*lB + 3*lAB, 2*lA + lAB, 4*lA + 4*lB + 3*lAB, lA + 2*lB + lAB,
                              8*lA + 4*lB + 3*lAB, 4*lA + 4*lB + lAB))
print("   example (+0.2, +0.2, -2): levels", sorted(round(E(*w, 0.2, 0.2, -2), 3) for w in W)[:3],
      "in cone:", in_cone(0.2, 0.2, -2))
agree = sum(in_cone(*l) == ineq(*l) for l in rng.uniform(-3, 3, size=(20000, 3)))
print(f"   six inequalities agree with the direct test on {agree}/20000 random portal triples")
for signs in [(-1, -1, -1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, 1), (1, -1, 1), (1, 1, 1)]:
    mags = np.exp(rng.uniform(np.log(0.01), np.log(10), size=(20000, 3)))
    frac = np.mean([in_cone(*(np.array(signs) * m)) for m in mags])
    print(f"   sign pattern {signs}: fraction in cone {frac:.3f}")

print("M3  referee A's gamma = 0 points (Lambda/w = 10)")
v = np.zeros(4); uu = np.kron(I4, np.outer(np.eye(2)[:, 0], np.eye(2)[:, 0]))
CONF_X = dict(CONFIGS)
CONF_X["(1_4 x uu^T)/2"] = normalise_H(np.kron(I4, np.outer(np.eye(2)[:, 0], np.eye(2)[:, 0])).astype(complex))
def check_point(name, lam, mS2, Lam=10.0, gam=0.0):
    l0, lA, lB, lAB = lam
    pars = (l0, lA, lB, lAB, mS2, Lam)
    VD = V_tot(CONFIGS["D5"], pars, gam)
    mg = {k: V_tot(H, pars, gam) - VD for k, H in CONF_X.items() if k != "D5"}
    c2, curv = radial(pars, gam)
    EX = np.linalg.eigvalsh(M_portal(CONFIGS["D5"], l0, lA, lB, lAB)).min()
    floor = mS2 + EX
    u_max = 1 + floor / abs(EX)
    us = np.linspace(0.6, u_max - 1e-4, 400)
    Vray = [V_tot(np.sqrt(u) * CONFIGS["D5"], pars, gam) - 2 * (c2) * 0 for u in us]
    # add the tuned mass term -2 c2 tr G along the ray
    Vray = [V_tot(np.sqrt(u) * CONFIGS["D5"], pars, gam) - 2 * c2 * u for u in us]
    u_at_min = us[int(np.argmin(Vray))]
    worst = np.inf
    for _ in range(3000):
        A = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
        Vr = V_tot(normalise_H(A + A.T), pars, gam)
        if np.isfinite(Vr):
            worst = min(worst, Vr - VD)
    print(f"   {name}: floor (DM mass^2) = {floor:.3f} w^2, E_X = {EX:.3f}; c2 = {c2:.4f}, radial curvature = {curv:+.4f}")
    print("      fixed-norm margins: " + ", ".join(f"{k} {x:+.4f}" for k, x in mg.items()) + f"; 3000 random H min {worst:+.4f}")
    print(f"      D5 ray: minimum of V(u) on [0.6, u_max = {u_max:.4f}] at u = {u_at_min:.4f};"
          f" tree lambda_S bound E_X^2/(4(b+gamma)) = {EX**2 / (4 * (b + gam)):.2f}")
check_point("X1", (0.017, -2.280, 1.201, -5.086), 4.00)
check_point("X2", (-0.006, 2.356, -1.223, -5.199), 2.80)

print("M4  the note's own windows: S-condensation edge and tree lambda_S bound")
for pat, s, gfac in (((1, 1, 1), 2.75, 2.0), ((1, 1, 1), 3.20, 2.0), ((1, 0.5, 2), 2.35, 1.0), ((1, 0.5, 2), 2.75, 1.0),
                     ((1, 0.7, 0), 2.90, 1.0), ((1, 0.7, 0), 3.30, 1.0)):
    lam = [-s * p for p in pat]
    EX = np.linalg.eigvalsh(M_portal(CONFIGS["D5"], 0.0, *lam)).min()
    gam = gfac * b
    print(f"   pattern {pat} s={s} gamma={gfac}b: E_X = {EX:.3f}; u_max at floor 0.05 = {1 + 0.05/abs(EX):.4f}"
          f" ({100*(np.sqrt(1 + 0.05/abs(EX)) - 1):.2f} % in w); lambda_S >= {EX**2/(4*(b+gam)):.2f}")
print("done")
