#!/usr/bin/env python3
# SC323 -- Three-generation vacuum analysis on the (H, sigma) slice of the
#          product triple (the companion paper's own spectral geometry, with
#          the standard Chamseddine-Connes sigma-prescription: the Majorana
#          coefficient promoted to the dynamical field w).
#
# Fields: v scales the Yukawa sector (neutral Higgs direction), w scales the
# Majorana sector. Spectral action finite potential:
#     V = -kappa*(a_v v^2 + a_w w^2) + lam*(A v^4 + B w^4 + 2C v^2 w^2),
# with ALL coefficients exact flavour traces of the explicit 96-dim finite
# model (N_g = 3 extension of SC321's D_F). kappa, lam > 0 (f_2 Lambda^2, f_0).
#
# Claims tested:
#   W1. N_g = 3 model: KO-6 relations, first order over A_SM with matrix
#       Yukawas; J-reality holds iff M_R = M_R^T (paper Sec. 6.2), verified in
#       both directions.
#   W2. Exact coefficient identification: a_v = 4a, a_w = 2c, A = 4b, B = 2d,
#       C = 4e with the standard flavour traces
#         a = Tr(3U + N + 3D + E),  b = Tr(3U^2 + N^2 + 3D^2 + E^2),
#         c = Tr(MM*), d = Tr((MM*)^2), e = Tr(N MM*),
#       where U = Yu*Yu etc., N = Ynu*Ynu. No odd (v,w) terms.
#   W3. Cauchy-Schwarz defect lemma: e^2 <= b_nu * d with b_nu = Tr(N^2);
#       EQUALITY is automatic at N_g = 1 (numbers) and at flavour alignment
#       (MM* proportional to N); strict inequality for generic N_g = 3.
#   W4. Activation criterion IN THE CONVEX REGIME bd > 2e^2: the coexistence
#       minimum has w* > 0 iff  b c > 2 a e  (exact KKT for the convex QP in
#       (x,y) = (v^2,w^2)); verified against direct minimization. In the
#       PS-matched hierarchical limit (Ynu = Yu, top-dominated) this is
#         rho := (MM*)_{33}/Tr(MM*)  <  1/2  :
#       activation iff the Majorana matrix carries less than half its weight
#       along the top-aligned flavour direction. N_g = 1 forces rho = 1:
#       the one-generation Delta = 0 minimum is the alignment artifact.
#       REFEREE CORRECTION (2026-07-23): the convexity hypothesis bd > 2e^2
#       is part of the theorem. Without it the criterion is FALSE (W6); the
#       complete classification is W7. In the PS-matched case convexity is
#       automatic (bd >= 4e^2, W7), so W4/W5 and all downstream benchmarks
#       are unaffected.
#   W5. Benchmarks (Ynu = Yu at PS matching): rank-one aligned M (rho = 1):
#       expelled; anarchic and degenerate M (rho ~ 1/3): activated; TBM-
#       structured M_R: rho = mu1^2/6 + mu2^2/3 + mu3^2/2 (normalized) <= 1/2
#       ALWAYS, with equality only at infinite hierarchy -- the programme's
#       own flavour structure lands in the activated phase. Numerical phase
#       boundary rho_c located and matched to 1/2.
#
#   W6. Referee counterexample (audit 2026-07-23): outside the convex regime
#       the bare iff-criterion fails -- exact rational witness with bc < 2ae
#       and w*^2 = 25/44 > 0.
#   W7. Complete two-regime classification (convex: bc > 2ae; non-convex:
#       bc^2 > 2a^2 d) verified against direct minimization including the
#       non-convex regime; PS matching forces bd >= 4e^2 (b >= 4 Tr N^2 +
#       Cauchy-Schwarz), so the matched-case criterion of W4/W5 stands.
#
# NOT covered (stated for scope): the PS-side full CCvS field space of the
# programme's Sec. 8 analysis (Sigma fields, descent directions) at N_g = 3;
# the sigma-prescription itself; RG running; absolute scales.

import numpy as np
from scipy.linalg import block_diag

rng = np.random.default_rng(11)
checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL "), name)

def EU(n, i, j):
    m = np.zeros((n, n), complex); m[i, j] = 1.0; return m

PL, PR, AL, AR = slice(0, 24), slice(24, 48), slice(48, 72), slice(72, 96)

def Yb(Yu, Yd, Ynu, Ye):
    return (np.kron(EU(2, 0, 0), block_diag(Yu, Yu, Yu, Ynu))
            + np.kron(EU(2, 1, 1), block_diag(Yd, Yd, Yd, Ye)))

def Mb(M):
    return np.kron(np.kron(EU(2, 0, 0), EU(4, 3, 3)), M)

def Phi(v, w, Ys, M):
    Y, Mm = Yb(*Ys), Mb(M)
    D = np.zeros((96, 96), complex)
    D[PL, PR] = v * Y;        D[PR, PL] = v * Y.conj().T
    D[AL, AR] = v * Y.conj(); D[AR, AL] = v * Y.T
    D[PR, AR] = w * Mm;       D[AR, PR] = w * Mm.conj().T
    return D

gamma = np.kron(np.diag([1.0, -1.0, -1.0, 1.0]), np.eye(24)).astype(complex)
Z, I24 = np.zeros((24, 24)), np.eye(24)
U_J = np.block([[Z, Z, I24, Z], [Z, Z, Z, I24], [I24, Z, Z, Z], [Z, I24, Z, Z]]).astype(complex)
Jact = lambda X: U_J @ X.conj() @ U_J

def pi_F3(lam, q, m3):
    m4 = np.zeros((4, 4), complex); m4[:3, :3] = m3; m4[3, 3] = lam
    P = np.zeros((96, 96), complex)
    P[PL, PL] = np.kron(q, np.eye(12))
    P[PR, PR] = np.kron(np.diag([lam, np.conj(lam)]), np.eye(12))
    P[AL, AL] = np.kron(np.eye(2), np.kron(m4, np.eye(3)))
    P[AR, AR] = np.kron(np.eye(2), np.kron(m4, np.eye(3)))
    return P

def rand_alg():
    lam = rng.normal() + 1j * rng.normal()
    aq, bq = rng.normal() + 1j * rng.normal(), rng.normal() + 1j * rng.normal()
    q = np.array([[aq, bq], [-np.conj(bq), np.conj(aq)]])
    m3 = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    return pi_F3(lam, q, m3)

def rand_sym():
    R = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    return R + R.T

mx = lambda X: np.abs(X).max()

# ---------------- W1: model relations at N_g = 3 ------------------------------
Ys = tuple(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)) for _ in range(4))
Msym = rand_sym()
D0 = Phi(1.0, 1.0, Ys, Msym)
ok = (mx(Jact(D0) - D0) < 1e-10 and mx(D0 - D0.conj().T) < 1e-10
      and mx(D0 @ gamma + gamma @ D0) < 1e-10)
Mns = Msym + np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 0]])       # break symmetry
bad = mx(Jact(Phi(1.0, 1.0, Ys, Mns)) - Phi(1.0, 1.0, Ys, Mns)) > 1e-3
ok1 = True
for _ in range(3):
    Pa, Pb = rand_alg(), rand_alg()
    Pbo = U_J @ Pb.T @ U_J
    ok1 &= mx((D0 @ Pa - Pa @ D0) @ Pbo - Pbo @ (D0 @ Pa - Pa @ D0)) < 1e-9
check("W1 N_g=3 model: KO-6 signs, {D,gamma}=0, first order; J-reality iff M = M^T",
      ok and bad and ok1)

# ---------------- W2: exact potential coefficients ----------------------------
def traces(Ys, M):
    Yu, Yd, Ynu, Ye = Ys
    U, Dq, N, Eq = (X.conj().T @ X for X in (Yu, Yd, Ynu, Ye))
    MM = M @ M.conj().T
    a = np.real(np.trace(3 * U + N + 3 * Dq + Eq))
    b = np.real(np.trace(3 * U @ U + N @ N + 3 * Dq @ Dq + Eq @ Eq))
    c = np.real(np.trace(MM))
    d = np.real(np.trace(MM @ MM))
    e = np.real(np.trace(N @ MM))
    bnu = np.real(np.trace(N @ N))
    return a, b, c, d, e, bnu

def coeffs(Ys, M):
    T2 = lambda v, w: np.real(np.trace(np.linalg.matrix_power(Phi(v, w, Ys, M), 2)))
    T4 = lambda v, w: np.real(np.trace(np.linalg.matrix_power(Phi(v, w, Ys, M), 4)))
    av, aw = T2(1, 0), T2(0, 1)
    A, B = T4(1, 0), T4(0, 1)
    C = (T4(1, 1) - A - B) / 2.0
    consistent = (abs(T4(2, 1) - (16 * A + B + 8 * C)) < 1e-6 * max(1, abs(A))
                  and abs(T4(1, 1) - T4(1, -1)) < 1e-8 * max(1, abs(A)))
    return av, aw, A, B, C, consistent

a, b, c, d, e, bnu = traces(Ys, Msym)
av, aw, A, B, C, cons = coeffs(Ys, Msym)
check("W2 a_v=4a, a_w=2c, A=4b, B=2d, C=4e; polynomial purely even and closed",
      cons and abs(av - 4 * a) < 1e-8 * a and abs(aw - 2 * c) < 1e-8 * c
      and abs(A - 4 * b) < 1e-6 * b and abs(B - 2 * d) < 1e-6 * d
      and abs(C - 4 * e) < 1e-6 * max(1, e))

# ---------------- W3: Cauchy-Schwarz defect lemma -----------------------------
defect = lambda Ys, M: (lambda t: t[5] * t[3] - t[4] ** 2)(traces(Ys, M))
Ys1 = tuple(np.array([[rng.normal() + 1j * rng.normal()]]) for _ in range(4))
M1 = np.array([[rng.normal() + 1j * rng.normal()]]); M1 = M1 + M1.T
ok_1g = True                                   # N_g = 1: saturation, always
for _ in range(5):
    Ys1 = tuple(np.array([[rng.normal() + 1j * rng.normal()]]) for _ in range(4))
    M1 = np.array([[rng.normal() + 1j * rng.normal()]]); M1 = M1 + M1.T
    ok_1g &= abs(defect(Ys1, M1)) < 1e-9 * max(1.0, traces(Ys1, M1)[3])
# aligned N_g=3: choose Ynu with Ynu*Ynu proportional to MM*
w_, V = np.linalg.eigh(Msym @ Msym.conj().T)
Ynu_al = V @ np.diag(np.sqrt(np.clip(w_, 0, None))) @ V.conj().T
Ys_al = (Ys[0], Ys[1], Ynu_al, Ys[3])
ok_al = abs(defect(Ys_al, Msym)) < 1e-8 * traces(Ys_al, Msym)[3]
ok_3g = all(defect(tuple(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
                          for _ in range(4)), rand_sym()) > 1e-6 for _ in range(5))
check("W3 defect b_nu*d - e^2: = 0 at N_g=1 and at alignment; > 0 generically at N_g=3",
      ok_1g and ok_al and ok_3g)

# ---------------- W4: activation criterion ------------------------------------
def minimize(alpha, beta, A, B, C):
    """global min of -alpha x - beta y + A x^2 + B y^2 + 2 C x y on x,y >= 0"""
    cands = [(alpha / (2 * A), 0.0), (0.0, beta / (2 * B))]
    det = A * B - C * C
    if det > 0:
        x0 = (alpha * B - beta * C) / (2 * det)
        y0 = (beta * A - alpha * C) / (2 * det)
        if x0 > 0 and y0 > 0:
            cands.append((x0, y0))
    Vf = lambda x, y: -alpha * x - beta * y + A * x * x + B * y * y + 2 * C * x * y
    xs, ys = min(cands, key=lambda p: Vf(*p))
    return xs, ys, Vf(xs, ys)

def phase(Ys, M, kappa=1.0, lam=1.0):
    a, b, c, d, e, _ = traces(Ys, M)
    alpha, beta = kappa * 4 * a, kappa * 2 * c
    A, B, C = lam * 4 * b, lam * 2 * d, lam * 4 * e
    x, y, V = minimize(alpha, beta, A, B, C)
    return x, y, V, (b * c > 2 * a * e)

ok4 = True
conv4 = True
for _ in range(30):
    Ysr = tuple(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)) for _ in range(4))
    Mr = rand_sym()
    a4, b4, c4, d4, e4, _ = traces(Ysr, Mr)
    conv4 &= (b4 * d4 > 2 * e4 * e4)
    x, ystar, V, pred = phase(Ysr, Mr)
    ok4 &= ((ystar > 1e-12) == pred)
check("W4 convex regime: w*>0  <=>  b c > 2 a e  (30 random draws vs direct"
      " minimization; all draws verified to satisfy bd > 2e^2)", ok4 and conv4)

# ---------------- W5: benchmarks (PS matching Ynu = Yu) -----------------------
Yu = np.diag([1.1e-5, 7.3e-3, 1.0]).astype(complex)
Yd = np.diag([6.0e-4, 1.2e-2, 2.4e-2]).astype(complex)
Ye = np.diag([2.9e-6, 6.1e-4, 1.04e-2]).astype(complex)
Ysb = (Yu, Yd, Yu, Ye)                              # PS: Ynu = Yu at matching
TBM = np.array([[np.sqrt(2 / 3), 1 / np.sqrt(3), 0],
                [-1 / np.sqrt(6), 1 / np.sqrt(3), -1 / np.sqrt(2)],
                [-1 / np.sqrt(6), 1 / np.sqrt(3), 1 / np.sqrt(2)]])
def normed(M):
    return M / np.sqrt(np.real(np.trace(M @ M.conj().T)))
def rho(M):
    MM = M @ M.conj().T
    return np.real(MM[2, 2] / np.trace(MM))
bench = {
    "rank-one, top-aligned (N_g=1 image)": normed(np.outer([0, 0, 1.0], [0, 0, 1.0])).astype(complex),
    "degenerate": normed(np.eye(3)).astype(complex),
    "anarchic (seeded)": normed(rand_sym()),
    "TBM, mild hierarchy (0.3,0.5,0.81)": normed(TBM @ np.diag([0.3, 0.5, 0.81]) @ TBM.T).astype(complex),
    "TBM, strong hierarchy (0.05,0.2,0.98)": normed(TBM @ np.diag([0.05, 0.2, 0.98]) @ TBM.T).astype(complex),
}
print("\n   benchmark                                  rho      phase        v*^2      w*^2")
results = {}
for nm, M in bench.items():
    x, ystar, V, pred = phase(Ysb, M)
    results[nm] = (rho(M), ystar, pred)
    print(f"   {nm:41s}  {rho(M):5.3f}   {'ACTIVATED' if ystar > 1e-12 else 'expelled ':9s}"
          f"   {x:8.4f}  {ystar:8.4f}")
check("W5a rank-one top-aligned M (rho = 1): sigma expelled -- the N_g=1 artifact",
      results["rank-one, top-aligned (N_g=1 image)"][1] < 1e-12)
check("W5b every benchmark phase matches the exact criterion bc > 2ae; the"
      " rho <= 1/2 benchmarks (degenerate, both TBM) are all activated",
      all((ys > 1e-12) == pr for _, ys, pr in results.values())
      and all(results[k][1] > 1e-12 for k in bench
              if "TBM" in k or "degenerate" in k))
# numerical phase boundary
lo, hi = 0.0, 1.0
Mdem, Mal = normed(np.eye(3)).astype(complex), bench["rank-one, top-aligned (N_g=1 image)"]
for _ in range(50):
    t = 0.5 * (lo + hi)
    Mt = normed((1 - t) * Mdem + t * Mal)
    if phase(Ysb, Mt)[1] > 1e-12:
        lo = t
    else:
        hi = t
rho_c = rho(normed((1 - 0.5 * (lo + hi)) * Mdem + 0.5 * (lo + hi) * Mal))
check("W5c numerical phase boundary at rho_c = 1/2 (hierarchical limit)",
      abs(rho_c - 0.5) < 0.01)
mu = np.linspace(0.01, 1, 200)
rho_tbm_max = max(( (m1**2)/6 + (m2**2)/3 + (m3**2)/2 ) / (m1**2 + m2**2 + m3**2)
                  for m1 in (0.001, 0.1, 0.3) for m2 in (0.01, 0.3, 0.6) for m3 in (0.7, 1.0))
check("W5d TBM structure bounds rho <= 1/2 identically (row-3 moduli 1/6,1/3,1/2)",
      rho_tbm_max <= 0.5 + 1e-12)

# ---------------- W6: referee counterexample (non-convex regime) --------------
# (a,b,c,d,e) = (1, 1, 2, 44/25, 6/5) from Ynu = diag(1,0,0), other Yukawas 0,
# M = diag(sqrt(6/5), sqrt(2/5), sqrt(2/5)): bc = 2 < 2ae = 12/5, so the bare
# criterion predicts expulsion -- yet bd - 2e^2 = -28/25 < 0 (interior saddle)
# and the Majorana axis V_M = -c^2/2d = -25/22 < V_H = -a^2/b = -1: the global
# minimum has w*^2 = 25/44 > 0. The convexity hypothesis is NOT decorative.
Ys_ce = (np.zeros((3, 3), complex), np.zeros((3, 3), complex),
         np.diag([1.0, 0, 0]).astype(complex), np.zeros((3, 3), complex))
M_ce = np.diag([np.sqrt(6 / 5), np.sqrt(2 / 5), np.sqrt(2 / 5)]).astype(complex)
a6, b6, c6, d6, e6, _ = traces(Ys_ce, M_ce)
x6, y6, V6, pred6 = phase(Ys_ce, M_ce)
check("W6 non-convex counterexample: (a,b,c,d,e) = (1,1,2,44/25,6/5) has"
      " bc < 2ae yet w*^2 = 25/44 > 0 (V_M = -25/22 < V_H = -1): the bare"
      " iff-criterion FAILS outside the convex regime -- convexity bd > 2e^2"
      " is a necessary hypothesis of W4",
      abs(a6 - 1) < 1e-12 and abs(b6 - 1) < 1e-12 and abs(c6 - 2) < 1e-12
      and abs(d6 - 44 / 25) < 1e-12 and abs(e6 - 6 / 5) < 1e-12
      and (b6 * d6 - 2 * e6 * e6) < 0 and not pred6
      and abs(y6 - 25 / 44) < 1e-9 and abs(V6 + 25 / 22) < 1e-9)

# ---------------- W7: complete classification + matched-case convexity --------
def w_positive_classified(a, b, c, d, e):
    """corrected necessary-and-sufficient criterion (generic coefficients):
    convex regime bd > 2e^2:      w* > 0 iff b c   > 2 a e
    non-convex regime bd < 2e^2:  w* > 0 iff b c^2 > 2 a^2 d  (axis race)"""
    if b * d - 2 * e * e > 0:
        return b * c > 2 * a * e
    return b * c * c > 2 * a * a * d

ok7 = True
nonconvex_seen = 0
rng7 = np.random.default_rng(3230)
for _ in range(4000):
    a7, b7, c7, d7, e7 = rng7.uniform(0.05, 3.0, size=5)
    if e7 * e7 > b7 * d7:          # outside the trace-realizable cone
        continue
    if b7 * d7 - 2 * e7 * e7 < 0:
        nonconvex_seen += 1
    x7, y7, _ = minimize(4 * a7, 2 * c7, 4 * b7, 2 * d7, 4 * e7)
    ok7 &= ((y7 > 1e-12) == w_positive_classified(a7, b7, c7, d7, e7))
ok_matched = True
for _ in range(500):
    Yu7 = rng7.normal(size=(3, 3)) + 1j * rng7.normal(size=(3, 3))
    Yd7 = rng7.normal(size=(3, 3)) + 1j * rng7.normal(size=(3, 3))
    Ye7 = rng7.normal(size=(3, 3)) + 1j * rng7.normal(size=(3, 3))
    R7 = rng7.normal(size=(3, 3)) + 1j * rng7.normal(size=(3, 3))
    a7, b7, c7, d7, e7, bnu7 = traces((Yu7, Yd7, Yu7, Ye7), R7 + R7.T)
    ok_matched &= (b7 >= 4 * bnu7 - 1e-9) and (e7 * e7 <= bnu7 * d7 + 1e-9) \
        and (b7 * d7 >= 4 * e7 * e7 - 1e-9)
check(f"W7 complete classification (convex: bc > 2ae; non-convex: bc^2 >"
      f" 2a^2 d) matches direct minimization on 4000 draws incl."
      f" {nonconvex_seen} non-convex; PS matching (Ynu = Yu) forces"
      " b >= 4Tr(N^2) and Cauchy-Schwarz e^2 <= Tr(N^2) d, hence bd >= 4e^2:"
      " convexity is automatic in the matched case and W4/W5 are unaffected",
      ok7 and ok_matched and nonconvex_seen > 100)

# ---------------- W8: exact-rational layer (referee round 2) ------------------
# The counterexample and the two-regime classification, redone entirely in
# exact rational arithmetic (fractions.Fraction): no floating point.
from fractions import Fraction as Frc


def exact_min(a_, b_, c_, d_, e_):
    """Exact KKT minimization of V = -4a x - 2c y + 4b x^2 + 2d y^2 + 8e xy
    over x, y >= 0 (kappa = lam = 1). Returns (V*, y*)."""
    alpha, beta = 4 * a_, 2 * c_
    A_, B_, C_ = 4 * b_, 2 * d_, 4 * e_
    cands = [(alpha / (2 * A_), Frc(0)), (Frc(0), beta / (2 * B_))]
    det_ = A_ * B_ - C_ * C_
    if det_ > 0:
        x0 = (alpha * B_ - beta * C_) / (2 * det_)
        y0 = (beta * A_ - alpha * C_) / (2 * det_)
        if x0 > 0 and y0 > 0:
            cands.append((x0, y0))
    Vf = lambda x_, y_: (-alpha * x_ - beta * y_ + A_ * x_ * x_
                         + B_ * y_ * y_ + 2 * C_ * x_ * y_)
    best = min(cands, key=lambda p: Vf(*p))
    return Vf(*best), best[1]


aE, bE, cE, dE, eE = Frc(1), Frc(1), Frc(2), Frc(44, 25), Frc(6, 5)
VE, yE = exact_min(aE, bE, cE, dE, eE)
ce_exact = (bE * cE < 2 * aE * eE                    # bare criterion: expel
            and bE * dE - 2 * eE * eE == Frc(-28, 25)  # non-convex
            and VE == Frc(-25, 22) and yE == Frc(25, 44)
            and bE * cE * cE > 2 * aE * aE * dE)     # non-convex criterion
grid_ok = True
tested = 0
nonconvex_hit = 0
vals = [Frc(1, 2), Frc(1), Frc(3, 2), Frc(2)]
evals = [Frc(1, 4), Frc(1, 2), Frc(1), Frc(3, 2)]
for a8 in vals:
    for b8 in vals:
        for c8 in vals:
            for d8 in vals:
                for e8 in evals:
                    if e8 * e8 > b8 * d8:
                        continue
                    tested += 1
                    V8, y8 = exact_min(a8, b8, c8, d8, e8)
                    if b8 * d8 - 2 * e8 * e8 > 0:
                        pred = b8 * c8 > 2 * a8 * e8
                    else:
                        nonconvex_hit += 1
                        pred = b8 * c8 * c8 > 2 * a8 * a8 * d8
                    # boundary cases (equalities) are measure-zero ties:
                    if (b8 * d8 - 2 * e8 * e8 != 0
                            and b8 * c8 != 2 * a8 * e8
                            and b8 * c8 * c8 != 2 * a8 * a8 * d8):
                        grid_ok &= ((y8 > 0) == pred)
check(f"W8 EXACT layer: counterexample recomputed in pure rational"
      f" arithmetic (V* = -25/22, w*^2 = 25/44, bd - 2e^2 = -28/25,"
      f" bc < 2ae yet bc^2 > 2a^2 d); two-regime classification verified"
      f" exactly on {tested} rational grid points"
      f" ({nonconvex_hit} non-convex), zero floating point",
      ce_exact and grid_ok and tested > 700 and nonconvex_hit > 50)

npass = sum(checks)
print(f"\nSC323 audit: {npass}/{len(checks)}")
print("Verdict: on the (H, sigma) slice of the product triple, the spectral")
print("action ACTIVATES the Majorana channel at N_g = 3, in the convex")
print("regime bd > 2e^2 (automatic under PS matching), whenever bc > 2ae --")
print("in the PS-matched hierarchical limit, whenever the Majorana matrix puts")
print("less than half its weight on the top-aligned flavour direction. One")
print("generation forces rho = 1 (expelled): the Sec. 8 Delta = 0 minimum is an")
print("alignment artifact. TBM structure gives rho <= 1/2 identically, with")
print("equality only at infinite hierarchy: the programme's own flavour sector")
print("lands in the activated phase.")
