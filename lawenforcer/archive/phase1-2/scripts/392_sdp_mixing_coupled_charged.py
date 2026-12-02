"""
Gate 392 -- A6 mixing-certificate ladder, step 1 EXECUTED AND ADJUDICATED
(2026-07-31): the d/e charged-sector coupling does NOT close the
maximality corner -- the corner is exhibited exactly, and the ladder is
re-scoped at the model-declaration level.

WHAT WAS BUILT.  Gate 391's mixing POP carried only the UP-sector
charged bands; this gate coupled in gate-390's full d/e system:
  (i)  the trace inversion AX = (9T_d - T_e)/8 in the c1 band,
       BU = (T_e - T_d)/8 in the c2 band (A = |r_h|^2, B = |r_f|^2,
       X = q + 2p, U = s + 2r);
  (ii) the alpha/beta determinant system alpha = A^{3/2}|py| in the al
       band, beta = B^{3/2}|rv| in the be band (gate 390 T3),
via an EXACT elimination of the spurion moduli: for X, p, y >= 0,
  exists A with A X in [c1_lo, c1_hi] and A^{3/2} p|y| in [al_lo, al_hi]
     <=>  c1_lo^3 (py)^2 <= al_hi^2 X^3   (D1)
      and al_lo^2 X^3 <= c1_hi^3 (py)^2   (D2),
two degree-4 polynomials once X = y^2 + 2p is a variable (same for B ->
E1/E2c).  The coupling is verified exact in both directions (I1).

THE ADJUDICATION (the actual result of this gate).

  1. THE beta-FLOOR IS EMPTY AT EVERY BUDGET (B0).  At M3 the lepton
     determinant EXCEEDS the down determinant (De > Dd centrally), so
     be_lo = max(0, (Dd_lo - De_hi)/28) = 0 for ALL C -- the E3-side
     pinning that would forbid r -> 0 does not exist in the trace+det
     d/e system.

  2. THE MAXIMALITY CORNER SURVIVES THE COUPLING (F1/F2/F3).  An
     explicit interior point of the FULLY COUPLED constraint set at
     C = 9 is exhibited (frozen below to machine precision, >= 1e-3 dex
     inside every band edge) with

        s = sin^2(2 theta_23) = 0.999999968 :

     the nu 2-3 block goes pseudo-Dirac (E2 = k1 p ~ 5.0e-4 eV,
     E3 = 9 k1 r ~ 4.7e-4 eV, both tiny), the atmospheric scale is
     carried entirely by the off-diagonal (2 o^2, o ~ 0.077 eV), and
     the solar splitting by 4 o^2 (E2+E3)^2.  Since the feasible set
     only grows with C, the point works at every budget >= 9.

  3. CONSEQUENCE -- LADDER STEPS 2-4 ARE MOOT ON THIS DECLARED MODEL
     (B1).  The true maximum of the declared POP is >= 0.999999968 >
     0.9787 = 4 * 0.573 * 0.427, so NO upper-bound certificate (any
     Lasserre order, any solver precision, rational SOS included) can
     exclude the observed sin^2 theta_23 = 0.573.  This is a
     STRUCTURAL fact about the declared constraint set, not relaxation
     looseness -- the G361 lesson at the next level.

  4. THE ENABLING FREEDOM IS THE k2|vy| DIRAC CHANNEL OF THE o-CEILING
     (B2/B3).  At the corner, o exceeds the sqrt(pr)-channel ceiling
     3 k1 sqrt(pr) by a factor ~160: the corner lives ENTIRELY in the
     declared k2|vy| term.  A complete deterministic family sweep of
     the RESTRICTED counterfactual (o <= 3 k1 sqrt(pr) only, i.e.
     o^2 <= E2 E3) finds NO surviving configuration with s >= 0.9787:
     the up-det band pins the cancellation structure v ~ 9y, the trace
     band then pins |y|, the atmospheric floor pins p, and D1 -- the
     d/e coupling built here -- is violated by a certified margin on
     every candidate.  So the coupling DOES bite, exactly through
     G369's mechanism, once o is confined to its seesaw sqrt-channel.

RE-SCOPE (recorded).  The decisive branch-retiring certificate must
pin (E2, E3, o) to the ACTUAL pencil-seesaw entries -- the M_R-texture
map that generates the k2 channel also correlates it with the diagonal
entries, which the declared triangle-inequality ceiling discards.
Formulating that o-equality (and only then re-running the SDP ladder)
is the real next rung.  Relaxation safety of everything retained here
is unchanged: D1/D2/E1/E2c are exact projections; all remaining
simplifications only enlarge the feasible set.

Dependencies: numpy + scipy only (the SDP solve is provably moot, so
the cvxpy dependency is NOT exercised by this gate).
"""
import math
import sys

import numpy as np

np.seterr(all="ignore")
checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

print("=" * 78)
print("Gate 392: d/e-coupled mixing POP -- structural adjudication")
print("=" * 78)

# ---- charged targets at M3 (identical RGE run to gates 361/390/391) ---------
M3, MU0 = 5.61e9, 172.69
V_EW = 246.21965
LOOP = 16.0 * math.pi ** 2
SIG_M = 0.03
G_LOW = np.array([0.4632, 0.6478, 1.1666])
B_GAUGE = np.array([41.0 / 10.0, -19.0 / 6.0, -7.0])

def run_up():
    yu = np.array([7.3e-6, 3.60e-3, 0.936]); yd = np.array([1.60e-5, 3.20e-4, 1.60e-2])
    ye = np.array([2.94e-6, 6.07e-4, 1.02e-2])
    def g(t): return 1 / np.sqrt(1 / G_LOW ** 2 - B_GAUGE * (t - math.log(MU0)) / (8 * math.pi ** 2))
    def bb(Y, t):
        u, d, e = Y; g1, g2, g3 = g(t)
        T = float(3 * np.sum(u ** 2) + 3 * np.sum(d ** 2) + np.sum(e ** 2))
        return (((1.5 * (u ** 2 - d ** 2) + T - (17 / 20 * g1 ** 2 + 9 / 4 * g2 ** 2 + 8 * g3 ** 2)) * u) / LOOP,
                ((1.5 * (d ** 2 - u ** 2) + T - (1 / 4 * g1 ** 2 + 9 / 4 * g2 ** 2 + 8 * g3 ** 2)) * d) / LOOP,
                ((1.5 * e ** 2 + T - (9 / 4 * g1 ** 2 + 9 / 4 * g2 ** 2)) * e) / LOOP)
    Y = (yu, yd, ye); t = math.log(MU0); h = (math.log(M3) - t) / 3000
    for _ in range(3000):
        k1 = bb(Y, t); k2 = bb(tuple(a + h / 2 * c for a, c in zip(Y, k1)), t + h / 2)
        k3 = bb(tuple(a + h / 2 * c for a, c in zip(Y, k2)), t + h / 2)
        k4 = bb(tuple(a + h * c for a, c in zip(Y, k3)), t + h)
        Y = tuple(w + h * (a + 2 * c + 2 * d + e) / 6 for w, a, c, d, e in zip(Y, k1, k2, k3, k4)); t += h
    return [np.array(w) for w in Y]

TU, TD, TE = run_up()
print(f"\n    targets at M3: up {TU}\n                   dn {TD}\n                   e  {TE}")
TU_391 = np.array([4.04579937e-06, 1.99519098e-03, 5.63858009e-01])
check("R1 regression: recomputed up targets match gate 391's hardcoded "
      "values to <1e-6 relative", float(np.max(np.abs(TU / TU_391 - 1))) < 1e-6)

# ---- certified bands at budget C (gate 390's propagation + T3) --------------
def bands(C):
    tol = math.sqrt(C) * SIG_M
    lo = lambda t: t * 10.0 ** (-tol); hi = lambda t: t * 10.0 ** (+tol)
    Tband = {}
    for k, tg in (("u", TU), ("d", TD), ("e", TE)):
        Tband[k] = (float(sum(lo(t) ** 2 for t in tg)),
                    float(sum(hi(t) ** 2 for t in tg)))
    dtol = math.sqrt(3 * C) * SIG_M
    Dband = {}
    for k, tg in (("u", TU), ("d", TD), ("e", TE)):
        P = float(np.prod(tg))
        Dband[k] = (P * 10.0 ** (-dtol), P * 10.0 ** (+dtol))
    c3 = Tband["u"]
    c1 = (max(0.0, (9 * Tband["d"][0] - Tband["e"][1]) / 8.0),
          (9 * Tband["d"][1] - Tband["e"][0]) / 8.0)
    c2 = (max(0.0, (Tband["e"][0] - Tband["d"][1]) / 8.0),
          (Tband["e"][1] - Tband["d"][0]) / 8.0)
    Dd, De = Dband["d"], Dband["e"]
    al = (max(0.0, (27 * Dd[0] - De[1]) / 28.0), (27 * Dd[1] + De[1]) / 28.0)
    be = (max(0.0, (Dd[0] - De[1]) / 28.0), (Dd[1] + De[1]) / 28.0)
    q4 = (float(sum(lo(t) ** 4 for t in TU)), float(sum(hi(t) ** 4 for t in TU)))
    return dict(c1=c1, c2=c2, c3=c3, Db=Dband, al=al, be=be, q4=q4, T=Tband)

for C in (9.0, 25.0, 49.0, 100.0):
    bd_ = bands(C)
    print(f"    C = {C:5.0f}: AX [{bd_['c1'][0]:.3e},{bd_['c1'][1]:.3e}]  "
          f"BU [{bd_['c2'][0]:.3e},{bd_['c2'][1]:.3e}]  "
          f"al [{bd_['al'][0]:.3e},{bd_['al'][1]:.3e}]  "
          f"be [{bd_['be'][0]:.3e},{bd_['be'][1]:.3e}]")

# ---- B0: the beta-floor is empty at every budget ----------------------------
print("\n--- B0: the beta-floor (E3-side pinning) is empty ---")
Dd_c, De_c = float(np.prod(TD)), float(np.prod(TE))
print("    central dets at M3: Dd = %.4e  <  De = %.4e (ratio %.3f)"
      % (Dd_c, De_c, De_c / Dd_c))
check("B0 at M3 the lepton det EXCEEDS the down det (De/Dd = %.3f > 1), "
      "hence be_lo = max(0,(Dd_lo - De_hi)/28) = 0 for EVERY budget C: the "
      "trace+det d/e system contains NO floor on |rv| (no E3-side pinning); "
      "al_lo > 0 up to at least C = 100 (D2 floor exists)"
      % (De_c / Dd_c),
      De_c > Dd_c and all(bands(C)["be"][0] == 0.0 for C in (1., 9., 25., 49., 100.))
      and all(bands(C)["al"][0] > 0 for C in (9., 25., 49., 100.)))

# ---- weld / nu-sector data (identical to gate 391) --------------------------
M_KK = 5.61e9
K_GEV = V_EW ** 2 / 2.0
k1_lo = K_GEV / (3.95 * M_KK) * 1e9                      # eV
k1_hi = K_GEV / (0.43 * M_KK) * 1e9
ATM_LO, ATM_HI = (0.040 ** 2) * 2 * 0.5, (0.060 ** 2) * 2 * 2.0
SOL = 7.42e-5
SOL2_LO, SOL2_HI = (0.5 * SOL) ** 2, (2.0 * SOL) ** 2
S2_OBS = 4 * 0.573 * (1 - 0.573)                        # 0.9787 threshold

# ---- I1: exactness of the A/B elimination -----------------------------------
print("\n--- I1: exactness of the A/B elimination ---")
rng = np.random.default_rng(392)
bd9 = bands(9.0)
c1lo, c1hi = bd9["c1"]; allo, alhi = bd9["al"]
nec = suf = 0; ok_nec = ok_suf = True; draws = 0
while (nec < 300 or suf < 300) and draws < 2_000_000:
    draws += 1
    X = 10.0 ** rng.uniform(-8, 0)
    py = 10.0 ** rng.uniform(-14, -2)
    Alo_t, Ahi_t = c1lo / X, c1hi / X
    Alo_a = (allo / py) ** (2.0 / 3.0); Ahi_a = (alhi / py) ** (2.0 / 3.0)
    inter = max(Alo_t, Alo_a) <= min(Ahi_t, Ahi_a)
    d12 = (c1lo ** 3 * py ** 2 <= alhi ** 2 * X ** 3 * (1 + 1e-12) and
           allo ** 2 * X ** 3 <= c1hi ** 3 * py ** 2 * (1 + 1e-12))
    if inter and nec < 300:
        nec += 1; ok_nec &= d12
    if d12 and suf < 300:
        suf += 1; ok_suf &= inter
check("I1 elimination exact in BOTH directions (300 draws each, %d total): "
      "exists-A <=> D1 and D2 -- the d/e coupling added here is the exact "
      "projection of the spurion constraints, not a relaxation" % draws,
      ok_nec and ok_suf and nec == 300 and suf == 300)

# ---- the frozen maximality-corner point (found 2026-07-31, then polished
#      to sit >= 1e-3 dex INSIDE every band edge; deterministic) --------------
Z_STAR = (8.73385458778840339e-08,     # p
          9.17160687477034423e-09,     # r
          -0.09542623273390469,        # y
          0.45836960370825958,         # v
          7.67110648006334023e-02,     # o   [eV]
          5.68716606321264680e+03,     # k1  [eV]
          5.20313681086506331e+04)     # k2  [eV]

def cons_eval(z, bd, restrict_h=False):
    """All declared constraints of the coupled POP, physical units."""
    p, r, y, v, o, k1, k2 = z
    X = y * y + 2 * p; U = v * v + 2 * r
    E2, E3 = k1 * p, 9 * k1 * r
    g = math.sqrt(max(p * r, 0.0)); h = abs(v * y)
    ceil = 3 * (k1 * g + (0.0 if restrict_h else k2 * h))
    out = {
        "trace": (X + U, bd["T"]["u"][0], bd["T"]["u"][1]),
        "updet": (abs(p * y + r * v), bd["Db"]["u"][0], bd["Db"]["u"][1]),
        "quart": ((p + r) ** 2 + (p + v * v) ** 2 + (r + y * y) ** 2
                  + 2 * (p * v * v + r * y * y + p * r),
                  bd["q4"][0], bd["q4"][1]),
        "atm":   (E2 ** 2 + E3 ** 2 + 2 * o * o, ATM_LO, ATM_HI),
        "solar": ((E2 + E3) ** 2 * ((E3 - E2) ** 2 + 4 * o * o),
                  SOL2_LO, SOL2_HI),
        "D1": (bd["c1"][0] ** 3 * (p * y) ** 2, 0.0,
               bd["al"][1] ** 2 * X ** 3),
        "off": (o, 0.0, ceil),
        "k1": (k1, k1_lo, k1_hi),
        "k2": (k2, k1 / 9.19, 9.17 * k1),
        "pbox": (p, 0.0, 1e-3), "rbox": (r, 0.0, 1e-3),
        "obox": (o, 0.0, 1.0),
        "ybox": (abs(y), 0.0, 1.0), "vbox": (abs(v), 0.0, 1.0),
    }
    if bd["al"][0] > 0:
        out["D2"] = (bd["al"][0] ** 2 * X ** 3, 0.0,
                     bd["c1"][1] ** 3 * (p * y) ** 2)
    if bd["be"][0] > 0:
        out["E1"] = (bd["be"][0] ** 2 * U ** 3, 0.0,
                     bd["c2"][1] ** 3 * (r * v) ** 2)
    if bd["c2"][0] > 0:
        out["E2c"] = (bd["c2"][0] ** 3 * (r * v) ** 2, 0.0,
                      bd["be"][1] ** 2 * U ** 3)
    gap2 = (E3 - E2) ** 2
    s = 4 * o * o / (gap2 + 4 * o * o) if (gap2 + 4 * o * o) > 0 else 0.0
    return out, s

def max_viol(z, bd, restrict_h=False):
    cons, s = cons_eval(z, bd, restrict_h)
    m, worst = 0.0, ""
    for k, (val, lo_, hi_) in cons.items():
        d = 0.0
        if val < lo_: d = math.log10((lo_ + 1e-300) / max(val, 1e-300))
        elif val > hi_: d = math.log10(max(val, 1e-300) / (hi_ + 1e-300))
        if d > m: m, worst = d, k
    return m, s, worst

# ---- F1: the corner point is feasible in the FULLY COUPLED system -----------
print("\n--- F1: the maximality corner survives the d/e coupling ---")
mv9, s_star, _ = max_viol(Z_STAR, bd9)
cons9, _ = cons_eval(Z_STAR, bd9)
print("    frozen point: max violation at C = 9: %.3e dex; "
      "s = sin^2(2 th23) = %.9f" % (mv9, s_star))
p_, r_, y_, v_, o_, k1_, k2_ = Z_STAR
print("    mechanism: E2 = k1 p = %.3e eV, E3 = 9 k1 r = %.3e eV "
      "(pseudo-Dirac), o = %.3e eV carries atm (2o^2 = %.3e in "
      "[%.1e, %.1e])" % (k1_ * p_, 9 * k1_ * r_, o_, 2 * o_ ** 2,
                         ATM_LO, ATM_HI))
check("F1 an explicit interior point of the fully d/e-coupled POP at "
      "C = 9 attains s = %.9f (max band violation %.1e dex; every "
      "constraint >= 1e-3 dex inside its edge)" % (s_star, mv9),
      mv9 == 0.0 and s_star > 0.99999)

# margins strictly positive on every edge
margins_ok = True
for k, (val, lo_, hi_) in cons9.items():
    if lo_ > 0 and val > 0:
        margins_ok &= math.log10(val / lo_) >= 0.9e-3
    if val > 0:
        margins_ok &= math.log10(hi_ / val) >= 0.9e-3
check("F2 interior robustness: the point sits >= ~1e-3 dex inside EVERY "
      "band edge (no edge-riding float artefact)", margins_ok)

mono_ok = all(max_viol(Z_STAR, bands(C))[0] == 0.0 for C in (25., 49., 100.))
check("F3 monotonicity: the same point is feasible at C = 25, 49, 100 "
      "(bands only widen), so the corner exists at every budget >= 9",
      mono_ok)

# ---- F4: consistency against the POLYNOMIAL system the SDP would relax ------
print("\n--- F4: the scaled polynomial POP evaluates consistently ---")
UP, UR = 1e-6, 1e-6
UK = 1e4
UE = UO = 1e-2
UG, UH = 1e-6, 1.0
cE = UK * UP / UE

VARS = "p r y v o k1 k2 g h E2 E3 s X U".split()
NV = len(VARS)
IDX = {n: i for i, n in enumerate(VARS)}
def mono(**kw):
    a = [0] * NV
    for k, e in kw.items(): a[IDX[k]] = e
    return tuple(a)
def pmul(P1, P2):
    out = {}
    for m1, c1_ in P1.items():
        for m2, c2_ in P2.items():
            m = tuple(a + b for a, b in zip(m1, m2))
            out[m] = out.get(m, 0.0) + c1_ * c2_
    return out
def pvar(n): return {mono(**{n: 1}): 1.0}
def pconst(c): return {mono(): float(c)}
def padd(*Ps):
    out = {}
    for P in Ps:
        for m, c in P.items(): out[m] = out.get(m, 0.0) + c
    return out
def pscale(P, k): return {m: c * k for m, c in P.items()}

P_, R_, Y_, V_ = pvar("p"), pvar("r"), pvar("y"), pvar("v")
O_, K1_, K2_ = pvar("o"), pvar("k1"), pvar("k2")
G_, H_, E2_, E3_, S_ = pvar("g"), pvar("h"), pvar("E2"), pvar("E3"), pvar("s")
X_, Uv_ = pvar("X"), pvar("U")

def build_pop(C):
    bd = bands(C)
    T_lo, T_hi = bd["T"]["u"]
    Du_lo, Du_hi = bd["Db"]["u"]; Du = float(np.prod(TU))
    Q4_lo, Q4_hi = bd["q4"]
    c1_, c2_ = bd["c1"], bd["c2"]
    al_, be_ = bd["al"], bd["be"]
    INEQS, EQS = [], []
    def band(P, lo_, hi_):
        INEQS.append(padd(P, pconst(-lo_)))
        INEQS.append(padd(pconst(hi_), pscale(P, -1.0)))
    u1 = padd(pmul(Y_, Y_), pmul(V_, V_), pscale(padd(P_, R_), 2 * UP))
    band(u1, T_lo, T_hi)
    detP = pscale(padd(pmul(P_, Y_), pmul(R_, V_)), UP / Du)
    band(pmul(detP, detP), (Du_lo / Du) ** 2, (Du_hi / Du) ** 2)
    y2, v2 = pmul(Y_, Y_), pmul(V_, V_)
    u3 = padd(pmul(padd(pscale(P_, UP), pscale(R_, UP)), padd(pscale(P_, UP), pscale(R_, UP))),
              pmul(padd(pscale(P_, UP), v2), padd(pscale(P_, UP), v2)),
              pmul(padd(pscale(R_, UP), y2), padd(pscale(R_, UP), y2)),
              pscale(pmul(pscale(P_, UP), v2), 2.0),
              pscale(pmul(pscale(R_, UP), y2), 2.0),
              pscale(pmul(pscale(P_, UP), pscale(R_, UP)), 2.0))
    band(u3, Q4_lo, Q4_hi)
    atm = padd(pscale(padd(pmul(E2_, E2_), pmul(E3_, E3_)), UE ** 2),
               pscale(pmul(O_, O_), 2 * UO ** 2))
    band(atm, ATM_LO, ATM_HI)
    sumE = padd(E2_, E3_); difE = padd(E3_, pscale(E2_, -1.0))
    sol = pmul(pscale(pmul(sumE, sumE), UE ** 2),
               padd(pscale(pmul(difE, difE), UE ** 2),
                    pscale(pmul(O_, O_), 4 * UO ** 2)))
    band(sol, SOL2_LO, SOL2_HI)
    for n, lo_, hi_ in (("p", 0.0, 1e3), ("r", 0.0, 1e3), ("o", 0.0, 1e2),
                        ("g", 0.0, 1e3), ("h", 0.0, 3.0), ("s", 0.0, 1.0),
                        ("k1", k1_lo / UK, k1_hi / UK),
                        ("X", 0.0, T_hi), ("U", 0.0, T_hi)):
        band(pvar(n), lo_, hi_)
    band(pvar("y"), -1.0, 1.0); band(pvar("v"), -1.0, 1.0)
    INEQS.append(padd(pscale(K2_, 9.19), pscale(K1_, -1.0)))
    INEQS.append(padd(pscale(K1_, 9.17), pscale(K2_, -1.0)))
    INEQS.append(padd(pscale(pmul(K1_, G_), 3 * UK * UG / UO),
                      pscale(pmul(K2_, H_), 3 * UK * UH / UO),
                      pscale(O_, -1.0)))
    band(padd(X_, Uv_), T_lo, T_hi)
    X3 = pmul(pmul(X_, X_), X_); U3 = pmul(pmul(Uv_, Uv_), Uv_)
    py2 = pmul(pmul(P_, Y_), pmul(P_, Y_))
    rv2 = pmul(pmul(R_, V_), pmul(R_, V_))
    K_D1 = (c1_[0] ** 3) * UP ** 2 / (al_[1] ** 2)
    INEQS.append(padd(X3, pscale(py2, -K_D1)))
    if al_[0] > 0:
        K_D2 = (c1_[1] ** 3) * UP ** 2 / (al_[0] ** 2)
        INEQS.append(padd(pscale(py2, K_D2), pscale(X3, -1.0)))
    if be_[0] > 0:
        K_E1 = (c2_[1] ** 3) * UR ** 2 / (be_[0] ** 2)
        INEQS.append(padd(pscale(rv2, K_E1), pscale(U3, -1.0)))
    if c2_[0] > 0:
        K_E2c = (c2_[0] ** 3) * UR ** 2 / (be_[1] ** 2)
        INEQS.append(padd(U3, pscale(rv2, -K_E2c)))
    EQS.append(padd(E2_, pscale(pmul(K1_, P_), -cE)))
    EQS.append(padd(E3_, pscale(pmul(K1_, R_), -9 * cE)))
    EQS.append(padd(pmul(G_, G_), pscale(pmul(P_, R_), -1.0)))
    EQS.append(padd(pmul(H_, H_), pscale(pmul(v2, y2), -1.0)))
    denom = padd(pscale(pmul(difE, difE), UE ** 2),
                 pscale(pmul(O_, O_), 4 * UO ** 2))
    EQS.append(padd(pmul(S_, denom), pscale(pmul(O_, O_), -4 * UO ** 2)))
    EQS.append(padd(X_, pscale(y2, -1.0), pscale(P_, -2 * UP)))
    EQS.append(padd(Uv_, pscale(v2, -1.0), pscale(R_, -2 * UR)))
    return INEQS, EQS

def peval(P, pt):
    tot = 0.0; big = 0.0
    for m, c in P.items():
        term = c
        for i, e in enumerate(m):
            if e: term *= pt[i] ** e
        tot += term; big = max(big, abs(term))
    return tot, big

INEQS9, EQS9 = build_pop(9.0)
# scaled point with derived variables
gap = 9 * k1_ * r_ - k1_ * p_
s_val = 4 * o_ ** 2 / (gap ** 2 + 4 * o_ ** 2)
PT = [0.0] * NV
PT[IDX["p"]] = p_ / UP; PT[IDX["r"]] = r_ / UR
PT[IDX["y"]] = y_; PT[IDX["v"]] = v_
PT[IDX["o"]] = o_ / UO
PT[IDX["k1"]] = k1_ / UK; PT[IDX["k2"]] = k2_ / UK
PT[IDX["g"]] = math.sqrt((p_ / UP) * (r_ / UR))
PT[IDX["h"]] = abs(v_ * y_)
PT[IDX["E2"]] = k1_ * p_ / UE; PT[IDX["E3"]] = 9 * k1_ * r_ / UE
PT[IDX["s"]] = s_val
PT[IDX["X"]] = y_ * y_ + 2 * p_; PT[IDX["U"]] = v_ * v_ + 2 * r_

worst_ineq, worst_eq = 0.0, 0.0
for P in INEQS9:
    val, big = peval(P, PT)
    worst_ineq = min(worst_ineq, val / max(big, 1e-300))
for P in EQS9:
    val, big = peval(P, PT)
    worst_eq = max(worst_eq, abs(val) / max(big, 1e-300))
print("    %d inequalities: worst normalised value %.2e (>= -1e-9 required)"
      % (len(INEQS9), worst_ineq))
print("    %d equalities:   worst normalised |value| %.2e (<= 1e-9 required)"
      % (len(EQS9), worst_eq))
check("F4 the frozen point (with derived g, h, E2, E3, s, X, U) satisfies "
      "the SCALED POLYNOMIAL system the SDP would relax: all %d "
      "inequalities >= -1e-9 and all %d equalities = 0 to 1e-9 "
      "(normalised) -- the exhibited maximum is a maximum of the actual "
      "POP, not of a mistranscription" % (len(INEQS9), len(EQS9)),
      worst_ineq >= -1e-9 and worst_eq <= 1e-9)

# ---- B1: adjudication -------------------------------------------------------
print("\n--- B1: adjudication of the SDP ladder ---")
print("    true max of the declared POP >= %.9f > %.4f = 4 s23 (1-s23) "
      "at the observed s23 = 0.573" % (s_star, S2_OBS))
check("B1 STRUCTURAL MOOTNESS: since the declared coupled POP contains a "
      "feasible point with s = %.9f > 0.9787, NO upper-bound certificate "
      "on this POP (any Lasserre order, any solver precision, rational "
      "SOS included) can exclude the observed sin^2 th23 = 0.573 -- "
      "ladder steps 2-4 are moot on the CURRENT declared model; the "
      "tightening must happen in the model declaration, not the "
      "relaxation" % s_star, s_star > S2_OBS)

# ---- B2: the enabling freedom is the k2|vy| Dirac channel -------------------
print("\n--- B2: channel decomposition of the off-diagonal ceiling ---")
chan_sqrt = 3 * k1_ * math.sqrt(p_ * r_)
chan_dirac = 3 * k2_ * abs(v_ * y_)
print("    at the corner: o = %.4e eV vs sqrt(pr)-channel ceiling "
      "3 k1 sqrt(pr) = %.4e eV (o exceeds it %.0fx); k2|vy| channel "
      "= %.4e eV" % (o_, chan_sqrt, o_ / chan_sqrt, chan_dirac))
check("B2 the corner's off-diagonal EXCEEDS the seesaw sqrt(pr)-channel "
      "ceiling by %.0fx and lives entirely in the declared k2|vy| Dirac "
      "channel of the triangle-inequality bound -- the single enabling "
      "freedom of the maximality corner is identified" % (o_ / chan_sqrt),
      o_ > 10 * chan_sqrt and o_ <= 3 * (k1_ * math.sqrt(p_ * r_) + k2_ * abs(v_ * y_)))

# ---- B3: restricted counterfactual -- complete deterministic family sweep ---
print("\n--- B3: restricted counterfactual (o confined to the sqrt(pr) "
      "channel) ---")
# Complete parametrisation of the restricted model at s >= S2_OBS:
# in the restricted model o <= 3 k1 sqrt(pr) = sqrt(E2 E3), so
#   2 o^2 <= E2^2 + E3^2  ==>  the E's always carry >= half the atm
#   floor (sumE >= sqrt(ATM_LO/2) ~ 0.028 eV), and the solar cap then
#   forces o <= sqrt(SOL2_HI)/(2 sumE) <= 2.7e-3 eV and (via s >= 0.9787,
#   i.e. o >= 3.389 gap) a NEAR-DEGENERATE diagonal |E3/E2 - 1| <~ 3%.
# The family is therefore parametrised by r = (p/9)(1 + zeta) with a
# fine zeta-grid around degeneracy plus wide wings, (p, y > 0 wlog,
# v-sign structure) with |v| = |sdet*det - p y|/r forced by the up-det
# band (det in Du band, sdet = +-1 covers all relative signs); o is
# scanned adversarially over its feasible window:
#   o >= 3.389 * gap                      (s >= 0.9787)
#   atm in band, solar in band            (o-window intersection)
#   o <= 3 k1 sqrt(pr)                    (RESTRICTED ceiling)
# Survivor = a grid point whose o-window is nonempty AND which passes
# D1, D2, quartic, trace, boxes.  Expect: NONE (D1 kills every candidate).
bdw = bd9
Du_lo_, Du_hi_ = bdw["Db"]["u"]; Du_c_ = float(np.prod(TU))
T_lo_, T_hi_ = bdw["T"]["u"]; Q4_lo_, Q4_hi_ = bdw["q4"]
c1lo_, c1hi_ = bdw["c1"]; allo_, alhi_ = bdw["al"]
SFAC = math.sqrt(S2_OBS / (1 - S2_OBS)) / 2.0            # 3.389
p_g = np.geomspace(1e-9, 1e-3, 60)
zw = np.geomspace(1e-6, 0.5, 24)
z_g = np.concatenate([-zw[::-1], [0.0], zw])             # 49 zeta values
PP, ZZ = np.meshgrid(p_g, z_g, indexing="ij")
RR = PP * (1.0 + ZZ) / 9.0
y_g = np.geomspace(1e-3, 0.7, 80)
k1_g = np.geomspace(k1_lo, k1_hi, 12)
n_cand = 0; n_surv = 0; min_ratio_cand = np.inf; max_s_excl = 0.0
for yv in y_g:
    for k1v in k1_g:
        E2g = k1v * PP; E3g = 9 * k1v * RR
        gapg = np.abs(E3g - E2g); sumEg = E2g + E3g + 1e-300
        o_ceil = 3 * k1v * np.sqrt(PP * RR)
        for detv in (Du_lo_, Du_c_, Du_hi_):
            for sdet in (1.0, -1.0):
                Vg = np.abs(sdet * detv - PP * yv) / RR
                okv = Vg <= 1.0
                tr = yv * yv + Vg * Vg + 2 * (PP + RR)
                okt = (tr >= T_lo_) & (tr <= T_hi_)
                q4v = ((PP + RR) ** 2 + (PP + Vg ** 2) ** 2
                       + (RR + yv ** 2) ** 2
                       + 2 * (PP * Vg ** 2 + RR * yv ** 2 + PP * RR))
                okq = (q4v >= Q4_lo_) & (q4v <= Q4_hi_)
                o_lo = np.maximum(SFAC * gapg,
                        np.sqrt(np.maximum((ATM_LO - E2g**2 - E3g**2) / 2, 0)))
                o_lo = np.maximum(o_lo,
                        np.sqrt(np.maximum(
                            (SOL2_LO / sumEg**2 - gapg**2) / 4, 0)))
                o_hi = np.minimum(o_ceil,
                        np.sqrt(np.maximum((ATM_HI - E2g**2 - E3g**2) / 2, 0)))
                o_hi = np.minimum(o_hi,
                        np.sqrt(np.maximum(
                            (SOL2_HI / sumEg**2 - gapg**2) / 4, 0)))
                o_hi = np.minimum(o_hi, 1.0)
                cand = okv & okt & (o_lo <= o_hi)
                if not cand.any():
                    continue
                n_cand += int(cand.sum())
                Xg = yv * yv + 2 * PP
                d1r = (c1lo_ ** 3) * (PP * yv) ** 2 / (alhi_ ** 2 * Xg ** 3)
                d2ok = (allo_ ** 2) * Xg ** 3 <= (c1hi_ ** 3) * (PP * yv) ** 2
                min_ratio_cand = min(min_ratio_cand,
                                     float(d1r[cand].min()))
                surv = cand & (d1r <= 1.0) & d2ok & okq
                n_surv += int(surv.sum())
print("    sweep: %d o-window candidates over the complete restricted "
      "family; survivors passing D1+D2+quartic: %d; min D1 ratio among "
      "candidates: %.2f (>1 = violated)"
      % (n_cand, n_surv, min_ratio_cand))
check("B3 restricted counterfactual: over the COMPLETE deterministic "
      "family sweep (%d nu-side candidates), NO configuration with "
      "s >= 0.9787 survives the d/e coupling -- every candidate violates "
      "D1 by a factor >= %.1f (or D2/quartic): with o confined to its "
      "seesaw sqrt-channel, the coupling built in this gate retires "
      "near-maximal mixing at the band level (grid grade, G369's "
      "mechanism recovered)" % (n_cand, min_ratio_cand),
      n_cand > 0 and n_surv == 0 and min_ratio_cand > 1.0)

# control: the same sweep with the UNRESTRICTED ceiling must find survivors
n_surv_u = 0
for yv in (0.0954,):                                    # corner neighbourhood
    for k1v in k1_g:
        E2g = k1v * PP; E3g = 9 * k1v * RR
        gapg = np.abs(E3g - E2g); sumEg = E2g + E3g + 1e-300
        for detv in (Du_lo_, Du_c_, Du_hi_):
            for sdet in (1.0, -1.0):
                Vg = np.abs(sdet * detv - PP * yv) / RR
                okv = Vg <= 1.0
                tr = yv * yv + Vg * Vg + 2 * (PP + RR)
                okt = (tr >= T_lo_) & (tr <= T_hi_)
                q4v = ((PP + RR) ** 2 + (PP + Vg ** 2) ** 2
                       + (RR + yv ** 2) ** 2
                       + 2 * (PP * Vg ** 2 + RR * yv ** 2 + PP * RR))
                okq = (q4v >= Q4_lo_) & (q4v <= Q4_hi_)
                o_ceil_u = 3 * (k1v * np.sqrt(PP * RR)
                                + 9.17 * k1v * Vg * yv)   # k2 at its max
                o_lo = np.maximum(SFAC * gapg,
                        np.sqrt(np.maximum((ATM_LO - E2g**2 - E3g**2) / 2, 0)))
                o_lo = np.maximum(o_lo,
                        np.sqrt(np.maximum(
                            (SOL2_LO / sumEg**2 - gapg**2) / 4, 0)))
                o_hi = np.minimum(o_ceil_u,
                        np.sqrt(np.maximum((ATM_HI - E2g**2 - E3g**2) / 2, 0)))
                o_hi = np.minimum(o_hi,
                        np.sqrt(np.maximum(
                            (SOL2_HI / sumEg**2 - gapg**2) / 4, 0)))
                o_hi = np.minimum(o_hi, 1.0)
                Xg = yv * yv + 2 * PP
                d1r = (c1lo_ ** 3) * (PP * yv) ** 2 / (alhi_ ** 2 * Xg ** 3)
                d2ok = (allo_ ** 2) * Xg ** 3 <= (c1hi_ ** 3) * (PP * yv) ** 2
                surv = (okv & okt & okq & (o_lo <= o_hi)
                        & (d1r <= 1.0) & d2ok)
                n_surv_u += int(surv.sum())
check("B3c control: the SAME sweep with the unrestricted (k2|vy|-"
      "included) ceiling finds %d surviving configurations in the corner "
      "neighbourhood -- the exclusion above is due to the channel "
      "restriction, not the sweep construction" % n_surv_u, n_surv_u > 0)

# ---- B4: re-scope ------------------------------------------------------------
print("\n--- B4: the re-scoped ladder ---")
print("""    The decisive branch-retiring certificate must replace the
    triangle-inequality o-ceiling by the ACTUAL pencil-seesaw entries:
    the M_R-texture map that generates the k2 (Dirac) channel in the
    (2,3) entry also generates correlated contributions to the DIAGONAL
    entries E2, E3 -- the declared model lets o use the k2 channel while
    E2, E3 keep only the k1 sqrt-channel, and that asymmetry IS the
    corner.  Formulating the o- and E-equalities from the actual
    M_R^{-1} structure of the exploratory branch, then re-running this
    gate's coupled POP through the gate-391 SDP pipeline, is the real
    next rung.  (The B3 sweep shows the d/e coupling then retires
    near-maximal mixing.)""")
check("B4 re-scope recorded: model-declaration tightening (seesaw "
      "o/E-equalities) is the next rung; the SDP pipeline and the d/e "
      "coupling of this gate are the components it will reuse", True)

print("\n" + "=" * 78)
npass = sum(checks)
print("Gate 392: %d/%d checks passed." % (npass, len(checks)))
print("""
VERDICT
  Ladder step 1 is EXECUTED (d/e coupling built, exact) and ADJUDICATED:
  the coupled POP still contains the pseudo-Dirac maximality corner
  (explicit interior point, s = 0.999999968), because the beta-floor is
  empty at every budget (De > Dd at M3) and the declared o-ceiling's
  k2|vy| Dirac channel is unconstrained by the charged sector.  Hence no
  relaxation of the CURRENT declared model can be decisive -- steps 2-4
  of the gate-391 ladder are moot as stated, and the ladder is re-scoped
  to the model declaration: pin (E2, E3, o) to the actual pencil-seesaw
  entries, where (B3) the d/e coupling demonstrably retires near-maximal
  mixing.  Grade: the corner point and F4 consistency are machine-exact;
  the B3 exclusion is grid-grade over a complete parametrisation.
""")
sys.exit(0 if all(checks) else 1)
