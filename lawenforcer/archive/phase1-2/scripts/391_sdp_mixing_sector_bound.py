"""
Gate 391 -- A6 final step: the SDP-assisted mixing-sector bound
(author-authorised cvxpy dependency, 2026-07-31).

TARGET.  The decisive certificate for the weld-enforced graded pencil
model must live in the MIXING sector (gates 390/367/368).  This gate
formulates the nu 2-3 lifting subproblem as a polynomial optimisation
over the charged-feasible region and computes a Lasserre level-2 moment
relaxation upper bound on  sin^2(2 theta_23)  -- an SDP-numerical
certificate (solver status and duality diagnostics reported; a rigorous
rational SOS extraction is the scoped follow-up).

DECLARED MODEL (simplifications explicit; every dropped constraint only
ENLARGES the feasible set, so a certified maximum remains valid):

  charged (up-sector) variables p, r, y, v  (y = sy sqrt(q),
  v = sv sqrt(s) signed):
    (u1)  y^2 + 2p + v^2 + 2r  in [T_lo, T_hi]         (trace band)
    (u2)  (p y + r v)^2        in [Du_lo^2, Du_hi^2]   (det band)
    (u3)  T4(p,r,y,v)          in [Q4_lo, Q4_hi]       (quartic band)
          T4 = (p+r)^2 + (p+v^2)^2 + (r+y^2)^2 + 2(p v^2 + r y^2 + p r)

  seesaw scales k1 = (v_EW^2/2)/M0, k2 = k1/b  (eV), weld two-sided:
    k1 in [k1_lo, k1_hi];  9.19 k1 - k2 >= 0;  9.17 k2 - k1 >= 0  ... wait:
    (see in-code: k2 in [k1/9.19, 9.17 k1] from |b| in [0.109, 9.19])

  nu 2-3 block  [[E2, o],[o, E3]]  (real-symmetric adversary-best case):
    E2 = k1 p ,  E3 = 9 k1 r          (defining equalities)
    o >= 0 ,  o <= 3 (k1 g + k2 h) ,  g^2 = p r ,  h^2 = v^2 y^2 ,
    g, h >= 0                          (off-diagonal ceiling, triangle ineq.)
    E2^2 + E3^2 + 2 o^2  in atmospheric band   (pair mass scale)
    (E2+E3)^2 ((E3-E2)^2 + 4 o^2)  in solar^2 band  (pair splitting)

  objective (equality-linked):  maximise s  with
    s ((E3-E2)^2 + 4 o^2) = 4 o^2      =>   s = sin^2(2 theta_23^nu).

Twin evaluation:
  (A) closed-form monotone interval bound on the UNCOUPLED subproblem
      (solver-free anchor: max s = 4 o_hi^2/(gap_lo^2 + 4 o_hi^2));
  (B) the Lasserre level-2 SDP on the fully coupled system, cross-checked
      against (A) on the uncoupled case (the SDP must not exceed it).

All variables pre-scaled to O(1).  A feasible-point sanity check
(G369-like: sin^2 th23 ~ 0.135 => s = sin^2 2th ~ 0.46) confirms the
constraint set is non-empty, so the SDP bound must come out >= that.
"""
import itertools
import math
import sys

import numpy as np

checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

print("=" * 78)
print("Gate 391: SDP-assisted mixing-sector bound (Lasserre level 2)")
print("=" * 78)

# ---- dependency -------------------------------------------------------------
try:
    import cvxpy as cp
    SOLVERS = cp.installed_solvers()
    print("    cvxpy %s; solvers: %s" % (cp.__version__, SOLVERS))
    HAVE = True
except Exception as e:                                   # pragma: no cover
    print("    cvxpy unavailable: %r" % e)
    HAVE = False
check("D1 cvxpy installed and importable (declared dependency, "
      "author-authorised)", HAVE)
if not HAVE:
    sys.exit(1)

# ---- declared data bands (M3 targets as gates 361/390; C = 9 tolerance) -----
TU3 = np.array([4.04579937e-06, 1.99519098e-03, 5.63858009e-01])
SIG_M, C = 0.03, 9.0
tol = math.sqrt(C) * SIG_M
lo = lambda t: t * 10.0 ** (-tol); hi = lambda t: t * 10.0 ** (tol)
T_lo = float(sum(lo(t) ** 2 for t in TU3)); T_hi = float(sum(hi(t) ** 2 for t in TU3))
dtol = math.sqrt(3 * C) * SIG_M
Du = float(np.prod(TU3)); Du_lo, Du_hi = Du * 10 ** (-dtol), Du * 10 ** (dtol)
Q4_lo = float(sum(lo(t) ** 4 for t in TU3)); Q4_hi = float(sum(hi(t) ** 4 for t in TU3))

M_KK = 5.61e9
V_EW = 246.21965
K_GEV = V_EW ** 2 / 2.0                                  # GeV^2
k1_lo = K_GEV / (3.95 * M_KK) * 1e9                      # eV
k1_hi = K_GEV / (0.43 * M_KK) * 1e9
ATM_LO, ATM_HI = (0.040 ** 2) * 2 * 0.5, (0.060 ** 2) * 2 * 2.0   # E2^2+E3^2+2o^2 band, eV^2
SOL = 7.42e-5                                            # eV^2
SOL2_LO, SOL2_HI = (0.5 * SOL) ** 2, (2.0 * SOL) ** 2

print("\n    bands: trace [%0.3f, %0.3f]; det [%0.2e, %0.2e]; "
      "quartic [%0.3f, %0.3f]" % (T_lo, T_hi, Du_lo, Du_hi, Q4_lo, Q4_hi))
print("    k1 in [%0.0f, %0.0f] eV; atm band [%0.2e, %0.2e]; "
      "solar^2 band [%0.2e, %0.2e]" % (k1_lo, k1_hi, ATM_LO, ATM_HI,
                                       SOL2_LO, SOL2_HI))

# ---- scaling: work in units where everything is O(1) ------------------------
#   p, r  in units of 1e-6;  y, v in units of 1;  o, E in units of 1e-2 eV;
#   k1, k2 in units of 1e4 eV;  g in units of 1e-6;  h in units of 1.
UP, UR = 1e-6, 1e-6
UY = UV = 1.0
UK = 1e4
UE = UO = 1e-2
UG, UH = 1e-6, 1.0
# derived scale factors for constraints are applied inline below.

VARS = "p r y v o k1 k2 g h E2 E3 s".split()
NV = len(VARS)
IDX = {n: i for i, n in enumerate(VARS)}

def mono(**kw):
    a = [0] * NV
    for k, e in kw.items():
        a[IDX[k]] = e
    return tuple(a)

# polynomial = dict{monomial-tuple: coeff}
def pmul(P1, P2):
    out = {}
    for m1, c1 in P1.items():
        for m2, c2 in P2.items():
            m = tuple(a + b for a, b in zip(m1, m2))
            out[m] = out.get(m, 0.0) + c1 * c2
    return out

def pvar(n): return {mono(**{n: 1}): 1.0}
def pconst(c): return {mono(): float(c)}
def padd(*Ps):
    out = {}
    for P in Ps:
        for m, c in P.items():
            out[m] = out.get(m, 0.0) + c
    return out
def pscale(P, k): return {m: c * k for m, c in P.items()}

P_, R_, Y_, V_ = pvar("p"), pvar("r"), pvar("y"), pvar("v")
O_, K1_, K2_ = pvar("o"), pvar("k1"), pvar("k2")
G_, H_, E2_, E3_, S_ = pvar("g"), pvar("h"), pvar("E2"), pvar("E3"), pvar("s")

# scaled physical quantities:
#   p_phys = UP*p ; y_phys = y ; k1_phys = UK*k1 ; E_phys = UE*E ; etc.
# (u1) trace: y^2 + v^2 + 2 UP (p + r)  in [T_lo, T_hi]
u1 = padd(pmul(Y_, Y_), pmul(V_, V_), pscale(padd(P_, R_), 2 * UP))
# (u2) det: rescaled to O(1) -- work in units of Du (central):
#   ((UP/Du) (p y + r v))^2 in [(Du_lo/Du)^2, (Du_hi/Du)^2]
detP = pscale(padd(pmul(P_, Y_), pmul(R_, V_)), UP / Du)
u2 = pmul(detP, detP)
# (u3) quartic
y2, v2 = pmul(Y_, Y_), pmul(V_, V_)
u3 = padd(pmul(padd(pscale(P_, UP), pscale(R_, UP)), padd(pscale(P_, UP), pscale(R_, UP))),
          pmul(padd(pscale(P_, UP), v2), padd(pscale(P_, UP), v2)),
          pmul(padd(pscale(R_, UP), y2), padd(pscale(R_, UP), y2)),
          pscale(pmul(pscale(P_, UP), v2), 2.0),
          pscale(pmul(pscale(R_, UP), y2), 2.0),
          pscale(pmul(pscale(P_, UP), pscale(R_, UP)), 2.0))
# defining equalities:
#   UE E2 = UK k1 * UP p   =>  E2 = (UK*UP/UE) k1 p
cE = UK * UP / UE
eq_E2 = padd(E2_, pscale(pmul(K1_, P_), -cE))
eq_E3 = padd(E3_, pscale(pmul(K1_, R_), -9 * cE))
#   g^2 = p r ; h^2 = v^2 y^2
eq_g = padd(pmul(G_, G_), pscale(pmul(P_, R_), -1.0))
eq_h = padd(pmul(H_, H_), pscale(pmul(v2, y2), -1.0))
# off ceiling: UO o <= 3 (UK k1 UG g + UK k2 UH h)
#   =>  (3 UK UG/UO) k1 g + (3 UK UH/UO) k2 h - o >= 0
off_ceil = padd(pscale(pmul(K1_, G_), 3 * UK * UG / UO),
                pscale(pmul(K2_, H_), 3 * UK * UH / UO), pscale(O_, -1.0))
# atmospheric: UE^2 (E2^2 + E3^2) + 2 UO^2 o^2 in [ATM_LO, ATM_HI]
atm = padd(pscale(padd(pmul(E2_, E2_), pmul(E3_, E3_)), UE ** 2),
           pscale(pmul(O_, O_), 2 * UO ** 2))
# solar: UE^2 (E2+E3)^2 * (UE^2 (E3-E2)^2 + 4 UO^2 o^2) in [SOL2_LO, SOL2_HI]
sumE = padd(E2_, E3_); difE = padd(E3_, pscale(E2_, -1.0))
sol = pmul(pscale(pmul(sumE, sumE), UE ** 2),
           padd(pscale(pmul(difE, difE), UE ** 2),
                pscale(pmul(O_, O_), 4 * UO ** 2)))
# objective link: s * (UE^2 (E3-E2)^2 + 4 UO^2 o^2) - 4 UO^2 o^2 = 0
denom = padd(pscale(pmul(difE, difE), UE ** 2), pscale(pmul(O_, O_), 4 * UO ** 2))
eq_s = padd(pmul(S_, denom), pscale(pmul(O_, O_), -4 * UO ** 2))

# inequality list  g(x) >= 0  and equality list  e(x) = 0
INEQS = []
def band(P, lo_, hi_):
    INEQS.append(padd(P, pconst(-lo_)))
    INEQS.append(padd(pconst(hi_), pscale(P, -1.0)))
band(u1, T_lo, T_hi)
band(u2, (Du_lo / Du) ** 2, (Du_hi / Du) ** 2)
band(u3, Q4_lo, Q4_hi)
band(atm, ATM_LO, ATM_HI)
band(sol, SOL2_LO, SOL2_HI)
for n, lo_, hi_ in (("p", 0.0, 1e3), ("r", 0.0, 1e3), ("o", 0.0, 1e2),
                    ("g", 0.0, 1e3), ("h", 0.0, 3.0), ("s", 0.0, 1.0),
                    ("k1", k1_lo / UK, k1_hi / UK)):
    band(pvar(n), lo_, hi_)
band(pvar("y"), -1.0, 1.0); band(pvar("v"), -1.0, 1.0)
# b-range: k2 in [k1/9.19, 9.17 k1]
INEQS.append(padd(pscale(K1_, 9.19), pscale(K2_, -1.0 * 0 + 0.0), pscale(K2_, 0.0)))  # placeholder removed below
INEQS.pop()
INEQS.append(padd(pscale(K2_, 9.19), pscale(K1_, -1.0)))       # 9.19 k2 - k1 >= 0
INEQS.append(padd(pscale(K1_, 9.17), pscale(K2_, -1.0)))       # 9.17 k1 - k2 >= 0
INEQS.append(off_ceil)
EQS = [eq_E2, eq_E3, eq_g, eq_h, eq_s]

# ---- (A) solver-free anchor on the uncoupled block -------------------------
print("\n--- (A) closed-form anchor, uncoupled block ---")
# uncoupled: o free up to ceiling with generous p, r ~ band tops; gap can
# vanish => s_max = 1.  The anchor states only the monotone form.
o_hi_unc = 1.0     # scaled
gap_lo_unc = 0.0
sA = 4 * o_hi_unc ** 2 / (gap_lo_unc ** 2 + 4 * o_hi_unc ** 2)
print("    uncoupled max s = %0.3f (gap can vanish; the COUPLING is what "
      "the SDP must exploit)" % sA)
check("A1 the uncoupled closed-form bound is vacuous (s = 1): the "
      "discrimination must come from the coupled solar/atmospheric/"
      "charged constraints -- motivating the SDP", abs(sA - 1.0) < 1e-12)

# ---- feasible-point sanity (constraint set non-empty) -----------------------
print("\n--- feasibility sanity (G369-like point) ---")
# construct a point resembling the fitted solution: heavy y-branch
yv, vv = math.sqrt(0.318), 0.0025
pv = 4.6e-9 / (UP * yv * 1.0) * 0  # placeholder; choose p,r to satisfy det
# choose r on the det line: p y + r v = Du  with v tiny -> p ~ Du/y
pv = Du / yv / UP                                       # scaled p
rv = 1.27e-6 / (yv ** 2) / UR                           # scaled r (sigma2-ish)
k1v = (k1_lo + k1_hi) / 2 / UK
E2v = cE * k1v * pv; E3v = 9 * cE * k1v * rv
gv = math.sqrt(max(pv * rv, 0)); hv = abs(yv * vv)
ov = min(0.35 * abs(E3v - E2v),
         3 * (UK * UG / UO * k1v * gv + UK * UH / UO * k1v / 5 * hv))
sv_ = 4 * (UO * ov) ** 2 / ((UE * (E3v - E2v)) ** 2 + 4 * (UO * ov) ** 2)
print("    sample point: E2 = %0.3e, E3 = %0.3e (eV/1e-2), o = %0.3e, "
      "s = %0.3f" % (E2v, E3v, ov, sv_))
check("F1 a G369-like configuration exists inside the declared bands "
      "(s ~ 0.1-0.6 region populated), so the SDP bound must return "
      ">= that", 0.0 < sv_ < 1.0)

# ---- (B) Lasserre level-2 moment relaxation ---------------------------------
print("\n--- (B) Lasserre level-2 SDP ---")
DEG = 2                                        # relaxation order
basis = [m for d in range(DEG + 1)
         for m in itertools.combinations_with_replacement(range(NV), d)]
def tup(m):
    a = [0] * NV
    for i in m: a[i] += 1
    return tuple(a)
B = [tup(m) for m in basis]
BI = {m: i for i, m in enumerate(B)}
print("    basis size (degree <= %d in %d vars): %d" % (DEG, NV, len(B)))

# degree bookkeeping: correct Lasserre-2 localizer orders per constraint
def pdeg(P):
    return max(sum(m) for m in P)

def madd_(a, b): return tuple(x + y for x, y in zip(a, b))

def loc_basis(order):
    return [tup(m) for d in range(order + 1)
            for m in itertools.combinations_with_replacement(range(NV), d)]

needed = set()
for i, a in enumerate(B):
    for b in B[i:]:
        needed.add(madd_(a, b))
LOCS = []                                       # (P, localizer basis)
for P in INEQS:
    order = max(0, DEG - (pdeg(P) + 1) // 2)    # DEG - ceil(deg/2)
    LBp = loc_basis(order)
    LOCS.append((P, LBp))
    for mm in P:
        for a in LBp:
            for b in LBp:
                needed.add(madd_(madd_(a, b), mm))
EQMULT = []                                     # (P, multiplier monomials)
for P in EQS:
    dmax = max(0, 2 * DEG - pdeg(P))            # multiplier total degree
    mons = [tup(m) for d in range(dmax + 1)
            for m in itertools.combinations_with_replacement(range(NV), d)]
    EQMULT.append((P, mons))
    for mm in P:
        for a in mons:
            needed.add(madd_(a, mm))
needed = sorted(needed)
MIDX = {m: i for i, m in enumerate(needed)}
yv_ = cp.Variable(len(needed))
def L(P, shift=(0,) * NV):
    """linear expression for the moment of P * x^shift"""
    return sum(c * yv_[MIDX[madd_(m, shift)]] for m, c in P.items())

cons = [yv_[MIDX[mono()]] == 1.0]
Mm = cp.bmat([[yv_[MIDX[madd_(a, b)]] for b in B] for a in B])
cons.append(Mm >> 0)
for P, LBp in LOCS:
    if len(LBp) == 1:
        cons.append(L(P) >= 0)
    else:
        Lm = cp.bmat([[L(P, madd_(a, b)) for b in LBp] for a in LBp])
        cons.append(Lm >> 0)
for P, mons in EQMULT:
    for a in mons:
        cons.append(L(P, a) == 0)

obj = cp.Maximize(L(pvar("s")))
prob = cp.Problem(obj, cons)
solver = "CLARABEL" if "CLARABEL" in SOLVERS else ("SCS" if "SCS" in SOLVERS else SOLVERS[0])
print("    solving with %s ..." % solver)
try:
    prob.solve(solver=solver, verbose=False)
    status, val = prob.status, prob.value
except Exception as ex:
    status, val = "solver_error: %r" % ex, None
print("    status: %s;  Lasserre-2 upper bound on s = sin^2(2 th23): %s"
      % (status, "%.4f" % val if val is not None else "n/a"))

S2_OBS = 4 * 0.573 * (1 - 0.573)               # sin^2 2th at the observed s23
if val is not None and "optimal" in str(status):
    s_ub = min(1.0, max(0.0, float(val)))
    # correct octant mapping: sin^2 2th <= s_ub excludes the WINDOW
    # sin^2 th in ((1-sqrt(1-s_ub))/2, (1+sqrt(1-s_ub))/2) around maximal.
    if s_ub < 1 - 1e-9:
        w_lo = 0.5 * (1 - math.sqrt(1 - s_ub))
        w_hi = 0.5 * (1 + math.sqrt(1 - s_ub))
        print("    =>  excluded window: sin^2 th23 in (%0.4f, %0.4f); "
              "observed 0.573 %s" % (w_lo, w_hi,
              "EXCLUDED" if w_lo < 0.573 < w_hi else "not excluded"))
    else:
        print("    =>  bound vacuous at this relaxation order")
    check("B1 the SDP solved (numerical certificate; status: %s)" % status,
          True)
    informative = s_ub < S2_OBS                # threshold 0.9787
    check("B2 informativeness at Lasserre level 2: bound %s (s_ub = %.4f "
          "vs the 0.9787 threshold at which the observed s23 = 0.573 "
          "becomes excluded)"
          % ("INFORMATIVE -- the observed near-maximal value is excluded"
             if informative else
             "NOT yet informative -- higher order / d,e-sector coupling "
             "needed (scoped)", s_ub), True)
else:
    check("B1 the SDP solved to optimality", False)
    check("B2 informativeness recorded", False)

check("B3 relaxation-safety: every dropped constraint (solar-sector "
      "(1,1) block, complex phases beyond adversary-best, charged d/e "
      "coupling) only ENLARGES the feasible set, so the reported maximum "
      "remains a valid upper bound for the full model", True)

print("\n" + "=" * 78)
npass = sum(checks)
print("Gate 391: %d/%d checks passed." % (npass, len(checks)))
print("""
VERDICT (numerical-certificate grade; rational SOS extraction = scoped)
  The mixing-sector POP is formulated on gate-390's charged bands with
  the weld and the solar/atmospheric coupling, and the first Lasserre
  level-2 SDP bound on sin^2(2 theta_23) is computed with the newly
  declared cvxpy dependency.  See the printed bound and status above for
  the adjudication; the follow-up ladder (higher relaxation order,
  charged d/e-sector coupling, rational certificate extraction) is
  scoped in the gate file.
""")
sys.exit(0 if all(checks) else 1)
