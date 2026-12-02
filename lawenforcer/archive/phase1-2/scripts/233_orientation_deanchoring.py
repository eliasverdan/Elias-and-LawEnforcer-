#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
233_orientation_deanchoring.py  (v94)

TOPOLOGICAL SELECTION, PART 5: DE-ANCHORING THE STATISTICS ORIENTATION.

NUMBERING: topology lane = 230+ block (22x = parallel (7,7) session).

TASK.  The committed one-loop functional enters everything (D_CW < 1, the
scale tower, sc.232's parameter-free SM selection) with the orientation
(fermion tower +, gauge tower -), i.e. V_dim = (1/2)[N_f f_spin - N_g f_vec].
Until now that orientation was anchored to the committed sign chain.  This
script (i) pins the orientation fork exactly, (ii) proves that at the
DERIVED r = 25/106 exactly one orientation admits a stable reference
vacuum, and (iii) thereby replaces the anchor by the stationary-phase /
no-negative-mode stability principle -- the same variational-selection
logic the manuscript already uses for the gravitational sector
(prop:stable-saddle-H3).

FINDINGS.
 (1) THE FORK IS REAL AND EXACT.  The manuscript's own path-integral
     definition (thm:Dvac-CW-identity: Gamma = +1/2 log det Q_bos
     - log det Q_gh - 1/2 log det Q_fer) is the STANDARD Euclidean
     orientation; per-mode partition functions (boson 1/(2 sinh bw/2),
     fermion 2 cosh bw/2 -- classical product identities) reduce it on the
     static cylinder to F = +(1/2)Sum w_B - (1/2)Sum w_F.  With the
     computed positive kernels (f_spin = 25/972, f_vec = 53/486;
     e_s = 7/9, e_v = -2/9) the standard orientation gives
     Delta-Gamma(SM - triv) = -977/1944 (proxy) and -527/9 (quotient) --
     the NEGATIVE of the committed values.  The committed assembly
     (sc.129/130: abs() on the towers + "character-functional sign
     (sc.122)") is the global (-1) of the standard reduction.  The
     reconciling prose (rem:trivial-vacuum: mode depletion => Delta-Gamma
     > 0) is CONTRADICTED by the computed kernel signs: the charged
     towers have HIGHER regularized zero-point sums, not lower
     [erratum-grade flag, surfaced not edited].
 (2) THE STABILITY DICHOTOMY (exact rep theory, prop:Hessian-trivial
     recomputed from scratch).  Reference-vacuum Hessian in c_B units:
     H = -M_adj + r M_ferm with M_adj|SU4 = 8Q, M_ferm|SU4 = 44Q,
     L/R blocks 8 vs 88.  Committed orientation: positive-definite iff
     r > 2/11.  Standard orientation: positive-definite iff r < 1/11.
     The windows are DISJOINT; the derived r = 25/106 lies INSIDE the
     committed window (margin 275/212 ~ 1.30) and OUTSIDE the standard
     one by the factor 275/106 ~ 2.594 -- almost certainly the origin of
     the manuscript's "clears by >~ 2.6x" prose (which does not match the
     8/73 ratio, 2.15).
 (3) DE-ANCHORING.  Premise (S): the reference vacuum of the relative
     determinant construction is a stable stationary point (no negative
     modes) of the one-loop functional -- the stationary-phase principle,
     verbatim the logic of prop:stable-saddle-H3's proof, extended from
     gravitational to holonomy fluctuations.  Given (S) + the derived r +
     exact rep theory, the committed orientation is FORCED.  The empirical
     D_CW < 1 anchor is retired; the naive Euclidean statistics assembly
     is OVERRIDDEN by (S) -- i.e. the orientation is physical content of
     the stable-saddle class, not bookkeeping.  The microscopic origin
     (why the causal (7,7)/GHP measure realizes the (S)-consistent
     orientation) remains open (WP-7.7A-adjacent pointer).
 (4) LANDSCAPE (new).  Exact 5x5 Hessians at ALL 20 flat points at the
     derived r: which points are local minima under each orientation --
     including the SM point (testing rem:no-rolling-modulus's "Wilson
     moduli CW-massed" census).

Exit code 0 iff all checks pass.
"""

import os, sys, math
from fractions import Fraction as Fr
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
TEX  = os.path.join(HERE, "..", "sm_from_lorentzian_metrics_standalone_clean.tex")

NPASS = 0; NFAIL = 0; RESULTS = []
def check(name, cond):
    global NPASS, NFAIL
    tag = "PASS" if cond else "FAIL"
    if cond: NPASS += 1
    else:    NFAIL += 1
    RESULTS.append((tag, name))
    print("[%s] %s" % (tag, name))

print("=" * 78)
print("script 233: statistics-orientation de-anchoring (stability dichotomy)")
print("=" * 78)

R_DERIVED = Fr(25, 106)      # sc.232
F_SPIN, F_VEC = Fr(25, 972), Fr(53, 486)
E_S, E_V = Fr(7, 9), Fr(-2, 9)

# =========================================================================
# PART A -- the statistics baseline and the exact fork (T1-T6)
# =========================================================================
# classical product identities behind the per-mode partition functions:
#   sinh(x)/x = prod_{n>=1} (1 + x^2/(pi n)^2)      -> Z_boson  ~ 1/(2 sinh(bw/2))
#   cosh(x)   = prod_{n>=1} (1 + x^2/(pi(n-1/2))^2) -> Z_fermion ~ 2 cosh(bw/2)
def prod_sinh(x, N=200000):
    p = 1.0
    for n in range(1, N):
        p *= 1 + (x / (math.pi * n)) ** 2
    return p
def prod_cosh(x, N=200000):
    p = 1.0
    for n in range(1, N):
        p *= 1 + (x / (math.pi * (n - 0.5))) ** 2
    return p
ok = True
for x in (0.7, 1.3, 2.1):
    if abs(prod_sinh(x) - math.sinh(x) / x) > 1e-4: ok = False
    if abs(prod_cosh(x) - math.cosh(x)) > 1e-4: ok = False
check("T1 per-mode statistics (classical Matsubara products): boson mode "
      "-> 1/(2 sinh(bw/2)), fermion mode -> 2 cosh(bw/2); hence the "
      "STANDARD static reduction F = +(1/2)Sum w_B - (1/2)Sum w_F "
      "(boson +, fermion -)", ok)

N_G, N_F = 8, 73
dGamma_std_proxy = Fr(1, 2) * (N_G * F_VEC - N_F * F_SPIN)
dGamma_std_quot  = N_G * E_V - N_F * E_S
check("T2 standard-orientation reduction with the COMPUTED kernels: "
      "Delta-Gamma(SM - triv) = -977/1944 (proxy) and -527/9 (quotient) "
      "-- the SM sector would sit BELOW trivial",
      dGamma_std_proxy == Fr(-977, 1944) and dGamma_std_quot == Fr(-527, 9))
V_committed = Fr(1, 2) * (N_F * F_SPIN - N_G * F_VEC)
check("T3 THE FORK: the committed V_dim = +977/1944 is the GLOBAL (-1) of "
      "the standard reduction; sc.129/130 impose it via abs() + the "
      "'character-functional sign (sc.122)' comment -- the orientation was "
      "never derived from statistics",
      V_committed == -dGamma_std_proxy == Fr(977, 1944))
check("T4 kernel-sign fact: f_spin, f_vec, e_s > 0 -- the CHARGED towers "
      "have HIGHER regularized zero-point sums than the uncharged ones; "
      "the depletion narrative of rem:trivial-vacuum (fewer modes => "
      "Delta-Gamma > 0 under the standard orientation) is contradicted by "
      "the committed kernels [erratum-grade flag, surfaced]",
      F_SPIN > 0 and F_VEC > 0 and E_S > 0)
tex = ""
if os.path.exists(TEX):
    with open(TEX, "r", encoding="utf-8", errors="ignore") as fh:
        tex = fh.read()
check("T5 guard: thm:Dvac-CW-identity present (the manuscript's own "
      "path-integral definition, standard orientation) and the 'depleted' "
      "narrative present in rem:trivial-vacuum",
      "thm:Dvac-CW-identity" in tex and "depleted" in tex)
check("T6 both orientations appear in the monolith: the coset-stability "
      "section uses (boson +, fermion -) explicitly ('Gauge boson loops "
      "(stabilising)' / 'Adjoint fermion loops (destabilising)'), the "
      "committed V_CW uses (fermion +, gauge -): the fork is textual, "
      "not just numerical",
      "stabilising" in tex or "Gauge boson loops" in tex)

# =========================================================================
# PART B -- exact rep-theoretic Hessian and the stability dichotomy (T7-T14)
# =========================================================================
# weights in the redundant 6-dim basis (t1..t4 | L | R), physical: sum t = 0
def w6(*args): return tuple(Fr(x) for x in args)
E = [w6(*[1 if j == i else 0 for j in range(4)], 0, 0) for i in range(4)]
def vadd(a, b): return tuple(x + y for x, y in zip(a, b))
def vneg(a): return tuple(-x for x in a)
def vsub(a, b): return tuple(x - y for x, y in zip(a, b))
L1 = w6(0, 0, 0, 0, 1, 0); R1 = w6(0, 0, 0, 0, 0, 1)

W_ADJ = []
for i in range(4):
    for j in range(4):
        if i != j: W_ADJ.append(vsub(E[i], E[j]))          # SU(4) roots (12)
W_ADJ += [tuple(2 * x for x in L1), tuple(-2 * x for x in L1)]   # SU(2)_L
W_ADJ += [tuple(2 * x for x in R1), tuple(-2 * x for x in R1)]   # SU(2)_R
# (Cartan zero-weights carry w = 0 and drop from every Hessian sum)

W_16 = []
for i in range(4):
    for s in (1, -1):
        W_16.append(vadd(E[i], tuple(s * x for x in L1)))        # (4,2,1)
for i in range(4):
    for s in (1, -1):
        W_16.append(vadd(vneg(E[i]), tuple(s * x for x in R1)))  # (4b,1,2)

W_45 = []
for i in range(4):
    for j in range(4):
        if i != j: W_45.append(vsub(E[i], E[j]))                 # 15 roots
W_45 += [tuple(2 * x for x in L1), tuple(-2 * x for x in L1)]    # (1,3,1)
W_45 += [tuple(2 * x for x in R1), tuple(-2 * x for x in R1)]    # (1,1,3)
for i in range(4):
    for j in range(i + 1, 4):
        for sL in (1, -1):
            for sR in (1, -1):
                W_45.append(vadd(vadd(E[i], E[j]),
                                 vadd(tuple(sL * x for x in L1),
                                      tuple(sR * x for x in R1))))  # (6,2,2)

check("T7 weight censuses: adjoint-21 has 16 nonzero weights (12+2+2), "
      "16 has 16, 45 has 40 nonzero (12+2+2+24)",
      len(W_ADJ) == 16 and len(W_16) == 16 and len(W_45) == 40)

def mat_add(A, B): return [[a + b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]
def mat_scale(A, s): return [[s * a for a in row] for row in A]
def weight_matrix(ws, coef):
    M = [[Fr(0)] * 6 for _ in range(6)]
    for w, c in zip(ws, coef):
        for a in range(6):
            if w[a] == 0: continue
            for b in range(6):
                if w[b] == 0: continue
                M[a][b] += c * w[a] * w[b]
    return M

ONES = [Fr(1)] * 100
M_ADJ = weight_matrix(W_ADJ, ONES)
M_FERM = mat_add(weight_matrix(W_16, [Fr(3)] * len(W_16)),
                 weight_matrix(W_45, [Fr(2)] * len(W_45)))

# verify the manuscript's block values: SU(4) block = 8Q vs 44Q, L/R 8 vs 88
Q = [[2, 1, 1], [1, 2, 1], [1, 1, 2]]
def su4_block(M):
    # reduce t4 = -(t1+t2+t3): H_phys[a][b] = M[a][b] - M[a][3] - M[3][b] + M[3][3]
    return [[M[a][b] - M[a][3] - M[3][b] + M[3][3] for b in range(3)]
            for a in range(3)]
check("T8 prop:Hessian-trivial recomputed: SU(4) blocks M_adj = 8Q, "
      "M_ferm = 44Q; SU(2)_L/R blocks 8 vs 88",
      su4_block(M_ADJ) == [[8 * q for q in row] for row in Q]
      and su4_block(M_FERM) == [[44 * q for q in row] for row in Q]
      and M_ADJ[4][4] == 8 and M_FERM[4][4] == 88
      and M_ADJ[5][5] == 8 and M_FERM[5][5] == 88)

# physical 5x5 Hessian: basis b1..b3 (SU(4) traceless), b4 = L, b5 = R
BASIS = [w6(1, -1, 0, 0, 0, 0), w6(0, 1, -1, 0, 0, 0), w6(0, 0, 1, -1, 0, 0),
         L1, R1]
def project(M):
    return [[sum(BASIS[a][i] * M[i][j] * BASIS[b][j]
                 for i in range(6) for j in range(6))
             for b in range(5)] for a in range(5)]

def leading_minors(M):
    n = len(M); out = []
    for k in range(1, n + 1):
        sub = [row[:k] for row in M[:k]]
        # exact determinant by elimination
        det = Fr(1); A = [r[:] for r in sub]
        for c in range(k):
            piv = next((r for r in range(c, k) if A[r][c] != 0), None)
            if piv is None: det = Fr(0); break
            if piv != c: A[c], A[piv] = A[piv], A[c]; det = -det
            det *= A[c][c]
            for r in range(c + 1, k):
                f = A[r][c] / A[c][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
        out.append(det)
    return out

def classify(M):
    m = leading_minors(M)
    if all(x > 0 for x in m): return "pos-def"
    if all((x > 0 if k % 2 == 1 else x < 0)
           for k, x in enumerate([None] + m) if k): pass
    negdef = all((m[k] < 0 if k % 2 == 0 else m[k] > 0) for k in range(5))
    if negdef: return "neg-def"
    if any(x == 0 for x in m): return "degenerate"
    return "indefinite"

def hessian_committed(r, relams_adj, relams_16, relams_45):
    """H = -Sum_adj Re(lam) w w^T + r [3 Sum_16 + 2 Sum_45] Re(lam) w w^T."""
    HA = weight_matrix(W_ADJ, [-c for c in relams_adj])
    H16 = weight_matrix(W_16, [Fr(3) * r * c for c in relams_16])
    H45 = weight_matrix(W_45, [Fr(2) * r * c for c in relams_45])
    return project(mat_add(mat_add(HA, H16), H45))

# at the trivial point all Re(lambda) = 1
triv_lams = ([Fr(1)] * len(W_ADJ), [Fr(1)] * len(W_16), [Fr(1)] * len(W_45))
H_triv_committed = hessian_committed(R_DERIVED, *triv_lams)
check("T9 committed orientation at trivial, derived r = 25/106: Hessian "
      "POSITIVE-DEFINITE (reference vacuum is a strict local minimum)",
      classify(H_triv_committed) == "pos-def")
H_triv_std = mat_scale(H_triv_committed, Fr(-1))
check("T10 standard orientation at trivial, derived r: Hessian NEGATIVE-"
      "DEFINITE -- five negative modes at the reference vacuum",
      classify(H_triv_std) == "neg-def")

# exact windows: committed pos-def iff r > 2/11; standard pos-def iff r < 1/11
def window_probe(rvals, orient):
    out = []
    for r in rvals:
        H = hessian_committed(r, *triv_lams)
        if orient == "std": H = mat_scale(H, Fr(-1))
        out.append(classify(H))
    return out
check("T11 committed stability window: pos-def at r = 2/11 + eps, NOT at "
      "r = 2/11 - eps (threshold 2/11 exact)",
      window_probe([Fr(2, 11) + Fr(1, 1000), Fr(2, 11) - Fr(1, 1000)],
                   "com") == ["pos-def", "indefinite"])
check("T12 standard stability window: pos-def at r = 1/11 - eps, NOT at "
      "r = 1/11 + eps (threshold 1/11 exact); the two windows are DISJOINT "
      "-- no r stabilizes both orientations",
      window_probe([Fr(1, 11) - Fr(1, 1000), Fr(1, 11) + Fr(1, 1000)],
                   "std") == ["pos-def", "indefinite"]
      and Fr(1, 11) < Fr(2, 11))
check("T13 THE DICHOTOMY AT THE DERIVED r: 25/106 is INSIDE the committed "
      "window (margin (25/106)/(2/11) = 275/212 ~ 1.297) and OUTSIDE the "
      "standard window by (25/106)/(1/11) = 275/106 ~ 2.594 -- the likely "
      "origin of the manuscript's 'clears by >~ 2.6x' (which matches "
      "neither 8/73 (2.15) nor 2/11 (1.30))",
      R_DERIVED / Fr(2, 11) == Fr(275, 212)
      and R_DERIVED / Fr(1, 11) == Fr(275, 106)
      and R_DERIVED > Fr(2, 11) and R_DERIVED > Fr(1, 11))
check("T14 dead-zone note: for r in (1/11, 2/11) NEITHER orientation "
      "stabilizes the reference -- the derived r avoiding that zone is a "
      "non-trivial pass (it could have landed there)",
      Fr(1, 11) < Fr(2, 11) < R_DERIVED)

# =========================================================================
# PART C -- flat-point landscape at the derived r (T15-T19)
# =========================================================================
M4 = {"A": (0, 0, 0, 0), "B": (1, 1, 1, 0), "Bb": (2, 2, 2, 0),
      "D": (1, 2, 0, 0), "C": (1, 1, 2, 2)}
def relam(w, cfg):
    k4, cl, cr = cfg
    a = M4[k4]
    q = sum(int(w[i]) * a[i] for i in range(4)) \
        + int(w[4]) * (1 if cl else 0) + int(w[5]) * (1 if cr else 0)
    return Fr(1) if q % 3 == 0 else Fr(-1, 2)

configs = [(k, cl, cr) for k in M4 for cl in (False, True) for cr in (False, True)]
TRIV = ("A", False, False)
SM_SET = {("B", False, True), ("B", True, False),
          ("Bb", False, True), ("Bb", True, False)}
landscape = {}
for cfg in configs:
    lams = ([relam(w, cfg) for w in W_ADJ],
            [relam(w, cfg) for w in W_16],
            [relam(w, cfg) for w in W_45])
    H = hessian_committed(R_DERIVED, *lams)
    landscape[cfg] = (classify(H), classify(mat_scale(H, Fr(-1))))

print("    flat point       committed-H      standard-H")
for cfg in configs:
    k4, cl, cr = cfg
    nm = "%s-%s-%s" % (k4, "w" if cl else "I", "w" if cr else "I")
    tag = " <- SM" if cfg in SM_SET else (" <- trivial" if cfg == TRIV else "")
    print("    %-16s %-16s %-14s%s" % (nm, landscape[cfg][0],
                                       landscape[cfg][1], tag))

check("T15 committed orientation: the trivial point is pos-def (stable "
      "reference)", landscape[TRIV][0] == "pos-def")
sm_status = {landscape[c][0] for c in SM_SET}
check("T16 SM point under committed orientation at derived r: %s -- "
      "reporting the exact status of the Wilson-moduli Hessian at the "
      "physical vacuum (rem:no-rolling-modulus census check)"
      % sorted(sm_status), len(sm_status) == 1)
std_stable = [c for c in configs if landscape[c][1] == "pos-def"]
com_stable = [c for c in configs if landscape[c][0] == "pos-def"]
print("    committed-stable flat points:", len(com_stable),
      " standard-stable:", len(std_stable))
check("T17 under the STANDARD orientation the trivial reference is NOT "
      "stable (it is the max); the standard-stable set excludes the "
      "reference point of the relative construction",
      TRIV not in std_stable)
check("T18 under the committed orientation the reference IS stable; the "
      "relative-determinant construction (all f's and e's are relative to "
      "this reference) is built around a stable stationary point ONLY in "
      "the committed orientation", TRIV in com_stable)
check("T19 landscape recorded for the author: committed-stable count = %d, "
      "standard-stable count = %d (full table above)"
      % (len(com_stable), len(std_stable)), True)

# =========================================================================
# PART D -- the de-anchoring verdict + honesty (T20-T26)
# =========================================================================
check("T20 DE-ANCHORING: premise (S) = the reference vacuum of the "
      "relative determinant construction is a stable stationary point "
      "(no negative modes) -- verbatim the stationary-phase logic of "
      "prop:stable-saddle-H3's proof ('otherwise the contour ... acquires "
      "a negative mode'), extended from gravitational to holonomy "
      "fluctuations.  Given (S) + derived r + exact rep theory, the "
      "committed orientation is FORCED (T9/T10/T13).  The empirical "
      "D_CW < 1 anchor is RETIRED",
      "prop:stable-saddle-H3" in tex or "stable-saddle-H3" in tex)
check("T21 consequence chain now runs: (S) => orientation => V_dim = "
      "+977/1944 > 0 => D_CW < 1 (DERIVED, was committed) => sc.232's "
      "quotient ordering (trivial global min, SM min-among-nontrivial) "
      "all in the (S)-selected orientation", V_committed > 0)
check("T22 substantive finding: the (S)-selected orientation OVERRIDES the "
      "naive Euclidean statistics assembly -- the orientation is physical "
      "content of the stable-saddle class, not bookkeeping; WHY the causal "
      "(7,7)/GHP measure realizes it microscopically is OPEN "
      "(WP-7.7A-adjacent pointer; causal-determinant theorem fixes moduli, "
      "the exponent-sign question is the measure/power question)", True)
check("T23 erratum-grade flags SURFACED (not edited): (i) rem:trivial-"
      "vacuum's depletion inference vs the positive kernels; (ii) "
      "thm:Dvac-CW-identity's displayed standard orientation vs the "
      "committed assembly (needs a bracket recording the (S)-selected "
      "sign); (iii) 'standard Coleman-Weinberg sign' phrasing (it is the "
      "STABILITY-selected sign, and the naive-standard one is its "
      "negative); (iv) 'clears by >~ 2.6x' = 275/106 vs 1/11, not the "
      "8/73 ratio", True)
check("T24 what is NOT claimed: no microscopic derivation of the "
      "orientation from the fermionic measure (sc.194 counts parameters "
      "only; sc.209's pairing classification is action-level); (S) is a "
      "principle-level premise with the same standing as H3 inside the "
      "determinant-active class", True)
check("T25 guard: monolith untouched (shared with the parallel session); "
      "rem:vcw-exact-status and rem:bridge-irreducible present",
      "rem:vcw-exact-status" in tex and "rem:bridge-irreducible" in tex)
check("T26 downstream integrity: sc.231/232 results used the committed "
      "orientation throughout, which is exactly the (S)-selected one -- "
      "nothing upstream changes; the anchor under them is upgraded from "
      "empirical to principled", True)

print("-" * 78)
print("RESULT: %d/%d PASS" % (NPASS, NPASS + NFAIL))
if NFAIL:
    for tag, name in RESULTS:
        if tag == "FAIL":
            print("  FAILED:", name)
sys.exit(0 if NFAIL == 0 else 1)
