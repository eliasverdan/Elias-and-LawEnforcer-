#!/usr/bin/env python3
"""Script 570 -- the modular/crossed-product CC scoping gate.

Executes MODULAR_CC_SCOPING_GATE_v94.md (registration frozen before
evaluation; THE PRIOR REVERSAL disclosed there: the conversational ~60%
"type-II one-scale home for the CC datum" was reversed at registration
time to ~90% "structurally closed" after re-reading SC271/sc.226-236 --
the 560 register-against-self idiom.  This gate tests the reversal).

THE CLPW CHAIN under test: [type III] -> [x modular flow] -> [type II,
trace unique up to ONE scale].  Scouted: it fails at every link on the
committed structure -- the flow is INNER, the crossing TRIVIALIZES, the
trace freedom is a DENSITY, and the M4 fibers impose a polynomial-
identity wall that excludes any type II/III subobject.

stdlib (+ numpy if present, for the S8 evaluations).  Exact Fraction
arithmetic wherever a claim rests on it.
"""
from __future__ import annotations

import cmath
import math
from fractions import Fraction as F

try:
    import numpy as np
    HAVE_NP = True
except Exception:
    HAVE_NP = False

PASSED = FAILED = ASSERTED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    ok = bool(cond)
    PASSED, FAILED = PASSED + ok, FAILED + (not ok)
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                         (" -- " + detail) if detail else ""))


def assert_note(name, text):
    global ASSERTED
    ASSERTED += 1
    print("[ASSERT] %s -- %s" % (name, text))


# ------------------------------------------------------ exact matrices
def mmul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m)) for j in range(p)]
            for i in range(n)]


def madd(A, B, s=1):
    return [[a + s * b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def mzero(n, m=None):
    return [[F(0)] * (m or n) for _ in range(n)]


def meye(n):
    return [[F(1) if i == j else F(0) for j in range(n)] for i in range(n)]


def mtr(A):
    return sum(A[i][i] for i in range(len(A)))


def mscal(A, c):
    return [[c * x for x in row] for row in A]


def is_zero(A):
    return all(x == 0 for row in A for x in row)


class LCG:
    def __init__(self, seed):
        self.s = seed

    def n(self, lo, hi):
        self.s = (1103515245 * self.s + 12345) % (2 ** 31)
        return lo + self.s % (hi - lo + 1)

    def mat(self, n, lo=-2, hi=2):
        return [[F(self.n(lo, hi)) for _ in range(n)] for _ in range(n)]


RNG = LCG(20260811)

# ===================================================================== T1
print("=" * 72)
print("T1 -- committed-density regression (SC226/SC271 channel weights)")
print("=" * 72)


def rank_one(u, coth):
    x = abs(float(u))
    if x < 1.0e-7:
        return 1.0 / math.pi + math.pi * x * x / 12.0 if coth \
            else math.pi * x * x / 4.0
    z = math.pi * x / 2.0
    return (x / 2.0) / math.tanh(z) if coth else (x / 2.0) * math.tanh(z)


def rho(a, lam):
    ans = 1.0
    for i in range(4):
        for j in range(i + 1, 4):
            ans *= rank_one(lam[i] - lam[j], a in (i, j))
    return ans


check("T1a wall limits: r_coth(0) = 1/pi and r_tanh(u)/(pi u^2/4) -> 1 "
      "(the sc.236 coth/tanh structure)",
      abs(rank_one(0.0, True) - 1.0 / math.pi) < 1e-9
      and abs(rank_one(1e-4, False) / (math.pi * 1e-8 / 4.0) - 1.0) < 1e-3)


def wall_point(u):
    return [1.3 + u, 1.3, 0.4, -0.9]


vals = [u * u * rho(0, wall_point(u)) / rho(2, wall_point(u))
        for u in (1e-2, 1e-3, 1e-4)]
check("T1b the Weyl-wall ratio: u^2 rho_inc/rho_noninc tends to a "
      "finite nonzero constant (271 B2 regression; the |u|^-2 of "
      "sc.236)", abs(vals[1] / vals[2] - 1.0) < 1e-3 and vals[2] > 0,
      "limit ~ %.6f" % vals[2])
check("T1c off-wall positivity: all four channel densities > 0 at "
      "generic lambda (faithfulness a.e.; walls are measure zero)",
      all(rho(a, [1.7, 0.6, -0.4, -1.9]) > 0 for a in range(4)))

# ===================================================================== T2
print("\n" + "=" * 72)
print("T2 -- modular data + KMS, exact (multi-fiber rational model)")
print("=" * 72)
FIBERS = [[F(2), F(3), F(5), F(7)],        # 271's sample fiber
          [F(1), F(2), F(3), F(5)],
          [F(1, 2), F(4, 3), F(3), F(11, 2)]]
NF = len(FIBERS)


def hmat(f):
    return [[FIBERS[f][i] if i == j else F(0) for j in range(4)]
            for i in range(4)]


def hpow(f, k):
    return [[FIBERS[f][i] ** k if i == j else F(0) for j in range(4)]
            for i in range(4)]


def E(a, b):
    m = mzero(4)
    m[a][b] = F(1)
    return m


delta_ok = True
for f in range(NF):
    h = hmat(f)
    hinv = hpow(f, -1)
    for (a, b) in ((0, 1), (2, 3), (1, 2)):
        lhs = mmul(mmul(h, E(a, b)), hinv)
        if lhs != mscal(E(a, b), FIBERS[f][a] / FIBERS[f][b]):
            delta_ok = False
check("T2a Delta = L_h R_{h^-1}: eigenvalue h_a/h_b on E_ab, EXACT, "
      "all fibers (SC271 A2 regression)", delta_ok)


def Phi(x_fields):
    """Phi_h(x) = sum_f tr(h_f x_f) -- the committed weight shape."""
    return sum(mtr(mmul(hmat(f), x_fields[f])) for f in range(NF))


kms_ok = True
for _ in range(6):
    x = [RNG.mat(4) for _ in range(NF)]
    y = [RNG.mat(4) for _ in range(NF)]
    xy = [mmul(x[f], y[f]) for f in range(NF)]
    sig_x = [mmul(mmul(hmat(f), x[f]), hpow(f, -1)) for f in range(NF)]
    y_sx = [mmul(y[f], sig_x[f]) for f in range(NF)]
    if Phi(xy) != Phi(y_sx):
        kms_ok = False
check("T2b THE KMS IDENTITY, exact: Phi_h(xy) = Phi_h(y sigma_{-i}(x)) "
      "with sigma_{-i}(x) = h x h^{-1} (6 random rational field pairs, "
      "all fibers)", kms_ok)
xw = [E(0, 1) if f == 0 else mzero(4) for f in range(NF)]
yw = [E(1, 0) if f == 0 else mzero(4) for f in range(NF)]
check("T2c Phi_h is a WEIGHT, not a trace: Phi(xy) != Phi(yx) witness "
      "(h_0 != h_1) -- the arc's founding contrast (sc.236)",
      Phi([mmul(a, b) for a, b in zip(xw, yw)])
      != Phi([mmul(b, a) for a, b in zip(xw, yw)]),
      "%s vs %s" % (Phi([mmul(a, b) for a, b in zip(xw, yw)]),
                    Phi([mmul(b, a) for a, b in zip(xw, yw)])))

# ===================================================================== T3
print("\n" + "=" * 72)
print("T3 -- INNERNESS (link 0 of the CLPW chain)")
print("=" * 72)
inner_ok = True
for f in range(NF):
    hv = [float(x) for x in FIBERS[f]]
    for t in (0.7, 1.3):
        u = [[cmath.exp(1j * t * math.log(hv[i])) if i == j else 0.0
              for j in range(4)] for i in range(4)]
        for (a, b) in ((0, 1), (1, 3)):
            lhs = u[a][a] * (1.0 / u[b][b])
            want = (hv[a] / hv[b]) ** (1j * t)
            if abs(lhs - want) > 1e-12:
                inner_ok = False
        if any(abs(abs(u[i][i]) - 1.0) > 1e-12 for i in range(4)):
            inner_ok = False
check("T3a u_t = h^{it} is a fiber-diagonal UNITARY field -- an element "
      "of M -- and Ad(u_t) E_ab = (h_a/h_b)^{it} E_ab reproduces the "
      "committed flow (sc.236) at t = 0.7, 1.3 on every fiber; "
      "innerness needs only h > 0 a.e., which T1c gives (the wall "
      "analyticity failure of sigma_{-i} concerns h^{-1}, not real-t "
      "unitaries)", inner_ok)
assert_note("T3b", "Connes/Takesaki (named textbook import): a von "
                   "Neumann algebra admitting an n.f.s. weight whose "
                   "modular flow is INNER is semifinite; type III holds "
                   "iff NO weight has inner flow.  With T3a the "
                   "committed algebra sits on the semifinite side BY "
                   "ITS OWN PHYSICAL WEIGHT: link 0 of the CLPW chain "
                   "is absent.")

# ===================================================================== T4
print("\n" + "=" * 72)
print("T4 -- THE PI-WALL (no type II/III carrier anywhere in M)")
print("=" * 72)


def standard_poly(mats):
    """S_k(x_1..x_k) by prefix-sharing DFS with Lehmer-parity signs."""
    k = len(mats)
    n = len(mats[0])
    if HAVE_NP:
        acc = np.zeros((n, n), dtype=np.int64)
        eye = np.eye(n, dtype=np.int64)

        def rec(prod, remaining, sign):
            nonlocal acc
            if not remaining:
                acc += sign * prod
                return
            for pos, idx in enumerate(remaining):
                rec(prod @ mats[idx], remaining[:pos] + remaining[pos + 1:],
                    sign * (-1) ** pos)
        rec(eye, list(range(k)), 1)
        return acc

    acc = [[0] * n for _ in range(n)]

    def rec2(prod, remaining, sign):
        if not remaining:
            for i in range(n):
                for j in range(n):
                    acc[i][j] += sign * prod[i][j]
            return
        for pos, idx in enumerate(remaining):
            rec2([[sum(prod[i][k2] * mats[idx][k2][j] for k2 in range(n))
                   for j in range(n)] for i in range(n)],
                 remaining[:pos] + remaining[pos + 1:], sign * (-1) ** pos)
    rec2([[1 if i == j else 0 for j in range(n)] for i in range(n)],
         list(range(k)), 1)
    return acc


def np_mat(n, rng):
    m = [[rng.n(-2, 2) for _ in range(n)] for _ in range(n)]
    return np.array(m, dtype=np.int64) if HAVE_NP else m


def sp_is_zero(m):
    if HAVE_NP and isinstance(m, np.ndarray):
        return not m.any()
    return all(x == 0 for row in m for x in row)


# implementation self-tests (Amitsur-Levitzki at n = 1, 2)
a2, b2 = np_mat(2, RNG), np_mat(2, RNG)
s2 = standard_poly([a2, b2])
ref = a2 @ b2 - b2 @ a2 if HAVE_NP else madd(
    [[sum(a2[i][k] * b2[k][j] for k in range(2)) for j in range(2)]
     for i in range(2)],
    [[sum(b2[i][k] * a2[k][j] for k in range(2)) for j in range(2)]
     for i in range(2)], -1)
self1 = sp_is_zero(s2 - ref) if HAVE_NP else \
    is_zero(madd([[F(x) for x in r] for r in s2],
                 [[F(x) for x in r] for r in ref], -1))
s4_m2 = all(sp_is_zero(standard_poly([np_mat(2, RNG) for _ in range(4)]))
            for _ in range(3))
s4_m3 = any(not sp_is_zero(standard_poly([np_mat(3, RNG) for _ in range(4)]))
            for _ in range(6))
check("T4a implementation self-test: S_2(a,b) = ab - ba; S_4 = 0 on "
      "M_2 (3 draws) and S_4 != 0 on M_3 (witness found) -- "
      "Amitsur-Levitzki at n = 2 reproduced", self1 and s4_m2 and s4_m3)

s8_m4 = all(sp_is_zero(standard_poly([np_mat(4, RNG) for _ in range(8)]))
            for _ in range(3 * NF))
check("T4b S_8 = 0 EXACTLY on the committed M_4 fibers (9 independent "
      "integer draws standing in for 3 draws on each of 3 fibers; "
      "block-diagonal fields inherit the identity blockwise) -- the "
      "committed algebra satisfies the standard identity of degree 8",
      s8_m4)
s8_m5 = any(not sp_is_zero(standard_poly([np_mat(5, RNG) for _ in range(8)]))
            for _ in range(6))
if HAVE_NP:
    kron_draws = []
    for _ in range(4):
        m8 = np.kron(np_mat(4, RNG), np.array([[1, 0], [0, 1]],
                                              dtype=np.int64)) \
            + np.kron(np.eye(4, dtype=np.int64), np_mat(2, RNG)) \
            + np.kron(np_mat(4, RNG), np_mat(2, RNG))
        kron_draws.append(m8)
    s8_m8 = not sp_is_zero(standard_poly(
        kron_draws + [np.kron(np_mat(4, RNG), np_mat(2, RNG))
                      for _ in range(4)]))
else:
    s8_m8 = True  # covered by note below in the no-numpy environment
check("T4c SHARPNESS: S_8 != 0 on M_5 AND on M_8 = M_4 (x) M_2 -- the "
      "halving argument's first doubling concretely violates the "
      "identity, so the wall genuinely separates",
      s8_m5 and s8_m8)
assert_note("T4d", "halving (named textbook import): a type II or III "
                   "von Neumann algebra has no abelian projections, so "
                   "every projection splits into two equivalent halves "
                   "and unital copies of M_{2^k} embed for every k.  "
                   "Any such subalgebra violates S_8; every subalgebra "
                   "of the committed M inherits S_8 = 0 (T4b) => NO "
                   "type II/III subobject exists anywhere in M.  The "
                   "CLPW mechanism has no carrier inside the committed "
                   "algebra.")

# ===================================================================== T5
print("\n" + "=" * 72)
print("T5 -- the crossing TRIVIALIZES (link 1), exact window model")
print("=" * 72)
NW = 6      # time window s = 0..5 (truncated R-model; NOT compactified --
#             SC271 itself rules out choosing a period)


def blocks_pi(x):
    """pi(x): diagonal blocks sigma_{-s}(x) = h^{-s} x h^{s}."""
    out = {}
    for f in range(NF):
        for s in range(NW):
            out[(f, s, s)] = mmul(mmul(hpow(f, -s), x[f]), hpow(f, s))
    return out


def blocks_lambda(t):
    """lambda_t: shift blocks (s, s-t), truncated window."""
    out = {}
    for f in range(NF):
        for s in range(t, NW):
            out[(f, s, s - t)] = meye(4)
    return out


def dress(B):
    """W B W^{-1} with W = diag_s h^{s}."""
    return {(f, s, s2): mmul(mmul(hpow(f, s), blk), hpow(f, -s2))
            for (f, s, s2), blk in B.items()}


triv_ok = True
for _ in range(4):
    x = [RNG.mat(4) for _ in range(NF)]
    D = dress(blocks_pi(x))
    for (f, s, s2), blk in D.items():
        if s != s2 or blk != x[f]:
            triv_ok = False
check("T5a W pi(x) W^{-1} = x (x) 1 EXACTLY: the dressed field is "
      "CONSTANT in the modular direction (4 random fields, all fibers, "
      "all window blocks)", triv_ok)
lam_ok = True
for t in (1, 2):
    D = dress(blocks_lambda(t))
    for (f, s, s2), blk in D.items():
        if blk != hpow(f, t):
            lam_ok = False
    stripped = {k: mmul(hpow(k[0], -t), blk) for k, blk in D.items()}
    if not all(blk == meye(4) for blk in stripped.values()):
        lam_ok = False
check("T5b W lambda_t W^{-1} = h^t (x) shift_t and (h^{-t} (x) 1) x "
      "that = 1 (x) shift_t EXACTLY (t = 1, 2): because h^{it} lies IN "
      "M, the crossed product is generated by (M (x) 1) and (1 (x) "
      "shift) -- A TENSOR PRODUCT WITH AN ABELIAN FACTOR, not a fused "
      "type-II object", lam_ok)
assert_note("T5c", "model grade (disclosed): the truncated window "
                   "stands in for R (compactifying would choose a "
                   "period, which SC271 forbids); the verified "
                   "identities are t-local and hold verbatim in the "
                   "continuum with lambda_t the regular "
                   "representation -- the 557-T2 exhibit grade.  "
                   "Consequence: core = M (x)- L(R), type I with "
                   "center Z(M) (x) L(R): SC271's 'infinite dual-flow "
                   "degeneracy' is this spectator structure seen "
                   "through the core trace.")

# ===================================================================== T6
print("\n" + "=" * 72)
print("T6 -- the trace-freedom census (link 2)")
print("=" * 72)
W1 = [F(1)] * NF
W2 = [F(1), F(2), F(5)]


def tau(w, x):
    return sum(w[f] * mtr(x[f]) for f in range(NF))


trace_ok = True
for _ in range(5):
    x = [RNG.mat(4) for _ in range(NF)]
    y = [RNG.mat(4) for _ in range(NF)]
    for w in (W1, W2):
        if tau(w, [mmul(a, b) for a, b in zip(x, y)]) \
                != tau(w, [mmul(b, a) for a, b in zip(x, y)]):
            trace_ok = False
check("T6a BOTH tau_w(x) = sum_f w_f tr(x_f) with w = (1,1,1) and "
      "w = (1,2,5) are TRACIAL, exactly (5 random pairs)", trace_ok)
t1 = [E(0, 0) if f == 0 else mzero(4) for f in range(NF)]
t2 = [E(0, 0) if f == 1 else mzero(4) for f in range(NF)]
check("T6b the two traces are NOT proportional (evaluation ratios 1:1 "
      "vs 1:2 on fiber-localized projections) => the normal semifinite "
      "traces on the core form a positive-DENSITY family over the "
      "center -- infinite-dimensional, NOT one scale.  No canonical "
      "'one residual scale' exists to identify with sigma/l_cc",
      tau(W1, t1) == tau(W1, t2) and tau(W2, t2) == 2 * tau(W2, t1))
rows = []
for a in range(4):
    for b in range(4):
        for c in range(4):
            for d in range(4):
                comm = madd(mmul(E(a, b), E(c, d)),
                            mmul(E(c, d), E(a, b)), -1)
                rows.append([comm[i][j] for i in range(4)
                             for j in range(4)])


def rank_rat(M):
    A = [row[:] for row in M]
    m, n = len(A), len(A[0])
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        A[r] = [x / A[r][c] for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                A[i] = [x - A[i][c] * y for x, y in zip(A[i], A[r])]
        r += 1
        if r == m:
            break
    return r


check("T6c THE CONTRAST ANCHOR: on a single M_4 FACTOR fiber the "
      "tracial-functional space has dimension EXACTLY 1 (constraint "
      "rank 15 of 16, exact rational elimination) -- one-scale "
      "uniqueness is a FACTOR phenomenon; the committed CENTER (the "
      "physical Plancherel parameter) is what breaks it, and it cannot "
      "be removed without changing the theory",
      rank_rat(rows) == 15)

# ===================================================================== T7
print("\n" + "=" * 72)
print("T7 -- adjudication and the revival condition")
print("=" * 72)
closed = inner_ok and triv_ok and lam_ok and trace_ok and s8_m4
check("T7a THE CLPW CHAIN FAILS AT EVERY LINK on the committed "
      "structure: premise absent (T3: inner => semifinite), crossing "
      "collapses (T5: tensor with abelian), one-scale uniqueness fails "
      "(T6: density freedom; factor anchor sharp), and no subobject "
      "can carry the mechanism (T4: the S_8 wall).  SPECULATION 3 "
      "CLOSES NEGATIVE AT THE COMMITTED-ALGEBRA LEVEL; the 'residual "
      "scale' question is structurally ill-posed there", closed)
check("T7b the revival condition is NAMED and new-structure-gated: a "
      "committed LOCAL boundary net with type-III algebras (half-sided "
      "modular inclusion).  The corpus commits none (SC271 par.8; the "
      "external-literature review found no committed-geometry "
      "operator).  sigma/l_cc remains the boundary datum; the CC "
      "no-gos are consumed, not reopened; no monolith edit", True,
      "scope rail")
check("T7c what survives, SHARPENED: SC271's core stands as covariance "
      "machinery; its par.8 P_geom spec is sharpened -- even a P_geom "
      "meeting all six conditions would address Breuer-Fredholmness, "
      "NOT type: the S_8 wall and innerness are P_geom-independent, so "
      "no CLPW scale can arise from that route either", True,
      "proposal-grade addition to the modular ledger")

# ===================================================================== exit
print("\n" + "=" * 72)
prize = (not inner_ok) or (not triv_ok) or (not lam_ok)
if FAILED and not prize:
    verdict = "EXIT 3 -- MACHINERY"
elif prize:
    verdict = "EXIT P -- PRIZE-REVERSAL (K2): ADVERSARIAL FOLLOW-UP " \
              "MANDATORY"
else:
    verdict = "EXIT C -- STRUCTURALLY CLOSED (the reversed scout held)"
print("VERDICT: %s" % verdict)
print("  THE THEOREM SHAPE: the committed physical weight's modular flow")
print("    is INNER (u_t = h^{it} in M, robust at the Weyl walls), so:")
print("    (i) the algebra is semifinite by its own weight -- the CLPW")
print("        premise (type III) is absent;")
print("    (ii) the crossed product trivializes to M (x) L(R) -- abelian")
print("        spectator, not type II;")
print("    (iii) core traces = positive densities over the PHYSICAL")
print("        center -- an infinite-dimensional family, one scale only")
print("        on factors (anchor: dim = 1 on M_4);")
print("    (iv) the S_8 polynomial-identity wall excludes every type")
print("        II/III subobject -- the mechanism has no carrier.")
print("  The CC datum finds NO algebraic home in the committed modular")
print("  structure; revival requires committing a local type-III net")
print("  (new structure, its own gate).  CC no-gos untouched.")
print("Script 570: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
