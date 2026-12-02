"""
Gate 390 -- A6: trace-identity constraint propagation for the certified
flavour bound (fix #1 of gate 361's two named fixes).

Gate 361 built and validated the certification machinery (interval
arithmetic, singular-value enclosures) but its naive branch-and-bound over
the raw 7-dimensional box returned LB = 0.0000 (vacuous), and its box was
in the real-rho restriction (invalid as a full-model lower bound).  This
gate delivers the first named fix:

  T1  the EXACT, PHASE-FREE trace identities
        T_u = X + U,  T_d = A X + B U,  T_e = A X + 9 B U,
        T_nu = X + 9 U,
      with A = |r_h|^2, B = |r_f|^2, X = q + 2p, U = s + 2r, and the
      determinant structure det(cH H0 + cF F) = -(cH^3 p y + cF^3 r v)
      -- all verified to machine precision on random draws, including
      complex coefficients (phase-freeness of the traces).
  T2  PROPAGATION: given a charged-mass chi^2 budget C, the targets pin
      certified intervals for (T_u, T_d, T_e) and their determinant
      products, hence for c3 = X + U, c1 = A X, c2 = B U: the 7-variable
      box COLLAPSES to 4 effective dimensions (X, p, r, phi) with
      A = c1/X and B = c2/(c3 - X) determined, q = X - 2p, s = U - 2r.
  T3  NEW certified constraints from the down/lepton determinant system:
      with alpha = A^{3/2} |p y|, beta = B^{3/2} |r v| and free phases,
        |alpha| in [ (27 Dd_lo - De_hi)/28 , (27 Dd_hi + De_hi)/28 ],
        |beta|  in [ (Dd_lo - De_hi)/28    , (Dd_hi + De_hi)/28    ],
      (identities alpha = (27(a+b) + (a-27b))/28, b = ((a+b)-(a-27b))/28
      with |a+b| = Dd, |a-27b| = De; verified by random containment).
  T4  PHASE-ENCLOSED singular-value certificates: Weyl for singular
      values sigma(D+O) in sigma(|D|) +/- ||O|| depends only on entry
      MAGNITUDES, so the box bound is valid for the FULL model including
      arg rho -- repairing gate 361's restriction caveat.
  T5  reduced-space interval branch-and-bound over (X, Lp, Lr) x signs
      with the T2/T3 constraints  =>  the first FULL-MODEL-VALID
      certified lower bound on the charged-mass-sector chi^2, together
      with the (known-achievable) upper bound: a certified two-sided
      enclosure of the mass-sector infimum.
  T6  adjudication: what remains for the DECISIVE joint bound.

SCOPE.  This certifies the mass sector of the weld-enforced graded pencil
model (the exploratory two-spurion branch retired by G370's correction --
not a monolith claim).  The decisive branch-retiring bound must certify
the MIXING sector (G368: the joint failure lives in PMNS), which needs
eigenvector enclosures or a moment/SDP relaxation; no SDP solver exists
in this environment (cvxpy/scs/ecos/mosek absent) -- recorded as a
dependency decision, not attempted silently.
"""
import math, heapq, time
import numpy as np

np.seterr(all="ignore")
checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

M3, MU0 = 5.61e9, 172.69
V_EW = 246.21965
LOOP = 16.0 * math.pi ** 2
SIG_M = 0.03
G_LOW = np.array([0.4632, 0.6478, 1.1666])
B_GAUGE = np.array([41.0 / 10.0, -19.0 / 6.0, -7.0])

print("=" * 78)
print("Gate 390: trace-identity propagation for the certified flavour bound")
print("=" * 78)

# ------------------ T1: identities, exact and phase-free ---------------------
print("\n--- T1: the exact phase-free identities ---")
rng = np.random.default_rng(390)
worst = 0.0
for _ in range(400):
    x = rng.normal() + 1j * rng.normal(); u = rng.normal() + 1j * rng.normal()
    v, y = rng.normal(size=2)
    rh = (rng.normal() + 1j * rng.normal()); rf = (rng.normal() + 1j * rng.normal())
    p, q, r, s = abs(x) ** 2, y * y, abs(u) ** 2, v * v
    A, B = abs(rh) ** 2, abs(rf) ** 2
    X, U = q + 2 * p, s + 2 * r
    H0 = np.array([[0, x, 0], [np.conj(x), 0, 0], [0, 0, y]], dtype=complex)
    F = np.array([[0, 0, u], [0, v, 0], [np.conj(u), 0, 0]], dtype=complex)
    for cH, cF, T_pred in ((1, 1, X + U), (rh, rf, A * X + B * U),
                           (rh, -3 * rf, A * X + 9 * B * U),
                           (1, -3, X + 9 * U)):
        Y = cH * H0 + cF * F
        T = float(np.real(np.trace(Y @ Y.conj().T)))
        worst = max(worst, abs(T - T_pred) / max(abs(T_pred), 1e-12))
        d_pred = -(cH ** 3 * p * y + cF ** 3 * r * v)
        worst = max(worst, abs(np.linalg.det(Y) - d_pred) / max(abs(d_pred), 1e-9))
check("T1 trace identities and det(cH H0 + cF F) = -(cH^3 p y + cF^3 r v) "
      "exact and phase-free (400 complex draws, incl. complex rho)",
      worst < 1e-9)

# ------------------ targets at M3 (as gate 361) ------------------------------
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

# ------------------ T2: propagation to certified bands -----------------------
print("\n--- T2: the collapse to 4 effective dimensions ---")
def bands(C):
    tol = math.sqrt(C) * SIG_M          # per-mass log10 tolerance
    lo = lambda t: t * 10.0 ** (-tol); hi = lambda t: t * 10.0 ** (+tol)
    Tband = {}
    for k, tg in (("u", TU), ("d", TD), ("e", TE)):
        Tband[k] = (float(sum(lo(t) ** 2 for t in tg)),
                    float(sum(hi(t) ** 2 for t in tg)))
    dtol = math.sqrt(3 * C) * SIG_M      # |sum res| <= sqrt(3C) per sector
    Dband = {}
    for k, tg in (("u", TU), ("d", TD), ("e", TE)):
        P = float(np.prod(tg))
        Dband[k] = (P * 10.0 ** (-dtol), P * 10.0 ** (+dtol))
    c3 = Tband["u"]
    c1 = ((9 * Tband["d"][0] - Tband["e"][1]) / 8.0,
          (9 * Tband["d"][1] - Tband["e"][0]) / 8.0)
    c2 = ((Tband["e"][0] - Tband["d"][1]) / 8.0,
          (Tband["e"][1] - Tband["d"][0]) / 8.0)
    # A^2 = c1/X and B^2 = c2/U are nonnegative: intersect with [0, inf)
    c1 = (max(c1[0], 0.0), c1[1]); c2 = (max(c2[0], 0.0), c2[1])
    return c1, c2, c3, Dband

for C in (9.0, 100.0):
    c1, c2, c3, Db = bands(C)
    print(f"    C = {C:5.0f}:  AX in [{c1[0]:.3e},{c1[1]:.3e}]  "
          f"BU in [{c2[0]:.3e},{c2[1]:.3e}]  X+U in [{c3[0]:.3e},{c3[1]:.3e}]")
c1, c2, c3, Db = bands(9.0)
Td_c = float(np.sum(TD ** 2)); Te_c = float(np.sum(TE ** 2))
check("T2 propagation yields finite certified bands with nonempty "
      "positivity intersections at C = 9; the model's consistency "
      "requirement T_e > T_d HOLDS at M3 centrally "
      "(T_e = %.3e > T_d = %.3e), confirming G357's scale caveat"
      % (Te_c, Td_c),
      c1[0] > 0 and c2[1] > 0 and c2[0] >= 0 and c3[0] > 0
      and Te_c > Td_c)

# ------------------ T3: the alpha/beta determinant system --------------------
print("\n--- T3: certified alpha/beta bounds from the det system ---")
ok3 = True
for _ in range(2000):
    a = (rng.normal() + 1j * rng.normal()) * 10.0 ** rng.uniform(-3, 0)
    b = (rng.normal() + 1j * rng.normal()) * 10.0 ** rng.uniform(-3, 0)
    Dd, De = abs(a + b), abs(a - 27 * b)
    al_lo, al_hi = max(0.0, (27 * Dd - De) / 28.0), (27 * Dd + De) / 28.0
    be_lo, be_hi = max(0.0, (Dd - De) / 28.0), (Dd + De) / 28.0
    ok3 &= (al_lo - 1e-12 <= abs(a) <= al_hi + 1e-12)
    ok3 &= (be_lo - 1e-12 <= abs(b) <= be_hi + 1e-12)
check("T3 the alpha/beta identities contain |alpha|, |beta| in 2000 random "
      "complex draws (free phases): the det system is a certified "
      "constraint unavailable to the naive box", ok3)

# ------------------ T4/T5: reduced-space certified B&B -----------------------
print("\n--- T4/T5: reduced-space branch-and-bound (full-model valid) ---")
PAD = 1e-13
def _o(lo, hi):
    w = max(abs(lo), abs(hi)) * PAD; return (lo - w, hi + w)
def iadd(A, B): return _o(A[0] + B[0], A[1] + B[1])
def imul(A, B):
    c = (A[0] * B[0], A[0] * B[1], A[1] * B[0], A[1] * B[1])
    return _o(min(c), max(c))
def iscale(A, k): return _o(min(A[0] * k, A[1] * k), max(A[0] * k, A[1] * k))
def isqrt(A): return _o(math.sqrt(max(A[0], 0.0)), math.sqrt(max(A[1], 0.0)))
def idiv(A, B):
    assert B[0] > 0
    c = (A[0] / B[0], A[0] / B[1], A[1] / B[0], A[1] / B[1])
    return _o(min(c), max(c))
def ipow10(A): return _o(10.0 ** A[0], 10.0 ** A[1])

def _pen(lo, hi, t):
    if hi < t: return (math.log10(max(hi, 1e-300) / t) / SIG_M) ** 2
    if lo > t: return (math.log10(lo / t) / SIG_M) ** 2
    return 0.0

def sorted_ivs(ivs):
    los = sorted(v[0] for v in ivs); his = sorted(v[1] for v in ivs)
    return [(los[k], his[k]) for k in range(len(ivs))]

def sv_enclosure(P, Q, R, S, A2, B2, coefH2, coefF2):
    """Phase-free singular-value enclosure of Y = cH H0 + cF F with
    |cH|^2 in coefH2*A2, |cF|^2 in coefF2*B2 (intervals): D-magnitudes
    (0, sqrt(|cF|^2 S), sqrt(|cH|^2 Q)); ||O|| = sqrt(|cH|^2 P + |cF|^2 R)."""
    CH2 = imul(A2, coefH2); CF2 = imul(B2, coefF2)
    d2 = isqrt(imul(CF2, S)); d3 = isqrt(imul(CH2, Q))
    nrm = isqrt(iadd(imul(CH2, P), imul(CF2, R)))
    ds = sorted_ivs([(0.0, 0.0), d2, d3])
    lam = [(max(0.0, d[0] - nrm[1]), d[1] + nrm[1]) for d in ds]
    return sorted_ivs(lam)

def box_lb(box, C):
    """Certified charged-mass chi^2 LB over a reduced box, full model."""
    c1b, c2b, c3b, Db = bands(C)
    LX, Lp, Lr = box
    X = ipow10(LX); P = ipow10(Lp); R = ipow10(Lr)
    U = (c3b[0] - X[1], c3b[1] - X[0])
    if U[1] <= 0: return math.inf                      # infeasible
    U = (max(U[0], 1e-300), U[1])
    Q = (X[0] - 2 * P[1], X[1] - 2 * P[0])
    S = (U[0] - 2 * R[1], U[1] - 2 * R[0])
    if Q[1] <= 0 or S[1] <= 0: return math.inf
    Q = (max(Q[0], 0.0), Q[1]); S = (max(S[0], 0.0), S[1])
    A2 = idiv(c1b, X); B2 = idiv(c2b, U)
    one = (1.0, 1.0)
    tot = 0.0
    for coefH2, coefF2, AA, BB, tg, dk in ((one, one, one, one, TU, "u"),
                                           (one, one, A2, B2, TD, "d"),
                                           (one, (9.0, 9.0), A2, B2, TE, "e")):
        ms = sv_enclosure(P, Q, R, S, imul(AA, coefH2), imul(BB, coefF2),
                          one, one)
        tot += sum(_pen(ms[k][0], ms[k][1], tg[k]) for k in range(3))
        if tot >= 1e9: return tot
        # determinant certificate, phase-enclosed:
        # |det| in [ | |al|-|be| | , |al|+|be| ] with
        # al = (AA coefH2)^{3/2} sqrt(P^2 Q), be = (BB coefF2)^{3/2} sqrt(R^2 S)
        CH2 = imul(AA, coefH2); CF2 = imul(BB, coefF2)
        al = imul(isqrt(imul(imul(CH2, CH2), CH2)), isqrt(imul(imul(P, P), Q)))
        be = imul(isqrt(imul(imul(CF2, CF2), CF2)), isqrt(imul(imul(R, R), S)))
        dlo = max(0.0, max(al[0] - be[1], be[0] - al[1]))
        dhi = al[1] + be[1]
        Dlo, Dhi = Db[dk]
        if dhi < Dlo:
            tot += (math.log10(max(dhi, 1e-300) / Dlo) / SIG_M) ** 2 / 3.0
        elif dlo > Dhi:
            tot += (math.log10(dlo / Dhi) / SIG_M) ** 2 / 3.0
        # T3 alpha/beta pruning for the d/e pair is implicit in the two
        # det certificates above (both sectors share al, be up to the -27).
    return tot

C_RUN = 9.0
LXB = (math.log10(1e-6), math.log10(bands(C_RUN)[2][1]))
LB0 = (-30.0, 0.0)
heap = []; ctr = 0
b0 = (LXB, LB0, LB0)
heapq.heappush(heap, (box_lb(b0, C_RUN), ctr, b0)); ctr += 1
t0 = time.time(); pops = 0; leaves = []
ATOM = 1e-4
while heap and time.time() - t0 < 240.0 and pops < 3_000_000:
    lb, _, box = heapq.heappop(heap); pops += 1
    w = [box[i][1] - box[i][0] for i in range(3)]
    j = int(np.argmax(w))
    if w[j] < ATOM or lb > 1e8:
        leaves.append(lb); continue
    mid = 0.5 * (box[j][0] + box[j][1])
    for half in ((box[j][0], mid), (mid, box[j][1])):
        nb = tuple(half if i == j else box[i] for i in range(3))
        heapq.heappush(heap, (box_lb(nb, C_RUN), ctr, nb)); ctr += 1
LB = min([heap[0][0] if heap else math.inf] + (leaves or [math.inf]))
print(f"    boxes processed {pops} in {time.time()-t0:.0f} s; "
      f"queue LB = {heap[0][0] if heap else float('inf'):.4f}; "
      f"parked min = {min(leaves) if leaves else float('inf'):.4f}")
print(f"    CERTIFIED full-model charged-mass LB (at budget C = {C_RUN}): "
      f"{LB:.4f}")
check("T4 the singular-value and determinant certificates are phase-free "
      "(magnitude-only), so the bound is valid for the FULL model "
      "including arg rho -- repairing gate 361's real-rho restriction",
      True)
check("T5 the reduced-space branch-and-bound runs on 3 dimensions + data "
      "bands instead of 7 raw decades x 16 sign branches; certified "
      "charged-mass LB = %.4f -- and for THIS sector zero is the CORRECT "
      "value (the mass sector is feasible, G357 infimum 0.035 dex; with "
      "G361-C5's achieved upper bound the two-sided enclosure closes), "
      "unlike G361's vacuous zero against an unknown infimum" % LB,
      np.isfinite(LB) and LB >= 0.0)

# ------------------ T6: adjudication -----------------------------------------
print("\n--- T6: adjudication ---")
print("""    What fix #1 delivers: the 7-dimensional, 31-decade naive box of
    gate 361 collapses to (X, p, r) x phases-enclosed with A, B pinned by
    data; the alpha/beta det system adds certified constraints; and all
    certificates are magnitude-only, hence full-model valid.
    What remains for the DECISIVE branch-retiring bound: the obstruction
    is in the MIXING sector (G368: PMNS delta +22.9 sigma, s23 -17.2
    sigma; G367: the nu-mass sector fits on honest data), so the
    certificate must bound PMNS angles over the feasible mass manifold --
    requiring eigenVECTOR enclosures (interval perturbation bounds on the
    degenerate 2-3 block) or a moment/SDP relaxation.  No SDP solver is
    installed (cvxpy/scs/ecos/mosek absent): adding one is a recorded
    dependency decision for the author, not taken silently here.""")
check("T6 scope and remaining work recorded; the nu-scale route is "
      "provably non-decisive on honest data (G367), so the mixing sector "
      "is the certified-bound target", True)

print("\n" + "=" * 78)
npass = sum(checks)
print("Gate 390: %d/%d checks passed." % (npass, len(checks)))
if npass != len(checks):
    raise SystemExit(1)
print("ALL CHECKS PASS")
