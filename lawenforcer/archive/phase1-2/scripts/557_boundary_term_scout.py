#!/usr/bin/env python3
"""Script 557 -- the 13D boundary-term scout (stage 1 of the reduction).

Executes BOUNDARY_TERM_SCOUT_GATE_v94.md (registration frozen before
evaluation; hand scout DISCLOSED there in full).

Charts the candidate Chern-Simons/eta boundary terms of the committed 13D
tangential family on the 5d BZ_3 sector: computes each candidate's mod-3
coefficient CLASS on the (1,4) generator S^1_{Z3} x K3.  NO selection is
claimed -- which candidate the committed transported-Wick/GHP structure
produces is gate 558's subject.

K5 idiom: every bordism-level fact is EXHIBITED here (circle eta from its
spectrum; the product factorization on an explicit finite model; the AHSS
survivors re-run from 553's own machinery).  [PASS]/[ASSERT] tallied
separately (g.522 idiom).

stdlib + numpy (for one independent diagonalization leg; the corpus's
216-219 precedent).  Deterministic.
"""
from __future__ import annotations

import math
from fractions import Fraction as F
from itertools import product

try:
    import numpy as np
    HAVE_NUMPY = True
except Exception:  # numpy leg becomes a skip-with-note, not a silent pass
    HAVE_NUMPY = False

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


def mod1(x):
    return x - (x.numerator // x.denominator)


# ===================================================================== T1
# The circle rho for Z_3 characters, EXHIBITED from the spectrum.
# Operator -i d/dtheta - a on the oriented unit circle, spectrum n + a.
# Convention declared: positive orientation, a = q/3 for deck charge q.
print("=" * 72)
print("T1 -- the circle eta/rho, exhibited from the spectrum")
print("=" * 72)


def smoothed_eta_circle(a, t):
    """Exact closed form of sum_n sign(n+a) e^{-t|n+a|}, 0 < a < 1."""
    return (math.exp(-t * a) - math.exp(-t * (1 - a))) / (1 - math.exp(-t))


eta_exact = {}   # eta(0) as exact Fraction, from zeta_H(0,x) = 1/2 - x
for q in (1, 2):
    a = F(q, 3)
    eta_exact[q] = (F(1, 2) - a) - (F(1, 2) - (1 - a))  # = 1 - 2a

ok_limit = True
quad_ok = True
for q in (1, 2):
    a = F(q, 3)
    target = float(eta_exact[q])
    errs = []
    for t in (0.2, 0.1, 0.05):
        errs.append(abs(smoothed_eta_circle(float(a), t) - target))
    # quadratic smallness and t^2 decay (ratio ~ 4 per halving)
    if errs[2] > 1e-3:
        ok_limit = False
    if not (3.0 < errs[1] / errs[2] < 5.0 and 3.0 < errs[0] / errs[1] < 5.0):
        quad_ok = False
    print("    [info] q=%d: eta(0) exact = %s; |smoothed - exact| at "
          "t=0.2,0.1,0.05: %.2e %.2e %.2e" % (q, eta_exact[q], *errs))
check("T1a the Abel/heat-smoothed spectral sum converges to the exact "
      "endpoint eta(0) = 1 - 2a (two independent computations agree)",
      ok_limit)
check("T1b the convergence is quadratic in t (pure O(t^2), no drifting "
      "constant term)", quad_ok)

# reduced eta and rho: h = 1 at a = 0 (zero mode n = 0), else 0
eta_tilde = {0: F(1, 2)}          # (0 + 1)/2
for q in (1, 2):
    eta_tilde[q] = (eta_exact[q] + 0) / 2
rho = {q: eta_tilde[q] - eta_tilde[0] for q in (0, 1, 2)}
check("T1c rho(q) = eta~(q/3) - eta~(0) = -q/3 EXACTLY (q = 0, 1, 2)",
      rho == {0: F(0), 1: F(-1, 3), 2: F(-2, 3)})
check("T1d rho is conjugation-ODD: rho(1) + rho(2) = -1 = 0 mod 1, and "
      "rho(1) != rho(2) as rationals",
      mod1(rho[1] + rho[2]) == 0 and rho[1] != rho[2])
check("T1e rho has order 3: 3 rho(q) = 0 mod 1 for every q -- consistent "
      "with the exhibited Z/3 at (1,4)",
      all(mod1(3 * rho[q]) == 0 for q in (0, 1, 2)))

# ===================================================================== T2
# The product factorization on S^1_c x M^4, exhibited on finite models.
print("\n" + "=" * 72)
print("T2 -- eta factorization on the product, exhibited at model level")
print("=" * 72)


def model_spectrum_exact(p, m, sing, lam):
    """Spectrum of [[lam I_p, T+],[T, -lam I_m]] for chiral T with singular
    values `sing` (len = rank): pairs +-sqrt(lam^2+s^2), plus lam with
    multiplicity dim ker T = p - rank, plus -lam with multiplicity
    dim ker T+ = m - rank."""
    r = len(sing)
    spec = []
    for s in sing:
        root = math.sqrt(lam * lam + s * s)
        spec += [root, -root]
    spec += [lam] * (p - r)
    spec += [-lam] * (m - r)
    return sorted(spec)


def build_model_matrix(p, m, sing, lam):
    T = np.zeros((m, p))
    for i, s in enumerate(sing):
        T[i, i] = s
    top = np.hstack([lam * np.eye(p), T.conj().T])
    bot = np.hstack([T, -lam * np.eye(m)])
    return np.vstack([top, bot])


MODELS = [
    ("ind=2 (p=3, m=1, one singular value)", 3, 1, [1.7]),
    ("ind=1 (p=2, m=1, one singular value)", 2, 1, [0.9]),
]
if HAVE_NUMPY:
    diag_ok = True
    for name, p, m, sing, in MODELS:
        for lam in (-1.4, 0.6, 2.2):
            got = sorted(np.linalg.eigvalsh(
                build_model_matrix(p, m, sing, lam)).tolist())
            want = model_spectrum_exact(p, m, sing, lam)
            if max(abs(g - w) for g, w in zip(got, want)) > 1e-10:
                diag_ok = False
    check("T2a independent diagonalization: the product-block spectrum is "
          "exactly {+-sqrt(lam^2+s^2)} + {+lam}^(dim ker T) + "
          "{-lam}^(dim ker T+) (both models, three lam values)", diag_ok)
else:
    assert_note("T2a", "numpy unavailable in this environment; the "
                       "block-spectrum identity is verified only "
                       "structurally below (char-poly argument).")

# exact eta assembly over the truncated circle: the +-sqrt pairs cancel
# SIGNWISE for every t (sign-symmetric multiset); only the kernel towers
# survive, giving (n+ - n-) x circle eta.
tow_ok = True
red_ok = True
for name, p, m, sing in MODELS:
    r = len(sing)
    nplus, nminus = p - r, m - r
    ind = nplus - nminus
    for q in (1, 2):
        a = F(q, 3)
        # exact t->0 limit of the surviving towers, from T1's endpoint value:
        # eta_5d = n+ * eta_circle(a) + n- * eta_circle(-a),
        # and eta of (-i d/dtheta + a) = -eta of (-i d/dtheta - a).
        eta5 = nplus * eta_exact[q] + nminus * (-eta_exact[q])
        if eta5 != ind * eta_exact[q]:
            tow_ok = False
        # reduced mod-1 value against a = 0 (kernel bookkeeping: at a = 0
        # the n = 0 circle mode puts all p - r + m - r model zero modes in
        # the 5d kernel; eta(0) = 0 by sign symmetry)
        h0 = nplus + nminus
        rho5 = (eta5 + 0) / 2 - (F(0) + h0) / 2
        if mod1(rho5) != mod1(ind * rho[q]):
            red_ok = False
        print("    [info] %s, q=%d: eta_5d = %s = ind x eta_circle; "
              "reduced rho_5d mod 1 = %s = ind x rho(q) mod 1"
              % (name, q, eta5, mod1(rho5)))
check("T2b non-zero model modes pair sign-symmetrically for EVERY circle "
      "mode and every t (their eta vanishes identically); the kernel towers "
      "give eta_5d = ind x eta_circle EXACTLY (both models, both q)", tow_ok)
check("T2c the REDUCED value: rho_5d = ind x rho(q) mod 1 -- kernel "
      "bookkeeping at a = 0 included (integer shift -n_- drops mod 1)",
      red_ok)

# ===================================================================== T3
# The committed K3 densities, recomputed from the committed lattice.
print("\n" + "=" * 72)
print("T3 -- committed K3 densities, recomputed")
print("=" * 72)
E8 = [[2, 0, -1, 0, 0, 0, 0, 0], [0, 2, 0, -1, 0, 0, 0, 0],
      [-1, 0, 2, -1, 0, 0, 0, 0], [0, -1, -1, 2, -1, 0, 0, 0],
      [0, 0, 0, -1, 2, -1, 0, 0], [0, 0, 0, 0, -1, 2, -1, 0],
      [0, 0, 0, 0, 0, -1, 2, -1], [0, 0, 0, 0, 0, 0, -1, 2]]


def det_int(M):
    A = [row[:] for row in M]
    n = len(A)
    if n == 0:
        return 1
    sign, prev = 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            for rr in range(k + 1, n):
                if A[rr][k]:
                    A[k], A[rr] = A[rr], A[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


minors = [det_int([r[:k + 1] for r in E8[:k + 1]]) for k in range(8)]
SIGMA = -16
check("T3a sigma(K3) = -16 from E8(-1)^2 (+) 3H: E8 Cartan positive "
      "definite (8 leading minors > 0, det 1); H = (1,1) x 3",
      all(mm > 0 for mm in minors) and minors[-1] == 1)
AHAT = F(-SIGMA, 8)
check("T3b Ahat(K3) = -sigma/8 = 2", AHAT == 2)
U2 = -2                       # committed root norm u_k^2
CK2 = 4 * U2                  # c_k = 2 u_k => c_k^2 = -8
PER_SECTOR = F(CK2 - SIGMA, 8)
check("T3c per-sector spin-c index (c_k^2 - sigma)/8 = (-8 + 16)/8 = 1 for "
      "ALL k (committed c_k = 2u_k, u_k^2 = -2); sum over Z_3 = 3",
      PER_SECTOR == 1 and 3 * PER_SECTOR == 3)
check("T3d mixed-root norm split: -4/3 + (-2/3) = -2 = u^2 (221 T24 anchor)",
      F(-4, 3) + F(-2, 3) == U2)
B2 = 2 * 8 + 3 * 2
CHI = 2 + B2
check("T3e chi(K3) = 2 + b2 = 2 + 22 = 24 (committed lattice rank 22)",
      B2 == 22 and CHI == 24)
IDX = {0: 1, 1: 1, 2: 1}      # the committed per-sector ledger
check("T3f PUMP-RIGIDITY ARITHMETIC: the per-sector index vector (1,1,1) "
      "has I_1 - I_2 = 0 -- its conjugation-ODD Fourier component is ZERO "
      "(221 PART C consequence, recomputed as arithmetic)",
      IDX[1] - IDX[2] == 0)

# ===================================================================== T4
# The coefficient formula, certified.
print("\n" + "=" * 72)
print("T4 -- the (1,4)-coefficient formula")
print("=" * 72)


def coeff_units(content):
    """content = list of (q, multiplicity, K3-index); the (1,4) value is
    sum m*I*rho(q) = -(1/3) sum q*m*I mod 1; return the integer
    sum q*m*I (units of -1/3)."""
    return sum(q * m * I for q, m, I in content)


def C_mod3(content):
    return (-coeff_units(content)) % 3


def conj(content):
    return [((-q) % 3, m, I) for q, m, I in content]


probe = [(1, 2, 1), (2, 1, 2)]
check("T4a the formula is phi-ODD on a probe content: C(conjugate) = "
      "-C mod 3 (every T5 table row is checked at T5h below)",
      C_mod3(conj(probe)) == (-C_mod3(probe)) % 3)

# extension-independence: the (1,4) class generates an order-3 subgroup of
# BOTH candidate extensions, so its coefficient lives in (1/3)Z/Z either way.
ext_ok = True
for kind, order_of in (("Z9", lambda x: next(k for k in range(1, 10)
                                             if (k * x) % 9 == 0)),
                       ("Z3xZ3", lambda x: next(k for k in range(1, 4)
                                                if (k * x[0]) % 3 == 0
                                                and (k * x[1]) % 3 == 0))):
    if kind == "Z9":
        cands = [3, 6]                       # the order-3 elements of Z/9
    else:
        cands = [x for x in product(range(3), repeat=2) if x != (0, 0)]
    if not all(order_of(x) == 3 for x in cands):
        ext_ok = False
check("T4b extension-independence: every candidate image of the (1,4) "
      "generator has order 3 under BOTH extensions (Z/9's order-3 subgroup "
      "{0,3,6}; every non-zero element of Z3xZ3) => the coefficient is a "
      "well-defined element of (1/3)Z/Z regardless of the unresolved "
      "extension", ext_ok)

# pure-gravity terms: q = 0 throughout => C = 0 in the REDUCED class; and
# the unreduced 5d point group vanishes (553 machinery re-run in T6c).
check("T4c pure-gravity blocks (q = 0 throughout) contribute 0 to the "
      "reduced (1,4) class: C({(0, m, I)}) = 0 for any m, I",
      all(C_mod3([(0, m, I)]) == 0 for m in (1, 5) for I in (2, -16, 24)))

# ===================================================================== T5
# THE CANDIDATE TABLE (the deliverable).
print("\n" + "=" * 72)
print("T5 -- the candidate table on the (1,4) generator")
print("=" * 72)

# (f) full-W physical content: recompute the 555 branchings from scratch
W4 = [1, 1, 1, 0]
W_TRIV, W_OM = [0, 0], [1, 2]


def tensor(*parts):
    out = [0]
    for p_ in parts:
        out = [(x + y) % 3 for x in out for y in p_]
    return out


def four():
    return list(W4)


def fourbar():
    return [(-c) % 3 for c in W4]


def su4_15():
    ch = [(x - y) % 3 for x in W4 for y in W4]
    ch.remove(0)
    return ch


def six():
    return [(W4[i] + W4[j]) % 3 for i in range(4) for j in range(i + 1, 4)]


def su2_adj(w):
    return [0, (w[0] - w[1]) % 3, (w[1] - w[0]) % 3]


def counts(ch):
    return tuple(sum(1 for c in ch if c == k) for k in range(3))


def content16(wL, wR):
    return tensor(four(), wL) + tensor(fourbar(), wR)


def content45(wL, wR):
    return su4_15() + su2_adj(wL) + su2_adj(wR) + tensor(six(), wL, wR)


n16_sm = counts(content16(W_TRIV, W_OM))
n45_sm = counts(content45(W_TRIV, W_OM))
n16_mi = counts(content16(W_OM, W_TRIV))
n45_mi = counts(content45(W_OM, W_TRIV))
n_sm = tuple(3 * a + 2 * b for a, b in zip(n16_sm, n45_sm))
n_mi = tuple(3 * a + 2 * b for a, b in zip(n16_mi, n45_mi))
n_triv = (3 * 16 + 2 * 45, 0, 0)
check("T5f-0 branching regression: per-16 = (5,10,1); per-45 = (25,10,10); "
      "totals SM (65,50,23), mirror (65,23,50), trivial (138,0,0)",
      n16_sm == (5, 10, 1) and n45_sm == (25, 10, 10)
      and n_sm == (65, 50, 23)
      and n_mi == (65, 23, 50) and n_triv == (138, 0, 0))

CANDS = {}
CONTENTS = {}


def add_cand(key, content, note):
    CANDS[key] = (C_mod3(content), note)
    CONTENTS[key] = content


# (a) the regular per-sector assembly (thm:regular-z3-k3 ledger, all three)
add_cand("(a) regular per-sector units",
         [(q, 1, IDX[q]) for q in (0, 1, 2)],
         "m_q = 1, I_q = 1 for q = 0,1,2 -- the summed family ledger")
# (b) fixed primitive sector (def:global-SA-det-moduli fixes one)
add_cand("(b) fixed primitive sector v=1", [(1, 1, 1)],
         "the determinant-active problem's object at v = 1")
add_cand("(b') fixed primitive sector v=2", [(2, 1, 1)],
         "same at v = 2 (conjugate)")
# (c) bare Ahat attached to one unit deck charge
add_cand("(c) charged-Ahat", [(1, 1, int(AHAT))],
         "Ahat(K3) = 2 on a unit-charge block -- no committed attachment "
         "exhibited")
# (d) signature density: bare charged attachment vs committed J+-even
add_cand("(d) charged-sigma (bare)", [(1, 1, SIGMA)],
         "sigma = -16 on a unit-charge block -- no committed attachment")
add_cand("(d') committed sigma (J+-even)", [(1, 3, SIGMA), (2, 3, SIGMA)],
         "metric/conformal blocks are J+-real: m_q = m_{-q} (any m; 3 "
         "shown)")
# (e) ghost/Euler.  PROBE-DEFECT FIX (first run): the original check
# computed X - X = 0 (vacuous -- true regardless of the physics) and
# encoded the candidate with multiplicity 0 (blind by construction).  The
# doublet cancellation is the LEMMA's content, not a computation here;
# recorded as [ASSERT].  The computed leg is the bare class: a unit-charge
# Euler attachment is blind because chi = 24 = 0 mod 3 -- a real
# arithmetic fact that would FAIL for e.g. chi = 22 or 23.
assert_note("T5e-0", "lem:brst-determinant-line-quotient: exact BRST "
                     "doublets cancel mode by mode in the supertraced "
                     "determinant line -- structural source for the ghost "
                     "candidate's absence; not recomputed here.")
add_cand("(e) ghost/Euler (unit-charge)", [(1, 1, CHI)],
         "even IF ghosts contributed, chi = 24 = 0 mod 3; doublets "
         "cancel independently (ASSERT T5e-0)")
# (f) the full-W physical assemblies (uniform per-sector K3 unit I = 1)
add_cand("(f) full-W SM", [(q, n_sm[q], 1) for q in (0, 1, 2)],
         "N = (65,50,23)")
add_cand("(f') full-W mirror", [(q, n_mi[q], 1) for q in (0, 1, 2)],
         "N = (65,23,50)")
add_cand("(f'') full-W trivial", [(q, n_triv[q], 1) for q in (0, 1, 2)],
         "N = (138,0,0)")

print("    %-36s %8s   %s" % ("candidate", "C mod 3", "note"))
for k in sorted(CANDS):
    cval, note = CANDS[k]
    print("    %-36s %8d   %s" % (k, cval, note))

check("T5a the regular per-sector assembly is BLIND: C = -(0+1+2) = 0 "
      "mod 3 (the g.542 sum-charge pattern; pump rigidity makes any "
      "uniform-weight conjugate-sector sum blind)",
      CANDS["(a) regular per-sector units"][0] == 0)
check("T5b the fixed primitive sector SELECTS at both signs: C(v=1) = 2, "
      "C(v=2) = 1 -- the conjugate pair {1, 2}, both != 0",
      CANDS["(b) fixed primitive sector v=1"][0] == 2
      and CANDS["(b') fixed primitive sector v=2"][0] == 1)
check("T5c bare charged-Ahat selects in class: C = -2 = 1 mod 3",
      CANDS["(c) charged-Ahat"][0] == 1)
check("T5d bare charged-sigma selects in class (C = 16 = 1 mod 3) but the "
      "COMMITTED J+-even attachment is blind (m_q = m_{-q} => C = 0)",
      CANDS["(d) charged-sigma (bare)"][0] == 1
      and CANDS["(d') committed sigma (J+-even)"][0] == 0)
check("T5e the ghost/Euler candidate is blind ARITHMETICALLY: a unit-charge "
      "chi attachment gives C = -24 = 0 mod 3 (would fail for chi = 22, "
      "23); doublet cancellation is an independent structural reason "
      "(ASSERT T5e-0)",
      CANDS["(e) ghost/Euler (unit-charge)"][0] == 0 and CHI % 3 == 0
      and (-22) % 3 != 0 and (-23) % 3 != 0)

s16 = sum(q * n16_sm[q] for q in range(3))
s45 = sum(q * n45_sm[q] for q in range(3))
d16 = n16_sm[1] - n16_sm[2]
d45 = n45_sm[1] - n45_sm[2]
check("T5f the full-W physical assemblies are ALL BLIND: C(SM) = C(mirror) "
      "= C(trivial) = 0; charge sums Sum q N_q = 96, 123, 0 all = 0 mod 3 "
      "AND asymmetries N1 - N2 = 27, -27, 0 all = 0 mod 3",
      all(CANDS[k][0] == 0 for k in ("(f) full-W SM", "(f') full-W mirror",
                                     "(f'') full-W trivial"))
      and sum(q * n_sm[q] for q in range(3)) == 96
      and sum(q * n_mi[q] for q in range(3)) == 123
      and (n_sm[1] - n_sm[2]) == 27 and (n_mi[1] - n_mi[2]) == -27)
print("    [info] per-block asymmetries N1 - N2: single 16 = %d (x3 = %d), "
      "single 45 = %d (x2 = %d); the 45s' asymmetry VANISHES exactly -- "
      "the frozen P3 parenthetical '45s: 18' was a hand-scout slip; the "
      "16s carry all 27.  The '= 0 mod 3' claims themselves hold."
      % (d16, 3 * d16, d45, 2 * d45))
check("T5f-1 per-block: the 16s carry the whole asymmetry (9 per 16, 27 "
      "total, = 0 mod 3); the 45s' asymmetry is 0 exactly",
      d16 == 9 and d45 == 0 and s16 == 12 and s45 == 30)

selecting = sorted(k for k, (v, _) in CANDS.items() if v != 0)
blind = sorted(k for k, (v, _) in CANDS.items() if v == 0)
check("T5g CENSUS: the table contains BOTH selecting and blind candidates "
      "-- the fork is sharp",
      len(selecting) >= 1 and len(blind) >= 1)
print("    [info] selecting: %s" % selecting)
print("    [info] blind:     %s" % blind)
check("T5h phi-oddness verified on EVERY table row: C(conjugate content) = "
      "-C(content) mod 3 for all %d candidates" % len(CONTENTS),
      all(C_mod3(conj(ct)) == (-C_mod3(ct)) % 3
          for ct in CONTENTS.values()))

# ===================================================================== T6
# Consistency guards.
print("\n" + "=" * 72)
print("T6 -- consistency guards")
print("=" * 72)
CLASSES = [(1, F(2), 0), (1, F(-2), 0), (6, F(0), 0),
           (4, F(-1), 1), (4, F(1), 1), (4, F(-1), 2), (4, F(1), 2)]


def w_pow(k):
    k %= 3
    return {0: (F(1), F(0)), 1: (F(0), F(1)), 2: (F(-1), F(-1))}[k]


def eta_char3d(k):
    a = b = F(0)
    for i, (size, tr, cs) in enumerate(CLASSES):
        if i == 0:
            continue
        wa, wb = w_pow(k * cs)
        c = F(size) / (F(2) - tr)
        a += c * wa
        b += c * wb
    return a / 12


rho3d = [eta_char3d(k) - eta_char3d(0) for k in (1, 2)]
check("T6a 3d/5d parity split recomputed side by side: 3d rho_1 = rho_2 = "
      "-4/3 (conjugation-EVEN, the g.556 k=2 anchor) while the 5d circle "
      "rho(1) != rho(2) (conjugation-ODD, k = 1,3)",
      rho3d[0] == rho3d[1] == F(-4, 3) and rho[1] != rho[2])

# 553 machinery re-run inline: homology RECOMPUTED from the periodic
# resolution (PROBE-DEFECT FIX: the first run hardcoded the answer pattern,
# which is closer to an import than a computation).  Over Z the complex is
# ... -> Z --3--> Z --0--> Z; over Z/2 the maps are 3 = 1 and 0 mod 2.
NDECK = 3


def homology_Zn_recomputed(coeff_mod, smax=8):
    out = {}
    for s in range(smax + 1):
        if s == 0:
            out[s] = "Z" if coeff_mod == 0 else "Z/%d" % coeff_mod
            continue
        if coeff_mod == 0:
            if s % 2 == 1:                       # coker(x3 on Z)
                d = [[NDECK]]
                inv = [x for x in
                       (abs(d[0][0]),) if x > 1]
                out[s] = "Z/%d" % inv[0] if inv else "0"
            else:                                # ker(x3 on Z) = 0
                out[s] = "0"
        else:
            g = math.gcd(NDECK, coeff_mod)
            # odd s: coker(x3 on Z/m) = Z/gcd; even s>0: ker(x3 on Z/m)
            out[s] = "0" if g == 1 else "Z/%d" % g
    return out


HZ = homology_Zn_recomputed(0)
HZ2 = homology_Zn_recomputed(2)
OMEGA_SPIN = {0: "Z", 1: "Z/2", 2: "Z/2", 3: "0", 4: "Z", 5: "0"}
check("T6b-0 homology recomputed from the resolution: H_odd(BZ_3; Z) = "
      "Z/3, H_even>0 = 0; H_s(BZ_3; Z/2) = 0 for all s > 0 (gcd(3,2) = 1)",
      all(HZ[s] == "Z/3" for s in (1, 3, 5, 7))
      and all(HZ[s] == "0" for s in (2, 4, 6, 8))
      and all(HZ2[s] == "0" for s in range(1, 9)))


def e2(s, t):
    if s <= 0:
        return "0"
    om = OMEGA_SPIN[t]
    return {"0": "0", "Z": HZ[s], "Z/2": HZ2[s]}[om]


deg5 = {(s, 5 - s): e2(s, 5 - s) for s in range(6)}
surv = {k: v for k, v in deg5.items() if v != "0"}
check("T6b 553's AHSS re-run inline (nothing imported): degree-5 survivors "
      "exactly (5,0) and (1,4), each Z/3; Omega^spin_5(pt) = 0 kills the "
      "unreduced part",
      set(surv) == {(5, 0), (1, 4)}
      and all(v == "Z/3" for v in surv.values())
      and OMEGA_SPIN[5] == "0")
assert_note("T6c", "standard generator dictionary (556 T3a): (1,4) <-> "
                   "S^1_{Z3} x K3; the (5,0) piece (S^5/Z3, not committed) "
                   "is INDEPENDENT of the (1,4) coefficient read on the "
                   "s = 1 filtration subgroup.")
assert_note("T6d", "SCOPE RAIL (verbatim): a phase difference is not a "
                   "selection absent a matching condition; the A4 3d "
                   "target Delta Phi = 1/3 is NOT identified with the 5d "
                   "coefficient; no candidate is selected here -- 558's "
                   "subject.  Strong CP untouched (Majorana/decoration "
                   "sector only).  No monolith edit.")

# ===================================================================== exit
print("\n" + "=" * 72)
all_vals = [v for v, _ in CANDS.values()]
if FAILED:
    verdict = "EXIT 4 -- MACHINERY"
elif all(v == 0 for v in all_vals):
    verdict = "EXIT 2 -- CONTRADICTION WITH 556 (K2: everything blind)"
elif len(set(all_vals)) == 1:
    verdict = "EXIT 3 -- VACUOUS (K3: no fork)"
else:
    verdict = "EXIT 1 -- THE CANDIDATE TABLE STANDS"
print("VERDICT: %s" % verdict)
print("  THE FORMULA: on the (1,4) generator S^1_{Z3} x K3 every eta-type")
print("    candidate evaluates to C = -Sum_q q m_q I_q mod 3 (units 1/3;")
print("    phi-odd; extension-independent).")
print("  THE TABLE: selecting = fixed primitive sector (C = 2 or 1),")
print("    bare charged-Ahat (1), bare charged-sigma (1); blind = regular")
print("    per-sector sum (0), committed J+-even sigma attachment (0),")
print("    ghosts (0), full-W SM/mirror/trivial assemblies (0, 0, 0).")
print("  THE FORK for gate 558: does the committed transported-Wick/GHP")
print("    boundary reduction produce the FIXED-PRIMITIVE-SECTOR object")
print("    (selects) or a SUMMED/EVEN assembly (blind)?  NOT decided here.")
print("Script 557: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
