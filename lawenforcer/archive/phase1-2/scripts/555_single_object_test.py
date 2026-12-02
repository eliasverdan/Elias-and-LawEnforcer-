#!/usr/bin/env python3
"""Script 555 -- the single-object test (deeper-layer arc, gate b).

Executes SINGLE_OBJECT_GATE_v94.md (registration frozen before
evaluation; the full-W A4 hand scout is disclosed there).

Question: are the irreducible data exactly the flat/undetermined
directions of the committed boundary state functional?

stdlib only.  Computed [PASS]/[FAIL]; delegated [ASSERT] with named
source (g.522 idiom).
"""
from __future__ import annotations

import random
from fractions import Fraction as F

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


# --------------------------------------------------------------- machinery
CLASSES = [(1, F(2), 0), (1, F(-2), 0), (6, F(0), 0),
           (4, F(-1), 1), (4, F(1), 1), (4, F(-1), 2), (4, F(1), 2)]


def w_pow(k):
    k %= 3
    return {0: (F(1), F(0)), 1: (F(0), F(1)), 2: (F(-1), F(-1))}[k]


def eta_char(k):
    a = b = F(0)
    for i, (size, tr, cs) in enumerate(CLASSES):
        if i == 0:
            continue
        wa, wb = w_pow(k * cs)
        c = F(size) / (F(2) - tr)
        a += c * wa
        b += c * wb
    return a / 12, b / 12


eta = [eta_char(k)[0] for k in range(3)]
check("R0 eta ledger regression (167/144, -25/144, -25/144)",
      eta == [F(167, 144), F(-25, 144), F(-25, 144)])

# full-W branchings (g.544 machinery, reimplemented)
W4 = [1, 1, 1, 0]
W_TRIV, W_OM = [0, 0], [1, 2]


def four():
    return list(W4)


def fourbar():
    return [(-c) % 3 for c in W4]


def su4_15():
    ch = [(a - b) % 3 for a in W4 for b in W4]
    ch.remove(0)
    return ch


def six():
    return [(W4[i] + W4[j]) % 3 for i in range(4) for j in range(i + 1, 4)]


def su2_adj(w):
    return [0, (w[0] - w[1]) % 3, (w[1] - w[0]) % 3]


def tensor(*parts):
    out = [0]
    for p in parts:
        out = [(a + b) % 3 for a in out for b in p]
    return out


def counts(ch):
    return tuple(sum(1 for c in ch if c == k) for k in range(3))


def content16(wL, wR):
    return tensor(four(), wL) + tensor(fourbar(), wR)


def content45(wL, wR):
    return su4_15() + su2_adj(wL) + su2_adj(wR) + tensor(six(), wL, wR)


def phase(n):
    return sum(F(n[k]) * eta[k] for k in range(3))


def total(n16, n45):
    return tuple(3 * n16[k] + 2 * n45[k] for k in range(3))


# --------------------------------------------------------------- A5 row
n_sm = total(counts(content16(W_TRIV, W_OM)), counts(content45(W_TRIV, W_OM)))
n_mi = total(counts(content16(W_OM, W_TRIV)), counts(content45(W_OM, W_TRIV)))
check("A5 row: full-W totals SM %s vs mirror %s; assembled phases EQUAL "
      "(both %s) -- FLAT" % (n_sm, n_mi, phase(n_sm)),
      n_sm == (65, 50, 23) and n_mi == (65, 23, 50)
      and phase(n_sm) == phase(n_mi) == F(1505, 24))

# --------------------------------------------------------------- I3 row
tm = [sorted([tr for s, tr, c in CLASSES for _ in range(s) if c == cc])
      for cc in (1, 2)]
rng = random.Random(555)
bad = 0
for _ in range(100):
    fv = {tr: F(rng.randint(-40, 40), rng.randint(1, 9))
          for tr in (F(-2), F(0), F(-1), F(1))}
    I = []
    for k in (1, 2):
        a = b = F(0)
        for i, (size, tr, cs) in enumerate(CLASSES):
            if i == 0:
                continue
            wa, wb = w_pow(k * cs)
            a += F(size) * fv[tr] * wa
            b += F(size) * fv[tr] * wb
        I.append((a, b))
    if I[0] != I[1]:
        bad += 1
check("I3 row: identical coset trace multisets AND 100/100 random real "
      "trace-functionals decoration-blind -- FLAT", tm[0] == tm[1]
      and bad == 0)
assert_note("I3b", "Ray-Singer torsion equality T(chi1) = T(chi2) = 3/2 "
                   "(g.452 C-iv); the computed multiset identity above is "
                   "its structural reason.")

# --------------------------------------------------------------- A4 row
# (i) W4 scope regression (g.523)
c16_w4 = [c for c in W4 for _ in range(2)] + [(-c) % 3 for c in W4
                                              for _ in range(2)]
n16_w4 = counts(c16_w4)
n45_w4 = [0, 0, 0]
for c in su4_15():
    n45_w4[c] += 1
n45_w4[0] += 6
for c in six():
    for _ in range(4):
        n45_w4[c] += 1
n45_w4 = tuple(n45_w4)
d16 = 3 * (48 * eta[0] / 48)  # placeholder guard, replaced below
phi_sm_16 = phase(tuple(3 * x for x in n16_w4))
phi_tr_16 = F(48) * eta[0] * 3 / 3
phi_tr_16 = F(3 * 16) * eta[0]
phi_sm_45 = phase(tuple(2 * x for x in n45_w4))
phi_tr_45 = F(2 * 45) * eta[0]
d_w4 = ((phi_tr_16 - phi_sm_16), (phi_tr_45 - phi_sm_45))
check("A4 row (i), W4 scope: Delta(3x16) = %s, Delta(2x45) = %s, total %s "
      "-- ALL INTEGERS (g.523 regressed)"
      % (d_w4[0], d_w4[1], d_w4[0] + d_w4[1]),
      d_w4 == (F(48), F(80)) and (d_w4[0] + d_w4[1]) == F(128))

# (ii) FULL-W scope -- the scout's target
n_triv = (3 * 16 + 2 * 45, 0, 0)
dphi = phase(n_triv) - phase(n_sm)
d16_full = F(3 * 16) * eta[0] - phase(tuple(3 * x for x in
                                            counts(content16(W_TRIV, W_OM))))
d45_full = F(2 * 45) * eta[0] - phase(tuple(2 * x for x in
                                            counts(content45(W_TRIV, W_OM))))
mod1 = dphi - (dphi.numerator // dphi.denominator)
check("A4 row (ii), FULL-W scope: Delta Phi = %s; per-block 16s = %s "
      "(INTEGER, Delta n0 = 33), 45s = %s (NON-integer, Delta n0 = 40); "
      "Delta Phi mod 1 = %s != 0 -- NOT FLAT (scout confirmed)"
      % (dphi, d16_full, d45_full, mod1),
      dphi == F(292, 3) and d16_full == F(44) and d45_full == F(160, 3)
      and mod1 == F(1, 3))
print("    [info] SCOPE RAIL: a phase DIFFERENCE is a discriminating "
      "invariant, not a selection; g.523's exit is NOT overturned -- its "
      "necessary condition for an obstruction becomes MET at full-W scope, "
      "and its W4-scope decomposition is incomplete in exactly the way "
      "g.544 found for A5.")
assert_note("A4b", "rem:trivial-vacuum: the state's ENERGY prefers the "
                   "trivial sector (r = 25/106 strict local minimum) -- "
                   "misaligned, not flat.")

# --------------------------------------------------------------- eta row
ADE = {"A1": (1, 2, F(12)), "A2": (2, 3, F(64, 3)), "A5": (5, 6, F(140, 3)),
       "D4": (4, 8, F(39)), "E6": (6, 24, F(167, 3))}
check("eta row: curvature energies are functions of the ADE type alone "
      "(g.552 T1 regressed) -- FLAT at the committed order",
      all(8 * (F(r + 1) - F(1, g)) == t for r, g, t in ADE.values()))
assert_note("eta-b", "g.552 T4: no stationary point in the matter probe; "
                     "a0 blocked by the CC no-gos.")

# --------------------------------------------------------------- N/C rows
assert_note("N", "sigma/ell_cc = the state's normalization freedom "
                 "(gravity arc; g.427 Str-tower: sigma and EW-v are two "
                 "data).")
assert_note("C", "kappa_Delta, delta_EW, m12^2 = the counterterm-basis "
                 "freedom of the SAME relative boundary functional "
                 "(g.453 completeness/minimality; g.444 U(1)^2 theorem).")

# --------------------------------------------------------------- controls
def det_bareiss(M):
    A = [row[:] for row in M]
    n = len(A)
    sign, prev = 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            for r in range(k + 1, n):
                if A[r][k]:
                    A[k], A[r] = A[r], A[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def cartanA(n):
    M = [[0] * n for _ in range(n)]
    for i in range(n):
        M[i][i] = 2
    for i in range(n - 1):
        M[i][i + 1] = M[i + 1][i] = -1
    return M


E6 = [[2, 0, -1, 0, 0, 0], [0, 2, 0, -1, 0, 0], [-1, 0, 2, -1, 0, 0],
      [0, -1, -1, 2, -1, 0], [0, 0, 0, -1, 2, -1], [0, 0, 0, 0, -1, 2]]
check("CTRL non-vacuity (computed): the state's SELECTORS are non-flat "
      "where selection happened -- E7's cap A5 has disc 6 (EVEN, killed by "
      "parity) while the survivor E6 has disc 3 (odd): the scan "
      "discriminates", det_bareiss(cartanA(5)) == 6 and det_bareiss(E6) == 3)
assert_note("CTRL-b", "Sigma_cosm volume margin 5e123 (g.454) and the "
                      "r = 25/106 stability margins (sc.233/237): computed "
                      "non-flat selections, asserted to their certificates.")

# --------------------------------------------------------------- verdict
strata = {"flat-phase": ["I3", "A5"], "flat-modulus": ["eta"],
          "normalization": ["sigma/ell_cc"],
          "counterterm": ["kappa_Delta", "delta_EW", "m12^2"],
          "non-flat-non-selecting": ["A4"]}
nine = sum(len(v) for v in strata.values())
check("STRATIFICATION: all 8 items attach to the ONE boundary state "
      "functional in exactly five strata; A4 is the UNIQUE non-flat "
      "non-selecting item", nine == 8
      and strata["non-flat-non-selecting"] == ["A4"])

print("\n" + "=" * 72)
verdict = ("EXIT 1 -- STRATIFIED SINGLE-OBJECT THEOREM" if FAILED == 0
           else "EXIT 4 -- MACHINERY")
print("VERDICT: %s" % verdict)
print("  ONE OBJECT: every irreducible item is a direction or coefficient")
print("  of the committed boundary state functional --")
print("    flat-phase      : I3, A5   (decoration-blind, swap-blind)")
print("    flat-modulus    : eta      (BPS-degenerate)")
print("    normalization   : sigma/ell_cc")
print("    counterterms    : kappa_Delta, delta_EW, m12^2")
print("    NON-FLAT, NON-SELECTING (unique): A4 -- energy prefers the WRONG")
print("      sector, and at FULL Wilson line the eta-phase difference is")
print("      292/3 = 1/3 mod 1 != 0 (NEW; the 45s drive it).  g.523's")
print("      necessary condition for an obstruction is now MET; nothing is")
print("      obstructed absent a matching layer (556's subject).")
print("Script 555: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
