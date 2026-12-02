#!/usr/bin/env python3
"""Script 544 -- the A5 reality no-go.

Executes A5_REALITY_NOGO_GATE_v94.md (registration frozen before
evaluation; full disclosure of the hand scout in its SS0).

Closes the gap in gate 523: that gate's sector decomposition used W_4
ALONE, which is L<->R symmetric by construction and therefore cannot see
A5.  Here the FULL committed Wilson line W = (W_4, W_L, W_R) is used, and
the blindness is generalised from one invariant (eta) to the whole family
of trace-determined boundary invariants.

Method: everything recomputed from bare T* class data and the Pati-Salam
branchings in exact rational / cyclotomic arithmetic.  Committed values
appear only as regression targets.  Computed checks print [PASS]/[FAIL];
delegated statements print [ASSERT] with a named source and are tallied
separately (the gate-522 idiom).

Dependencies: stdlib (fractions, random).  Deterministic (fixed seed).
"""
from __future__ import annotations

import random
from fractions import Fraction as F

PASSED = 0
FAILED = 0
ASSERTED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    ok = bool(cond)
    if ok:
        PASSED += 1
    else:
        FAILED += 1
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                         (" -- " + detail) if detail else ""))


def assert_note(name, text):
    global ASSERTED
    ASSERTED += 1
    print("[ASSERT] %s -- %s" % (name, text))


# ===================================================================== 1
# Bare T* class data.  T* = binary tetrahedral, order 24.
# (size, trace, coset) with coset = image in Z_3 = T*/Q_8.
CLASSES = [
    (1, F(2), 0),    # identity
    (1, F(-2), 0),   # central -1
    (6, F(0), 0),    # order 4
    (4, F(-1), 1),   # order 3
    (4, F(1), 1),    # order 6
    (4, F(-1), 2),   # order 3 (other coset)
    (4, F(1), 2),    # order 6 (other coset)
]
check("A1 |T*| = 24 from class sizes",
      sum(s for s, _, _ in CLASSES) == 24)
check("A2 each Z_3 coset has 8 elements",
      all(sum(s for s, _, c in CLASSES if c == k) == 8 for k in (0, 1, 2)))

# omega as an exact cyclotomic pair (a + b*omega), omega^2 = -1 - omega.
def w_pow(k):
    """omega^k as (a, b) meaning a + b*omega, exact."""
    k %= 3
    return {0: (F(1), F(0)), 1: (F(0), F(1)), 2: (F(-1), F(-1))}[k]


def eta_of_character(k):
    """eta(chi_k) = (1/12) sum_{g != 1} chi_k(g)/(2 - tr g), exact.

    chi_k is the Z_3 character: value omega^(k * coset(g)).
    Returns (a, b) with the value a + b*omega; must come out rational
    (b == 0) for the ledger to be real."""
    a = F(0)
    b = F(0)
    for i, (size, tr, coset) in enumerate(CLASSES):
        if i == 0:
            continue                       # exclude the identity
        wa, wb = w_pow(k * coset)
        coeff = F(size) / (F(2) - tr)
        a += coeff * wa
        b += coeff * wb
    return a / 12, b / 12


eta = [eta_of_character(k) for k in range(3)]
for k in range(3):
    check("A3.%d eta(chi_%d) is REAL (omega-coefficient = 0)" % (k, k),
          eta[k][1] == 0, "value %s" % eta[k][0])
eta_r = [e[0] for e in eta]
check("A4 REGRESSION: eta(chi_0) = 167/144",
      eta_r[0] == F(167, 144), str(eta_r[0]))
check("A5 REGRESSION: eta(chi_1) = eta(chi_2) = -25/144",
      eta_r[1] == F(-25, 144) and eta_r[2] == F(-25, 144),
      "%s, %s" % (eta_r[1], eta_r[2]))
rho10 = eta_r[1] - eta_r[0]
rho20 = eta_r[2] - eta_r[0]
check("A6 REGRESSION (gate 436): rho_10 = rho_20 = -4/3",
      rho10 == F(-4, 3) and rho20 == F(-4, 3), "%s, %s" % (rho10, rho20))

# trace multisets of the two non-trivial cosets
def coset_traces(c):
    out = []
    for size, tr, cc in CLASSES:
        if cc == c:
            out += [tr] * size
    return sorted(out)


tm1, tm2 = coset_traces(1), coset_traces(2)
check("A7 the two non-trivial cosets carry IDENTICAL trace multisets "
      "(the structural root of the whole no-go)", tm1 == tm2,
      str([str(t) for t in tm1]))

# ===================================================================== 2
# Pati-Salam branchings and the FULL Wilson line.
W4 = [1, 1, 1, 0]                       # diag(omega,omega,omega,1)
W_TRIV = [0, 0]                         # SU(2) doublet, W = I
W_OM = [1, 2]                           # SU(2) doublet, W = diag(om,om^2)


def four():
    return list(W4)


def fourbar():
    return [(-c) % 3 for c in W4]


def su4_adjoint15():
    """15 = 4 x 4bar - singlet."""
    ch = [(a - b) % 3 for a in W4 for b in W4]
    ch.remove(0)                         # remove one singlet
    return ch


def six():
    """6 = Lambda^2 4."""
    return [(W4[i] + W4[j]) % 3 for i in range(4) for j in range(i + 1, 4)]


def su2_adjoint(w):
    """adjoint of SU(2) with doublet charges w: {0, w0-w1, w1-w0}."""
    return [0, (w[0] - w[1]) % 3, (w[1] - w[0]) % 3]


def tensor(*parts):
    out = [0]
    for p in parts:
        out = [(a + b) % 3 for a in out for b in p]
    return out


def counts(ch):
    return tuple(sum(1 for c in ch if c == k) for k in range(3))


def content_16(wL, wR):
    return tensor(four(), wL) + tensor(fourbar(), wR)


def content_45(wL, wR):
    return (su4_adjoint15() + su2_adjoint(wL) + su2_adjoint(wR)
            + tensor(six(), wL, wR))


# CTRL-3: reproduce gate 523's W_4-only decomposition
c16_w4only = tensor(four(), W_TRIV) + tensor(fourbar(), W_TRIV)
check("C3 CTRL-3: under W_4 ALONE the 16 gives (4,6,6) -- gate 523's "
      "decomposition reproduced, confirming its scope limitation",
      counts(c16_w4only) == (4, 6, 6), str(counts(c16_w4only)))
check("C3b CTRL-3: 15 gives (9,3,3) and 6 gives (0,3,3) (gate 523)",
      counts(su4_adjoint15()) == (9, 3, 3) and counts(six()) == (0, 3, 3),
      "%s, %s" % (counts(su4_adjoint15()), counts(six())))

# THE FULL-W DECOMPOSITION (new)
n16_sm = counts(content_16(W_TRIV, W_OM))
n16_mi = counts(content_16(W_OM, W_TRIV))
n45_sm = counts(content_45(W_TRIV, W_OM))
n45_mi = counts(content_45(W_OM, W_TRIV))
print("    [info] FULL-W 16: SM %s, mirror %s" % (str(n16_sm), str(n16_mi)))
print("    [info] FULL-W 45: SM %s, mirror %s" % (str(n45_sm), str(n45_mi)))
check("B1 full-W 16 decomposition: SM = (5,10,1)",
      n16_sm == (5, 10, 1), str(n16_sm))
check("B2 full-W 16 decomposition: mirror = (5,1,10)",
      n16_mi == (5, 1, 10), str(n16_mi))
check("B3 THE SWAP ACTS EXACTLY AS n_1 <-> n_2 (16 and 45 alike)",
      n16_mi == (n16_sm[0], n16_sm[2], n16_sm[1])
      and n45_mi == (n45_sm[0], n45_sm[2], n45_sm[1]))
check("B4 total dimensions preserved (16 and 45)",
      sum(n16_sm) == 16 and sum(n16_mi) == 16
      and sum(n45_sm) == 45 and sum(n45_mi) == 45)
check("C1 CTRL-1 NON-VACUITY: the CONTENT distinguishes the vacua, "
      "n_1 - n_2 = 9 != 0 for the 16",
      n16_sm[1] - n16_sm[2] == 9, str(n16_sm[1] - n16_sm[2]))
check("B5 P5: the 45 is conjugation-SYMMETRIC (n_1 = n_2), so it cannot "
      "help either way", n45_sm[1] == n45_sm[2], str(n45_sm))

# ===================================================================== 3
# Assembled phases with the committed eta-ledger.
def phase(n, inv):
    return sum(F(n[k]) * inv[k] for k in range(3))


CONTENT = {"3x16": tuple(3 * x for x in n16_sm),
           "2x45": tuple(2 * x for x in n45_sm)}
CONTENT_MI = {"3x16": tuple(3 * x for x in n16_mi),
              "2x45": tuple(2 * x for x in n45_mi)}
phi_sm = sum(phase(CONTENT[k], eta_r) for k in CONTENT)
phi_mi = sum(phase(CONTENT_MI[k], eta_r) for k in CONTENT_MI)
print("    [info] assembled eta-phase: SM %s, mirror %s" % (phi_sm, phi_mi))
check("B6 the assembled eta-phases are EQUAL -- gate 523's conclusion "
      "survives, now against a decomposition that CAN see A5",
      phi_sm == phi_mi, "%s vs %s" % (phi_sm, phi_mi))

# ===================================================================== 4
# THE GENERAL LEMMA: any real trace-determined class function is blind.
def invariant_from_f(fvals, k):
    """I(chi_k) = sum_{g != 1} f(tr g) chi_k(g), exact (a, b)."""
    a = F(0)
    b = F(0)
    for i, (size, tr, coset) in enumerate(CLASSES):
        if i == 0:
            continue
        wa, wb = w_pow(k * coset)
        coeff = F(size) * fvals[tr]
        a += coeff * wa
        b += coeff * wb
    return a, b


rng = random.Random(54400)
NTRIAL = 2000
bad_real = 0
bad_equal = 0
bad_phase = 0
for _ in range(NTRIAL):
    # a random REAL function of the trace (the only thing a spherical
    # space-form defect can depend on)
    fv = {tr: F(rng.randint(-50, 50), rng.randint(1, 12))
          for tr in (F(-2), F(0), F(-1), F(1))}
    I = [invariant_from_f(fv, k) for k in range(3)]
    if any(x[1] != 0 for x in I):
        bad_real += 1
    if I[1] != I[2]:
        bad_equal += 1
    Ir = [x[0] for x in I]
    if phase(n16_sm, Ir) != phase(n16_mi, Ir):
        bad_phase += 1
check("L1 LEMMA (2000 random real trace-functions): every such invariant "
      "is REAL", bad_real == 0, "%d failures" % bad_real)
check("L2 LEMMA: every such invariant satisfies I(chi_1) = I(chi_2)",
      bad_equal == 0, "%d failures" % bad_equal)
check("L3 LEMMA: hence every assembled phase is invariant under the swap "
      "-- the WHOLE FAMILY is blind, not just eta",
      bad_phase == 0, "%d failures" % bad_phase)

# CTRL-2: a counterfactual invariant with I(chi_1) != I(chi_2) DOES separate
cf = [F(0), F(1), F(0)]                 # not trace-determined; hypothetical
d_cf = phase(n16_sm, cf) - phase(n16_mi, cf)
check("C2 CTRL-2 SHARPNESS: a counterfactual invariant with "
      "I(chi_1) != I(chi_2) DOES separate the vacua (difference = 9), so "
      "the no-go is a property of REALITY, not a tautology",
      d_cf == 9, str(d_cf))

# ===================================================================== 5
# Parity sweep of the committed boundary invariants.
transparency_sm = 4 * F(-4, 3) / 8 - rho10 / 2
transparency_mi = 4 * F(-4, 3) / 8 - rho20 / 2
check("P1 eta-ledger: conjugation-EVEN (eta_1 = eta_2)", eta_r[1] == eta_r[2])
check("P2 rho: conjugation-EVEN (rho_10 = rho_20)", rho10 == rho20)
check("P3 APS transparency (gate 447): identical for BOTH placements and "
      "vanishing -- so the FORCED CAP FLUX cannot select either",
      transparency_sm == 0 and transparency_mi == 0,
      "%s, %s" % (transparency_sm, transparency_mi))
assert_note("P4", "Ray-Singer torsion T(chi_1) = T(chi_2) = 3/2 "
                  "(gate 452, C-iv, conjugation-forced) -- EVEN; "
                  "recomputation out of scope here.")

# Im chi_16: the unique odd object.  chi_16(g) for the SM Wilson line.
def chi16_value(coset_index, wL, wR):
    """Character of the 16 evaluated on a group element whose Z_3 image is
    `coset_index`, as an exact (a, b) = a + b*omega."""
    ch = content_16(wL, wR)
    a = F(0)
    b = F(0)
    for c in ch:
        wa, wb = w_pow(c * coset_index)
        a += wa
        b += wb
    return a, b


c_sm = chi16_value(1, W_TRIV, W_OM)
c_mi = chi16_value(1, W_OM, W_TRIV)
print("    [info] chi_16 on coset 1: SM %s+%s*om, mirror %s+%s*om"
      % (c_sm[0], c_sm[1], c_mi[0], c_mi[1]))
# Im(a + b omega) = b * sqrt(3)/2 ; so Im flips sign iff b -> -b after
# accounting for the real part shift.  Compare the two as complex numbers.
# conj(a + b*omega) = a + b*omega^2 = (a - b) - b*omega.
def conj_pair(p):
    return (p[0] - p[1], -p[1])


# Im(a + b*omega) = b * sqrt(3)/2, so the omega-part carries the sign.
im_sm = c_sm[1]
im_mi = c_mi[1]
check("P5 Im(chi_16) is conjugation-ODD: the mirror value is the exact "
      "complex conjugate of the SM value, with opposite omega-part",
      conj_pair(c_sm) == c_mi and im_sm == -im_mi and im_sm != 0,
      "conj(SM) = %s, mirror = %s; om-parts %s vs %s"
      % (str(conj_pair(c_sm)), str(c_mi), im_sm, im_mi))
assert_note("P6", "gate 532: the relative theta-term built from Im chi_16 "
                  "is PHASE-ONLY -- E ~ -K cos(delta_theta + phi) is even, "
                  "so it lifts nothing without a second CP-odd phase phi, "
                  "and the committed content supplies none (the eta-ledger "
                  "is real, this gate's P1).")

# ===================================================================== 6
odd_objects = []
if eta_r[1] != eta_r[2]:
    odd_objects.append("eta")
if rho10 != rho20:
    odd_objects.append("rho")
if transparency_sm != transparency_mi:
    odd_objects.append("transparency")
if im_sm != im_mi:
    odd_objects.append("Im chi_16")
check("P7 EXACTLY ONE committed boundary object is conjugation-ODD, and it "
      "is Im(chi_16)", odd_objects == ["Im chi_16"], str(odd_objects))

K3_live = any(o != "Im chi_16" for o in odd_objects)
vacuous = not (n16_sm[1] - n16_sm[2] == 9 and d_cf == 9)
machinery = (eta_r[0] == F(167, 144) and eta_r[1] == F(-25, 144)
             and counts(c16_w4only) == (4, 6, 6))

print("\n" + "=" * 72)
if not machinery:
    verdict = "EXIT 4 -- MACHINERY (K1 fired)"
elif vacuous:
    verdict = "EXIT 4 -- VACUOUS (K4 fired)"
elif n16_sm != (5, 10, 1) or n16_mi != (5, 1, 10):
    verdict = "EXIT 3 -- REFUTED EXPECTATION (K2 fired)"
elif K3_live:
    verdict = "EXIT 2 -- LIVE TARGET (K3 fired)"
else:
    verdict = "EXIT 1 -- THE REALITY NO-GO"
print("VERDICT: %s" % verdict)
print("  The L<->R swap acts on the committed content as n_1 <-> n_2")
print("    (16: SM %s vs mirror %s; n_1 - n_2 = 9, so the CONTENT is"
      % (str(n16_sm), str(n16_mi)))
print("    asymmetric and the test is not vacuous).")
print("  Every real trace-determined boundary invariant is conjugation-EVEN")
print("    (2000/2000 random f), because the two non-trivial cosets carry")
print("    identical trace multisets => the WHOLE FAMILY is blind.")
print("  The sole odd object is Im(chi_16), which gate 532 proved is")
print("    energy-inert without a second CP-odd phase.")
print("  => A5 is IRREDUCIBLE relative to the committed content.  A closure")
print("     needs an object that is conjugation-ODD *and* ENERGY-VALUED.")
print("  SCOPE: character-scalar boundary invariants on S^3/T* only;")
print("     Omega^spin_5(BZ_3) NOT computed and remains the one live route.")
print("Script 544: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
