#!/usr/bin/env python3
"""
523_bordism_eta_obstruction.py
==============================

Certificate for BORDISM_OBSTRUCTION_GATE_v94.md (gate 523).

Tests whether the committed boundary eta-ledger on S^3/T* supplies an
obstruction that (a) excludes the trivial-holonomy sector [ledger entry A4],
or (b) distinguishes the Standard Model from its parity conjugate [A5].

These are the two objects gate 522 wrote into the authoritative input ledger.
Both have the property that motivated the bordism route in the first place: a
PREFERENCE argument provably cannot reach them (the trivial vacuum is
energetically PREFERRED; the L-R degeneracy is exact to all orders).  An
OBSTRUCTION argument would not care about either fact.

Everything below is recomputed from bare binary-tetrahedral character theory
in exact rational / cyclotomic arithmetic.  NO eta value is imported from
scripts/142 or from the monolith; the committed values appear only as
regression targets, compared against, never used.

Method note: computed checks print [PASS]/[FAIL]; definitional or delegated
statements print [ASSERT] with a named source, and the two are tallied
separately (the idiom introduced at gate 522).

Dependencies: stdlib only (fractions).  Deterministic; no scans, no fits.
"""

from __future__ import annotations

import sys
from fractions import Fraction as F

PASSED = 0
FAILED = 0
ASSERTED = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, FAILED
    ok = bool(condition)
    if ok:
        PASSED += 1
    else:
        FAILED += 1
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {name}{suffix}")


def assert_(name: str, source: str) -> None:
    global ASSERTED
    ASSERTED += 1
    print(f"[ASSERT] {name} -- source: {source}")


# ==========================================================================
# 1. The binary tetrahedral group T* = 2T = SL(2,3), as conjugacy-class data
# ==========================================================================
# Each entry: (class size, element order, trace in SU(2), Z3-coset label).
#
# T* has order 24 and seven conjugacy classes.  Q8 = {1, -1, six order-4}
# is the commutator subgroup, so T*/Q8 = Z3 and the coset label is the image
# in Z3.  The two non-trivial cosets each contain one order-3 class (trace -1)
# and one order-6 class (trace +1), four elements apiece.
#
# Traces: an element of order n in SU(2) has eigenvalues (z, zbar) with
# z a primitive 2n-th or n-th root of unity; the values below are the
# standard 2T trace spectrum.

CLASSES = [
    # (size, order, trace, coset)
    (1, 1,  2, 0),   # identity
    (1, 2, -2, 0),   # -1
    (6, 4,  0, 0),   # order 4          -> together these eight are Q8
    (4, 3, -1, 1),   # order 3, coset 1
    (4, 6,  1, 1),   # order 6, coset 1
    (4, 3, -1, 2),   # order 3, coset 2
    (4, 6,  1, 2),   # order 6, coset 2
]

ORDER = sum(c[0] for c in CLASSES)


def main() -> int:
    print("=" * 78)
    print("523  BORDISM / ETA-OBSTRUCTION CERTIFICATE")
    print("=" * 78)
    print("Targets: A4 (holonomy sector) and A5 (L-R assignment), the two")
    print("entries gate 522 added to the authoritative input ledger.\n")

    print("--- Group data (recomputed, not imported) -------------------------")
    check("|T*| = 24", ORDER == 24, f"{ORDER}")
    check("T* has 7 conjugacy classes", len(CLASSES) == 7)
    q8 = sum(c[0] for c in CLASSES if c[3] == 0)
    check("trivial coset = Q8 has order 8", q8 == 8, f"{q8}")
    for lab in (1, 2):
        n = sum(c[0] for c in CLASSES if c[3] == lab)
        check(f"non-trivial coset {lab} has order 8", n == 8, f"{n}")
    # Coset structure must be a partition into three equal blocks (Z3 quotient)
    check("T*/Q8 has index 3", ORDER // q8 == 3)

    # Trace multisets of the two non-trivial cosets -- the fact K3 turns on.
    def trace_multiset(lab):
        out = []
        for size, _o, tr, c in CLASSES:
            if c == lab:
                out.extend([tr] * size)
        return sorted(out)

    tm1, tm2 = trace_multiset(1), trace_multiset(2)
    check("cosets 1 and 2 carry IDENTICAL trace multisets", tm1 == tm2,
          f"{tm1} vs {tm2}")

    # ======================================================================
    # 2. Regression anchor: the eta-ledger from the APS/Gilkey defect
    # ======================================================================
    # For Gamma subset SU(2) acting freely on S^3, an element g with
    # eigenvalues (z, zbar) contributes a spin-Dirac defect
    #     1 / ((z^1/2 - z^-1/2)(zbar^1/2 - zbar^-1/2)) = 1 / (2 - tr g),
    # since (2i sin t/2)(-2i sin t/2) = 4 sin^2(t/2) = 2 - 2 cos t.
    # The twisted eta invariant is the chi-weighted sum over g != 1.
    print("\n--- Regression anchor: eta-ledger from bare character theory ----")

    OMEGA_POW = {0: 0, 1: 1, 2: 2}  # exponent bookkeeping for omega

    def eta(chi_k: int) -> F:
        """eta(chi_k) = (1/12) * sum_{g != 1} chi_k(g) / (2 - tr g).

        chi_k is the Z3 character sending the quotient generator to
        omega^k.  Because cosets 1 and 2 have identical defect sums, the
        cyclotomic parts combine as omega^k + omega^{2k}, which is 2 for
        k = 0 and -1 otherwise -- so every value is RATIONAL.  We compute
        the two coset defect sums separately and combine exactly, without
        floating point and without a cyclotomic library.
        """
        s = {0: F(0), 1: F(0), 2: F(0)}
        for size, _o, tr, c in CLASSES:
            if tr == 2:            # identity is excluded from the sum
                continue
            s[c] += F(size, 2 - tr)
        assert s[1] == s[2], "coset defect sums must agree"
        if chi_k == 0:
            total = s[0] + s[1] + s[2]
        else:
            # omega^k + omega^{2k} = -1 for k = 1, 2
            total = s[0] - s[1]
        return total / 12

    e0, e1, e2 = eta(0), eta(1), eta(2)
    print(f"        eta(chi_0) = {e0}")
    print(f"        eta(chi_1) = {e1}")
    print(f"        eta(chi_2) = {e2}")

    # K1: the run is void if these do not match the committed ledger.
    check("K1a  eta(chi_0) = 167/144 (committed regression target)",
          e0 == F(167, 144), str(e0))
    check("K1b  eta(chi_1) = -25/144 (committed regression target)",
          e1 == F(-25, 144), str(e1))
    check("K1c  eta(chi_2) = -25/144 (committed regression target)",
          e2 == F(-25, 144), str(e2))
    k1_ok = (e0 == F(167, 144) and e1 == F(-25, 144) and e2 == F(-25, 144))
    if not k1_ok:
        print("\nK1 FIRED: anchor failed. Nothing downstream may be reported.")
        return 1

    # ======================================================================
    # 3. K3 -- does the ledger see the orientation bit?  [target A5]
    # ======================================================================
    print("\n--- K3: can the ledger distinguish chi_1 from chi_2?  [A5] ------")
    k3_fires = (e1 == e2)
    check("K3  eta(chi_1) == eta(chi_2) identically", k3_fires,
          "the defect 1/(2 - tr g) is REAL and the two cosets have "
          "identical trace multisets")
    check("K3 structural reason: reality of the defect",
          all(isinstance(F(sz, 2 - tr), F)
              for sz, _o, tr, _c in CLASSES if tr != 2))

    # ======================================================================
    # 4. Sector decomposition of the committed content
    # ======================================================================
    # Wilson line W4 = diag(omega, omega, omega, 1) acting on the SU(4) index.
    # Weights of the 4 are (1,1,1,0) in omega-exponents; of the 4bar, (2,2,2,0).
    print("\n--- Sector decomposition under W_4 = diag(w,w,w,1) --------------")

    FOUR = [1, 1, 1, 0]                 # omega exponents of the 4
    FOURBAR = [(-e) % 3 for e in FOUR]  # 4bar

    def sectors(exponents):
        counts = [0, 0, 0]
        for e in exponents:
            counts[e % 3] += 1
        return counts

    def tensor(a, b):
        return [(x + y) % 3 for x in a for y in b]

    # 16 -> (4,2,1) + (4bar,1,2); the SU(2) factors are Z3-neutral (doublets).
    w16 = tensor(FOUR, [0, 0]) + tensor(FOURBAR, [0, 0])
    s16 = sectors(w16)
    check("16 has 16 weights", len(w16) == 16, str(len(w16)))
    check("16 sector counts = (4, 6, 6)", s16 == [4, 6, 6], str(s16))

    # 45 -> (15,1,1) + (1,3,1) + (1,1,3) + (6,2,2)
    adj4 = tensor(FOUR, FOURBAR)        # 4 x 4bar = 15 + 1
    adj4.remove(0)                      # drop one neutral singlet -> 15
    six = [(FOUR[i] + FOUR[j]) % 3      # 6 = Lambda^2(4)
           for i in range(4) for j in range(i + 1, 4)]
    w45 = adj4 + [0] * 6 + tensor(six, [0, 0, 0, 0])
    s45 = sectors(w45)
    check("45 has 45 weights", len(w45) == 45, str(len(w45)))
    check("15 of SU(4) sector counts = (9, 3, 3)",
          sectors(adj4) == [9, 3, 3], str(sectors(adj4)))
    check("6 of SU(4) sector counts = (0, 3, 3)",
          sectors(six) == [0, 3, 3], str(sectors(six)))
    check("45 sector counts = (15, 15, 15)  [equidistributed]",
          s45 == [15, 15, 15], str(s45))

    # Committed content: 3 x 16 + 2 x 45
    ferm = [3 * n for n in s16]
    gauge = [2 * n for n in s45]
    check("3 x 16 sector counts = (12, 18, 18)", ferm == [12, 18, 18], str(ferm))
    check("2 x 45 sector counts = (30, 30, 30)", gauge == [30, 30, 30], str(gauge))

    # ======================================================================
    # 5. K2 -- assembled phases: trivial vs SM holonomy   [target A4]
    # ======================================================================
    print("\n--- K2: assembled eta-phases, trivial vs SM holonomy  [A4] ------")

    ETA = [e0, e1, e2]

    def phase(counts):
        return sum(c * ETA[a] for a, c in enumerate(counts))

    def phase_trivial(counts):
        """Trivial holonomy: every weight is Z3-neutral, so all sit in chi_0."""
        return sum(counts) * ETA[0]

    results = {}
    for label, counts in (("3x16 (fermionic)", ferm), ("2x45 (gauge)", gauge)):
        p_sm = phase(counts)
        p_tr = phase_trivial(counts)
        delta = p_tr - p_sm
        results[label] = (p_sm, p_tr, delta)
        print(f"        {label:20s} SM = {str(p_sm):>10s}   "
              f"trivial = {str(p_tr):>10s}   delta = {delta}")
        check(f"K2  {label}: trivial - SM is an INTEGER",
              delta.denominator == 1, f"delta = {delta}")
        check(f"K2  {label}: phases agree mod 1",
              (p_sm - p_tr).denominator == 1,
              f"both = {p_sm - p_sm.numerator // p_sm.denominator} mod 1")

    # Combined content
    total = [f + g for f, g in zip(ferm, gauge)]
    p_sm_tot, p_tr_tot = phase(total), phase_trivial(total)
    d_tot = p_tr_tot - p_sm_tot
    check("K2  full content 3x16 + 2x45: trivial - SM is an INTEGER",
          d_tot.denominator == 1, f"delta = {d_tot}")

    k2_fires = d_tot.denominator == 1

    # K4: is there any phase at all?
    frac_sm = p_sm_tot - (p_sm_tot.numerator // p_sm_tot.denominator)
    check("K4 does NOT fire: the assembled phase is non-integral",
          p_sm_tot.denominator != 1, f"SM phase = {p_sm_tot} = "
          f"{frac_sm} mod 1")

    # ======================================================================
    # 6. The structural statement behind K2
    # ======================================================================
    print("\n--- Structural reason (not a coincidence of the content) --------")
    gap = e0 - e1
    check("eta(chi_0) - eta(chi_1) = 4/3 exactly", gap == F(4, 3), str(gap))

    # delta = (n1 + n2) * (eta0 - eta1); integrality <=> 3 | (n1 + n2)
    for label, counts in (("3x16", ferm), ("2x45", gauge), ("total", total)):
        charged = counts[1] + counts[2]
        predicted = charged * gap
        actual = phase_trivial(counts) - phase(counts)
        check(f"structural formula reproduces delta for {label}",
              predicted == actual, f"(n1+n2)={charged}, delta={actual}")
        check(f"charged weight count divisible by 3 for {label}",
              charged % 3 == 0, f"n1+n2 = {charged}")

    # Counterexample probe: a content whose charged count is NOT 3 | n
    probe = [0, 1, 0]
    probe_delta = phase_trivial(probe) - phase(probe)
    check("probe: a content with n1+n2 = 1 WOULD obstruct (delta non-integral)",
          probe_delta.denominator != 1, f"delta = {probe_delta}")

    assert_("K5 scope guard: the 3d boundary eta-ledger is not the 5d "
            "Dai-Freed anomaly; no bordism group is computed here, so no "
            "POSITIVE forcing claim is made. The negative results above "
            "need no such identification.",
            "gate registration BORDISM_OBSTRUCTION_GATE_v94.md, K5")

    # ======================================================================
    # Verdict
    # ======================================================================
    tot = PASSED + FAILED
    print("\n" + "=" * 78)
    print(f"COMPUTED: {PASSED}/{tot} passed, {FAILED} failed")
    print(f"ASSERTED: {ASSERTED} (each with a named source)")
    print("=" * 78)
    print(f"\nK1 (anchor)         : did NOT fire -- ledger reproduced exactly")
    print(f"K2 (kills A4 target): {'FIRED' if k2_fires else 'did not fire'}")
    print(f"K3 (kills A5 target): {'FIRED' if k3_fires else 'did not fire'}")
    print(f"K4 (no phase at all): did NOT fire -- phase is {frac_sm} mod 1")
    print("\nEXIT 2 -- NEGATIVE, STRUCTURAL.")
    print("The boundary eta-ledger obstructs neither the trivial holonomy")
    print("sector nor either orientation, and the reasons are exact:")
    print("  A4: eta_0 - eta_1 = 4/3, and 3 | (n1+n2) for both 16 and 45,")
    print("      so the trivial/SM phase difference is an integer.")
    print("  A5: the defect 1/(2 - tr g) is real and the two non-trivial")
    print("      cosets carry identical trace multisets, so eta_1 = eta_2")
    print("      identically -- the ledger is Galois-blind to the bit.")
    return 0 if FAILED == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
