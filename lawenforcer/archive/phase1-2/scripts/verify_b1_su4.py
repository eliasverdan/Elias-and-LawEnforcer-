"""
verify_b1_su4.py
================

First-principles verification of the two-loop Pati-Salam beta-function
coefficients claimed in Propositions prop:b1-su4 and prop:b1-exact of
the spine (paper/sm_from_lorentzian_metrics_v87.tex).

The spine claims:

    b_1(SU(4))   = -477/2
    b_1(SU(2)_L) = -433/3
    Delta b_1    = b_1(SU(4)) - b_1(SU(2)_L) = -94.2 (one decimal)

derived from the matter content 3 * 16 + 2 * 45 of SO(10), with all
matter treated as Weyl fermions, and using the standard MS-bar two-loop
formula for the gauge-only sector

    b_1(G) = (34/3) * C_2(G)^2
             - sum_{Weyl R}  T(R) * [ (10/3) * C_2(G) + 2 * C_2(R) ]

Phase 4 verification flagged this coefficient as load-bearing for the
headline rho = 0.717 prediction and the Lambda ~ 4.5e14 GeV cutoff
matching, but no existing verify_*.py script independently computed
b_1 from the matter content. This script closes that gap.

Tests (8 named, all PASS expected):

  T1 : QCD benchmark   b_1(SU(3)) = 26 for n_f = 6 Dirac fundamentals
       (i.e. 12 Weyl fundamentals + 12 Weyl antifundamentals)
  T2 : SU(4) gauge-only contribution   (34/3) * 16 = 544/3
  T3 : Matter branching 3 * 16 + 2 * 45   ->  SU(4) Weyl content
       12 fund + 12 antifund + 2 adj + 8 antisym (and a few singlets)
  T4 : Matter branching   ->  SU(2)_L Weyl content
       36 doublets + 2 triplets
  T5 : b_1(SU(4))   = -477/2  from matter content
  T6 : b_1(SU(2)_L) = -433/3  from matter content
  T7 : Delta b_1 = b_1(SU(4)) - b_1(SU(2)_L) = -94.2 to one decimal
  T8 : One-loop coefficients   b_0(SU(4)) = 0,  b_0(SU(2)_L) = -22/3
       (sanity check: SU(4) is at the conformal-window boundary)

Output : ASCII (cp1252-safe), no Unicode.

Convention : SU(N) Casimirs/indices in the standard high-energy-physics
normalisation T(fund) = 1/2, C_2(adj) = N. Sources for the casimirs
of SO(10) representations (16, 45) are unused; we work entirely with
the SU(4) x SU(2)_L x SU(2)_R Pati-Salam decomposition

    16 = (4, 2, 1) + (4_bar, 1, 2)
    45 = (15, 1, 1) + (1, 3, 1) + (1, 1, 3) + (6, 2, 2)

which is a standard fact (see e.g. Slansky 1981, Table 56).
"""

from __future__ import annotations

import sys
from fractions import Fraction


# -----------------------------------------------------------------------------
# Casimir / Dynkin index table for SU(N) representations used in this script
# -----------------------------------------------------------------------------
#
#   T(R)   = trace normalisation, Tr(t^a t^b) = T(R) delta^{ab}
#   C2(R)  = quadratic Casimir, t^a t^a = C2(R) * 1
#
#   Standard convention T(fundamental) = 1/2.
#   C2(adj of SU(N)) = N.
#   For SU(N) fund:    C2(fund) = (N^2 - 1) / (2N)
#   For SU(N) antisym: T(antisym) = (N - 2)/2,   C2(antisym) = (N+1)(N-2)/N
#                      (only used for SU(4) -> 6, where this gives T=1, C2=5/2)


def fund(n: int):
    return Fraction(1, 2), Fraction(n * n - 1, 2 * n)


def adjoint(n: int):
    return Fraction(n, 1), Fraction(n, 1)


def antisym(n: int):
    # antisymmetric two-tensor (only used for SU(4) -> 6)
    return Fraction(n - 2, 2), Fraction((n + 1) * (n - 2), n)


# -----------------------------------------------------------------------------
# Two-loop beta coefficient (gauge-only-loop terms; Weyl fermions)
# -----------------------------------------------------------------------------
#
#  b_1(G) = (34/3) * C_2(G)^2
#           - sum_{Weyl R} T(R) * [ (10/3) * C_2(G) + 2 * C_2(R) ]
#
# Reference: Jones, NPB 75 (1974) 531; Caswell, PRL 33 (1974) 244; Machacek-
# Vaughn, NPB 222 (1983) 83.
#
# In this normalisation the QCD benchmark b_1(SU(3))_{n_f=6} = 26 holds
# (Test T1 confirms). The convention of T1 is what fixes the formula.


def b1_gauge_only(n_color: int) -> Fraction:
    return Fraction(34 * n_color * n_color, 3)


def b1_matter_term(T_R: Fraction, C2_R: Fraction, n_color: int) -> Fraction:
    return -T_R * (Fraction(10 * n_color, 3) + 2 * C2_R)


def b1_total(n_color: int, weyl_reps: list) -> Fraction:
    """Sum the gauge-only piece + each (multiplicity, T(R), C2(R)) entry."""
    total = b1_gauge_only(n_color)
    for mult, T_R, C2_R in weyl_reps:
        total += mult * b1_matter_term(T_R, C2_R, n_color)
    return total


def b0_total(n_color: int, weyl_reps: list) -> Fraction:
    """One-loop coefficient: b_0 = (11/3) C_2(G) - (2/3) sum T(R)
    for Weyl fermions (factor 2/3 is for Weyl; for Dirac it would be 4/3).
    """
    total = Fraction(11 * n_color, 3)
    for mult, T_R, _C2_R in weyl_reps:
        total += -Fraction(2, 3) * mult * T_R
    return total


# -----------------------------------------------------------------------------
# SO(10) -> Pati-Salam (SU(4) x SU(2)_L x SU(2)_R) branching
# -----------------------------------------------------------------------------
#
#  16 = (4, 2, 1) + (4_bar, 1, 2)
#  45 = (15, 1, 1) + (1, 3, 1) + (1, 1, 3) + (6, 2, 2)


def so10_16_to_su4_weyl_reps():
    """Return list of (multiplicity, T, C2) for SU(4) running, per copy of 16.
    The SU(2)_L and SU(2)_R doublet structure is absorbed into multiplicity:
    each (4, 2, 1) gives 2 Weyl SU(4)-fundamentals; each (4_bar, 1, 2)
    gives 2 Weyl SU(4)-antifundamentals.
    """
    T_f, C2_f = fund(4)
    return [
        (2, T_f, C2_f),  # (4, 2, 1)   -> 2 Weyl fundamentals
        (2, T_f, C2_f),  # (4_bar,1,2) -> 2 Weyl antifundamentals (T, C2 same)
    ]


def so10_45_to_su4_weyl_reps():
    """Return list of (multiplicity, T, C2) for SU(4) running, per copy of 45.
    Singlets (1, 3, 1) and (1, 1, 3) drop out for SU(4) running.
    """
    T_adj, C2_adj = adjoint(4)
    T_anti, C2_anti = antisym(4)
    return [
        (1, T_adj, C2_adj),  # (15, 1, 1)  -> 1 Weyl SU(4) adjoint
        (4, T_anti, C2_anti),  # (6, 2, 2) -> 4 Weyl SU(4) 6-plets (2*2=4)
    ]


def so10_16_to_su2L_weyl_reps():
    """Return list of (multiplicity, T, C2) for SU(2)_L running, per copy of 16.
    (4, 2, 1) gives 4 Weyl SU(2)_L doublets (one per SU(4) state in 4).
    (4_bar, 1, 2) is SU(2)_L singlet.
    """
    T_f, C2_f = fund(2)
    return [
        (4, T_f, C2_f),  # (4, 2, 1) -> 4 Weyl SU(2)_L doublets
    ]


def so10_45_to_su2L_weyl_reps():
    """Return list of (multiplicity, T, C2) for SU(2)_L running, per copy of 45.
    (1, 3, 1) gives 1 Weyl SU(2)_L adjoint (triplet).
    (6, 2, 2) gives 6 * 2 = 12 Weyl SU(2)_L doublets (one per SU(4) 6-state,
    times the SU(2)_R doublet).
    """
    T_f, C2_f = fund(2)
    T_adj, C2_adj = adjoint(2)
    return [
        (1, T_adj, C2_adj),  # (1, 3, 1)  -> 1 Weyl triplet
        (12, T_f, C2_f),  # (6, 2, 2)   -> 12 Weyl doublets
    ]


# -----------------------------------------------------------------------------
# Combine N copies of a list of (mult, T, C2) tuples (i.e. multiplying every
# entry's multiplicity by N) and concatenate into a flat list.
# -----------------------------------------------------------------------------


def scale_and_merge(*chunks):
    """Each chunk is (n_copies, list_of_tuples). Returns the flat scaled list."""
    out = []
    for n_copies, lst in chunks:
        for (mult, T_R, C2_R) in lst:
            out.append((mult * n_copies, T_R, C2_R))
    return out


# -----------------------------------------------------------------------------
# Tally helper: collapse repeated reps (same T, C2) into a single multiplicity
# for human-readable output.
# -----------------------------------------------------------------------------


def collate(reps):
    bucket = {}
    for (mult, T_R, C2_R) in reps:
        key = (T_R, C2_R)
        bucket[key] = bucket.get(key, 0) + mult
    return [(m, T, C) for ((T, C), m) in bucket.items()]


# -----------------------------------------------------------------------------
# Test driver
# -----------------------------------------------------------------------------


def report(label, ok, expected, observed, tol=None, note=""):
    sym = "PASS" if ok else "FAIL"
    if tol is not None:
        line = "  %s   %s    expected = %s    observed = %s    tol = %s" % (
            sym, label, expected, observed, tol)
    else:
        line = "  %s   %s    expected = %s    observed = %s" % (
            sym, label, expected, observed)
    if note:
        line += "    [%s]" % note
    print(line)
    return ok


def test_label(num, name):
    return "T%-2d : %s" % (num, name)


def main():
    print("=" * 78)
    print("verify_b1_su4.py : two-loop PS beta coefficient from first principles")
    print("=" * 78)
    print()

    pass_count = 0
    fail_count = 0

    # T1: QCD benchmark.
    # 6 Dirac fundamentals = 12 Weyl, half in fund, half in antifund. T and C2
    # are the same for fund/antifund of SU(N), so simply 12 Weyl fund-equivs.
    T_f3, C2_f3 = fund(3)
    qcd_reps = [(12, T_f3, C2_f3)]
    b1_qcd = b1_total(3, qcd_reps)
    expected_qcd = Fraction(26, 1)
    ok = (b1_qcd == expected_qcd)
    pass_count += int(ok); fail_count += int(not ok)
    report(test_label(1, "QCD benchmark b_1(SU(3))_{n_f=6} = 26"),
           ok, str(expected_qcd), str(b1_qcd), "exact",
           note="12 Weyl fund (= 6 Dirac fund)")

    # T2: SU(4) gauge-only contribution
    gauge_only_su4 = b1_gauge_only(4)
    expected_gauge_su4 = Fraction(544, 3)
    ok = (gauge_only_su4 == expected_gauge_su4)
    pass_count += int(ok); fail_count += int(not ok)
    report(test_label(2, "SU(4) gauge-only contribution (34/3) * 16"),
           ok, str(expected_gauge_su4), str(gauge_only_su4), "exact")

    # T3: SU(4) matter content from 3*16 + 2*45 branching
    su4_reps = scale_and_merge(
        (3, so10_16_to_su4_weyl_reps()),
        (2, so10_45_to_su4_weyl_reps()),
    )
    su4_collated = collate(su4_reps)
    # Expected: 12 fund (T=1/2, C2=15/8) + 2 adj (T=4, C2=4) + 8 antisym (T=1, C2=5/2).
    # The 12 = 6 fund + 6 antifund collapse since fund/antifund have identical (T, C2).
    expected_su4_content = {
        (Fraction(1, 2), Fraction(15, 8)): 12,  # fund + antifund collapsed
        (Fraction(4, 1), Fraction(4, 1)): 2,    # adjoint
        (Fraction(1, 1), Fraction(5, 2)): 8,    # antisymmetric (6-plet)
    }
    observed_su4_content = {(T, C): m for (m, T, C) in su4_collated}
    ok = (observed_su4_content == expected_su4_content)
    pass_count += int(ok); fail_count += int(not ok)
    obs_str = ", ".join(["(T=%s,C2=%s):%d" % (str(T), str(C), m)
                         for ((T, C), m) in sorted(observed_su4_content.items())])
    report(test_label(3, "SU(4) matter content from 3*16 + 2*45"),
           ok, "12 fund + 2 adj + 8 antisym",
           obs_str, "exact match")

    # T4: SU(2)_L matter content from 3*16 + 2*45 branching
    su2L_reps = scale_and_merge(
        (3, so10_16_to_su2L_weyl_reps()),
        (2, so10_45_to_su2L_weyl_reps()),
    )
    su2L_collated = collate(su2L_reps)
    # Expected: 36 doublets (T=1/2, C2=3/4) + 2 triplets/adj (T=2, C2=2)
    expected_su2L_content = {
        (Fraction(1, 2), Fraction(3, 4)): 36,
        (Fraction(2, 1), Fraction(2, 1)): 2,
    }
    observed_su2L_content = {(T, C): m for (m, T, C) in su2L_collated}
    ok = (observed_su2L_content == expected_su2L_content)
    pass_count += int(ok); fail_count += int(not ok)
    obs_str = ", ".join(["(T=%s,C2=%s):%d" % (str(T), str(C), m)
                         for ((T, C), m) in sorted(observed_su2L_content.items())])
    report(test_label(4, "SU(2)_L matter content from 3*16 + 2*45"),
           ok, "36 doublets + 2 triplets",
           obs_str, "exact match")

    # T5: b_1(SU(4))
    b1_su4 = b1_total(4, su4_reps)
    expected_su4 = Fraction(-477, 2)
    ok = (b1_su4 == expected_su4)
    pass_count += int(ok); fail_count += int(not ok)
    report(test_label(5, "b_1(SU(4)) = -477/2"),
           ok, str(expected_su4), str(b1_su4), "exact",
           note="prop:b1-su4, prop:b1-exact")

    # T6: b_1(SU(2)_L)
    b1_su2L = b1_total(2, su2L_reps)
    expected_su2L = Fraction(-433, 3)
    ok = (b1_su2L == expected_su2L)
    pass_count += int(ok); fail_count += int(not ok)
    report(test_label(6, "b_1(SU(2)_L) = -433/3"),
           ok, str(expected_su2L), str(b1_su2L), "exact",
           note="prop:b1-exact")

    # T7: Delta b_1 = b_1(SU(4)) - b_1(SU(2)_L) ~ -94.2
    delta_b1 = float(b1_su4 - b1_su2L)
    expected_delta = -94.2
    ok = abs(delta_b1 - expected_delta) < 0.05
    pass_count += int(ok); fail_count += int(not ok)
    report(test_label(7, "Delta b_1 = b_1(SU(4)) - b_1(SU(2)_L)"),
           ok, "%.1f" % expected_delta, "%.4f" % delta_b1, "0.05",
           note="prop:b1-exact, used in c_pert = 1.02 derivation")

    # T8: one-loop b_0 sanity
    b0_su4 = b0_total(4, su4_reps)
    b0_su2L = b0_total(2, su2L_reps)
    expected_b0_su4 = Fraction(0, 1)
    expected_b0_su2L = Fraction(-22, 3)
    ok = (b0_su4 == expected_b0_su4) and (b0_su2L == expected_b0_su2L)
    pass_count += int(ok); fail_count += int(not ok)
    report(test_label(8, "b_0 sanity: SU(4) at conformal window, SU(2)_L IR-free"),
           ok, "(b0(SU4), b0(SU2_L)) = (0, -22/3)",
           "(%s, %s)" % (str(b0_su4), str(b0_su2L)), "exact",
           note="rem:delta-interpret")

    print()
    print("=" * 78)
    print("Summary : %d PASS, %d FAIL" % (pass_count, fail_count))
    print("=" * 78)
    if fail_count == 0:
        print("RESULT: PASS")
    else:
        print("RESULT: FAIL")

    if fail_count > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
