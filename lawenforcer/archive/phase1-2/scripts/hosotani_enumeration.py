#!/usr/bin/env python3
"""
hosotani_enumeration.py — Direct enumeration of the 16 Z_3 Wilson sectors
                          on L(3,1), reproducing Table tab:Z3-enumeration
                          and verifying the three structural claims.

===============================================================================
RECONSTRUCTION STATUS: RECOVERED (re-derived from v67 §app:scan-LR)
===============================================================================

Re-derived from the paper text (Table tab:Z3-enumeration and surrounding
discussion in v67.tex around line 9870–9980).  Original source chats were
unavailable; this implementation uses the explicit character formulas
given in the paper and verifies every value listed in the table.

The enumeration runs in well under one second and uses only NumPy.

PAPER REFERENCE (v67.tex):
  - Section app:scan-LR ("The left-right degeneracy")
  - Table tab:Z3-enumeration (16 inequivalent Z_3 Wilson sectors on L(3,1))

CHARACTER FORMULAS (from paper):
  χ_adj(W)  = |α_4|² + |α_L|² + |α_R|² − 3
  χ_16(W)   = α_4 · α_L + α_4* · α_R
  χ_45(W)   = (|α_4|² − 1) + (α_L² − 1) + (α_R² − 1) + χ_6(W_4)·α_L·α_R
  χ_6(W_4)  = (α_4² − α_4*) / 2

The one-loop potential is V/c_B = χ_adj − r (3 χ_16 + 2 χ_45),
where r = c_F/c_B.  The SM-stability threshold is r = 4/3.

REQUIRES: numpy
"""

import numpy as np


OMEGA = np.exp(2j * np.pi / 3)

# SU(4) Z_3 holonomy patterns (eigenvalue multisets in Z_3, det = 1):
SU4_TRACES = {
    "A": 4 + 0j,                # (1,1,1,1)        Commutant SU(4)
    "B": 1 + 3 * OMEGA,         # (1,ω,ω,ω)        Commutant SU(3) × U(1)
    "C": -2 + 0j,               # (ω,ω,ω²,ω²)      Commutant SU(2)² × U(1)
    "D": 1 + 0j,                # (1,1,ω,ω²)       Commutant S(U(2)×U(1)²)
}

SU2_TRACES = {
    "I": 2 + 0j,
    "omega": -1 + 0j,
}


def chi_adjoint(a4, aL, aR):
    return abs(a4) ** 2 + abs(aL) ** 2 + abs(aR) ** 2 - 3


def chi_16(a4, aL, aR):
    return a4 * aL + np.conj(a4) * aR


def chi_6_of_W4(a4):
    return (a4 * a4 - np.conj(a4)) / 2


def chi_45(a4, aL, aR):
    return (
        (abs(a4) ** 2 - 1)
        + (aL * aL - 1)
        + (aR * aR - 1)
        + chi_6_of_W4(a4) * aL * aR
    )


def V_over_cB(a4, aL, aR, r):
    return (
        chi_adjoint(a4, aL, aR).real
        - r * (3 * chi_16(a4, aL, aR).real + 2 * chi_45(a4, aL, aR).real)
    )


# Reference values from Table tab:Z3-enumeration: (label, χ_adj, χ_16, χ_45)
TABLE_Z3 = [
    ("A-I-I",         21,  +16,  +45),
    ("B-I-omega",      9,  -0.5, +15),  # SM
    ("B-omega-I",      9,  -0.5, +15),  # SM parity-conjugate
    ("C-omega-omega",  3,   +4,   +6),
    ("D-I-I",          6,   +4,   +6),
    ("A-I-omega",     18,   +4,   +6),
    ("A-omega-I",     18,   +4,   +6),
    ("C-I-I",          9,   -8,  +21),
    ("A-omega-omega", 15,   -8,  +21),
    ("D-I-omega",      3,   +1,   +3),
    ("D-omega-I",      3,   +1,   +3),
    ("B-omega-omega",  6,   +1,   +3),
    ("D-omega-omega",  0,   -2,    0),
    ("C-I-omega",      6,   -2,    0),
    ("C-omega-I",      6,   -2,    0),
    ("B-I-I",         12,   -2,    0),
]


def enumerate_sectors():
    for su4_label, a4 in SU4_TRACES.items():
        for sL_label, aL in SU2_TRACES.items():
            for sR_label, aR in SU2_TRACES.items():
                label = f"{su4_label}-{sL_label}-{sR_label}"
                yield label, a4, aL, aR


def _close(x, y, tol=1e-6):
    return abs(x - y) < tol


def main():
    print("hosotani_enumeration.py — Z_3 Wilson sectors on L(3,1)")
    print("Direct enumeration of all 16 sectors with character formulas")
    print("=" * 72)

    sectors = {}
    for label, a4, aL, aR in enumerate_sectors():
        adj = chi_adjoint(a4, aL, aR).real
        n16 = chi_16(a4, aL, aR).real
        n45 = chi_45(a4, aL, aR).real
        v_43 = V_over_cB(a4, aL, aR, r=4 / 3)
        v_2 = V_over_cB(a4, aL, aR, r=2)
        sectors[label] = (adj, n16, n45, v_43, v_2)

    header = f"{'Sector':18s}  {'adj':>5s}  {'16':>6s}  {'45':>5s}   {'V/c_B (r=4/3)':>15s}  {'V/c_B (r=2)':>13s}"
    print(header)
    print("-" * len(header))
    for label, (adj, n16, n45, v_43, v_2) in sectors.items():
        print(f"{label:18s}  {adj:5.1f}  {n16:6.2f}  {n45:5.1f}   {v_43:15.4f}  {v_2:13.4f}")

    # Check 1: characters match paper
    chars_pass = 0
    chars_fail = 0
    for label, expected_adj, expected_16, expected_45 in TABLE_Z3:
        if label not in sectors:
            chars_fail += 1
            continue
        adj, n16, n45, _, _ = sectors[label]
        ok = _close(adj, expected_adj) and _close(n16, expected_16) and _close(n45, expected_45)
        if ok:
            chars_pass += 1
        else:
            chars_fail += 1

    # Check 2: SM tied with C-omega-omega at r=4/3 at V/c_B = -29
    v_sm = sectors["B-I-omega"][3]
    v_comp = sectors["C-omega-omega"][3]
    tied = _close(v_sm, v_comp) and _close(v_sm, -29)

    # Crossover slope check: V_SM = 9 - 28.5 r, V_C = 3 - 24 r → cross at r = 4/3
    a4_sm = SU4_TRACES["B"]
    aL_sm = SU2_TRACES["I"]
    aR_sm = SU2_TRACES["omega"]
    a4_c = SU4_TRACES["C"]
    aL_c = SU2_TRACES["omega"]
    aR_c = SU2_TRACES["omega"]
    sm_intercept = chi_adjoint(a4_sm, aL_sm, aR_sm).real
    sm_slope = -(3 * chi_16(a4_sm, aL_sm, aR_sm).real + 2 * chi_45(a4_sm, aL_sm, aR_sm).real)
    c_intercept = chi_adjoint(a4_c, aL_c, aR_c).real
    c_slope = -(3 * chi_16(a4_c, aL_c, aR_c).real + 2 * chi_45(a4_c, aL_c, aR_c).real)
    crossover = (sm_intercept - c_intercept) / (c_slope - sm_slope)
    crossover_ok = _close(crossover, 4 / 3)

    # Check 3: parity-conjugate B-omega-I exactly degenerate with SM
    test_pairs = [(0, 0), (3, 0), (3, 2), (3, 3)]
    test_rs = [0.1, 0.5, 1.0, 4 / 3, 2.0, 5.0]
    deg_pass = 0
    deg_fail = 0
    a4_b = SU4_TRACES["B"]
    aL_b = SU2_TRACES["I"]
    aR_b = SU2_TRACES["omega"]
    aL_bp = SU2_TRACES["omega"]
    aR_bp = SU2_TRACES["I"]

    for ng, n45 in test_pairs:
        for r in test_rs:
            v_sm_g = (
                chi_adjoint(a4_b, aL_b, aR_b).real
                - r * (ng * chi_16(a4_b, aL_b, aR_b).real
                       + n45 * chi_45(a4_b, aL_b, aR_b).real)
            )
            v_bp_g = (
                chi_adjoint(a4_b, aL_bp, aR_bp).real
                - r * (ng * chi_16(a4_b, aL_bp, aR_bp).real
                       + n45 * chi_45(a4_b, aL_bp, aR_bp).real)
            )
            if _close(v_sm_g, v_bp_g):
                deg_pass += 1
            else:
                deg_fail += 1

    # Check 4: trivial vacuum A-I-I deeper than SM at r=4/3
    v_triv = sectors["A-I-I"][3]
    v_sm_43 = sectors["B-I-omega"][3]
    deeper = v_triv < v_sm_43

    print()
    print("=" * 72)
    print(f"  Char values:           {chars_pass}/{chars_pass + chars_fail}")
    print(f"  Tied at r=4/3 at -29:  {'OK' if tied else 'FAIL'}")
    print(f"  Crossover at r=4/3:    {'OK' if crossover_ok else 'FAIL'}")
    print(f"  Degeneracy SM ↔ B-ω-I: {deg_pass}/{deg_pass + deg_fail}")
    print(f"  Trivial deeper at 4/3: {'OK' if deeper else 'FAIL'}")

    n_pass = chars_pass + (1 if tied else 0) + (1 if crossover_ok else 0) \
             + deg_pass + (1 if deeper else 0)
    n_total = (chars_pass + chars_fail) + 2 + (deg_pass + deg_fail) + 1

    print()
    if n_pass == n_total:
        print(f"RESULT: PASS — {n_pass}/{n_total} checks")
    else:
        print(f"RESULT: PARTIAL — {n_pass}/{n_total} checks")


if __name__ == "__main__":
    main()
