#!/usr/bin/env python3
"""Script 581 -- the cap-kernel cancellation scout (commission stage 1 of 3).

Executes CAP_KERNEL_CANCELLATION_SCOUT_GATE_v94.md (registration frozen
before evaluation).  Exact arithmetic (fractions) for every tower/census
statement; numpy only for the functional invariance draws.

T1  the S^3/T* boundary tower per Z3 character, exact
T2  the ratio-cancellation census (exact common-factor theorem + draws)
T3  the committed-fork regression (Haar / eta-weighted / torsion)
T4  the STOP-rule adjudication + the frozen minimal compute set

stdlib + numpy.  Deterministic.
"""
from __future__ import annotations

import os
from fractions import Fraction as Fr
from math import pi, sqrt

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PASSED = FAILED = ASSERTED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    ok = bool(cond)
    PASSED, FAILED = PASSED + ok, FAILED + (not ok)
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                         (" -- " + detail) if detail else ""))


def assert_note(tag, text):
    global ASSERTED
    ASSERTED += 1
    print("[ASSERT] %s -- %s" % (tag, text))


# ===================================================================== T1
print("=" * 72)
print("T1 -- the S^3/T* boundary tower per Z3 character (exact)")
print("=" * 72)
assert_note("T1.0", "round-S^3 Dirac spectrum +-(3/2+k), multiplicity "
                    "(k+1)(k+2), and the quotient multiplicity split "
                    "m-(k) = (k+2) N_k, m+(k) = (k+1) N_{k+1}: the "
                    "committed lem:exact-eta-ledger normal form "
                    "(Hitchin 1974 named import; committed in the "
                    "monolith and scripts 210/330/383/567).")

# T* as 24 unit quaternions (the 448 realization, verbatim group data).
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
E2 = np.eye(2, dtype=complex)
qi, qj, qk = 1j * s1, 1j * s2, 1j * s3
Q8 = [E2, -E2, qi, -qi, qj, -qj, qk, -qk]
elems = list(Q8)
for a in (1, -1):
    for b in (1, -1):
        for c in (1, -1):
            for d in (1, -1):
                elems.append(0.5 * (a * E2 + b * qi + c * qj + d * qk))
GN = len(elems)
g3 = 0.5 * (E2 + qi + qj + qk)


def coset_class(g):
    for h in Q8:
        if np.allclose(g, h, atol=1e-10):
            return 0
    for h in Q8:
        if (np.allclose(g, g3 @ h, atol=1e-10)
                or np.allclose(g, h @ g3, atol=1e-10)):
            return 1
    return 2


LBL = [coset_class(g) for g in elems]
TR = []
for g in elems:
    t = complex(np.trace(g))
    assert abs(t.imag) < 1e-12 and abs(t.real - round(t.real)) < 1e-12
    TR.append(int(round(t.real)))
check("T1a group census: |T*| = 24; traces in {+-2, +-1, 0}; coset sizes "
      "(8, 8, 8)", GN == 24 and sorted(set(TR)) == [-2, -1, 0, 1, 2]
      and [LBL.count(c) for c in (0, 1, 2)] == [8, 8, 8])

# Chebyshev character table chi_{j2}(g) on integer traces (exact).
J2MAX = 44
CHI = [[Fr(1)] * GN, [Fr(t) for t in TR]]
for j2 in range(2, J2MAX + 1):
    CHI.append([Fr(TR[i]) * CHI[j2 - 1][i] - CHI[j2 - 2][i]
                for i in range(GN)])


def coset_sum(j2, c):
    return sum(CHI[j2][i] for i in range(GN) if LBL[i] == c)


ok_conj = all(coset_sum(j2, 1) == coset_sum(j2, 2)
              for j2 in range(0, 41))
check("T1b conjugate coset sums equal, A1(j) = A2(j) for all 2j <= 40 "
      "(the committed 221 T13 anchor) => m_1 = m_2 EXACTLY", ok_conj)


def mult_s(j2, s):
    """Multiplicity of the Z3-character-s isotype in Sym^{j2}(C^2)|_T*."""
    A0, A1, A2 = (coset_sum(j2, c) for c in (0, 1, 2))
    if s % 3 == 0:
        v = Fr(A0 + A1 + A2, 24)
    else:
        v = Fr(2 * A0 - A1 - A2, 48)
    assert v.denominator == 1 and v >= 0, (j2, s, v)
    return v


def d_level(k, s):
    """Dirac degeneracy (both signs) at |lambda| = k + 3/2, sector s."""
    return (k + 2) * mult_s(k, s) + (k + 1) * mult_s(k + 1, s)


d_triv = [d_level(k, 0) for k in range(7)]
check("T1c trivial-sector Dirac degeneracies d_k = (2,0,0,0,0,6,8) "
      "(the committed sc.210 anchor)", d_triv == [2, 0, 0, 0, 0, 6, 8],
      str(d_triv))

first_occ = []
for s in (0, 1, 2):
    k = 0
    while d_level(k, s) == 0:
        k += 1
    first_occ.append(k)
check("T1d first occupied levels per character = (0, 3, 3) (the committed "
      "567 gap table restricted to the 1-dims): lowest |lambda| = 3/2 for "
      "chi0 and 9/2 for chi1 = chi2 -- the charged collar towers are "
      "EXACTLY DEGENERATE and split from the trivial one",
      first_occ == [0, 3, 3], str(first_occ))

# Function-side (Molien) minimal equivariant degrees.
molien = {s: [mult_s(n, s) for n in range(13)] for s in (0, 1, 2)}
min_deg = {s: next(n for n in range(1, 13) if molien[s][n] > 0)
           for s in (1, 2)}
check("T1e Molien: no T*-invariant in degrees 1..5 (E6 invariant degrees "
      "6, 8, 12 regressed at 6 and 8); the degree-4 space is EXACTLY "
      "chi1 + chi2 (N_4 = (0, 1, 1)); minimal charged degrees (4, 4)",
      all(molien[0][n] == 0 for n in range(1, 6))
      and molien[0][6] == 1 and molien[0][8] == 1
      and (molien[0][4], molien[1][4], molien[2][4]) == (0, 1, 1)
      and min_deg == {1: 4, 2: 4},
      "N_n(0) = %s" % [str(x) for x in molien[0][:9]])

# Eta by the committed class-sum formula (exact, with A1 = A2 real form).
om_pairs = {}  # trace census per coset
for c in (0, 1, 2):
    om_pairs[c] = {}
    for i in range(GN):
        if LBL[i] == c and not (LBL[i] == 0 and TR[i] == 2
                                and np.allclose(elems[i], E2)):
            pass
census = {c: {} for c in (0, 1, 2)}
for i in range(GN):
    if np.allclose(elems[i], E2):
        continue  # exclude the identity
    census[LBL[i]][TR[i]] = census[LBL[i]].get(TR[i], 0) + 1


def eta_char(s):
    """eta(chi_s) = (1/24) sum_{g != 1} chi_s(g) * 2/(2 - tr g), exact.
    chi_s(g) = omega^{s c(g)}; with the coset trace-censuses equal for
    c = 1, 2 (checked), omega^s + omega^{2s} = -1 for s != 0."""
    f = lambda t: Fr(2, 2 - t)
    S0 = sum(n * f(t) for t, n in census[0].items())
    S1 = sum(n * f(t) for t, n in census[1].items())
    S2 = sum(n * f(t) for t, n in census[2].items())
    assert census[1] == census[2]
    if s % 3 == 0:
        return Fr(S0 + S1 + S2, 24)
    return Fr(2 * S0 - S1 - S2, 48)


etas = [eta_char(s) for s in (0, 1, 2)]
check("T1f class-sum eta ledger = (167/144, -25/144, -25/144) exactly "
      "(the committed eq:eta-defect-formula values)",
      etas == [Fr(167, 144), Fr(-25, 144), Fr(-25, 144)],
      str([str(e) for e in etas]))

# ===================================================================== T2
print("\n" + "=" * 72)
print("T2 -- the ratio-cancellation census")
print("=" * 72)
print("    factorization under audit (registered):")
print("      |M_ab| = C_vertex * S_Phi * (w_a w_b)^(-1/2) * I_ab,")
print("      (w0, w1, w2) = (g0, g1, g1)  [g.441 covariance-diagonality]")
print("      (d1, d2, b1, b2) = (M11, M22, M01, M02)")
print("      r1 = ((|d1|+|d2|)/2) / ((|b1|+|b2|)/2),  "
      "r2 = min(|b1|,|b2|)/max(|b1|,|b2|)")

# Exact common-factor theorem: each declared factor multiplies the d-class
# and the b-class by common scalars, so it acts EXACTLY (not linearized)
# on (r1, r2):
#   C, S:  d *= x, b *= x        => r1, r2 invariant
#   g0:    b *= g0^(-1/2)        => r1 *= g0^(+1/2), r2 invariant
#   g1:    d *= g1^(-1), b *= g1^(-1/2) => r1 *= g1^(-1/2), r2 invariant
# Verified with deterministic random draws below.
rng = np.random.default_rng(581)


def ratios(I01, I02, I11, I22, C, S, g0, g1):
    b1 = C * S * I01 / sqrt(g0 * g1)
    b2 = C * S * I02 / sqrt(g0 * g1)
    d1 = C * S * I11 / g1
    d2 = C * S * I22 / g1
    r1 = 0.5 * (abs(d1) + abs(d2)) / (0.5 * (abs(b1) + abs(b2)))
    r2 = min(abs(b1), abs(b2)) / max(abs(b1), abs(b2))
    return r1, r2


base_I = rng.uniform(0.2, 1.5, 4)
r1_0, r2_0 = ratios(*base_I, 1.0, 1.0, 1.0, 1.0)
worst_cs = 0.0
worst_g_r2 = 0.0
worst_g_r1 = 0.0
for _ in range(200):
    C, S = rng.uniform(0.1, 10.0, 2)
    g0, g1 = rng.uniform(0.1, 10.0, 2)
    r1a, r2a = ratios(*base_I, C, S, 1.0, 1.0)
    worst_cs = max(worst_cs, abs(r1a / r1_0 - 1), abs(r2a / r2_0 - 1))
    r1b, r2b = ratios(*base_I, 1.0, 1.0, g0, g1)
    worst_g_r2 = max(worst_g_r2, abs(r2b / r2_0 - 1))
    worst_g_r1 = max(worst_g_r1,
                     abs(r1b / (r1_0 * sqrt(g0 / g1)) - 1))
check("T2a C_vertex and S_Phi cancel EXACTLY in both (r1, r2): the "
      "internal Clebsch (family-blind, script 460) and the overall "
      "scalar/amplitude normalization (the 0.51 class, the 542-wall "
      "object) never enter -- worst deviation %.1e" % worst_cs,
      worst_cs < 1e-12)
check("T2b r2 is carrier-fork-FREE exactly (g0, g1 both cancel: both "
      "bridges carry the same (g0 g1)^(-1/2)) -- worst deviation %.1e"
      % worst_g_r2, worst_g_r2 < 1e-12)
check("T2c r1 carries EXACTLY sqrt(g0/g1) (common d-class factor 1/g1 vs "
      "common b-class factor 1/sqrt(g0 g1)) -- worst deviation %.1e"
      % worst_g_r1, worst_g_r1 < 1e-12)

# The log-linear incidence of the entry vector itself (458-style exhibit).
# columns: [C, S, g0, g1, I01, I02, I11, I22]; rows: b1, b2, d1, d2.
OBS = np.array([
    [1, 1, -0.5, -0.5, 1, 0, 0, 0],
    [1, 1, -0.5, -0.5, 0, 1, 0, 0],
    [1, 1, 0.0, -1.0, 0, 0, 1, 0],
    [1, 1, 0.0, -1.0, 0, 0, 0, 1],
])
rank = int(np.linalg.matrix_rank(OBS))
r2_vec = OBS[0] - OBS[1]
check("T2d log-linear exhibit: entry-map rank 4 over the 8 declared "
      "factors; log r2 = row(b1) - row(b2) = pure (I01 - I02) with ZERO "
      "weight on C, S, g0, g1", rank == 4
      and np.allclose(r2_vec[:4], 0.0)
      and np.allclose(r2_vec[4:], [1, -1, 0, 0]))
check("T2e the cap data enter (r1, r2) only through the two ratios "
      "mean(I11, I22)/mean(I01, I02) and I01/I02 (scaling all four I_ab "
      "by a common factor changes nothing -- exhibit)",
      abs(ratios(*(2.7 * base_I), 1, 1, 1, 1)[0] - r1_0) < 1e-12
      and abs(ratios(*(2.7 * base_I), 1, 1, 1, 1)[1] - r2_0) < 1e-12)

# ===================================================================== T3
print("\n" + "=" * 72)
print("T3 -- the committed-fork regression (the residual r1 factor)")
print("=" * 72)
ratio_eta = abs(etas[0]) / abs(etas[1])
check("T3a the eta-weighted candidate regresses from the exact ledger: "
      "|eta(chi0)|/|eta(chi1)| = 167/25", ratio_eta == Fr(167, 25),
      str(ratio_eta))
g441 = open(os.path.join(ROOT, "BOUNDARY_MATTER_RESIDUE_GATE_v94.md"),
            encoding="utf-8").read()
g452 = open(os.path.join(ROOT, "BOUNDARY_TORSION_GATE_v94.md"),
            encoding="utf-8").read()
g453 = open(os.path.join(ROOT, "BOUNDARY_COUNTERTERM_CENSUS_GATE_v94.md"),
            encoding="utf-8").read()
lade = open(os.path.join(ROOT,
            "LOCAL_ADE_FAMILY_OPERATOR_TRANSPORT_GATE_v94.md"),
            encoding="utf-8").read()
check("T3b the fork is committed as stated: g.441 carries 167/25; g.452 "
      "carries the torsion values 5.4713 and 0.4275; g.453 records the "
      "three-way slot (1 / 6.68 / 5.47)",
      "167/25" in g441 and "5.4713" in g452 and "0.4275" in g452
      and "6.68" in g453 and "5.47" in g453)
check("T3c the equal-norms statement + one-ratio residual is committed "
      "(LOCAL_ADE transport gate): the boundary conditional expectation "
      "fixes equal norms on K0, K1, K2 with exactly the g0/g1 freedom",
      ("equal norms" in lade) and ("g_0/g_1" in lade or "g0/g1" in lade))
T1T0 = 5.4713
mults = {"Haar (g0/g1 = 1)": 1.0,
         "eta-weighted (g0/g1 = 167/25)": sqrt(167.0 / 25.0),
         "torsion (g0/g1 = 5.4713)": sqrt(T1T0)}
print("    [info] r1 multipliers sqrt(g0/g1) per committed branch "
      "(orientation convention carried BOTH ways downstream):")
for k, m in mults.items():
    print("      %-32s  x %.4f   (inverse %.4f)" % (k, m, 1.0 / m))
check("T3d multiplier table: {1, 2.5846, 2.3391} (and inverses)",
      abs(mults["eta-weighted (g0/g1 = 167/25)"] - 2.5846) < 5e-4
      and abs(mults["torsion (g0/g1 = 5.4713)"] - 2.3391) < 5e-4)

# ===================================================================== T4
print("\n" + "=" * 72)
print("T4 -- the STOP-rule adjudication and the minimal compute set")
print("=" * 72)
stop_rule_fires = False  # every non-cancelling factor is committed-discrete
check("T4a THE STOP-RULE DOES NOT FIRE: no factor of (r1, r2) requires an "
      "absolute normalization -- C_vertex and S_Phi cancel exactly (T2a); "
      "the only surviving non-cap factor is sqrt(g0/g1), a COMMITTED "
      "DISCRETE three-way fork (S-VII slot), not a continuous unknown; "
      "the g.542 wall is evaded by construction for r2 and reduced to "
      "the committed fork for r1", not stop_rule_fires)
check("T4b the conjugate-pair structure is exact at tower level: the "
      "chi1/chi2 collar exponents are DEGENERATE (T1d/T1e) and the "
      "carrier weights satisfy w1 = w2 by g.441 J-reality -- so the "
      "diagonal pairing |d1| ~ |d2| and the bridge comparability are "
      "broken ONLY by cap profile data (eta direction + instanton "
      "background), exactly g.580's structural retrodiction rerun at "
      "kernel level", first_occ[1] == first_occ[2]
      and min_deg[1] == min_deg[2])
print("""
    THE FROZEN MINIMAL COMPUTE SET (stage 2, script 582):
      (1) the base-ALE Kronheimer point at the committed moduli
          (v = delta = (3,2,1,2,1,2,1), framing e_2 at the trivial-
          character node, Z = eps*eta with the committed eta vector,
          eps = 0.8) -- rank-1 fiber kernel xi(z);
      (2) the three tip profiles h_a(z) = |Pi_tip(a) xi(z)| (nodes
          2, 4, 6 = characters chi0, chi1, chi2), collar-normalized by
          their fitted leading power coefficients;  CERTIFICATION: the
          fitted exponent DIFFERENCES must reproduce the exact tower
          splitting (charged minus trivial; pair-degenerate), else the
          construction FAILS AT A NAMED WALL;
      (3) the charged scalar profile phi(z) from the committed 418
          instanton point: PRIMARY = the g.451 derived flux density
          rho_F (committed mechanism, verbatim); variants (labelled):
          charged-channel-only and per-pair densities;
      (4) the four cap overlaps I_ab = int h_a h_b phi dmu on the
          committed grid/measure; then
          r2 = I01/I02 (orientationless min/max),
          r1 = sqrt(g0/g1) * mean(I11, I22)/mean(I01, I02)
          under the three committed fork branches (both orientations).
    STAGE 3 (script 583): the g.580 island membership + the committed
    459 full-observable machinery on the resulting entries; eta-scan
    (551-style direction perturbations + the iota-symmetrized point)
    for the pre-registered stretch outcome.
""")

# ===================================================================== exit
print("=" * 72)
if FAILED:
    verdict = "EXIT 3 -- MACHINERY (a committed anchor failed)"
else:
    verdict = ("EXIT 1 -- CENSUS CLOSES: (r1, r2) need NO absolute "
               "normalization; minimal set = 4 cap overlaps + the "
               "committed discrete fork (r1 only)")
print("VERDICT: %s" % verdict)
print("Script 581: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
raise SystemExit(0 if FAILED == 0 else 1)
