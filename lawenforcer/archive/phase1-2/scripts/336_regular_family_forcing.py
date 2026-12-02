#!/usr/bin/env python3
# SC336 -- Forcing the regular-family premise: the regular local system is
#          the unique rank-3 deck assignment carrying a nondegenerate
#          Z_3-graded Majorana form.
#
# The premise A_reg (the physical boundary fermion bundle is the induced
# regular local system l_0 + l_1 + l_2) is the sole remaining content of
# "exactly three light families" (SC330). This script forces it. A rank-3
# flat abelian assignment is n = (n_0, n_1, n_2) with n_0 + n_1 + n_2 = 3
# (multiplicities of the deck characters chi_v); there are ten. Non-abelian
# flat options are excluded by the monograph's gauge-viability scan (2-dim
# irreps break SU(2)_R to Z_2; citation).
#
# REVISION 2026-07-26 (audit PROGRAMME_AUDIT_2026-07-26.md, defect D1),
# CORRECTED later the same day (round_7 verify_majorana_and_cover.py).
#
#   (a) The ORIGINAL version excluded seven assignments by an INTEGRALITY test
#       on the APS *boundary* defect alone. That test is invalid: it holds the
#       bulk term fixed at its regular value while varying only eta. The
#       committed ledger gives each sector operator index one, so each carries
#       its OWN bulk term B_a = 1 + eta_a/2, and the bulk difference exactly
#       compensates the eta difference (B_0 - B_1 = 2/3 = (eta_0 - eta_1)/2).
#       Every rank-3 assignment then has total index exactly 3. Check F2 now
#       CERTIFIES THAT FORECLOSURE instead of claiming the exclusion.
#
#   (b) The FIRST REPAIR claimed that Majorana nondegeneracy alone selects the
#       regular assignment. That was also wrong, and wrong in the same way as
#       (a): it computed the rank of the 0/1 SUPPORT MASK instead of the
#       maximal rank of a symmetric matrix supported there. The two differ
#       exactly where the support is everything -- the inert branch 3 chi_v,
#       whose mask has rank 1 but which admits a generic symmetric form of
#       rank 3. Ranks are now computed on GENERIC supported matrices.
#
#   The correct criterion is the two-form theorem: a nondegenerate Majorana
#   form (reality forces its charge to be 0) AND a nonzero Dirac form of a
#   different deck charge. Both are activation-type conditions on physical
#   operators; neither presupposes A_reg, so the derivation runs forward.
#   The theorem is also now a classification over ALL rank-3 flat bundles,
#   not just abelian ones (F7).
#
# Checks:
#   F1  the swap isometry: right multiplication by s = (1+i)/sqrt2 in the
#       binary octahedral normalizer descends to an isometry of S^3/T*
#       (s normalizes T*, s not in T*) and conjugation by s inverts the
#       deck label: chi_1 <-> chi_2 geometrically, so eta(chi_1) = eta(chi_2)
#       is forced and assignments come in swap-pairs.
#   F2  the boundary-defect route is FORECLOSED: with the committed
#       index-one-per-sector ledger, B_a = 1 + eta_a/2 exactly, the bulk
#       difference cancels the eta difference, and all ten assignments have
#       total APS index 3. No assignment is excluded by integrality.
#   F3  reality forces the Majorana charge: J sends a charge-s form to a
#       charge-(-s) form, so a J-compatible Majorana form has 2 s_M = 0,
#       i.e. s_M = 0 (2 is invertible mod 3).
#   F4  exhaustive rank scan on GENERIC supported matrices: at s_M = 0 the
#       assignments admitting a rank-3 Majorana form are EXACTLY the regular
#       one and the J-fixed inert branch 3 chi_0. Nondegeneracy alone does
#       NOT select.
#   F5  the second form: on 3 chi_0 every invariant form has charge 0, so a
#       nonzero Dirac form of charge s_D != 0 vanishes identically, while the
#       regular assignment carries nonzero forms at every charge. The
#       two-form criterion selects the regular assignment UNIQUELY.
#   F6  no boundary kernels: min |lambda| = 3/2 in every sector, so the eta
#       ledger needs no h-correction.
#   F7  de-circularisation and reach: both criteria are activation-type
#       conditions (the committed 2+1 texture implies the first whenever
#       A, B != 0 and is strictly stronger, but is derived downstream of
#       A_reg); and the criteria extend beyond the abelian class -- every
#       1 + 2 flat bundle has Majorana rank <= 1, so the imported non-abelian
#       exclusion is needed for exactly one candidate, the 3-dim irrep.

import numpy as np
import itertools
from fractions import Fraction as Fr

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL "), name)

# ---------------- F1: the swap isometry ---------------------------------------
q1 = np.eye(2, dtype=complex)
qi = np.array([[1j, 0], [0, -1j]])
qj = np.array([[0, 1], [-1, 0]], dtype=complex)
qk = np.array([[0, 1j], [1j, 0]])
key = lambda g: tuple(np.round(g.flatten().view(float), 6))
Tstar = [s * u for s in (1, -1) for u in (q1, qi, qj, qk)]
Tstar += [0.5 * (a * q1 + b * qi + c * qj + d * qk)
          for a, b, c, d in itertools.product([1, -1], repeat=4)]
Tk = {key(g) for g in Tstar}
w = 0.5 * (q1 + qi + qj + qk)
Q8k = {key(s * u) for s in (1, -1) for u in (q1, qi, qj, qk)}
def z3(g):
    for t in range(3):
        if key(np.linalg.matrix_power(np.linalg.inv(w), t) @ g) in Q8k:
            return t
    raise RuntimeError

s_swap = (q1 + qi) / np.sqrt(2)
normalizes = all(key(np.linalg.inv(s_swap) @ g @ s_swap) in Tk for g in Tstar)
outer = key(s_swap) not in Tk
inverts = all((z3(np.linalg.inv(s_swap) @ g @ s_swap) + z3(g)) % 3 == 0
              for g in Tstar)
check("F1 right multiplication by s = (1+i)/sqrt2 descends to an isometry"
      " of S^3/T* (normalizes T*, outer) and inverts the deck label:"
      " chi_1 <-> chi_2 geometrically", normalizes and outer and inverts)

# ---------------- F2: the boundary-defect route is foreclosed -----------------
eta = (Fr(167, 144), Fr(-25, 144), Fr(-25, 144))     # SC330 exact ledger
assignments = [n for n in itertools.product(range(4), repeat=3)
               if sum(n) == 3]

# committed ledger: each sector APS operator has index one. APS reads
#   ind_a = B_a - eta_a/2,   so   B_a = 1 + eta_a/2.
B = tuple(1 + e / 2 for e in eta)
bulk_cancels = (B[0] - B[1]) == (eta[0] - eta[1]) / 2 == Fr(2, 3)

print("\n   n = (n0,n1,n2)   boundary-defect diff   total APS index")
old_survivors, all_integral = [], True
for n in assignments:
    diff = sum((n[v] - 1) * eta[v] for v in range(3)) / 2   # boundary term only
    tot = sum(n[v] * (B[v] - eta[v] / 2) for v in range(3))  # actual index
    all_integral &= (Fr(tot).denominator == 1)
    if diff.denominator == 1:
        old_survivors.append(n)
    print(f"   {str(n):14s}   {str(diff):>18s}   {str(tot):>15s}")

check("F2 with each sector's own bulk term (forced by the committed"
      " index-one ledger, B_a = 1 + eta_a/2), the bulk difference exactly"
      " cancels the eta difference (2/3) and ALL TEN assignments have"
      " integral total APS index 3: the boundary-defect route excludes"
      " nothing and is foreclosed",
      bulk_cancels and all_integral
      and sorted(old_survivors) == sorted([(1, 1, 1), (1, 2, 0), (1, 0, 2)]))

# ---------------- F3: reality forces the Majorana charge ----------------------
J = {a: (-a) % 3 for a in range(3)}
sM_allowed = [t for t in range(3) if (2 * t) % 3 == 0]
check(f"F3 J sends a charge-s form to a charge-(-s) form, so a J-compatible"
      f" Majorana form obeys 2 s_M = 0 (mod 3); since 2 is invertible mod 3"
      f" this forces s_M in {sM_allowed} = {{0}}, i.e. the selection rule"
      f" q_i + q_j = 0.  At s_M = 0 the diagonal slot is the J-FIXED chi_0"
      f" and the off-diagonal pair (chi_1, chi_2) is J-CONJUGATE",
      sM_allowed == [0] and J[0] == 0 and J[1] == 2)

# ---------------- F4: generic-matrix rank scan --------------------------------
def charges(n):
    return [v for v in range(3) for _ in range(n[v])]

def max_sym_rank(ch, s, trials=40, seed=0):
    """maximal rank of a SYMMETRIC matrix supported where q_i + q_j = s.
       NB: the rank of the 0/1 support mask is NOT this number -- for the
       all-ones support the mask has rank 1 while generic matrices have
       rank 3.  This is the (b) correction in the header."""
    rng = np.random.default_rng(seed)
    best = 0
    for _ in range(trials):
        M = np.zeros((3, 3))
        for i in range(3):
            for j in range(i, 3):
                if (ch[i] + ch[j]) % 3 == s % 3:
                    v = rng.normal()
                    M[i, j] = v; M[j, i] = v
        best = max(best, np.linalg.matrix_rank(M, tol=1e-9))
    return best

def dirac_support(ch, s):
    """number of allowed entries of a charge-s bilinear form (need not be
       symmetric): the form can be nonzero iff this is positive"""
    return sum(1 for i in range(3) for j in range(3)
               if (ch[i] + ch[j]) % 3 == s % 3)

maj = {n: max_sym_rank(charges(n), 0) for n in assignments}
dirac = {n: max(dirac_support(charges(n), s) for s in (1, 2))
         for n in assignments}

print("\n   n = (n0,n1,n2)   charges      Majorana rank (s=0)   Dirac slots"
      " (s!=0)")
for n in assignments:
    print(f"   {str(n):14s}   {str(charges(n)):11s}  {maj[n]:>14d} {dirac[n]:>18d}")

nondeg = sorted(n for n in assignments if maj[n] == 3)
check(f"F4 at s_M = 0 the assignments admitting a rank-3 Majorana form are"
      f" EXACTLY {nondeg}: the regular one and the J-fixed inert branch."
      f"  Nondegeneracy ALONE does not select the regular assignment",
      nondeg == [(1, 1, 1), (3, 0, 0)])

# ---------------- F5: the second form selects ---------------------------------
two_form = sorted(n for n in assignments if maj[n] == 3 and dirac[n] > 0)
check(f"F5 on 3 chi_0 every invariant form has charge 0, so the charge-s_D"
      f" Dirac form has {dirac[(3, 0, 0)]} allowed slots for every s_D != 0"
      f" and vanishes identically, while the regular assignment has"
      f" {dirac[(1, 1, 1)]}: requiring a nondegenerate Majorana form AND a"
      f" nonzero Dirac form of a different deck charge selects"
      f" {two_form} uniquely",
      dirac[(3, 0, 0)] == 0 and dirac[(1, 1, 1)] > 0
      and two_form == [(1, 1, 1)])

# ---------------- F6: no boundary kernels -------------------------------------
def chi_su2(twoj, g):
    t = np.clip(np.trace(g).real / 2.0, -1, 1)
    th = np.arccos(t)
    if abs(np.sin(th)) < 1e-9:
        return (twoj + 1) * (1.0 if th < 1e-6 else (-1.0) ** twoj)
    return np.sin((twoj + 1) * th) / np.sin(th)

om = np.exp(2j * np.pi / 3)
ok6 = True
for v in range(3):
    for twoj in range(0, 8):
        N = sum(chi_su2(twoj, g) * np.conj(om ** ((v * z3(g)) % 3))
                for g in Tstar) / 24
        ok6 &= abs(N - round(N.real)) < 1e-9 and round(N.real) >= 0
check("F6 twisted multiplicities integral and nonnegative in every sector;"
      " the spectrum +-(3/2 + N) (SC330) has no kernel, so the ledger"
      " needs no h-correction", ok6)

# ---------------- F7: de-circularisation and reach ----------------------------
def committed_MR(A, B_):
    return np.array([[A, 0, 0], [0, 0, B_], [0, B_, 0]], dtype=float)
implies = all(np.linalg.matrix_rank(committed_MR(a, b)) == 3
              for a, b in [(1.0, 1.0), (0.3, 2.5), (7.0, 0.1)])
degen = [int(np.linalg.matrix_rank(committed_MR(a, b)))
         for a, b in [(0.0, 1.0), (1.0, 0.0), (0.0, 0.0)]]
check("F7 the committed 2+1 texture M_ee + M_taumu has rank 3 exactly when"
      f" A, B are both nonzero (degenerate cases give ranks {degen}), so the"
      " Majorana criterion is implied by -- and strictly weaker than -- the"
      " committed texture, and unlike it does not presuppose A_reg.  Reach:"
      " every 1+2 flat bundle has Majorana rank <= 1 (round_7"
      " verify_majorana_and_cover.py), so among ALL rank-3 flat bundles the"
      " imported non-abelian exclusion is needed for exactly one candidate,"
      " the 3-dim irrep",
      implies and max(degen) <= 2)

npass = sum(checks)
print(f"\nSC336 audit: {npass}/{len(checks)}")
print("Verdict: within the abelian flat class the regular local system is the")
print("UNIQUE assignment carrying both a nondegenerate Majorana form (whose")
print("charge reality forces to zero) and a nonzero Dirac form of a different")
print("deck charge.  Nondegeneracy alone is insufficient -- the J-fixed inert")
print("branch 3 chi_0 also admits a rank-3 form -- and the former")
print("boundary-defect/integrality route is foreclosed (F2), since each")
print("sector carries its own bulk term and every assignment has total index")
print("3.  The two criteria are activation-type conditions on the physical")
print("Majorana and Dirac operators; neither presupposes A_reg, so the")
print("derivation runs forward.  Named citation-level imports: the count")
print("three (integral sector ledger), and the non-abelian exclusion (needed")
print("for exactly one non-abelian candidate).")
