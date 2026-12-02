"""The higher-level heterotic count under strict K2, part 1 (16 Oct 2026; NOTE.md in this folder). Exact arithmetic.

Question: can Pati-Salam be realised at Kac-Moody level k > 1 in a heterotic string with (-1)^F = c on every state
(strict K2, c = exp(3 pi i (B-L)) = -1 in SU(4)), three chiral 16s and a massless (10,1,3)?

Sections.
  C0  sanity: the record's G3 numbers (K2N section 2) and SU(N)_k data.
  C1  simple currents: the current J4^2 = (k,k) of SU(4)_k has h = k/2 and monodromy (-1)^{|lam|} = c on every
      integrable irrep; the Pati-Salam quotient current (J4^2, J_L, J_R) has h = k4/2 + kL/4 + kR/4.
  C2  the criterion on the five 10D heterotic strings: (-1)^F = z (central)  <=>  the class (J_z ; O8) is in the
      partition function, with h(J_z) = 1/2 mod 1; tachyon iff h(J_z) = 1/2.
  C3  the same criterion in free-fermionic form: the NS-sector state psibar^a_{-1/2}|0> (h_L = 1/2, h_R = 0)
      survives every GSO projection iff each basis vector has the same periodicity on psi^mu and on psibar^a.
  C4  the level table: which (k4, kL, kR) allow strict K2 with the Pati-Salam quotient, and a massless (10,1,3).
Run:  python -I hl_count.py > hl_count_run1_output.txt
"""
import itertools
import random
import sys
from fractions import Fraction as Fr

import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hl_common import (C2N, c_su, current, dimN, h_current, h_su2, hN, integrable, mono_charge, name4, partitions)

sys.stdout.reconfigure(newline="\n")
FAILS = []


def check(label, ok):
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}")
    if not ok:
        FAILS.append(label)
    return ok


def h1013(k4, kR):
    return hN((2,), 4, k4) + h_su2(2, kR)


def c_ps(k4, kL, kR):
    return c_su(4, k4) + c_su(2, kL) + c_su(2, kR)


# ---------------------------------------------------------------------------------------------------------------
def C0():
    print("C0  sanity")
    check("dims 4, 6, 10, 15, 20', 45, 64", [dimN(l, 4) for l in [(1,), (1, 1), (2,), (2, 1, 1), (2, 2), (3, 1),
                                                                     (3, 2, 1)]] == [4, 6, 10, 15, 20, 45, 64])
    check("C2(4) = 15/8, C2(6) = 5/2, C2(10) = 9/2, C2(15) = 4 = h_dual",
          [C2N(l, 4) for l in [(1,), (1, 1), (2,), (2, 1, 1)]] == [Fr(15, 8), Fr(5, 2), Fr(9, 2), 4])
    g3 = [h1013(k, k) for k in (2, 3, 4)]
    check("record G3: h(10,1,3) = 5/4, 73/70, 43/48 at equal levels 2, 3, 4", g3 == [Fr(5, 4), Fr(73, 70), Fr(43, 48)])
    check("record G3/LITC: h(10,1,3) at (k4,kR) = (3,4): 41/42; (4,3): 77/80; (2,6), (5,2): 1",
          [h1013(3, 4), h1013(4, 3), h1013(2, 6), h1013(5, 2)] == [Fr(41, 42), Fr(77, 80), 1, 1])
    check("record G3: c(PS_4) = 15/2 + 2 + 2 = 23/2", c_ps(4, 4, 4) == Fr(23, 2))
    check("level one: h(4b,1,2) = 3/8 + 1/4 = 5/8", hN((1, 1, 1), 4, 1) + h_su2(1, 1) == Fr(5, 8))


# ---------------------------------------------------------------------------------------------------------------
def C1():
    print("C1  simple currents of SU(4)_k and SU(2)_k; the element c")
    ok_h, ok_m, ok_int = True, True, True
    for k in range(1, 13):
        J = current(2, 4, k)
        ok_int &= integrable(J, k)
        ok_h &= hN(J, 4, k) == h_current(2, 4, k) == Fr(k, 2)
        for lam in partitions(4, k):
            q = mono_charge(2, lam, 4)
            c = 1 if sum(lam) % 2 == 0 else -1
            ok_m &= (q == 0 and c == 1) or (q == Fr(1, 2) and c == -1)
    check("J4^2 = (k,k) is integrable at level k (k = 1..12)", ok_int)
    check("h(J4^2) = C2((k,k))/(k+4) = k/2 (k = 1..12)", ok_h)
    check("monodromy of J4^2 on every integrable irrep = (-1)^{|lam|} = c (k = 1..12)", ok_m)
    ok2 = all(h_su2(k, k) == Fr(k, 4) for k in range(1, 13))
    check("SU(2)_k current j = k/2 has h = k/4; its monodromy on spin j is (-1)^{2j}", ok2)
    print("  h(J4^2) by level:", ", ".join(f"k={k}: {Fr(k, 2)}" for k in range(1, 9)))
    print("  => h(J4^2) = 1/2 mod 1 iff k4 is odd.")


# ---------------------------------------------------------------------------------------------------------------
# C2: ten dimensions. Level-one factors, every class a simple current:
#   SO(2n)_1, n = 0 mod 4: O, V, S, C with weights 0, 1/2, n/8, n/8;   E8_1: one class;
#   SU(2)_1: o, v with weights 0, 1/4;   E7_1: o, v with weights 0, 3/4.
SO_FUS = {("O", x): x for x in "OVSC"}
SO_FUS.update({("V", "V"): "O", ("V", "S"): "C", ("V", "C"): "S", ("S", "S"): "O", ("S", "C"): "V", ("C", "C"): "O"})
Z2_FUS = {("o", "o"): "o", ("o", "v"): "v", ("v", "v"): "o"}
FACTOR = {
    "so": lambda n: (("O", "V", "S", "C"), {"O": Fr(0), "V": Fr(1, 2), "S": Fr(n, 8), "C": Fr(n, 8)}, SO_FUS),
    "e8": lambda n: (("E",), {"E": Fr(0)}, {("E", "E"): "E"}),
    "su2": lambda n: (("o", "v"), {"o": Fr(0), "v": Fr(1, 4)}, Z2_FUS),
    "e7": lambda n: (("o", "v"), {"o": Fr(0), "v": Fr(3, 4)}, Z2_FUS),
}


def fdata(f):
    return FACTOR[f[0]](f[1] if len(f) > 1 else None)


def mono(f, a, b):
    """e^{2 pi i (h(a x b) - h(a) - h(b))} as +-1, in factor f."""
    _, w, fus = fdata(f)
    c = fus.get((a, b)) or fus[(b, a)]
    ph = (w[c] - w[a] - w[b]) % 1
    assert ph in (0, Fr(1, 2))
    return 1 if ph == 0 else -1


def hcls(facs, cls):
    return sum((fdata(f)[1][x] for f, x in zip(facs, cls)), Fr(0))


FPAR = {"O8": 1, "V8": 1, "S8": -1, "C8": -1}
# The first five as in ../k2_uv_screen_2026-10-11/k2_heterotic_10d.py (sources there). Two more, located by
# working/LIT_C_spin_gauge.txt 1.9: SO(8) x SO(24), Blum-Dienes hep-th/9707160 eq. (6.7); (E7 x SU(2))^2, AFLP
# arXiv:2407.09597 eq. (2.17), factor order SU(2), E7, SU(2)', E7'.
THEORIES = {
    "SUSY E8xE8": ([("e8",), ("e8",)], [("V8", ("E", "E")), ("S8", ("E", "E"))]),
    "SUSY Spin(32)/Z2": ([("so", 16)], [("V8", ("O",)), ("V8", ("S",)), ("S8", ("O",)), ("S8", ("S",))]),
    "SO(16)xSO(16)": ([("so", 8), ("so", 8)],
                      [("V8", ("O", "O")), ("V8", ("S", "S")), ("S8", ("O", "S")), ("S8", ("S", "O")),
                       ("O8", ("V", "C")), ("O8", ("C", "V")), ("C8", ("V", "V")), ("C8", ("C", "C"))]),
    "SO(16)xE8 (tachyonic)": ([("so", 8), ("e8",)],
                              [("O8", ("V", "E")), ("V8", ("O", "E")), ("S8", ("S", "E")), ("C8", ("C", "E"))]),
    "SO(32) (tachyonic)": ([("so", 16)], [("O8", ("V",)), ("V8", ("O",)), ("S8", ("S",)), ("C8", ("C",))]),
    "SO(8)xSO(24) (tachyonic)": ([("so", 4), ("so", 12)],
                                 [("O8", ("O", "S")), ("O8", ("S", "O")), ("V8", ("O", "O")), ("V8", ("S", "S")),
                                  ("S8", ("V", "V")), ("S8", ("C", "C")), ("C8", ("V", "C")), ("C8", ("C", "V"))]),
    "(E7xSU(2))^2 (tachyonic)": ([("su2",), ("e7",), ("su2",), ("e7",)],
                                 [("V8", ("o", "o", "o", "o")), ("V8", ("v", "v", "v", "v")),
                                  ("S8", ("o", "o", "v", "v")), ("S8", ("v", "v", "o", "o")),
                                  ("C8", ("o", "v", "v", "o")), ("C8", ("v", "o", "o", "v")),
                                  ("O8", ("o", "v", "o", "v")), ("O8", ("v", "o", "v", "o"))]),
}


def C2():
    print("C2  ten dimensions: (-1)^F = z  <=>  (J_z ; O8) in Z, with h(J_z) = 1/2 mod 1; tachyon iff the J_z module")
    print("    (the coset of solutions J_z) has lowest weight 1/2. Strings: both supersymmetric ones and five of the seven")
    print("    non-supersymmetric ones (U(16) not located in O,V,S,C form; E8_2 lies outside the premise).")
    for name, (facs, terms) in THEORIES.items():
        sols = []
        for J in itertools.product(*[fdata(f)[0] for f in facs]):     # z is identified with the current J_z
            if all(eval_char(facs, J, cls) == FPAR[x8] for x8, cls in terms):
                sols.append(J)
        o8 = [cls for x8, cls in terms if x8 == "O8"]
        print(f"  {name:26s} solutions J_z = {sols if sols else 'none'}; O8 classes in Z = {o8 if o8 else 'none'}")
        for J in sols:
            hJ = hcls(facs, J)
            check(f"{name}: (J_z ; O8) = ({','.join(J)} ; O8) is a term of Z", J in o8)
            check(f"{name}: h(J_z) = {hJ} = 1/2 mod 1", hJ % 1 == Fr(1, 2))
        if sols:
            hmin = min(hcls(facs, J) for J in sols)
            tach = any(hcls(facs, cls) == Fr(1, 2) for cls in o8)
            check(f"{name}: tachyonic = {tach}; lowest weight of the J_z module = {hmin} (tachyon iff 1/2)",
                  tach == (hmin == Fr(1, 2)))
        else:
            check(f"{name}: no solution and no O8 term (consistent with the criterion)", not o8)
        for cls in o8:
            check(f"{name}: converse, the O8 class {cls} has monodromy (-1)^F on every term",
                  all(eval_char(facs, cls, c2) == FPAR[x8] for x8, c2 in terms))


def eval_char(facs, J, cls):
    v = 1
    for f, j, x in zip(facs, J, cls):
        v *= mono(f, j, x)
    return v

# ---------------------------------------------------------------------------------------------------------------
def survives_ns(state_fermions, basis, spacetime="psi"):
    """NS-sector GSO (KLT/ABK): a state in the all-antiperiodic sector survives basis vector b iff
    exp(i pi b.F) = delta_b, delta_b = -1 iff b is periodic on psi^mu. F = 1 for each excited complex fermion."""
    for b in basis:
        bF = sum(b[f] for f in state_fermions) % 2
        # exp(i pi bF) = delta_b  <=>  bF = b(psi) mod 2
        if bF != (b[spacetime] % 2):
            return False
    return True


def C3():
    print("C3  free fermions: the NS state psibar^a_{-1/2}|0> (h_L = 1/2, h_R = 0: a tachyon) and strict K2")
    rng = random.Random(20261016)
    ferms = ["psi", "psibar1", "phibar5", "phibar7", "eta1", "ybar1"]
    ok_strict, ok_k2p, ok_k2p3, seen_proj = True, True, True, False
    for trial in range(2000):
        nb = rng.randint(2, 8)
        # strict identity: b(psi) = b(psibar1) for every basis vector
        basis = []
        for _ in range(nb):
            b = {f: rng.randint(0, 1) for f in ferms}
            b["psibar1"] = b["psi"]
            basis.append(b)
        ok_strict &= survives_ns(["psibar1"], basis)
        # K2' identity of FMP's S~-models: b(psi) = b(psibar1) + b(phibar5) + b(phibar7) mod 2
        basis2 = []
        for _ in range(nb):
            b = {f: rng.randint(0, 1) for f in ferms}
            b["psi"] = (b["psibar1"] + b["phibar5"] + b["phibar7"]) % 2
            basis2.append(b)
        proj = not survives_ns(["psibar1"], basis2)
        hid_odd = any((b["phibar5"] + b["phibar7"]) % 2 for b in basis2)
        ok_k2p &= proj == hid_odd
        seen_proj |= proj
        ok_k2p3 &= survives_ns(["psibar1", "phibar5", "phibar7"], basis2)
    check("strict identity b(psi) = b(psibar) on every basis vector => psibar_{-1/2}|0> survives (2000 random bases)",
          ok_strict)
    check("K2' identity => psibar_{-1/2}|0> projected iff some basis vector has b(phibar5)+b(phibar7) odd", ok_k2p)
    check("K2' identity => the three-fermion state psibar phibar5 phibar7 |0> (h_L = 3/2, massive) survives", ok_k2p3)
    check("(control) the projection did occur in some K2' trials", seen_proj)
    print("  The NS-sector projection has no free GSO phase (C(0|b) = delta_b), so no phase choice removes the state.")
    print("  (The NS rule is the input (KLT/ABK); given it, survival is equivalent to the identity, and the random bases")
    print("   only exercise that equivalence. Strict K2 forces Z2 boundary conditions on psibar^{1,2,3}: other values")
    print("   break SU(4) to SU(3) x U(1).)")
    # C3b: the all-periodic vector 1 is in every free-fermionic basis (modular invariance). An identity
    # b(psi) = sum_{g in groups} b(g) mod 2 evaluated on 1 reads 1 = (number of groups) mod 2.
    # SU(4)_k realised on k copies of psibar^{1,2,3} (c = the product of the k copies' eps) needs k groups.
    print("  C3b [argument, no computation]: the all-periodic vector 1 is in every free-fermionic basis. On it an")
    print("  identity b(psi) = sum over g fermion groups of b(g) (mod 2) reads 1 = g (mod 2), so g must be odd: one")
    print("  group (psibar^{1,2,3}) for strict K2 at level one, three for FMP's K2' (psibar^1, phibar^5, phibar^7).")
    print("  This is the free-fermion face of the parity condition of C1/C4.")


# ---------------------------------------------------------------------------------------------------------------
def C4():
    print("C4  levels allowed by strict K2 with the Pati-Salam quotient, and the (10,1,3) at its primary weight")
    rows = []
    for k4, kL, kR in itertools.product(range(1, 13), repeat=3):
        psq = (Fr(k4, 2) + Fr(kL, 4) + Fr(kR, 4)) % 1 == 0
        strict = Fr(k4, 2) % 1 == Fr(1, 2)
        integ = k4 >= 2 and kR >= 2
        h = h1013(k4, kR) if integ else None
        cc = c_ps(k4, kL, kR)
        rows.append((k4, kL, kR, psq, strict, h, cc))
    named = {(4, 4, 4): "record: equal level 4", (3, 4, 4): "record K2N-G3: (k4,kR) = (3,4), kL = kR",
             (4, 3, 3): "LITC: (4,3)", (5, 2, 2): "LITC: (5,2)", (2, 6, 6): "LITC: (2,6)"}
    for r in rows:
        if r[:3] in named:
            k4, kL, kR, psq, strict, h, cc = r
            print(f"  {named[r[:3]]:42s} (k4,kL,kR) = {r[:3]}: PS quotient {psq}, strict K2 {strict}, "
                  f"h(10,1,3) = {h}, c = {cc}")
    check("(4,4,4) is excluded by strict K2 (h(J4^2) = 2 is an integer)", not [r for r in rows if r[:3] == (4, 4, 4)][0][4])
    check("(3,4,4) satisfies k4 odd but fails the PS quotient (h = 3/2 + 2 = 7/2)",
          [r for r in rows if r[:3] == (3, 4, 4)][0][3:5] == (False, True))
    ok = [r for r in rows if r[3] and r[4] and r[5] is not None and r[5] <= 1 and r[6] <= 22]
    lr = [r for r in ok if r[1] == r[2]]
    eq = [r for r in ok if r[0] == r[1] == r[2]]
    check("every allowed set has k4 odd and kL + kR = 2 mod 4", all(r[0] % 2 and (r[1] + r[2]) % 4 == 2 for r in ok))
    check("with kL = kR the allowed sets have all three levels odd", all(r[1] % 2 for r in lr))
    print("  smallest LR-symmetric allowed sets (k4; kL = kR), by k4 + 2 kR:")
    for r in sorted(lr, key=lambda r: (r[0] + 2 * r[2], r[0]))[:8]:
        print(f"    ({r[0]}; {r[1]}, {r[2]}): h(10,1,3) = {r[5]} = {float(r[5]):.4f}, c(PS) = {r[6]} = {float(r[6]):.3f}")
    print(f"  smallest equal-level allowed set: k = {eq[0][0] if eq else None}, h(10,1,3) = {eq[0][5] if eq else None}, "
          f"c = {eq[0][6] if eq else None}")
    check("the smallest equal level allowed by strict K2 with a massless-capable (10,1,3) is k = 5", eq and eq[0][0] == 5)
    print("  K2' (secondary): with a hidden current J_h, h(J4^2) + h(J_h) = 1/2 mod 1, i.e. h(J_h) = 1/2 - k4/2 mod 1;")
    print("  at k4 = 4 any hidden current of weight 1/2 mod 1 works (e.g. the vector of a hidden SO(2n)_1).")
    print("  strict-K2 tachyon test: the J_c module contains the components (J4^2;1;1) at h = k4/2 and (1;J_L;J_R) at")
    print("  (kL+kR)/4; at k4 = 1 the first is at 1/2, a forced tachyon. Other components depend on the rest of the chiral")
    print("  algebra (a hidden current rho with J4^2 x rho in the algebra puts (1;rho) in the module), so at odd k4 > 1 a")
    print("  tachyon is possible but not forced (referee F2).")
    check("level one: h(6) at SU(4)_1 = 1/2 and h(2,2) at SU(2)_1^2 = 1/2",
          hN((1, 1), 4, 1) == Fr(1, 2) and 2 * h_su2(1, 1) == Fr(1, 2))
    # referee F8: at level one the quotient current (6,2,2) has weight 1, so it gives massless vectors.
    hq = hN((1, 1), 4, 1) + 2 * h_su2(1, 1)
    check(f"level one with the PS quotient: the quotient current (6,2,2) has h = {hq} = 1, so (6,2,2) vectors are massless"
          " and su(4)+su(2)+su(2)+(6,2,2) = so(10) (dim 15+3+3+24 = 45): the gauge algebra is SO(10)_1, and the strict-K2"
          " tachyon is its 10 = (6,1,1)+(1,2,2)", hq == 1 and 15 + 3 + 3 + 6 * 2 * 2 == 45)


if __name__ == "__main__":
    print("hl_count.py -- higher-level heterotic count under strict K2, part 1 (16 Oct 2026)")
    for f in (C0, C1, C2, C3, C4):
        print("=" * 112)
        f()
    print("=" * 112)
    print(f"SUMMARY: {'ALL PASS' if not FAILS else 'FAILURES: ' + '; '.join(FAILS)}")
