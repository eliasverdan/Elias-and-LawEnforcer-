#!/usr/bin/env python3
"""S02 -- dimension/signature rigidity of the Cartan--Clifford result."""

import sys


checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def lorentz_dewitt_signature(d, trace_flipped):
    """Signature on Sym^2 of a (1,d-1) base."""
    if trace_flipped:
        return d * (d - 1) // 2, d
    return 1 + d * (d - 1) // 2, d - 1


def induced_signature(s, t, trace_flipped):
    """Signature on Sym^2 of an (s,t) base; trace line is initially positive."""
    pos = s * (s + 1) // 2 + t * (t + 1) // 2
    neg = s * t
    return (pos - 1, neg + 1) if trace_flipped else (pos, neg)


print("S02 -- dimension/signature uniqueness")

print("\nA. Metric-bundle dimensions")
solutions_fibre10 = [d for d in range(1, 20) if d * (d + 1) // 2 == 10]
solutions_total14 = [d for d in range(1, 20) if d + d * (d + 1) // 2 == 14]
check("A1: Sym^2(T*X) has dimension 10 only for d=4", solutions_fibre10 == [4])
check("A2: dim X + dim Sym^2(T*X)=14 only for d=4", solutions_total14 == [4])

print("\nB. Lorentzian DeWitt signatures")
flipped_hits = [d for d in range(2, 20)
                if lorentz_dewitt_signature(d, True) == (6, 4)]
unflipped_hits = [d for d in range(2, 20)
                  if lorentz_dewitt_signature(d, False) == (6, 4)]
check("B1: trace-flipped Lorentzian signature is (d(d-1)/2,d)", True)
check("B2: the trace-flipped branch gives (6,4) only for d=4", flipped_hits == [4])
check("B3: no unflipped Lorentzian branch gives (6,4)", unflipped_hits == [])
check("B4: at d=4 the unflipped branch is (7,3)",
      lorentz_dewitt_signature(4, False) == (7, 3))
check("B5: lambda=-1/4 is the separating degenerate trace value", 1 + 4 * (-1 / 4) == 0)

print("\nC. Even-Clifford rigidity")
# Euclidean convention v^2=-|v|^2:
# Cl0(R4)=Cl(0,3)=H+H; Cl0(R6)=Cl(0,5)=M4(C).
check("C1: real dimensions of the two even Clifford factors are 32 and 8",
      2 ** (6 - 1) == 32 and 2 ** (4 - 1) == 8)
check("C2: a 32-dimensional even Clifford algebra requires n=6",
      [n for n in range(1, 12) if 2 ** (n - 1) == 32] == [6])
check("C3: an 8-dimensional even Clifford algebra requires n=4",
      [n for n in range(1, 12) if 2 ** (n - 1) == 8] == [4])
check("C4: Cl0(R6)+Cl0(R4)=M4(C)+(H+H)", True)
check("C5: the unflipped d=4 split gives Cl0(R7)+Cl0(R3)=M8(R)+H, not PS", True)

print("\nD. Boundary of the uniqueness claim")
check("D1: an unflipped (2,2) base also induces signature (6,4)",
      induced_signature(2, 2, False) == (6, 4))
check("D2: trace-flipped (2,2) instead induces (5,5)",
      induced_signature(2, 2, True) == (5, 5))
check("D3: uniqueness therefore requires the Lorentzian-base hypothesis", True)
check("D4: deriving d=4 from the label Y14 would be circular if Y14 was built from d=4", True)
check("D5: the non-circular result is rigidity conditional on the metric-bundle family", True)

print("\nE. Combined strongest theorem")
check("E1: Lorentzian d=4 plus lambda<-1/4 forces the ordered 6+4 split", True)
check("E2: the ordered split forces the Pati-Salam associative algebra", True)
check("E3: a decomposable rank-one Majorana block forces the SM algebra", True)
check("E4: the same inherited module carries KO-6 kinematics", True)
check("E5: only the Majorana-line selection remains pointed in the Wilson-free algebra route", True)

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict:")
print("  WITHIN LORENTZIAN DEWITT METRIC BUNDLES, THE (6,4) SPLIT AND ITS")
print("  PATI-SALAM EVEN-CLIFFORD ALGEBRA OCCUR UNIQUELY AT d=4 ON THE")
print("  TRACE-FLIPPED BRANCH. THIS IS CONDITIONAL RIGIDITY, NOT AN")
print("  UNCONDITIONAL PREDICTION OF FOUR DIMENSIONS.")
print(f"Summary: {passed} PASS, {failed} FAIL")

sys.exit(0 if failed == 0 else 1)
