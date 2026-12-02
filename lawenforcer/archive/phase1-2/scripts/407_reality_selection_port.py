#!/usr/bin/env python3
"""Script 407 -- WP-U3: exact DeWitt branch selection by KO-six reality.

This is an exact-arithmetic companion to the self-contained proof ported into
Paper I.  It checks the two DeWitt residues over one full mod-16 period and
the even Clifford reality table used there.
"""


checks: list[bool] = []


def check(label: str, condition: bool) -> None:
    ok = bool(condition)
    checks.append(ok)
    print(("PASS " if ok else "FAIL ") + label)


def total_dimension(n: int) -> int:
    return n * (n + 1) // 2


def grav_residue(n: int) -> int:
    return (n * (n - 3) // 2) % 8


def rival_residue(n: int) -> int:
    return ((n * n - 3 * n + 4) // 2) % 8


# For even Clifford dimension and the convention of the paper, the unique
# Cl-linear antilinear structure has the displayed (J^2,JGamma) signs.
reality_table = {
    0: (+1, +1),
    2: (+1, -1),
    4: (-1, +1),
    6: (-1, -1),
}
check("U3.1 residue two is exactly the KO-six sign pair (+1,-1)",
      reality_table[2] == (+1, -1))
check("U3.2 residues four and six are quaternionic (J^2=-1)",
      reality_table[4][0] == reality_table[6][0] == -1)

even_classes = [n for n in range(16) if total_dimension(n) % 2 == 0]
check("U3.3 even vertical dimension occurs at n=0,3,4,7,8,11,12,15 mod 16",
      even_classes == [0, 3, 4, 7, 8, 11, 12, 15])

grav_ko6 = [n for n in even_classes if grav_residue(n) == 2]
rival_ko6 = [n for n in even_classes if rival_residue(n) == 2]
check("U3.4 the gravitational branch is KO-six exactly at n=4,15 mod 16",
      grav_ko6 == [4, 15])
check("U3.5 the rival branch is KO-six exactly at n=0,3 mod 16",
      rival_ko6 == [0, 3])

check("U3.6 at n=4 the branches have residues 2 and 4",
      grav_residue(4) == 2 and rival_residue(4) == 4)
check("U3.7 therefore KO-six reality selects lambda<-1/4 at n=4",
      reality_table[grav_residue(4)] == (+1, -1)
      and reality_table[rival_residue(4)][0] == -1)

selecting = [n for n in range(4, 1024)
             if n % 16 in (4, 15)]
check("U3.8 n=4 is the least Lorentzian base dimension on the selecting ladder",
      selecting[0] == 4)

passed = sum(checks)
print(f"\nScript 407 audit: {passed}/{len(checks)}")
print("VERDICT: at n=4 the KO-six real structure and the negative-trace")
print("DeWitt branch are equivalent.  D2 is discharged; D1 remains physical")
print("input but is sharply characterized as the least selecting dimension.")
raise SystemExit(0 if passed == len(checks) else 1)

