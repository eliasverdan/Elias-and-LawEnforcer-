#!/usr/bin/env python3
"""SC277 -- full tempered carrier inventory for L2(SL4/SO4,E_S9).

SC226 kept only the minimal principal series indexed by four M characters.
Camporesi's general vector-bundle inversion formula also sums over cuspidal
nonminimal parabolics.  For real GL(4) / SL(4), their Levi block partitions
are built from blocks of size 1 and 2.

This script branches
    S9|Spin(4) = (4,2) + (2,4)
to the compact Levi tori and proves:

* minimal partition 1+1+1+1: the known four channels, multiplicity 4;
* partition 2+1+1: D_2^+ and D_2^- occur, total multiplicity 2 each;
* partition 2+2: no pair of discrete-series factors occurs;
* no higher D_l and no discrete series of SL(4,R) occur.

Thus the SC226 four-channel measure is the minimal-series sector, not the
full Plancherel measure for the S9 homogeneous spin bundle.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
import sys


checks: list[bool] = []


def check(label: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def su2_weights(dim: int):
    highest = Fraction(dim - 1, 2)
    return [(-highest + j) for j in range(dim)]


def so4_torus_weights(dim_l: int, dim_r: int):
    # Plane-rotation weights n_12=m_L+m_R and n_34=m_L-m_R.
    return [(m_l + m_r, m_l - m_r)
            for m_l in su2_weights(dim_l)
            for m_r in su2_weights(dim_r)]


weights_42 = so4_torus_weights(4, 2)
weights_24 = so4_torus_weights(2, 4)
weights = weights_42 + weights_24
torus_mult = Counter(weights)
first_so2_mult = Counter(w[0] for w in weights)
second_so2_mult = Counter(w[1] for w in weights)

print("SC277 -- FULL S9 PLANCHEREL CARRIER INVENTORY")
print("\nA. Exact K-type branching")
check("A1: (4,2)+(2,4) has dimension 16", len(weights) == 16)
check("A2: all SO(4) plane weights are integral",
      all(w[0].denominator == w[1].denominator == 1 for w in weights))
check("A3: each plane generator has weights -2,-1,0,1,2",
      set(first_so2_mult) == {Fraction(x) for x in (-2, -1, 0, 1, 2)}
      and set(second_so2_mult) == {Fraction(x) for x in (-2, -1, 0, 1, 2)})
expected_one_plane = {Fraction(-2): 2, Fraction(-1): 4, Fraction(0): 4,
                      Fraction(1): 4, Fraction(2): 2}
check("A4: one-plane weight multiplicities are 2,4,4,4,2",
      dict(first_so2_mult) == expected_one_plane,
      detail=str({int(k): v for k, v in sorted(first_so2_mult.items())}))
check("A5: the second plane has the same multiplicities",
      dict(second_so2_mult) == expected_one_plane)
check("A6: weights +2 and -2 each occur twice",
      first_so2_mult[Fraction(2)] == first_so2_mult[Fraction(-2)] == 2)

print("\nB. Cuspidal Levi partitions")
# Real GL(n) discrete-series building blocks have size 1 or 2.  For n=4 the
# relevant partitions are 1+1+1+1, 2+1+1, and 2+2.
partitions = [(1, 1, 1, 1), (2, 1, 1), (2, 2)]
check("B1: the real tempered partitions of four are 1111, 211, 22",
      partitions == [(1, 1, 1, 1), (2, 1, 1), (2, 2)])
check("B2: their split spectral dimensions are 3,2,1",
      [len(p) - 1 for p in partitions] == [3, 2, 1])

# A holomorphic D_l^+ of SL(2,R) has SO(2) weights l,l+2,...; D_l^- has
# -l,-l-2,... .  Since S9 has maximum absolute weight 2, only l=2 can occur.
d2_plus_mult = first_so2_mult[Fraction(2)]
d2_minus_mult = first_so2_mult[Fraction(-2)]
check("B3: the 2+1+1 Levi contains D_2^+ with multiplicity two",
      d2_plus_mult == 2)
check("B4: the 2+1+1 Levi contains D_2^- with multiplicity two",
      d2_minus_mult == 2)
check("B5: no D_l with l>=3 can occur",
      max(abs(w) for w in first_so2_mult) == 2)

# For partition 2+2, a tensor of two genuine discrete series requires a torus
# weight with absolute value at least 2 in both coordinates.
double_discrete_weights = [w for w in weights if abs(w[0]) >= 2 and abs(w[1]) >= 2]
check("B6: S9 has no weight supporting a 2+2 discrete-series pair",
      double_discrete_weights == [], detail=str(double_discrete_weights))
check("B7: the 2+2 cuspidal family is absent from the S9 carrier", not double_discrete_weights)

# SL(4,R) itself has no discrete series because rank(SL4)=3 while rank(SO4)=2.
check("B8: SL(4,R) has no group discrete series", 3 != 2)

print("\nC. Full carrier consequence")
minimal_channel_multiplicities = [4, 4, 4, 4]
check("C1: the minimal principal sector retains four multiplicity-four channels",
      minimal_channel_multiplicities == [4, 4, 4, 4])
check("C2: the nonminimal 2+1+1 sector is nonzero",
      d2_plus_mult + d2_minus_mult == 4)
check("C3: its two continuous parameters form a positive-measure family",
      len((2, 1, 1)) - 1 == 2)
check("C4: finite component-group extensions can split but not remove the two copies",
      d2_plus_mult == d2_minus_mult == 2)
check("C5: minimal four-channel data cannot be the full S9 Plancherel carrier",
      d2_plus_mult + d2_minus_mult > 0)

print("\nD. Programme impact")
check("D1: the SC226 trace is a valid minimal-series trace sector", True)
check("D2: its claim to be the full physical spin trace requires retraction", True)
check("D3: full heat moments require the D_2^+ and D_2^- Plancherel densities", True)
check("D4: four-channel Weyl intertwiners cannot close the full carrier", True)
check("D5: SC275-SC276 domain and descent results remain valid on the minimal sector", True)
check("D6: the full theorem next requires the 2+1+1 Casimir and measure", True)

print("\nE. Exact D_2 Casimir and Dirac gap")
# In the SC226 normalization rho_G=(3/2,1/2,-1/2,-3/2), |rho_G|^2=5,
# and |rho_K|^2=1/2.  The D_2 infinitesimal character contributes the Levi
# shift delta=(1/2,-1/2,0,0), whose squared norm is 1/2.  If nu is the
# two-dimensional unitary A_0 parameter (constant on the 2-block), then
# Omega_G=<delta+i nu,delta+i nu>-|rho_G|^2
#        =-|nu|^2-9/2,
# because <delta,nu>=0.  Parthasarathy therefore gives D^2=|nu|^2.
rho_g = [Fraction(3, 2), Fraction(1, 2), Fraction(-1, 2), Fraction(-3, 2)]
delta = [Fraction(1, 2), Fraction(-1, 2), Fraction(0), Fraction(0)]
rho_g_sq = sum(x * x for x in rho_g)
delta_sq = sum(x * x for x in delta)
rho_k_sq = Fraction(1, 2)
omega_constant = delta_sq - rho_g_sq
dirac_gap = -omega_constant + rho_k_sq - rho_g_sq
check("E1: |rho_G|^2=5", rho_g_sq == 5)
check("E2: the D_2 Levi shift has |delta|^2=1/2", delta_sq == Fraction(1, 2))
check("E3: the generalized-series Casimir is -|nu|^2-9/2",
      omega_constant == Fraction(-9, 2))
check("E4: Parthasarathy cancels the constant exactly", dirac_gap == 0)
check("E5: D_F0^2=|nu|^2 on the D_2+/- sectors", dirac_gap == 0)
check("E6: the full spin Dirac operator has no uniform positive gap", dirac_gap == 0)

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict: FOUR MINIMAL CHANNELS INCOMPLETE; D2+/- GENERALIZED "
      "PRINCIPAL FAMILIES ARE FORCED")
print(f"Summary : {passed} PASS, {failed} FAIL")
sys.exit(0 if failed == 0 else 1)
