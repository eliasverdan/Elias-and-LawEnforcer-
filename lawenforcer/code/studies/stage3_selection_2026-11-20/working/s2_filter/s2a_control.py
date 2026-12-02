"""s2a_control.py - Test SEL / S2, controls (20 Nov 2026). Run: py -3.11 s2a_control.py > out_s2a.txt

EXPECTED (written before the first run)
  E1  Indices: T(4) = 1/2, T(6) = 1, T(10) = 3, T(15) = 4, T(20) = 13/2, T(20'') = 21/2, T(20') = 8, T(36) = 33/2
      (the last three from memory, not sure); anomalies A(4) = 1, A(10) = 8, A(20) = 7, A(20'') = 35, A(36) = 21
      (the values quoted in REPORT_N3).
  E2  The 16, no scalars: b = (44/3 - 4N/3, 22/3 - 4N/3, 22/3 - 4N/3): N = 1: (40/3, 6, 6); N = 3: (32/3, 10/3, 10/3).
  E3  Literature control: Chamseddine-Connes-van Suijlekom arXiv:1507.08161 eq. (34): three families with complex
      scalars (15,2,2) + (1,2,2) + (10,1,3) + (6,1,1) give (b_R, b_L, b_4) = (-26/3, -2, 2); eq. (35), adding
      (10,3,1) + (6,1,1): (-26/3, -26/3, -4/3). SM sub-check: SU(3) with 3 families b = 7; SU(2) fermions only 10/3.
  E4  The record's content (Delta_R (10,1,3), Delta_L (10,3,1), Phi (1,2,2), Sigma (15,2,2), all complex):
      b_4 = 10/3 - 4N/3, b_L = b_R = -14/3 - 4N/3 (the record's own formula, FNS REPORT.txt:110).
  E5  Own enumeration, c = -1, chiral, SU(4)^3 = 0: counts 2, 16, 90 at dimension 16, 32, 48 and nothing else <= 48;
      to 128: 2, 16, 90, 268, 1034, 4478, 11534, 36900; identical as sets to nsa_lib.search.
"""
import sys, time, pathlib
from fractions import Fraction as Fr
from collections import Counter
import s2_lib as S

t0 = time.time()
print("E1 indices and anomalies (Casimir formula = character route asserted inside s2_lib)")
for d in [(1, 0, 0), (0, 1, 0), (2, 0, 0), (1, 0, 1), (1, 1, 0), (0, 2, 0), (3, 0, 0), (2, 0, 1), (0, 1, 1), (1, 2, 0),
          (2, 1, 0), (1, 1, 1), (4, 0, 0), (0, 3, 0)]:
    print(f"   {str(d):10s} dim {S.su4_dim(d):4d}  quadrality {S.quad(d)}  T = {str(S.su4_index(d)):6s}  A = {S.su4_anom(d)}")

R = lambda d, m, n: (d, m, n)
f4, f4b = (1, 0, 0), (0, 0, 1)
fam = [(R(f4, 2, 1), 1), (R(f4b, 1, 2), 1)]


def famN(N):
    return [(r, N * k) for r, k in fam]


print("\nE2 the 16, fermions only: N, (b_4, b_L, b_R)")
for N in (1, 2, 3, 4, 5, 6, 10, 11):
    print(f"   N = {N:2d}: {tuple(str(x) for x in S.beta(famN(N)))}")

print("\nE3 literature control, arXiv:1507.08161 eqs. (34), (35) [three families]")
ccvs34 = [(R((1, 0, 1), 2, 2), 1), (R((0, 0, 0), 2, 2), 1), (R((2, 0, 0), 1, 3), 1), (R((0, 1, 0), 1, 1), 1)]
b = S.beta(famN(3), cscalars=ccvs34)
print(f"   (34) content (15,2,2)+(1,2,2)+(10,1,3)+(6,1,1) complex: (b_R, b_L, b_4) = ({b[2]}, {b[1]}, {b[0]})"
      f"   expected (-26/3, -2, 2): {b == (Fr(2), Fr(-2), Fr(-26, 3))}")
ccvs35 = ccvs34 + [(R((2, 0, 0), 3, 1), 1), (R((0, 1, 0), 1, 1), 1)]
b = S.beta(famN(3), cscalars=ccvs35)
print(f"   (35) adding (10,3,1)+(6,1,1): (b_R, b_L, b_4) = ({b[2]}, {b[1]}, {b[0]})"
      f"   expected (-26/3, -26/3, -4/3): {b == (Fr(-4, 3), Fr(-26, 3), Fr(-26, 3))}")
print(f"   SM sub-check: SU(3), 3 families: 11 - (2/3)(1/2)(4)(3) = {11 - Fr(2, 3) * Fr(1, 2) * 4 * 3};"
      f" SU(2), 3 families, no Higgs: 22/3 - (2/3)(1/2)(4)(3) = {Fr(22, 3) - Fr(2, 3) * Fr(1, 2) * 4 * 3}")

print("\nE4 the record's benchmark content: Delta_R (10,1,3), Delta_L (10,3,1), Phi (1,2,2), Sigma (15,2,2), complex")
rec = [(R((2, 0, 0), 1, 3), 1), (R((2, 0, 0), 3, 1), 1), (R((0, 0, 0), 2, 2), 1), (R((1, 0, 1), 2, 2), 1)]
print(f"   real scalar fields: {2 * sum(S.dim(r) * k for r, k in rec)} (without Sigma: {2 * sum(S.dim(r) * k for r, k in rec[:3])})")
ok = True
for N in range(0, 11):
    b = S.beta(famN(N), cscalars=rec)
    exp = (Fr(10, 3) - Fr(4 * N, 3), Fr(-14, 3) - Fr(4 * N, 3), Fr(-14, 3) - Fr(4 * N, 3))
    ok &= b == exp
    print(f"   N = {N:2d}: (b_4, b_L, b_R) = ({b[0]}, {b[1]}, {b[2]})")
print(f"   equals 10/3 - 4N/3, -14/3 - 4N/3 for N = 0..10: {ok}")

print("\nE5 own enumeration against nsa_lib")
DMAX = 128
reps = S.cminus_irreps(DMAX)
print(f"   c = -1 irreducibles of dimension <= {DMAX}: {len(reps)}; self-conjugate among them: "
      f"{sum(1 for r in reps if S.conj(r) == r)}; all dimensions divisible by 8: {all(S.dim(r) % 8 == 0 for r in reps)}")
sets = S.enumerate_sets(reps, DMAX)
cnt = Counter(d for _, d in sets)
print("   dim: own count")
for d in sorted(cnt):
    print(f"   {d:4d}: {cnt[d]}")
exp = {16: 2, 32: 16, 48: 90, 64: 268, 80: 1034, 96: 4478, 112: 11534, 128: 36900}
print(f"   counts equal the record's (DISPOSITIONS_NSA S4): {dict(cnt) == exp}")
print(f"   [own enumeration {time.time() - t0:.1f} s]")
nsa = pathlib.Path(__file__).resolve().parents[3] / "stage1_nonspin_anomaly_2026-11-20" / "working" / "n3_rivals"
sys.path.insert(0, str(nsa))
import nsa_lib as L
irrB = [r for r in L.all_irreps(DMAX) if L.c_sign(r) == -1]
theirs = L.search(irrB, DMAX)
mine = {frozenset(m) for m, _ in sets}
their = {frozenset(m) for m, _, _ in theirs}
print(f"   nsa_lib.search: {len(theirs)} sets; identical as sets of multisets: {mine == their}")
print(f"   index/anomaly agree with nsa_lib (tableau route) on all {len({r[0] for r in reps})} SU(4) irreducibles: "
      f"{all(S.su4_anom(r[0]) == L.su4_anom(r[0]) for r in reps)}")
print(f"   [total {time.time() - t0:.1f} s]")
