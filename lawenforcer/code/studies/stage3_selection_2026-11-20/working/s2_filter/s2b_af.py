"""s2b_af.py - Test SEL / S2, asymptotic freedom, fermions only (20 Nov 2026).
Run: py -3.11 s2b_af.py DMAX > out_s2b_DMAX.txt

Part A  Scan: the enumerated chiral anomaly-free c = -1 sets of total dimension <= DMAX (nsa_lib.search, shown
        identical to the own enumeration up to 128 in out_s2a.txt); which have b_4 > 0, b_L > 0, b_R > 0.
Part B  Exhaustive search with NO dimension cut. One-loop freedom of a factor bounds the index sum:
        sum T_4 < 22, sum T_L < 11, sum T_R < 11. Indices are positive and additive, so every irreducible in a free
        set obeys the bound by itself; the admissible irreducibles are finitely many and so are the multisets.
        The script lists the admissible irreducibles (search box: SU(4) labels with a+b+c <= 8, m, n <= 12; the
        box is complete by the hand bounds in REPORT_S2 s.2 and the script checks that nothing admissible touches
        the box edge), then enumerates every chiral multiset with SU(4)^3 = 0 inside the bounds.
        Three variants: all three factors free; the two SU(2) factors only; SU(4) only.

EXPECTED (written before the first run; the requester's pre-registered T4 is scored separately)
  A1  Scan: the only sets with all three b > 0 are k copies of the 16 or of its conjugate, k = 1..5; ten sets.
      SU(4) alone would allow k <= 10 (b_4 = 44/3 - 4k/3), each SU(2) alone k <= 5 (b_2 = 22/3 - 4k/3).
  A2  None of the fourteen dimension-32 rivals is free; each fails on an SU(2) factor (isospin 3/2: T = 20 or 10).
  B1  Admissible irreducibles (all three bounds): (4,2,1), (4,1,2), (20,2,1), (20,1,2), (20'',2,1), (20'',1,2) and
      conjugates: twelve. Result of the exhaustive search: the same ten sets as A1 and nothing else.
  B2  SU(2) factors only: additionally sets with a 20-type doublet, e.g. (20,2,1) + (20b,1,2) (dimension 80, the
      first rival of the isospin-1/2 reading in REPORT_N3 s.6). Guess: a handful of such sets; not sure of the list.
  B3  SU(4) only: many sets (isospin is unbounded only through T_4 = T(R) m n < 22, so m n <= 42 for the 4);
      includes the dimension-32 rivals. Not a selection.
"""
import sys, time, pathlib, itertools
from fractions import Fraction as Fr
from collections import Counter
import s2_lib as S

DMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 128
t0 = time.time()
nsa = pathlib.Path(__file__).resolve().parents[3] / "stage1_nonspin_anomaly_2026-11-20" / "working" / "n3_rivals"
sys.path.insert(0, str(nsa))
import nsa_lib as L

print(f"PART A. Scan, total dimension <= {DMAX}")
irrB = [r for r in L.all_irreps(DMAX) if L.c_sign(r) == -1]
sets = [(m, d) for m, d, _ in L.search(irrB, DMAX)]
cnt = Counter(d for _, d in sets)
print(f"   sets: {len(sets)}; by dimension: {dict(sorted(cnt.items()))}   [{time.time() - t0:.1f} s]")
rows = []
for m, d in sets:
    b = S.beta(m)
    rows.append((m, d, b, S.family_k(m)))
free = [r for r in rows if all(x > 0 for x in r[2])]
free0 = [r for r in rows if all(x >= 0 for x in r[2])]
print(f"   all three b > 0: {len(free)} sets (with b >= 0: {len(free0)})")
for m, d, b, k in sorted(free, key=lambda r: (r[1], S.show(r[0]))):
    print(f"      dim {d:3d}: {S.show(m):40s} b = ({b[0]}, {b[1]}, {b[2]})   family multiple k = {k}")
print(f"   of these, not a multiple of the 16 or its conjugate: {sum(1 for r in free if r[3] == 0)}")
print("   per dimension: sets / b_4 > 0 / b_L > 0 / b_R > 0 / b_L and b_R > 0 / all three")
for dd in sorted(cnt):
    here = [r for r in rows if r[1] == dd]
    print(f"   {dd:4d}: {len(here):6d} / {sum(1 for r in here if r[2][0] > 0):6d} / {sum(1 for r in here if r[2][1] > 0):6d}"
          f" / {sum(1 for r in here if r[2][2] > 0):6d} / {sum(1 for r in here if r[2][1] > 0 and r[2][2] > 0):6d}"
          f" / {sum(1 for r in here if all(x > 0 for x in r[2])):6d}")
print("   multiples of the 16 in the list: k, b")
for m, d, b, k in sorted(rows, key=lambda r: r[1]):
    if k and m[0][0][1] == 2 or (k and d == 16):
        pass
seen = set()
for m, d, b, k in sorted(rows, key=lambda r: r[1]):
    if k and k not in seen:
        seen.add(k)
        print(f"      k = {k}: b = ({b[0]}, {b[1]}, {b[2]})")
print("   the dimension-32 sets: content, b, which factors fail")
for m, d, b, k in sorted((r for r in rows if r[1] == 32), key=lambda r: S.show(r[0])):
    fail = [n for n, x in zip(("4", "L", "R"), b) if x <= 0]
    print(f"      {S.show(m):38s} b = ({str(b[0]):5s}, {str(b[1]):5s}, {str(b[2]):5s})  fails: {fail if fail else 'none'}"
          + ("   [2 x 16]" if k else ""))

print("\nPART B. Exhaustive search, no dimension cut")
BOX_L, BOX_M = 8, 12
box = []
for a in range(BOX_L + 1):
    for b_ in range(BOX_L + 1 - a):
        for c in range(BOX_L + 1 - a - b_):
            d = (a, b_, c)
            if S.quad(d) % 2 == 0:
                continue
            for m in range(1, BOX_M + 1):
                for n in range(1, BOX_M + 1):
                    if (m + n) % 2 == 1:
                        box.append((d, m, n))
print(f"   search box: {len(box)} c = -1 irreducibles (labels a+b+c <= {BOX_L}, m, n <= {BOX_M})")
# monotonicity of the SU(4) index in each Dynkin label, checked on the box (used in the hand bound)
mono = all(S.su4_index((a + da, b_ + db, c + dc)) > S.su4_index((a, b_, c))
           for a in range(7) for b_ in range(7 - a) for c in range(7 - a - b_)
           for da, db, dc in ((1, 0, 0), (0, 1, 0), (0, 0, 1)))
print(f"   SU(4) index strictly increasing in each Dynkin label on the box: {mono}")
oddq = sorted({r[0] for r in box}, key=lambda d: (S.su4_index(d), d))
print("   odd-quadrality SU(4) irreducibles by index (first 8): "
      + ", ".join(f"{d}: dim {S.su4_dim(d)}, T {S.su4_index(d)}" for d in oddq[:8]))
BOUND = (Fr(22), Fr(11), Fr(11))


def run(active, name):
    adm = [r for r in box if all(S.indices(r)[i] < BOUND[i] for i in active)]
    edge = [r for r in adm if sum(r[0]) == BOX_L or r[1] == BOX_M or r[2] == BOX_M]
    print(f"\n   variant {name}: admissible irreducibles {len(adm)}; touching the box edge: {len(edge)}")
    if len(adm) <= 16:
        for r in sorted(adm, key=lambda r: (S.dim(r), r)):
            T = S.indices(r)
            print(f"      {S.label(r):14s} dim {S.dim(r):3d}  (T_4, T_L, T_R) = ({T[0]}, {T[1]}, {T[2]})  A = {S.anom(r)}")
    else:
        print(f"      largest dimension {max(S.dim(r) for r in adm)}; SU(4) parts: "
              f"{sorted({S._NAMES.get(r[0], str(r[0])) for r in adm})}; largest m or n: {max(max(r[1], r[2]) for r in adm)}")
    adm.sort(key=lambda r: (S.dim(r), r))
    n = len(adm)
    Ts = [S.indices(r) for r in adm]
    an = [S.anom(r) for r in adm]
    pos = {r: i for i, r in enumerate(adm)}
    cj = [pos.get(S.conj(r), -1) for r in adm]
    chosen = [0] * n
    stack, out = [], []

    def go(i, tot, A):
        if i == n:
            return
        go(i + 1, tot, A)
        if cj[i] >= 0 and chosen[cj[i]]:
            return
        k = 0
        cur = tot
        while True:
            cur = tuple(x + y for x, y in zip(cur, Ts[i]))
            if any(cur[j] >= BOUND[j] for j in active):
                break
            k += 1
            chosen[i] = k
            stack.append((adm[i], k))
            AA = A + k * an[i]
            if AA == 0:
                out.append(tuple(stack))
            go(i + 1, cur, AA)
            stack.pop()
        chosen[i] = 0

    go(0, (Fr(0), Fr(0), Fr(0)), 0)
    fam = [m for m in out if S.family_k(m)]
    print(f"      chiral sets with SU(4)^3 = 0 inside the bounds: {len(out)}; multiples of the 16 or its conjugate: "
          f"{len(fam)} (k = {sorted({S.family_k(m) for m in fam})}); others: {len(out) - len(fam)}")
    oth = sorted((m for m in out if not S.family_k(m)), key=lambda m: (sum(S.dim(r) * k for r, k in m), S.show(m)))
    dims = Counter(sum(S.dim(r) * k for r, k in m) for m in oth)
    if oth:
        print(f"      others by dimension: {dict(sorted(dims.items()))}" if len(dims) <= 40 else
              f"      others: dimensions {min(dims)} to {max(dims)}; at 32: {dims.get(32, 0)}, at 48: {dims.get(48, 0)}")
        for m in oth[:24]:
            b = S.beta(m)
            print(f"         dim {sum(S.dim(r) * k for r, k in m):3d}: {S.show(m):46s} b = ({b[0]}, {b[1]}, {b[2]})")
        if len(oth) > 24:
            print(f"         ... ({len(oth) - 24} more)")
    return out


full = run((0, 1, 2), "ALL THREE FACTORS FREE")
su2 = run((1, 2), "SU(2)_L AND SU(2)_R FREE (SU(4) not required)")
# CHOICE C1 (after run 1, which was killed after 7 minutes with no output written): the exhaustive multiset search
# for the variant "SU(4) free only" does not terminate (the admissible irreducibles are too many for an uncut
# search). It is replaced by the list of admissible irreducibles alone; B3 is scored from that list and from
# Part A's column "b_4 > 0". Header unchanged.
adm4 = [r for r in box if S.indices(r)[0] < BOUND[0]]
print(f"\n   variant SU(4) FREE ONLY (irreducibles only, see CHOICE C1): admissible irreducibles {len(adm4)}; "
      f"touching the box edge: {sum(1 for r in adm4 if sum(r[0]) == BOX_L or r[1] == BOX_M or r[2] == BOX_M)}; "
      f"SU(4) parts {sorted({S._NAMES.get(r[0], str(r[0])) for r in adm4})}; largest m n: {max(r[1] * r[2] for r in adm4)}; "
      f"largest dimension {max(S.dim(r) for r in adm4)}")
print("      (box edge m, n <= 12 cuts this list: T_4 = m n / 2 < 22 allows (4,1,42); the list is finite, m n <= 42)")
print(f"\n   [total {time.time() - t0:.1f} s]")
