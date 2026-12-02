"""r1c_f1_stateform.py - Scoping CB, route R1 (c): F1 when Z2-odd fermions may carry c = +1. 20 Nov 2026.

Uses (read-only import) the SU(4) dimension / index / anomaly routines of Test SEL's s2_lib.py; the enumeration is
written here. Group: (Spin x G_PS x Z2)/<(-1,c,tau)> = Spin x G_PS, so the admissible fermions are ALL irreducibles of
G_PS (quadrality + m + n even), with tau = -c fixed by the representation: c = -1 -> tau-even, c = +1 -> tau-odd.
Chiral = no invariant bilinear: no real irreducible (self-conjugate ones are real on G_PS) and no conjugate pair.
Anomalies: SU(4)^3 = 0; Witten: sum T_L and sum T_R integers; Z2-SU(n)^2: sum over tau-odd of T integer.
Freedom: fermions only, all three b > 0, i.e. sum T_4 < 22, sum T_L < 11, sum T_R < 11.

EXPECTED (written before the first run)
 E1  Control: with c = -1 only, exactly ten sets (k x 16 and k x 16bar, k = 1..5).
 E2  Control against the referee of Test SEL: with all G_PS irreducibles, 38 sets, 28 not family multiples, the
     smallest of dimension 42, (10b,1,1) + 4 (4,2,1) with b = (10, 2, 22/3).
 E3  In the 28 sets the tau-even (c = -1) part is NOT k x 16 in general (the anomaly cancels across the two sectors).
 E4  Every c = +1 irreducible has integer T_4, T_L, T_R: the Z2 mixed anomalies and Witten are automatic.
 E5  With X + Phi counted (b shifted by (-1/3, -1/3, -1)) the non-family sets persist (fewer).
 E6  Sets that contain three full families plus a chiral tau-odd addition: I expect none (budget T_L, T_R < 11).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
from fractions import Fraction as Fr
sys.path.insert(0, str(_REPO / "code/studies/stage3_selection_2026-11-20/working/s2_filter"))
import s2_lib as L

BOUND = (Fr(22), Fr(11), Fr(11))


def irreps(shift=(0, 0, 0), conly=None):
    out = []
    for d in L.su4_irreps(400):
        dd = L.su4_dim(d)
        for m in range(1, 8):
            for n in range(1, 8):
                rep = (d, m, n)
                if not L.allowed(rep):
                    continue
                T = L.indices(rep)
                if any(Fr(2, 3) * T[i] >= Fr(2, 3) * BOUND[i] - shift[i] for i in range(3)):
                    continue
                if conly is not None and L.cminus(rep) != conly:
                    continue
                out.append(rep)
    return sorted(out, key=lambda r: (L.dim(r), r))


def scan(reps, shift=(0, 0, 0)):
    """all multisets of complex irreducibles, no conjugate pair, SU(4)^3 = 0, Witten ok, b > 0 after shift"""
    reps = [r for r in reps if L.conj(r) != r]
    n = len(reps)
    T = [L.indices(r) for r in reps]
    A = [L.anom(r) for r in reps]
    pos = {r: i for i, r in enumerate(reps)}
    cj = [pos.get(L.conj(r), -1) for r in reps]
    lim = [Fr(2, 3) * BOUND[i] - shift[i] for i in range(3)]      # (2/3) sum T < lim
    out = []
    chosen = [0] * n
    stack = []

    def go(i, tot, a):
        if i == n:
            return
        go(i + 1, tot, a)
        if cj[i] >= 0 and chosen[cj[i]]:
            return
        k = 0
        while True:
            k += 1
            t = tuple(tot[j] + k * T[i][j] for j in range(3))
            if any(Fr(2, 3) * t[j] >= lim[j] for j in range(3)):
                break
            chosen[i] = k
            stack.append((reps[i], k))
            aa = a + k * A[i]
            if aa == 0 and t[1].denominator == 1 and t[2].denominator == 1:
                out.append((tuple(stack), t))
            go(i + 1, t, aa)
            stack.pop()
        chosen[i] = 0

    go(0, (Fr(0), Fr(0), Fr(0)), 0)
    return out


def bvals(t, shift=(0, 0, 0)):
    return tuple(Fr(11, 3) * c - Fr(2, 3) * x - s for c, x, s in zip(L.CADJ, t, shift))


def dimset(ms):
    return sum(k * L.dim(r) for r, k in ms)


def even_part(ms):
    return tuple((r, k) for r, k in ms if L.cminus(r))


def odd_part(ms):
    return tuple((r, k) for r, k in ms if not L.cminus(r))


print("== E1 control: c = -1 only ==")
r1 = irreps(conly=True)
s1 = scan(r1)
print(" irreducibles within the per-irrep bounds:", [L.label(r) for r in r1])
print(" sets:", len(s1), "; family multiples:", sum(1 for ms, t in s1 if L.family_k(ms)))
for ms, t in sorted(s1, key=lambda x: dimset(x[0])):
    print("   ", dimset(ms), L.show(ms), " b =", tuple(str(x) for x in bvals(t)))

print("\n== E2/E3 all G_PS irreducibles (tau fixed by c) ==")
r2 = irreps()
print(" complex irreducibles within the per-irrep bounds:", [L.label(r) for r in r2 if L.conj(r) != r])
s2 = scan(r2)
nf = [(ms, t) for ms, t in s2 if not L.family_k(ms)]
print(" sets:", len(s2), "; not family multiples:", len(nf))
cnt_even_fam = 0
for ms, t in sorted(nf, key=lambda x: (dimset(x[0]), x[0])):
    ev, od = even_part(ms), odd_part(ms)
    fam = L.family_k(ev) if ev else 0
    cnt_even_fam += 1 if fam else 0
    zt = [sum(k * L.indices(r)[j] for r, k in od) for j in range(3)]
    print(f"   dim {dimset(ms):3d}: {L.show(ms):52s} b = {tuple(str(x) for x in bvals(t))}  tau-even part family multiple: "
          f"{'k=' + str(fam) if fam else 'NO'};  Z2 mixed (sum_odd T): {tuple(str(x) for x in zt)}")
print(" non-family sets whose tau-even part is k x 16:", cnt_even_fam, "of", len(nf))
print(" non-family sets containing at least one full 16 or 16bar:",
      sum(1 for ms, t in nf if any(all(dict(ms).get(r, 0) >= 1 for r, _ in F) for F in (L.F16, L.F16C))))
print(" ... at least three:",
      sum(1 for ms, t in nf if any(all(dict(ms).get(r, 0) >= 3 for r, _ in F) for F in (L.F16, L.F16C))))

print("\n== E4 integrality of the indices of c = +1 irreducibles (Z2 mixed anomaly, Witten) ==")
bad = []
tested = 0
for d in L.su4_irreps(300):
    if L.quad(d) % 2:
        continue
    for m in range(1, 7):
        for n in range(1, 7):
            rep = (d, m, n)
            if not L.allowed(rep):
                continue
            tested += 1
            if any(x.denominator != 1 for x in L.indices(rep)):
                bad.append(rep)
print(f" c = +1 irreducibles tested (SU(4) dim <= 300, m, n <= 6): {tested}; with a non-integer index: {len(bad)}")
print(" smallest tau-odd candidates and indices (T_4,T_L,T_R); real = Majorana mass allowed:")
for rep in [((0, 0, 0), 1, 1), ((0, 1, 0), 1, 1), ((0, 0, 0), 2, 2), ((0, 0, 0), 3, 1), ((0, 0, 0), 1, 3),
            ((2, 0, 0), 1, 1), ((1, 0, 1), 1, 1), ((0, 1, 0), 2, 2), ((2, 0, 0), 1, 3)]:
    print(f"   {L.label(rep):12s} dim {L.dim(rep):3d}  T = {tuple(str(x) for x in L.indices(rep))}  real: {L.conj(rep) == rep}"
          f"  anomaly {L.anom(rep)}")

print("\n== E5 with X = (4b,1,2) and Phi = (1,2,2) counted: b shift (1/3, 1/3, 1) ==")
sh = (Fr(1, 3), Fr(1, 3), Fr(1))
s5 = scan(irreps(shift=sh), shift=sh)
nf5 = [(ms, t) for ms, t in s5 if not L.family_k(ms)]
print(" sets:", len(s5), "; family multiples:", len(s5) - len(nf5), "; not family multiples:", len(nf5))
print(" family multiples k:", sorted(set(L.family_k(ms) for ms, t in s5 if L.family_k(ms))))
for ms, t in sorted(nf5, key=lambda x: (dimset(x[0]), x[0]))[:6]:
    print(f"   dim {dimset(ms):3d}: {L.show(ms):52s} b = {tuple(str(x) for x in bvals(t, sh))}")

print("\n== E6 non-chiral (real) tau-odd additions to 3 x 16 + X + Phi: how many copies keep all b > 0 ==")
b0 = (Fr(31, 3), Fr(3), Fr(7, 3))
for rep in [((0, 0, 0), 1, 1), ((0, 1, 0), 1, 1), ((0, 0, 0), 2, 2), ((0, 0, 0), 1, 3), ((0, 0, 0), 3, 1), ((1, 0, 1), 1, 1)]:
    T = L.indices(rep)
    kmax = None
    for k in range(0, 200):
        if any(b0[i] - Fr(2, 3) * (k + 1) * T[i] <= 0 for i in range(3)):
            kmax = k
            break
    print(f"   {L.label(rep):10s}: up to {'any number' if kmax is None else kmax} Weyl copies")
print("DONE")
