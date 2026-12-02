"""s2c_landau.py - Test SEL / S2, the Landau-pole form and the record's own model (20 Nov 2026).
Run: py -3.11 s2c_landau.py DMAX > out_s2c_DMAX.txt

One loop only (two-loop terms are not included). 1/alpha_a(mu) = 1/alpha_a(m_R) + (b_a/2 pi) ln(mu/m_R).
A set SURVIVES to Lambda iff for every factor b_a >= 0 or ln(Lambda/m_R) < 2 pi / (|b_a| alpha_a(m_R)).
So the largest ratio a set survives is  (Lambda/m_R)_max = exp( min_a 2 pi alpha_a^-1 / |b_a| )  over factors with
b_a < 0, and "no pole below Lambda" <=> b_a > -2 pi alpha_a^-1 / ln(Lambda/m_R) for all a.

BENCHMARKS (declared before the run)
  B40  1/alpha = 40 for all three factors at m_R.     B45  1/alpha = 45 for all three.
  REC  the record's three-family values at m_R = 4.518e13 GeV: 1/alpha_4 = 38.94, 1/alpha_L = 1/alpha_R = 42.97
       (family_number_scan_2026-11-11/REPORT.txt:117).
  The same couplings are used for every rival: a rival has other fermions below m_R as well, so its true couplings
  at m_R would differ; this is a transparent benchmark, not a model of each rival.
  Ratios Lambda/m_R: 33.2 (the record's Lambda_b = 1.5e15 GeV), 1e2, 1e4, 5.4e4 (reduced Planck mass 2.435e18 GeV),
  2.7e5 (Planck mass 1.22e19 GeV), 1e5, 1e6.
  Two contents: FERMIONS ONLY; and fermions + the record's scalars (Delta_R, Delta_L, Phi, Sigma; shifts b_4 by
  -34/3 and b_L, b_R by -12).

EXPECTED (written before the first run)
  L1  Fermions only: every dimension-32 rival survives all listed ratios by a wide margin. The worst is
      (4,4,1) + (4b,1,4): b_L = b_R = 22/3 - 40/3 = -6, pole at exp(2 pi 40/6) = e^41.9 ~ 1.6e18 times m_R.
      So the Landau-pole form removes NO dimension-32 rival, with or without the record's scalars (with them
      b_L = -18: e^14.0 ~ 1.2e6, marginal at 1e6).
  L2  Survival to 1e6 needs b > -18.2 (B40), i.e. sum T < 38.3 for SU(2), sum T_4 < 49.3: thousands of rivals up
      to dimension 128 survive; the filter bites only on high isospin or large SU(4) irreducibles.
  L3  Record, N = 3, benchmark scalars: b = (-2/3, -26/3, -26/3); SU(2) pole at 1.5e27 GeV (the record's Table 1),
      SU(4) pole far beyond; no pole below the Planck mass. Record survives the Landau-pole form at its cutoff and
      at the Planck ratio; it fails asymptotic freedom on all three factors.
"""
import sys, time, pathlib, math
from fractions import Fraction as Fr
from collections import Counter
import s2_lib as S

DMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 128
t0 = time.time()
nsa = pathlib.Path(__file__).resolve().parents[3] / "stage1_nonspin_anomaly_2026-11-20" / "working" / "n3_rivals"
sys.path.insert(0, str(nsa))
import nsa_lib as L

MR = 4.518e13
RATIOS = [("Lambda_b", 1.5e15 / MR), ("1e2", 1e2), ("1e4", 1e4), ("M_Pl red.", 2.435e18 / MR), ("1e5", 1e5),
          ("M_Pl", 1.22e19 / MR), ("1e6", 1e6)]
BENCH = {"B40": (40.0, 40.0, 40.0), "B45": (45.0, 45.0, 45.0), "REC": (38.94, 42.97, 42.97)}
R = lambda d, m, n: (d, m, n)
REC_SC = [(R((2, 0, 0), 1, 3), 1), (R((2, 0, 0), 3, 1), 1), (R((0, 0, 0), 2, 2), 1), (R((1, 0, 1), 2, 2), 1)]
b0 = S.beta()
bsc = S.beta(cscalars=REC_SC)
SHIFT = tuple(x - y for x, y in zip(bsc, b0))
print(f"scalar shift of (b_4, b_L, b_R) from the record's content: ({SHIFT[0]}, {SHIFT[1]}, {SHIFT[2]})")
print("ratios: " + ", ".join(f"{n} = {r:.3g} (ln {math.log(r):.2f})" for n, r in RATIOS))
for bn, ai in BENCH.items():
    print(f"   {bn}: survival to ratio r needs b_a > -2 pi/(alpha_a ln r): "
          + "; ".join(f"{n}: " + "/".join(f"{-2 * math.pi * a / math.log(r):.2f}" for a in ai) for n, r in RATIOS))

irrB = [r for r in L.all_irreps(DMAX) if L.c_sign(r) == -1]
sets = [(m, d) for m, d, _ in L.search(irrB, DMAX)]
rows = [(m, d, S.beta(m), S.family_k(m)) for m, d in sets]
cnt = Counter(d for _, d in sets)
print(f"\nsets of total dimension <= {DMAX}: {len(sets)}   [{time.time() - t0:.1f} s]")


def lnmax(b, ai):
    return min(S.pole_ratio_ln(b, ai))


for content, sh in (("FERMIONS ONLY", (0, 0, 0)), ("FERMIONS + THE RECORD'S SCALARS", SHIFT)):
    print(f"\n=== {content} ===")
    for bn, ai in BENCH.items():
        print(f"  benchmark {bn}: survivors per dimension (all sets / non-family sets surviving), by ratio")
        print("    dim   total  nonfam | " + " | ".join(f"{n:>13s}" for n, _ in RATIOS))
        lm = [(d, k, lnmax(tuple(x + y for x, y in zip(b, sh)), ai)) for m, d, b, k in rows]
        for dd in sorted(cnt):
            here = [x for x in lm if x[0] == dd]
            cells = []
            for n, r in RATIOS:
                lr = math.log(r)
                cells.append(f"{sum(1 for x in here if x[2] > lr):6d}/{sum(1 for x in here if x[2] > lr and not x[1]):6d}")
            print(f"   {dd:4d}  {len(here):6d}  {sum(1 for x in here if not x[1]):6d} | " + " | ".join(cells))
        tot = []
        for n, r in RATIOS:
            lr = math.log(r)
            tot.append(f"{sum(1 for x in lm if x[2] > lr):6d}/{sum(1 for x in lm if x[2] > lr and not x[1]):6d}")
        print(f"    all  {len(lm):6d}  {sum(1 for x in lm if not x[1]):6d} | " + " | ".join(tot))
        fams = sorted({(k, x) for d, k, x in lm if k})
        print("    multiples of the 16: k: (Lambda/m_R)_max = "
              + ", ".join(f"{k}: " + ("none" if x == math.inf else f"{math.exp(x):.2e}" if x < 700 else "inf") for k, x in fams))
    ai = BENCH["B40"]
    print("  the dimension-32 sets (B40): b, the largest ratio survived, the pole in GeV for m_R = 4.518e13")
    for m, d, b, k in sorted((r for r in rows if r[1] == 32), key=lambda r: S.show(r[0])):
        bb = tuple(x + y for x, y in zip(b, sh))
        x = lnmax(bb, ai)
        print(f"     {S.show(m):38s} b = ({str(bb[0]):6s}, {str(bb[1]):6s}, {str(bb[2]):6s})  "
              + ("no pole" if x == math.inf else f"ratio_max = {math.exp(x):.3e}  pole {MR * math.exp(x):.2e} GeV")
              + ("   [2 x 16]" if k else ""))
    print("  smallest sets removed at each ratio (B40): dimension, number removed there, an example")
    for n, r in RATIOS:
        lr = math.log(r)
        dead = [(d, m, b) for m, d, b, k in rows if lnmax(tuple(x + y for x, y in zip(b, sh)), ai) <= lr]
        if not dead:
            print(f"     {n:>10s}: none removed up to dimension {DMAX}")
            continue
        dmin = min(x[0] for x in dead)
        ex = sorted((x for x in dead if x[0] == dmin), key=lambda x: S.show(x[1]))
        bb = tuple(x + y for x, y in zip(ex[0][2], sh))
        print(f"     {n:>10s}: dim {dmin}, {len(ex)} sets, e.g. {S.show(ex[0][1])}  b = ({bb[0]}, {bb[1]}, {bb[2]})")

print("\n=== THE RECORD'S OWN MODEL ===")
f4, f4b = (1, 0, 0), (0, 0, 1)
famN = lambda N: [(R(f4, 2, 1), N), (R(f4b, 1, 2), N)]
contents = {
    "benchmark: Delta_R + Delta_L + Phi + Sigma(15,2,2)  [248 real]": REC_SC,
    "W1 / B2: Delta_R + Delta_L + Phi  [128 real]": REC_SC[:3],
    "spectral reading: Phi + Delta_R + sextet (6,1,1)  [80 real]": [REC_SC[0], REC_SC[2], (R((0, 1, 0), 1, 1), 1)],
    "minimal: Phi + Delta_R  [68 real]": [REC_SC[0], REC_SC[2]],
    "no scalars": [],
}
ai = BENCH["REC"]
print("  N = 3, couplings REC (38.94, 42.97, 42.97) at m_R = 4.518e13 GeV: b, free factors, one-loop poles (GeV)")
for name, sc in contents.items():
    b = S.beta(famN(3), cscalars=sc)
    pl = S.pole_ratio_ln(b, ai)
    free = [n for n, x in zip(("4", "L", "R"), b) if x > 0]
    print(f"   {name}\n      b = ({b[0]}, {b[1]}, {b[2]})  free: {free if free else 'none'}  poles: "
          + ", ".join("none" if x == math.inf else (f"{MR * math.exp(x):.2e}" if x < 600 else f"1e{(math.log10(MR) + x / math.log(10)):.0f}") for x in pl))
    Nmax = []
    for i in range(3):
        N = 0
        while S.beta(famN(N), cscalars=sc)[i] > 0:
            N += 1
        Nmax.append(N - 1)
    print(f"      largest family number with b > 0: SU(4) {Nmax[0]}, SU(2)_L {Nmax[1]}, SU(2)_R {Nmax[2]}   (-1 = none)")
print("  benchmark content, N = 1..10, 1/alpha at m_R as in the record's Table 1 (FNS REPORT.txt:115-124)")
T1 = {1: (50.37, 54.40), 2: (44.65, 48.69), 3: (38.94, 42.97), 4: (33.22, 37.26), 5: (27.51, 31.55), 6: (21.79, 25.83),
      7: (16.08, 20.12), 8: (10.37, 14.40), 9: (4.65, 8.69)}
print("    N   b_4      b_L      SU(4) pole   SU(2) pole   (record: SU(2) pole)   below Lambda_b / M_Pl red. / M_Pl ?")
recpole = {1: "2.5e38", 2: "5.9e31", 3: "1.5e27", 4: "6.6e23", 5: "1.8e21", 6: "1.7e19", 7: "3.8e17", 8: "1.65e16", 9: "1.19e15"}
for N, (a4, aL) in T1.items():
    b = S.beta(famN(N), cscalars=REC_SC)
    pl = S.pole_ratio_ln(b, (a4, aL, aL))
    p4 = math.inf if pl[0] == math.inf else MR * math.exp(pl[0]) if pl[0] < 600 else math.inf
    p2 = MR * math.exp(pl[1])
    pm = min(p4, p2)
    print(f"   {N:2d}  {float(b[0]):+7.3f}  {float(b[1]):+8.3f}   {('none' if b[0] >= 0 else f'{p4:.2e}'):>10s}   {p2:10.2e}   {recpole[N]:>10s}"
          f"           {'yes' if pm < 1.5e15 else 'no'} / {'yes' if pm < 2.435e18 else 'no'} / {'yes' if pm < 1.22e19 else 'no'}")
print(f"\n[total {time.time() - t0:.1f} s]")
