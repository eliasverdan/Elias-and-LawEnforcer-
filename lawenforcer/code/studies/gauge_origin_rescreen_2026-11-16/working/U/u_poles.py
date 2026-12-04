# U1/U2 arithmetic for UNCOVERED.txt (16 Nov 2026). Own code; one-loop only; nothing imported from the record.
# Convention: d(1/alpha_i)/dt = -b_i/(2 pi), t = ln mu, so b > 0 is infrared-free and the one-loop pole
# (1/alpha -> 0) of a coupling with 1/alpha(M) at scale M sits at M * exp(2 pi (1/alpha(M)) / b).
# Weyl fermion: (2/3) T ; complex scalar: (1/3) T ; real scalar: (1/6) T ; gauge loop: -(11/3) C_A.
# T(4)=1/2, T(6)=1, T(10)=3, T(15)=4 of SU(4); T(2)=1/2, T(3)=2 of SU(2).
import itertools
import math

import numpy as np

PI2 = 2 * math.pi
mR = 4.518e13
g4, gL = 0.568090, 0.540755          # record's matching values at m_R (b1 scoping l.346-347)
a4 = 4 * math.pi / g4**2
aL = 4 * math.pi / gL**2
WIN = (1.52e15, 2.52e15)

# benchmark content above m_R: 3 x 16 Weyl, complex (10,1,3), (10bar,3,1), (1,2,2), (15,2,2)
b4_0 = -11 / 3 * 4 + 2 / 3 * (3 * 2) + 1 / 3 * (9 + 9 + 16)
bL_0 = -11 / 3 * 2 + 2 / 3 * (3 * 2) + 1 / 3 * (20 + 1 + 15)
print("=== S0 inputs")
print("1/alpha_4(m_R) = %.4f, 1/alpha_L(m_R) = %.4f ; g^2 = %.4f, %.4f" % (a4, aL, g4**2, gL**2))
print("benchmark b_4 = %.4f (= 2/3), b_L = b_R = %.4f (= 26/3); matter-only (bubble) %.3f, %.3f"
      % (b4_0, bL_0, b4_0 + 44 / 3, bL_0 + 22 / 3))
mu_meet = mR * math.exp(PI2 * (aL - a4) / (bL_0 - b4_0))
print("control: one-loop meeting scale = %.4e GeV (record: 1.0756e15), 1/alpha_U = %.2f (record 38.60)"
      % (mu_meet, a4 - b4_0 * math.log(mu_meet / mR) / PI2))
for nm, a, b in (("SU(4)", a4, b4_0), ("SU(2)", aL, bL_0)):
    t = PI2 * a / b
    print("benchmark content alone: %s one-loop pole %.1f e-folds above m_R = 10^%.1f GeV"
          % (nm, t, math.log10(mR) + t / math.log(10)))


def ainv(a, b0, M):
    return a - b0 * math.log(M / mR) / PI2


print("\n=== S1 required total b and extra Delta b for BOTH poles at Lambda (extra matter enters at M)")
print("  Lambda      M/m_R   ln(L/M)   b4_req   bL_req   Db4     DbL     Db4-DbL  b4/bL   bubble Db4, DbL")
rows = []
for Lam in (1.52e15, 2.0e15, 2.52e15):
    for Mr in (1.0, 2.0, 5.0, 10.0, 20.0, None, "edge"):
        if Mr is None:
            M = Lam / 2
        elif Mr == "edge":
            M = WIN[0] if Lam > WIN[0] else None
        else:
            M = Mr * mR
        if M is None or M >= Lam:
            continue
        L = math.log(Lam / M)
        r4 = PI2 * ainv(a4, b4_0, M) / L
        rL = PI2 * ainv(aL, bL_0, M) / L
        print("  %.2e  %6.2f  %7.3f  %7.2f  %7.2f  %7.2f %7.2f  %+6.2f   %.4f   %7.2f %7.2f"
              % (Lam, M / mR, L, r4, rL, r4 - b4_0, rL - bL_0, (r4 - b4_0) - (rL - bL_0), r4 / rL,
                 r4 - b4_0 - 44 / 3, rL - bL_0 - 22 / 3))
        rows.append((Lam, M, r4 - b4_0, rL - bL_0))

print("\n=== S2 units of extra matter (Delta b_4, Delta b_L = Delta b_R; parity-symmetric sets)")
units = {
    "vectorlike 16+16bar pair (4 Weyl sets of (4,2,1)/(4bar,1,2) type; 32 Weyl)": (8 / 3, 8 / 3),
    "complex scalar pair (10,1,3)+(10bar,3,1) (120 real)": (6.0, 20 / 3),
    "complex scalar (15,2,2) (120 real)": (16 / 3, 5.0),
    "complex scalar (1,2,2) (8 real)": (0.0, 1 / 3),
    "real scalar (15,1,1) (15 real)": (2 / 3, 0.0),
    "complex scalar (6,1,1) (12 real) [excluded by B2]": (1 / 3, 0.0),
    "Weyl pair (10,2,1)+(10bar,1,2) with conjugates (vectorlike; 80 Weyl)": (2 / 3 * 24, 2 / 3 * 10),
}
for k, (d4, dL) in units.items():
    print("  %-75s Db4 = %6.3f  DbL = %6.3f  diff %+6.3f" % (k, d4, dL, d4 - dL))
print("  counts needed, matter from m_R (range over the window 1.52e15 .. 2.52e15):")
for Lam in WIN:
    L = math.log(Lam / mR)
    D4 = PI2 * a4 / L - b4_0
    DL = PI2 * aL / L - bL_0
    print("   Lambda = %.2e: Db4 = %.2f, DbL = %.2f -> 16+16bar pairs: %.1f (SU4), %.1f (SU2); "
          "decuplet pairs: %.1f, %.1f; generic Weyl index sum T_4 = %.1f, T_L = %.1f"
          % (Lam, D4, DL, D4 / (8 / 3), DL / (8 / 3), D4 / 6, DL / (20 / 3), D4 * 1.5, DL * 1.5))

print("\n=== S3 matter with Delta b_4 = Delta b_L (complete 16+16bar pairs): where the two poles sit")
print("  If Db4 = DbL the difference 1/alpha_4 - 1/alpha_L runs as in the benchmark, so the poles can only")
print("  coincide at the benchmark meeting scale %.4e GeV, whatever N and M." % mu_meet)
print("   N pairs from M = m_R:  pole SU(4) [GeV]   pole SU(2) [GeV]   ratio")
for N in (10, 13, 20, 22, 23, 24, 25, 26, 27, 28, 30, 40):
    p4 = mR * math.exp(PI2 * a4 / (b4_0 + 8 / 3 * N))
    pL = mR * math.exp(PI2 * aL / (bL_0 + 8 / 3 * N))
    print("   %3d                   %.3e          %.3e          %.3f" % (N, p4, pL, p4 / pL))
# exact common pole: N from M
print("  common pole needs N (non-integer) pairs, as a function of the threshold M:")
for Mr in (1.0, 2.0, 5.0, 10.0, 15.0, 20.0):
    M = Mr * mR
    L = math.log(mu_meet / M)
    if L <= 0:
        continue
    N = (PI2 * ainv(a4, b4_0, M) / L - b4_0) / (8 / 3)
    print("   M = %5.1f m_R: N = %.1f pairs (%d Weyl fermions), common pole %.4e GeV = window edge / %.3f"
          % (Mr, N, round(N) * 32, mu_meet, WIN[0] / mu_meet))

print("\n=== S4 small menu scan: integer contents from M = m_R with both poles inside the window and within 5 %")
menu = [("pairs 16+16bar", 8 / 3, 8 / 3, range(0, 31)),
        ("extra (15,2,2) complex", 16 / 3, 5.0, range(0, 6)),
        ("extra decuplet pairs", 6.0, 20 / 3, range(0, 13)),
        ("real (15,1,1)", 2 / 3, 0.0, range(0, 5))]
tot = hits = 0
shown = 0
for combo in itertools.product(*[m[3] for m in menu]):
    tot += 1
    d4 = sum(n * m[1] for n, m in zip(combo, menu))
    dL = sum(n * m[2] for n, m in zip(combo, menu))
    p4 = mR * math.exp(PI2 * a4 / (b4_0 + d4))
    pL = mR * math.exp(PI2 * aL / (bL_0 + dL))
    if WIN[0] <= p4 <= WIN[1] and WIN[0] <= pL <= WIN[1] and abs(math.log(p4 / pL)) < math.log(1.05):
        hits += 1
        if shown < 12 and (combo[2] == 0):
            shown += 1
            print("   pairs %2d, Sigma %d, decuplet pairs %2d, real 15: %d -> poles %.3e, %.3e"
                  % (combo[0], combo[1], combo[2], combo[3], p4, pL))
print("  %d of %d menu points pass (look-elsewhere: the menu was written to contain solutions)" % (hits, tot))
only_f = [N for N in range(0, 200)
          if WIN[0] <= mR * math.exp(PI2 * a4 / (b4_0 + 8 / 3 * N)) <= WIN[1]
          and WIN[0] <= mR * math.exp(PI2 * aL / (bL_0 + 8 / 3 * N)) <= WIN[1]]
print("  fermion pairs only, both poles in the window (no 5 %% condition): N =", only_f)
for N in only_f:
    p4 = mR * math.exp(PI2 * a4 / (b4_0 + 8 / 3 * N))
    pL = mR * math.exp(PI2 * aL / (bL_0 + 8 / 3 * N))
    print("    N = %d: poles %.3e (SU4), %.3e (SU2), ratio %.3f" % (N, p4, pL, p4 / pL))

print("\n=== S5 what the same running does to the gauge terms in the scalar flow (matter from m_R, Lambda = 1.52e15)")
L = math.log(WIN[0] / mR)
b4r = PI2 * a4 / L
bLr = PI2 * aL / L
print("  required b_4 = %.2f, b_L = %.2f" % (b4r, bLr))
I0_4 = None
for nm, a, b0, br in (("SU(4)", a4, b4_0, b4r), ("SU(2)", aL, bL_0, bLr)):
    g2 = 4 * math.pi / a
    # benchmark: integral of g^4 dt from m_R to Lambda with b0
    ts = np.linspace(0, L, 20001)
    g2_bench = 4 * math.pi / (a - b0 * ts / PI2)
    I_bench = np.trapz(g2_bench**2, ts)
    J_bench = np.trapz(g2_bench, ts)
    print("  %s benchmark: int g^4 dt = %.4f, int g^2 dt = %.4f over %.3f e-folds; g^2(Lambda_b) = %.4f"
          % (nm, I_bench, J_bench, L, g2_bench[-1]))
    for g2top in (1.0, 2.0, 4 * math.pi):
        # with b = br: 1/g^2 = (br/8pi^2)(L - t); int g^4 dt = (8pi^2/br)(g2top - g2(m_R)); int g^2 = (8pi^2/br) ln
        I = 8 * math.pi**2 / br * (g2top - g2)
        J = 8 * math.pi**2 / br * math.log(g2top / g2)
        tcut = L - 8 * math.pi**2 / (br * g2top)
        print("     induced (pole at Lambda_b), up to g^2 = %5.2f (reached %.3f e-fold below the pole): "
              "int g^4 dt = %6.3f (x %.1f), int g^2 dt = %.3f (x %.2f)"
              % (g2top, L - tcut, I, I / I_bench, J, J / J_bench))

print("\n=== S6 U2: one sector. Pole of the induced Pati-Salam couplings above the constituents' threshold M_c")
print("  ratio pole/M_c = exp(2 pi (1/alpha(M_c)) / b), b = benchmark + constituents (one loop)")
for Mc in WIN:
    A4 = ainv(a4, b4_0, Mc)
    AL = ainv(aL, bL_0, Mc)
    print("  M_c = %.2e: 1/alpha_4 = %.3f, 1/alpha_L = %.3f (ratio %.4f)" % (Mc, A4, AL, A4 / AL))
    for r in (1.1, 1.25, 2.52 / 1.52, 2.0, 2.6):
        print("     pole within a factor %.3f of M_c needs b_4 >= %.0f, b_L >= %.0f  (Weyl index sum T_4 >= %.0f)"
              % (r, PI2 * A4 / math.log(r), PI2 * AL / math.log(r), 1.5 * PI2 * A4 / math.log(r)))
sets = [
    ("record's fermion-loop sector (BSS A2: index 792 / 824; referee b = 530, 559)", 530.0, 559.0),
    ("own count of the same: 2/3 x 792 + 2/3, 2/3 x 824 + 26/3", 2 / 3 * 792 + b4_0, 2 / 3 * 824 + bL_0),
]
for N in (6, 12, 24, 60):
    sets.append(("sextet-free set a=(10,1,2;N), b'=(1,2,1;N) + conjugate-parity partners, SU(N) N=%d" % N,
                 b4_0 + 8.0 * N, bL_0 + 11 / 3 * N))
for N in (5, 16, 100, 360):
    sets.append(("one 16-type species in the vector of SO(N), N=%d (composites Sym^2(16), with sextets)" % N,
                 b4_0 + 4 / 3 * N, bL_0 + 4 / 3 * N))
Mc = WIN[0]
A4 = ainv(a4, b4_0, Mc)
AL = ainv(aL, bL_0, Mc)
for nm, B4, BL in sets:
    r4 = math.exp(min(PI2 * A4 / B4, 700))
    rL = math.exp(min(PI2 * AL / BL, 700))
    print("  %-88s b = %7.1f, %7.1f : pole/M_c = %.4g (SU4), %.4g (SU2); SU4/SU2 = %.3g"
          % (nm, B4, BL, r4, rL, r4 / rL))
print("  sextet-free set: Db4/DbL = %.3f ; needed for a common pole from M_c in the window: %.4f .. %.4f"
      % (8 / (11 / 3), ainv(a4, b4_0, WIN[0]) / ainv(aL, bL_0, WIN[0]),
         ainv(a4, b4_0, WIN[1]) / ainv(aL, bL_0, WIN[1])))

print("\n=== S7 U2: meson menu of the sextet-free set (dimension bookkeeping, complex dimensions)")
# N of SU(N): a = (10,1,2), b' = (1,2,1).  Nbar: a' = (10bar,2,1), b = (1,1,2).
menu7 = [("a b   = (10,1,3) + (10,1,1)", 30 + 10), ("b' a' = (10bar,3,1) + (10bar,1,1)", 30 + 10),
         ("b' b  = (1,2,2)", 4), ("a a'  = (1,2,2) + (15,2,2) + (84,2,2)", 4 + 60 + 336)]
tot7 = 0
for nm, d in menu7:
    tot7 += d
    print("   %-45s %4d" % (nm, d))
print("   total %d = 22 x 22 = %d ; wanted (B2 + Sigma) 124 ; extra: 2 x (10,1,1), a second (1,2,2), (84,2,2) = %d"
      % (tot7, 22 * 22, tot7 - 124))
print("   SU(2) doublet counts per factor: 10 N + N = 11 N (Witten: N even). SU(N) anomaly: 22 N vs 22 Nbar.")
print("   hypercolour one-loop: (11/3) N - (2/3) 22 > 0 for N >= 5 (22 Dirac flavours)")

print("\n=== S8 [L, from memory, unchecked] leading-1/N_f variable A = (Weyl index sum / 2) * alpha / pi")
print("  (non-abelian large-N_f beta function: singular at A = 3; the one-loop pole is not controlled beyond it)")
for nm, S4, SL, M in (("U1: 25 pairs + benchmark fermions, at m_R", 25 * 4 * 2 + 6, 25 * 4 * 2 + 6, mR),
                      ("U2: record's sector (792 / 824) + benchmark fermions, at M_c = 1.52e15", 798, 830, WIN[0])):
    A4 = S4 / 2 / ainv(a4, b4_0, M) / math.pi
    AL = SL / 2 / ainv(aL, bL_0, M) / math.pi
    print("  %-72s A_4 = %.2f, A_L = %.2f ; A = 3 at alpha_4 = %.4f (g^2 = %.2f)"
          % (nm, A4, AL, 3 * math.pi / (S4 / 2), 4 * math.pi * 3 * math.pi / (S4 / 2)))
b = PI2 * a4 / math.log(WIN[0] / mR)
print("  U1: g_4^2 = 1.15 (A_4 = 3) is reached %.2f e-fold below the one-loop pole (b_4 = %.1f)" % (8 * math.pi**2 / (b * 1.15), b))
