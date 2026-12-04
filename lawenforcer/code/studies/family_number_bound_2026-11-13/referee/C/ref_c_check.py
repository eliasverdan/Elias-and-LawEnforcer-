# Referee C, own checks (13 Nov 2026). Independent of mg_check.py and of the record code. Exact arithmetic for groups.
from fractions import Fraction as Fr
from math import pi, log, sqrt, gcd

print("=== 1. GP table (REPORT_GP_LIT s.2.2): log10 of the suppression factors, recomputed")
Mbar = 2.4e18
MPl = sqrt(8 * pi) * Mbar
ln10 = log(10.0)
print(f"M_Pl = sqrt(8 pi) Mbar = {MPl:.4e}")
for Lam in (1.5e15, 1e16, 1e17):
    x = (Mbar / Lam) ** 2
    y = (MPl / Lam) ** 2
    c4 = sqrt(3 * pi) / 8
    row = {
        "x": x,
        "F2 -x": -x / ln10,
        "F1 -32pi^2 x": -32 * pi ** 2 * x / ln10,
        "F3 -1.34 MPl^2/L^2": -1.34 * y / ln10,
        "F3 -pi MPl^2/L^2": -pi * y / ln10,
        "F4 -0.3838 MPl/f": -c4 * MPl / Lam / ln10,
        "F4 with (1-2/pi)": -c4 * (1 - 2 / pi) * MPl / Lam / ln10,
    }
    print(f"Lambda = {Lam:.1e}: " + "; ".join(f"{k} = {v:.3e}" for k, v in row.items()))
for ainv in (25, 40):
    print(f"exp(-2 pi/alpha), 1/alpha = {ainv}: log10 = {-2 * pi * ainv / ln10:.1f}")
print("check 4 pi/(G_N L^2) with G_N = 1/(8 pi Mbar^2): 4 pi * 8 pi = 32 pi^2 =", 32 * pi ** 2)

print()
print("=== 2. Standard Model finite spectral triple, N families (CCM conventions)")
# One family, particle states with multiplicity; charges of Ad(u), u = (lam, 1, mu 1_3), lam = e^{i th}, mu = e^{i ph}.
# Ad(u) = (left action of u) x (right action = conj of the action of u on the antiparticle).
# left action: lam on up-type singlets, conj(lam) on down-type singlets, 1 on doublets.
# antiparticle action: lam on antileptons, mu on antiquarks  -> right action conj(lam), conj(mu).
SM = [  # name, left th-charge, lepton?, Y, B, doublet?, states (weak x colour)
    ("nu_R", +1, True, Fr(0), Fr(0), False, 1),
    ("e_R", -1, True, Fr(-2), Fr(0), False, 1),
    ("L", 0, True, Fr(-1), Fr(0), True, 2),
    ("u_R", +1, False, Fr(4, 3), Fr(1, 3), False, 3),
    ("d_R", -1, False, Fr(-2, 3), Fr(1, 3), False, 3),
    ("Q", 0, False, Fr(1, 3), Fr(1, 3), True, 6),
]
ok = True
det_th = det_ph = 0  # exponents of lam and mu in det pi(u) on one family (particles + antiparticles)
for name, lt, lep, Y, B, dbl, n in SM:
    cth = lt + (-1 if lep else 0)
    cph = 0 if lep else -1
    # claim: cth th + cph ph = th Y - (th + 3 ph) B
    ok &= (Fr(cth) == Y - B) and (Fr(cph) == -3 * B)
    # det of pi(u): particles contribute lam^{lt} per state (sums to zero over a quaternion doublet pair),
    # antiparticles contribute lam (antileptons) or mu (antiquarks) per state
    det_th += lt * n + (n if lep else 0)
    det_ph += (0 if lep else n)
print("Ad(u) = exp(i th Y) exp(-i (th + 3 ph) B) on all multiplets:", ok)
print("det pi(u), one family: lam^%d mu^%d  (expect lam^4 mu^12 = (lam det m)^4)" % (det_th, det_ph))
# anomaly: SU(2)_L 't Hooft vertex, one zero mode per doublet (colour counts)
tH_B = sum(B * (n // 2) for (_, _, _, _, B, dbl, n) in SM if dbl)
tH_Y = sum(Y * (n // 2) for (_, _, _, Y, _, dbl, n) in SM if dbl)
print("per family: sum of B over SU(2) doublets =", tH_B, "; sum of Y =", tH_Y)
# SU(3)^2 x B: left-handed count, quarks only: Q (2 doublet components) minus u_R, d_R
print("SU(3)^2-B coefficient per family (Q counted left, u_R d_R right):", 2 * Fr(1, 3) - Fr(1, 3) - Fr(1, 3))
for N in range(1, 7):
    # a := th + 3 ph.  unimodular: 4N a in 2 pi Z -> a = 2 pi k/(4N).  identity component: a = 0.
    comp = 4 * N
    exact = [k for k in range(comp) if (k * N) % comp == 0]           # exp(-i a N) = 1
    # anomaly-free subgroup of the WHOLE U(1)_B (no unimodularity): a N in 2 pi Z -> a = 2 pi j / N
    # is every such a unimodular? 4N * (2 pi j/N) = 8 pi j: yes
    all_in = all((4 * N * Fr(j, N)).denominator == 1 for j in range(N))
    print(f"  N={N}: pi_0(SU(A_F)) = mu_{comp}; instanton-exact classes k = {exact} (order {len(exact)});"
          f" anomaly-free part of U(1)_B already unimodular: {all_in}")

print()
print("=== 3. Pati-Salam triple, N families: u = (1,1,zeta 1_4), zeta = e^{-ib}; Ad(u) = exp(i b X)")
for N in range(1, 7):
    uni = 16 * N       # det pi(u) = zeta^{16N}
    # elements b = 2 pi k/uni
    exact = [k for k in range(uni) if (4 * N * k) % uni == 0]     # SU(2)_L,R vertices carry X = +-4N
    centre = [k for k in range(uni) if (4 * k) % uni == 0]        # exp(2 pi i X/4) = SU(4) centre element
    assert set(centre) <= set(exact)
    comp_order = uni // len(centre)
    af_order = len(exact) // len(centre)
    # is the quotient Z_{4N}/Z_4 realised by a SUBGROUP of Z_{4N} meeting the centre trivially?
    splits = gcd(4, N) == 1
    # is exp(2 pi i X/N) (the 'adopted' form at N = 3) a generator of the quotient?  b = 2 pi/N -> k = 16
    k_adopt = 16
    in_exact = k_adopt in exact
    # its class generates Z_{4N}/Z_4 iff the subgroup <16> together with <4N> (centre, step 4N) is all of <4> (exact, step 4)
    gen = gcd(gcd(k_adopt, 4 * N), uni) == 4
    print(f"  N={N}: mu_{uni} > exact Z_{len(exact)} > centre Z_{len(centre)}; pi_0 = mu_{comp_order};"
          f" anomaly-free classes Z_{af_order}; quotient lifts to a subgroup: {splits};"
          f" <exp(2 pi i X/N)> exact: {in_exact}, generates the classes: {gen}")
print("which X does the exact Z_{4N} allow: X = 0 mod 4N.  X = 4: N = 1 only; X = 8: N = 1, 2.")
for N in range(1, 5):
    print(f"  N={N}: allowed among (4, 8):", [X for X in (4, 8) if X % (4 * N) == 0])

print()
print("=== 4. Does the determinant do any work? Compare 'anomaly-free part of SU(A_F)' with")
print("    'largest instanton-exact subgroup of U(1)_X', and with determinants on other spaces (PS).")
for N in range(1, 5):
    for label, p in (("full H_F (16N)", 16 * N), ("one family (16)", 16), ("one irreducible block (4)", 4),
                     ("one chirality, all families (8N)", 8 * N)):
        exact_in_uni = [k for k in range(4 * N) if (Fr(k, 4 * N) * p).denominator == 1]   # b = 2 pi k/4N unimodular?
        print(f"  N={N}, det on {label}: unimodular mu_{p}; exact Z_{4*N} inside it: order {len(exact_in_uni)}"
              f" -> anomaly-free classes mod centre: Z_{len(exact_in_uni) // gcd(len(exact_in_uni), 4) if len(exact_in_uni) % 4 == 0 else 'n/a'}")
