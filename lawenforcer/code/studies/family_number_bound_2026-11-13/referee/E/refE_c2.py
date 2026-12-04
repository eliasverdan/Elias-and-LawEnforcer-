# Referee E, check of REPORT_EX s.2.3 (C2 algebra). Own code; nothing imported from ex/.
# PART 1: family-universal abelian elements in <zeta> x centre, zeta = exp(2 pi i X/4N). Integers mod M = 16N... (lcm).
# PART 2: a family-NON-universal abelian element at N = 4 (explicit matrices), which EX did not consider.
import itertools, cmath, math
import numpy as np

# fields: psiL (4,2,1) X=+1; psic (4bar,1,2) X=-1; DR (10,1,3) X=+2; DL (10,3,1) X=+2; Phi (1,2,2) 0; Sig (15,2,2) 0
Xc = [1, -1, 2, 2, 0, 0]
quad = [1, -1, 2, 2, 0, 0]      # SU(4) quadrality
hL = [1, 0, 0, 0, 1, 1]         # half-integer SU(2)_L isospin
hR = [0, 1, 0, 0, 1, 1]

def run_part1(Nmax=24):
    print("PART 1. X-type elements times the centre, N = 1..%d" % Nmax)
    print(" N | protecting | least order | product element (order) | all protecting meet G_PS?")
    for N in range(1, Nmax + 1):
        M = 8 * N                                   # phases in units of 1/M of a turn (4N and 4 and 2 divide M)
        def el(a, k, eL, eR):
            return tuple((a * x * (M // (4 * N)) + k * q * (M // 4) + eL * l * (M // 2) + eR * r * (M // 2)) % M
                         for x, q, l, r in zip(Xc, quad, hL, hR))
        centre = {el(0, k, eL, eR) for k in range(4) for eL in (0, 1) for eR in (0, 1)}
        one = el(0, 0, 0, 0)
        best, prod, nprot, allmeet = None, set(), 0, True
        for a in range(4 * N):
            # protecting: non-trivial phase on X = 4 and on X = 8 gauge-invariant operators
            if (4 * a) % (4 * N) == 0 or (8 * a) % (4 * N) == 0:
                continue
            nprot += 1
            for c in centre:
                h = tuple((u + v) % M for u, v in zip(el(a, 0, 0, 0), c))
                p, n, meets = h, 1, False
                while p != one:
                    if p in centre:
                        meets = True
                    p = tuple((u + v) % M for u, v in zip(p, h)); n += 1
                best = n if best is None else min(best, n)
                if not meets:
                    prod.add(n); allmeet = False
        odd = N
        while odd % 2 == 0:
            odd //= 2
        rule = (odd > 1)
        ok = (bool(prod) == rule) if nprot else True
        print("%2d | %3d of %3d | %5s | %-22s | %-5s | rule 'odd prime factor' %s"
              % (N, nprot, 4 * N, best, sorted(prod) if prod else "none", allmeet if nprot else "-",
                 "OK" if ok else "FAILS"))

def run_part2():
    print()
    print("PART 2. N = 4, a family-non-universal abelian element g of order 8")
    w = cmath.exp(2j * math.pi / 8)
    U = np.diag([1, 1, w.conjugate(), w.conjugate()])       # on psi^c (4bar,1,2), family space
    UL = U.conj()                                            # on psi_L (4,2,1)
    chiR = w; chiL = w                                       # phases of Delta_R, Delta_L ; Phi, Sigma neutral
    rng = np.random.default_rng(7)
    m = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    Z = np.zeros((2, 2))
    f = np.block([[Z, m], [m.T, Z]])                         # Majorana matrix, symmetric, off-diagonal blocks
    fL = np.block([[Z, m.conj()], [m.conj().T, Z]])          # any symmetric off-diagonal matrix will do
    Y = np.block([[rng.normal(size=(2, 2)), Z], [Z, rng.normal(size=(2, 2))]]) + 0j   # Dirac Yukawa, block diagonal
    print(" det f, det fL, det Y non-zero:", abs(np.linalg.det(f)) > 1e-6, abs(np.linalg.det(fL)) > 1e-6,
          abs(np.linalg.det(Y)) > 1e-6)
    print(" Majorana R  |chi U^T f U - f|        =", np.abs(chiR * U.T @ f @ U - f).max())
    print(" Majorana L  |conj(chi_L) UL^T fL UL - fL| =", np.abs(np.conj(chiL) * UL.T @ fL @ UL - fL).max())
    print(" Dirac       |UL^T Y U - Y|            =", np.abs(UL.T @ Y @ U - Y).max())
    dU, dL = np.linalg.det(U), np.linalg.det(UL)
    print(" SU(2)_R: det(U)^4  =", np.round(dU ** 4, 12), "  SU(2)_L: det(UL)^4 =", np.round(dL ** 4, 12),
          "  SU(4): det(UL)^2 det(U)^2 =", np.round(dL ** 2 * dU ** 2, 12))
    print(" phases: R^4", np.round(chiR ** 4, 12), " L^4", np.round(chiL ** 4, 12), " R^2L^2",
          np.round(chiR ** 2 * chiL ** 2, 12), " X=4 (RR.., LL.., RL..)", np.round(chiR ** 2, 12),
          np.round(chiL ** 2, 12), np.round(chiR * chiL, 12))
    # does a non-trivial power of g lie in G_PS? A central element acts on family space by a scalar on psi^c and on
    # psi_L, and by z^k: (i^k on 4, (-i)^k on 4bar, (-1)^k on the 10s) times signs eL, eR.
    print(" k | g^k on psi^c scalar? | g^k trivial?")
    meets = False
    for k in range(1, 8):
        Uk = np.linalg.matrix_power(U, k)
        scalar = np.abs(Uk - Uk[0, 0] * np.eye(4)).max() < 1e-12
        trivial = scalar and abs(Uk[0, 0] - 1) < 1e-12 and abs(chiR ** k - 1) < 1e-12
        print(" %d | %-5s | %-5s" % (k, scalar, trivial))
        if scalar and not trivial:
            meets = True
    print(" order of g: 8 (U^8 = 1:", np.abs(np.linalg.matrix_power(U, 8) - np.eye(4)).max() < 1e-12,
          ", chi^8 = 1:", abs(chiR ** 8 - 1) < 1e-12, ")")
    print(" a non-trivial power of g lies in G_PS:", meets)
    print(" => at N = 4, G_PS x Z_8 IS a product for this family-non-universal element (textured f, fL, Y).")

run_part1()
run_part2()
