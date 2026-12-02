"""Controls C0-C3 for the type 0' Pati-Salam kill test (NOTE.md in this folder, section 1; 12 Oct 2026).

C0  BKL's three-generation left-right model (hep-th/0202024, section 5; b = 1/2 on all tori): all tadpoles vanish,
    the chiral spectrum is their Table 3 (multiplicities and U(1) charges), and BKL eq. (28) vanishes for every stack.
C1  At BKL's U_2 = (0.086, 1.045, 0.486) the E0 formula of t0p_common reproduces their Table 4 to +-0.01.
C2  The closed-string windows (NOTE.md P5) evaluated at BKL's point (reported).
C3  Exactness checks of the helpers: canonical() idempotent; the vectorised I_xy' equals the exact one on random pairs;
    every per-torus intersection factor is an integer for random cycles on every lattice class.
"""
import random
import sys

import numpy as np

import t0p_common as T

sys.stdout.reconfigure(newline="\n")

BKL = [
    (3, ((2, 0), (1, -1), (4, 2))),
    (2, ((1, 1), (1, 3), (1, 1))),
    (2, ((1, -1), (1, 3), (1, 1))),
    (1, ((2, 0), (1, 7), (1, -1))),
    (1, ((2, 0), (1, -1), (1, -7))),
]
BKL_B2 = (1, 1, 1)
BKL_U = (0.086, 1.045, 0.486)
TABLE3 = {("bif", 0, 1): 3, ("bif", 0, 2): -3, ("bif", 1, 4): -3, ("bif", 2, 4): 3, ("A", 1, 1): 3, ("A", 2, 2): -3}
TABLE4 = {(0, 1): 0.05, (0, 2): 0.05, (1, 3): 0.02, (2, 3): 0.02, (1, 4): 0.09, (2, 4): 0.09}


def coprime_check(stacks, b2s):
    ok = True
    for N, cyc in stacks:
        for (n, M), b2 in zip(cyc, b2s):
            if (M - b2 * n) % 2:
                ok = False
            m = (M - b2 * n) // 2
            if T.gcd(abs(n), abs(m)) != 1:
                ok = False
    return ok


def C0():
    print("C0  BKL model: tadpoles, Table 3, anomaly eq. (28)")
    ok = coprime_check(BKL, BKL_B2)
    print(f"  wrapping numbers valid (integer m, coprime): {ok}")
    tot = T.total_tadpole(BKL)
    tad_ok = tot == T.TARGET
    print(f"  tadpole vector {tot} == {T.TARGET}: {tad_ok}")
    spec = {(k, i, j): m for k, i, j, m in T.chiral_spectrum(BKL)}
    spec_ok = spec == TABLE3
    print(f"  chiral spectrum {spec}")
    print(f"  equals Table 3 (each multiplicity 3, signs = charge orientation): {spec_ok}")
    res = T.anomaly_residuals(BKL)
    an_ok = all(r == 0 for r in res)
    print(f"  eq. (28) residuals per stack {res}: {'all zero' if an_ok else 'NONZERO'}")
    return ok and tad_ok and spec_ok and an_ok


def C1():
    print("C1  BKL Table 4 ground-state energies at U_2 = (0.086, 1.045, 0.486)")
    ok = True
    for (i, j), ref in TABLE4.items():
        e, th = T.E0_pair(BKL[i][1], BKL[j][1], BKL_U)
        good = abs(e - ref) <= 0.01
        ok &= good
        print(f"  ({i+1}{j+1})  thetas {[round(t, 4) for t in th]}  E0 = {e:.4f}  Table 4: {ref}  {'PASS' if good else 'FAIL'}")
    # parallel pairs, reported
    for i in range(5):
        for j in range(i + 1, 5):
            if (i, j) not in TABLE4:
                par = T.parallel_tori(BKL[i][1], BKL[j][1])
                print(f"  ({i+1}{j+1})  parallel on tori {[p+1 for p in par]} (separable; not in Table 4)")
    print(f"  C1: {'PASS' if ok else 'FAIL'}")
    return ok


def C2():
    print("C2  closed-string windows (NOTE P5) at BKL's point, all tori tilted")
    for I, uI in enumerate(BKL_U):
        inside = not (T.U_TILT_LO < uI < T.U_TILT_HI)
        print(f"  torus {I+1}: u = {uI}  allowed (u <= {T.U_TILT_LO:.4f} or u >= {T.U_TILT_HI:.4f}): {inside}")
        # explicit lightest surviving modes for the area that best avoids both
        # p^2 = 1/(4R1^2) + 1/R2^2 and w^2 = R1^2 + R2^2/4 with R1 = u R2; maximise min(p^2, w^2) over R2
        best = max((min(1 / (4 * (uI * r) ** 2) + 1 / r ** 2, (uI * r) ** 2 + r ** 2 / 4), r)
                   for r in np.geomspace(0.01, 100, 20001))
        print(f"           best over areas: min(p^2, w^2) = {best[0]:.4f} at R2 = {best[1]:.4f} "
              f"-> lightest surviving tachyon mode alpha' M^2 = {best[0] - 2:+.4f}")
    print(f"  BKL point closed-tachyon-free by P5: {T.closed_window_ok(BKL_U, BKL_B2)}")


def C3(seed=20261012):
    print("C3  helper exactness")
    rng = random.Random(seed)
    ok = True
    for b2s in [(0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1)]:
        cyc = T.all_cycles(b2s)
        if any(T.canonical(c) != c for c in cyc):
            ok = False
            print(f"  canonical not idempotent on {b2s}")
        n, M = T.cycles_array(cyc)
        for _ in range(200):
            a = rng.choice(cyc)
            v = T.Ixyp_vec(a, n, M)
            for _ in range(5):
                k = rng.randrange(len(cyc))
                if v[k] != T.I_xyp(a, cyc[k]):
                    ok = False
                    print("  vectorised I_xy' mismatch", a, cyc[k])
            # integrality of factors
            for b in rng.sample(cyc, 5):
                for (nx, Mx), (ny, My) in zip(a, b):
                    if (ny * Mx + nx * My) % 2 or (ny * Mx - nx * My) % 2:
                        ok = False
        print(f"  lattice class 2b = {b2s}: {len(cyc)} canonical cycles (|n| <= 3, |mbar| <= 3)")
    print(f"  C3: {'PASS' if ok else 'FAIL'}")
    return ok


if __name__ == "__main__":
    print("t0p_controls.py -- type 0' Pati-Salam kill test controls (12 Oct 2026)")
    r0 = C0()
    r1 = C1()
    C2()
    r3 = C3()
    print("=" * 100)
    print(f"SUMMARY: C0 {'PASS' if r0 else 'FAIL'}, C1 {'PASS' if r1 else 'FAIL'}, C3 {'PASS' if r3 else 'FAIL'} "
          f"(C2 reported)")
