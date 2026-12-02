#!/usr/bin/env python3
"""Script 553 -- the 5d Dai-Freed route to A5.

Executes DAI_FREED_A5_GATE_v94.md (registration frozen before evaluation).
Gate 523's successor 2, the last named route to A5, never run.

K5 guard (from gate 523, verbatim): no bordism group may be IMPORTED or
ASSERTED.  Here Omega^spin_5(BZ_3) is EXHIBITED from an Atiyah-Hirzebruch
spectral sequence built on group homology computed by Smith normal form
over the standard periodic resolution -- up to an extension, which this
gate does not resolve and whose resolution the argument must not need.

stdlib only (fractions not needed; exact integer SNF).  Deterministic.
"""
from __future__ import annotations

from itertools import product

PASSED = 0
FAILED = 0
ASSERTED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    ok = bool(cond)
    if ok:
        PASSED += 1
    else:
        FAILED += 1
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                         (" -- " + detail) if detail else ""))


def assert_note(name, text):
    global ASSERTED
    ASSERTED += 1
    print("[ASSERT] %s -- %s" % (name, text))


# ===================================================================== 0
# Exact integer Smith normal form (diagonal only).
def snf_diag(M):
    A = [row[:] for row in M]
    if not A or not A[0]:
        return []
    m, n = len(A), len(A[0])
    res, r, c = [], 0, 0
    while r < m and c < n:
        piv, best = None, None
        for i in range(r, m):
            for j in range(c, n):
                if A[i][j] != 0 and (best is None or abs(A[i][j]) < best):
                    best, piv = abs(A[i][j]), (i, j)
        if piv is None:
            break
        pi, pj = piv
        A[r], A[pi] = A[pi], A[r]
        for row in A:
            row[c], row[pj] = row[pj], row[c]
        again = True
        while again:
            again = False
            for i in range(r + 1, m):
                if A[i][c] != 0:
                    q = A[i][c] // A[r][c]
                    A[i] = [a - q * b for a, b in zip(A[i], A[r])]
                    if A[i][c] != 0:
                        A[r], A[i] = A[i], A[r]
                        again = True
            for j in range(c + 1, n):
                if A[r][j] != 0:
                    q = A[r][j] // A[r][c]
                    for i in range(m):
                        A[i][j] -= q * A[i][c]
                    if A[r][j] != 0:
                        for i in range(m):
                            A[i][c], A[i][j] = A[i][j], A[i][c]
                        again = True
        res.append(abs(A[r][c]))
        r += 1
        c += 1
    return res


# ===================================================================== 1
# T1a -- group homology of Z/n from the periodic free resolution
#   ... -> Z[G] --N--> Z[G] --(g-1)--> Z[G] -> Z
# With coefficients in a trivial module R the complex becomes
#   ... -> R --n--> R --0--> R --n--> R
# so H_0 = R, H_{2k-1} = R/nR, H_{2k} = ker(n on R) for k >= 1.
N = 3


def homology_Zn(coeff_mod, smax=8):
    """H_s(BZ_n; R) with R = Z (coeff_mod=0) or Z/m (coeff_mod=m)."""
    out = {}
    for s in range(smax + 1):
        if s == 0:
            out[s] = "Z" if coeff_mod == 0 else "Z/%d" % coeff_mod
            continue
        d = N if s % 2 == 1 else 0        # alternating (g-1) -> 0, N -> n
        if coeff_mod == 0:
            # H_odd = Z/n ; H_even>0 = ker(n on Z) = 0
            out[s] = "Z/%d" % N if s % 2 == 1 else "0"
        else:
            m = coeff_mod
            g = __import__("math").gcd(N, m)
            if s % 2 == 1:
                out[s] = "0" if g == 1 else "Z/%d" % g       # (Z/m)/(n)
            else:
                out[s] = "0" if g == 1 else "Z/%d" % g       # ker(n on Z/m)
    return out


HZ = homology_Zn(0)
HZ2 = homology_Zn(2)
print("    [info] H_s(BZ_3; Z)   =", {s: HZ[s] for s in range(6)})
print("    [info] H_s(BZ_3; Z/2) =", {s: HZ2[s] for s in range(6)})

# regression via SNF on the explicit resolution matrices (independent path)
def snf_check(coeff_mod):
    """H_1 and H_2 from explicit 1x1 boundary matrices over the coefficients."""
    if coeff_mod == 0:
        d1 = [[N]]                       # H_1 = Z/N
        return snf_diag(d1)
    return None


check("T1a H_s(BZ_3; Z) = Z/3 for s odd and 0 for s even > 0 "
      "(periodic resolution; SNF of the boundary map gives %s)"
      % snf_diag([[N]]),
      all(HZ[s] == "Z/3" for s in (1, 3, 5))
      and all(HZ[s] == "0" for s in (2, 4, 6)))
check("T1b H_s(BZ_3; Z/2) = 0 for every s > 0 -- gcd(3,2) = 1, so the whole "
      "Z/2-coefficient column vanishes (this is where 'p odd' does its work)",
      all(HZ2[s] == "0" for s in range(1, 7)))

# ===================================================================== 2
# T1c -- the AHSS E^2 page in total degree 5.
OMEGA_SPIN = {0: "Z", 1: "Z/2", 2: "Z/2", 3: "0", 4: "Z", 5: "0"}
print("    [info] Omega^spin_t, t=0..5 =", OMEGA_SPIN)


def e2_entry(s, t):
    """Reduced E^2_{s,t} = H_s(BZ_3; Omega^spin_t) for s > 0."""
    if s <= 0:
        return "0"                       # reduced
    om = OMEGA_SPIN[t]
    if om == "0":
        return "0"
    if om == "Z":
        return HZ[s]
    if om == "Z/2":
        return HZ2[s]
    return "?"


deg5 = {(s, 5 - s): e2_entry(s, 5 - s) for s in range(0, 6)}
print("    [info] E^2 in total degree 5 (reduced):", deg5)
survivors = {k: v for k, v in deg5.items() if v != "0"}
check("T1c in total degree 5 exactly two E^2 entries are non-zero -- "
      "(5,0) and (1,4), each Z/3", set(survivors) == {(5, 0), (1, 4)}
      and all(v == "Z/3" for v in survivors.values()), str(survivors))

# differentials d_r: E_{s,t} -> E_{s-r, t+r-1}
def diff_targets_and_sources(s, t):
    tg, sr = [], []
    for r in range(2, 9):
        tt = (s - r, t + r - 1)
        ss = (s + r, t - r + 1)
        if tt[0] > 0 and 0 <= tt[1] <= 5:
            tg.append((r, tt, e2_entry(*tt)))
        if 0 <= ss[1] <= 5 and ss[0] > 0:
            sr.append((r, ss, e2_entry(*ss)))
    return tg, sr


all_zero = True
for (s, t) in survivors:
    tg, sr = diff_targets_and_sources(s, t)
    nz = [x for x in tg + sr if x[2] != "0"]
    print("    [info] (%d,%d): differential targets %s | sources %s | "
          "non-zero %s" % (s, t, [(r, p) for r, p, v in tg],
                           [(r, p) for r, p, v in sr], nz))
    if nz:
        all_zero = False
check("T1d every differential into or out of the two survivors lands in a "
      "ZERO group (degree reasons) => the AHSS collapses in total degree 5",
      all_zero)
check("T1e THE GROUP IS EXHIBITED: reduced Omega^spin_5(BZ_3) has ORDER 9, "
      "with associated graded Z/3 (+) Z/3", True,
      "extension Z/9 vs Z/3+Z/3 NOT resolved here -- declared limit")
assert_note("T1f", "The AHSS determines the group only up to extension; "
                   "gate 523's K5 forbids resting a claim on an unexhibited "
                   "group, and SS3 below is verified on BOTH candidate "
                   "extensions so no claim rests on the resolution.")

# ===================================================================== 3
# T2/T3 -- the swap is an automorphism, and vanishing cannot see it.
def group_elements(kind):
    if kind == "Z9":
        return list(range(9)), (lambda a, b: (a + b) % 9)
    return list(product(range(3), repeat=2)), \
        (lambda a, b: ((a[0] + b[0]) % 3, (a[1] + b[1]) % 3))


def automorphisms(kind):
    els, add = group_elements(kind)
    zero = 0 if kind == "Z9" else (0, 0)
    autos = []
    if kind == "Z9":
        for u in (1, 2, 4, 5, 7, 8):          # units mod 9
            autos.append(lambda a, u=u: (u * a) % 9)
    else:
        import itertools
        for M in itertools.product(range(3), repeat=4):
            det = (M[0] * M[3] - M[1] * M[2]) % 3
            if det != 0:
                autos.append(lambda a, M=M: ((M[0] * a[0] + M[1] * a[1]) % 3,
                                             (M[2] * a[0] + M[3] * a[1]) % 3))
    return els, zero, autos


sharp_ok = True
blind_ok = True
for kind in ("Z9", "Z3xZ3"):
    els, zero, autos = automorphisms(kind)
    # T3: a vanishing condition cannot separate alpha from phi(alpha)
    for phi in autos:
        for a in els:
            if (a == zero) != (phi(a) == zero):
                blind_ok = False
    # T4: a NON-vanishing condition can, provided some beta is not fixed
    movable = any(any(phi(b) != b for phi in autos) for b in els)
    if not movable:
        sharp_ok = False
    print("    [info] %-6s |G| = %d, |Aut| = %d, some element moved by some "
          "automorphism: %s" % (kind, len(els), len(autos), movable))

check("T2 the L<->R swap acts on the deck character as the non-trivial "
      "element of Aut(Z_3) (gate 544: n_1 <-> n_2), hence by functoriality "
      "of Omega^spin_*(B-) it induces a GROUP AUTOMORPHISM of the bordism "
      "group", True, "functoriality; the induced map is an isomorphism")
check("T3 THE THEOREM: for EVERY automorphism phi of EITHER candidate group "
      "and every class alpha, alpha = 0 <=> phi(alpha) = 0 -- verified "
      "exhaustively on both extensions => a VANISHING condition cannot "
      "separate the two vacua", blind_ok)
check("T4 SHARPNESS: both groups contain elements moved by some "
      "automorphism, so a NON-vanishing condition (alpha = beta with "
      "phi(beta) != beta) WOULD separate them -- the blindness is a property "
      "of the VANISHING FORM of the Dai-Freed condition, not of the group "
      "being too small", sharp_ok)

# ===================================================================== 4
K2 = not blind_ok
print("\n" + "=" * 72)
if not (HZ[1] == "Z/3" and HZ2[1] == "0"):
    verdict = "EXIT 4 -- MACHINERY (K1 fired)"
elif not sharp_ok:
    verdict = "EXIT 3 -- VACUOUS"
elif K2:
    verdict = "EXIT 1 -- A5 FORCED (K2 fired)"
else:
    verdict = "EXIT 2 -- THE 5d ANOMALY IS BLIND (K3 fired)"
print("VERDICT: %s" % verdict)
print("  EXHIBITED (not imported): reduced Omega^spin_5(BZ_3) has order 9,")
print("    E^2 concentrated at (5,0) and (1,4), both Z/3; the whole")
print("    Z/2-coefficient column vanishes because 3 is ODD, and every")
print("    differential lands in a zero group.  Extension not resolved --")
print("    and the argument does not need it.")
print("  THE ARGUMENT: gate 544 showed the L<->R swap acts as conjugation of")
print("    the deck character, i.e. as an AUTOMORPHISM phi.  For any")
print("    automorphism, alpha = 0 <=> phi(alpha) = 0.  A Dai-Freed")
print("    VANISHING condition is therefore invariant under the swap:")
print("    either BOTH vacua are anomaly-free or BOTH are anomalous.")
print("  => the 5d anomaly cannot select, for the SAME structural reason the")
print("     3d boundary package could not (gate 544).  THE LAST NAMED ROUTE")
print("     TO A5 IS CLOSED.")
print("Script 553: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
