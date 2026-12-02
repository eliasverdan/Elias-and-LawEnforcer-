#!/usr/bin/env python3
# SC350 -- Branch-selection classification: for which base dimensions does
#          reality select the gravitational DeWitt branch?
#
# Referee round 2 (2026-07-23). The paper's Theorem 3.1(iii) is scoped to
# n = 4; the abstract's juxtaposition invited a general-n reading of the
# signature--reality equivalence. This certificate settles the general-n
# question EXACTLY and turns the scope restriction into a sharper theorem.
#
# Setup. On Sym^2(R^n) over a Lorentzian base the DeWitt family G_lambda has
# exactly two signature branches:
#     gravitational (lambda < -1/n):  (p , q ) = (n(n-1)/2, n)
#     rival         (lambda > -1/n):  (p', q') = (n(n+1)/2 - (n-1), n-1)
# Both share total dimension N = n(n+1)/2. A Majorana pairing is an
# antilinear J COMMUTING with the real Clifford action (J c(v) J^-1 =
# +c(v), the eta = +1 charge conjugation; this is also the even-KO
# requirement epsilon' = +1) with J^2 = +1; equivalently, the irreducible
# complex module carries an invariant real structure, i.e. Cl(p,q) is of
# REAL type. Writing r = (p-q) mod 8, the even-case classification is
# (Atiyah-Bott-Shapiro periodicity; instances verified in T3):
#     r = 0: eta=+1 structure has J^2 = +1, J gc = +gc J   (KO-0 signs)
#     r = 2: eta=+1 structure has J^2 = +1, J gc = -gc J   (KO-6 signs)
#     r = 4: eta=+1 structure has J^2 = -1                 (quaternionic)
#     r = 6: eta=+1 structure has J^2 = -1                 (quaternionic)
# (The eta = -1 intertwiner J c(v) J^-1 = -c(v) also exists in every even
# class and its J^2 signs are the r+... swapped column; it does not commute
# with the real Clifford algebra and is not a Majorana pairing. T3 records
# both and keys the classification to eta = +1.)
# Claims certified:
#   T1. Both branch signature formulas from the actual DeWitt Gram matrix
#       (Lorentzian base, n = 2..8, one lambda on each side of -1/n).
#   T2. Exact residues: r_grav(n) = n(n-3)/2 mod 8 and
#       r_riv(n) = (n^2-3n+4)/2 mod 8, both of exact period 16 in n.
#   T3. The even-residue sign table above, verified by explicit antilinear
#       intertwiners on small Clifford algebras: >= 2 instances per class,
#       classes {0,2,4,6}, intra-class consistency, table match.
#   T4. CLASSIFICATION. On the loose mod-16 ladder (SC328 V6: even total
#       dimension + colour p >= 6 + a J^2 = +1 pairing on the gravitational
#       branch <=> n >= 4, n = 0,3,4,15 mod 16), define
#         selects(n): the rival branch admits NO J^2 = +1 pairing;
#         ko6(n):     the gravitational pairing carries the KO-6 signs
#                     (r_grav = 2).
#       Then selects(n) <=> ko6(n) <=> n = 4 or 15 (mod 16). Verified
#       exactly for n = 3..2000; smallest member n = 4.
#   T5. Counterexample ladder n = 0,3 (mod 16) (smallest: n = 16): BOTH
#       branches admit J^2 = +1 pairings -- the gravitational one with
#       KO-0 signs, the RIVAL one with the KO-6 signs: reality does not
#       select, and the KO-6 signs sit on the wrong branch.
#   T6. On the loose ladder exactly one branch carries the KO-6-signed
#       pairing: the gravitational branch iff n = 4,15 (mod 16), the rival
#       branch iff n = 0,3 (mod 16). Dichotomy verified to n = 2000.
#
# Consequence for the paper: the signature--reality equivalence
# (conformal sign <=> unique Majorana-admissible branch, with KO-6 signs)
# holds precisely on the refined ladder n = 4, 15 (mod 16), whose smallest
# member is n = 4. Items (i)-(ii) of Theorem 3.1 remain general-n.

import numpy as np
from itertools import product as iproduct

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL "), name)

TOL = 1e-9

# ---------------- T1: branch formulas from the DeWitt Gram matrix -------------
def dewitt_signature(n, lam):
    eta = np.diag([-1.0] + [1.0] * (n - 1))
    ei = np.linalg.inv(eta)
    basis = []
    for i in range(n):
        for j in range(i, n):
            E = np.zeros((n, n)); E[i, j] = E[j, i] = 1.0
            basis.append(E)
    N = len(basis)
    G = np.zeros((N, N))
    for a in range(N):
        for b in range(N):
            G[a, b] = (np.trace(ei @ basis[a] @ ei @ basis[b])
                       + lam * np.trace(ei @ basis[a]) * np.trace(ei @ basis[b]))
    w = np.linalg.eigvalsh(G)
    return int((w > 1e-9).sum()), int((w < -1e-9).sum())

grav = lambda n: (n * (n - 1) // 2, n)
rival = lambda n: (n * (n + 1) // 2 - (n - 1), n - 1)
ok1 = True
for n in range(2, 9):
    ok1 &= dewitt_signature(n, -1.0) == grav(n)      # -1 < -1/n for n >= 2
    ok1 &= dewitt_signature(n, 0.0) == rival(n)      #  0 > -1/n
check("T1 both branch signature formulas verified against the explicit"
      " DeWitt Gram matrix on Sym^2(R^n), Lorentzian base, n = 2..8:"
      " gravitational (n(n-1)/2, n), rival (n(n+1)/2-(n-1), n-1)", ok1)

# ---------------- T2: exact residues and period 16 ----------------------------
r_grav = lambda n: (n * (n - 3) // 2) % 8
r_riv = lambda n: ((n * n - 3 * n + 4) // 2) % 8
ok2 = True
for n in range(3, 1000):
    pg, qg = grav(n); pr, qr = rival(n)
    ok2 &= (pg - qg) % 8 == r_grav(n) and (pr - qr) % 8 == r_riv(n)
    ok2 &= r_grav(n) == r_grav(n + 16) and r_riv(n) == r_riv(n + 16)
check("T2 exact residues r_grav = n(n-3)/2 mod 8, r_riv = (n^2-3n+4)/2 mod 8;"
      " both of exact period 16 (verified n = 3..1000)", ok2)

# ---------------- T3: the even-residue reality sign table ---------------------
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]])
s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)

def kron_list(ms):
    out = np.array([[1.0 + 0j]])
    for M in ms:
        out = np.kron(out, M)
    return out

def gammas_pq(p, q):
    """p+q anticommuting gammas, first p squaring +1, last q squaring -1."""
    m = (p + q) // 2
    base = []
    for k in range(m):
        base.append(kron_list([s3] * k + [s1] + [I2] * (m - k - 1)))
        base.append(kron_list([s3] * k + [s2] + [I2] * (m - k - 1)))
    return [base[i] if i < p else 1j * base[i] for i in range(p + q)]

def reality_signs(p, q):
    """Set of realized (eta, J^2, J-chirality) sign triples over the standard
    antilinear intertwiner candidates (products of real / imaginary gammas,
    optionally composed with the chirality). eta = +1 structures commute
    with the real Clifford action; eta = -1 structures anticommute."""
    g = gammas_pq(p, q)
    d = g[0].shape[0]
    # sanity
    for i in range(p + q):
        assert np.abs(g[i] @ g[i] - (1.0 if i < p else -1.0) * np.eye(d)).max() < 1e-12
        for j in range(i + 1, p + q):
            assert np.abs(g[i] @ g[j] + g[j] @ g[i]).max() < 1e-12
    # chirality, normalized to square +1
    P = np.eye(d, dtype=complex)
    for G in g:
        P = P @ G
    if np.abs(np.trace(P @ P) / d - 1) > 1e-9:
        P = 1j * P
    assert np.abs(P @ P - np.eye(d)).max() < 1e-9
    reals = [G for G in g if np.abs(G.imag).max() < 1e-12]
    imags = [G for G in g if np.abs(G.real).max() < 1e-12]
    assert len(reals) + len(imags) == p + q
    cands = []
    for lst in (reals, imags):
        if lst:
            B = lst[0].copy()
            for G in lst[1:]:
                B = B @ G
            cands.extend([B, B @ P])
    signs = set()
    for B0 in cands:
        B = B0 / np.sqrt(np.abs(np.trace(B0 @ B0.conj().T)) / d)
        Binv = np.linalg.inv(B)
        rp = max(np.abs(B @ G.conj() @ Binv - G).max() for G in g)
        rm = max(np.abs(B @ G.conj() @ Binv + G).max() for G in g)
        if min(rp, rm) > 1e-9:
            continue
        eta = +1 if rp < 1e-9 else -1          # J c(v) J^-1 = eta c(v)
        jsq = int(round(np.real(np.trace(B @ B.conj())) / d))
        JPJ = B @ P.conj() @ Binv
        pp = int(round(np.real(np.trace(JPJ @ P)) / d))
        signs.add((eta, jsq, pp))
    return signs

CLASS_REPS = {0: [(1, 1), (2, 2), (4, 4)],
              2: [(2, 0), (3, 1), (4, 2)],
              4: [(4, 0), (5, 1), (6, 2)],
              6: [(0, 2), (1, 3), (2, 4)]}
table_ok = True
found = {}
for r, reps in CLASS_REPS.items():
    per_class = [reality_signs(p, q) for (p, q) in reps]
    cl_lin = [{(s[1], s[2]) for s in S if s[0] == +1} for S in per_class]
    table_ok &= all(cs == cl_lin[0] for cs in cl_lin)
    found[r] = cl_lin[0]
    info_m = sorted({(s[1], s[2]) for s in per_class[0] if s[0] == -1})
    print(f"   class r = {r}: reps {reps}, eta=+1 (Cl-linear) structures"
          f" (J^2, Jgc sign): {sorted(cl_lin[0])}; eta=-1 info: {info_m}")
table_ok &= found[0] == {(1, 1)}      # real type, KO-0 signs
table_ok &= found[2] == {(1, -1)}     # real type, KO-6 signs
table_ok &= found[4] == {(-1, 1)}     # quaternionic: eta=+1 has J^2 = -1
table_ok &= found[6] == {(-1, -1)}    # quaternionic: eta=+1 has J^2 = -1
check("T3 even-residue reality table via explicit intertwiners (3 instances"
      " per class), keyed to the Cl-linear (eta=+1) structure: r=0 ->"
      " (J^2,Jgc)=(+1,+1) [KO-0]; r=2 -> (+1,-1) [KO-6]; r=4,6 -> J^2=-1"
      " (quaternionic, no Majorana pairing)", table_ok)

# ---------------- T4: the classification --------------------------------------
even = lambda n: (n * (n + 1) // 2) % 2 == 0
colour = lambda n: n * (n - 1) // 2 >= 6
maj = lambda r: r in (0, 1, 2)                    # J^2=+1 admissibility
loose = lambda n: even(n) and colour(n) and maj(r_grav(n))
selects = lambda n: loose(n) and not maj(r_riv(n))
ko6 = lambda n: loose(n) and r_grav(n) == 2

loose_set = [n for n in range(3, 2001) if loose(n)]
sel_set = [n for n in range(3, 2001) if selects(n)]
ko6_set = [n for n in range(3, 2001) if ko6(n)]
ok4 = (sorted({n % 16 for n in loose_set}) == [0, 3, 4, 15]
       and sel_set == ko6_set
       and sorted({n % 16 for n in sel_set}) == [4, 15]
       and min(sel_set) == 4
       and all((n % 16 in (4, 15)) == (n in sel_set) for n in loose_set))
check("T4 CLASSIFICATION (exact, n = 3..2000): reality selects the"
      " gravitational branch <=> the gravitational pairing has the KO-6"
      " signs <=> n = 4 or 15 (mod 16); smallest selecting dimension n = 4"
      f" (selecting set starts {sel_set[:6]})", ok4)

# ---------------- T5: the n = 16 counterexample class -------------------------
n16 = 16
ok5 = (loose(n16) and r_grav(n16) == 0 and r_riv(n16) == 2
       and maj(r_riv(n16)) and not selects(n16)
       and grav(n16) == (120, 16) and rival(n16) == (121, 15))
# and the same for every ladder member = 0,3 mod 16
for n in loose_set:
    if n % 16 in (0, 3):
        ok5 &= (r_grav(n) == 0 and r_riv(n) == 2)
check("T5 counterexample ladder n = 0,3 (mod 16), smallest n = 16"
      " (grav (120,16) r=0, rival (121,15) r=2): BOTH branches admit"
      " J^2 = +1 -- gravitational with KO-0 signs, rival with the KO-6"
      " signs: reality does not select there", ok5)

# ---------------- T6: exactly-one-branch dichotomy -----------------------------
ok6 = all(((r_grav(n) == 2) != (r_riv(n) == 2)) for n in loose_set)
print("\n   n   grav(p,q)      r_g  rival(p,q)     r_r  KO6 branch  selects")
for n in [m for m in loose_set if m <= 68]:
    pg, qg = grav(n); pr, qr = rival(n)
    side = "grav " if r_grav(n) == 2 else "rival"
    print(f"   {n:3d} ({pg:4d},{qg:2d})     {r_grav(n)}   ({pr:4d},{qr:2d})"
          f"     {r_riv(n)}   {side}       {'YES' if selects(n) else 'no'}")
check("T6 on the loose ladder exactly ONE branch carries the KO-6-signed"
      " pairing: gravitational iff n = 4,15 (mod 16), rival iff n = 0,3"
      " (mod 16) -- verified to n = 2000", ok6)

npass = sum(checks)
print(f"\nSC350 audit: {npass}/{len(checks)}")
print("Verdict: the signature--reality equivalence is not an accident of")
print("n = 4, but it is not general-n either: it holds exactly on the")
print("refined ladder n = 4, 15 (mod 16), where the gravitational branch")
print("carries the KO-6-signed Majorana pairing and the rival branch is")
print("quaternionic. On the complementary ladder members n = 0, 3 (mod 16)")
print("(smallest: n = 16) both branches are real and the KO-6 signs sit on")
print("the RIVAL branch: reality genuinely fails to select there. n = 4 is")
print("the smallest base dimension at which reality selects -- and on the")
print("refined ladder the selection and the KO-6 sign structure are one")
print("statement. Theorem 3.1 (i)-(ii) are general-n; (iii) and every")
print("downstream equivalence are hereby scoped to the selecting ladder.")
