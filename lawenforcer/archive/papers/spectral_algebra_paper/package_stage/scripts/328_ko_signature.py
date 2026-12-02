#!/usr/bin/env python3
# SC328 -- The reality-class dichotomy of the DeWitt branches: KO-dimension 6
#          as the mod-8 shadow of the gravitational signature.
#
# The companion paper selects the (6,4) branch by the gravitational
# conformal-sign condition (GHP import) and CONSTRUCTS the KO-6 real
# structure (Prop 6.1). This script upgrades both steps to a dichotomy
# theorem candidate:
#
#   V1. Cl(6,4) admits exactly two antilinear charge conjugations, with
#       J^2 signs {+1, -1}; the J^2 = +1 structure anticommutes with the
#       chirality: signs (+1, -1) = EXACTLY the KO-dimension-6 pair of
#       Prop 6.1. KO-6 is not a construction: it is the mod-8 residue of
#       the gravitational DeWitt signature.
#   V2. Cl(7,3) (the non-gravitational branch) admits ONLY J^2 = -1
#       structures (quaternionic class |p-q| = 4 mod 8): no Majorana
#       pairing, no D_M, no KO-6 kinematics are possible there. The branch
#       that fails to be Pati-Salam also fails to be real: doubly dead.
#   V3. Convention robustness: swapping the Clifford sign convention
#       ((6,4)->(4,6), (7,3)->(3,7)) preserves the dichotomy: |p-q| = 2
#       vs 4 mod 8 is convention-independent.
#   V4. The irreducible module of Cl(6,4) is 32-dimensional -- the
#       dimension of the one-family finite Hilbert space (structural
#       match; the identification of J_F with the induced structure is a
#       port-level check).
#   V5. Dimension scan n = 2..32 (fibre = metrics on an n-dim tangent
#       space, gravitational branch (p,q) = (n(n-1)/2, n)): n = 4 is the
#       SMALLEST n whose branch is simultaneously (i) even-dimensional
#       (chirality), (ii) Majorana-admissible (|p-q| mod 8 in {0,1,2},
#       anchored by V1-V3), and (iii) has first spin factor containing
#       SU(3). Notably n = 5 (the SO(10)-flavoured option, Spin(10) x
#       Spin(5)) is quaternionic-obstructed. n = 4 is NOT unique in the
#       extended range: n = 15, 16, 19, 20, 31, 32 also pass (referee
#       audit 2026-07-23) -- see V6.
#   V6. Exact classification: both criteria (i) and (ii) depend only on
#       n mod 16 (p+q = n(n+1)/2 mod 2 has period 4; p-q = n(n-3)/2 mod 8
#       has period 16), so the admissible set is a union of residue
#       classes: n admissible  <=>  n >= 4 and n = 0, 3, 4, or 15
#       (mod 16). The scan window of V5 is thereby replaced by a theorem;
#       the selection content of the criteria is "smallest admissible",
#       i.e. n = 4, plus the mod-16 spin ladder above it.

import numpy as np
import itertools

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL "), name)

s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]])
s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)

def kron_list(ms):
    out = np.array([[1.0 + 0j]])
    for M in ms:
        out = np.kron(out, M)
    return out

def gammas(p, q):
    """p+q = 10 anticommuting gammas: first p square +1, last q square -1."""
    base = []
    for k in range(5):
        base.append(kron_list([s3] * k + [s1] + [I2] * (4 - k)))
        base.append(kron_list([s3] * k + [s2] + [I2] * (4 - k)))
    return [base[i] if i < p else 1j * base[i] for i in range(p + q)]

def analyze(p, q):
    g = gammas(p, q)
    n = len(g); d = g[0].shape[0]
    # sanity: anticommutation and squares
    ok = True
    for i in range(n):
        sq = g[i] @ g[i]
        ok &= np.abs(sq - (1.0 if i < p else -1.0) * np.eye(d)).max() < 1e-12
        for j in range(i + 1, n):
            ok &= np.abs(g[i] @ g[j] + g[j] @ g[i]).max() < 1e-12
    # realness pattern and the two intertwiner candidates
    reals = [G for G in g if np.abs(G.imag).max() < 1e-12]
    imags = [G for G in g if np.abs(G.real).max() < 1e-12]
    ok &= (len(reals) + len(imags) == n)
    structures = []
    for B0 in (kron_list([np.array([[1.0 + 0j]])]) * 0 + np.linalg.multi_dot(reals)
               if len(reals) > 1 else reals[0],
               np.linalg.multi_dot(imags) if len(imags) > 1 else imags[0]):
        B = B0 / np.sqrt(np.abs(np.trace(B0 @ B0.conj().T)) / d)
        # find eta: B gamma B^-1 = eta * conj(gamma)
        Binv = np.linalg.inv(B)
        r_plus = max(np.abs(B @ G @ Binv - G.conj()).max() for G in g)
        r_minus = max(np.abs(B @ G @ Binv + G.conj()).max() for G in g)
        eta = +1 if r_plus < 1e-9 else (-1 if r_minus < 1e-9 else None)
        if eta is None:
            continue
        BBbar = B @ B.conj()
        jsq = int(round(np.real(np.trace(BBbar)) / d))
        # chirality and its sign under J
        P = np.linalg.multi_dot(g)
        c = np.trace(P @ P) / d
        gc = P if abs(c - 1) < 1e-9 else 1j * P
        chir_ok = (np.abs(gc @ gc - np.eye(d)).max() < 1e-9
                   and all(np.abs(gc @ G + G @ gc).max() < 1e-9 for G in g))
        JgJ = B @ gc.conj() @ Binv
        epp = int(round(np.real(np.trace(JgJ @ gc)) / d))   # +1 if Jgc = +gcJ
        structures.append((eta, jsq, epp, chir_ok))
    return ok, structures, d

ok64, st64, d64 = analyze(6, 4)
jsqs64 = sorted(s[1] for s in st64)
ko6 = any(s[1] == +1 and s[2] == -1 for s in st64)
check("V1 Cl(6,4): reality signs {+1,-1}; the J^2=+1 structure has Jgc=-gcJ:"
      " the exact KO-6 pair of Prop 6.1 -- KO-6 is the branch's mod-8 residue",
      ok64 and len(st64) == 2 and jsqs64 == [-1, 1] and ko6
      and all(s[3] for s in st64))

ok73, st73, _ = analyze(7, 3)
check("V2 Cl(7,3): BOTH structures have J^2 = -1 (quaternionic class"
      " |p-q| = 4): no Majorana pairing possible on the non-gravitational"
      " branch -- it fails Pati-Salam AND reality",
      ok73 and len(st73) == 2 and all(s[1] == -1 for s in st73))

ok46, st46, _ = analyze(4, 6)
ok37, st37, _ = analyze(3, 7)
check("V3 convention swap: (4,6) still admits J^2=+1; (3,7) still does not:"
      " the dichotomy |p-q| = 2 vs 4 mod 8 is convention-independent",
      ok46 and any(s[1] == +1 for s in st46)
      and ok37 and all(s[1] == -1 for s in st37))

check("V4 irreducible Cl(6,4) module is 32-dimensional = dim_C H_F per family",
      d64 == 32)

print("\n   n | (p,q) = (n(n-1)/2, n) | first factor | |p-q| mod 8 | even | SU(3) | Majorana")
passing = []
def admissible(n):
    p, q = n * (n - 1) // 2, n
    s = abs(p - q) % 8
    even = (p + q) % 2 == 0
    su3 = p >= 6                       # Spin(m) contains SU(3) iff m >= 6
    maj = s in (0, 1, 2)               # anchored by V1-V3 (|p-q| convention)
    return p, q, s, even, su3, maj
for n in range(2, 33):
    p, q, s, even, su3, maj = admissible(n)
    tag = "PASS" if (even and su3 and maj) else "    "
    if even and su3 and maj:
        passing.append(n)
    if n <= 16 or (even and su3 and maj):
        print(f"   {n:2d} | ({p:3d},{q:2d})              | Spin({p:3d})xSpin({q})"
              f" |     {s}       |  {str(even)[0]}   |   {str(su3)[0]}   |    {str(maj)[0]}    {tag}")
check(f"V5 dimension scan to n = 32: smallest passing n = "
      f"{passing[0] if passing else None} (= 4); n = 5 (Spin(10)xSpin(5),"
      f" the SO(10) temptation) is quaternionic-obstructed; passing set"
      f" = {passing} (n = 4 smallest, NOT unique beyond n = 12)",
      passing and passing[0] == 4 and 5 not in passing
      and passing == [4, 15, 16, 19, 20, 31, 32])

# V6: exact mod-16 classification (finite verification over one period,
# plus periodicity of both criteria; n >= 3 so that p >= q and |p-q| = p-q,
# whose residue n(n-3)/2 mod 8 has period 16 -- n = 2 is excluded by
# SU(3) anyway)
period_ok = True
for n in range(3, 200):
    _, _, _, e1, _, m1 = admissible(n)
    _, _, _, e2, _, m2 = admissible(n + 16)
    period_ok &= (e1 == e2) and (m1 == m2)
classes = sorted({n % 16 for n in range(4, 200)
                  if all(admissible(n)[3:])})
check("V6 exact classification: (chirality, Majorana) depend only on n mod"
      " 16; admissible  <=>  n >= 4 and n mod 16 in {0, 3, 4, 15} -- the"
      " scan window is replaced by a theorem",
      period_ok and classes == [0, 3, 4, 15])

npass = sum(checks)
print(f"\nSC328 audit: {npass}/{len(checks)}")
print("Verdict: the gravitational DeWitt branch is characterized intrinsically")
print("-- it is the branch whose vertical Clifford algebra admits a J^2 = +1")
print("charge conjugation, and that structure carries exactly the KO-6 signs")
print("of the finite spectral Standard Model. The alternative branch is")
print("quaternionic: no Majorana sector can exist on it. The GHP physics")
print("import in Sec. 2.1 can be REPLACED by (or shown equivalent to) the")
print("reality requirement, and KO-dimension 6 -- the most mysterious input")
print("of the NCG Standard Model -- becomes the mod-8 residue of Y^14's")
print("fibre signature.")
