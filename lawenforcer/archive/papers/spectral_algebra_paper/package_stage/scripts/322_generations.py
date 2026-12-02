#!/usr/bin/env python3
# SC322 -- Route 3: generation structure of Sigma^3 = S^3 / 2T.
#
# Claims tested:
#   G1. 2T (binary tetrahedral, = SL(2,3)) constructed explicitly as 24 unit
#       quaternions in SU(2); closure; 7 conjugacy classes of sizes
#       {1,1,6,4,4,4,4}.
#   G2. Exactly THREE spinorial irreps (central element -1 acts as -1), all
#       2-dimensional: 2, 2', 2'' related by the Z3 character twist
#       (Z3 = 2T/Q8). This is the forced flavour triplication: the number of
#       fermionic flat sectors of pi_1(Sigma^3) is 3.
#   G3. Half-integer SU(2) levels V_j restrict purely spinorially; the
#       generation-multiplicity table m_sigma(j):
#         j=1/2: (1,0,0);  j=3/2: (0,1,1);  j=5/2: (1,1,1)  <- first exact
#         triplet, one of each generation;  cumulative counts equalize every
#         three half-integer levels.
#   G4. McKay correspondence: tensoring with V_{1/2} reproduces the affine E6
#       graph; the three generations are the three arms (2,2',2''), joined at
#       the central 3.
#   G5. The outer automorphism of 2T (conjugation by (1+i)/sqrt2 in the binary
#       octahedral group) fixes 2 and swaps 2' <-> 2'': a geometric Z2
#       generation-swap (label -> -label mod 3).

import numpy as np
import itertools

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL "), name)

q1 = np.eye(2, dtype=complex)
qi = np.array([[1j, 0], [0, -1j]])
qj = np.array([[0, 1], [-1, 0]], dtype=complex)
qk = np.array([[0, 1j], [1j, 0]])

def key(g):
    return tuple(np.round(g.flatten().view(float), 6))

# ---------------- G1: the group ------------------------------------------------
G = []
for s, m in itertools.product([1, -1], range(4)):
    G.append(s * [q1, qi, qj, qk][m])                       # Q8 (Lipschitz units)
for s0, s1, s2, s3 in itertools.product([1, -1], repeat=4):
    G.append(0.5 * (s0 * q1 + s1 * qi + s2 * qj + s3 * qk)) # Hurwitz units
Gk = {key(g): g for g in G}
closed = all(key(a @ b) in Gk for a in G for b in G)
su2 = all(abs(np.linalg.det(g) - 1) < 1e-9 and np.abs(g @ g.conj().T - q1).max() < 1e-9 for g in G)

classes, seen = [], set()
for g in G:
    if key(g) in seen:
        continue
    orb = {key(h @ g @ h.conj().T) for h in G}
    seen |= orb
    classes.append([Gk[k] for k in orb])
sizes = sorted(len(c) for c in classes)
check("G1 |2T| = 24 in SU(2), closed; 7 classes of sizes {1,1,6,4,4,4,4}",
      len(G) == 24 and closed and su2 and len(classes) == 7 and sizes == [1, 1, 4, 4, 4, 4, 6])

# class data: representative angle theta (eigenvalues e^{+-i theta}) and Z3 label
w = 0.5 * (q1 + qi + qj + qk)                               # order 6; generates 2T/Q8
Q8keys = {key(s * u) for s in (1, -1) for u in (q1, qi, qj, qk)}
def z3label(g):
    for t in range(3):
        if key(np.linalg.matrix_power(np.linalg.inv(w), t) @ g) in Q8keys:
            return t
    raise RuntimeError
def theta(g):
    return float(np.arccos(np.clip(np.trace(g).real / 2.0, -1, 1)))

reps = [c[0] for c in classes]
csize = np.array([len(c) for c in classes], float)
cth = np.array([theta(r) for r in reps])
clab = np.array([z3label(r) for r in reps])
label_const = all(len({z3label(g) for g in c}) == 1 for c in classes)

def chi_su2(j, th):                                          # sin((2j+1)t)/sin t
    out = np.empty_like(th)
    for i, t in enumerate(th):
        if abs(np.sin(t)) < 1e-9:
            out[i] = (2 * j + 1) * (1.0 if t < 1e-6 else (-1.0) ** int(round(2 * j)))
        else:
            out[i] = np.sin((2 * j + 1) * t) / np.sin(t)
    return out.astype(complex)

om = np.exp(2j * np.pi / 3)
chi = {"1": np.ones(7, complex), "1p": om ** clab, "1pp": np.conj(om) ** clab,
       "2": chi_su2(0.5, cth), "3": chi_su2(1.0, cth)}
chi["2p"] = chi["2"] * chi["1p"]
chi["2pp"] = chi["2"] * chi["1pp"]
def ip(a, b):
    return np.sum(csize * a * np.conj(b)) / 24.0

names = ["1", "1p", "1pp", "2", "2p", "2pp", "3"]
gram = np.array([[ip(chi[a], chi[b]) for b in names] for a in names])
minus1 = [i for i, r in enumerate(reps) if np.abs(r + q1).max() < 1e-9][0]
spinorial = [nm for nm in names if abs(chi[nm][minus1] + (chi[nm][0])) < 1e-9]  # chi(-1) = -chi(1)
dimsq = sum(int(round(chi[nm][0].real)) ** 2 for nm in names)
check("G2 seven orthonormal irreps, sum d^2 = 24; exactly three spinorial: 2, 2', 2''",
      np.abs(gram - np.eye(7)).max() < 1e-9 and dimsq == 24
      and label_const and sorted(spinorial) == ["2", "2p", "2pp"])

# ---------------- G3: generation multiplicity table ---------------------------
def mult(j, nm):
    v = ip(chi_su2(j, cth), chi[nm])
    m = int(round(v.real))
    assert abs(v - m) < 1e-9
    return m

print("\n   level j | dim | m(2) m(2') m(2'')   [cumulative]")
cum = np.zeros(3, int)
table = {}
for twoj in range(1, 16, 2):
    j = twoj / 2.0
    ms = np.array([mult(j, nm) for nm in ["2", "2p", "2pp"]])
    bos = sum(abs(mult(j, nm)) for nm in ["1", "1p", "1pp", "3"])
    assert bos == 0, "half-integer level not purely spinorial"
    cum = cum + ms
    table[twoj] = (tuple(ms), tuple(cum))
    print(f"     {twoj}/2   |  {twoj+1}  |  {ms[0]}    {ms[1]}    {ms[2]}       {tuple(cum)}")
check("G3a lowest fermionic level j=1/2 is a SINGLE flavour: (1,0,0)", table[1][0] == (1, 0, 0))
check("G3b j=3/2 gives the twisted pair (0,1,1)", table[3][0] == (0, 1, 1))
check("G3c j=5/2 = 2 + 2' + 2'': first exact one-of-each generation triplet",
      table[5][0] == (1, 1, 1))
check("G3d cumulative counts equalize every three levels (j = 5/2, 11/2, ...)",
      len(set(table[5][1])) == 1 and len(set(table[11][1])) == 1)

# ---------------- G4: McKay / affine E6 ---------------------------------------
A = np.array([[int(round(ip(chi["2"] * chi[a], chi[b]).real)) for b in names] for a in names])
nbrs = {a: {names[j] for j in range(7) if A[i, j]} for i, a in enumerate(names)}
check("G4 tensoring with V_{1/2} gives the affine E6 graph: arms 1-2-3, 1'-2'-3, 1''-2''-3",
      (A == A.T).all() and A.max() == 1 and np.trace(A) == 0
      and nbrs["3"] == {"2", "2p", "2pp"} and nbrs["2"] == {"1", "3"}
      and nbrs["2p"] == {"1p", "3"} and nbrs["2pp"] == {"1pp", "3"}
      and nbrs["1"] == {"2"} and nbrs["1p"] == {"2p"} and nbrs["1pp"] == {"2pp"})

# ---------------- G5: outer Z2 generation swap --------------------------------
s = (q1 + qi) / np.sqrt(2)                                   # in 2O \ 2T
normalizes = all(key(s @ g @ s.conj().T) in Gk for g in G)
swap = all((z3label(s @ g @ s.conj().T) + z3label(g)) % 3 == 0 for g in G)
outer = key(s) not in Gk
check("G5 conjugation by (1+i)/sqrt2 normalizes 2T, is outer, and maps label -> -label:"
      " fixes 2, swaps 2' <-> 2''", normalizes and outer and swap)

npass = sum(checks)
print(f"\nSC322 audit: {npass}/{len(checks)}")
print("Verdict: the fermionic flat sectors of pi_1(Sigma^3) = 2T are exactly the")
print("three spinorial 2-dim irreps -- a forced Z3 flavour triplication, with a")
print("geometric Z2 (Out 2T) swapping the twisted pair and fixing 2. Levels are")
print("not automatically threefold: the first exact triplet is j = 5/2, and")
print("cumulative counts equalize every three levels. 'Exactly three light")
print("families' therefore reduces to (i) the diagonal lift of 2T to the total")
print("spin bundle of Y^14 (selects the spinorial sectors) and (ii) a level-")
print("selection statement in the reduction.")
