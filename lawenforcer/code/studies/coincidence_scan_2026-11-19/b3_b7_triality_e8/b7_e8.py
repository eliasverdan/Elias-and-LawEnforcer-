# -*- coding: utf-8 -*-
"""
CHECK B7 (coincidence scan, 19 Nov 2026): E8 > so(10) + sl(4), 248 = (45,1)+(1,15)+(10,6)+(16,4)+(16b,4b),
as an origin of a family index.

PRE-REGISTRATION (written before the first run)
  E1  E8(8) contains so(6,4) + su(2,2) (through so(8,8)); E8(-24) contains so(6,4) + su(4) (through so(12,4)).
      No other real form of sl(4) occurs as the centraliser of so(6,4): not sl(4,R), su*(4), su(3,1).  expect TRUE
      (script: all inner involutions with a shared compact Cartan; hand: the reality type of the 128 of so(p,q)
       excludes the odd and the (10,6)-type cases)
  E2  The compact E8 contains no so(6,4) (trivial).                                                     expect TRUE
  E3  In every case the 128 spinor part is (16,4) + (16bar,4bar), 64 + 64 weights, closed under negation:
      four families and four mirror families. Vector-like.                                               expect TRUE
  E4  su(4) -> su(3)+u(1): 4 = 3(-1/2) + 1(+3/2) (some normalisation); the one differs from the three only by
      that u(1) charge, which a declared adjoint must select.                                             expect TRUE
  E5  In E8(8) the family algebra su(2,2) = so(4,2) is non-compact and contains a Lorentz algebra, under which
      the 4 is a Dirac spinor (2,1)+(1,2): not a family label commuting with Lorentz.                     expect TRUE
  VERDICT expected: E8-VECTORLIKE.
"""
import itertools, collections
from fractions import Fraction as Fr
import numpy as np

checks = []
def chk(name, ok):
    checks.append((name, bool(ok))); print(("   [PASS] " if ok else "   [FAIL] ") + name)

# roots of E8 in the so(16) basis, stored doubled (integers)
roots = []
for i, j in itertools.combinations(range(8), 2):
    for si in (2, -2):
        for sj in (2, -2):
            r = [0] * 8; r[i] = si; r[j] = sj; roots.append(tuple(r))
for s in itertools.product((1, -1), repeat=8):
    if sum(1 for x in s if x < 0) % 2 == 0: roots.append(tuple(s))
print("1. E8 roots:", len(roots), " (112 of so(16) + 128 spinor); dim = 8 +", len(roots))
chk("240 roots, closed under negation, all of norm 2", len(roots) == 240 and all(tuple(-x for x in r) in set(roots) for r in roots)
    and all(sum(x * x for x in r) == 8 for r in roots))
D5 = [r for r in roots if all(x in (0, 2, -2) for x in r) and all(r[i] == 0 for i in (5, 6, 7))]
A3 = [r for r in roots if all(x in (0, 2, -2) for x in r) and all(r[i] == 0 for i in range(5))]
V60 = [r for r in roots if all(x in (0, 2, -2) for x in r) and any(r[i] for i in range(5)) and any(r[i] for i in (5, 6, 7))]
SP = [r for r in roots if abs(r[0]) == 1]
S_a = [r for r in SP if sum(1 for x in r[:5] if x < 0) % 2 == 0]
S_b = [r for r in SP if sum(1 for x in r[:5] if x < 0) % 2 == 1]
print("   under D5 (coordinates 1-5) + D3 = A3 (coordinates 6-8):  D5 roots %d, A3 roots %d, mixed vector %d, spinor %d = %d + %d"
      % (len(D5), len(A3), len(V60), len(SP), len(S_a), len(S_b)))
chk("248 = (45,1) + (1,15) + (10,6) + 64 + 64", (len(D5) + 5, len(A3) + 3, len(V60), len(S_a), len(S_b)) == (45, 15, 60, 64, 64))
w16 = sorted(set(r[:5] for r in S_a)); w4 = sorted(set(r[5:] for r in S_a))
w16b = sorted(set(r[:5] for r in S_b)); w4b = sorted(set(r[5:] for r in S_b))
chk("the first 64 is (16) x (4): 16 so(10) weights times 4 su(4) weights, full product", len(w16) == 16 and len(w4) == 4 and
    set(S_a) == set(a + b for a in w16 for b in w4))
chk("the second 64 is the NEGATIVE of the first: (16bar, 4bar)", set(S_b) == set(tuple(-x for x in r) for r in S_a))
chk("16 and 16bar are different weight sets; 4 and 4bar are different weight sets", set(w16).isdisjoint(w16b) and set(w4).isdisjoint(w4b))
print("   weights of the 4 (doubled):", w4, "  of the 4bar:", w4b)
print("   E3: fermionic part of the 248 = (16,4) + (16bar,4bar): 4 families of one so(10) chirality and 4 of the other")

# ------------------------------------------------------------------------------------------------------------------
print("\n2. Real forms with a compact Cartan shared with D5 + A3: theta = Ad exp(i pi h), root alpha compact iff alpha(h) even")
def form_E8(nk):   return {248: "E8 compact", 136: "E8(-24)", 120: "E8(8)"}.get(nk, "?%d" % nk)
def form_D5(nk):   return {45: "so(10)", 29: "so(8,2)", 21: "so(6,4)", 25: "so*(10)"}.get(nk, "?%d" % nk)
def form_A3(nk):   return {15: "su(4)", 9: "su(3,1)", 7: "su(2,2)"}.get(nk, "?%d" % nk)
table = collections.Counter(); example = {}
def run(h2):       # h2 = 2h, integer vector; alpha(h) = (r . h2)/4 with r doubled
    vals = [sum(a * b for a, b in zip(r, h2)) for r in roots]
    if any(v % 4 for v in vals): return None
    even = lambda rs: sum(1 for r in rs if (sum(a * b for a, b in zip(r, h2)) // 4) % 2 == 0)
    key = (form_E8(8 + even(roots)), form_D5(5 + even(D5)), form_A3(3 + even(A3)))
    # how the (16,4) weights split between k and p
    key2 = key + (even(S_a), len(S_a) - even(S_a), even(V60), len(V60) - even(V60))
    table[key2] += 1; example.setdefault(key2, h2)
    return key
nvalid = 0
for h in itertools.product((0, 2, 4), repeat=8):          # integer h with entries 0,1,2
    if run(h) is not None: nvalid += 1
for h in itertools.product((1, -1, 3), repeat=8):         # half-integer h with entries +-1/2, 3/2
    if run(h) is not None: nvalid += 1
print("   valid h (E8 lattice points, entries in {0,1,2} or {+-1/2, 3/2}):", nvalid, " (covers all 256 classes of lattice mod 2 lattice)")
print("   %-12s %-9s %-9s  (16,4): compact/non-compact   (10,6): compact/non-compact   count   example 2h" % ("E8 form", "D5 form", "A3 form"))
for key in sorted(table):
    print("   %-12s %-9s %-9s  %14d / %-12d %14d / %-12d %6d   %s" % (key[0], key[1], key[2], key[3], key[4], key[5], key[6], table[key], example[key]))
combos = set(k[:3] for k in table)
chk("no unidentified real form in the table", not any("?" in "".join(k) for k in combos))
so64 = sorted(k for k in combos if k[1] == "so(6,4)")
print("   rows with so(6,4):", so64)
chk("E1a so(6,4) + su(2,2) occurs in E8(8) and so(6,4) + su(4) in E8(-24); nothing else with so(6,4) (compact-Cartan cases)",
    set(so64) == {("E8(-24)", "so(6,4)", "su(4)"), ("E8(8)", "so(6,4)", "su(2,2)")})
chk("E2  the compact form contains only so(10) + su(4)", set(k for k in combos if k[0] == "E8 compact") == {("E8 compact", "so(10)", "su(4)")})
chk("    su(3,1) never accompanies so(6,4) (it comes with so*(10) only)",
    all(k[1] == "so*(10)" for k in combos if k[2] == "su(3,1)") and len([k for k in combos if k[2] == "su(3,1)"]) > 0)

# ------------------------------------------------------------------------------------------------------------------
print("\n3. Centralisers without a shared compact Cartan: so(6,4) + so(r,s), r + s = 6, inside a real D8 = so(6+r, 4+s)")
print("   [H] a conjugation preserving D5 + A3 preserves (10,6), the only 60-dimensional component, hence D8; inside so*(16) the 10")
print("       is quaternionic, giving so*(10), not so(6,4); so the D8 is so(p,q) and must carry a REAL 128 for 120 + 128 to close.")
def spinor_type(p, q):          # half-spinor of so(p,q), p+q = 16: real if p-q = 0 mod 8, quaternionic if 4, complex if 2, 6
    d = (p - q) % 8
    return {0: "real", 4: "quaternionic", 2: "complex", 6: "complex"}.get(d, "odd: the two half-spinors are conjugate (complex)")
known = {(8, 8): "E8(8)", (12, 4): "E8(-24)", (4, 12): "E8(-24)", (16, 0): "E8(8) [as k] / compact", (0, 16): "compact"}
names = {(6, 0): "su(4)", (0, 6): "su(4)", (4, 2): "su(2,2)", (2, 4): "su(2,2)", (5, 1): "su*(4)", (1, 5): "su*(4)", (3, 3): "sl(4,R)"}
allowed = []
for r in range(7):
    s = 6 - r; p, q = 6 + r, 4 + s
    t = spinor_type(p, q)
    ok = (t == "real")
    print("   so(6,4) + so(%d,%d) = so(6,4) + %-8s in so(%2d,%2d): 128 is %-55s -> %s" %
          (r, s, names[(r, s)], p, q, t, ("allowed, " + known.get((p, q), "?")) if ok else "excluded"))
    if ok: allowed.append((names[(r, s)], known.get((p, q))))
chk("E1b by reality of the 128: only su(2,2) [E8(8)] and su(4) [E8(-24)]; sl(4,R), su*(4) and so(6,10) excluded",
    sorted(allowed) == [("su(2,2)", "E8(8)"), ("su(4)", "E8(-24)")])
print("   cross-check of the rule against section 2: so(8,8) and so(12,4) are the only so(even,even) forms of D8 found there:")
d8 = collections.Counter()
D8r = [r for r in roots if abs(r[0]) != 1]
for h in itertools.product((0, 2, 4), repeat=8):
    vals = [sum(a * b for a, b in zip(r, h)) for r in roots]
    if any(v % 4 for v in vals): continue
    nk8 = 8 + sum(1 for r in D8r if (sum(a * b for a, b in zip(r, h)) // 4) % 2 == 0)
    nk = 8 + sum(1 for v in vals if (v // 4) % 2 == 0)
    d8[(form_E8(nk), {120: "so(16)", 92: "so(14,2)", 72: "so(12,4)", 60: "so(10,6)", 56: "so(8,8)", 64: "so*(16)"}.get(nk8, "?%d" % nk8))] += 1
print("  ", dict(d8))
chk("    integer h: D8 forms are so(16), so(12,4), so(8,8) only (no so(14,2), no so(10,6))",
    set(v for (_, v) in d8) <= {"so(16)", "so(12,4)", "so(8,8)"})

# ------------------------------------------------------------------------------------------------------------------
print("\n4. The 3 + 1 splitting of the family index")
u = (1, 1, 1)
ch4 = sorted(Fr(sum(a * b for a, b in zip(w, u)), 2) for w in w4)
print("   u(1) = (1,1,1) on coordinates 6-8 (commutes with an su(3)); charges on the 4:", [str(c) for c in ch4])
chk("E4 4 = 3 + 1 under su(3) + u(1): three equal charges and one different", len(set(ch4)) == 2 and sorted(collections.Counter(ch4).values()) == [1, 3])
# su(2,2): compact part s(u(2)+u(2)); 4 = 2 + 2 under it; a 3+1 split needs su(2,1)+u(1) (non-compact) or su(3)+u(1) (not inside)
h_e8_8 = example[[k for k in table if k[:3] == ("E8(8)", "so(6,4)", "su(2,2)")][0]]
par4 = collections.Counter((sum(a * b for a, b in zip(w, h_e8_8[5:])) // 4) % 2 for w in w4)   # w.h = (2w.2h)/4; run0 divided by 2 (test bug)
print("   E8(8) case, example 2h =", h_e8_8, ": grading of the 4 under the Cartan involution restricted to su(2,2):", dict(par4))
chk("E5a in the su(2,2) case the 4 splits 2 + 2 under the maximal compact s(u(2)+u(2)), not 3 + 1", sorted(par4.values()) == [2, 2])
# explicit: 4 of su(2,2) restricted to so(3,1) in so(4,2) is a Dirac spinor. Build Cl(4,2) chiral spinor.
s1 = np.array([[0, 1.0], [1, 0]]); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0, -1]); I2 = np.eye(2)
E6g = [np.kron(np.kron(s1, I2), I2), np.kron(np.kron(s2, I2), I2), np.kron(np.kron(s3, s1), I2),
       np.kron(np.kron(s3, s2), I2), np.kron(np.kron(s3, s3), s1), np.kron(np.kron(s3, s3), s2)]
sgn = [1, 1, 1, 1, -1, -1]                               # signature (4,2); indices 0,1,2 space, 4 time for the Lorentz so(3,1); 3 and 5 extra
G6 = [g if sg > 0 else 1j * g for g, sg in zip(E6g, sgn)]
chk("    Cl(4,2) relations", all(np.allclose(G6[a] @ G6[b] + G6[b] @ G6[a], 2 * (sgn[a] if a == b else 0) * np.eye(8)) for a in range(6) for b in range(6)))
ch = np.eye(8, dtype=complex)
for g in G6: ch = ch @ g
ch = ch / np.sqrt((ch @ ch)[0, 0])
w, v = np.linalg.eig(ch); U4 = np.linalg.qr(v[:, np.real(w) > 0.5])[0]
lor_idx = [0, 1, 2, 4]
gens = {(a, b): U4.conj().T @ (0.5 * G6[a] @ G6[b]) @ U4 for a in lor_idx for b in lor_idx if a < b}
J = [gens[(1, 2)], -gens[(0, 2)], gens[(0, 1)]]; K = [gens[(0, 4)], gens[(1, 4)], gens[(2, 4)]]
J2 = -sum(x @ x for x in J)
A = [(J[i] + 1j * K[i]) / 2 for i in range(3)]; B = [(J[i] - 1j * K[i]) / 2 for i in range(3)]
A2 = np.sort(np.round(np.real(np.linalg.eigvals(-sum(x @ x for x in A))), 6)); B2 = np.sort(np.round(np.real(np.linalg.eigvals(-sum(x @ x for x in B))), 6))
print("   4 of su(2,2) = chiral spinor of so(4,2), restricted to an so(3,1): J^2 eigenvalues", np.round(np.real(np.linalg.eigvals(J2)), 4))
print("   Casimirs of the two sl(2) factors (a(a+1), b(b+1)):", A2, B2)
chk("E5b under so(3,1) in su(2,2) the 4 is (1/2,0) + (0,1/2), a Dirac spinor: the 'family' index carries Lorentz spin",
    np.allclose(A2, [0, 0, 0.75, 0.75]) and np.allclose(B2, [0, 0, 0.75, 0.75]) and np.allclose(np.real(np.linalg.eigvals(J2)), 0.75))

print("\nSUMMARY: %d checks, %d pass" % (len(checks), sum(o for _, o in checks)))
for nm, o in checks:
    if not o: print("   FAILED:", nm)
