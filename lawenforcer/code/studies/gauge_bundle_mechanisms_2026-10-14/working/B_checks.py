"""B_checks.py -- small group-theory checks for survey agent B (14 Oct 2026).

(1) Which U(1)_X = a(B-L) + bY (a,b rational) give an element acting as -1 on every SM Weyl fermion
    (incl. nu^c) and +1 on the Higgs doublet and on a Delta(B-L)=2 Majorana carrier?  (the "B-L alone
    would do" claim of CGB §4 item 1 / RS l.1467-1472).
(2) In G_PS = (SU4 x SU2L x SU2R)/<(-1,-1,-1)>, the element z = (i*1_4, 1, -1) acts as i on the whole 16
    and z^2 = c = (-1_4,1,1): the Spin(10) centre Z4 sits in G_PS, so G_F contains a Spin x_{Z2} Z4
    (Garcia-Etxebarria--Montero) substructure.  Z16 count for one 16: 16 Weyl of charge 1 -> 16 mod 16 = 0.
(3) Pin+/Pin- collapse: J = real antisymmetric 4x4 with J^2 = -1, det J = 1, so J in SU(4), C4(J) = conj(J) = J,
    J^2 = -1_4 = c.  If r is a reflection with r^2 = s (s = +-1 in Pin) and r acts on G_PS by C4, then
    (rJ)^2 = r^2 J^2 = s*c, and c = (-1)^F in G_F, so Pin+ x_{Z2} G and Pin- x_{Z2} G structures are
    interchanged by r -> rJ.
(4) Discrete Z2 h with h = (-1)^F: (Spin x Z2)/<(-1,-1)> is isomorphic to Spin (no gain), while a connected
    group containing c gives a spin^c-type structure (S^1_p bounds a disc with flux).
"""
from fractions import Fraction as F
import itertools
import numpy as np

# (1) SM Weyl fermions (all left-handed), with (B-L, Y)
fermions = {
    "Q":   (F(1, 3), F(1, 6)),
    "u^c": (F(-1, 3), F(-2, 3)),
    "d^c": (F(-1, 3), F(1, 3)),
    "L":   (F(-1), F(-1, 2)),
    "e^c": (F(1), F(1)),
    "nu^c": (F(1), F(0)),
}
bosons = {"H": (F(0), F(1, 2)), "Delta_BL2 (nu^c nu^c)": (F(-2), F(0))}

print("(1) exp(i*pi*X) with X = a(B-L) + bY: need X odd integer on fermions, even integer on bosons")
hits = []
for a2 in range(-12, 13):
    for b2 in range(-12, 13):
        a, b = F(a2, 2), F(b2, 2)
        Xf = {k: a * bl + b * y for k, (bl, y) in fermions.items()}
        Xb = {k: a * bl + b * y for k, (bl, y) in bosons.items()}
        if all(x.denominator == 1 and x.numerator % 2 != 0 for x in Xf.values()) and \
           all(x.denominator == 1 and x.numerator % 2 == 0 for x in Xb.values()):
            hits.append((a, b, Xf))
print(f"   solutions with a,b in (1/2)Z, |a|,|b|<=6: {len(hits)}")
for a, b, Xf in hits[:12]:
    print(f"   a={a}, b={b}:", {k: str(v) for k, v in Xf.items()})
print("   every solution has a != 0 (b alone, i.e. hypercharge, never works):",
      all(a != 0 for a, b, _ in hits))
ok_BL = any(a == 3 and b == 0 for a, b, _ in hits)
print("   3(B-L) itself (a=3,b=0) is a solution:", ok_BL)
# without nu^c: does any U(1) work with b only (Y)?  (RS l.1467: no element of G_SM)
print("   pure Y (a=0) solutions:", [h for h in hits if h[0] == 0])

# (2) Z4 centre element of Spin(10) inside G_PS
print("\n(2) z = (i*1_4, 1_L, -1_R) on the 16 = (4,2,1)+(4bar,1,2)")
z4, zL, zR = 1j, 1, -1
on_421 = z4 * zL
on_4b12 = np.conj(z4) * zR
print("   phase on (4,2,1):", on_421, " on (4bar,1,2):", on_4b12)
print("   z^2 = (", z4 ** 2, ",", zL ** 2, ",", zR ** 2, ") = c=(-1_4,1,1):", (z4 ** 2, zL ** 2, zR ** 2) == (-1, 1, 1))
print("   Z16 count for N_gen copies of 16 Weyl of Z4-charge 1: (16*N_gen) mod 16 =",
      [(16 * n) % 16 for n in range(1, 5)], " -> no constraint on N_gen")

# (3) Pin+/Pin- collapse via a real SU(4) element squaring to -1
print("\n(3) real J in SU(4) with J^2 = -1")
Jb = np.array([[0, 1], [-1, 0]], dtype=float)
J = np.kron(np.eye(2), Jb)
print("   J real:", np.isrealobj(J), " det J =", round(np.linalg.det(J), 12),
      " J^2 = -1:", np.allclose(J @ J, -np.eye(4)), " J unitary:", np.allclose(J @ J.T, np.eye(4)))
print("   so (rJ)^2 = r^2 * c  ->  Pin+ <-> Pin- once (-1)^F = c is gauge")

# (4) discrete Z2: (Spin x Z2)/<(-1,-1)> ~ Spin.  Model Spin by its centre {+1,-1} only (enough for the iso).
print("\n(4) (Z2_spin x Z2_h)/<(-1,-1)>: classes")
elems = list(itertools.product([1, -1], [1, -1]))
classes = {}
for g, h in elems:
    key = frozenset({(g, h), (-g, -h)})
    classes[key] = True
print("   number of classes:", len(classes), "(= |centre of Spin|: the map g -> [(g,1)] is onto, so the quotient is Spin)")
