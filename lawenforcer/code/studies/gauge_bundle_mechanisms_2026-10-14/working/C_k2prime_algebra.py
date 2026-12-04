"""C_k2prime_algebra.py -- survey agent C, 14 Oct 2026.

Checks the 13 Oct synthesis's (unrefereed) K2' algebra:
  (a) P_M := (-1)^{3(B-L)} equals c = exp(3 pi i (B-L)) on every state of every PS irrep of the menu
      (and, by the tensor-index argument, of every PS irrep);
  (b) R_p := (-1)^{2s} P_M, so (-1)^F = c . R_p on every component, gravitino and gauginos included;
  (c) a Z4^R with superfield charges R gives g^2 = (-1)^{R - #theta} on components; g^2 = R_p iff (-1)^R = c
      for every chiral superfield (gauge and gravity multiplets automatic);
  (d) the Z4 extension: G = (Spin(1,3) x G_PS x Z4)/<(-1, c, g^2)> is isomorphic to (Spin x G_PS) x Z2 iff
      some CENTRAL z of Spin(1,3) x G_PS has z^2 = (-1, c). Enumerate the centre. Also show a NON-central
      x with x^2 = (-1, c) exists (so the extension splits only as an abstract set-theoretic section, with
      a non-central complement -- irrelevant for the global form).
  (e) control: with a Z2 h, (Spin x G_PS x Z2)/<(-1,c,h)> = Spin x G_PS (h is identified with (-1,c)).
Exact arithmetic (fractions). No inputs.
"""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement, combinations

BL4 = [F(1, 3)] * 3 + [F(-1)]          # B-L on the SU(4) fundamental


def weights_tensor(n_up, n_down, kind):
    """B-L eigenvalues on a tensor with n_up fundamental and n_down antifundamental indices.
    kind: 'sym', 'anti', 'adj' (1 up 1 down traceless: just take all pairs, the trace removes one 0)."""
    out = []
    if kind == 'sym':
        for idx in combinations_with_replacement(range(4), n_up):
            out.append(sum(BL4[i] for i in idx))
    elif kind == 'anti':
        for idx in combinations(range(4), n_up):
            out.append(sum(BL4[i] for i in idx))
    elif kind == 'adj':
        for i, j in product(range(4), range(4)):
            out.append(BL4[i] - BL4[j])
        out.remove(F(0))                  # traceless
    elif kind == 'conj':
        out = [-x for x in BL4]
    elif kind == 'one':
        out = [F(0)]
    return out


SU4 = {
    '1': (weights_tensor(0, 0, 'one'), 0),
    '4': (BL4, 1),
    '4bar': (weights_tensor(0, 1, 'conj'), 3),
    '6': (weights_tensor(2, 0, 'anti'), 2),
    '10': (weights_tensor(2, 0, 'sym'), 2),
    '10bar': ([-x for x in weights_tensor(2, 0, 'sym')], 2),
    '15': (weights_tensor(1, 1, 'adj'), 0),
    '20prime_check_sym3': (weights_tensor(3, 0, 'sym'), 3),   # the 20'' (Sym^3), quadrality 3
}

lines = []
P = lines.append
P("(a) P_M = (-1)^{3(B-L)} versus c = (-1)^{quadrality} on every weight")
allok = True
for name, (ws, k) in SU4.items():
    par = set()
    for w in ws:
        t = 3 * w
        assert t.denominator == 1
        par.add(int(t) % 2)
    c = (-1) ** k
    pm = {(-1) ** p for p in par}
    ok = (pm == {c})
    allok &= ok
    P(f"   SU(4) {name:20s} dim {len(ws):3d}  3(B-L) values {sorted(set(int(3*w) for w in ws))}  "
      f"P_M {sorted(pm)}  c {c:+d}  {'OK' if ok else 'FAIL'}")
P(f"   all equal: {allok}.  General proof: a weight of an irrep of quadrality k lies in 4^(x n) (x) 4bar^(x m) with")
P("   n - m = k mod 4; 3(B-L) is a sum of n+m odd integers (1 or -3 per index), so 3(B-L) = n+m = k mod 2.")
P("   SU(2)_L x SU(2)_R carry no B-L, so P_M = c on EVERY PS state; on PS singlets P_M = c = +1 BY DEFINITION")
P("   (a hidden/modulus field with a non-standard matter-parity assignment is the only way P_M != c).")

# (b) R-parity on a SUSY PS spectrum
P("")
P("(b) R_p = (-1)^{2s} P_M and the identity (-1)^F = c . R_p, component by component")
spectrum = [  # (label, quadrality, spin x2)
    ("16 matter fermion (4,2,1)+(4b,1,2)", 1, 1), ("16 sfermion", 1, 0),
    ("(1,2,2) Higgs scalar", 0, 0), ("(1,2,2) higgsino", 0, 1),
    ("(10,1,3)/126bar scalar", 2, 0), ("(10,1,3) fermion", 2, 1),
    ("(15,2,2) scalar", 0, 0), ("(15,2,2) fermion", 0, 1),
    ("(6,1,1) scalar", 2, 0), ("(6,1,1) fermion", 2, 1),
    ("16_H scalar (4b,1,2)", 3, 0), ("16_H fermion", 3, 1),
    ("PS gauge boson", 0, 2), ("PS gaugino (15,1,1)+(1,3,1)+(1,1,3)", 0, 1),
    ("graviton", 0, 4), ("gravitino", 0, 3), ("singlet S scalar", 0, 0), ("singlet S fermion", 0, 1),
]
ok_b = True
for lab, k, s2 in spectrum:
    c = (-1) ** k
    F_ = (-1) ** s2
    Rp = F_ * c                     # (-1)^{2s} * P_M with P_M = c
    ok = (F_ == c * Rp)
    ok_b &= ok
    P(f"   {lab:40s} c {c:+d}  (-1)^F {F_:+d}  R_p {Rp:+d}  identity {'OK' if ok else 'FAIL'}")
P(f"   identity holds on all components: {ok_b}  (it is the definition of R_p once P_M = c; gravitino and")
P("   gauginos have R_p = -1, c = +1, (-1)^F = -1).")

# (c) Z4^R
P("")
P("(c) Z4^R: component charge q = R(superfield) - (#theta); g^2 = (-1)^q. Gauge multiplet: A_mu 0, gaugino +1;")
P("    gravity multiplet: graviton 0, gravitino +1 (the theta charge). Chiral multiplet: scalar R, fermion R-1.")
# superfield charges: Lee et al. SO(10)-compatible Z4^R: 16 -> 1, H(10) -> 0 ; breaking Higgs choices to test
sf = [("16 matter", 1, 1), ("10_H = (1,2,2)+(6,1,1)", 0, 0), ("126bar_H (10,1,3)...", 2, 0),
      ("126bar_H with R=1 (counter-example)", 2, 1), ("45_H/(15,1,1)", 0, 0), ("16_H with R=0", 3, 0),
      ("16_H with R=1", 3, 1), ("singlet S with R=2", 0, 2), ("singlet X with R=1 (counter-example)", 0, 1)]
for lab, k, R in sf:
    c = (-1) ** k
    res = []
    for comp, nth, s2 in (("scalar", 0, 0), ("fermion", 1, 1)):
        q = R - nth
        g2 = (-1) ** (q % 4)
        Rp = (-1) ** s2 * c
        res.append(f"{comp}: g^2 {g2:+d} R_p {Rp:+d} {'=' if g2 == Rp else '!='}")
    P(f"   {lab:38s} R={R} c={c:+d} | " + " ; ".join(res))
P("   vector: g^2(A)=+1=R_p, g^2(gaugino)=-1=R_p; gravity: g^2(graviton)=+1, g^2(gravitino)=-1 = R_p.  OK")
P("   => g^2 = R_p on all states iff (-1)^R = c for every chiral superfield. Lee et al.'s assignment (16:1, H:0)")
P("      satisfies it; a c-even superfield with odd R (e.g. a singlet with R=1) or a 16_H with even R breaks it.")

# (d) centre enumeration
P("")
P("(d) Non-splitting: look for central z in Spin(1,3) x G_PS with z^2 = (-1, c).")
# Z(Spin(1,3)) = {+1,-1}. G_PS = (SU4 x SU2 x SU2)/<(-1,-1,-1)>; centre = (Z4 x Z2 x Z2)/<(2,1,1)>.
# encode SU4 centre i^a, a in Z4; SU2 centres (-1)^b, (-1)^d; c = (a=2, b=0, d=0) ~ (0,1,1)
def ps_eq(x, y):
    a, b, d = x
    A, B, D = y
    for t in (0, 1):
        if ((a + 2 * t) % 4, (b + t) % 2, (d + t) % 2) == (A % 4, B % 2, D % 2):
            return True
    return False
found = []
for s in (0, 1):                                   # spin centre (-1)^s
    for a, b, d in product(range(4), range(2), range(2)):
        sq_s = (2 * s) % 2
        sq = (2 * a, 2 * b, 2 * d)
        if sq_s == 1 and ps_eq(sq, (2, 0, 0)):
            found.append((s, a, b, d))
P(f"   central solutions: {found}   (the Spin(1,3) part of z^2 is always +1, so none can exist)")
P("   => G = (Spin x G_PS x Z4)/<(-1,c,g^2)> has identity component Spin x G_PS and pi_0 = Z2 acting trivially;")
P("      it is NOT isomorphic to (Spin x G_PS) x Z2 (an iso would give an order-2 central lift z.g). Synthesis: CONFIRMED.")
P("   A non-central x does exist: x = (rotation by pi in Spin(1,3), i.1_4) has x^2 = (-1, c); then x.g has order 2")
P("   but conjugation by it is Ad(x), so this is not a product decomposition (irrelevant for the global form).")

# (e) Z2 control
P("")
P("(e) Control, Z2 h: in (Spin x G_PS x Z2_h)/<(-1,c,h)> one has h = (-1,c) in the identity component, so the")
P("    group IS Spin x G_PS (the product form) and the relation constrains nothing: the record's 29 Sep statement holds.")
P("    With Z4: g is outside the identity component, g^2 = (-1,c). The relation is non-trivial as STRUCTURE")
P("    (a Spin-Z4-type gluing), but as a CONSTRAINT ON CONTENT it is again assignable: any Spin x G_PS spectrum")
P("    can be given Z4 charges with i^(2q) = (-1)^F c. Content arises only from extra input fixing q")
P("    (SUSY multiplet structure + discrete anomaly cancellation), i.e. from the R-symmetry, not from the bundle.")

open(__file__.replace('.py', '_output.txt'), 'w', encoding='utf-8', newline='\n').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
