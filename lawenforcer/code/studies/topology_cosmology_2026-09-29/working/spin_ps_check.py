"""Spin-PS global structure: exploratory check for the 29 Sep scoping note (NOT a frozen protocol).

Claims checked (arithmetic on weights; the Clifford facts are standard and restated in the note):
 1. One family is the Majorana-Weyl module (2,16) + (2bar,16bar) of Spin(1,3) x Spin(6,4) inside Spin(7,7), so the group
    acting is (Spin(1,3) x Spin(6,4))/<(-1,-1)>.  With the majorant, Spin(6) x Spin(4) -> Spin(6,4) has kernel
    <(-1,-1)>, so PS = (SU(4) x SU(2)_L x SU(2)_R)/<(-1,-1,-1)> and the total structure group is
    G_F = (Spin(1,3) x PS)/<(-1_Lor, c)>, c = [(-1_4, 1, 1)] = [(1, -1_L, -1_R)].
 2. c acts on every fermion as -1 and equals exp(3 pi i (B-L)) on the 4 of SU(4) (matter parity).
 3. Admissible fields: Lorentz tensors need c = +1 (even SU(4) quadrality, equivalently 2I_L + 2I_R even); Lorentz
    spinors need c = -1.  The NCG menu is admissible; a Lorentz-scalar (4bar,1,2) is not.
 4. The SM group alone admits no element acting as -1 on every SM fermion (with or without nu^c): no spin-G_SM
    structure of this kind; PS has one canonically.
 5. Vacuum stabilisers: c fixes the (10,1,3) vev and the rank-one S = X X^T, but flips a single-valued X; c is not in
    G_SM (it acts as -1 on nu^c).  So H = G_SM x Z2 for the admissible carriers (Z2 strings), H = G_SM for an elementary X.
"""
import cmath
import itertools
import math
from fractions import Fraction as Fr

OMEGA = cmath.exp(2j * math.pi / 3)

# PS irreps: (SU(4) dimension label, quadrality (N-ality mod 4), 2 I_L, 2 I_R)
PS_IRREPS = {
    '1': 0, '4': 1, '4bar': 3, '6': 2, '10': 2, '10bar': 2, '15': 0, '20p': 0,
}


def c_parity(su4, twoIL, twoIR):
    """Eigenvalue of (-1_4, 1, 1) and of (1, -1_L, -1_R) on (su4, 2I_L+1, 2I_R+1)."""
    q = PS_IRREPS[su4]
    a = (-1) ** q                       # -1_4 acts as i^(2q) = (-1)^q on an N-ality-q irrep
    b = (-1) ** (twoIL + twoIR)         # (-1_L, -1_R)
    return a, b


FIELDS = [
    # name, su4, 2I_L, 2I_R, twice Lorentz spin, role
    ('Q_L-type fermion (4,2,1)', '4', 1, 0, 1, 'fermion'),
    ('F^c fermion (4bar,1,2)', '4bar', 0, 1, 1, 'fermion'),
    ('gauge SU(4) (15,1,1)', '15', 0, 0, 2, 'gauge'),
    ('gauge SU(2)_L (1,3,1)', '1', 2, 0, 2, 'gauge'),
    ('gauge SU(2)_R (1,1,3)', '1', 0, 2, 2, 'gauge'),
    ('bidoublet (1,2,2)', '1', 1, 1, 0, 'NCG menu'),
    ('(15,2,2)', '15', 1, 1, 0, 'NCG menu'),
    ('Delta_R (10,1,3)  [DIP M2]', '10', 0, 2, 0, 'NCG menu'),
    ('Delta_L (10,3,1)', '10', 2, 0, 0, 'NCG menu (with P)'),
    ('(6,1,1)', '6', 0, 0, 0, 'NCG menu (Sym^2 C^8)'),
    ('Sigma (15,1,1)', '15', 0, 0, 0, 'declared extension'),
    ('T_R (1,1,3)', '1', 0, 2, 0, 'declared extension (Test J / M)'),
    ('X_R (4bar,1,2) scalar  [DIP V-M3, Test M]', '4bar', 0, 1, 0, 'cone carrier as an elementary boson'),
    ('X_L (4,2,1) scalar  [Test M]', '4', 1, 0, 0, 'parity partner'),
]


def part1():
    print('1-3. Admissibility under G_F = (Spin(1,3) x PS)/<(-1_Lor, c)>')
    print('   %-44s %-6s %-6s %-6s %-10s %s' % ('field', '2s', 'c', 'c_LR', 'admissible', 'role'))
    for name, su4, tl, tr, two_s, role in FIELDS:
        a, b = c_parity(su4, tl, tr)
        assert a == b, 'not a PS representation: %s' % name       # PS reps have (-1,-1,-1) = 1
        lor = (-1) ** two_s                                         # -1_Lor on a spin-s field
        ok = (lor * a == 1)
        print('   %-44s %-6d %-6d %-6d %-10s %s' % (name, two_s, a, b, 'yes' if ok else 'NO', role))
    print('   -> every NCG inner fluctuation (End(H_F), bilinear in the 16s) has c = +1; a Lorentz-scalar in an')
    print('      odd-quadrality rep (the (4bar,1,2) carrier) is not a section of any G_F-associated bundle.')


def part2():
    print('2. c = -1_4 versus exp(3 pi i (B-L)) on the 4 of SU(4) (B-L = 1/3 quarks, -1 lepton)')
    for lab, bl in (('quark', Fr(1, 3)), ('lepton', Fr(-1))):
        ph = cmath.exp(3j * math.pi * float(bl))
        print('   %-6s B-L = %-5s exp(3 pi i (B-L)) = %+.3f%+.3fi' % (lab, bl, ph.real, ph.imag))
    print('   -> exp(3 pi i (B-L)) = -1_4 = c: matter parity (-1)^{3(B-L)} is the gauge element identified with (-1)^F.')


def part4():
    print('4. SM centre elements (omega^a 1_3, s 1_2, e^{i theta Y}) acting as -1 on every SM fermion?')
    # hypercharges in units of 1/6; SM Weyl fermions: (triality, 2j, 6Y)
    reps = dict(Q=(1, 1, 1), uc=(-1, 0, -4), dc=(-1, 0, 2), L=(0, 1, -3), ec=(0, 0, 6), nuc=(0, 0, 0))
    found = {True: [], False: []}
    for with_nu in (False, True):
        names = [k for k in reps if with_nu or k != 'nuc']
        for a in range(3):
            for s in (1, -1):
                for k in range(144):                     # Y in Z/6, so e^{i theta Y} has period 12 pi on SM reps;
                    th = 12 * math.pi * k / 144          # theta = pi k / 12 covers [0, 12 pi) on a fine enough grid
                    good = True
                    for nme in names:
                        t, tj, y6 = reps[nme]
                        ph = OMEGA ** (a * t) * (s ** tj) * cmath.exp(1j * th * y6 / 6)
                        if abs(ph + 1) > 1e-9:
                            good = False
                            break
                    if good:
                        found[with_nu].append((a, s, k))
        print('   with nu^c = %-5s: solutions %s' % (with_nu, found[with_nu] if found[with_nu] else 'none'))
    print('   -> (-1)^F is not a gauge element of the SM group; in PS it is c = exp(3 pi i (B-L)) in SU(4).')


def part5():
    print('5. Stabiliser of the Majorana vev under c (acts as -1 on the 4bar,1,2 slot of nu^c)')
    # nu^c sits in the (4bar,1,2): c multiplies X by -1, S = X X^T by +1, and Delta_R (10,1,3) by +1.
    print('   elementary X_R (single-valued):   c X = -X   -> c broken, H = G_SM          -> pi_1(PS/G_SM) = 0 (no strings)')
    print('   Delta_R (10,1,3) [M2]:           c S = +S   -> H = G_SM x <c> = G_SM x Z2 -> pi_1 = Z2 (Z2 strings)')
    print('   rank-one S = X X^T [V-M1, cone]:  c S = +S   -> H = G_SM x Z2              -> pi_1 = Z2 (Z2 strings)')
    print('   c on nu^c = -1 while every G_SM element fixes nu^c, so c is not in G_SM (DIP S8: mismatch 2.000).')
    print('   -> for every carrier admissible under G_F the unbroken group is G_SM x Z2^{(-1)^F}: gauged fermion')
    print('      parity, Z2 strings with Aharonov-Bohm phase -1 for every fermion.  Only the inadmissible elementary X')
    print('      (DIP M3) has no strings.')


if __name__ == '__main__':
    part1()
    print()
    part2()
    print()
    part4()
    print()
    part5()
