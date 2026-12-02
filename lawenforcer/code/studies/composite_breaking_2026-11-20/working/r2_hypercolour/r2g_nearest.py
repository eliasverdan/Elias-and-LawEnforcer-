"""r2g_nearest.py - Scoping CB route R2: the structural class left open by Lemmas A and B', PS budgets DROPPED.

By Lemma A + B' a hypercolour-vector-like sector inside the box can leave exactly G_SM only if it is
(V ; fundamental of SU(2) or Sp(2n)) with V a multiplicity-free sum of real (c = +1) PS irreducibles (state form).
This script lists ALL such V with
  (i)   every constituent of dimension <= 54, dim V even (Witten), dim V < 11 C2(H_C) (H_C free at one loop),
  (ii)  LA: V restricted to G_SM carries a non-degenerate invariant antisymmetric form,
  (iii) W: the wanted singlet (SM singlet, B-L != 0) occurs in Lambda^2 V,
ignoring the PS budgets, and prints the PS indices so that the distance to the Landau-pole tier (hyper T4 < 70.57,
TL, TR < 59.57) and to the AF tiers can be read off.  (ii)+(iii) are NECESSARY for W1, not sufficient.

EXPECTED OUTCOME (written before the first run): none for SU(2), Sp(4), Sp(6) (the q = 2 singlet needs a 6-type and a
15-type constituent, an SM-real octet must come twice); for Sp(8) the hand set (6,1,3)+(15,1,1)+(20',1,1)+(1,1,1),
dim 54, T4 = 120 > 70.57, b_HC = 1/3, and possibly one or two more of dimension 50-54. None inside the LP tier.
"""
from fractions import Fraction as Fr
from cb_lib import *

irr = []
for a in range(4):
    for b in range(5):
        r4 = (a, b, a)
        d4 = PS.f[0].dim_weyl(r4)
        if d4 > 54:
            continue
        for m in range(1, 55):
            for n in range(1, 55):
                if d4 * m * n <= 54 and (m + n) % 2 == 0:
                    r = ps(r4, m, n)
                    assert in_quotient(r) and c_of(r) == 1 and PS.conj(r) == r and PS.FS(r) == 1
                    irr.append(r)
irr.sort(key=lambda r: PS.dim(r))
print('real c = +1 irreducibles of G_PS with dim <= 54: %d' % len(irr))
SM = {r: ps_to_sm(r) for r in irr}
DIM = {r: PS.dim(r) for r in irr}


def LA(V, mir):
    d = {}
    for r in V:
        for s, m in ps_to_sm(mirror(r) if mir else r).items():
            d[s] = d.get(s, 0) + m
    for s, m in d.items():
        if d.get(sm_conj(s), 0) != m:
            return False
        if sm_FS(s) == 1 and m % 2:          # antisymmetric form: SM-real constituents must come in pairs
            return False
    return True


def W(V):
    for i, r in enumerate(V):
        if any(wanted(p) or wanted(mirror(p)) for p in PS.symalt(r)[1]):
            return True
        for r2 in V[i + 1:]:
            if any(wanted(p) or wanted(mirror(p)) for p in PS.tensor(r, r2)):
                return True
    return False


for name, n in (('SU2', 1), ('Sp4', 2), ('Sp6', 3), ('Sp8', 4)):
    cg = n + 1
    dmax = 11 * cg - 1
    found = []
    nodes = [0]

    def rec(i, V, d):
        nodes[0] += 1
        if V and d % 2 == 0 and W(V) and (LA(V, False) or LA(V, True)):
            found.append(tuple(V))
        for j in range(i, len(irr)):
            dj = DIM[irr[j]]
            if d + dj > dmax:
                break
            rec(j + 1, V + [irr[j]], d + dj)
    rec(0, [], 0)
    print('%s: dim V <= %d; subsets visited %d; sets with LA and W: %d' % (name, dmax, nodes[0], len(found)))
    for V in sorted(found, key=lambda V: sum(DIM[r] for r in V)):
        d = sum(DIM[r] for r in V)
        T = [sum(ps_T(r)[k] for r in V) * 2 * n for k in range(3)]
        b = Fr(11, 3) * cg - Fr(2, 3) * d * Fr(1, 2)
        print('   %s  dim %d  hyper (T4,TL,TR) = (%s,%s,%s)  b_HC = %s  N=3 b = (%s,%s,%s)  inside LP tier: %s' % (
            ' + '.join(ps_name(r) for r in V), d, T[0], T[1], T[2], b, Fr(44, 3) - Fr(2, 3) * (6 + T[0]),
            Fr(22, 3) - Fr(2, 3) * (6 + T[1]), Fr(22, 3) - Fr(2, 3) * (6 + T[2]),
            T[0] < 70.575 and T[1] < 59.575 and T[2] < 59.575))
