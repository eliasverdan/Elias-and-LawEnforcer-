# k3b_content_beta.py  (Scoping CF2, K3(b),(c)); written 20 Nov 2026 before the first run.
#
# WHAT IT DOES
#   Named cases with a Pati-Salam centraliser (exact, or PS + u(1)s, or so(10) for reference). For each:
#   (1) the content R_J in Pati-Salam irreducibles (su(4) partition, n_L, n_R), entered by hand from k3a's
#       constructions, and CHECKED against k3a's dimension of R_J at each J (import of k3a_classify.content);
#   (2) the framework's fields by the content rule (1112.5097 eq. (123)): spins J+1 and J-1 (J >= 1), spin 3/2 for
#       J = 1/2, in R_J; J = 0 gives the gauge bosons of H; one J = 1 singlet is the graviton;
#   (3) search for Standard-Model singlets with B-L != 0: su(4) -> su(3) x u(1)_{B-L} by the Gelfand-Tsetlin branching
#       rule (own code; B-L = |mu|/3 - (|lambda|-|mu|)), SU(2)_L singlet, Y = T3R + (B-L)/2 = 0;
#       and which spin J they sit at (a Lorentz scalar needs J = 1, the spin J-1 = 0 component);
#   (4) flags: odd quadrality (c = -1) at integer J; half-integer J;
#   (5) one-loop coefficients, convention b_i = (11/3) C_2 - (4/3) N - Delta_i, asymptotic freedom <=> b_i > 0
#       (record's convention: SEL F2 "b_R <= 2/3 - 4N/3"), N families of the 16, with the extra fields counted three ways:
#         C0  only the Lorentz scalars (spin J-1 = 0 at J = 1), each a real scalar: Delta = T/6 per real scalar multiplet
#         C1  every propagating polarisation counted as a real scalar: Delta = (T/6) * [(2J+3) + (2J-1 if J >= 1)]
#         C2  helicity sum for a massive particle of spin s with Bose statistics:
#             Delta = (T/2) * sum_{h=-s..s} (1/3 - 4 h^2), s = J+1 and J-1   (s=0: T/6; s=1: -7T/2; s=2: -115T/6)
#       T = index of R_J as a complex-linear representation (the number of real fields is (2J+1) dim_C R_J in all cases).
#       None of the three is derived from the framework's quadratic action; they bracket the unknown.
#   (6) exact-SM unitary cases: embedding indices and the tree-level coupling ratios IF one coupling multiplies the
#       Killing form of G (premise, not verified at source).
#
# EXPECTED OUTCOME (by hand, before the run)
#   P1  No Standard-Model singlet with B-L != 0 in any orthogonal or symplectic case (su(4) content in 1, 6, 15, 20').
#   P2  Unitary cases: the singlet exists, in (4,1,2)+cc, odd quadrality; at J = 1 (a Lorentz scalar exists) when the
#       two block sizes differ by 2 (su(10)[3^2,1^4], su(14)[3^2,2^2,1^4]).
#   P3  so(7)+so(6): b_R = 22/3 - 4N/3 - 1 under C1 (5 at N=1, 7/3 at N=3): free. so(18)[3^4,1^6]: b_R < 0 under C0
#       and C1 (large (6,2,2) and (3,3) content), > 0 under C2: sign not determined.
#   P4  Exact-SM unitary cases: g_3^2/g_2^2 = d_2/d_1 != 1.
# CHOICES: (none at first run)

from fractions import Fraction as Fr
from collections import defaultdict
import k3a_classify as K

SU4 = {'1': (0, 0, 0, 0), '4': (1, 0, 0, 0), '4b': (1, 1, 1, 0), '6': (1, 1, 0, 0), '10': (2, 0, 0, 0),
       '10b': (2, 2, 2, 0), '15': (2, 1, 1, 0), "20'": (2, 2, 0, 0)}
QUAD = {'1': 0, '4': 1, '4b': 3, '6': 2, '10': 2, '10b': 2, '15': 0, "20'": 0}

def dim_su3(mu):
    p, q = mu[0] - mu[1], mu[1] - mu[2]
    return (p + 1) * (q + 1) * (p + q + 2) // 2

def branch_su4(lam):
    """su(4) -> su(3) x u(1)_{B-L}: list of ((p,q), B-L, dim)"""
    res = []
    L = sum(lam)
    for m1 in range(lam[1], lam[0] + 1):
        for m2 in range(lam[2], lam[1] + 1):
            for m3 in range(lam[3], lam[2] + 1):
                mu = (m1, m2, m3)
                s = sum(mu)
                res.append(((m1 - m2, m2 - m3), Fr(s, 3) - (L - s), dim_su3(mu)))
    return res

def dim_su4(name):
    return sum(d for _, _, d in branch_su4(SU4[name]))

def T_su4(name):
    # index from the branching: T(R) = sum over su(3) x u(1) pieces of dim * (B-L)^2 * (3/8)
    # (normalised so that T(4) = 1/2:  (B-L)^2 summed over the 4 = 3*(1/9) + 1 = 4/3; 4/3 * 3/8 = 1/2)
    return sum(d * bl * bl for _, bl, d in branch_su4(SU4[name])) * Fr(3, 8)

def T_su2(n):
    return Fr(n * (n * n - 1), 12)

# ---- named cases: (title, [(kind, n, partition dict)], spectator dimension notes, content {J: [(su4, nL, nR, mult)]})
# mult = 2 stands for "R + conjugate". Singlets (1,1,1) listed explicitly; 'grav' = number of J=1 singlets that are
# the gravitational su(2) itself (always 1).
F = Fr
CASES = [
 ('A  so(7)[3,1^4] + so(6)   (H = PS exactly; record G7)', ('so', 7, {3: 1, 1: 4}),
  {F(1): [('1', 2, 2, 1), ('1', 1, 1, 1)]}, 'so(6) spectator: adjoint (15,1,1) at J=0, not in the so(7) check'),
 ('B  so(9)[3,1^6] + so(4)   (H = PS exactly)', ('so', 9, {3: 1, 1: 6}),
  {F(1): [('6', 1, 1, 1), ('1', 1, 1, 1)]}, 'so(4) spectator'),
 ('C  so(13)[3,1^10]          (H = so(10); PS content of the 10)', ('so', 13, {3: 1, 1: 10}),
  {F(1): [('6', 1, 1, 1), ('1', 2, 2, 1), ('1', 1, 1, 1)]}, 'H = so(10), not PS; betas printed for the PS subgroup only as a guide'),
 ('D  so(18)[3^4,1^6]         (H = PS exactly, simple G, integer J only)', ('so', 18, {3: 4, 1: 6}),
  {F(1): [('1', 3, 3, 1), ('1', 1, 1, 1), ('6', 2, 2, 1)], F(2): [('1', 3, 1, 1), ('1', 1, 3, 1)]}, ''),
 ('E  so(18)[4^2,2^2,1^6]     (H = PS exactly; d2 -> SU(2)_L, d4 -> SU(2)_R)', ('so', 18, {4: 2, 2: 2, 1: 6}),
  {F(1, 2): [('6', 2, 1, 1)], F(1): [('1', 1, 1, 2), ('1', 2, 2, 1)], F(3, 2): [('6', 1, 2, 1)],
   F(2): [('1', 1, 3, 1), ('1', 2, 2, 1)], F(3): [('1', 1, 1, 1)]}, ''),
 ('F  so(19)[3^3,2^2,1^6]     (H = PS exactly; d2 -> SU(2)_L doublet, d3 -> SU(2)_R as so(3) triplet)', ('so', 19, {3: 3, 2: 2, 1: 6}),
  {F(1, 2): [('6', 2, 1, 1), ('1', 2, 3, 1)], F(1): [('1', 1, 1, 2), ('1', 1, 5, 1), ('6', 1, 3, 1)],
   F(3, 2): [('1', 2, 3, 1)], F(2): [('1', 1, 3, 1)]}, ''),
 ('I  sp(20)[3^2,2^6,1^2]     (H = PS exactly; d1 -> SU(2)_L, d3 -> SU(2)_R)', ('sp', 20, {3: 2, 2: 6, 1: 2}),
  {F(1, 2): [('6', 2, 1, 1), ('6', 1, 2, 1)], F(1): [("20'", 1, 1, 1), ('1', 1, 1, 2), ('1', 2, 2, 1)],
   F(3, 2): [('6', 1, 2, 1)], F(2): [('1', 1, 3, 1)]}, ''),
 ('G  su(10)[3^2,1^4] + su(2)_L (H = su(4)+su(2)_R+u(1), plus spectator su(2)_L)', ('su', 10, {3: 2, 1: 4}),
  {F(1): [('1', 1, 3, 1), ('1', 1, 1, 1), ('4', 1, 2, 2)], F(2): [('1', 1, 3, 1), ('1', 1, 1, 1)]}, 'su(2)_L spectator'),
 ('H  su(14)[3^2,2^2,1^4]     (H = PS + 2 u(1); d2 -> SU(2)_L, d3 -> SU(2)_R)', ('su', 14, {3: 2, 2: 2, 1: 4}),
  {F(1, 2): [('4', 2, 1, 2), ('1', 2, 2, 2)], F(1): [('1', 3, 1, 1), ('1', 1, 1, 2), ('1', 1, 3, 1), ('4', 1, 2, 2)],
   F(3, 2): [('1', 2, 2, 2)], F(2): [('1', 1, 3, 1), ('1', 1, 1, 1)]}, ''),
]

def helsum(s):
    """sum over helicities of (1/3 - 4 h^2) for spin s (Fraction)"""
    tot = Fr(0)
    h = -s
    while h <= s:
        tot += Fr(1, 3) - 4 * h * h
        h += 1
    return tot

def main():
    o = open('out_k3b_content_beta.txt', 'w', encoding='utf-8')
    o.write('su(4) data from the Gelfand-Tsetlin branching (name: dim, index T, su(3)xu(1)_{B-L} pieces as (p,q)_{B-L}):\n')
    for nm in SU4:
        br = branch_su4(SU4[nm])
        o.write('  %-4s dim %-3d T %-4s quadrality %d : %s\n' % (nm, dim_su4(nm), T_su4(nm), QUAD[nm],
                ' + '.join('(%d,%d)_{%s}' % (pq[0], pq[1], bl) for pq, bl, d in br)))
    o.write('helicity sums: s=0: %s  s=1: %s  s=2: %s  s=3: %s  s=3/2: %s  (Delta = (T/2) x these)\n\n' % (
        helsum(Fr(0)), helsum(Fr(1)), helsum(Fr(2)), helsum(Fr(3)), helsum(Fr(3, 2))))
    for title, (kind, n, mult), cont, note in CASES:
        o.write('=' * 110 + '\n' + title + '\n')
        if note: o.write('  note: ' + note + '\n')
        Cref = K.content(kind, mult)
        ref = {J: sum(dm for nm, dm in Cref[J]) for J in Cref}
        okall = True
        D = {'C0': [Fr(0)] * 3, 'C1': [Fr(0)] * 3, 'C2': [Fr(0)] * 3}
        singlets = []
        for J in sorted(cont):
            dsum = sum(dim_su4(r) * nl * nr * m for r, nl, nr, m in cont[J])
            ok = (dsum == ref.get(J, 0))
            okall = okall and ok
            spins = [J + 1] + ([J - 1] if J >= 1 else [])
            o.write('  J=%-3s R_J = %s   [dim %d, k3a %d: %s]  -> fields of spin %s\n' % (
                J, ' + '.join('(%s,%d,%d)%s' % (r, nl, nr, '+cc' if m == 2 and r != '1' else (' x2' if m == 2 else ''))
                              for r, nl, nr, m in cont[J]), dsum, ref.get(J, 0), 'OK' if ok else 'MISMATCH',
                ', '.join(str(s) for s in spins)))
            for r, nl, nr, m in cont[J]:
                T = [T_su4(r) * nl * nr * m, T_su2(nl) * dim_su4(r) * nr * m, T_su2(nr) * dim_su4(r) * nl * m]
                npol = (2 * J + 3) + ((2 * J - 1) if J >= 1 else 0)
                hs = sum(helsum(s) for s in spins)
                for i in range(3):
                    if J == 1:
                        D['C0'][i] += T[i] / 6
                    D['C1'][i] += T[i] * npol / 6
                    D['C2'][i] += T[i] * hs / 2
                # flags
                q = QUAD[r]
                if q % 2 == 1:
                    o.write('      FLAG (%s,%d,%d): odd quadrality (c = -1) boson at %s J\n' % (r, nl, nr, 'INTEGER' if J.denominator == 1 else 'half-integer'))
                elif (q // 2 + nl - 1 + nr - 1) % 2 == 1 and False:
                    pass
                if (nl + nr) % 2 == 1 and q % 2 == 0:
                    o.write('      FLAG (%s,%d,%d): even quadrality with half-integer total isospin (not a representation of Spin(6)xSpin(4)/Z2) at %s J\n' % (
                        r, nl, nr, 'INTEGER' if J.denominator == 1 else 'half-integer'))
                # SM singlets with B-L != 0
                if nl == 1:
                    for pq, bl, d in branch_su4(SU4[r]):
                        if pq == (0, 0) and bl != 0:
                            t3 = -bl / 2
                            jr = Fr(nr - 1, 2)
                            if abs(t3) <= jr and (jr - t3).denominator == 1:
                                singlets.append((J, r, nl, nr, bl))
        o.write('  dimension check against k3a: %s\n' % ('all OK' if okall else 'MISMATCH'))
        if singlets:
            for J, r, nl, nr, bl in singlets:
                o.write('  SM SINGLET WITH B-L = %s in (%s,%d,%d) at J = %s : field spins %s ; Lorentz scalar component: %s\n' % (
                    bl, r, nl, nr, J, ', '.join(str(s) for s in ([J + 1] + ([J - 1] if J >= 1 else []))), 'YES (J=1)' if J == 1 else 'NO'))
        else:
            o.write('  SM singlets with B-L != 0 (Y = T3R + (B-L)/2): NONE at any J\n')
        for N in (0, 1, 3):
            o.write('  N = %d families:' % N)
            for conv in ('C0', 'C1', 'C2'):
                b4 = Fr(44, 3) - Fr(4, 3) * N - D[conv][0]
                bL = Fr(22, 3) - Fr(4, 3) * N - D[conv][1]
                bR = Fr(22, 3) - Fr(4, 3) * N - D[conv][2]
                o.write('   %s: (b4,bL,bR) = (%s, %s, %s)%s' % (conv, b4, bL, bR, ' FREE' if min(b4, bL, bR) > 0 else ' not free'))
            o.write('\n')
        o.write('  Delta (su4, L, R): C0 %s  C1 %s  C2 %s\n' % tuple(
            '(' + ', '.join(str(x) for x in D[c]) + ')' for c in ('C0', 'C1', 'C2')))
    # reference: F2's elementary triplet
    o.write('=' * 110 + '\nReference (record, SEL F2): complex (10,1,3): T_R = %s, b_R = 22/3 - 4N/3 - T_R/3 = %s - 4N/3\n' % (
        T_su2(3) * 10, Fr(22, 3) - T_su2(3) * 10 / 3))
    o.write('Reference: complex (4,1,2): T_R = %s, T_4 = %s; b_R = %s - 4N/3, b_4 = %s - 4N/3\n' % (
        T_su2(2) * 4, T_su4('4') * 2, Fr(22, 3) - T_su2(2) * 4 / 3, Fr(44, 3) - T_su4('4') * 2 / 3))
    # (6) exact-SM unitary cases
    o.write('=' * 110 + '\nExact Standard-Model centraliser, su(n) with partition [d1^3, d2^2] (defining rep = S_d1 x C^3 + S_d2 x C^2)\n')
    o.write('PREMISE (not verified at source): one coupling multiplies the Killing form of G. Then 1/g_a^2 is proportional to the\n')
    o.write('trace of T_a^2 over the defining representation: su(3): d1/2 ; su(2): d2/2 ; Y: 3 d1 y3^2 + 2 d2 y2^2, 3 d1 y3 + 2 d2 y2 = 0.\n')
    for d1, d2 in [(1, 2), (2, 1), (1, 3), (3, 1), (2, 3), (3, 2)]:
        n = 3 * d1 + 2 * d2
        # y3 = 1 unit; y2 = -3 d1/(2 d2); charge of the (3,2*) field: qX = y3 - y2
        y3 = Fr(1); y2 = -Fr(3 * d1, 2 * d2); qX = y3 - y2
        Jlist = [Fr(abs(d1 - d2), 2) + k for k in range(0, min(d1, d2))]
        line = '  su(%d)[%d^3,%d^2]: g3^2/g2^2 = %s ; (3,2) fields at J = %s ;' % (n, d1, d2, Fr(d2, d1), ', '.join(str(j) for j in Jlist))
        for ident in (Fr(5, 6), Fr(1, 6)):
            sc = ident / qX
            trY = (3 * d1 * y3 * y3 + 2 * d2 * y2 * y2) * sc * sc
            s2 = Fr(d2, 2) / (Fr(d2, 2) + trY)
            line += ' sin^2(theta_W) = %s (%.3f) if |Y(3,2)| = %s ;' % (s2, float(s2), ident)
        o.write(line + '\n')
    o.write('  comparison su(5) (d1 = d2 = 1 would be U(5), not a centraliser of this type): sin^2 = 3/8, g3 = g2.\n')
    o.write('  Content in every such case: (8,1), (1,3), (1,1), (3,2)+cc only. No (1,2) doublet: no electroweak Higgs field.\n')
    o.close()
    print('done')

if __name__ == '__main__':
    main()
