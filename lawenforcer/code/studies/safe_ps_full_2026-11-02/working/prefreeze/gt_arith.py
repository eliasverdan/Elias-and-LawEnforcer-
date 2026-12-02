# Group-theory arithmetic for the protocol's hand prediction (no fixed-point search, no relaxation solve).
# MV conventions, Weyl fermions, real scalars; beta_{alpha_a} = -2 alpha_a^2 [b0_a + sum_b b1_ab alpha_b + S_a].
from fractions import Fraction as F
CA = {'4': F(4), 'L': F(2), 'R': F(2)}; dG = {'4': 15, 'L': 3, 'R': 3}
C4 = {1: F(0), 4: F(15, 8), 6: F(5, 2), 10: F(9, 2), 15: F(4)}
def C2(j2):  # SU(2) casimir from 2j+1 = dim
    j = F(j2 - 1, 2); return j*(j+1)
def coeffs(weyl, real):
    """weyl, real: lists of (d4, dL, dR, mult); real = real-scalar irreps (a complex scalar = 2 copies)."""
    G = ['4', 'L', 'R']
    b0 = {a: F(11, 3)*CA[a] for a in G}
    b1 = {(a, b): (F(34, 3)*CA[a]**2 if a == b else F(0)) for a in G for b in G}
    for fields, kind in ((weyl, 'F'), (real, 'S')):
        for d4, dL, dR, m in fields:
            dim = d4*dL*dR*m
            cas = {'4': C4[d4], 'L': C2(dL), 'R': C2(dR)}
            for a in G:
                tr = dim*cas[a]/dG[a]
                b0[a] -= (F(2, 3) if kind == 'F' else F(1, 6))*tr
                for b in G:
                    trab = dim*cas[a]*cas[b]/dG[a]
                    b1[(a, b)] -= 2*trab
                    if a == b:
                        b1[(a, a)] -= (F(10, 3) if kind == 'F' else F(1, 3))*CA[a]*tr
    return b0, b1
fam = [(4, 2, 1, 3), (4, 1, 2, 3)]
DR, DL, PHI = (10, 1, 3, 2), (10, 3, 1, 2), (1, 2, 2, 2)
cases = {'B0': [DR, DL, PHI], 'B_Sigma_real': [DR, DL, PHI, (15, 2, 2, 1)], 'B_Sigma_complex': [DR, DL, PHI, (15, 2, 2, 2)],
         'product form (4,1,2)+(4,2,1)+(1,2,2) complex': [(4, 1, 2, 2), (4, 2, 1, 2), PHI]}
for name, sc in cases.items():
    b0, b1 = coeffs(fam, sc)
    print(name); print('  b0 (4,L,R) =', [str(b0[a]) for a in '4LR'])
    for a in '4LR':
        print('  b1_%s. =' % a, [str(b1[(a, b)]) + ' (%.2f)' % float(b1[(a, b)]) for b in '4LR'])
# SM control: SU(3)xSU(2)xU(1)_GUT, top Yukawa not included; expect -b_ij = MV's [[199/50,27/10,44/5],[9/10,35/6,12],[11/10,9/2,-26]]
print('SM control (rows U1, SU2, SU3; our b1 = -b_ij):')
import itertools
CAs = {'1': F(0), '2': F(2), '3': F(3)}; dGs = {'1': 1, '2': 3, '3': 8}
def cas_sm(d3, d2, Y):
    return {'1': F(3, 5)*Y*Y, '2': C2(d2), '3': (F(4, 3) if d3 == 3 else F(0))}
weyl = [(3, 2, F(1, 6)), (3, 1, F(-2, 3)), (3, 1, F(1, 3)), (1, 2, F(-1, 2)), (1, 1, F(1))]
b1s = {(a, b): (F(34, 3)*CAs[a]**2 if a == b else F(0)) for a in '123' for b in '123'}
for d3, d2, Y in weyl:
    dim = d3*d2*3; cas = cas_sm(d3, d2, Y)
    for a in '123':
        for b in '123':
            b1s[(a, b)] -= 2*dim*cas[a]*cas[b]/dGs[a]
        b1s[(a, a)] -= F(10, 3)*CAs[a]*dim*cas[a]/dGs[a]
dim = 4; cas = cas_sm(1, 2, F(1, 2))
for a in '123':
    for b in '123':
        b1s[(a, b)] -= 2*dim*cas[a]*cas[b]/dGs[a]
    b1s[(a, a)] -= F(1, 3)*CAs[a]*dim*cas[a]/dGs[a]
for a in '123':
    print('  ', [str(-b1s[(a, b)]) for b in '123'])
