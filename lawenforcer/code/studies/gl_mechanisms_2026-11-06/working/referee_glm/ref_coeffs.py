"""Referee GL-M, check 1a: one- and two-loop gauge coefficients of Pati-Salam with B2 and B2 + Sigma, from explicit
generator matrices (group invariants computed numerically, not from tables), Machacek-Vaughn (Nucl. Phys. B222 (1983) 83)
for Weyl fermions and complex scalars. Convention: 16 pi^2 dg/dt = -b g^3 + g^3 (B g^2 - Y)/(16 pi^2).
Control: the SM SU(2) x SU(3) two-loop entries (35/6, 12, 9/2, -26) and one-loop b (19/6, 7).
Written by the referee; imports nothing from glm/, gls/ or W."""
import itertools, math
import numpy as np
from fractions import Fraction

def gellmann(n):
    gens = []
    for j in range(n):
        for k in range(j + 1, n):
            m = np.zeros((n, n), complex); m[j, k] = m[k, j] = 0.5; gens.append(m)
            m = np.zeros((n, n), complex); m[j, k] = -0.5j; m[k, j] = 0.5j; gens.append(m)
    for l in range(1, n):
        d = np.zeros(n); d[:l] = 1.0; d[l] = -l
        gens.append(np.diag(d).astype(complex) / math.sqrt(2 * l * (l + 1)))
    return gens

def sym2(gens, n):
    # orthonormal basis of Sym^2(C^n)
    basis = []
    for i in range(n):
        for j in range(i, n):
            v = np.zeros((n, n), complex)
            if i == j:
                v[i, i] = 1.0
            else:
                v[i, j] = v[j, i] = 1 / math.sqrt(2)
            basis.append(v.reshape(-1))
    P = np.array(basis).T          # n^2 x d
    out = []
    for T in gens:
        Tt = np.kron(T, np.eye(n)) + np.kron(np.eye(n), T)
        out.append(P.conj().T @ Tt @ P)
    return out

def adjoint(gens):
    N = len(gens)
    f = np.zeros((N, N, N))
    for a, b, c in itertools.product(range(N), repeat=3):
        f[a, b, c] = np.real(-2j * np.trace((gens[a] @ gens[b] - gens[b] @ gens[a]) @ gens[c]))
    return [-1j * f[a] for a in range(N)]

def invariants(rep):
    d = rep[0].shape[0]
    T = np.real(np.trace(rep[0] @ rep[0]))
    Cas = sum(t @ t for t in rep)
    C2 = np.real(Cas[0, 0])
    assert np.allclose(Cas, C2 * np.eye(d), atol=1e-12)
    for a in range(len(rep)):
        for b in range(len(rep)):
            assert abs(np.trace(rep[a] @ rep[b]) - (T if a == b else 0)) < 1e-12
    return d, Fraction(T).limit_denominator(1000), Fraction(C2).limit_denominator(1000)

g4 = gellmann(4); g2 = gellmann(2); g3 = gellmann(3)
R4 = {'1': (1, Fraction(0), Fraction(0)), '4': invariants(g4), '10': invariants(sym2(g4, 4)), '15': invariants(adjoint(g4))}
R2 = {'1': (1, Fraction(0), Fraction(0)), '2': invariants(g2), '3': invariants(adjoint(g2))}
R3 = {'1': (1, Fraction(0), Fraction(0)), '3': invariants(g3)}
print('SU(4) (dim, T, C2):', {k: (v[0], str(v[1]), str(v[2])) for k, v in R4.items()})
print('SU(2) (dim, T, C2):', {k: (v[0], str(v[1]), str(v[2])) for k, v in R2.items()})
CG4 = invariants(adjoint(g4))[2]; CG2 = invariants(adjoint(g2))[2]; CG3 = invariants(adjoint(g3))[2]

def mv(groups, weyl, cscal):
    """groups: list of C2(G); fields: list of (list of (d, T, C2) per factor, multiplicity)."""
    na = len(groups)
    def S2(rep, a):
        p = Fraction(1)
        for k, (d, T, C) in enumerate(rep):
            if k != a:
                p *= d
        return rep[a][1] * p
    b = []; B = [[None] * na for _ in range(na)]
    for a in range(na):
        b.append(Fraction(11, 3) * groups[a] - Fraction(2, 3) * sum(m * S2(r, a) for r, m in weyl)
                 - Fraction(1, 3) * sum(m * S2(r, a) for r, m in cscal))
        for c in range(na):
            if a == c:
                v = -Fraction(34, 3) * groups[a] ** 2
                v += sum(m * S2(r, a) * (Fraction(10, 3) * groups[a] + 2 * r[a][2]) for r, m in weyl)
                v += sum(m * S2(r, a) * (Fraction(2, 3) * groups[a] + 4 * r[a][2]) for r, m in cscal)
            else:
                v = sum(m * S2(r, a) * 2 * r[c][2] for r, m in weyl) + sum(m * S2(r, a) * 4 * r[c][2] for r, m in cscal)
            B[a][c] = v
    return b, B

# control: SM SU(2) x SU(3) (hypercharge omitted: it does not enter these entries)
smw = [([R2['2'], R3['3']], 3), ([R2['1'], R3['3']], 6), ([R2['2'], R3['1']], 3), ([R2['1'], R3['1']], 3)]
sms = [([R2['2'], R3['1']], 1)]
b, B = mv([CG2, CG3], smw, sms)
print('control SM: b(SU2, SU3) =', [str(x) for x in b], '(expect 19/6, 7);  B22, B23, B32, B33 =',
      str(B[0][0]), str(B[0][1]), str(B[1][0]), str(B[1][1]), '(expect 35/6, 12, 9/2, -26)')
assert b == [Fraction(19, 6), Fraction(7)] and B[0][0] == Fraction(35, 6) and B[0][1] == 12 and B[1][0] == Fraction(9, 2) and B[1][1] == -26

ps_w = [([R4['4'], R2['2'], R2['1']], 3), ([R4['4'], R2['1'], R2['2']], 3)]
B2s = [([R4['10'], R2['1'], R2['3']], 1), ([R4['10'], R2['3'], R2['1']], 1), ([R4['1'], R2['2'], R2['2']], 1)]
SIG = B2s + [([R4['15'], R2['2'], R2['2']], 1)]
for name, sc in (('B2', B2s), ('B2 + Sigma', SIG)):
    b, B = mv([CG4, CG2, CG2], ps_w, sc)
    nreal = sum(2 * m * r[0][0] * r[1][0] * r[2][0] for r, m in sc)
    print(f'{name}: real scalars {nreal}; b (4, L, R) = {[str(x) for x in b]}')
    for a, row in zip('4LR', B):
        print(f'   B[{a}] = {[str(x) for x in row]} = {[round(float(x), 4) for x in row]}')
# b above M_b in W4's form: 11/3 C2(adj) + c T(6,2,2) + fermions + scalars
b, B = mv([CG4, CG2, CG2], ps_w, SIG)
T622 = (Fraction(4), Fraction(6))   # T_4(6) * 4 = 1 * 4 ; T_2(2) * 12 = 6
print('T(6,2,2) per factor: SU(4)', T622[0], 'SU(2)', T622[1], '(T(6) of SU(4) =', str(Fraction(1)), 'x dim(2,2)=4; T(2) = 1/2 x 12)')
for c in (Fraction(-5, 2), Fraction(-31, 10), Fraction(-19, 10), Fraction(7, 2), Fraction(0)):
    print(f'   c = {str(c):6s}: b_above = ({str(b[0] + c * 4)}, {str(b[1] + c * 6)}); b4 - bL = {str(b[0] - b[1] + c * (4 - 6))}')
