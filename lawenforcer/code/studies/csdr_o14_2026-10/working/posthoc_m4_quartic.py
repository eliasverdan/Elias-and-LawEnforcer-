"""POST HOC (after run 3): exact quartic of M4's (5,3)-class potential along z || y, as a function of a/b.
Fits V(t u) to a degree-4 polynomial in t at a = b = 1 for each block weight separately."""
import sys, os
sys.argv = ['x']
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from o14_common import E, Coset, Model, so_basis
def e6(X): Z = np.zeros((10, 10)); Z[:6, :6] = X; return Z
def e4(X): Z = np.zeros((10, 10)); Z[6:, 6:] = X; return Z
r = [e6(E(6, i, j)) for i in range(5) for j in range(i + 1, 5)] + [e4(E(4, i, j)) for i in range(3) for j in range(i + 1, 3)]
m = [e6(E(6, a, 5)) for a in range(5)] + [e4(E(4, a, 3)) for a in range(3)]
cs = Coset(r, m, ['5'] * 5 + ['3'] * 3)
Phi = []
for blk, s_ in [('5', 5), ('5', 9), ('3', 5), ('3', 9)]:
    Phi.append([E(10, a, s_) if (blk == '5' and a < 5) else (E(10, 6 + a - 5, s_) if (blk == '3' and a >= 5) else np.zeros((10, 10))) for a in range(8)])
u = np.array([1, 0, 1, 0], float)
ts = np.linspace(-2, 2, 9)
coef = {}
for name in ('55', '33', 'mix'):
    W = np.zeros((8, 8))
    for i in range(8):
        for j in range(8):
            bi, bj = ('5' if i < 5 else '3'), ('5' if j < 5 else '3')
            if name == '55' and bi == bj == '5': W[i, j] = 1
            if name == '33' and bi == bj == '3': W[i, j] = 1
            if name == 'mix' and bi != bj: W[i, j] = 1
    M = Model(cs, r, Phi, W)
    c = np.polyfit(ts, [M.V(t * u) for t in ts], 4)[::-1]
    coef[name] = np.round(c, 10)
    print(name, 'V(t u) coefficients t^0..t^4:', coef[name])
A5, A3, AX = coef['55'][4], coef['33'][4], coef['mix'][4]
print(f'natural-class quartic along z||y: {A5}/a^4 + {A3}/b^4 - {AX}/(a^2 b^2)')
disc = AX ** 2 - 4 * A5 * A3
y1, y2 = (AX - np.sqrt(disc)) / (2 * A5), (AX + np.sqrt(disc)) / (2 * A5)   # y = (b/a)^2
print(f'negative for (b/a)^2 in ({y1:.6f}, {y2:.6f}), i.e. a/b in ({1/np.sqrt(y2):.6f}, {1/np.sqrt(y1):.6f})')
