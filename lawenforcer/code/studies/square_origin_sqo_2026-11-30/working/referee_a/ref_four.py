"""Referee A, item 3 (the sextet inside A): the rate table with the sextet kept apart.
Four norms T = R + L (averaged over its 120-sphere), X, F, S; neutral components; the referee's design-5 points.
What the three-norm reading hides: the sextet's weight x^2 = pX / pT and the three sextet portals.
py -3.11 -B ref_four.py <dump.npz> > ref_four_output.txt"""
import sys, math, json
import numpy as np
from scipy.interpolate import CubicSpline

Z = np.load(sys.argv[1], allow_pickle=False)
K = int(Z['K']); K16 = 16 * math.pi ** 2
G2 = Z['G2']; Tarr = Z['Tarr']; Ti1 = Z['Ti1']; Ti2 = Z['Ti2']; Farr = Z['Farr']; Fidx = Z['Fidx']
Y2m = Z['Y2m']; C2m = Z['C2m']; deg = Z['deg']; ns = int(Z['ns'])
c0 = Z['c0']; CHG = Z['CHG']; tb = float(Z['tb']); v0 = CubicSpline(Z['tg'], Z['vg'])(tb)
rng = np.random.default_rng(79)
g2 = v0[:3] ** 2; Y = v0[3:3 + 3 * ns].reshape(3, ns)
P = dict(scalar=0.5 * ((G2 @ c0).reshape(K, K) @ c0) / K16, gauge_g4=((1.5 * g2[Ti1] * g2[Ti2]) @ Tarr) / K16,
         yukawa_y4=-(np.prod(Y[:, Fidx], axis=2).sum(axis=0) @ Farr) / K16,
         wavefn=((deg @ (Y2m @ (Y ** 2).sum(axis=0) - 3.0 * (C2m @ g2))) * c0) / K16)
P['total'] = sum(P.values())
dR, dL = int(Z['mR'].sum()), int(Z['mL'].sum()); NT = dR + dL
PAIRS = [(i, j) for i in range(5) for j in range(i, 5)]
n5 = Z['n5']; VAL5 = Z['VAL5']
X15 = np.stack([n5[:, i] * n5[:, j] for (i, j) in PAIRS], axis=1)
e1 = np.array([dR, dL], float) / NT
e2 = np.array([[dR * (dR + 2.0), dR * dL], [dR * dL, dL * (dL + 2.0)]]) / (NT * (NT + 2.0))


def red(a):
    A = dict(zip(PAIRS, a))
    pT = 4 * (A[(0, 0)] * e2[0, 0] + A[(1, 1)] * e2[1, 1] + A[(0, 1)] * e2[0, 1])
    M = np.zeros((4, 4))                                    # order T, X, F, S ; V = (1/4) sum M_kl n_k n_l
    M[0, 0] = pT; M[1, 1] = 4 * A[(2, 2)]; M[2, 2] = 4 * A[(3, 3)]; M[3, 3] = 4 * A[(4, 4)]
    M[0, 1] = M[1, 0] = 2 * (A[(0, 2)] * e1[0] + A[(1, 2)] * e1[1])
    M[0, 2] = M[2, 0] = 2 * (A[(0, 3)] * e1[0] + A[(1, 3)] * e1[1])
    M[0, 3] = M[3, 0] = 2 * (A[(0, 4)] * e1[0] + A[(1, 4)] * e1[1])
    M[1, 2] = M[2, 1] = 2 * A[(2, 3)]; M[1, 3] = M[3, 1] = 2 * A[(2, 4)]; M[2, 3] = M[3, 2] = 2 * A[(3, 4)]
    return M


w = np.array([1.0, 1.0, math.sqrt(0.3), math.sqrt(0.9)]); G = np.outer(w, w)      # H_b's square, units of lambda_N
PR = ((0, 2, 'sTF'), (0, 3, 'sTS'), (2, 3, 'sFS'), (0, 1, 'sTX'), (1, 2, 'sXF'), (1, 3, 'sXS'))


def rates(B):
    out = [B[k, l] / G[k, l] - 0.5 * B[k, k] / G[k, k] - 0.5 * B[l, l] / G[l, l] for (k, l, _) in PR]
    out += [B[1, 1] / G[1, 1] - B[0, 0] / G[0, 0], B[2, 2] / G[2, 2] - B[0, 0] / G[0, 0], B[3, 3] / G[3, 3] - B[0, 0] / G[0, 0]]
    return np.array(out)


print('per e-fold towards the ultraviolet, at H_b (x = 1); bootstrap errors in brackets (units 1e-5)')
print('piece        ' + ''.join(f'{nm:>16s}' for (_, _, nm) in PR) + '      dln x^2        dln(pF/pT)     dln(pS/pT)')
for nm, bvec in P.items():
    cv = bvec.copy(); cv[CHG] = 0.0
    y = VAL5 @ cv
    a, *_ = np.linalg.lstsq(X15, y, rcond=None)
    r = rates(red(a)); bs = []
    for _ in range(60):
        idx = rng.integers(0, len(y), len(y)); ab, *_ = np.linalg.lstsq(X15[idx], y[idx], rcond=None); bs.append(rates(red(ab)))
    er = np.std(bs, axis=0)
    print(f'{nm:12s} ' + ''.join(f'{x:+9.5f}({e * 1e5:4.0f}) ' for x, e in zip(r[:6], er[:6]))
          + ''.join(f'{x:+9.4f}({e * 1e5:4.0f}) ' for x, e in zip(r[6:], er[6:])))
print('closed form of the scalar term for every pair: -(1/4 pi^2)(w_k - w_l)^2 =',
      ['%s %+.5f' % (nm, -(w[k] - w[l]) ** 2 / (4 * math.pi ** 2)) for (k, l, nm) in PR])
