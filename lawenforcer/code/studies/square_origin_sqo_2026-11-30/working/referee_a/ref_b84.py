"""Referee A, item 1 (A1): which contraction are the PQ-charged entries 84 and 86 of H_b's boundary?
The report leaves open "which contraction b84 is (it could sit in a Q^2 if Q carried a det Phi piece; b86 cannot)".
Test on the referee's own field points (dump of ref_dump.py):
  entry 84 (R R* P P): is I_84(phi) = n_R x (a quadratic form in the 8 real Phi components)?   [then it is n_R Re det Phi]
  entry 125 (L L* P P): the same with n_L, and the SAME quadratic form?
  entry 86 (R R* P S): is I_86 = n_R x (a bilinear form in Phi and Sigma)?   [expected NO: no invariant P S bilinear]
py -3.11 -B ref_b84.py <dump.npz> > ref_b84_output.txt"""
import sys, json
import numpy as np

Z = np.load(sys.argv[1], allow_pickle=False)
meta = json.loads(str(Z['meta']))
pts = Z['pts5']; VAL = Z['VAL5']; n5 = Z['n5']
P = pts[:, Z['mP']]; S = pts[:, Z['mS']]
nR, nL, nX, nF, nS = n5.T
iu = np.triu_indices(8)
QP = np.stack([P[:, i] * P[:, j] for i, j in zip(*iu)], axis=1)          # 36 quadratic monomials of Phi


def fit(X, y, ntrain):
    """fit on the first ntrain points, test on the rest: relative rms error out of sample"""
    co, *_ = np.linalg.lstsq(X[:ntrain], y[:ntrain], rcond=None)
    r = X[ntrain:] @ co - y[ntrain:]
    return co, float(np.sqrt((r ** 2).mean()) / np.sqrt((y[ntrain:] ** 2).mean()))


for k in (84, 125, 86, 85, 127, 128):
    print('entry', k, ':', meta['desc'].get(str(k), '')[:200])
print()
M = len(pts); nt = M - 300
c84, e84 = fit(QP, VAL[:, 84] / nR, nt)
print('entry 84 / n_R as a quadratic form of Phi alone (36 monomials, %d train / 300 test): out-of-sample error %.2e' % (nt, e84))
c125, e125 = fit(QP, VAL[:, 125] / nL, nt)
print('entry 125 / n_L as a quadratic form of Phi alone: out-of-sample error %.2e' % e125)
print('   the two quadratic forms: form_125 / form_84 = %.6f (max deviation from a constant ratio %.1e)' %
      (float(c125 @ c84 / (c84 @ c84)), float(np.abs(c125 - (c125 @ c84 / (c84 @ c84)) * c84).max())))
# is that quadratic form traceless (det Phi is; the norm is not) and of rank structure (4, 4)?
Q = np.zeros((8, 8)); Q[iu] = c84; Q = (Q + Q.T) / 2
w = np.linalg.eigvalsh(Q)
print('   eigenvalues of the form in entry 84:', np.round(w, 6), ' (a PQ-charged bilinear: trace 0, signature (4,4))')
print('   H_b: c0[84] = %.6e, c0[125] = %.6e, c0[125]/c0[84] = %.4f ; so the b84 part of the boundary is' %
      (float(Z['c0'][84]), float(Z['c0'][125]), float(Z['c0'][125] / Z['c0'][84])))
print('   c0[84] form_84 (n_R + [c0[125] form_125 / (c0[84] form_84)] n_L) = c0[84] form_84 (n_R + %.4f n_L)' %
      float((Z['c0'][125] / Z['c0'][84]) * (c125 @ c84 / (c84 @ c84))))
# entry 86: n_R x bilinear(P, S)?  960 unknowns; use ridge-free least squares with all points but 150 and test out of sample
B = (P[:, :, None] * S[:, None, :]).reshape(M, -1)
for k in (86, 85):
    y = VAL[:, k] / nR
    nt2 = M - 150
    if nt2 > B.shape[1]:
        co, e = fit(B, y, nt2)
        print('entry %d / n_R as a bilinear form in (Phi, Sigma) (%d unknowns, %d train / 150 test): out-of-sample error %.2e'
              % (k, B.shape[1], nt2, e))
    else:
        print('entry %d: not enough points for the bilinear test (%d unknowns, %d points)' % (k, B.shape[1], M))
# direct evidence that entry 86 is not n_R x (anything of P, S): compare with the sphere average over R
print('rms of entry 86 over the points: %.3e ; its correlation with n_R n_F n_S-type scaling is not tested here.' % float(np.sqrt((VAL[:, 86] ** 2).mean())))
