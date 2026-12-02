# 19 Nov 2026. The one real solution of tfs_leptons_enum.py that meets the data: its CP phase (0 or pi), and a rough
# chance estimate. Run: py -3.11 tfs_leptons_point.py > tfs_leptons_point_output.txt
import numpy as np
def T(a): return np.array([[a[2], a[1], a[0]], [a[1], a[0], 0.0], [a[0], 0.0, 0.0]])
def diag(M):
    w, W = np.linalg.eigh(M); o = np.argsort(np.abs(w)); return np.abs(w[o]), W[:, o]
a = [-0.026289, 0.190528, 1.0]; c = [0.3245, -0.7279, 1.0]
me, We = diag(T(a)); mn, Wn = diag(T(c)); U = We.T @ Wn; A = U**2
s13 = A[0, 2]; s12 = A[0, 1] / (1 - s13); s23 = A[1, 2] / (1 - s13)
c13 = 1 - s13; c12 = 1 - s12; c23 = 1 - s23
cosd = (A[1, 0] - s12 * c23 - c12 * s23 * s13) / (2 * np.sqrt(s12 * c12 * s23 * c23 * s13))
print('s12^2 %.4f  s13^2 %.5f  s23^2 %.4f   cos(delta) = %.4f' % (s12, s13, s23, cosd))
print('|U|:'); print(np.round(np.abs(U), 4))
# chance: 6 inequivalent solutions; windows as 3 sigma on s13^2 and [0.40, 0.62] on s23^2, against the spread of the
# twelve listed predictions (s13^2 between 0.018 and 0.165; s23^2 between 0.06 and 0.57), taken as uniform.
p13 = (6 * 0.0007) / (0.165 - 0.018); p23 = (0.57 - 0.40) / (0.57 - 0.06)
p = p13 * p23
print('rough chance per solution %.4f; at least one of six %.3f (3 sigma window)' % (p, 1 - (1 - p)**6))
p1 = (2 * 0.0007) / (0.165 - 0.018) * p23
print('same with the 1 sigma window on s13^2: %.3f' % (1 - (1 - p1)**6))
