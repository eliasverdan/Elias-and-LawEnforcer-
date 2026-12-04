import sys, pathlib, itertools
HERE = pathlib.Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3] / 'scripts' / '_deps')); sys.path.insert(0, str(HERE.parent))
import numpy as np
from proto_reconstruction import takagi, roots, random_csym, residual
RNG = np.random.default_rng(7)
import proto_reconstruction as pr
pr.RNG = RNG
pts = []
for t in range(300):
    D = np.sort(10 ** RNG.uniform(-3, 2, 3))
    V, _ = np.linalg.qr(RNG.standard_normal((3, 3)) + 1j * RNG.standard_normal((3, 3)))
    mhat = random_csym(scale=10 ** RNG.uniform(-11.5, -10))
    vt = 10 ** RNG.uniform(-13, -9) * np.exp(2j * np.pi * RNG.uniform())
    pts.append((D, V, mhat, vt))
D, V, mhat, vt = pts[212]
w = 1.18e14
Dh = np.sqrt(D)
Z = (V @ mhat @ V.T) / np.outer(Dh, Dh)
sig, UZ = takagi(Z)
print('sigma', sig, 'vt', vt, '|vt|', abs(vt), 'theta', np.angle(vt))
print('takagi residual', np.linalg.norm(UZ @ np.diag(sig) @ UZ.T - Z) / np.linalg.norm(Z))
rts = roots(sig, vt, w)
for k in range(3):
    for y in rts[k]:
        print(' k', k, 'y', y, 'per-dir residual', abs(vt * np.conj(y) + 1 / (w * y) - sig[k]) / sig[k])
for ch in itertools.product(*[range(len(r)) for r in rts]):
    y = np.array([rts[k][ch[k]] for k in range(3)])
    Y = UZ.conj() @ np.diag(y) @ UZ.conj().T
    RZ = vt * Y.conj() + np.linalg.inv(Y) / w - Z
    G = V.T @ (np.outer(Dh, Dh) * Y) @ V
    print(ch, 'Z-eq residual %.2e' % (np.linalg.norm(RZ) / np.linalg.norm(Z)), 'phys residual %.2e' % residual(G, mhat, D, V, vt, w),
          'cond(Y) %.1e' % np.linalg.cond(Y))
