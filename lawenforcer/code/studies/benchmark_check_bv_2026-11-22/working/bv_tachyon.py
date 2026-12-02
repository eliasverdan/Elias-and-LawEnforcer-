"""Check BV, diagnostic D-T (not a protocol control; written after BV-C4 found no tachyon-free plane point at m_R):
which scalar is tachyonic at the tree D5 point with m_t^2 = 0, at K1's couplings?
At x = mu/m_R in (1, 2, 2.99, 4, 6, 8) (x >= 1 from the engine's down-run; x = 1 also from own_matching): the tree mass
matrix M = H_D5(c) (units s = 1), its lowest eigenvalues, and for the lowest eigenvector its overlap with the radial
direction n, with the doublet coordinates, and its weight per field group; the radial curvature n.M.n against 12 a0
(a0 the plane's s^4 coefficient). Also at x = 1 with the 108 PQ-charged couplings (entries 83..190) set to zero.

EXPECTED OUTCOME (written before the first run): the tachyon is the radial (scalon) direction, from lambda_D5(m_R) < 0
below the GW vacuum (v/m_R = 2.99); it disappears near x ~ 3-4.

Usage: py -3.11 bv_tachyon.py    Output: bv_tachyon_run<N>_output.txt (stdout), out/bv_tachyon.json.
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bv_common as Bc   # noqa: E402

t0 = time.time()
hs = Bc.hs; S = Bc.S; C = Bc.C; Bas = S.M.B
pt = Bc.point(1)
r = pt['r']
n = np.array(S.nD5, float); n /= np.linalg.norm(n)
PD = np.zeros(C.n); PD[hs.H.DOUB] = 1.0
H_D5 = np.array(S.H_D5)
print(f'K = {Bas.K}, n = {C.n}; H_D5 {H_D5.shape}; |n| 1; doublet coords {int(PD.sum())}  ({time.time() - t0:.0f} s)', flush=True)


def analyse(c, label):
    M = np.tensordot(c, H_D5, axes=1)
    w, U = np.linalg.eigh(M)
    a0 = float(c @ Bas.val(n))
    rad = float(n @ M @ n)
    rows = []
    for i in range(4):
        e = U[:, i]
        grp = {name: float(np.sum(e[C.off[name]:C.off[name] + 2 * C.nc[name]] ** 2)) for name, _ in C.fields}
        top = sorted(grp.items(), key=lambda kv: -kv[1])[:3]
        rows.append(dict(m2=float(w[i]), overlap_n=float((e @ n) ** 2), doublet_weight=float(np.sum(PD * e * e)), top_groups=top))
    nneg = int((w < -1e-12 * abs(w).max()).sum())
    print(f'{label}: a0 (s^4 coeff) {a0:+.6e}, n.M.n {rad:+.6e} (12 a0 {12 * a0:+.6e}); negative eigenvalues {nneg}; '
          f'lowest {", ".join(f"{x:+.3e}" for x in w[:6])}; max {w.max():.3e}', flush=True)
    for i, rw in enumerate(rows):
        print(f'    #{i}: m2 {rw["m2"]:+.4e}  |<n|e>|^2 {rw["overlap_n"]:.4f}  doublet weight {rw["doublet_weight"]:.4f}  groups '
              + ', '.join(f'{k} {v:.3f}' for k, v in rw['top_groups']), flush=True)
    return dict(label=label, a0=a0, radial=rad, n_negative=nneg, lowest=[float(x) for x in w[:8]], rows=rows)


out = dict(scales=[])
sc1 = Bc.at_scale(pt, 1.0)
out['scales'].append(analyse(sc1['c'], 'x 1 (own_matching couplings)'))
for x in (1.0, 2.0, 2.99, 4.0, 6.0, 8.0):
    c = np.array(r['sd'].sol(math.log(x * Bc.MR)), float)
    out['scales'].append(dict(x=x, **analyse(c, f'x {x} (engine down-run)')))
c0 = np.array(sc1['c'], float).copy()
c0[83:] = 0.0
out['pq_off_x1'] = analyse(c0, 'x 1, PQ-charged couplings (83..190) set to zero')
Bc.EN.restore_setting()
(HERE / 'out' / 'bv_tachyon.json').write_text(json.dumps(Bc.clean(out), indent=1), encoding='utf-8')
print(f'done ({time.time() - t0:.0f} s)', flush=True)
