"""Check VC: debugging of vc_common before the freeze (no label quantity). At x = 1 only, at the D5 vacuum, small
displacements from it and random points of small norm (|y| <= 3.5, doublet part <= 0.3):
 - V0 on X against the engine's c . B.val(E y);
 - V0 and the heavy-only V1 on the plane (s n + h r) against Check RI's FastPlane at tau = 0;
 - C.mass2 against the bilinear vector pieces;
 - the analytic gradients (H, F, and the thermal one at T = 0.3) against central differences.

Usage: py -3.11 vc_debug.py    Output: stdout.
"""
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np   # noqa: E402

t0 = time.time()
import vc_common as VC   # noqa: E402

print(f'set-up {VC.SETUP_SEC} s; S_CRIT {VC.S_CRIT:.2f}', flush=True)
P = VC.Sub(1.0)
RC = VC.RC
rng = np.random.default_rng(7)
pts = [P.y_fv.copy()]
for k in range(4):
    y = P.y_fv.copy(); y[2:] = 0.05 * rng.normal(size=16); y[1] = 0.02 * rng.normal(); y[0] += 0.05 * rng.normal()
    pts.append(y)
for k in range(3):
    y = np.zeros(VC.DIM); y[0] = rng.uniform(1.5, 3.5); y[1] = rng.uniform(0, 0.5); y[2:] = 0.3 * rng.normal(size=16) / 4
    pts.append(y)
w0 = 0.0
for y in pts:
    a = P.V0(y); b = float(P.c @ VC.B.val(VC.E @ y)) + 0.5 * P.mt2 * float(np.sum(y[2:] ** 2))
    w0 = max(w0, abs(a - b) / max(abs(b), 1e-12))
print(f'V0 vs c.B.val: worst relative {w0:.1e}', flush=True)
fp = RC.FastPlane(r=P.r)
snap = fp.at(0.0)
wp = 0.0
for s, h in ((2.98, 0.0), (2.98, 0.05), (2.5, 0.1), (3.2, -0.07)):
    y = s * VC.coords(VC.n_D5) + h * P.y_r
    a0, b0 = P.V0(y), RC.FastPlane.V0(snap, s, h, P.mt2)
    a1, b1 = P.V1(y, 'H'), fp.V1(s, h, P.mt2, 0.0)
    wp = max(wp, abs(a0 - b0) / abs(b0), abs(a1 - b1) / abs(b1))
    print(f'  plane ({s}, {h}): V0 {a0:+.12e} vs {b0:+.12e}; V1h {a1:+.12e} vs {b1:+.12e}', flush=True)
print(f'plane vs FastPlane: worst relative {wp:.1e}', flush=True)
wv = 0.0
for y in pts:
    U = P.Uv(y); Mv = U.T @ U; Mv2 = VC.C.mass2(VC.E @ y, P.gg)
    wv = max(wv, float(np.abs(Mv - Mv2).max() / np.abs(Mv2).max()))
print(f'vector masses: worst relative {wv:.1e}', flush=True)
for conv in ('H', 'F'):
    wg = 0.0
    for y in pts[1:]:
        g = P.grad(y, conv)
        gn = np.zeros(VC.DIM); h = 1e-5
        for a in range(VC.DIM):
            e = np.zeros(VC.DIM); e[a] = h
            gn[a] = (P.V(y + e, conv) - P.V(y - e, conv)) / (2 * h)
        wg = max(wg, float(np.abs(g - gn).max() / max(np.abs(gn).max(), 1e-12)))
    print(f'gradient {conv}: worst relative {wg:.1e}', flush=True)
wg = 0.0
for y in pts[1:4]:
    v, g = P.VT_and_grad(y, 0.3)
    gn = np.zeros(VC.DIM); h = 1e-5
    for a in range(VC.DIM):
        e = np.zeros(VC.DIM); e[a] = h
        gn[a] = (P.VT_and_grad(y + e, 0.3)[0] - P.VT_and_grad(y - e, 0.3)[0]) / (2 * h)
    wg = max(wg, float(np.abs(g - gn).max() / max(np.abs(gn).max(), 1e-12)))
print(f'thermal gradient (T = 0.3 m_R): worst relative {wg:.1e}', flush=True)
t1 = time.time()
for _ in range(10):
    P.V_and_grad(pts[3], 'H')
print(f'V_and_grad: {(time.time() - t1) / 10 * 1000:.0f} ms per call', flush=True)
gfv = P.grad(P.y_fv, 'H')
print(f'gradient at the D5 vacuum (H): {np.abs(gfv).max():.2e}', flush=True)
VC.EN.restore_setting()
print(f'done {time.time() - t0:.0f} s', flush=True)
