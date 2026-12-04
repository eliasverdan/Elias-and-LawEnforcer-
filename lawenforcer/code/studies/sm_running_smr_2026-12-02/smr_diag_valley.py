"""POST-RUN DIAGNOSTIC (NOT FROZEN, NOT SCORED). Written after run 1 showed that the frozen Q2(c) valley at x = 1 stops at
a_dp = 0.49 m_R (the H = 0 doublet point's projection on y_light), so its 'barrier' is just the curvature term H^2 a_dp^2
at the grid's end, not a barrier. Here, at x = 1 (convention F, case A), the valley is continued to larger amplitudes
along two coordinates: (i) y_light out to a = 4 m_R; (ii) the straight direction from D5 to the H = 0 doublet point,
t in [0, 1.3] of that distance. The other 17 coordinates are minimised at fixed coordinate (continuation).
Usage: py -3.11 -B smr_diag_valley.py  -> smr_diag_valley_output.txt / .json"""
import math
import sys
import time

sys.dont_write_bytecode = True
import smr as S

S.engine_setup()
VC = S.VC; np = S.np; minimize = S.minimize
DIM = VC.DIM
P = VC.Sub(1.0, log=S.log)
tun = P.retune_joint('F')
y_fv = P.y_fv.copy(); V_fv = P.V(y_fv, 'F'); s0 = float(y_fv[0])
import json
tF = json.loads((S.VCW / 'out' / 'vc_t_x1_F.json').read_text(encoding='utf-8'))
y_dp = minimize(lambda y: P.V_and_grad(y, 'F'), np.array(tF['T1']['distinct'][0]['y']), jac=True, method='BFGS',
                options=dict(gtol=1e-11, maxiter=3000)).x
yl = P.y_light.copy()
if float(yl @ (y_dp - y_fv)) < 0:
    yl = -yl
e_dp = (y_dp - y_fv) / np.linalg.norm(y_dp - y_fv)
L_dp = float(np.linalg.norm(y_dp - y_fv))
w = np.full(DIM, 1.0 / 6.0); w[0] = w[1] = 0.0
out = dict(V_fv=V_fv, L_dp=L_dp, rows={})
S.log(f'x = 1: s0 {s0:.6f}, V_fv {V_fv:+.6f}; |y_dp - y_fv| {L_dp:.4f} m_R; y_light . e_dp {float(yl @ e_dp):.4f}')
for H in (0.28, 0.35, 0.42):
    R = 12 * H * H

    def f(y):
        v, g = P.V_and_grad(y, 'F')
        return v + 0.5 * R * float(w @ (y * y)), g + R * w * y
    for tag, e, grid in (('light', yl, (0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0)),
                         ('to_dp', e_dp, tuple(L_dp * t for t in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.15, 1.3)))):
        Q = np.linalg.qr(np.column_stack([e, np.eye(DIM)]))[0][:, 1:DIM]
        z = np.zeros(DIM - 1); rows = []
        for a in grid:
            def fz(zz, a=a):
                v, g = f(y_fv + a * e + Q @ zz); return v, Q.T @ g
            rz = minimize(fz, z, jac=True, method='L-BFGS-B', options=dict(gtol=1e-10, ftol=1e-15, maxiter=3000))
            z = rz.x; yv = y_fv + a * e + Q @ z
            rows.append(dict(a=a, dV=float(rz.fun - V_fv), d=float(np.linalg.norm(yv[2:])),
                             A=float((yv[0] ** 2 - yv[1] ** 2) / s0 ** 2)))
        bar = max(r['dV'] for r in rows)
        out['rows'][f'{H:g}_{tag}'] = dict(rows=rows, max_dV=bar, B=8 * math.pi ** 2 * bar / (3 * H ** 4))
        S.log(f'H {H} {tag}: ' + ' '.join(f'{r["a"]:.2f}:{r["dV"]:+.3e}(d {r["d"]:.2f},A {r["A"]:+.2f})' for r in rows)
              + f' -> max dV {bar:+.4e}, B {8 * math.pi ** 2 * bar / (3 * H ** 4):.4g}')
S.jdump('smr_diag_valley.json', out)
S.log('done')
