"""Check VC, controls VC-C1 to VC-C5 (PROTOCOL_VC s.4), at x = 0.5, 1, 2:
 C1  V0 on X equals c . B.val(E y) + m_t^2/2 |d|^2 (5 points, 1e-10 relative); at x = 1, V0 and the heavy-only V1 on
     the plane s n + h r equal Check RI's FastPlane (r = r(1), tau = 0) (4 points, 1e-10);
 C2  the analytic gradients (H, F; the thermal one at T = 0.3 m_R, x = 1) equal central differences (1e-5 relative);
     the vector and fermion pieces equal the engine's C.mass2 and ys (3 points, 1e-12);
 C3  at each x and in both conventions: |grad V(y_fv)| <= 1e-6; the re-tuning of s.1 (m_t^2 shifted so that the
     lowest doublet-block eigenvalue of the X-Hessian at y_fv is zero) moves Check BV's m_t^2 by at most 1e-4 m_R^2,
     leaves a residual |w| <= 1e-9, and its light eigenvector overlaps r(x) by >= 0.999 (Check BV's tuning reproduced);
 C4  |V_F(mirror) - V_F(D5)| <= 1e-9 |V_fv| at each x (parity);
 C5  the upper-bound machinery returns 8 pi^2 / (3 |lambda|) to 1e-4 for a pure quartic (lambda = -0.01) on a straight
     path, at three amplitudes.

EXPECTED OUTCOME (written before the first run): all pass (Q1, 85 %).
RUN 1 RESULT (vc_controls_run1_output.txt): C1, C2, C4 pass at every x; C3 FAILS at every x (m_t^2 shift 1.5e-3 to
 2.7e-2 m_R^2; F not stationary at BV's s0; one-vector overlap 0.11-0.98); C5 FAILS (0.28, 2.24, 59.1 against 2631.89).
 For run 2 (DEVIATIONS_VC.txt, written first): C3 also reports r(x)'s weight in the lowest (four-fold) multiplet (D1)
 and takes F at its own stationary point (D2), thresholds unchanged; C5 uses the fixed profile code of vc_common (D4).

Usage: py -3.11 vc_controls.py    Output: out/vc_controls.json; stdout to vc_controls_run<N>_output.txt.
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np   # noqa: E402
from scipy.special import gamma as Gam   # noqa: E402

t0 = time.time()
import vc_common as VC   # noqa: E402

RC = VC.RC
out = dict(setup_sec=VC.SETUP_SEC, x={}, driver_sha256=VC.file_sha(__file__), common_sha256=VC.file_sha(VC.__file__))
TRAP = getattr(np, 'trapezoid', None) or np.trapz


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def save():
    out['sec'] = round(time.time() - t0, 1)
    (VC.OUT / 'vc_controls.json').write_text(json.dumps(VC.clean(out), indent=1), encoding='utf-8')


def fd_grad(fun, y, h=1e-5):
    g = np.zeros(len(y))
    for a in range(len(y)):
        e = np.zeros(len(y)); e[a] = h
        g[a] = (fun(y + e) - fun(y - e)) / (2 * h)
    return g


for x in (0.5, 1.0, 2.0):
    P = VC.Sub(x, log=log)
    res = {}
    rng = np.random.default_rng(int(100 * x))
    pts = []
    for k in range(5):
        y = P.y_fv.copy(); y[0] += 0.3 * rng.normal(); y[1] = 0.2 * rng.normal(); y[2:] = 0.3 * rng.normal(size=16)
        pts.append(y)
    w0 = max(abs(P.V0(y) - (float(P.c @ VC.B.val(VC.E @ y)) + 0.5 * P.mt2 * float(np.sum(y[2:] ** 2))))
             / abs(P.V0(y)) for y in pts)
    res['C1_V0'] = w0
    if x == 1.0:
        fp = RC.FastPlane(r=P.r); snap = fp.at(0.0); wp = 0.0
        for s, h in ((2.98, 0.0), (2.98, 0.05), (2.5, 0.1), (3.2, -0.07)):
            y = s * VC.coords(VC.n_D5) + h * P.y_r
            wp = max(wp, abs(P.V0(y) - RC.FastPlane.V0(snap, s, h, P.mt2)) / abs(RC.FastPlane.V0(snap, s, h, P.mt2)),
                     abs(P.V1(y, 'H') - fp.V1(s, h, P.mt2, 0.0)) / abs(fp.V1(s, h, P.mt2, 0.0)))
        res['C1_plane'] = wp
    wg = {}
    for conv in ('H', 'F'):
        wg[conv] = max(float(np.abs(P.grad(y, conv) - fd_grad(lambda z: P.V(z, conv), y)).max()
                             / np.abs(fd_grad(lambda z: P.V(z, conv), y)).max()) for y in pts[:4])
    if x == 1.0:
        wg['thermal'] = max(float(np.abs(P.VT_and_grad(y, 0.3)[1] - fd_grad(lambda z: P.VT_and_grad(z, 0.3)[0], y)).max()
                                  / np.abs(fd_grad(lambda z: P.VT_and_grad(z, 0.3)[0], y)).max()) for y in pts[:3])
    res['C2_grad'] = wg
    wv = 0.0; wf = 0.0
    for y in pts[:3]:
        phi = VC.E @ y
        U = P.Uv(y); wv = max(wv, float(np.abs(U.T @ U - VC.C.mass2(phi, P.gg)).max() / np.abs(U.T @ U).max()))
        for F, cpf in zip(P.MF(y), P.fam):
            F2 = sum(cpf[k] * VC.S.M.ys[k](phi) for k in VC.S.names)
            wf = max(wf, float(np.abs(F - F2).max() / max(np.abs(F2).max(), 1e-300)))
    res['C2_vec'] = wv; res['C2_ferm'] = wf
    vD = P.V(P.y_fv, 'F'); vM = P.V(P.y_mirror, 'F')
    res['C4'] = dict(V_D5=vD, V_mirror=vM, rel=abs(vM - vD) / abs(vD))
    m_bv = P.mt2; y_bv = P.y_fv.copy(); c3 = {}
    for conv in ('H', 'F'):
        P.mt2 = m_bv; P.y_fv = y_bv.copy()
        g_bv = float(np.abs(P.grad(P.y_fv, conv)).max())
        wgt_bv, mult_bv = P.multiplet_weight(conv)             # DEVIATIONS_VC D1, at Check BV's point
        tune = P.retune_joint(conv)                            # DEVIATIONS_VC D2, D6
        tune.pop('history', None)
        c3[conv] = dict(grad_at_bv_s0=g_bv, r_weight_lowest_at_bv=wgt_bv, fv=dict(s=tune['s']), **tune)
    P.mt2 = m_bv; P.y_fv = y_bv; P.y_mirror = np.zeros(VC.DIM); P.y_mirror[1] = P.s0
    res['C3'] = c3
    ok3 = all(c3[k]['grad'] <= 1e-6 and abs(c3[k]['shift']) <= 1e-4 and abs(c3[k]['residual']) <= 1e-9
              and c3[k]['overlap_multiplet'] >= 0.999 for k in ('H', 'F'))
    res['pass'] = dict(C1=(w0 < 1e-10) and (res.get('C1_plane', 0.0) < 1e-10),
                       C2=all(v < 1e-5 for v in wg.values()) and wv < 1e-12 and wf < 1e-12,
                       C3=ok3, C4=res['C4']['rel'] <= 1e-9)
    out['x'][str(x)] = res
    log(f'x = {x}: C1 V0 {w0:.1e} plane {res.get("C1_plane")}; C2 grad {wg}, vec {wv:.1e}, ferm {wf:.1e}; C3 ' +
        '; '.join(f"{k}: grad at BV s0 {v['grad_at_bv_s0']:.1e}, at y_fv {v['grad']:.1e} (s {v['fv']['s']:.6f}), "
                  f"s shift {v['ds']:+.2e}, m_t^2 shift {v['shift']:+.2e}, residual {v['residual']:+.1e}, r weight in "
                  f"the lowest multiplet (x{v['multiplicity']}) {v['r_weight_lowest']:.5f} (at BV's point "
                  f"{v['r_weight_lowest_at_bv']:.5f}; overlap {v['overlap_multiplet']:.5f}), {v['iterations']} iterations"
                  for k, v in c3.items()) +
        f'; C4 {res["C4"]["rel"]:.1e} -> {res["pass"]}')
    save()
# C5 (the same profile and trial code as T3; DEVIATIONS_VC D4)
lam = -0.01; L = 10.0
prof = VC.make_profile(lambda s: lam / 4 * s ** 4, L)
c5 = [VC.S_trial(prof, A, 1.0) for A in (0.5, 1.0, 3.0)]
exact = 8 * math.pi ** 2 / (3 * abs(lam))
extra = {}
for q in (0.75, 1.5):                                         # reported: the analytic value for the pure quartic
    ex_q = math.pi ** 2 * VC.I_q(q) ** 2 * Gam(4 * q) / (abs(lam) * Gam(4 * q - 2))
    extra[str(q)] = dict(S=VC.S_trial(prof, 1.0, q), exact=ex_q)
out['C5'] = dict(S=c5, exact=exact, worst=max(abs(s - exact) / exact for s in c5), other_q=extra)
out['C5']['pass'] = out['C5']['worst'] < 1e-4
log(f'C5: {c5} against {exact:.4f}: worst {out["C5"]["worst"]:.1e} -> {out["C5"]["pass"]}; other q: {extra}')
out['all_pass'] = all(all(v['pass'].values()) for v in out['x'].values()) and out['C5']['pass']
log(f'all pass: {out["all_pass"]}')
VC.EN.restore_setting()
save()
