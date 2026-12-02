"""Check IH-R, the curvature threshold at Check RI's points (PROTOCOL_IHR s.2.2) and control IHR-C3. Check IH's ih_x is
imported read-only.

At each k in {1/2, 1, 2}: IHSub at Check LD's RI point (x_k = e^tau_vac, s0, m_t^2), align (light_direction +
retune_joint('H') until s0 and r1 move by < 1e-9), X's own K/2B, xi_dir without and with dV_R, delta_thr; then
xi_eff(k) = (1/6)(1 - K/2B) with Check LD's F values + delta_thr(k).

EXPECTED OUTCOME (written before the first run; PROTOCOL_IHR s.5): the alignment converges in 2-3 rounds; delta_thr
about -0.025, -0.011 and -0.0025 at k = 1/2, 1, 2 (Q3 ranges); xi_eff about -0.058, -0.048 and -0.058; the formula check
passes at every point.

Usage: py -3.11 ihr_xi.py  (with VC_CACHE set to Check VC's cache)    Output: out/ihr_xi.json; stdout to
ihr_xi_run<N>_output.txt. Results go to NOTE.md, not into this file.
"""
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
t0 = time.time()
import ihr_common as HC   # noqa: E402
sys.path.insert(1, str(HC.IHW))
import ih_x as IX   # noqa: E402  (Check IH, read-only)
import numpy as np   # noqa: E402

fn = HC.OUT / 'ihr_xi.json'


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


out = dict(setup_sec=round(time.time() - t0, 1), k={})
for k in HC.K_ALL:
    p = HC.ri_point(k)
    F = HC.ri_F(k)
    log(f'k = {k}: RI point x {p["x"]:.6f} (tau_vac {p["tau_vac"]:+.6f}; F tau {F["tau"]:+.6f}), s0 {p["s0"]:.8f}, '
        f'm_t^2 {p["mt2"]:+.8f}')
    sub = IX.IHSub(p['x'], p['s0'], p['mt2'], log=log)
    r1, hist = IX.align(sub, log=log)
    w = np.linalg.eigvalsh(sub.doublet_hessian('H'))
    kb = IX.k2b(sub, 'H')
    log(f'  X K/2B {kb["K2B"]:.6f}; xi formula {kb["xi_formula"]:+.7f}')
    log('  direct response, no dV_R:')
    d0 = IX.xi_direct(sub, 'H', False, log=log)
    log('  direct response, with dV_R:')
    d1 = IX.xi_direct(sub, 'H', True, log=log)
    dthr = d1['xi_dir'] - d0['xi_dir']
    tol = max(HC.C3_REL * abs(kb['xi_formula']), HC.C3_ABS)
    last = hist[-1]
    c3 = dict(converged=bool(last['ds'] < 1e-9 and last['dr'] < 1e-9), rounds=len(hist),
              spread=float(w[3] - w[0]), gap=float(w[4] - w[3]),
              fourfold=bool((w[3] - w[0]) < 1e-8 * (w[4] - w[3])),
              formula_diff=d0['xi_dir'] - kb['xi_formula'], tol=tol,
              formula_ok=bool(abs(d0['xi_dir'] - kb['xi_formula']) <= tol))
    c3['PASS'] = bool(c3['converged'] and c3['fourfold'] and c3['formula_ok'])
    xt = (1.0 / 6.0) * (1.0 - F['K2B'])
    ent = dict(k=k, point=p, F=F, align=hist, s0=float(sub.y_fv[0]), mt2=float(sub.mt2), levels=w[:6].tolist(),
               k2b_X=kb, direct_no_thr=d0, direct_thr=d1, delta_thr=dthr, xi_tree=xt, xi_eff=xt + dthr, C3=c3,
               G=sub.G_source)
    out['k'][HC.key(k)] = ent
    log(f'  delta_thr {dthr:+.6e}; xi_tree (F) {xt:+.7f}; xi_eff {xt + dthr:+.7f}; IHR-C3 {c3["PASS"]} (converged '
        f'{c3["converged"]} in {c3["rounds"]}, four-fold {c3["fourfold"]}, formula diff {c3["formula_diff"]:+.1e} tol '
        f'{tol:.1e})  ({time.time() - t0:.0f} s)')
    HC.save(fn, out)
    del sub
out['provenance'] = dict(IX.module_hashes(), **HC.provenance(__file__, HERE / 'ihr_common.py'))
out['sec'] = round(time.time() - t0, 1)
IX.VC.EN.restore_setting()
HC.save(fn, out)
log('done')
