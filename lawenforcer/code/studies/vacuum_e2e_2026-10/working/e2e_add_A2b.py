"""E2E addition A2b (reported): step dependence of the H-loop radial curvature on R's D5 ray at kappa = 1.07."""
import sys, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import e2e_common as EC
import e2e_run as ER
cp = EC.cfg_params('R'); r = cp['r_w']; kap = 1.07
m_tree = -(2/EC.B)*(1 - 7*kap/8)*r*r
tu = ER.tune_m0(cp, kap)
out = {}
for label, m0 in (('tree', m_tree), ('tuned', tu['m0sq'])):
    f = lambda rr: EC.hloop_part(rr*EC.QD5, m0, kap, cp['mu2'], False)[0]
    ft = lambda rr: EC.V_tree(rr*EC.QD5, m0, kap)
    rows = []
    for hr in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
        h = hr*r
        d2 = (f(r + h) - 2*f(r) + f(r - h))/h**2
        d2t = (ft(r + h) - 2*ft(r) + ft(r - h))/h**2
        rows.append(dict(h_over_r=hr, hloop_d2=d2, tree_d2=d2t))
        print(f'A2b m0^2 {label} = {m0:.4e}: h/r = {hr:.0e}: H-loop d2V/dr2 = {d2:+.5e}   (tree {d2t:+.5e})', flush=True)
    ev = np.linalg.eigvalsh(EC.hess_tree(r*EC.QD5, m0, kap))
    print(f'     tree-Hessian eigenvalues at r_w: {np.sum(np.abs(ev) < 1e-12)} zero, min {ev.min():.3e}, max {ev.max():.3e}', flush=True)
    out[label] = dict(m0sq=m0, rows=rows, n_zero=int(np.sum(np.abs(ev) < 1e-12)))
(HERE/'e2e_addA2b_run1.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
