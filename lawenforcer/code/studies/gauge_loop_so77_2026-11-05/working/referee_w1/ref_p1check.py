"""Referee check C3: own running to m_R and own multistart (BFGS on the degree-0 objective V(p)/|p|^4, 80 random + 9
structured starts, different from the author's L-BFGS-B radial-penalty objective) at selected grid points; compares
V_4(D5) at m_R and the P1 minimum with the grid records, and re-identifies the minimiser."""
import sys, json, glob, math, pathlib
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_rg_gw as R
recs = {}
for fn in sorted(glob.glob(str(R.W1DIR / 'w1_scan_out' / '*.jsonl'))):
    for l in open(fn, encoding='utf-8'):
        r = json.loads(l); recs[(r['Lb'], r['lambdaN'], r['fmax'], r['pattern'])] = r
points = [(1e16, 1.0, 0.5681, 'D'), (1e17, 0.1, 0.3, 'S'), (2.435e18, 0.03, 0.03, 'H'), (3e16, 0.0, 0.5681, 'H')]
for Lb, lN, fm, pat in points:
    res, up, dn, st = R.run(fm, pat, Lb, lN)
    cR = dn(math.log(R.MR))
    rec = recs[(Lb, lN, fm, pat)]
    best = R.sphere_min_own(cR, nstart=80, seed=7)
    info = R.orbit(best[0][1])
    vd5 = cR @ R.ID5
    print(f'Lb {Lb:.3e} lN {lN} f {fm} {pat}: V_4(D5, m_R) own {vd5:+.8f} grid {rec["VD5_mR"]:+.8f}; own multistart min {best[0][0]:+.8f} '
          f'(grid P1 min {rec["P1"]["minV"]:+.8f}); minimiser {info}; GW mu* own {res["mustar"]:.5e} grid {rec["GW"]["mustar"]:.5e}; '
          f'M_WR own {res["MWR_analytic"]:.5e} grid {rec["GW"]["MWR"]:.5e}', flush=True)
    ev = R.sph_hess_min(cR)
    nz = ev[np.abs(ev) > 1e-9 * np.abs(ev).max()]
    print(f'     own spherical Hessian at D5_R (m_R): min nonzero eig {nz.min():+.4e} (grid {rec["sphHess_min_D5"]:+.4e})', flush=True)
