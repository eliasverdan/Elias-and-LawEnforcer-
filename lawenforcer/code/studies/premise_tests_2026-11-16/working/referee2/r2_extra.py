"""Referee 2, check D: (i) Hessian at the chi2 6.417 neighbour; (ii) sII = +1 started from the known point, record
windows and free scales (is 'sII = -1 only' a statement about the form or about the v_t band?); (iii) p-values."""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent))
import r2_own as O
import pta2_models as A
import numpy as np
from scipy.stats import chi2 as CH
T = O.T
np.set_printoptions(linewidth=200, precision=4)
ph = [json.loads(l) for l in open(HERE.parent / 'pta2_posthoc.jsonl')]
vals, sig, d60 = O.data('NO')
v61, s61, _ = O.data('NO', (0.3088, 0.0067))
VT = O.VT_BAND[0]

nb = [json.loads(l) for l in open(HERE / 'r2_neighbours.jsonl')]
for rec in nb[:1]:
    p = O.from_engine(rec['x']); q = p[:15]
    chi = lambda z: float(np.sum(O.resid(np.append(z, 0.0), vals, sig, vt_direct=VT)[:18] ** 2))
    n = 15; Hf = np.zeros((n, n)); st = 2e-4
    for i in range(n):
        for j in range(i, n):
            ei = np.zeros(n); ej = np.zeros(n); ei[i] = st; ej[j] = st
            Hf[i, j] = Hf[j, i] = (chi(q+ei+ej) - chi(q+ei-ej) - chi(q-ei+ej) + chi(q-ei-ej)) / (4*st*st)
    print(f'(i) neighbour chi2 {chi(q):.5f}: eigenvalues of the finite-difference Hessian (15 coords, v_t at the edge):', np.linalg.eigvalsh(Hf))
    p0 = O.from_engine(ph[0]['x'])[:15]
    print('    chi2 on the straight segment from the 5.93 point (t=0) to it (t=1), no refit:',
          [round(chi(p0 + t * (q - p0)), 3) for t in (0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0)])

print('\n(ii) sII = +1 from the known coordinates (own fitter, 3-point, 1500 iterations; 1 unperturbed + 24 perturbed at 0.02)')
rng = np.random.default_rng(99)
for tag, x, scales, vv, ss in (('record windows, 6.0, from P1 record point', ph[0]['x'], 'programme', vals, sig),
                               ('free scales, 6.0, from P1 free point', ph[1]['x'], 'free', vals, sig),
                               ('free scales, 6.0, from P1 free-6.1 point (type II already off)', ph[3]['x'], 'free', vals, sig),
                               ('free scales, theta12 6.1, from P1 free-6.1 point', ph[3]['x'], 'free', v61, s61)):
    p = O.from_engine(x)
    c_start = float(np.sum(O.resid(p, vv, ss, sII=+1.0, scales=scales)[:18] ** 2))
    best = None
    for k in range(25):
        q0 = p + (0.02 * rng.normal(size=16) if k else 0.0)
        q, c2, viol, mp = O.fit(q0, vv, ss, sII=+1.0, scales=scales, max_nfev=1500, jac='3-point')
        if viol <= 0.01 and (best is None or c2 < best[1]):
            best = (q, c2, viol, mp)
    q, c2, viol, mp = best
    model = A.SignModel(premise='HA', form='V2', signs=(1, 1, -1), sII=+1.0, scales=scales)
    dd = dict(d60); dd['vals'], dd['sig'] = vv, ss
    Re = T.residuals_batch(model, O.to_engine(q)[None, :], dd)[0]
    b = O.build(q, sII=+1.0, scales=scales)
    print(f"  {tag}: chi2 at the start {c_start:.2f}; best after fits: own {c2:.4f}, engine {np.sum(Re[:18]**2):.4f}, max pull {mp:.2f}, "
          f"label {T.fit_label(c2, mp)}; cII {b['cII']:.3e} (floor {O.CII_FREE[0]:.0e}); v_t {b['vt']:.3e} (band {O.VT_BAND[0]:.3e}..{O.VT_BAND[1]:.3e})")

print('\n(iii) p-values')
for c, lab in ((5.92836, 'record windows 6.0'), (7.78190, 'record windows, theta12 6.1'), (5.49053, 'free scales 6.0'), (6.63019, 'free scales, theta12 6.1')):
    print(f'  chi2 {c:.3f} ({lab}): p(2 dof) {CH.sf(c, 2):.4f}   p(3 dof) {CH.sf(c, 3):.4f}')
