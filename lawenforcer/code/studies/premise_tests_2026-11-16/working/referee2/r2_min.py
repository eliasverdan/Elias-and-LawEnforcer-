"""Referee 2, check B: is the chi2 5.93 point a minimum? Line scans along the soft Gauss-Newton directions (15 free
coordinates, v_t held at the band edge) and along ln v_t; neighbours found by small perturbations (own fitter)."""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent))
import r2_own as O
import pta2_models as A
import numpy as np
T = O.T
np.set_printoptions(linewidth=200, precision=5)
ph = [json.loads(l) for l in open(HERE.parent / 'pta2_posthoc.jsonl')]
vals, sig, d60 = O.data('NO')
p = O.from_engine(ph[0]['x'])
chi = lambda q: float(np.sum(O.resid(q, vals, sig)[:18] ** 2))
c0 = chi(p)
print('chi2 at the point', c0)
J = np.zeros((18, 15))
for k in range(15):
    hk = 1e-6 * max(1.0, abs(p[k])); pp = p.copy(); pm = p.copy(); pp[k] += hk; pm[k] -= hk
    J[:, k] = (O.resid(pp, vals, sig)[:18] - O.resid(pm, vals, sig)[:18]) / (2 * hk)
R = O.resid(p, vals, sig)[:18]
g = 2 * J.T @ R
ev, V = np.linalg.eigh(2 * J.T @ J)
print('gradient (15 coords):', g, ' norm', np.linalg.norm(g))
print('GN Hessian eigenvalues:', ev)
print('Newton decrement estimate g^T H^-1 g / 2 =', 0.5 * g @ np.linalg.solve(2 * J.T @ J, g))
print('line scans along the 5 softest GN eigenvectors: t in units of the GN 1-sigma (delta chi2 = 1 in the GN model)')
for i in range(5):
    v = np.zeros(16); v[:15] = V[:, i]
    sc = math.sqrt(2.0 / ev[i])
    row = []
    for t in (-2, -1, -0.5, -0.1, 0.1, 0.5, 1, 2):
        row.append('%+.1f: %+.4f' % (t, chi(p + t * sc * v) - c0))
    print(f'  ev {ev[i]:.3g}: ' + '  '.join(row))
print('scan in ln v_t (inside the band only; below it is forbidden):')
for dl in (0.0, 0.01, 0.05, 0.1, 0.3, 1.0):
    q = p.copy()
    r = O.resid(q, vals, sig, vt_direct=O.VT_BAND[0] * math.exp(dl))
    rm = O.resid(q, vals, sig, vt_direct=O.VT_BAND[0] * math.exp(-dl))
    print(f'  ln(v_t/lo) = +{dl}: chi2 {np.sum(r[:18]**2):.4f}    (-{dl}, outside the band: {np.sum(rm[:18]**2):.4f})   [others not refitted]')

# neighbours: own fitter from small perturbations
rng = np.random.default_rng(777)
model = A.SignModel(premise='HA', form='V2', signs=(1, 1, -1), sII=-1.0, scales='programme')
found = []
for sc in (0.02, 0.05, 0.1):
    ends = []
    for k in range(40):
        q0 = p + sc * rng.normal(size=16)
        q, c2, viol, mp = O.fit(q0, vals, sig, max_nfev=1500, jac='3-point')
        ends.append((c2, viol, mp, q))
    cs = np.array([e[0] for e in ends])
    print(f'own fitter, perturbation scale {sc}: 40 restarts; ends within 1e-3 of {c0:.4f}: {int((np.abs(cs-c0)<1e-3).sum())}; '
          f'<= 9: {int((cs<=9).sum())}; lower than the point by > 1e-4: {int((cs<c0-1e-4).sum())}; sorted head {np.sort(cs)[:14].round(4).tolist()}')
    found += [e for e in ends if e[0] <= 9.5 and abs(e[0] - c0) > 1e-3]
seen = []
for c2, viol, mp, q in sorted(found, key=lambda e: e[0]):
    if any(abs(c2 - s) < 1e-3 for s in seen):
        continue
    seen.append(c2)
    x = O.to_engine(q)
    rec = T.fit_one(model, d60, x, None, 3000)               # the engine's own polish from my end point
    sm = T.summary(model, rec['x'], d60)
    b = O.build(O.from_engine(rec['x']))
    print(f"\n distinct neighbour: own chi2 {c2:.5f} (viol {viol:.1e}, max pull {mp:.2f}); engine polish (3000) -> chi2 {rec['chi2']:.5f}, "
          f"max pull {rec['max_pull']:.2f}, viol {rec['viol']:.1e}, status {rec['status']}, label {T.fit_label(rec['chi2'], rec['max_pull'])}")
    print('   H', b['h'], 'F', b['f'], "G'", b['g'])
    print(f"   r {b['r']:.5g} s {b['s']:.5g} t_u {b['tu']:.5g} t_e {b['te']:.5g} t_D {b['tD']:.5g} v126 {b['v126']:.5g} window {tuple(float(w) for w in b['win'])} "
          f"v_t/lo {b['vt']/O.VT_BAND[0]:.6f} v_t/hi {b['vt']/O.VT_BAND[1]:.6f}")
    print(f"   delta_PMNS {sm['delta_pmns_deg']:.2f}; m_lightest {sm['m_lightest_low_eV']:.4e} eV; m_bb {sm['mbb_low_eV']:.3e}; heavy {['%.2e' % m for m in sm['heavy_masses_GeV']]}")
    print('   pulls:', ', '.join(f'{n} {v:+.2f}' for n, v in sorted(sm['pulls'].items(), key=lambda t: -abs(t[1]))[:6]))
    print('   distance from the 5.93 point in the 16 coordinates (max abs diff):', np.max(np.abs(O.from_engine(rec['x']) - p)).round(4),
          ' per coordinate:', (O.from_engine(rec['x']) - p).round(3))
    with open(HERE / 'r2_neighbours.jsonl', 'a') as fh:
        fh.write(json.dumps(dict(chi2=rec['chi2'], max_pull=rec['max_pull'], x=np.asarray(rec['x']).tolist())) + '\n')
