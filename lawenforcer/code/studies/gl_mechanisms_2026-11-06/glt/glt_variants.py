"""GL-T reading (deviation D1; written after the freeze; cannot change a verdict): the band-edge variants M_WR = 0.6 and
1.7 m_R recomputed with the one-loop vacuum condition solved for mu2 of either sign (the decisive chain's Ray.vacuum
searches mu2 > 0 only). At every admissible solution with M_h in [112, 138] GeV on branch +1 (the two m_b/m_tau branches
agree to < 0.01 GeV in the scan), the matching of the chain (glt_lib pieces, unchanged) is rebuilt at v = kappa v0
(kappa = 0.6, 1.0 as a check of the primary, 1.7) with mu2 from a sign scan of V'(v; mu2) on [-4, 4] x 2 lam_D5 v^2 and
brentq. Output: out/VARIANTS.jsonl and stdout (glt_variants_run<N>_output.txt)."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.optimize import brentq
import glt_lib as T
FROZEN = T.assert_frozen()
G = T.G
B1 = (1.0, 1.0)
recs = T.load_records(sorted((HERE / 'out').glob('SCAN_w*.jsonl')) + sorted((HERE / 'out').glob('REFINE_w*.jsonl')))
CASE = {'1e-05H_mR': (1e-05, 'H'), '0.4D_mR': (0.4, 'D'), '0.5681D_mR': (0.5681, 'D'), '0.5681S_mR': (0.5681, 'S')}
KEYS = sys.argv[1:] or list(CASE)                                    # optional case filter (setting keys)
pick = [r for r in recs if r.get('kind') == 'solution' and r.get('admissible') and r['match'].get('Mh') is not None
        and 112.0 <= r['match']['Mh'] <= 138.0 and r['sig'] == 1      # near the window; branch +1 (the two branches agree)
        and r['key'] in KEYS]
seen = set(); todo = []
for r in pick:
    k = (r['key'], round(r['Lb']), r['sig'], r['model'], r.get('tb_grid'), round(r['y'], 9), round(r['s'], 9))
    if k not in seen:
        seen.add(k); todo.append(r)
fout = open(HERE / 'out' / 'VARIANTS.jsonl', 'a', encoding='utf-8')
hs = G.HS(); ev = G.Evaluator(hs); H = hs.H; S = hs.S
CH = T.P1Chain(hs, ev, lN=1e4, cfg=B1)
print(f'GL-T variants reading; frozen {FROZEN[:16]}; {len(todo)} solutions', flush=True)


def vacuum_any_sign(ray, v):
    m0 = 2 * ray.lam * v * v
    grid = np.linspace(-4 * m0, 4 * m0, 161)
    f = np.array([ray.dV(v, m) for m in grid])
    roots = [brentq(lambda m: ray.dV(v, m), a, b, xtol=1e-14 * m0, rtol=1e-14, maxiter=200)
             for a, b, fa, fb in zip(grid, grid[1:], f, f[1:]) if np.isfinite(fa) and np.isfinite(fb) and fa * fb < 0]
    out = []
    for mu2 in roots:
        d2 = ray.d2V(v, mu2)
        out.append(dict(mu2=float(mu2), mu2_over_tree=float(mu2 / m0), B_rad=float(d2 / (8 * v * v)), minimum=bool(d2 > 0)))
    return out


for rec in todo:
    t0 = time.time()
    case = CASE[rec['key']]; st = G.Setting(case[0], case[1], label='m_R')
    r = ev.at(st, rec['Lb'], B1, rec['y'], rec['s'], want_gw=False, lN=1e4)
    c, beta, d, LS, u0 = CH.light(st, r, rec['sig'], rec['y'], rec['s'])
    c_m = r['c_m']; g_m, fam_m = hs.unpack(r['su'].sol(math.log(st.mend)))
    h = LS['h']; rdir = H.real_dir(h); E = LS['M4'][:2, 2:]; lam_h = LS['lam']
    v0 = T.v_of_MWR(hs, g_m, T.MR)
    ray = T.Ray(hs, c_m, g_m, fam_m, st.mend)
    (lD, Kp, Lh), _ = H.plane(c_m, rdir)
    hbd = float(np.real(h.conj() @ np.block([[r['bl']['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), r['bl']['Md']]]) @ h))
    K = Kp + (lam_h - hbd) / 2
    pl = T.Plane(hs, c_m, rdir); Eh = hs.E_hess(E)
    res = dict(kind='variants', key=rec['key'], Lb=rec['Lb'], sig=rec['sig'], model=rec['model'], tb_grid=rec.get('tb_grid'),
               y=rec['y'], s=rec['s'], primary=dict(Mh=rec['match']['Mh'], lam=rec['match']['lam'], admissible=rec.get('admissible')),
               variants={})
    for kap in (0.6, 1.0, 1.7):
        vv = kap * v0
        sols = [x for x in vacuum_any_sign(ray, vv) if x['minimum']]
        if not sols:
            res['variants'][f'MWR_{kap}'] = dict(vacuum=False); continue
        vac = min(sols, key=lambda x: abs(x['mu2_over_tree'] - 1))
        dl_mf, _, _ = T.tree_multifield_P1(hs, pl, c_m, rdir, lam_h, Eh, vac['mu2'] / vv ** 2)
        Wf = T.Wplane(hs, pl, g_m, fam_m, vv, vac['mu2'], lam_h, E, st.mend, rdir)
        w2, w4, _ = T.b_coefs(Wf, 1.0)
        dl1 = 4 * w4 / vv ** 4
        dK1, _ = T.cubic_1loop(Wf, vv)
        Br = vac['B_rad']
        two = 4 * (Lh - K * K / (4 * Br)); dlc = -(2 * K * dK1 + dK1 * dK1) / Br
        lam = two + dl_mf + dl1 + dlc
        Mh, lMt = G.Mh_of_at(lam, st.mend)
        stb = G.stability_at(lMt, st.mend) if Mh is not None else None
        res['variants'][f'MWR_{kap}'] = dict(vacuum=True, n_roots=len(sols), mu2_over_tree=vac['mu2_over_tree'], B_rad=Br,
                                            two_field=two, dl_1loop=dl1, dl_cubic=dlc, lam=lam, Mh=Mh,
                                            long_lived=(None if stb is None else bool(stb['stable'] or stb['long_lived'])))
    fout.write(json.dumps(G.clean(res)) + '\n'); fout.flush()
    vs = {k: (round(v['Mh'], 2) if v.get('Mh') else None, round(v.get('mu2_over_tree', float('nan')), 3)) for k, v in res['variants'].items()}
    print(f"{rec['key']} Lb {rec['Lb']:.4e} sig {rec['sig']:+d} {rec['model']} tb {rec.get('tb_grid')}: primary Mh "
          f"{rec['match']['Mh']} | variants (Mh, mu2/tree) {vs} ({time.time() - t0:.0f} s)", flush=True)
print('done', flush=True)
