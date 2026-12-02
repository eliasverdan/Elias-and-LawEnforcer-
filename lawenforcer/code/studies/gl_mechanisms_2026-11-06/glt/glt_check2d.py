"""GL-T assembly check of the P1 matching (written after the freeze; a control, reported, decides nothing).
At chosen solution records, the two-field one-loop potential on the (n_D5, r) plane (units v = 1),
    V2(a, b) = [V_ray(a v) - V_ray(v)]/v^4 + K (a^2 - 1) b^2 + Lam_h b^4
               + [W(a, b) - W(a, 0) - W(1, b) + W(1, 0)]/v^4 + [W(1, b) - W(1, 0) - w2(1) b^2]/v^4,
(the doublet tuned massless at a = 1 at one loop; V_ray the Ray of the chain, W the chain's heavy one-loop potential) is
minimised over the radial position a at b = 0.004, 0.006, 0.008, and its b^4 coefficient is compared with the chain's
Lam_h + w4/v^4 - (K + dK1)^2/(4 B_rad) = (lambda - dl_mf)/4.
Usage: python glt_check2d.py [n]  (the n window or admissible solutions nearest 125.2 GeV; default 3).
Output: stdout (glt_check2d_run<N>_output.txt)."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.optimize import minimize_scalar
import glt_lib as T
FROZEN = T.assert_frozen()
G = T.G
B1 = (1.0, 1.0)
NPICK = int(sys.argv[1]) if len(sys.argv) > 1 else 3
recs = T.load_records(sorted((HERE / 'out').glob('SCAN_w*.jsonl')) + sorted((HERE / 'out').glob('REFINE_w*.jsonl')))
cand = [r for r in recs if r.get('kind') == 'solution' and T.sc_order(r) and r['match'].get('Mh') is not None]
cand = sorted(cand, key=lambda r: abs(r['match']['Mh'] - 125.2))[:NPICK]
CASE = {'1e-05H_mR': (1e-05, 'H'), '0.4D_mR': (0.4, 'D'), '0.5681D_mR': (0.5681, 'D'), '0.5681S_mR': (0.5681, 'S')}
hs = G.HS(); ev = G.Evaluator(hs); H = hs.H; S = hs.S
CH = T.P1Chain(hs, ev, lN=1e4, cfg=B1)
for rec in cand:
    t0 = time.time()
    case = CASE[rec['key']]; st = G.Setting(case[0], case[1], label='m_R')
    r = ev.at(st, rec['Lb'], B1, rec['y'], rec['s'], want_gw=False, lN=1e4)
    c, beta, d, LS, u0 = CH.light(st, r, rec['sig'], rec['y'], rec['s'])
    c_m = r['c_m']; g_m, fam_m = hs.unpack(r['su'].sol(math.log(st.mend)))
    h = LS['h']; rdir = H.real_dir(h); E = LS['M4'][:2, 2:]; lam_h = LS['lam']
    v = T.v_of_MWR(hs, g_m, T.MR)
    ray = T.Ray(hs, c_m, g_m, fam_m, st.mend); vac = ray.vacuum(v)
    (lD, Kp, Lh), _ = H.plane(c_m, rdir)
    hbd = float(np.real(h.conj() @ np.block([[r['bl']['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), r['bl']['Md']]]) @ h))
    K = Kp + (lam_h - hbd) / 2
    pl = T.Plane(hs, c_m, rdir)
    Wf = T.Wplane(hs, pl, g_m, fam_m, v, vac['mu2'], lam_h, E, st.mend, rdir)
    w2, w4, _ = T.b_coefs(Wf, 1.0)
    dK1, _ = T.cubic_1loop(Wf, v)
    v4 = v ** 4
    W10 = Wf(1.0, 0.0)

    def V2(a, b):
        return ((ray.V(a * v, vac['mu2']) - ray.V(v, vac['mu2'])) / v4 + K * (a * a - 1) * b * b + Lh * b ** 4
                + (Wf(a, b) - Wf(a, 0.0) - Wf(1.0, b) + W10) / v4 + (Wf(1.0, b) - W10 - w2 * b * b) / v4)
    vals = []
    for b in (0.004, 0.006, 0.008):
        m = minimize_scalar(lambda a: V2(a, b), bracket=(0.995, 1.0, 1.005), tol=1e-12)
        vals.append((b, m.fun, m.x))
    X = np.array([[b ** 4, b ** 6] for b, _, _ in vals]); yv = np.array([f for _, f, _ in vals])
    co, *_ = np.linalg.lstsq(X, yv, rcond=None)
    pred = Lh + w4 / v4 - (K + dK1) ** 2 / (4 * vac['B_rad'])
    chain = (rec['match']['lam'] - rec['match']['dl_mf']) / 4
    print(f"{rec['key']} Lb {rec['Lb']:.4e} sig {rec['sig']:+d} {rec['model']} tb {rec.get('tb_grid')} Mh {rec['match']['Mh']:.3f}: "
          f"2D b^4 coefficient {co[0]:.7f}, formula {pred:.7f}, chain (lambda - dl_mf)/4 {chain:.7f}; "
          f"rel 2D/formula - 1 = {co[0] / pred - 1:.2e}; a_min - 1 at b = 0.008: {vals[-1][2] - 1:.3e} "
          f"(expected -(K + dK1) b^2/(4 B_rad) = {-(K + dK1) * 0.008 ** 2 / (4 * vac['B_rad']):.3e}) ({time.time() - t0:.0f} s)",
          flush=True)
