"""Referee test for Check RI: the plane direction (read-only; writes only into working/referee_ri/).

Check RI keeps the plane direction r at K1's light direction at m_R for every scale; Check BV used the light direction at
its matching scale. At k = 1/2 and 2 the vacuum's scale is 0.40 and 1.70 m_R, where r is 0.11 and 0.07 rad off the
lowest eigenvector of V4''(n) at the vacuum's couplings. Here:
 T  tree-level plane coefficients (own_plane: lD, Lh, K) at c(tau_vac) along r and along the light direction at tau_vac
    (own_matching's rdir there), and the tree reading 4 (Lh - K^2 / (4 B)) with the stored two-loop B_eff;
 F  the two-loop RG-improved result with the plane along the light direction at the stored two-loop tau_vac: V2 frozen
    at the stored one-loop tau_vac (as in the run), computation CB's coarse scan, joint vacuum and tuning, formula (b)
    from the stored two-loop vacuum and m_t^2; lambda with the engine's tree exchange at tau_vac; M_h as in ri_run.

Usage: py -3.11 ref_ri_dir.py <k>   Output: stdout; out/ref_ri_dir_k<k>.json.
"""
import os
for _k in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[_k] = '4'
import sys
sys.dont_write_bytecode = True
import json
import math
import pathlib
import time

HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE.parent
sys.path.insert(0, str(WORK))
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np   # noqa: E402

t0 = time.time()
import ri_common as RC   # noqa: E402

BL = RC.BL; RF = RC.RF
OUTD = HERE / 'out'; OUTD.mkdir(exist_ok=True)
k = float(sys.argv[1])
fn = OUTD / f'ref_ri_dir_k{k:g}.json'
st = json.loads((WORK / 'out' / f'ri_run_k{k:g}.json').read_text(encoding='utf-8'))
one, two = st['one'], st['two']
res = dict(k=k, setup_sec=RC.SETUP_SEC)


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def save():
    fn.write_text(json.dumps(RC.clean(res), indent=1), encoding='utf-8')


tv = two['tau_vac']
t = math.log(RC.MR) + tv
om = RF.own_matching(RC.R, RC.RUN, t=t, below=RC.BELOW if tv < 0 else None, modes=('proj',), do_dk1=False)
r_al = np.asarray(om['_rdir'], float)
c = np.asarray(om['_c'], float)
cosang = float(abs(r_al @ RC.RDIR))
pl0 = RF.own_plane(RC.R, c, RC.RDIR); pl1 = RF.own_plane(RC.R, c, r_al)
B = two['B_eff']
lt0 = 4 * (pl0['Lh'] - pl0['K'] ** 2 / (4 * B)); lt1 = 4 * (pl1['Lh'] - pl1['K'] ** 2 / (4 * B))
res['T'] = dict(tau=tv, cos=cosang, plane_r=pl0, plane_light=pl1, lam_tree_r=lt0, lam_tree_light=lt1, B=B)
log(f'T k={k:g}: tau_vac {tv:+.6f}; |r_light . r| {cosang:.8f}; along r: lD {pl0["lD"]:+.6e} Lh {pl0["Lh"]:.6e} K '
    f'{pl0["K"]:.6e} odd {pl0["odd"]:+.1e}; along the light direction: lD {pl1["lD"]:+.6e} Lh {pl1["Lh"]:.6e} K '
    f'{pl1["K"]:.6e} odd {pl1["odd"]:+.1e}; tree reading with B {B:.6f}: {lt0:+.6f} -> {lt1:+.6f} '
    f'(diff {lt1 - lt0:+.6f})')
save()
fp = RC.FastPlane(r=r_al)
V = RC.RGIPotential(fp, k=k, mode='rgi')
V.mt2 = two['mt2']
V.attach_two_loop(one['tau_vac'], one['s0'])
try:
    s2, d2, hist = BL.vacuum_and_tuning_2(V, two['s0'])
    fb = BL.formula_b(V, s2, True)
    tv2 = V.tau_of(s2, 0.0)
    lam, Mh, dl = RC.higgs_at(fb['two_field_b'], tv2)
    res['F'] = dict(vacuum=True, s0=s2, tau=tv2, mt2=V.mt2, d2=d2, tuning=hist, B=fb['B_eff'], K=fb['K_eff'],
                    Lam=fb['Lam_eff'], lam=lam, Mh=Mh, dl_mf=dl, clamped=V.n_clamped, Mh_stored=two['Mh'],
                    lam_stored=two['lam'], fb=fb)
    log(f'F k={k:g} (plane along the light direction at tau_vac): s0 {s2:.6f} (stored {two["s0"]:.6f}); tau {tv2:+.6f}; '
        f'B {fb["B_eff"]:.6f} ({two["B_eff"]:.6f}) K {fb["K_eff"]:.6f} ({two["K_eff"]:.6f}) Lam {fb["Lam_eff"]:.6f} '
        f'({two["Lam_eff"]:.6f}); lambda {lam:+.6f} ({two["lam"]:+.6f}); M_h {Mh:.4f} ({two["Mh"]:.4f}); clamped '
        f'{V.n_clamped}')
except BL.NoVacuum as exc:
    res['F'] = dict(vacuum=False, reason=str(exc)[:2000])
    log(f'F k={k:g}: NO VACUUM ({str(exc)[:200]})')
res['sec'] = round(time.time() - t0, 1)
save()
RC.EN.restore_setting()
log('done')
