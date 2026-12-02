"""Test TL: Check RI's referee aligned-plane reading (referee_ri/ref_ri_dir.py, parts T and F; DISPOSITIONS_RI F1) on
TL_POINT. Changes: tl_target first; threads 1 (the referee used 4); input out/ri_run_<P>_k<k>.json; output
out/ri_dir_<P>_k<k>.json. Usage: TL_POINT=<p> py -3.11 tl_ri_dir.py <k>"""
import json, math, pathlib, sys, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tl_target as T   # noqa: E402  (first)
sys.path.insert(0, str(T.NOTES / 'rg_improved_matching_ri_2026-11-23' / 'working'))
import numpy as np   # noqa: E402
t0 = time.time()
import ri_common as RC   # noqa: E402
BL = RC.BL; RF = RC.RF
k = float(sys.argv[1])
fn = T.OUT / f'ri_dir_{T.POINT}_k{k:g}.json'
st = json.loads((T.OUT / f'ri_run_{T.POINT}_k{k:g}.json').read_text(encoding='utf-8'))
one, two = st['one'], st['two']
res = dict(k=k, info=T.info(), setup_sec=RC.SETUP_SEC, code={'tl_ri_dir.py': T.sha(__file__)})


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
log(f'T k={k:g}: tau_vac {tv:+.6f}; |r_light . r| {cosang:.8f}; tree reading with B {B:.6f}: {lt0:+.6f} -> {lt1:+.6f}')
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
    log(f'F k={k:g} (aligned): s0 {s2:.6f} (stored {two["s0"]:.6f}); tau {tv2:+.6f}; B {fb["B_eff"]:.6f} K {fb["K_eff"]:.6f} '
        f'Lam {fb["Lam_eff"]:.6f}; lambda {lam:+.6f} ({two["lam"]:+.6f}); M_h {Mh:.4f} ({two["Mh"]:.4f}); clamped {V.n_clamped}')
except BL.NoVacuum as exc:
    res['F'] = dict(vacuum=False, reason=str(exc)[:2000])
    log(f'F k={k:g}: NO VACUUM ({str(exc)[:200]})')
res['sec'] = round(time.time() - t0, 1)
save()
RC.EN.restore_setting()
log('done')
