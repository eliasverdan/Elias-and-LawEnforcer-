"""Test TL: Check LD Part R along r1 (ld_ri.py, PROTOCOL_LD s.2.3) on TL_POINT. Changes against ld_ri.py: tl_target first;
RI's stored run from out/ri_run_<P>_k<k>.json, r1 from out/ld_dir_<P>_ri<k>.json, the aligned reading (if run) from
out/ri_dir_<P>_k<k>.json; output out/ld_ri_<P>_k<k>.json. Usage: TL_POINT=<p> py -3.11 tl_ld_ri.py <k>"""
import json, math, pathlib, sys, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tl_target as T   # noqa: E402  (first)
sys.path.insert(0, str(T.NOTES / 'rg_improved_matching_ri_2026-11-23' / 'working'))
t0 = time.time()
import numpy as np   # noqa: E402
import ri_common as RC   # noqa: E402
BL = RC.BL; RF = RC.RF


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


k = float(sys.argv[1])
st = json.loads((T.OUT / f'ri_run_{T.POINT}_k{k:g}.json').read_text(encoding='utf-8'))
one, two = st['one'], st['two']
fd = T.OUT / f'ri_dir_{T.POINT}_k{k:g}.json'
refF = json.loads(fd.read_text(encoding='utf-8')).get('F', {}) if fd.exists() else {}
tv = two['tau_vac']
om = RF.own_matching(RC.R, RC.RUN, t=math.log(RC.MR) + tv, below=RC.BELOW if tv < 0 else None, modes=('proj',),
                     do_dk1=False)
r_al = np.asarray(om['_rdir'], float)
rv = np.asarray(json.loads((T.OUT / f'ld_dir_{T.POINT}_ri{k:g}.json').read_text(encoding='utf-8'))['ri']['r1'], float)
ang = float(math.acos(min(1.0, abs(float(rv @ r_al)))))
fn = T.OUT / f'ld_ri_{T.POINT}_k{k:g}.json'
res = dict(k=k, info=T.info(), code={'tl_ld_ri.py': T.sha(__file__)}, angle_to_aligned=ang,
           aligned_F=dict(lam=refF.get('lam'), Mh=refF.get('Mh')), stored_two=dict(lam=two['lam'], Mh=two['Mh'],
                                                                                    s0=two['s0'], tau_vac=tv))
log(f'LD Part R {T.POINT}, k = {k} (along r1): angle to the aligned direction {ang:.6f} rad')
fp = RC.FastPlane(r=rv)
V = RC.RGIPotential(fp, k=k, mode='rgi')
V.mt2 = two['mt2']
V.attach_two_loop(one['tau_vac'], one['s0'])
try:
    s2, d2, hist = BL.vacuum_and_tuning_2(V, two['s0'])
    fb = BL.formula_b(V, s2, True)
    tv2 = V.tau_of(s2, 0.0)
    om2 = RF.own_matching(RC.R, RC.RUN, t=math.log(RC.MR) + tv2, below=RC.BELOW if tv2 < 0 else None, modes=('proj',),
                          do_dk1=False)
    Z = np.zeros((RC.C.n, RC.C.n))
    c2 = np.asarray(om2['_c'], float)
    dl = float(RC.G.tree_multifield_E(RC.hs, c2, rv, om2['lam_h'], Z)[0])
    lam = fb['two_field_b'] + dl
    Mh = RF.mh_of(lam, math.exp(math.log(RC.MR) + tv2))[0]
    res['F'] = dict(vacuum=True, s0=s2, tau=tv2, mt2=V.mt2, d2=d2, tuning=hist, B=fb['B_eff'], K=fb['K_eff'],
                    Lam=fb['Lam_eff'], two_field_b=fb['two_field_b'], lam=lam, Mh=Mh, dl_mf=dl, clamped=V.n_clamped, fb=fb)
    log(f'two loops: s0 {s2:.6f} (stored {two["s0"]:.6f}); tau {tv2:+.6f}; B {fb["B_eff"]:.6f} K {fb["K_eff"]:.6f} '
        f'Lam {fb["Lam_eff"]:.6f}; lambda {lam:+.8f}; M_h {Mh:.4f} (aligned {refF.get("Mh")}); clamped {V.n_clamped}')
except BL.NoVacuum as exc:
    res['F'] = dict(vacuum=False, reason=str(exc)[:2000], lam=None, Mh=None)
    log(f'two loops: NO VACUUM ({str(exc)[:200]})')
RC.EN.restore_setting()
res['sec'] = round(time.time() - t0, 1)
fn.write_text(json.dumps(RC.clean(res), indent=1), encoding='utf-8')
log('done')
