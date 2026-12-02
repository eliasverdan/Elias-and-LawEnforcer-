"""Referee test for Check RI: the two-loop step (read-only; writes only into working/referee_ri/).

 R  reproduction: formula (b) at the stored two-loop vacua (k = 1, 2), V2 attached as in ri_run (couplings frozen at
    tau_k of the one-loop vacuum); lambda with the stored dl_mf, M_h = mh_of(lambda, mu_vac).
 F  V2's frozen-coupling scale: k = 2 re-run with V2's couplings frozen at tau_k of the two-loop vacuum instead of the
    one-loop vacuum (mismatch 0.13 e-fold); computation CB's coarse scan, joint vacuum and tuning, formula (b) from the
    stored two-loop vacuum.

Usage: py -3.11 ref_ri_freeze.py   Output: stdout; out/ref_ri_freeze.json.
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
import numpy as np   # noqa: E402,F401

t0 = time.time()
import ri_common as RC   # noqa: E402

BL = RC.BL; RF = RC.RF
OUTD = HERE / 'out'; OUTD.mkdir(exist_ok=True)
res = dict(setup_sec=RC.SETUP_SEC)


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def save():
    (OUTD / 'ref_ri_freeze.json').write_text(json.dumps(RC.clean(res), indent=1), encoding='utf-8')


runs = {k: json.loads((WORK / 'out' / f'ri_run_k{k:g}.json').read_text(encoding='utf-8')) for k in (0.5, 1.0, 2.0)}
fp = RC.FastPlane()
# ------------------------------------------------------------------------------------------------ R
for k in (1.0, 2.0):
    one = runs[k]['one']; two = runs[k]['two']
    V = RC.RGIPotential(fp, k=k, mode='rgi')
    V.mt2 = two['mt2']
    V.attach_two_loop(one['tau_vac'], one['s0'])
    s2 = two['s0']
    d2 = BL.d2h(V, s2, 1e-3 * s2, True)
    fb = BL.formula_b(V, s2, True)
    tv2 = V.tau_of(s2, 0.0)
    lam = fb['two_field_b'] + two['dl_mf']
    Mh = RF.mh_of(lam, RC.MR * math.exp(tv2))[0]
    res[f'R_k{k:g}'] = dict(d2=d2, tau=tv2, B=fb['B_eff'], K=fb['K_eff'], Lam=fb['Lam_eff'], lam=lam, Mh=Mh,
                            lam_stored=two['lam'], Mh_stored=two['Mh'])
    log(f'R k={k:g}: d2 {d2:+.1e}; tau {tv2:+.6f} (stored {two["tau_vac"]:+.6f}); B {fb["B_eff"]:.6f} K {fb["K_eff"]:.6f} '
        f'Lam {fb["Lam_eff"]:.6f}; lambda {lam:+.9f} (stored {two["lam"]:+.9f}); M_h {Mh:.4f} (stored {two["Mh"]:.4f})')
    save()
    BL._CACHE.clear()
# ------------------------------------------------------------------------------------------------ F
for k in (2.0,):
    one = runs[k]['one']; two = runs[k]['two']
    V = RC.RGIPotential(fp, k=k, mode='rgi')
    V.mt2 = two['mt2']
    tau2 = two['tau_vac']
    V.attach_two_loop(tau2, two['s0'])
    try:
        s2, d2, hist = BL.vacuum_and_tuning_2(V, two['s0'])
        fb = BL.formula_b(V, s2, True)
        tv2 = V.tau_of(s2, 0.0)
        lam, Mh, dl = RC.higgs_at(fb['two_field_b'], tv2)
        res[f'F_k{k:g}'] = dict(tau2=tau2, vacuum=True, s0=s2, tau=tv2, mt2=V.mt2, d2=d2, B=fb['B_eff'], K=fb['K_eff'],
                                Lam=fb['Lam_eff'], lam=lam, Mh=Mh, dl_mf=dl, Mh_stored=two['Mh'], lam_stored=two['lam'],
                                tuning=hist, clamped=V.n_clamped)
        log(f'F k={k:g}: V2 frozen at tau {tau2:+.6f} (run: {one["tau_vac"]:+.6f}): s0 {s2:.6f} (stored {two["s0"]:.6f}); '
            f'tau {tv2:+.6f}; B {fb["B_eff"]:.6f} K {fb["K_eff"]:.6f} Lam {fb["Lam_eff"]:.6f}; lambda {lam:+.6f} '
            f'(stored {two["lam"]:+.6f}); M_h {Mh:.4f} (stored {two["Mh"]:.4f}); clamped {V.n_clamped}')
    except BL.NoVacuum as exc:
        res[f'F_k{k:g}'] = dict(tau2=tau2, vacuum=False, reason=str(exc)[:2000])
        log(f'F k={k:g}: NO VACUUM ({str(exc)[:200]})')
    save()
    BL._CACHE.clear()
res['sec'] = round(time.time() - t0, 1)
save()
RC.EN.restore_setting()
log('done')
