"""Referee test for Check RI at k = 4 (read-only; writes only into working/referee_ri/).

The run's two-loop search at k = 4 was seeded from the clamped one-loop point (s = 38.9 m_R, m_t^2 = +21.3) and stopped.
Here: seed at Check RI's k = 2 two-loop vacuum (s = 3.1512 m_R, m_t^2 = -0.2406); V2's couplings frozen at tau_4 of the
seed (the protocol's tau_k of the one-loop vacuum does not exist in range). Profiles of V(s, 0) at one and two loops over
s = 0.8 ... 28 m_R (inside the couplings' range); then computation CB's coarse scan, joint vacuum and tuning, formula (b)
from the seed; if the profile shows an interior two-loop minimum elsewhere, the search is repeated there with V2's
couplings frozen at that point's scale.

Usage: py -3.11 ref_ri_k4.py   Output: stdout; out/ref_ri_k4.json.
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
res = dict(setup_sec=RC.SETUP_SEC)


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def save():
    (OUTD / 'ref_ri_k4.json').write_text(json.dumps(RC.clean(res), indent=1), encoding='utf-8')


k2 = json.loads((WORK / 'out' / 'ri_run_k2.json').read_text(encoding='utf-8'))['two']
fp = RC.FastPlane()
V = RC.RGIPotential(fp, k=4.0, mode='rgi')
V.mt2 = k2['mt2']; s_seed = k2['s0']
tau_seed = V.tau_of(s_seed, 0.0)
log(f'k = 4: seed s {s_seed:.6f}, m_t^2 {V.mt2:+.6f}, tau_4(seed) {tau_seed:+.6f} (mu/m_R {math.exp(tau_seed):.4f})')
grid = np.geomspace(0.8, 28.0, 30)
prof1 = []
for s in grid:
    n0 = V.n_clamped
    v = V.V(float(s), 0.0, False)
    prof1.append(dict(s=float(s), V=v, tau=V.tau_of(float(s), 0.0), clamped=V.n_clamped - n0))
res['profile_one_loop'] = prof1
log('one-loop profile V(s, 0): ' + ', '.join(f'{p["s"]:.2f}:{p["V"]:+.4e}{"*" if p["clamped"] else ""}' for p in prof1))
save()


def interior_minima(prof):
    vs = [p['V'] for p in prof]
    return [prof[i]['s'] for i in range(1, len(vs) - 1) if vs[i] < vs[i - 1] and vs[i] < vs[i + 1]]


log(f'one-loop interior minima on the grid: {interior_minima(prof1)}')
V.attach_two_loop(tau_seed, s_seed)
prof2 = []
for s in grid:
    n0 = V.n_clamped
    v = V.V(float(s), 0.0, True)
    prof2.append(dict(s=float(s), V=v, clamped=V.n_clamped - n0))
res['profile_two_loop_seed'] = prof2
mins2 = interior_minima(prof2)
log('two-loop profile V(s, 0) (V2 frozen at tau_4(seed)): '
    + ', '.join(f'{p["s"]:.2f}:{p["V"]:+.4e}{"*" if p["clamped"] else ""}' for p in prof2))
log(f'two-loop interior minima on the grid: {mins2}')
save()


def search(s_start, tag):
    out = dict(s_start=s_start)
    try:
        s2, d2, hist = BL.vacuum_and_tuning_2(V, s_start)
        fb = BL.formula_b(V, s2, True)
        tv2 = V.tau_of(s2, 0.0)
        lam, Mh, dl = RC.higgs_at(fb['two_field_b'], tv2)
        out.update(vacuum=True, s0=s2, tau_vac=tv2, mu_over_mR=math.exp(tv2), mt2=V.mt2, d2_resid=d2, tuning=hist, lam=lam,
                   Mh=Mh, dl_mf=dl, clamped_total=V.n_clamped, **fb)
        log(f'{tag}: two-loop vacuum s0 {s2:.6f}, tau {tv2:+.6f} (mu/m_R {math.exp(tv2):.4f}); B {fb["B_eff"]:.6f} K '
            f'{fb["K_eff"]:.6f} Lam {fb["Lam_eff"]:.6f} -> lambda {lam:+.6f}, M_h {Mh}; d2 {d2:+.1e}; clamped so far '
            f'{V.n_clamped}')
    except BL.NoVacuum as exc:
        out.update(vacuum=False, reason=str(exc)[:2000], clamped_total=V.n_clamped)
        log(f'{tag}: NO two-loop vacuum ({str(exc)[:200]})')
    return out


res['search_seed'] = search(s_seed, 'search from the seed')
save()
if not res['search_seed'].get('vacuum') and mins2:
    s_m = float(mins2[0])
    V.mt2 = k2['mt2']
    tau_m = V.tau_of(s_m, 0.0)
    V.attach_two_loop(tau_m, s_m)
    res['search_profile_min'] = dict(tau2=tau_m, **search(s_m, f'search from the profile minimum s = {s_m:.3f}'))
    save()
res['sec'] = round(time.time() - t0, 1)
save()
RC.EN.restore_setting()
log('done')
