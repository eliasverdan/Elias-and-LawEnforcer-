"""Test TL: Check RI's run at one k (ri_run.py, PROTOCOL_RI s.2) on TL_POINT. Changes against ri_run.py: tl_target first;
output out/ri_run_<P>_k<k>.json. Usage: TL_POINT=<p> py -3.11 tl_ri_run.py <k>"""
import json, math, pathlib, sys, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tl_target as T   # noqa: E402  (first)
sys.path.insert(0, str(T.NOTES / 'rg_improved_matching_ri_2026-11-23' / 'working'))
import numpy as np   # noqa: E402
import ri_common as RC   # noqa: E402

k = float(sys.argv[1])
t0 = time.time()
BL = RC.BL
fp = RC.FastPlane()
V = RC.RGIPotential(fp, k=k, mode='rgi')
out = dict(k=k, info=T.info(), setup_sec=RC.SETUP_SEC, TAU_MAX=RC.TAU_MAX,
           code={'tl_ri_run.py': T.sha(__file__), 'tl_target.py': T.sha(HERE / 'tl_target.py')})
fn = T.OUT / f'ri_run_{T.POINT}_k{k:g}.json'


def log(m):
    print(m, flush=True)


log(f'RI {T.POINT} k = {k}: fast plane built ({time.time() - t0:.0f} s); TAU_MAX {RC.TAU_MAX:.6f}')
sg = 2.99214
BL.set_vacuum(V, sg)
s1, d2, nit = BL.vacuum_and_tuning_1(V, sg)
BL.set_vacuum(V, s1)
s1, d2, nit2 = BL.vacuum_and_tuning_1(V, s1)
fb1 = BL.formula_b(V, s1, False)
tv1 = V.tau_of(s1, 0.0)
lam1, Mh1, dl1 = RC.higgs_at(fb1['two_field_b'], tv1)
mt2_1 = V.mt2
out['one'] = dict(s0=s1, tau_vac=tv1, mu_over_mR=math.exp(tv1), mt2=mt2_1, d2_resid=d2, lam=lam1, Mh=Mh1, dl_mf=dl1,
                  clamped=V.n_clamped, **fb1)
log(f'one loop: s0 {s1:.8f}; tau(vacuum) {tv1:+.6f} (mu/m_R {math.exp(tv1):.5f}); B {fb1["B_eff"]:.6f} K '
    f'{fb1["K_eff"]:.6f} Lam {fb1["Lam_eff"]:.6f} -> lambda {lam1:+.6f} (M_h {Mh1}); clamped evaluations {V.n_clamped}  '
    f'({time.time() - t0:.0f} s)')
if abs(k - 1.0) < 1e-12:
    ts0 = V.tau_star(s1, 0.0)
    grid = np.linspace(ts0 - 1.0, ts0 + 1.0, 41)
    grid = grid[(grid >= RC.TAU_MIN) & (grid <= RC.TAU_MAX)]
    vals = [fp.V1(s1, 0.0, V.mt2, t) for t in grid]
    sgn = np.sign(vals); changes = int(np.sum(sgn[1:] != sgn[:-1]))
    dif = np.diff(vals); mono = bool(np.all(dif < 0) or np.all(dif > 0))
    out['C3'] = dict(tau_star=ts0, grid=grid.tolist(), V1=[float(x) for x in vals], sign_changes=changes, monotonic=mono,
                     verdict='PASS' if (changes == 1 and mono) else 'FAIL')
    log(f'RI-C3: tau* {ts0:+.6f}; V1h over tau* +-1: sign changes {changes}, monotonic {mono} -> {out["C3"]["verdict"]}')
fn.write_text(json.dumps(RC.clean(out), indent=1), encoding='utf-8')
nclamp0 = V.n_clamped
V.attach_two_loop(tv1, s1)
log(f'two-loop plane at tau {tv1:+.6f} ({time.time() - t0:.0f} s)')
try:
    s2, d2b, hist = BL.vacuum_and_tuning_2(V, s1)
    fb2 = BL.formula_b(V, s2, True)
    tv2 = V.tau_of(s2, 0.0)
    lam2, Mh2, dl2 = RC.higgs_at(fb2['two_field_b'], tv2)
    e = math.exp(-tv2); V.P2.mt2 = V.mt2 * e * e
    v2 = V.P2.V2g(s2 * e, 0.0) * math.exp(4 * tv2)
    out['two'] = dict(vacuum=True, s0=s2, s0_over_s1=s2 / s1, tau_vac=tv2, mu_over_mR=math.exp(tv2), mt2=V.mt2,
                      d2_resid=d2b, tuning=hist, lam=lam2, Mh=Mh2, dl_mf=dl2, V2_at_vacuum=v2,
                      clamped=V.n_clamped - nclamp0, **fb2)
    log(f'two loops: s0 {s2:.8f} (x{s2 / s1:.4f}); tau(vacuum) {tv2:+.6f}; B {fb2["B_eff"]:.6f} K {fb2["K_eff"]:.6f} Lam '
        f'{fb2["Lam_eff"]:.6f} -> lambda {lam2:+.6f} (M_h {Mh2}); clamped {V.n_clamped - nclamp0}  ({time.time() - t0:.0f} s)')
except BL.NoVacuum as exc:
    out['two'] = dict(vacuum=False, reason=str(exc)[:3000], lam=None, Mh=None, clamped=V.n_clamped - nclamp0)
    log(f'two loops: NO VACUUM ({str(exc)[:150]}...)  ({time.time() - t0:.0f} s)')
out['clamped_examples'] = V.clamped_at
RC.EN.restore_setting()
out['sec'] = round(time.time() - t0, 1)
fn.write_text(json.dumps(RC.clean(out), indent=1), encoding='utf-8')
log(f'done ({out["sec"]} s)')
