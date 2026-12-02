"""Test TL controls TL-C1/C2/C3 (PROTOCOL_TL s.4), one loop at x = 1 (BV's record row and direct one loop; RI-C2's one
loop at tau = 0). The one-loop plane is built with two_loop=False (V0 + V1 identical). Usage: TL_POINT=<p> py -3.11 tl_controls.py
Output: out/tl_controls_<p>.json."""
import sys, json, math, pathlib, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tl_target as T   # noqa: E402  (first)
NOTES = T.NOTES
sys.path.insert(0, str(NOTES / 'benchmark_check_bv_2026-11-22' / 'working'))
import numpy as np   # noqa: E402
t0 = time.time()
import bv_common as Bc   # noqa: E402
import bv_lib as BL   # noqa: E402
RF = Bc.RF
out = dict(info=T.info(), code={'tl_controls.py': T.sha(__file__), 'tl_target.py': T.sha(HERE / 'tl_target.py')})
pt = Bc.point(1)
gw = pt['r']['gw']
out['gw'] = dict(B=gw['B'], v=gw['v'], conv=gw['conv'], MWR=gw['MWR'])
print(f'GW: conv {gw["conv"]} B {gw["B"]:.10e} v {gw["v"]:.10e}  ({time.time() - t0:.0f} s)', flush=True)
sc = Bc.at_scale(pt, 1.0)
rec = sc['record']
out['record_row'] = rec
print(f'x 1: record M_h(B held) {rec["Mh_B_held"]:.6f}  M_h(B(mu)) {rec["Mh_B_mu"]:.6f}; dl_mf {sc["dl_mf"]:+.6e}', flush=True)
P = Bc.CBL.PlanePotential(Bc.cp, sc['c'], sc['g'], sc['fam'], sc['rdir'], np.zeros((2, 2), complex), 0.0, two_loop=False)
P.state = 0
one = BL.one_loop(P, Bc.v_ext_over_mu(sc), sc['mu'], sc['dl_mf'], RF.mh_of)
out['one'] = one
print(f'direct one loop: s0 {one["s0"]:.8f} B {one["B_eff"]:.6f} K {one["K_eff"]:.6f} Lam {one["Lam_eff"]:.6f} -> lambda '
      f'{one["lam"]:+.9f} M_h {one["Mh"]:.5f}  ({time.time() - t0:.0f} s)', flush=True)
BL._CACHE.clear()
# RI-C2 one loop through ri_common
sys.path.insert(0, str(NOTES / 'rg_improved_matching_ri_2026-11-23' / 'working'))
import ri_common as RC   # noqa: E402
fp = RC.FastPlane()
V = RC.RGIPotential(fp, mode='fixed', tau_fixed=0.0)
sg = 2.99214
BL.set_vacuum(V, sg)
s1, d2, nit = BL.vacuum_and_tuning_1(V, sg)
BL.set_vacuum(V, s1)
s1, d2, nit2 = BL.vacuum_and_tuning_1(V, s1)
fb1 = BL.formula_b(V, s1, False)
lam1, Mh1, dl1 = RC.higgs_at(fb1['two_field_b'], 0.0)
out['ri_c2_one'] = dict(s0=s1, lam=lam1, Mh=Mh1, dl_mf=dl1, TAU_MAX=RC.TAU_MAX, LB=RC.LB)
print(f'RI-C2 one loop (tau 0): s0 {s1:.8f} lambda {lam1:+.9f} M_h {Mh1:.5f}; RI TAU_MAX {RC.TAU_MAX:.6f} (LB {RC.LB:.6e})  '
      f'({time.time() - t0:.0f} s)', flush=True)
if T.POINT.startswith('K1'):
    tg = dict(Mh_B_held=124.75413966522991, lam1=-0.010600867, Mh1=124.56051089090356)
    ok = (abs(rec['Mh_B_held'] - tg['Mh_B_held']) < 1e-3 and abs(one['lam'] - tg['lam1']) < 1e-7
          and abs(lam1 - tg['lam1']) < 1e-6)
    out['targets'] = tg
else:
    m = T.MARGIN
    tg = dict(Mh_B_held=m['V']['V0_own']['Mh'] if isinstance(m['V']['V0_own'], dict) else m['V']['V0_own'], B=m['B'], v=m['v'])
    ok = (abs(rec['Mh_B_held'] - tg['Mh_B_held']) < 1e-3 and abs(gw['B'] / tg['B'] - 1) < 1e-6
          and abs(gw['v'] / tg['v'] - 1) < 1e-6)
    out['targets'] = tg
out['verdict'] = 'PASS' if ok else 'FAIL'
print(f'targets {tg} -> {out["verdict"]}', flush=True)
Bc.EN.restore_setting()
out['sec'] = round(time.time() - t0, 1)
(T.OUT / f'tl_controls_{T.POINT}.json').write_text(json.dumps(Bc.clean(out), indent=1), encoding='utf-8')
print(f'done ({out["sec"]} s)', flush=True)
