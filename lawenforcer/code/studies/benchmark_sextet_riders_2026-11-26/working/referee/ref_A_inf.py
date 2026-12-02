"""Referee, item A (inflation side): inf_rc as ri_common under vc_common / ld_x / ih_x, at INF_POINT; what the checks'
setup sees. Usage: INF_POINT=H_b py -3.11 ref_A_inf.py. Writes only referee/out/ref_A_inf_<P>.json."""
import os, sys, json, math, pathlib, time
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
INFW = HERE.parent / 'inflation'
OUTD = HERE / 'out'; OUTD.mkdir(exist_ok=True)
POINT = os.environ.get('INF_POINT', 'H_b')
os.environ['VC_CACHE'] = str(INFW / 'cache' / POINT)    # read-only use: no Sub is built here
t0 = time.time()
sys.path.insert(0, str(INFW))
import inf_rc   # noqa: E402
sys.modules['ri_common'] = inf_rc
import numpy as np   # noqa: E402
HE = inf_rc.HE; EN = inf_rc.EN


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


res = dict(point=POINT)
IHW = inf_rc.NOTES / 'inflation_higgs_ih_2026-11-24' / 'working'
sys.path.insert(1, str(IHW))
import ih_common as IC   # noqa: E402
import ih_x as IX   # noqa: E402
VC = IX.VC
gw = inf_rc.RUN['gw']
c0, g0, f0 = inf_rc.couplings(0.0)
log(f'inf_rc: HE.LB {HE.LB:.10e}; inf_rc.LB {inf_rc.LB:.10e}; TAU_MAX {inf_rc.TAU_MAX:.6f}; mode {inf_rc.MODE}; n {inf_rc.C.n}; '
    f'f_in {inf_rc.F_IN}; GW v {gw["v"]:.10e} MWR/mR {gw["MWR"] / inf_rc.MR:.10f} B {gw["B"]:.10e}; g(m_R) {g0}')
log(f'VC.RC is inf_rc {VC.RC is inf_rc}; VC.R is inf_rc.R {VC.R is inf_rc.R}; VC.N {VC.N}; LX.RC '
    f'{IX.LX.RC is inf_rc if hasattr(IX, "LX") else "n/a"}')
res.update(LB=HE.LB, TAU_MAX=inf_rc.TAU_MAX, v=gw['v'], MWR_over_mR=gw['MWR'] / inf_rc.MR, B=gw['B'], g=g0,
           c_norm=float(np.linalg.norm(c0)), VC_RC_is_stand_in=VC.RC is inf_rc, VC_R=VC.R is inf_rc.R)
# the IH input files of K1 that the drivers read as starts: ld_joint
for x in (0.5, 1.0, 2.0):
    try:
        res.setdefault('K1_ld_joint', {})[str(x)] = IC.ld_joint(x)
    except Exception as e:   # noqa: BLE001
        res.setdefault('K1_ld_joint', {})[str(x)] = str(e)
log(f'K1 starts (ld_joint): {res["K1_ld_joint"]}')
# an unwrapped restore_setting resets LB; the stored runs do not move
EN.restore_setting()
c1, g1, _ = inf_rc.couplings(0.0)
log(f'after EN.restore_setting(): HE.LB {HE.LB:.10e}; couplings(0) unchanged: {float(np.abs(c1 - c0).max())}')
res['LB_after_unwrapped_restore'] = HE.LB
res['couplings_unchanged_after_restore'] = float(np.abs(c1 - c0).max())
# compare with the twoloop path's view (ref_A_shim) if present
f = HERE / 'out' / f'ref_A_shim_{POINT}.json'
if f.exists():
    a = json.loads(f.read_text(encoding='utf-8'))
    log(f'twoloop path view: LB {a["ri"]["LB"]:.10e} v {a["ri"]["v"]:.10e} g {a["ri"]["g"]}')
(OUTD / f'ref_A_inf_{POINT}.json').write_text(json.dumps(IC.clean(res) if hasattr(IC, 'clean') else res, indent=1, default=str),
                                              encoding='utf-8')
log('done')
