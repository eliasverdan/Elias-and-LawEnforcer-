"""Test TL: Check LD's one-loop light direction r1 (ld_dir.py, PROTOCOL_LD s.2.1) on TL_POINT. Changes against ld_dir.py:
tl_target first; BV's one-loop vacuum and tuning read from this test's outputs (out/bv_run_<P>_x1.json, or the identical
one-loop step stored in out/bv_btreat_<P>_x<x>.json), RI's stored two-loop vacua from out/ri_run_<P>_k<k>.json; points
from argv (bv<x> or ri<k>); one output per point out/ld_dir_<P>_<pt>.json. LD-C2's targets are Check VC's K1 numbers and
apply to the K1 controls only. Usage: TL_POINT=<p> py -3.11 tl_ld_dir.py bv1 [bv0.5 bv2 ri1 ...]"""
import json, math, pathlib, sys, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tl_target as T   # noqa: E402  (first)
LDW = T.NOTES / 'light_direction_ld_2026-11-23' / 'working'
sys.path.insert(0, str(LDW))
t0 = time.time()
import ld_common as LC   # noqa: E402
import ld_x as LX   # noqa: E402
import numpy as np   # noqa: E402
VC = LX.VC
RC = LX.RC


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def angle(a, b):
    return float(math.acos(min(1.0, abs(float(a @ b)) / (np.linalg.norm(a) * np.linalg.norm(b)))))


def kappa(r1, k, tau_vac, s0, mt2, eps=1e-3):
    fp = RC.FastPlane(r=r1)

    def Vt(t):
        return fp.V0(fp.at(t), s0, 0.0, mt2) + fp.V1(s0, 0.0, mt2, t)
    dV = (Vt(tau_vac + eps) - Vt(tau_vac - eps)) / (2 * eps)
    ts = tau_vac - math.log(k)
    dV1 = (fp.V1(s0, 0.0, mt2, ts + eps) - fp.V1(s0, 0.0, mt2, ts - eps)) / (2 * eps)
    return dict(kappa=float(-dV / dV1), dV_dtau=float(dV), dV1h_dtau_at_tau_star=float(dV1), tau_star=ts)


def bv_one(x):
    """BV's one-loop vacuum and tuning at x, in m_R units (as vc_common.BV)."""
    f = T.OUT / f'bv_run_{T.POINT}_x{x:g}.json'
    if f.exists():
        o = json.loads(f.read_text(encoding='utf-8'))['scales'][0]['one']; src = f.name
    else:
        f = T.OUT / f'bv_btreat_{T.POINT}_x{x:g}.json'
        o = json.loads(f.read_text(encoding='utf-8'))['row']['one_loop']; src = f.name
    return dict(s0=o['s0'] * x, mt2=o['mt2'] * x * x, lam=o['lam'], Mh=o['Mh'], src=src)


log(f'setup done; VC cache {VC.CACHE}; VC.N {VC.N}, DIM {VC.DIM}')
for ptn in sys.argv[1:]:
    fn = T.OUT / f'ld_dir_{T.POINT}_{ptn}.json'
    out = dict(info=T.info(), code={'tl_ld_dir.py': T.sha(__file__)}, point=ptn)
    if ptn.startswith('bv'):
        x = float(ptn[2:])
        bv = bv_one(x)
        log(f'BV point x = {x}: s0 {bv["s0"]:.8f}, m_t^2 {bv["mt2"]:+.8f} (m_R units; from {bv["src"]})')
        sub = LX.LDSub(x, bv['s0'], bv['mt2'], log=log)
        r1, d = LX.light_direction(sub, log=log)
        ent = dict(x=x, s0_bv=bv['s0'], mt2_bv=bv['mt2'], G=sub.G_source, r1=r1, direction=d,
                   C2_first_round=dict(level=d['first_round']['level'], weight=d['first_round']['tree_weight']))
        out['bv'] = ent
        LC.save(fn, out)
        sub.set_dir(r1)
        tu = sub.retune_joint('H')
        ent['joint'] = {k_: v for k_, v in tu.items() if k_ != 'history'}
        ent['joint']['n_iterations'] = len(tu['history'])
        log(f'  X joint vacuum and tuning (projection on r1): s {tu["s"]:.10f} (BV {bv["s0"]:.10f}), m_t^2 {tu["mt2"]:+.10f} '
            f'(shift {tu["shift"]:+.4e}), residual {tu["residual"]:+.1e}, |grad| {tu["grad"]:.1e}, iterations {len(tu["history"])}')
        r1j, dj = LX.light_direction(sub, log=log)
        ent['at_joint'] = dict(angle_to_r1=angle(r1j, r1), direction=dj)
        log(f'  r1 at the joint vacuum: {ent["at_joint"]["angle_to_r1"]:.2e} rad from r1  ({time.time() - t0:.0f} s)')
        LC.save(fn, out)
        del sub
    else:
        k = float(ptn[2:])
        st = json.loads((T.OUT / f'ri_run_{T.POINT}_k{k:g}.json').read_text(encoding='utf-8'))
        two = st['two']
        x = math.exp(two['tau_vac'])
        log(f'RI point k = {k}: tau_vac {two["tau_vac"]:+.8f} (x {x:.6f}), s0 {two["s0"]:.8f}, m_t^2 {two["mt2"]:+.8f}')
        sub = LX.LDSub(x, two['s0'], two['mt2'], log=log)
        r1, d = LX.light_direction(sub, log=log)
        kap = kappa(r1, k, two['tau_vac'], two['s0'], two['mt2'])
        ent = dict(k=k, x=x, tau_vac=two['tau_vac'], s0=two['s0'], mt2=two['mt2'], G=sub.G_source, r1=r1, direction=d,
                   angle_to_aligned=angle(r1, sub.r_tree), kappa=kap)
        log(f'  angle to the aligned direction {ent["angle_to_aligned"]:.6f} rad; kappa {kap["kappa"]:+.4e}  '
            f'({time.time() - t0:.0f} s)')
        out['ri'] = ent
        LC.save(fn, out)
        del sub
VC.EN.restore_setting()
log('done')
