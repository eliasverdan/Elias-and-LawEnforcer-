# REFEREE COPY of working/inflation/inf_xi.py: cache and output redirected to working/referee/ (fresh cache)
"""Rider INF, Part A (PROTOCOL_INF s.1(b), s.2 S3; PROTOCOL_IH s.2.1 unchanged) at one point.

Usage: INF_POINT=K1|H_b|H_a2 [INF_BELOW=1] py -3.11 -u inf_xi.py x1[,x2,...] [noC1]
 - inf_rc replaces ri_common in this process; Check IH's ih_x (with Check LD's ld_x, Check VC's vc_common) is imported
   read-only on top of it. VC_CACHE -> ./cache/<POINT>.
 - INF-C3: the engine run against the point's stored record.
 - VC-H diagnostic (= IH-C1's procedure): IHSub at Check BV's K1 x = 1 point as the start, retune_joint('F'), Check VC's
   K/2B and m^2/H^2 at H = 0.005 m_R (lowest eigenvalue of the full X-Hessian at the (s, s_L) minimum).
 - At each x (convention H): Check LD's K1 joint point as the start, align (ih_x.align), X's K/2B (ih_x.k2b), xi_dir
   without and with dV_R, delta_thr = difference.
EXPECTED (PROTOCOL_INF s.5): K1 reproduces Check IH's x = 1 Part A (K/2B 1.22088, xi_dir -0.03681, delta_thr -0.00879)
and IH-C1 (1.2210, -0.44208); H_b's delta_thr within 0.001 of K1's; H_a2's in [-0.013, -0.008].
Output: out/inf_xi_<POINT>.json."""
import json
import math
import os
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
HERE = pathlib.Path(__file__).resolve().parents[1] / 'inflation'   # referee: imports from working/inflation
REF = pathlib.Path(__file__).resolve().parent
POINT = os.environ.get('INF_POINT', 'K1')
os.environ['VC_CACHE'] = str(REF / 'cache' / POINT)
(REF / 'cache' / POINT).mkdir(parents=True, exist_ok=True)   # DEVIATIONS_INF D1
t0 = time.time()
XS = [float(v) for v in sys.argv[1].split(',')] if len(sys.argv) > 1 else [1.0]
DO_C1 = not (len(sys.argv) > 2 and sys.argv[2] == 'noC1')
if any(x < 1 for x in XS):
    os.environ['INF_BELOW'] = '1'
sys.path.insert(0, str(HERE))
import inf_rc   # noqa: E402
sys.modules['ri_common'] = inf_rc
NOTES = inf_rc.NOTES
IHW = NOTES / 'inflation_higgs_ih_2026-11-24' / 'working'
sys.path.insert(1, str(IHW))
import ih_common as IC   # noqa: E402  (Check IH, read-only)
import ih_x as IX   # noqa: E402  (Check IH, read-only)
import numpy as np   # noqa: E402

VC = IX.VC
assert VC.RC is inf_rc, 'vc_common did not take the stand-in'
OUTD = REF / 'out'; OUTD.mkdir(exist_ok=True)
tag = POINT + ('_' + '_'.join(f'{x:g}' for x in XS) if XS != [1.0] else '')
fn = OUTD / f'inf_xi_{tag}.json'


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def save(o):
    IC.save(fn, o)


out = dict(point=POINT, xs=XS, setup_sec=inf_rc.SETUP_SEC, cache=os.environ['VC_CACHE'], n=VC.N, DIM=VC.DIM,
           Lb=inf_rc.LB, src=inf_rc.SRC, f_in=inf_rc.F_IN)
out['C3'] = inf_rc.c3_check()
log(f'{POINT}: engine n {VC.N}, Lb {inf_rc.LB:.6e}, setup {inf_rc.SETUP_SEC} s; INF-C3 {out["C3"]}')
save(out)

# ---- Test SP (PROTOCOL_SP s.3 O3): the starts are the point's own vacua when this test has them (the riders used
# K1's, which converged to the point's own vacuum at H_b; far strip points sit at larger s0). Nothing else changed.
TLO = HERE.parent / 'out' / 'tl'


def own_bv1():
    f = TLO / f'bv_run_{POINT}_x1.json'
    if f.exists():
        o = json.loads(f.read_text(encoding='utf-8'))['scales'][0]['one']
        return dict(s0=o['s0'], mt2=o['mt2'], src=f.name)
    return dict(VC.BV[1.0], src='Check BV K1 (fallback)')


def own_joint(x):
    f = TLO / f'ld_dir_{POINT}_bv{x:g}.json'
    if f.exists():
        j = json.loads(f.read_text(encoding='utf-8'))['bv'].get('joint') or {}
        if j.get('s') is not None:
            return float(j['s']), float(j['mt2']), f.name
    s_, m_ = IC.ld_joint(x)
    return s_, m_, 'Check LD K1 joint (fallback)'


if DO_C1:
    bv = own_bv1()
    out['VCH_start'] = bv['src']
    log(f'VC-H diagnostic: start at {bv["src"]} x = 1 point (s0 {bv["s0"]:.8f}, m_t^2 {bv["mt2"]:+.8f}), convention F')
    sub = IX.IHSub(1.0, bv['s0'], bv['mt2'], log=log)
    tu = sub.retune_joint('F')
    log(f'  joint vacuum F: s {tu["s"]:.8f}, m_t^2 {tu["mt2"]:+.10f}, |grad| {tu["grad"]:.1e}')
    kb = IX.k2b(sub, 'F')
    fF = sub.fH('F', 0.005, False)
    yH, info = IX.sym_min(fF, sub.y_fv)
    wfull = np.linalg.eigvalsh(IX.hess(fF, yH))
    m2H2 = float(wfull[0]) / 0.005 ** 2
    out['VCH'] = dict(K2B=kb['K2B'], m2H2=m2H2, full_levels=wfull[:6].tolist(), k2b=kb,
                      joint=dict(s=tu['s'], mt2=tu['mt2'], grad=tu['grad']), target_K1=IC.C1_TARGET)
    log(f'VC-H: K/2B {kb["K2B"]:.6f}, m^2/H^2 at H 0.005 {m2H2:+.6f} (K1 targets 1.2210, -0.44208)')
    save(out)
    del sub

out['x'] = {}
for x in XS:
    s_j, mt2_j, src_j = own_joint(x)
    log(f'x = {x}: start at {src_j} s {s_j:.10f}, m_t^2 {mt2_j:+.10f}')
    sub = IX.IHSub(x, s_j, mt2_j, log=log)
    r1, hist = IX.align(sub, log=log)
    ent = dict(x=x, start=dict(s=s_j, mt2=mt2_j, src=src_j), align=hist, s0=float(sub.y_fv[0]), mt2=float(sub.mt2),
               angle_tree=float(math.acos(min(1.0, abs(float(r1 @ sub.r_tree))))), G=sub.G_source,
               converged=bool(len(hist) >= 2 and hist[-1]['dr'] < 1e-9 and hist[-1]['ds'] < 1e-9))
    out['x'][IC.key(x)] = ent
    save(out)
    kb = IX.k2b(sub, 'H')
    ent['k2b'] = kb
    log(f'  X K/2B {kb["K2B"]:.6f}; m_s^2 {kb["ms2"]:.6e}; xi formula {kb["xi_formula"]:+.7f}')
    log('  direct response, no dV_R:')
    d0 = IX.xi_direct(sub, 'H', False, log=log)
    log(f'  xi_dir {d0["xi_dir"]:+.8f} (fit residual {d0["fit_resid"]:.1e})')
    log('  direct response, with dV_R:')
    d1 = IX.xi_direct(sub, 'H', True, log=log)
    log(f'  xi_dir {d1["xi_dir"]:+.8f} (fit residual {d1["fit_resid"]:.1e})')
    ent['direct_no_thr'] = d0
    ent['direct_thr'] = d1
    ent['delta_thr'] = d1['xi_dir'] - d0['xi_dir']
    tolx = max(IC.C2_REL * abs(kb['xi_formula']), IC.C2_ABS)
    ent['C2_formula'] = dict(diff=d0['xi_dir'] - kb['xi_formula'], tol=tolx,
                             PASS=bool(abs(d0['xi_dir'] - kb['xi_formula']) <= tolx))
    log(f'  delta_thr {ent["delta_thr"]:+.6e}; formula check {ent["C2_formula"]}  ({time.time() - t0:.0f} s)')
    save(out)
    del sub

out['provenance'] = IX.module_hashes()
out['sec'] = round(time.time() - t0, 1)
VC.EN.restore_setting()
save(out)
log('done')
