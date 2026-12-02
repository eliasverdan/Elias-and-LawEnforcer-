"""Check LD: the one-loop light direction r1 (PROTOCOL_LD s.2.1).

Points:
 - Check BV's: x = 0.5, 1, 2, at BV's one-loop vacuum and tuning (vc_common.BV, m_R units);
 - Check RI's: k = 1/2, 1, 2, at RI's stored two-loop vacuum, with the couplings at its tau.
At each point it records:
 - LD-C2 (the first round, with the projection on r);
 - LD-C3 (convergence, four-fold level, residual);
 - for BV's points, X's side of LD-C4: Check VC's retune_joint in H with the projection on r1, then r1 again at that joint
   vacuum (a reading);
 - for RI's points, kappa = -d_tau V / d_tau V1h at the vacuum (RI's FastPlane along r1; d_tau V at tau_vac, d_tau V1h at
   tau* = tau_vac - ln k), and the angle to the referee's aligned direction (own_matching's rdir at tau_vac).

EXPECTED OUTCOME (written before the first run; PROTOCOL_LD C2, C3, Q8):
 - the first round reproduces Check VC's levels -2.2288e-3, -1.5114e-3, -1.8645e-2 m_R^2 and r weights 0.9968, 0.9973,
   0.9709;
 - the rounds converge to < 1e-9 at every point, the lowest level four-fold, the residual < 1e-8;
 - the self-consistency moves r1 by < 1e-3 rad from the first round;
 - r1 is about 0.06, 0.05 and 0.17 rad from r at x = 0.5, 1, 2, and at RI's points 0.05-0.15 rad from the aligned
   direction;
 - |kappa| < 0.1.

Usage: py -3.11 ld_dir.py  (with VC_CACHE set to Check VC's cache)    Output: out/ld_dir.json; stdout to
ld_dir_run<N>_output.txt. Results go to NOTE.md, not into this file.
"""
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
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


out = dict(setup_sec=round(time.time() - t0, 1), bv={}, ri={},
           provenance=LC.provenance(__file__, HERE / 'ld_common.py', HERE / 'ld_x.py', LC.VCW / 'vc_common.py'))
fn = LC.OUT / 'ld_dir.json'
log(f'setup done; VC cache {VC.CACHE}')

# ------------------------------------------------------------------ Check BV's points
for x in LC.BV_X:
    bv = VC.BV[x]
    log(f'BV point x = {x}: s0 {bv["s0"]:.8f}, m_t^2 {bv["mt2"]:+.8f} (m_R units)')
    sub = LX.LDSub(x, bv['s0'], bv['mt2'], log=log)
    r1, d = LX.light_direction(sub, log=log)
    tgt = LC.VC_C3[x]
    ent = dict(x=x, s0_bv=bv['s0'], mt2_bv=bv['mt2'], G=sub.G_source, r1=r1, direction=d,
               C2=dict(level=d['first_round']['level'], target_level=tgt[0], weight=d['first_round']['tree_weight'],
                       target_weight=tgt[1]))
    out['bv'][LC.key(x)] = ent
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

# ------------------------------------------------------------------ Check RI's points
xs = {k: math.exp(LC.ri_stored(k)['two']['tau_vac']) for k in LC.RI_K}
Gs, src = {}, {}
missing = []
for k, x in xs.items():
    c = np.asarray(RC.couplings(math.log(x))[0], float)
    G, s = LX.load_G(x, c, log)
    if G is None:
        missing.append(x)
    else:
        Gs[x], src[x] = G, s
if missing:
    log(f'building G at x = {", ".join(f"{q:.6f}" for q in missing)} in one pass')
    Gs.update(LX.build_G(tuple(missing), log))
    for q in missing:
        src[q] = dict(source='built here')
for k in LC.RI_K:
    st = LC.ri_stored(k)
    two = st['two']
    x = xs[k]
    log(f'RI point k = {k}: tau_vac {two["tau_vac"]:+.8f} (x {x:.6f}), s0 {two["s0"]:.8f}, m_t^2 {two["mt2"]:+.8f}')
    sub = LX.LDSub(x, two['s0'], two['mt2'], G=Gs.pop(x), G_source=src[x], log=log)
    r1, d = LX.light_direction(sub, log=log)
    kap = kappa(r1, k, two['tau_vac'], two['s0'], two['mt2'])
    ent = dict(k=k, x=x, tau_vac=two['tau_vac'], s0=two['s0'], mt2=two['mt2'], G=sub.G_source, r1=r1, direction=d,
               angle_to_aligned=angle(r1, sub.r_tree), kappa=kap)
    log(f'  angle to the aligned direction {ent["angle_to_aligned"]:.6f} rad; kappa {kap["kappa"]:+.4e} '
        f'(d_tau V {kap["dV_dtau"]:+.4e}, d_tau V1h {kap["dV1h_dtau_at_tau_star"]:+.4e})  ({time.time() - t0:.0f} s)')
    out['ri'][LC.key(k)] = ent
    LC.save(fn, out)
    del sub
VC.EN.restore_setting()
out['sec'] = round(time.time() - t0, 1)
LC.save(fn, out)
log('done')
