"""Check IH, Part A (PROTOCOL_IH s.2.1) and controls IH-C1, IH-C2, IH-C5.

 - IH-C1: Check VC's diagnostic reproduced, at Check BV's x = 1 point (LDSub there is vc_common.Sub(1.0): same point,
   couplings and potential; its G comes from Check VC's cache, verified), convention F, retune_joint('F'): K/2B and
   m^2/H^2 at H = 0.005 m_R (the lowest eigenvalue of the full X-Hessian at the (s, s_L) minimum, as VC printed it).
 - At x = 1, 0.5, 2, convention H: Check LD's joint point as the start, then align (light_direction + retune_joint('H')
   until s0 and r1 move by < 1e-9); X's own K/2B (IH-C2 against xi_dir and against Check LD's one-loop plane); xi_dir
   without and with dV_R; delta_thr.
 - IH-C5 at x = 1: dV_R's analytic gradient against central differences (step 1e-5) at the vacuum and at one random
   point of X (seed 2411); its R-coefficient against d/dR of V1_shifted at R = 0 (+-1e-6).

EXPECTED OUTCOME (written before the first run; PROTOCOL_IH s.3, s.5): IH-C1 reproduces 1.2210 and -0.44208; X's K/2B
is about 1.395, 1.221, 1.025 at x = 0.5, 1, 2 (Check LD's plane at one loop) and xi_dir matches the formula; the
thresholds are a few 1e-3 (Q3: |delta_thr(1)| < 0.005); the alignment converges in 2-3 rounds.

Usage: py -3.11 ih_xi.py  (with VC_CACHE set to Check VC's cache)    Output: out/ih_xi.json; stdout to
ih_xi_run<N>_output.txt. Results go to NOTE.md, not into this file.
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
import ih_common as IC   # noqa: E402
import ih_x as IX   # noqa: E402
import numpy as np   # noqa: E402

VC = IX.VC
fn = IC.OUT / 'ih_xi.json'


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


out = dict(setup_sec=round(time.time() - t0, 1), cache=str(VC.CACHE))
MATCH = IC.ld_matching()

# ---------------------------------------------------------------- IH-C1
bv = VC.BV[1.0]
log(f'IH-C1: Check BV point x = 1 (s0 {bv["s0"]:.8f}, m_t^2 {bv["mt2"]:+.8f}), convention F')
sub = IX.IHSub(1.0, bv['s0'], bv['mt2'], log=log)
tu = sub.retune_joint('F')
log(f'  joint vacuum F: s {tu["s"]:.8f}, m_t^2 {tu["mt2"]:+.10f}, |grad| {tu["grad"]:.1e}')
kb = IX.k2b(sub, 'F')
fF = sub.fH('F', 0.005, False)
yH, info = IX.sym_min(fF, sub.y_fv)
wfull = np.linalg.eigvalsh(IX.hess(fF, yH))
m2H2 = float(wfull[0]) / 0.005 ** 2
c1 = dict(K2B=kb['K2B'], m2H2=m2H2, full_levels=wfull[:6].tolist(), k2b=kb, joint=dict(s=tu['s'], mt2=tu['mt2']),
          target=IC.C1_TARGET,
          pass_K2B=abs(kb['K2B'] - IC.C1_TARGET['K2B']) <= IC.C1_TARGET['K2B_tol'],
          pass_m2=abs(m2H2 - IC.C1_TARGET['m2H2']) <= IC.C1_TARGET['m2H2_tol'])
c1['PASS'] = bool(c1['pass_K2B'] and c1['pass_m2'])
out['C1'] = c1
log(f'IH-C1: K/2B {kb["K2B"]:.6f} (target 1.2210), m^2/H^2 at H 0.005 {m2H2:+.6f} (target -0.44208): PASS {c1["PASS"]}')
IC.save(fn, out)
del sub

# ---------------------------------------------------------------- Part A at x = 1, 0.5, 2 (convention H)
out['x'] = {}
for x in (1.0, 0.5, 2.0):
    s_j, mt2_j = IC.ld_joint(x)
    log(f'x = {x}: Check LD joint point s {s_j:.10f}, m_t^2 {mt2_j:+.10f}')
    sub = IX.IHSub(x, s_j, mt2_j, log=log)
    r1, hist = IX.align(sub, log=log)
    ent = dict(x=x, start=dict(s=s_j, mt2=mt2_j), align=hist, s0=float(sub.y_fv[0]), mt2=float(sub.mt2),
               angle_tree=float(math.acos(min(1.0, abs(float(r1 @ sub.r_tree))))), G=sub.G_source)
    out['x'][IC.key(x)] = ent
    IC.save(fn, out)
    kb = IX.k2b(sub, 'H')
    ent['k2b'] = kb
    pl = MATCH['one_plane'][x]
    ent['plane_one_K2B'] = pl['K'] / (2 * pl['B'])
    log(f'  X K/2B {kb["K2B"]:.6f} (plane one loop {ent["plane_one_K2B"]:.6f}); m_s^2 {kb["ms2"]:.6e}, H_s,sL '
        f'{kb["H_s_sL"]:+.2e}; xi formula {kb["xi_formula"]:+.7f}')
    log('  direct response, no dV_R:')
    d0 = IX.xi_direct(sub, 'H', False, log=log)
    log(f'  xi_dir {d0["xi_dir"]:+.8f} (slope {d0["slope"]:+.4e}, fit residual {d0["fit_resid"]:.1e})')
    log('  direct response, with dV_R:')
    d1 = IX.xi_direct(sub, 'H', True, log=log)
    log(f'  xi_dir {d1["xi_dir"]:+.8f} (slope {d1["slope"]:+.4e}, fit residual {d1["fit_resid"]:.1e})')
    ent['direct_no_thr'] = d0
    ent['direct_thr'] = d1
    ent['delta_thr'] = d1['xi_dir'] - d0['xi_dir']
    tolx = max(IC.C2_REL * abs(kb['xi_formula']), IC.C2_ABS)
    ent['C2'] = dict(xi_dir=d0['xi_dir'], xi_formula=kb['xi_formula'], diff=d0['xi_dir'] - kb['xi_formula'], tol=tolx,
                     pass_formula=abs(d0['xi_dir'] - kb['xi_formula']) <= tolx,
                     K2B_X=kb['K2B'], K2B_plane=ent['plane_one_K2B'],
                     rel_plane=abs(kb['K2B'] - ent['plane_one_K2B']) / abs(ent['plane_one_K2B']))
    ent['C2']['pass_plane'] = ent['C2']['rel_plane'] <= IC.C2_PLANE
    ent['C2']['PASS'] = bool(ent['C2']['pass_formula'] and ent['C2']['pass_plane'])
    log(f'  delta_thr {ent["delta_thr"]:+.6e}; IH-C2 formula diff {ent["C2"]["diff"]:+.2e} (tol {tolx:.1e}), plane rel '
        f'{ent["C2"]["rel_plane"]:.2e}: PASS {ent["C2"]["PASS"]}  ({time.time() - t0:.0f} s)')
    IC.save(fn, out)
    if x == 1.0:
        # IH-C5
        rng = np.random.default_rng(2411)
        pts = dict(vacuum=sub.y_fv.copy(), random=sub.y_fv + 0.3 * rng.standard_normal(IX.DIM))
        c5 = {}
        for nm, y in pts.items():
            v, g = sub.dVR_and_grad(y, 'H', 1.0)
            gn = np.zeros(IX.DIM)
            for a in range(IX.DIM):
                e = np.zeros(IX.DIM); e[a] = 1e-5
                gn[a] = (sub.dVR_and_grad(y + e, 'H', 1.0)[0] - sub.dVR_and_grad(y - e, 'H', 1.0)[0]) / 2e-5
            rel_g = float(np.abs(g - gn).max() / np.abs(gn).max())
            dR = 1e-6
            dnum = (sub.V1_shifted(y, 'H', dR) - sub.V1_shifted(y, 'H', -dR)) / (2 * dR)
            rel_R = abs(dnum - v) / abs(v)
            v1_0 = sub.V1(y, 'H'); v1_s0 = sub.V1_shifted(y, 'H', 0.0)
            c5[nm] = dict(dVR_coef=v, dnum=dnum, rel_R=rel_R, rel_grad=rel_g, V1=v1_0, V1_shifted_R0=v1_s0,
                          pass_grad=rel_g <= 1e-6, pass_R=rel_R <= 1e-5)
            log(f'  IH-C5 {nm}: gradient rel {rel_g:.2e}; R-coefficient {v:+.8e} vs d/dR {dnum:+.8e} (rel {rel_R:.2e}); '
                f'V1 {v1_0:+.10e} vs shifted at R=0 {v1_s0:+.10e}')
        c5['PASS'] = bool(all(c5[k]['pass_grad'] and c5[k]['pass_R'] for k in pts))
        out['C5'] = c5
        IC.save(fn, out)
    del sub

out['xi_eff'] = {}
for case, m in MATCH.items():
    if case == 'one_plane':
        continue
    xt = IC.xi_tree(m['K'], m['B'])
    dthr = out['x'][IC.key(m['x'])]['delta_thr']
    out['xi_eff'][case] = dict(x=m['x'], K=m['K'], B=m['B'], K2B=m['K'] / (2 * m['B']), xi_tree=xt, delta_thr=dthr,
                               xi_eff=xt + dthr, lam=m['lam'], Mh=m['Mh'], src=m['src'])
    log(f'xi_eff {case}: (1/6)(1 - K/2B) {xt:+.7f} + delta_thr {dthr:+.7f} = {xt + dthr:+.7f}')
out['provenance'] = IX.module_hashes()
out['sec'] = round(time.time() - t0, 1)
VC.EN.restore_setting()
IC.save(fn, out)
log('done')
