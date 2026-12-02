"""Referee W5, item 2: independent reproduction of W5's numbers with ref_common (own gauge running in closed form with
the step at M_b, own Yukawa running, LSODA quartic flow with an event, own GW assembly), compared with
w5/w5_window_output.json. About 20 quartic runs."""
import sys, json, math, time, pathlib
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
t0 = time.time()
import ref_common as rc
W5 = json.load(open(rc.ROOT / 'w5' / 'w5_window_output.json'))
OUT = {}
def log(*a): print(f'[{time.time() - t0:6.1f} s]', *a, flush=True)

log('own one-loop b =', [str(x) for x in rc.BQ], '; W5 engine b =', W5['C0a']['b'])
log('own two-loop B =', [[str(x) for x in row] for row in rc.B2Q])
log('   max |own B - W5 two_loop_B| =', float(np.abs(rc.B2 - np.array(W5['C0a']['two_loop_B'])).max()))
log(f'Yukawa hand formula vs W1 engine (3 random points, gL = gR): max rel. dev. {rc.check_yukawa_formula():.1e}')
log(f'|t_18 n_D5| = {rc.t18:.12f} (M_WR = g_R v |t_18 n_D5|); c_N . v_D5 = {float(rc.w.cN @ rc.vD5):.12f}')

def rel(a, b): return a / b - 1
# ---- control: no threshold, Lambda_b = 1e16, lambda_N = 30 (W5 C0b and the k3 record)
ctl = {}
for case, ref in (((0.5681, 'D'), 5.1059e13), ((1e-5, 'H'), 6.1832e13)):
    up = rc.UpRun(rc.f0_of(*case), Mb=None)
    r = rc.flow(up, 1.0e16, 30.0)
    w5v = next(x['MWR'] for x in W5['C0']['C0b'] if tuple(x['case']) == case and x['Lb'] == 1e16)
    ctl[str(case)] = dict(own=r['MWR']['mu*'], w5=w5v, k3=ref)
    log(f'control {case} no threshold, Lb 1e16, lambda_N 30: own {r["MWR"]["mu*"]:.6e} (analytic g_R v|t18 n|: '
        f'{r["MWR"]["mu*_analytic"]:.6e}); W5 C0b {w5v:.6e} ({rel(r["MWR"]["mu*"], w5v) * 100:+.4f} %); k3 {ref:.4e}')
OUT['control'] = ctl

# ---- baseline at S1, S3 (lambda_N = 100 and 300), and S2, S4 (no crossing)
base = {}
for p in ('S1', 'S3', 'S2', 'S4'):
    Mb, Lam = rc.S_POINTS[p]
    for case in ((0.5681, 'D'), (1e-5, 'H')):
        key = f'{p}|{case[0]:g}|{case[1]}'
        up = rc.UpRun(rc.f0_of(*case), Mb=Mb)
        g_at_Lam = rc.g_analytic(math.log(Lam), Mb).tolist()
        r300 = rc.flow(up, Lam, 300.0)
        ref = W5['C1'][key]
        if not r300['crossing']:
            base[key] = dict(crossing=False, lam_end=r300['lam_end'], lam_min=r300['lam_min'], w5_MWR=ref['MWR'])
            log(f'{key}: no D5 crossing above m_R (lambda_D5(m_R) = {r300["lam_end"]:+.5f}, min on the path '
                f'{r300["lam_min"]:+.5f}); W5: MWR = {ref["MWR"]}; g(Lambda) own {np.round(g_at_Lam, 6).tolist()} '
                f'W5 {np.round(ref["g"]["Lambda"], 6).tolist()}')
            continue
        r100 = rc.flow(up, Lam, 100.0)
        M = r300['MWR']; Mw = ref['MWR']
        conv = M['mu*'] / r100['MWR']['mu*'] - 1
        base[key] = dict(crossing=True, mustar=r300['mustar'], w5_mustar=ref['mustar'], MWR=M, w5_MWR=Mw, conv=conv,
                         w5_conv=ref['conv'], g_Lambda=g_at_Lam, w5_g_Lambda=ref['g']['Lambda'], A=r300['A'], B=r300['B'],
                         v_over_mustar=r300['v'] / r300['mustar'], nfev=r300['nfev'])
        log(f'{key}: mu* own {r300["mustar"]:.6e} vs W5 {ref["mustar"]:.6e} ({rel(r300["mustar"], ref["mustar"]) * 100:+.4f} %); '
            f'M_WR(mu*) own {M["mu*"]:.6e} = {M["mu*"] / rc.MR:.4f} m_R vs W5 {Mw["mu*"]:.6e} ({rel(M["mu*"], Mw["mu*"]) * 100:+.4f} %); '
            f'2mu*: {rel(M["2mu*"], Mw["2mu*"]) * 100:+.4f} %; e mu*: {rel(M["2.71828mu*"], Mw["e mu*"]) * 100:+.4f} %; '
            f'mu* e^-1/2: {rel(M["0.606531mu*"], Mw["mu* e^-1/2"]) * 100:+.4f} %; M(300)/M(100) - 1 own {conv * 100:+.4f} % '
            f'(W5 {ref["conv"] * 100:+.4f} %); v/mu* = {r300["v"] / r300["mustar"]:.4f}; M_WR/mu* = {M["mu*"] / r300["mustar"]:.4f}')
        log(f'      g(Lambda) own {np.round(g_at_Lam, 7).tolist()} vs W5 {np.round(ref["g"]["Lambda"], 7).tolist()}')
OUT['baseline'] = {k: {kk: (vv.tolist() if isinstance(vv, np.ndarray) else vv) for kk, vv in v.items()} for k, v in base.items()}

# ---- V-2L at S3 (0.5681, D) and S1 (1e-5, H); and the omitted two-loop Majorana term
v2 = {}
for p, case in (('S3', (0.5681, 'D')), ('S1', (1e-5, 'H'))):
    Mb, Lam = rc.S_POINTS[p]; key = f'{p}|{case[0]:g}|{case[1]}'
    up2 = rc.UpRun(rc.f0_of(*case), Mb=Mb, loops=2)
    r = rc.flow(up2, Lam, 300.0)
    ref = W5['C2'][key]['V2L']
    v2[key] = dict(own=r['MWR']['mu*'], w5=ref['mu*'], own_2mu=r['MWR']['2mu*'], w5_2mu=ref['2mu*'])
    log(f'V-2L {key}: own {r["MWR"]["mu*"]:.6e} ({r["MWR"]["mu*"] / rc.MR:.4f} m_R) vs W5 {ref["mu*"]:.6e} '
        f'({rel(r["MWR"]["mu*"], ref["mu*"]) * 100:+.4f} %); V-2L + 2mu*: own {r["MWR"]["2mu*"] / rc.MR:.4f} m_R vs W5 '
        f'{ref["2mu*"] / rc.MR:.4f} ({rel(r["MWR"]["2mu*"], ref["2mu*"]) * 100:+.4f} %)')
    if p == 'S3':
        up2m = rc.UpRun(rc.f0_of(*case), Mb=Mb, loops=2, maj2=True)
        rm = rc.flow(up2m, Lam, 300.0)
        v2[key]['with_majorana_2loop'] = rm['MWR']['mu*']; v2[key]['with_majorana_2loop_2mu'] = rm['MWR']['2mu*']
        log(f'      with the two-loop Majorana gauge term (-7.5 sum f^2, omitted by v2l.py and W5): '
            f'{rm["MWR"]["mu*"] / rc.MR:.4f} m_R ({rel(rm["MWR"]["mu*"], r["MWR"]["mu*"]) * 100:+.3f} %), with 2mu*: '
            f'{rm["MWR"]["2mu*"] / rc.MR:.4f} m_R')
OUT['V2L'] = v2

# ---- second ODE method and the strong-coupling limit at S3 (0.5681, D)
Mb, Lam = rc.S_POINTS['S3']; up = rc.UpRun(rc.f0_of(0.5681, 'D'), Mb=Mb)
rR = rc.flow(up, Lam, 300.0, method='Radau', rtol=1e-10, atol=1e-13)
rL = rc.flow(up, Lam, 300.0)
log(f'S3 (0.5681, D), lambda_N 300: Radau (1e-10) {rR["MWR"]["mu*"]:.8e} vs LSODA (1e-8) {rL["MWR"]["mu*"]:.8e} '
    f'({rel(rR["MWR"]["mu*"], rL["MWR"]["mu*"]):+.2e})')
curve = {}
for lN in (10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 1.0e4):
    r = rL if lN == 300.0 else rc.flow(up, Lam, lN)
    curve[lN] = r['MWR']['mu*'] / rc.MR
log('S3 (0.5681, D) lambda_N curve (M_WR/m_R): ' + ', '.join(f'{k:g}: {v:.5f}' for k, v in curve.items()))
lam_inf = curve[1.0e4]
log(f'   deviation from lambda_N = 1e4: ' + ', '.join(f'{k:g}: {(v / lam_inf - 1) * 100:+.3f} %' for k, v in curve.items()))
w5c = dict(W5['C3']['lambda_curve']['S3'])
log('   W5 C3 lambda curve at S3 (M_WR/m_R): ' + ', '.join(f'{l:g}: {m / rc.MR:.5f}' for l, m in W5['C3']['lambda_curve']['S3']))
OUT['radau_vs_lsoda'] = [rR['MWR']['mu*'], rL['MWR']['mu*']]; OUT['lambda_curve_S3_D'] = curve
json.dump(OUT, open(HERE / 'ref_repro_output.json', 'w'), indent=1, default=float)
log('done')
