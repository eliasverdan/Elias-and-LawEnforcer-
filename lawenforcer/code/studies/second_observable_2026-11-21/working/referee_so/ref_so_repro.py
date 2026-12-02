"""Referee SO: independent reproduction of selected Check SO scan points. The engine (GL-W's glw_lib and GL-O's glo_sm)
is imported read-only (sys.dont_write_bytecode; run with py -3.11 -B). Nothing is written outside this folder.

For each task (R3 case index, fit label, t0) it:
 1. re-runs the engine chain the scan used (GLW.up, Thresholds.evaluate with lambda_0 = 1/(b1 t0) at MP-SC's 1L
    Lambda*, held fixed) and records rho', mu_m, the GW point's convention (crossing or extended) and B;
 2. recomputes, with its own formulas from the coefficient vector c at the GW point:
    - lambda_D5 = V_4(n_D5) and the Euler check n.V''.n = 12 lambda_D5;
    - the lowest colour-singlet doublet as the lowest eigenvalue of V'' on the 16 doublet directions (vs the engine);
    - K = (1/2) h.V''.h and Lam_h = V_4(h) from a quartic fit of V_4(n_D5 + s h) in s (s^2 and s^4 coefficients);
    - lambda_local = Lam_h - K^2/(4B) and its own two-field minimisation (grid + Nelder-Mead), with the analytic
      b-axis condition Lam_h > K^2/(2B);
    - the scalon entry of GL-O's heavy mass matrix (heavy_M2) against 8B and 12 lambda_D5 + 8B, and the scalon
      exchange T_s = 2K^2/m_s;
 3. evaluates the formal M_h (glo_sm.Mh_from_lambda_match at mu_m) for
    - lam_match (GL-O's tree matching, as the scan), and
    - the two-field ('record') form 4 (Lam_h - K^2/(4B) - T_t), i.e. the scalon at the GW mass 8B,
    and lam_match with alpha_s = 0.1222 and 0.1247 on the SM side (MP-SC's 1L alpha_s^SC range).

EXPECTED OUTCOME (written before the first run):
 - rho', lam_match, lam_local, K, Lam_h, D5_global and the formal M_h reproduce the scan's JSON to <= 1e-6 relative
   (same code path) and my own K, Lam_h, lambda_local agree with the engine to <= 1e-8;
 - every GW point is in the extended convention (crossing False), so the two-field test is at mu_m;
 - the scalon entry of heavy_M2 equals 12 lambda_D5(mu_m) + 8B, with lambda_D5(mu_m) > 0, so lam_match is less
   negative than 4 lambda_local by 4 K^2/(4B) x 12 lambda_D5/(12 lambda_D5 + 8B);
 - the record form gives no electroweak vacuum for the fits' own doublets, and its value rises with t0.

Usage: py -3.11 -B ref_so_repro.py <tag> <task> [<task> ...], task = case:fit:t0 (case 0 D, 1 S, 2 H), e.g.
       py -3.11 -B ref_so_repro.py a 0:F:0.5:0.4 0:F:0.5:0.8   ->  ref_so_repro_<tag>.json
"""
import glob
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import minimize

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
GLW_DIR = NOTES / 'gl_mechanisms_2026-11-06' / 'glw'
MPSC_DIR = NOTES / 'meeting_point_sc_2026-11-21' / 'working'
SO_DIR = HERE.parent
sys.path.insert(0, str(GLW_DIR))
import glw_lib as L  # noqa: E402  (read-only)
GS = L.GS

R3 = [(0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')]
B1 = 3.2423          # O(248) one-loop coefficient (GLW_REPORT l.221; on_b(248)[0])
LTOP0 = 3e16


def mpsc_record(fm, pat, flab):
    for fn in sorted(glob.glob(str(MPSC_DIR / 'mpsc_points_w*.jsonl'))):
        for line in open(fn, encoding='utf-8'):
            q = json.loads(line)
            if q['which'] == '1L' and abs(float(q['case'][0]) - fm) < 1e-12 and q['case'][1] == pat and q['fit'] == flab:
                return q
    raise KeyError((fm, pat, flab))


def scan_row(ci, flab, t0):
    d = json.loads((SO_DIR / f'so_higgs_{ci}.json').read_text(encoding='utf-8'))
    for r in d['rows']:
        if r['fit_label'] == flab and abs(r['t0'] - t0) < 1e-12:
            return r
    return None


def two_field_mine(B, K, Lh):
    """V(a, b) = B a^4 (ln a^2 - 1/2) + K a^2 b^2 + Lh b^4 - K b^2 (GL-O's P2, units v = 1)."""
    def V(a, b):
        a = np.abs(np.asarray(a, float)); b = np.asarray(b, float)
        with np.errstate(divide='ignore', invalid='ignore'):
            a4l = np.where(a > 0, a ** 4 * np.log(np.where(a > 0, a * a, 1.0)), 0.0)
        return B * (a4l - 0.5 * a ** 4) + K * a * a * b * b + Lh * b ** 4 - K * b * b
    A_, Bg = np.meshgrid(np.linspace(0.0, 2.0, 1001), np.linspace(0.0, 4.0, 2001), indexing='ij')
    VV = V(A_, Bg)
    i = np.unravel_index(np.argmin(VV), VV.shape)
    starts = [np.array([A_[i], Bg[i]]), np.array([1.0, 0.0])]
    if Lh > 0:
        starts.append(np.array([0.0, math.sqrt(K / (2 * Lh))]))
    best = None
    for x0 in starts:
        r = minimize(lambda x: float(V(abs(x[0]), x[1])), x0, method='Nelder-Mead',
                     options=dict(xatol=1e-12, fatol=1e-16, maxiter=40000))
        if best is None or r.fun < best.fun:
            best = r
    a_m, b_m = abs(best.x[0]), abs(best.x[1])
    vD5 = -B / 2
    glob_ = bool(best.fun >= vD5 - 1e-12 * abs(vD5) and abs(a_m - 1) < 1e-3 and b_m < 1e-3)
    return dict(a_min=a_m, b_min=b_m, V_min=float(best.fun), V_D5=vD5, D5_global=glob_,
                baxis=(-K * K / (4 * Lh)) if Lh > 0 else -math.inf, global_cond=bool(Lh > K * K / (2 * B)),
                depth_ratio=float(best.fun) / vD5)


def mh(mu, lam, als=None):
    try:
        r = GS.Mh_from_lambda_match(mu, lam, alphas=als)
        return r['Mh'] if r['status'] == 'ok' else r['status']
    except Exception as e:  # noqa: BLE001
        return 'error: ' + repr(e)


def analyse_doublet(W, c, B, mu_m, nh, label):
    Vpp = np.tensordot(c, W.H_D5, axes=1)
    Bb = W.S.M.B
    V4 = lambda x: float(c @ Bb.val(x))                     # noqa: E731
    n = W.nD5
    ss = np.array([-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0])
    fs = np.array([V4(n + s * nh) for s in ss])
    co = np.polyfit(ss, fs, 4)[::-1]                        # c0 .. c4
    K = 0.5 * float(nh @ Vpp @ nh)
    Lh = float(co[4])
    lam_loc = Lh - K * K / (4 * B)
    tf = two_field_mine(B, K, Lh)
    # GL-O's heavy matrix (engine) and its scalon entry
    ds = W.doublet_setup(nh)
    M2H = W.heavy_M2(ds, c, B)
    nH = ds['nH']
    m_s = float(nH @ M2H @ nH)
    mix = float(np.linalg.norm(M2H @ nH - m_s * nH))
    ms = W.match(ds, c, M2H)
    T_s_mine = 2 * K * K / m_s
    lam_match_mine = 4 * (Lh - T_s_mine - ms['T_t'])
    lam_rec = 4 * (Lh - K * K / (4 * B) - ms['T_t'])
    out = dict(label=label, K=K, K_engine=ms['K'], Lam_h=Lh, Lam_h_engine=ms['Lam_h'], poly_c2_minus_K=float(co[2] - K),
               poly_odd=[float(co[1]), float(co[3])], lam_local=lam_loc, two_field=tf, nH_norm=float(np.linalg.norm(nH)),
               m_s=m_s, eightB=8 * B, m_s_minus_8B=m_s - 8 * B, mix_norm=mix, T_s_engine=ms['T_s'], T_s_mine=T_s_mine,
               T_t=ms['T_t'], lam_match=ms['lam_match'], lam_match_mine=lam_match_mine, lam_rec=lam_rec,
               Mh_match=mh(mu_m, ms['lam_match']), Mh_rec=mh(mu_m, lam_rec),
               Mh_match_as1222=mh(mu_m, ms['lam_match'], 0.1222), Mh_match_as1247=mh(mu_m, ms['lam_match'], 0.1247))
    return out


def run_task(W, TS, ci, flab, t0):
    fm, pat = R3[ci]
    R0 = mpsc_record(fm, pat, flab)
    Lstar = R0['Lstar']
    lam0 = 1e4 if t0 == 0 else 1.0 / (B1 * t0)
    su, info = W.up(fm, pat, L.fit_by_label(flab), LTOP0)
    rec, gwp = TS.evaluate(fm, pat, flab, Lstar, su, lN=lam0, full=True, need_u=False)
    gw2 = rec.pop('_gw2')
    c = gw2['c']; B = gw2['B']; mu_m = rec['mu_m']
    lam_D5 = float(c @ W.vD5)
    euler = float(W.nD5 @ np.tensordot(c, W.H_D5, axes=1) @ W.nD5) - 12 * lam_D5
    # lowest doublet, engine and mine
    which, (lam_l, nh_l, u_l, E_l) = W.light_doublet(c)
    Vpp = np.tensordot(c, W.H_D5, axes=1)
    D = W.DOUBLET
    ev_doublet = np.linalg.eigvalsh(Vpp[np.ix_(D, D)])
    fit_m = L.fit_by_label(flab, yt=rec['yt_match'])
    nh_f = W.fit_h_vector(fit_m)
    res = dict(case=[fm, pat], fit=flab, t0=t0, lam0=lam0, Lstar=Lstar, rho_re=rec['rho_re'],
               rho_re_mpsc=R0['rho_re'], mu_m=mu_m, crossing_re=gw2['crossing'], crossing_noB=gw2.get('crossing_noB'),
               mustar_re=gw2.get('mustar'), B=B, MWR_re=gw2['MWR'], v=gw2.get('v'), lam_D5_at_eval=lam_D5,
               euler_check=euler, A=gw2.get('A'), v_over_mu_m=(gw2.get('v') / mu_m) if gw2.get('v') else None,
               lowest_which=which, lowest_lam_engine=lam_l, lowest_lam_mine=float(ev_doublet.min()),
               lowest_phi_sigma=[[float(z.real), float(z.imag)] for z in u_l],
               fit_tanb=fit_m['tanb'], fit_th_u=fit_m['th_u'], fit_th_d=fit_m['th_d'], fit_y=fit_m['y'], fit_s=fit_m['s'],
               fit_h_lam=float(nh_f @ Vpp @ nh_f))
    res['fit'] = analyse_doublet(W, c, B, mu_m, nh_f, 'fit')
    res['lowest'] = analyse_doublet(W, c, B, mu_m, nh_l, 'lowest')
    # the engine's own doublet_eval (as the scan called it), for the comparison with the scan's JSON
    for light in ('fit', 'lowest'):
        de = L.doublet_eval(W, gw2, None, light=light, fit=fit_m, mlist=[('mu_m', mu_m)])
        res['de_' + light] = dict(lam_match=de['match_mu_m']['lam_match'], Mh=de['match_mu_m']['SM'].get('Mh'),
                                  status=de['match_mu_m']['SM'].get('status'), lam_local=de['lam_local'],
                                  D5_global=de['two_field']['D5_global'], K=de['K'], Lam_h=de['Lam_h'])
    sr = scan_row(ci, flab, t0)
    if sr is not None:
        cmp = dict(rho_rel=rec['rho_re'] / sr['rho_re'] - 1, mu_m_rel=mu_m / sr['mu_m'] - 1)
        for light in ('fit', 'lowest'):
            s = sr['light_' + light]; m = res['de_' + light]
            cmp[light] = dict(lam_match=m['lam_match'] - s['lam_match'], lam_local=m['lam_local'] - s['lam_local'],
                              K=m['K'] - s['K'], Lam_h=m['Lam_h'] - s['Lam_h'], D5_same=m['D5_global'] == s['D5_global'],
                              Mh=(m['Mh'] - s['SM']['Mh']) if (isinstance(m['Mh'], float) and isinstance(s['SM'].get('Mh'), float)) else (m['status'], s['SM']['status']))
        res['vs_scan'] = cmp
    return res


def fmt(x, n=4):
    return f'{x:.{n}f}' if isinstance(x, float) else str(x)


def main():
    tag = sys.argv[1]
    tasks = []
    for t in sys.argv[2:]:
        ci, fam, fx, t0 = t.split(':')
        tasks.append((int(ci), fam + ':' + fx, float(t0)))
    T0 = time.time()
    W = L.GLW('sigma'); TS = L.Thresholds(W)
    print(f'engine built in {time.time() - T0:.0f} s', flush=True)
    out = []
    for ci, flab, t0 in tasks:
        t1 = time.time()
        r = run_task(W, TS, ci, flab, t0)
        out.append(r)
        print(f"\n== case {r['case']} {flab} t0 {t0} (lambda_0 {r['lam0']:.5g}); {time.time() - t1:.0f} s", flush=True)
        print(f"  rho' {r['rho_re']:.6f}; mu_m {r['mu_m']:.6e}; crossing_re {r['crossing_re']} (noB {r['crossing_noB']}); "
              f"B {r['B']:.6f}; lambda_D5(eval) {r['lam_D5_at_eval']:+.6f} (12 lam {12 * r['lam_D5_at_eval']:.5f}, "
              f"8B {8 * r['B']:.5f}); Euler check {r['euler_check']:.1e}; v/mu_m {fmt(r['v_over_mu_m'])}", flush=True)
        print(f"  lowest doublet: {r['lowest_which']}, engine lam {r['lowest_lam_engine']:.6f}, mine (16-dim) "
              f"{r['lowest_lam_mine']:.6f}; (phi, sigma) {r['lowest_phi_sigma']}", flush=True)
        print(f"  fit at mu_m: tanb {r['fit_tanb']:.4f} th_u {r['fit_th_u']:.4f} th_d {r['fit_th_d']:.4f} y {r['fit_y']:.4f} "
              f"s {r['fit_s']:+.4f}", flush=True)
        for light in ('fit', 'lowest'):
            a = r[light]
            tf = a['two_field']
            print(f"  [{light}] K {a['K']:.6f} (engine {a['K_engine']:.6f}) Lam_h {a['Lam_h']:.6f} (engine {a['Lam_h_engine']:.6f}) "
                  f"poly checks {a['poly_c2_minus_K']:.1e} {a['poly_odd'][0]:.1e} {a['poly_odd'][1]:.1e}", flush=True)
            print(f"      lam_local {a['lam_local']:+.6f}; two-field (mine): min ({tf['a_min']:.3f}, {tf['b_min']:.3f}) "
                  f"V {tf['V_min']:.6f} vs D5 {tf['V_D5']:.6f}, D5 global {tf['D5_global']}, Lh > K^2/2B {tf['global_cond']}, "
                  f"depth ratio {tf['depth_ratio']:.3f}", flush=True)
            print(f"      scalon entry m_s {a['m_s']:.6f} = 8B {a['eightB']:.6f} + {a['m_s_minus_8B']:.6f} (|nH| {a['nH_norm']:.6f}, "
                  f"mixing {a['mix_norm']:.1e}); T_s engine {a['T_s_engine']:.6f} mine {a['T_s_mine']:.6f}; T_t {a['T_t']:.2e}", flush=True)
            print(f"      lam_match {a['lam_match']:+.6f} (mine {a['lam_match_mine']:+.6f}); record form 4(Lh-K^2/4B-T_t) "
                  f"{a['lam_rec']:+.6f}; M_h: match {fmt(a['Mh_match'], 2)}, record form {fmt(a['Mh_rec'], 2)}; "
                  f"match at alpha_s 0.1222 / 0.1247: {fmt(a['Mh_match_as1222'], 2)} / {fmt(a['Mh_match_as1247'], 2)}", flush=True)
        if 'vs_scan' in r:
            print(f"  vs scan JSON: {r['vs_scan']}", flush=True)
        else:
            print('  (no scan row at this t0)', flush=True)
    (HERE / f'ref_so_repro_{tag}.json').write_text(json.dumps(L.jclean(out), indent=1, default=str), encoding='utf-8',
                                                   newline='\n')
    print(f'\ndone in {time.time() - T0:.0f} s', flush=True)


if __name__ == '__main__':
    main()
