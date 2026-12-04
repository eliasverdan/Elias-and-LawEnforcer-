"""Referee PX2: direct cells with the author's code (px2_run3.run_cell pieces, imported read-only) and a long guard.

Usage: py -3.11 -B ref_cells.py TAG hs rd alpha trh bg mode [guard_s] [h_avg_mR|-] [mu abs|pos|pix] [kind E|T] [tm TD|TI] [t1|not1]
  bg   'osc' | 'avg'
  mode 'full'   : PIX's 10-step bisection from 1e9 GeV (as run_cell), guard as given
       'decide' : osc probe relative to h_avg (the author's averaged h_crit of the same cell): first the patch at the
                  margin-zero amplitude h_need; then a short bisection (3 more runs) on the side it lands, inside
                  [0.80, 1.04] h_avg. Every run logged (status, N, wall time).
Writes only referee_px2/ref_cell_<TAG>.json.
"""
import json
import math
import os
import pathlib
import sys
import time

for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
PX2D = HERE.parent
sys.path.insert(0, str(PX2D))
import px2_run3 as R3  # noqa: E402  (read-only; asserts the frozen prefix)

P = R3.P
T0 = time.time()


def log(m):
    print(f'[{time.time() - T0:7.1f} s] {m}', flush=True)


def setup(hs, rd, alpha, trh, bg, t1=True, mu='abs', tm='TD', kind='E', nm='RI_k1'):
    R3.init_proc()
    G = R3._G; MR = G['MR']
    m = G['M'][nm]
    b = G['BG'][f'{kind}{hs:g}']; bgd = P.load_bg(kind, hs); He = b['H_end']
    X = P.XTab(m['x_X'], m['lam'], m['x'])
    xi = P.xi_of(m, rd, G['xA']['F2_iii']['dLtau'])
    pr = P.SL.Profile(m['x'], xi, 'i', lam_x=m['lam'])
    t1t = R3.get_t1() if t1 else None
    xi_end = float(pr.at(min(0.5 * math.log(12 * He * He), pr.t1))['xi'])
    sp = R3.spread_t1(bgd, xi_end, t1t)
    V = R3.UV2(pr, X, t1=t1t, mu=mu)
    fl = P.flat_barrier(V, pr.mu1)
    ceil = P.trh_ceiling(He)
    T_RH = ceil if trh == 'ceil' else float(trh)
    th = R3.thermal_history(He, T_RH, b['m_phi'], tm, alpha)
    No = P.n_obs(b['H_star_GeV'], He, T_RH)
    return dict(MR=MR, He=He, X=X, xi=xi, xi_end=xi_end, sp=sp, V=V, fl=fl, T_RH=T_RH, th=th, No=No,
                osc=(bgd if bg == 'osc' else None))


def surv(S, hc):
    sv = P.survival(hc, S['sp'], S['He'], S['No'], None, S['xi_end'])['BD']
    return sv


def h_need(S):
    sv = surv(S, S['MR'])            # u at h = m_R
    need = sv['need']
    f = lambda u: u - math.log1p(u) - need
    lo, hi = 1.0, 1e4
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    u0 = 0.5 * (lo + hi)
    return S['MR'] * math.sqrt(u0 / sv['u']), need, u0


def one(S, h0):
    t = time.time()
    r = P.run_post(S['V'], S['X'], S['He'], S['sp']['g'], h0, S['th'], S['fl'], S['osc'])
    r['sec'] = round(time.time() - t, 1); r['h0_mR'] = h0 / S['MR']
    r['guard_hit'] = (r['status'] == 'stuck' and r['N'] < P.N_CAP)
    log(f"  run h0 {h0 / S['MR']:.5f} m_R -> {r['status']} N {r['N']} exit {r['N_exit']} ({r['sec']} s)")
    return r


def main():
    tag, hs, rd, alpha, trh, bg, mode = sys.argv[1:8]
    guard = float(sys.argv[8]) if len(sys.argv) > 8 else 3000.0
    h_avg = float(sys.argv[9]) if len(sys.argv) > 9 and sys.argv[9] != '-' else None
    mu = sys.argv[10] if len(sys.argv) > 10 else 'abs'
    kind = sys.argv[11] if len(sys.argv) > 11 else 'E'
    tm = sys.argv[12] if len(sys.argv) > 12 else 'TD'
    t1on = (sys.argv[13] != 'not1') if len(sys.argv) > 13 else True
    hs = float(hs); alpha = float(alpha)
    trh = trh if trh == 'ceil' else float(trh)
    P.T_GUARD = guard
    S = setup(hs, rd, alpha, trh, bg, t1=t1on, mu=mu, tm=tm, kind=kind)
    MR = S['MR']
    hn, need, un = h_need(S)
    log(f'{tag}: hs {hs} rd {rd} alpha {alpha} T_RH {S["T_RH"]:.4e} bg {bg} xi {S["xi"]:.5f} sigma/H_end '
        f'{math.sqrt(P.var_below(S["sp"], 1.0)) / S["He"]:.4f} need {need:.2f} u_need {un:.2f} h_need {hn / MR:.5f} m_R; guard {guard}')
    out = dict(tag=tag, mu=mu, kind=kind, tm=tm, t1=t1on, hs=hs, rd=rd, alpha=alpha, T_RH=S['T_RH'], bg=bg, xi=S['xi'], need=need, u_need=un,
               h_need_mR=hn / MR, guard=guard, runs=[])
    if mode == 'full':
        hc = P.h_crit(S['V'], S['X'], S['He'], S['sp']['g'], S['th'], S['fl'], osc_bg=S['osc'])
        sv = surv(S, hc['h_crit'])
        out.update(hc=hc, h_crit_mR=hc['h_crit'] / MR, u=sv['u'], margin=sv['margin'])
        log(f'{tag}: FULL h_crit {hc["h_crit"] / MR:.5f} m_R ({hc}) u {sv["u"]:.2f} margin {sv["margin"]:+.2f}')
    else:
        r = one(S, hn); out['runs'].append(r)
        ok = r['status'] == 'safe'
        if h_avg is not None:
            lo, hi = (math.log(hn), math.log(1.04 * h_avg * MR)) if ok else (math.log(0.80 * h_avg * MR), math.log(hn))
            for _ in range(3):
                mm = 0.5 * (lo + hi)
                rr = one(S, math.exp(mm)); out['runs'].append(rr)
                if rr['status'] == 'safe':
                    lo = mm
                else:
                    hi = mm
            out['bracket_mR'] = [math.exp(lo) / MR, math.exp(hi) / MR]
            out['rho_bracket'] = [math.exp(lo) / MR / h_avg, math.exp(hi) / MR / h_avg]
            hc = math.exp(0.5 * (lo + hi))
            sv = surv(S, hc)
            out.update(h_crit_mR=hc / MR, u=sv['u'], margin=sv['margin'], rho=hc / MR / h_avg)
            log(f'{tag}: decide: h_need safe = {ok}; bracket {out["bracket_mR"]} m_R; rho bracket {out["rho_bracket"]}; '
                f'mid margin {sv["margin"]:+.2f}')
        out['survives_at_h_need'] = ok
    (HERE / f'ref_cell_{tag}.json').write_text(json.dumps(P.jclean(out), indent=1), encoding='utf-8', newline='\n')
    log('done')


if __name__ == '__main__':
    main()
