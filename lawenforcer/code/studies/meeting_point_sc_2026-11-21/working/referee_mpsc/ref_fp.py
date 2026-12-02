"""Referee recomputation for Test MP-SC: fixed points Lambda* = mu'(Lambda*), rho', u, with the referee's own loop and
meeting finders (ref_common.py); the scalar sector run on the one-loop rematched trajectory (as the test) and, as a
check of the 2L variant's construction, on the two-loop rematched trajectory.
Usage: py -3.11 ref_fp.py D    > ref_fp_D_output.txt     ((0.5681, D) F:0.5: 1L, 2L, 2L-consistent, fully-2L)
       py -3.11 ref_fp.py H    > ref_fp_H_output.txt     ((1e-5, H) F:0.5: 1L, 2L, 2L-consistent)
       py -3.11 ref_fp.py scan > ref_fp_scan_output.txt  (mu'(Lambda) over [0.5, 3] Lambda_0 for (0.5681, D) F:0.5)"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_common as RC
import numpy as np
L = RC.L

T0 = time.time()
R = RC.Ref()
W = R.W
print(f'engine built in {R.build_s:.0f} s; one-loop b {W.S.b}; Gauge2L one-loop b (factor order check) {list(R.G2.b)}',
      flush=True)
REC = RC.read_records(HERE.parent)
MP = RC.read_mp(RC.NOTES / 'meeting_point_run_2026-11-16' / 'working' / 'mp_points.jsonl')
part = sys.argv[1]


def cmp(label, mine, rec, tol=None):
    rel = mine / rec - 1
    s = f'    {label}: referee {mine:.8e}  record {rec:.8e}  rel {rel:+.2e}'
    print(s + (f'  [{"OK" if abs(rel) < tol else "DIFF"} at {tol:g}]' if tol else ''), flush=True)
    return rel


def report(tag, out, rec=None):
    print(f"  {tag}: Lambda* {out['Lstar']:.8e}; m_R(own) {out['mR_own']:.8e} ({out['mR_own'] / L.MR:.5f} m_R); "
          f"g4 {out['g4']:.7f}, gL {out['gL']:.7f}, y_t {out['yt']:.7f}; M_WR' {out['MWR_re']:.6e} "
          f"({out['MWR_re'] / L.MR:.5f} m_R); rho' {out['rho_re']:.6f} (ln {math.log(out['rho_re']):+.5f}); "
          f"crossing' {out['crossing_re']}; B' {out['B_re']:.6e}; u {out.get('u', float('nan')):.5f}; "
          f"iter_change {out.get('iter_change', float('nan')):+.2e}; couplings at the start (g4, gL, gR) "
          f"{[round(x, 6) for x in out['g_at_start']]}", flush=True)
    if rec is not None:
        cmp("Lambda*", out['Lstar'], rec['Lstar'], 1e-5)
        cmp("m_R(own)", out['mR_own'], rec['mR_own'], 1e-5)
        cmp("M_WR'", out['MWR_re'], rec['MWR_re'], 1e-4)
        cmp("rho'", out['rho_re'], rec['rho_re'], 1e-4)
        cmp("u", out['u'], rec['u'], 1e-3)


def run_case(case, flab, variants):
    fm, pat = case
    fit = L.fit_by_label(flab)
    t1 = time.time()
    su, info = R.up1(fm, pat, fit, RC.LTOP0)
    print(f'\n=== case {case} {flab}: one-loop up-run from m_R built ({time.time() - t1:.0f} s)', flush=True)
    # MP's meeting points from W1's matching: closed form (1L) and the referee's two-loop assembly (2L)
    m1 = R.meet_1L_closed(L.G0['4'], L.G0['L'], L.MR)
    cmp('MP mu_meet 1L (closed form)', m1, MP[(RC.ckey(case), flab, 'meet_1L')], 1e-7)
    t1 = time.time()
    s2 = R.up2(fm, pat, fit, RC.LTOP0)
    m2 = R.meet_dense(s2)
    cmp("MP mu_meet 2L (referee's DOP853 two-loop run)", m2, MP[(RC.ckey(case), flab, 'meet_2L')], 1e-6)
    s2e = L.run_up_2L(W, R.G2, fm, pat, fit, RC.LTOP0)
    t = math.log(1e15)
    print(f'    referee 2L run vs glw_lib.run_up_2L at 1e15 GeV: max |rel diff| in (g4, gL, gR) '
          f'{np.max(np.abs(s2.sol(t)[:3] / s2e.sol(t)[:3] - 1)):.2e} ({time.time() - t1:.0f} s)', flush=True)
    res = {}
    for v in variants:
        t1 = time.time()
        if v == '1L':
            print(f'  -- 1L: start where g4 = gL on the one-loop rematched run; scalar on it', flush=True)
            Ls, hist = R.fixed_point(fm, pat, flab, su, 1, MP[(RC.ckey(case), flab, 'meet_1L')])
            out = R.final(fm, pat, flab, su, Ls, 1)
            report('1L', out, REC[(RC.ckey(case), flab, '1L')])
        elif v == '2L':
            print(f'  -- 2L as the test: start where g4 = gL on the two-loop rematched run; scalar on the ONE-loop run',
                  flush=True)
            Ls, hist = R.fixed_point(fm, pat, flab, su, 2, MP[(RC.ckey(case), flab, 'meet_2L')])
            res['L2'] = Ls
            out = R.final(fm, pat, flab, su, Ls, 1)
            report('2L (test construction)', out, REC[(RC.ckey(case), flab, '2L')])
        elif v == '2Lc':
            print(f'  -- 2L consistent: the same start; scalar run on the TWO-loop rematched trajectory', flush=True)
            Ls = res.get('L2') or R.fixed_point(fm, pat, flab, su, 2, MP[(RC.ckey(case), flab, 'meet_2L')])[0]
            out = R.final(fm, pat, flab, su, Ls, 2)
            report('2L consistent', out)
            print(f"    max coupling below the start on the two-loop run {out['max_coupling_below_start']:.4f}", flush=True)
            r2 = REC[(RC.ckey(case), flab, '2L')]; r1 = REC[(RC.ckey(case), flab, '1L')]
            print(f"    rho'(2L consistent)/rho'(2L test) = {out['rho_re'] / r2['rho_re']:.5f} "
                  f"(ln {math.log(out['rho_re'] / r2['rho_re']):+.5f}); against the test's 1L rho' "
                  f"{out['rho_re'] / r1['rho_re']:.5f}; |ln rho'| {abs(math.log(out['rho_re'])):.4f} vs ln 1.25 "
                  f"{RC.LN125:.4f}", flush=True)
            res['rho_2Lc'] = out['rho_re']
        elif v == '2Lfull':
            print(f'  -- fully 2L: the first GW point (spectrum, m_R(own)) also on a two-loop run from m_R; '
                  f'start and scalar on the two-loop rematched run', flush=True)
            Ls, hist = R.fixed_point(fm, pat, flab, s2, 2, MP[(RC.ckey(case), flab, 'meet_2L')])
            out = R.final(fm, pat, flab, s2, Ls, 2)
            report('fully 2L', out)
            if res.get('rho_2Lc'):
                print(f"    rho'(fully 2L)/rho'(2L consistent) = {out['rho_re'] / res['rho_2Lc']:.5f}", flush=True)
        print(f'     ({time.time() - t1:.0f} s)', flush=True)


if part == 'D':
    run_case((0.5681, 'D'), 'F:0.5', ['1L', '2L', '2Lc', '2Lfull'])
elif part == 'H':
    run_case((1e-5, 'H'), 'F:0.5', ['1L', '2L', '2Lc'])
elif part == 'S':
    run_case((0.5681, 'S'), 'F:0.8', ['1L', '2L', '2Lc'])
elif part == 'scan':
    case, flab = (0.5681, 'D'), 'F:0.5'
    fm, pat = case
    fit = L.fit_by_label(flab)
    su, info = R.up1(fm, pat, fit, RC.LTOP0)
    for order, key in ((1, 'meet_1L'), (2, 'meet_2L')):
        L0 = MP[(RC.ckey(case), flab, key)]
        facs = (0.5, 0.7, 1.0, 1.4, 2.0, 3.0) if order == 1 else (0.5, 1.0, 3.0)
        rows = []
        print(f'\n=== scan of mu\'_{order}L(Lambda) for {case} {flab}; Lambda_0 = MP start {L0:.6e}', flush=True)
        for f in facs:
            t1 = time.time()
            Lam = f * L0
            m, r = R.mu_prime(fm, pat, flab, su, Lam, order)
            rows.append((Lam, m))
            print(f"  Lambda {Lam:.5e} ({f:.1f} L0): crossing {r['gwp']['crossing']}, M_WR {r['gwp']['MWR']:.4e}, "
                  f"m_R(own) {r['o']['MWR']:.6e} ({r['o']['MWR'] / L.MR:.5f} m_R), g4 {r['o']['g4']:.6f}, "
                  f"gL {r['o']['gL']:.6f} -> mu' {m:.6e} (mu'/Lambda {m / Lam:.4f}) ({time.time() - t1:.0f} s)", flush=True)
        print('  local slopes d ln mu\'/d ln Lambda between neighbouring points:', flush=True)
        for (a, ma), (b, mb) in zip(rows[:-1], rows[1:]):
            print(f'    [{a:.3e}, {b:.3e}]: {math.log(mb / ma) / math.log(b / a):+.4f}', flush=True)
        g = [math.log(m / Lam) for Lam, m in rows]
        print(f"  g = ln mu' - ln Lambda at the scan points: {[round(x, 4) for x in g]}; sign changes: "
              f"{sum(1 for a, b in zip(g[:-1], g[1:]) if a * b < 0)}", flush=True)
print(f'\ndone in {time.time() - T0:.0f} s', flush=True)
