"""Referee check of Test MP-SC's alpha_s reading, with the referee's own fixed-point loop (ref_common.py).
For one R3 case with fit F:0.5, at alpha_s = 0.1180 and 0.1240 (other SM inputs unchanged; the SM side from
glc_thresholds.sm_solution, as the test): rho' at the fixed point for
  '2L test'  : start on the two-loop rematched trajectory, scalar sector on the one-loop one (the test's construction);
  '2L cons.' : the same start, scalar sector on the two-loop rematched trajectory;
  '1L'       : start and scalar sector on the one-loop rematched trajectory;
alpha_s^SC from linear interpolation of ln rho' between the two alpha_s values. For case H also the sensitivity of
ln rho' to M_W +- sigma and M_t + sigma (inputs the alpha_s reading holds fixed).
Usage: py -3.11 ref_alphas.py H|D|S > ref_alphas_<case>_output.txt"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_common as RC
import numpy as np
L = RC.L
GT = L.GT
INP = GT.E.INPUTS

T0 = time.time()
R = RC.Ref(); W = R.W
print(f'engine built in {R.build_s:.0f} s; SM inputs {INP}', flush=True)
MP = RC.read_mp(RC.NOTES / 'meeting_point_run_2026-11-16' / 'working' / 'mp_points.jsonl')
which = sys.argv[1]
case = {'H': (1e-5, 'H'), 'D': (0.5681, 'D'), 'S': (0.5681, 'S')}[which]
flab = 'F:0.5'
fm, pat = case
fit = L.fit_by_label(flab)
su, info = R.up1(fm, pat, fit, RC.LTOP0)
quiet = lambda s: None

res = {}


def run(label, inputs, variants=('2L test', '2L cons.', '1L')):
    sm = GT.sm_solution(inputs) if inputs else R.sm0
    out = {}
    t1 = time.time()
    if '2L test' in variants or '2L cons.' in variants:
        L2, h2 = R.fixed_point(fm, pat, flab, su, 2, MP[(RC.ckey(case), flab, 'meet_2L')], sm=sm, log=quiet)
        for v, so in (('2L test', 1), ('2L cons.', 2)):
            if v in variants:
                f = R.final(fm, pat, flab, su, L2, so, sm=sm, need_u=False, second=True)
                out[v] = f
                print(f"  {label:22s} {v:9s}: Lambda* {L2:.6e} [{len(h2)} steps]; m_R(own) {f['mR_own']:.6e}; M_WR' "
                      f"{f['MWR_re']:.6e}; rho' {f['rho_re']:.5f} (ln {math.log(f['rho_re']):+.5f}); second-iteration "
                      f"m_R(own) change {f['iter_change']:+.2e}", flush=True)
    if '1L' in variants:
        L1, h1 = R.fixed_point(fm, pat, flab, su, 1, MP[(RC.ckey(case), flab, 'meet_1L')], sm=sm, log=quiet)
        f = R.final(fm, pat, flab, su, L1, 1, sm=sm, need_u=False, second=True)
        out['1L'] = f
        print(f"  {label:22s} {'1L':9s}: Lambda* {L1:.6e} [{len(h1)} steps]; m_R(own) {f['mR_own']:.6e}; M_WR' "
              f"{f['MWR_re']:.6e}; rho' {f['rho_re']:.5f} (ln {math.log(f['rho_re']):+.5f}); second-iteration "
              f"m_R(own) change {f['iter_change']:+.2e}", flush=True)
    print(f'     ({time.time() - t1:.0f} s)', flush=True)
    res[label] = out
    return out


print(f'\n=== {case} {flab}', flush=True)
c0 = run('alpha_s 0.1180', {})
c1 = run('alpha_s 0.1240', {'alphas': 0.1240})
print('\nalpha_s^SC (linear interpolation of ln rho\' between 0.1180 and 0.1240):', flush=True)
slopes = {}
for v in ('2L test', '2L cons.', '1L'):
    f0 = math.log(c0[v]['rho_re']); f1 = math.log(c1[v]['rho_re'])
    sl = (f1 - f0) / 0.006
    a_sc = 0.118 - f0 / sl
    slopes[v] = sl
    w = RC.LN125 / sl
    print(f"  {v:9s}: ln rho' {f0:+.5f} -> {f1:+.5f}; mean slope {sl:.2f}; alpha_s^SC ~ {a_sc:.5f}; exp. pull "
          f"{(a_sc - 0.118) / 0.0009:.2f}; ln 1.25 width {w:.5f} -> {(a_sc - 0.118) / w:.2f} widths", flush=True)

if which == 'H':
    print('\nInputs held fixed by the alpha_s reading (alpha_s = 0.1180):', flush=True)
    for lab, inp, vs in ((f"M_W + {INP['sMW']}", {'MW': INP['MW'] + INP['sMW']}, ('2L cons.', '1L')),
                         (f"M_W - {INP['sMW']}", {'MW': INP['MW'] - INP['sMW']}, ('2L cons.', '1L')),
                         (f"M_t + {INP['sMt']}", {'Mt': INP['Mt'] + INP['sMt']}, ('1L',))):
        o = run(lab, inp, vs)
        for v in vs:
            d = math.log(o[v]['rho_re']) - math.log(c0[v]['rho_re'])
            dm = o[v]['mR_own'] / c0[v]['mR_own'] - 1
            print(f"    {lab:14s} {v:9s}: d ln rho' {d:+.5f}; d m_R(own)/m_R(own) {dm:+.4f}; alpha_s equivalent "
                  f"{d / slopes[v]:+.5f}", flush=True)
print(f'\ndone in {time.time() - T0:.0f} s', flush=True)
