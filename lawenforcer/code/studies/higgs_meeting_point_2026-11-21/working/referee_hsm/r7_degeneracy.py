"""Referee of Test HSM, script 7 (read-only, no engine): how degenerate are the self-consistent solutions?
Per solution of case H (and the GL-HS _sc reference): the spread of the four M4 eigenvalues, the S1 margin, the
up-down gap of the lowest states (from lam_h, wu, wd where recorded), |R_G|, and the composition. Also the matched
change of the two-field part between t0 = 0 and t0* (same branch, model and tan b grid value).
Usage (from this folder): py -3.11 r7_degeneracy.py
"""
import json
import pathlib
import sys

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
WK = HERE.parent


def load(name):
    return [json.loads(l) for l in open(WK / 'out' / f'{name}.jsonl', encoding='utf-8')]


def margin(r):
    e = sorted(r['M4_eig']); lam = r['lam_h']
    return (sorted(e, key=lambda v: abs(v - lam))[1] - lam) if r['S1'] else (e[0] - lam)


tf = {}
for name in ('1e-05H_mpsc_t0', '1e-05H_mpsc_t1'):
    print(f'=== {name}')
    for r in load(name):
        if r['kind'] != 'solution' or not r.get('S4'):
            continue
        e = sorted(r['M4_eig'])
        sc = r['self_consistent']
        cls = 'robust' if (sc and margin(r) >= 1e-4) else ('near-degenerate' if sc else '-')
        print(f"   sig {r['sig']:+d} {r['model']} tbg {str(r['tb_grid']):5s} y {r['y']:.5f} s {r['s']:.5f} SC {int(sc)} "
              f"S1 {int(r['S1'])} S3 {int(r['S3'])} |RG| {abs(r['RG']):.1e} margin {margin(r):+.2e} M4 spread "
              f"{e[-1] - e[0]:.2e} wd0-wu0 {r['wd'][0] - r['wu'][0]:+.2e} |E| {r['Enorm']:.1e} sigma_u {r['sigma_u']:.3f} {cls}")
        if sc:
            tf[(name[-2:], r['sig'], r['model'], r['tb_grid'])] = r['match']['two_field']
print('=== matched change of the two-field part, t0* minus t0 = 0')
for (t, sig, model, tbg), v in sorted(tf.items(), key=lambda kv: (kv[0][1], kv[0][2], str(kv[0][3]))):
    if t == 't0' and ('t1', sig, model, tbg) in tf:
        w = tf[('t1', sig, model, tbg)]
        print(f'   sig {sig:+d} {model} tbg {tbg}: t0 {v:+.4f} t0* {w:+.4f} change {w - v:+.4f}')
    elif t == 't0':
        print(f'   sig {sig:+d} {model} tbg {tbg}: t0 {v:+.4f}; no self-consistent partner at t0*')
