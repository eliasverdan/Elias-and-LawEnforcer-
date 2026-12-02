"""Referee IH: print the label-relevant parts of the check's JSON outputs and of its inputs (read-only).
Usage: py -3.11 ref_ih_dump.py > out_ref/ref_ih_dump_output.txt
"""
import json
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
NOTES = W.parents[1]
LDW = NOTES / 'light_direction_ld_2026-11-23' / 'working'
VCW = NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working'


def load(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


XI = load(W / 'out' / 'ih_xi.json')
SM = load(W / 'out' / 'ih_sm.json')
SC = load(W / 'out' / 'ih_score.json')

print('== ih_xi.json: C1, C2, C5, xi_eff')
c1 = XI['C1']
print(' C1', {k: c1[k] for k in ('K2B', 'm2H2', 'pass_K2B', 'pass_m2', 'PASS')}, 'joint', c1['joint'])
print('   k2b', {k: c1['k2b'][k] for k in ('ms2', 'B', 'K', 'K2B')})
for x, e in XI['x'].items():
    print(f' x={x}: s0 {e["s0"]:.12f} mt2 {e["mt2"]:+.12f} angle_tree {e["angle_tree"]:.6f}')
    print('   k2b', {k: e['k2b'][k] for k in ('ms2', 'B', 'K', 'K2B', 'xi_formula')})
    for nm in ('direct_no_thr', 'direct_thr'):
        d = e[nm]
        print(f'   {nm}: xi_dir {d["xi_dir"]:+.9f} slope {d["slope"]:+.5e} resid {d["fit_resid"]:.1e}; rows',
              [(r['H'], round(r['xi'], 9), r['min_info']['grad']) for r in d['rows']])
    print('   delta_thr', e['delta_thr'], 'C2', {k: e['C2'][k] for k in ('diff', 'tol', 'rel_plane', 'PASS')})
print(' C5', {k: (v if not isinstance(v, dict) else {kk: v[kk] for kk in ('rel_R', 'rel_grad', 'dVR_coef')})
              for k, v in XI['C5'].items()})
for k, v in XI['xi_eff'].items():
    print(' xi_eff', k, {kk: v[kk] for kk in ('x', 'K', 'B', 'K2B', 'xi_tree', 'delta_thr', 'xi_eff', 'lam', 'Mh')})

print('\n== ih_sm.json: cases')
for n, c in SM['cases'].items():
    k1 = c['at_H_K1']; hm = c['at_H_max']
    print(f' {n}: lam_Mt {c["lam_Mt"]:.9f} lam_x {c["lam_x"]:+.9f} Mh {c["Mh"]:.4f} xi_x {c["xi_x"]:+.7f} '
          f'xi_1e10 {c["xi_1e10"]:+.7f} Lambda_I {c["Lambda_I"]:.5e} Lambda_eff {c["Lambda_eff"]:.5e} '
          f'H_max {c["H_max"]:.6e} H_cl {c["H_cl"]:.6e} mono {c["monotonic"]} flags {c["flags"]}')
    print(f'    at H_K1: kind {k1["kind"]} h_min {k1["h_min"]} h_bar {k1["h_bar"]} dV {k1["dV"]} B {k1["B"]}')
    if hm:
        print(f'    at H_max: kind {hm["kind"]} h_min {hm["h_min"]:.6e} h_bar {hm["h_bar"]:.6e} dV {hm["dV"]:.6e} '
              f'B {hm["B"]:.4f}  h_min/H {hm["h_min"] / c["H_max"]:.4f} h_bar/H {hm["h_bar"] / c["H_max"]:.4f}')
    Hs, Bs = c['scan']['H'], c['scan']['B']
    k = [i for i in range(len(Hs)) if isinstance(Bs[i], (int, float)) and Bs[i] < 1e300]
    near = [(f'{Hs[i]:.4e}', (f'{Bs[i]:.4g}' if isinstance(Bs[i], (int, float)) else Bs[i])) for i in range(len(Hs))
            if c['H_max'] and 0.5 * c['H_max'] < Hs[i] < 2 * c['H_max']]
    print('    scan near H_max:', near)
print(' C3', {k: (v if not isinstance(v, dict) else {kk: v[kk] for kk in ('lam_mR', 'lam_Mt', 'Lambda_I', 'rel_Lambda')})
              for k, v in SM['C3'].items()})
print(' C4 max rel', SM['C4']['max_rel_a'], SM['C4']['max_rel_b'], SM['C4']['PASS'])
print(' C6', SM['C6'])
print(' D', SM['D'])

print('\n== inputs: ld_bv_r1.json (x = 0.5, 1, 2), ld_btreat.json rows, ld_dir.json joint points')
bv = load(LDW / 'out' / 'ld_bv_r1.json')
for r in bv['scales']:
    for lp in ('one', 'two'):
        if lp in r:
            o = r[lp]
            print(f' bv x={r["x"]} {lp}: ' + ', '.join(f'{k} {o[k]}' for k in ('K_eff', 'B_eff', 'lam', 'Mh', 's0', 'mt2')
                                                      if k in o))
bt = load(LDW / 'out' / 'ld_btreat.json')
for r in bt['rows']:
    print(' btreat', {k: r[k] for k in r if k in ('x', 'K', 'B', 'lam_b', 'Mh_b', 'lam_a', 'Mh_a')})
ld = load(LDW / 'out' / 'ld_dir.json')
for x in ('0.5', '1', '2'):
    print(' ld_dir joint', x, ld['bv'][x]['joint'] if 'joint' in ld['bv'][x] else list(ld['bv'][x].keys()))
vch = load(VCW / 'out' / 'vc_h.json')
print(' vc_h H4 Lambda_I', vch['H4']['Lambda_I'])
