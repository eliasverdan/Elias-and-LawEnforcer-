"""Test GL-C, C2 summary: applies the frozen C2 rule (protocol s.3.6) to c2_out/*.json.
Usage: python c2_summary.py > c2_summary_run<N>_output.txt ; writes c2_summary.json."""
import sys, math, json, glob
sys.stdout.reconfigure(encoding='utf-8')
import glc_common as G

H = G.assert_frozen()
print('frozen protocol prefix sha256', H)
rows = {}
for f in sorted(glob.glob(str(G.HERE / 'c2_out' / '*.json'))):
    d = json.load(open(f)); assert d['protocol_sha256'] == H
    rows[d['label']] = d
main = [l for l in ('D_c', 'S_c', 'H_c', 'D_hi') if l in rows]
print(f'limit points available: {main} (+ variants {[l for l in rows if l not in main]})')
print('label  case            Lambda_b     M_0          M_b/M_0  M_ac/M_0  (a)/M_0  (c)/M_0  M_abc/M_0  iter-change  u_3     u_d     u_d(W1)  F       F(quad)')
Fs = []
for l, d in rows.items():
    M0 = d['R0']['MWR']
    it = d['Rabc']['iterations']
    ch = (it[-1] / it[-2] - 1) if len(it) > 1 else float('nan')
    rac = d.get('Rac', {}).get('MWR', float('nan')) / M0
    ra = d.get('Ra_only', {}).get('MWR', float('nan')) / M0
    rc = d.get('Rc_only', {}).get('MWR', float('nan')) / M0
    print(f"{l:6s} {str(tuple(d['case'])):15s} {d['Lb']:.4e}  {M0:.4e}  {d['Rb']['MWR'] / M0:.5f}  {rac:.5f}   {ra:.5f}  {rc:.5f}  "
          f"{d['Rabc']['MWR'] / M0:.5f}    {ch:+.2e}    {d['Rabc3']['u3']:.4f}  {d['d']['u_d']:.4f}  {d['d']['u_d_W1range']:.4f}   "
          f"{d['F']:.4f}  {d['F_quadrature']:.4f}")
    if l in main:
        Fs.append((d['F'], l))
if Fs:
    Fmax, lmax = max(Fs)
    verdict = 'CONTROLLED' if Fmax < 1.25 else ('SHIFTED' if Fmax < 2 else 'UNCONTROLLED')
    print(f'max F over the C2 limit points = {Fmax:.4f} (at {lmax}); C2 VERDICT (frozen rule s.3.6): {verdict}')
    for l in main:
        d = rows[l]
        print(f"  {l}: interpolation check {max(d['interp_check']):.1e}; restart check {d['restart_check']}; lambda_N(t_1) {d['lambdaN_at_t1']:.4f}; "
              f"Lambda_b/M_abc {d['Lb'] / d['Rabc']['MWR']:.1f} vs one loop {d['Lb'] / d['R0']['MWR']:.1f}; crossing {d['Rabc']['crossing']}")
    json.dump(dict(protocol_sha256=H, Fmax=Fmax, at=lmax, verdict=verdict, F={l: rows[l]['F'] for l in rows}), open(G.HERE / 'c2_summary.json', 'w'), indent=1)
