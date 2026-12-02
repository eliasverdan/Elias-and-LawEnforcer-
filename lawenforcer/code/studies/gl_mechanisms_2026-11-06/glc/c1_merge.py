"""Test GL-C, C1 merge (protocol s.2): applies the frozen C1 rule to c1_scan_out/worker*.json and prints the tables.
Usage: python c1_merge.py > c1_merge_run<N>_output.txt ; writes c1_summary.json."""
import sys, math, json, glob
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
import glc_common as G

H = G.assert_frozen()
print('frozen protocol prefix sha256', H)
res = []
for f in sorted(glob.glob(str(G.HERE / 'c1_scan_out' / 'worker*.json'))):
    d = json.load(open(f)); assert d['protocol_sha256'] == H
    res += d['cases']
res.sort(key=lambda c: (c['fmax'], c['pattern']))
print(f'cases: {len(res)} (expected 15)')
allc = [(abs(p['conv_1e4_1e3']), c['fmax'], c['pattern'], p['Lb']) for c in res for p in c['points'] if 'conv_1e4_1e3' in p]
allc2 = [abs(p['conv_1e3_1e2']) for c in res for p in c['points'] if 'conv_1e3_1e2' in p]
allc3 = [abs(p['conv_1e2_30']) for c in res for p in c['points'] if 'conv_1e2_30' in p]
worst = max(allc)
print(f'convergence: {len(allc)} grid points with a crossing at lambda_N = 1e3 and 1e4; max |M(1e4)/M(1e3) - 1| = {worst[0]:.3e} '
      f'(case {worst[1]} {worst[2]}, Lambda_b {worst[3]:.3e}); max |M(1e3)/M(1e2) - 1| = {max(allc2):.3e}; '
      f'max |M(1e2)/M(30) - 1| = {max(allc3):.3e}')
mism = [(c['fmax'], c['pattern'], p['Lb']) for c in res for p in c['points'] if p['10000.0']['crossing'] != p['1000.0']['crossing']]
print(f'grid points where a crossing exists at only one of lambda_N = 1e3, 1e4: {len(mism)} {mism[:5]}')
verdict = 'ASYMPTOTE' if worst[0] < 0.02 else 'NO-ASYMPTOTE'
print('C1 VERDICT (frozen rule s.2):', verdict)
print('\nwindows at the limit (lambda_N = 1e4), GeV:')
print('  case        L_lo^ext     L_lo^M1(=mu*=m_R edge)  M_WR there   L_c          M_WR(L_c)    L_hi         L_hi/L_lo^M1')
for c in res:
    wd = c['window']
    f_ = lambda x: f'{x:.4e}' if x else '   none   '
    ratio = wd['L_hi'] / wd['L_lo_M1'] if wd['L_hi'] and wd['L_lo_M1'] else float('nan')
    print(f"  {c['fmax']:<7g} {c['pattern']}  {f_(wd['L_lo_ext'])}   {f_(wd['L_lo_M1'])}             {f_(wd.get('MWR_at_L_cross'))}  "
          f"{f_(wd['L_c'])}   {f_(wd.get('MWR_at_L_c'))}   {f_(wd['L_hi'])}   {ratio:.3f}")
lo_all = min(c['window']['L_lo_M1'] for c in res if c['window']['L_lo_M1']); hi_all = max(c['window']['L_hi'] for c in res if c['window']['L_hi'])
lo_ext = min(c['window']['L_lo_ext'] for c in res if c['window']['L_lo_ext'])
print(f'union over the 15 cases: M1 window [{lo_all:.4e}, {hi_all:.4e}] GeV; extended lower edge {lo_ext:.4e} GeV')
print('\nLambda_b / M_WR at the limit (method 1) at selected Lambda_b:')
sel = [0, 8, 12, 14, 16, 18, 20, 24, 28, 32]
print('  case        ' + ' '.join(f'{res[0]["points"][k]["Lb"]:9.2e}' for k in sel))
for c in res:
    row = []
    for k in sel:
        p = c['points'][k]
        row.append(f'{p["Lb_over_MWR"]:9.1f}' if 'Lb_over_MWR' in p else '       --')
    print(f"  {c['fmax']:<7g} {c['pattern']}  " + ' '.join(row))
# local log slope d ln M_WR / d ln Lambda_b
sl = []
for c in res:
    pts = [p for p in c['points'] if p['10000.0']['crossing']]
    for a, b in zip(pts[:-1], pts[1:]):
        sl.append(math.log(b['10000.0']['MWR'] / a['10000.0']['MWR']) / math.log(b['Lb'] / a['Lb']))
print(f'local log slope d ln M_WR / d ln Lambda_b at the limit: {min(sl):.4f} .. {max(sl):.4f}')
# K-conditions
inwin = []
for c in res:
    wd = c['window']
    for p in c['points']:
        r = p['10000.0']
        if r['crossing'] and wd['L_lo_M1'] and wd['L_hi'] and wd['L_lo_M1'] <= p['Lb'] <= wd['L_hi']:
            inwin.append((c['fmax'], c['pattern'], p['Lb'], r['B'], r['sph_hess_min'], r['MWR']))
print(f'\nK-conditions at the {len(inwin)} grid points inside the M1 windows: B > 0 at {sum(x[3] > 0 for x in inwin)}; '
      f'no negative spherical Hessian at {sum(x[4] > -1e-9 for x in inwin)}; smallest spherical-Hessian eigenvalue '
      f'{min(x[4] for x in inwin):+.4e}; B in [{min(x[3] for x in inwin):.4e}, {max(x[3] for x in inwin):.4e}]')
cr = [p['10000.0'] for c in res for p in c['points'] if p['10000.0']['crossing']]
print(f'over all {len(cr)} crossing points: B > 0 at {sum(r["B"] > 0 for r in cr)}; smallest spherical-Hessian eigenvalue '
      f'{min(r["sph_hess_min"] for r in cr):+.4e}')
json.dump(dict(protocol_sha256=H, verdict=verdict, max_conv=worst[0], max_conv_1e3_1e2=max(allc2), windows={f'{c["fmax"]}|{c["pattern"]}': c['window'] for c in res},
               inwin=inwin, slope=[min(sl), max(sl)]), open(G.HERE / 'c1_summary.json', 'w'), indent=1, default=float)
