"""Test GL-W, W-A merge (decisive rules A1, A2 of protocol s.3): reads glw_scan_out/worker*.json, applies the frozen
rules, prints the tables and writes glw_windows.json (the windows and window points used by glw_points.py and
glw_thresholds.py). Usage: python glw_merge.py > glw_merge_run<N>_output.txt"""
import sys, math, json, glob
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import glw_lib as L

H = L.assert_frozen(L.FROZEN)
print('frozen protocol prefix sha256', H)
combos = []
for f in sorted(glob.glob(str(L.HERE / 'glw_scan_out' / 'worker*.json'))):
    d = json.load(open(f))
    assert d['protocol_sha256'] == H
    combos += d['combos']
print(f'{len(combos)} combos read (expected 36)')
R3 = [[0.5681, 'D'], [0.5681, 'S'], [1e-5, 'H']]

# ---------------- A1 ----------------
c43 = []; c32 = []; c21 = []; nadm = 0
for c in combos:
    for p in c['points']:
        if not p['admissible']:
            continue
        nadm += 1
        if 'conv_1e4_1e3' in p: c43.append((abs(p['conv_1e4_1e3']), c['case'], c['fit'], p['Lb']))
        if 'conv_1e3_1e2' in p: c32.append(abs(p['conv_1e3_1e2']))
        if 'conv_1e2_30' in p: c21.append(abs(p['conv_1e2_30']))
m43 = max(c43, key=lambda x: x[0]) if c43 else None
A1 = 'ASYMPTOTE' if (c43 and m43[0] < 0.02) else 'NO-ASYMPTOTE'
print('=' * 110)
print(f'A1: admissible grid points {nadm}; points with crossings at lambda_N = 1e3 and 1e4: {len(c43)}; '
      f'max |M(1e4)/M(1e3) - 1| = {m43[0]:.3e} at {m43[1]} {m43[2]} Lambda_b {m43[3]:.3e}; '
      f'max |M(1e3)/M(1e2) - 1| = {max(c32):.3e}; max |M(1e2)/M(30) - 1| = {max(c21):.3e}')
print(f'A1 VERDICT (frozen rule s.3): {A1}')
inadm = [(c['case'], c['fit'], math.exp(c['uprun']['t_ok'])) for c in combos if c['uprun']['blew']]
print(f'up-runs that reach sqrt(4 pi) below 3e16 GeV: {inadm}')

# ---------------- windows ----------------
print('=' * 110)
print('Windows at the limit (lambda_N = 1e4). Columns: case, fit | M1 window [L_lo^M1, L_hi] (factor) | L_lo^ext | L_cross '
      '| M_WR at L_cross / m_R | at LO, L_c, HI: M_WR/m_R, Lambda_b/M_WR | B, sph min at L_c')
rows = []; A2pts = []
for c in sorted(combos, key=lambda c: (c['fit'], c['case'][0], c['case'][1])):
    w = c['window']
    f_ = lambda x: '   None   ' if x is None else f'{x:.4e}'
    line = f"({c['case'][0]:<6g}, {c['case'][1]}) {c['fit']:6s} | [{f_(w.get('L_lo_M1'))}, {f_(w.get('L_hi'))}]"
    if w.get('L_c'):
        line += f" (x{w['L_hi'] / w['L_lo_M1']:.3f})"
        pts = {k: w['pt_' + k] for k in ('LO', 'Lc', 'HI')}
        line += (f" | ext {f_(w.get('L_lo_ext'))} | cross {f_(w.get('L_cross'))} | M_WR(cross)/m_R "
                 f"{(w.get('MWR_at_L_cross') or float('nan')) / L.MR:.3f} | " +
                 ', '.join(f"{k} {pts[k]['MWR'] / L.MR:.3f}/{pts[k]['Lb'] / pts[k]['MWR']:.2f}" for k in ('LO', 'Lc', 'HI')) +
                 f" | B {pts['Lc']['B']:.5f} sph {pts['Lc'].get('sph_min', float('nan')):+.4f}")
        ok = pts['Lc']['crossing'] and pts['Lc']['B'] > 0 and pts['Lc'].get('sph_min', -1) >= -1e-9
        A2pts.append(ok)
    else:
        line += f" | ext {f_(w.get('L_lo_ext'))} | cross {f_(w.get('L_cross'))} | no M1 window"
    print(line)
    # grid points inside the M1 window
    inside = []
    if w.get('L_c'):
        for p in c['points']:
            if p['admissible'] and w['L_lo_M1'] <= p['Lb'] <= w['L_hi']:
                q = p['10000.0']
                if q['crossing']:
                    inside.append(dict(Lb=p['Lb'], MWR=q['MWR'], ratio=q['Lb_over_MWR'], B=q['B'], sph=q.get('sph_min')))
    slope = None
    cr = [(p['Lb'], p['10000.0']['MWR']) for p in c['points'] if p['admissible'] and p['10000.0']['crossing']]
    if len(cr) >= 2:
        x = np.log([a for a, _ in cr]); y = np.log([b for _, b in cr])
        slope = [float(s) for s in np.diff(y) / np.diff(x)]
    rows.append(dict(case=c['case'], fit=c['fit'], window=w, inside=inside, slopes=slope,
                     in_R3=c['case'] in R3, fitvals=c['fitvals']))
A2 = 'WINDOW-EXISTS' if any(A2pts) else 'NO-WINDOW'
print('=' * 110)
print(f'A2: combos with a non-empty M1 window: {len(A2pts)} of {len(combos)}; with crossing, B > 0 and no tachyon at L_c: '
      f'{sum(A2pts)}')
print(f'A2 VERDICT (frozen rule s.3): {A2}')

# ---------------- summaries ----------------
W_ = [r for r in rows if r['window'].get('L_c')]
if W_:
    lo = min(r['window']['L_lo_M1'] for r in W_); hi = max(r['window']['L_hi'] for r in W_)
    elo = min(r['window']['L_lo_ext'] for r in W_ if r['window'].get('L_lo_ext'))
    rat = [r['window']['pt_' + k]['Lb'] / r['window']['pt_' + k]['MWR'] for r in W_ for k in ('LO', 'Lc', 'HI')]
    ratc = [r['window']['pt_Lc']['Lb'] / r['window']['pt_Lc']['MWR'] for r in W_]
    rin = [q['ratio'] for r in W_ for q in r['inside']]
    Bs = [r['window']['pt_' + k]['B'] for r in W_ for k in ('LO', 'Lc', 'HI')]
    sph = [r['window']['pt_' + k].get('sph_min') for r in W_ for k in ('LO', 'Lc', 'HI')]
    sl = [s for r in W_ if r['slopes'] for s in r['slopes']]
    print(f'Union of M1 windows: [{lo:.4e}, {hi:.4e}] GeV; lowest extended edge {elo:.4e} GeV')
    print(f'Lambda_b/M_WR at the window points: {min(rat):.2f}-{max(rat):.2f} (at L_c: {min(ratc):.2f}-{max(ratc):.2f}); '
          f'at grid points inside the windows: {(min(rin) if rin else float("nan")):.2f}-{(max(rin) if rin else float("nan")):.2f}')
    print(f'B at the window points: {min(Bs):.5f}-{max(Bs):.5f}; spherical-Hessian min {min(sph):+.4f}-{max(sph):+.4f}; '
          f'local log slopes d ln M_WR/d ln Lambda_b over crossing grid points: {min(sl):.3f}-{max(sl):.3f}')
    for fl in ('F:0.5', 'F:0.7', 'F:0.8', "F':0.5"):
        ws = [r for r in W_ if r['fit'] == fl]
        if ws:
            print(f"  {fl}: M1 windows from [{min(r['window']['L_lo_M1'] for r in ws):.4e}, ...] to [..., "
                  f"{max(r['window']['L_hi'] for r in ws):.4e}]; L_c {min(r['window']['L_c'] for r in ws):.4e}-"
                  f"{max(r['window']['L_c'] for r in ws):.4e}; ratio at L_c "
                  f"{min(r['window']['pt_Lc']['Lb'] / r['window']['pt_Lc']['MWR'] for r in ws):.2f}-"
                  f"{max(r['window']['pt_Lc']['Lb'] / r['window']['pt_Lc']['MWR'] for r in ws):.2f}")
json.dump(L.jclean(dict(protocol_sha256=H, A1=A1, A1_max=m43, A1_max_32=max(c32), A1_max_21=max(c21), A2=A2, rows=rows)),
          open(L.HERE / 'glw_windows.json', 'w'), indent=1)
print('written glw_windows.json')
