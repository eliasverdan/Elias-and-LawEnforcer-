"""Referee check C3/C4/C7: own reading of the raw grid records (w1/w1_scan_out/*.jsonl, w1/w1_scan_out_tier2/*.jsonl).
Re-applies the frozen identification rule and K1-K4 from the stored per-point data, including the GW part of K4 that
w1_analyze.py does not test, and tabulates (ii)."""
import sys, json, glob, math, pathlib, collections
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
W1DIR = pathlib.Path(__file__).resolve().parents[2] / 'w1'
def load(d):
    R = []
    for f in sorted(glob.glob(str(W1DIR / d / '*.jsonl'))):
        for l in open(f, encoding='utf-8'):
            R.append(json.loads(l))
    return R
R = load('w1_scan_out'); T2 = load('w1_scan_out_tier2')
MR = 4.518e13; BAND = (0.6 * MR, 1.7 * MR)
LBS = [1.0e16, 3.0e16, 1.0e17, 3.0e17, 1.0e18, 2.435e18]; LNS = [0.0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0]
FMAX = [1e-5, 1e-3, 0.03, 0.1, 0.2, 0.3, 0.4, 0.5, 0.5681]; PATS = ['S', 'H', 'D']
keys = [(r['Lb'], r['lambdaN'], r['fmax'], r['pattern']) for r in R]
expect = {(a, b, c, d) for a in LBS for b in LNS for c in FMAX for d in PATS}
print(f'records {len(R)}, unique {len(set(keys))}, expected {len(expect)}, missing {len(expect - set(keys))}, extra {len(set(keys) - expect)}')
print('d3 flags:', collections.Counter(r.get('d3') for r in R))
def isD5(info, tol=1e-5):
    big, small = (info['normR'], info['normL']) if info['normR'] >= info['normL'] else (info['normL'], info['normR'])
    rank = info['rankR'] if info['normR'] >= info['normL'] else info['rankL']
    return small < tol * big and info['normP'] < tol * big and rank == 1 and info['stab'] == 12
# K1
p1 = [isD5(r['P1']['info']) for r in R]; p2 = [isD5(r['P2']['info']) for r in R]
print(f"K1: P1 minimiser D5 (own re-identification) at {sum(p1)}/{len(R)}; stored flag {sum(r['P1']['isD5'] for r in R)}; "
      f"P2 {sum(p2)}/{len(R)} (stored {sum(r['P2']['isD5'] for r in R)})")
cond = collections.Counter(('R' if r['P1']['info']['normR'] >= r['P1']['info']['normL'] else 'L') for r in R)
print('   which Delta condenses in P1:', dict(cond))
worst_small = max(min(r['P1']['info']['normR'], r['P1']['info']['normL']) / max(r['P1']['info']['normR'], r['P1']['info']['normL']) for r in R)
worst_P = max(r['P1']['info']['normP'] / max(r['P1']['info']['normR'], r['P1']['info']['normL']) for r in R)
tk2 = max((r['P1']['info']['takagiR'] if r['P1']['info']['normR'] >= r['P1']['info']['normL'] else r['P1']['info']['takagiL'])[1] /
          (r['P1']['info']['takagiR'] if r['P1']['info']['normR'] >= r['P1']['info']['normL'] else r['P1']['info']['takagiL'])[0] for r in R)
print(f'   margins: max small/big {worst_small:.1e}, max |Phi|/big {worst_P:.1e}, max 2nd/1st Takagi value {tk2:.1e}; stab values',
      dict(collections.Counter(r['P1']['info']['stab'] for r in R)))
# P1 minimum equals V(D5)?
dv = [abs(r['P1']['minV'] - r['VD5_mR']) for r in R]
print(f"   |minV(P1) - V_4(D5_R)| max {max(dv):.1e}; V_4(D5) at m_R: max {max(r['VD5_mR'] for r in R):+.4e}, "
      f"min {min(r['VD5_mR'] for r in R):+.4e}; #V_D5(m_R) >= 0: {sum(r['VD5_mR'] >= 0 for r in R)}")
gap = [r['P1']['info'].get('second_best') for r in R]
# K2
bP1 = sum(1 for r, d in zip(R, p1) if d and r['P1']['minV'] > 0); bP2 = sum(1 for r, d in zip(R, p2) if d and r['P2']['minV'] > 0)
print(f'K2: bounded D5 minimum (min V_4 > 0 on the sphere) in P1 at {bP1}, in P2 at {bP2} points')
gw = [r for r in R if r['GW']]
print(f"GW: records with a zero crossing {len(gw)}/{len(R)}; flatD5first {sum(r['GW']['flatD5first'] for r in gw)}; B > 0 {sum(r['GW']['B'] > 0 for r in gw)}; "
      f"min B {min(r['GW']['B'] for r in gw):.3e}")
idD5 = sum(isD5(r['GW']['minimiser']) for r in gw); flat_by_value = sum((not isD5(r['GW']['minimiser'])) and r['GW']['minV_sphere'] >= -1e-9 for r in gw)
print(f"   flat-first established by: minimiser identified as D5 at {idD5}; only by min V_4(mu*) >= -1e-9 at {flat_by_value}; "
      f"min of minV_sphere {min(r['GW']['minV_sphere'] for r in gw):+.2e}")
# classes where mu* = Lambda_b (Class A)
eq = sum(1 for r in gw if abs(r['GW']['mustar'] / r['Lb'] - 1) < 1e-12)
print(f"   mu* = Lambda_b exactly (V_4 = 0 at Lambda_b, Class A) at {eq} points; lambda_N of those: {sorted(set(r['lambdaN'] for r in gw if abs(r['GW']['mustar'] / r['Lb'] - 1) < 1e-12))}")
# K4
negP1 = [r for r, d in zip(R, p1) if d and r['sphHess_min_D5'] < -1e-9]
negGW = [r for r in gw if r['GW']['flatD5first'] and r['GW']['sphHess_min_D5'] < -1e-9]
print(f"K4: P1 points with D5 selected and a negative spherical Hessian eigenvalue: {len(negP1)}; GW points: {len(negGW)}; "
      f"min P1 Hessian eig {min(r['sphHess_min_D5'] for r in R):+.3e}; min GW Hessian eig {min(r['GW']['sphHess_min_D5'] for r in gw):+.3e}")
if negGW:
    for r in negGW[:10]:
        print('     GW neg:', r['Lb'], r['lambdaN'], r['fmax'], r['pattern'], r['GW']['sphHess_min_D5'], r['GW']['mustar'])
# K3
inb = [r for r in gw if r['GW']['flatD5first'] and r['GW']['B'] > 0 and 'MWR' in r['GW'] and BAND[0] <= r['GW']['MWR'] <= BAND[1]]
print(f'K3: in-band GW points (any lambda_N): {len(inb)}; at natural lambda_N in [0.01, 1]: {sum(0.01 <= r["lambdaN"] <= 1 for r in inb)}')
for r in sorted(inb, key=lambda r: (r['Lb'], r['lambdaN'], r['fmax'], r['pattern'])):
    print(f"    Lb {r['Lb']:.1e} lN {r['lambdaN']} f {r['fmax']} {r['pattern']}: M_WR {r['GW']['MWR']:.4e}, mu* {r['GW']['mustar']:.4e}, "
          f"B {r['GW']['B']:.3e}, flat-first minimiser D5 {isD5(r['GW']['minimiser'])}, GW Hessian min {r['GW']['sphHess_min_D5']:+.3e}")
print('   M_WR at Lb = 1e16, lambda_N = 1 by f_max / pattern:')
for fm in FMAX:
    row = []
    for p in PATS:
        rr = [r for r in R if r['Lb'] == 1e16 and r['lambdaN'] == 1.0 and r['fmax'] == fm and r['pattern'] == p]
        row.append(f"{p} {rr[0]['GW']['MWR']:.4e}" if rr and rr[0]['GW'] and 'MWR' in rr[0]['GW'] else f'{p} -')
    print(f'      f {fm:<7}: ' + ' | '.join(row))
print('   smallest M_WR per Lb over the whole grid:')
for Lb in LBS:
    v = [(r['GW']['MWR'], r['lambdaN'], r['fmax'], r['pattern']) for r in gw if r['Lb'] == Lb and 'MWR' in r['GW']]
    print(f'      Lb {Lb:.3e}: min M_WR {min(v)[0]:.4e} at lambda_N {min(v)[1]}, f {min(v)[2]} {min(v)[3]}; max {max(v)[0]:.3e}')
# tier 2
worst = -1e9; wP = None
for t in T2:
    m = [r for r in R if (r['Lb'], r['lambdaN'], r['fmax'], r['pattern']) == (t['Lb'], t['lambdaN'], t['fmax'], t['pattern'])]
    if len(m) != 1:
        print('   (tier-2 point not yet in the tier-1 grid:', t['Lb'], t['lambdaN'], t['fmax'], ')'); continue
    r = m[0]
    for rd in ('P1', 'P2'):
        d = r[rd]['minV'] - t[rd]['minV']
        if d > worst:
            worst = d; wP = (t['Lb'], t['lambdaN'], t['fmax'], rd)
    if r['GW'] and t['GW']:
        d = r['GW']['minV_sphere'] - t['GW']['minV_sphere']
        if d > worst:
            worst = d; wP = (t['Lb'], t['lambdaN'], t['fmax'], 'GW')
print(f"tier 2: {len(T2)} points; tier-2 starts {set(t['P1']['info']['n_starts'] for t in T2)}; largest (tier1 - tier2) of the minima "
      f"(P1, P2, GW sphere): {worst:+.2e} at {wP}; tier-2 identifications D5: P1 {sum(isD5(t['P1']['info']) for t in T2)}, "
      f"GW {sum(isD5(t['GW']['minimiser']) for t in T2 if t['GW'])}")
print(f"   tier-1 starts: {set(r['P1']['info']['n_starts'] for r in R)}")
# (ii)
up = [0, 2, 4, 6]; dn = [1, 3, 5, 7]
rows = []
for r in R:
    if isD5(r['P2']['info']) and 'Phi_block' in r['P2']:
        Bk = np.array(r['P2']['Phi_block'])
        eu = np.linalg.eigvalsh(Bk[np.ix_(up, up)]); ed = np.linalg.eigvalsh(Bk[np.ix_(dn, dn)])
        rows.append((r['fmax'], r['pattern'], r['Lb'], r['lambdaN'], eu.mean() - ed.mean(), np.abs(Bk[np.ix_(up, dn)]).max(),
                     eu.max() - eu.min(), ed.max() - ed.min(), eu.mean(), ed.mean()))
s = np.array([x[4] for x in rows])
print(f'(ii): {len(rows)} P2-D5 points with a Phi block; split up-down: min {s.min():+.3e} max {s.max():+.3e}; up heavier at {(s > 0).sum()}, '
      f'lighter at {(s < 0).sum()}; max |up-down mixing| {max(x[5] for x in rows):.1e}; max spread within a column '
      f'{max(max(x[6], x[7]) for x in rows):.1e}')
for fm in FMAX:
    v = [x[4] for x in rows if x[0] == fm]
    neg = sum(1 for x in v if x < 0)
    print(f'    f_max {fm:<7}: split median {np.median(v):+.3e}, range [{min(v):+.3e}, {max(v):+.3e}], #negative {neg}')
# light-doublet statement: up portal and down portal both positive?
print(f"    portal(up) range [{min(x[8] for x in rows):+.3e}, {max(x[8] for x in rows):+.3e}], portal(down) range "
      f"[{min(x[9] for x in rows):+.3e}, {max(x[9] for x in rows):+.3e}]")
json.dump(dict(n=len(R), inband=[(r['Lb'], r['lambdaN'], r['fmax'], r['pattern'], r['GW']['MWR']) for r in inb]),
          open(pathlib.Path(__file__).with_name('ref_grid_output.json'), 'w'), indent=1)
