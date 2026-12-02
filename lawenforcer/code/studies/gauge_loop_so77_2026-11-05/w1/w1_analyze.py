"""Aggregate the W1 scan and apply the frozen decision rules (W1_PROTOCOL.txt s.3-4)."""
import sys, json, glob, math, collections
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
def load(d):
    R = []
    for f in sorted(glob.glob(f'{d}/*.jsonl')):
        for l in open(f, encoding='utf-8'):
            R.append(json.loads(l))
    return R
R = load('w1_scan_out'); T2 = load('w1_scan_out_tier2')
print(f'grid points: {len(R)} (expected 1296); tier-2 points: {len(T2)} (expected 24)')
BAND = (0.6 * 4.518e13, 1.7 * 4.518e13)
out = {}
# --- K1: P1 minimiser D5 somewhere (f_max <= 0.5681, all classes) ---
d5_P1 = [r for r in R if r['P1']['isD5']]; d5_P2 = [r for r in R if r['P2']['isD5']]
out['n_P1_D5'] = len(d5_P1); out['n_P2_D5'] = len(d5_P2)
print(f'K1: P1 minimiser is D5 at {len(d5_P1)}/{len(R)} points; P2 at {len(d5_P2)}/{len(R)}')
nonD5 = [r for r in R if not r['P1']['isD5']]
if nonD5:
    print('   P1 non-D5 points (first 15):')
    for r in nonD5[:15]:
        i = r['P1']['info']
        print(f"    f {r['fmax']:.0e}{r['pattern']} lN {r['lambdaN']} Lb {r['Lb']:.1e}: minV {r['P1']['minV']:+.5f} "
              f"(R {i['normR']:.3f} L {i['normL']:.3f} P {i['normP']:.3f} stab {i['stab']} rk {i['rankR']}/{i['rankL']}); VD5 {r['VD5_mR']:+.5f}")
# --- K2 per reading ---
bP1 = [r for r in d5_P1 if r['P1']['minV'] > 0]; bP2 = [r for r in d5_P2 if r['P2']['minV'] > 0]
gw_ok = [r for r in R if r['GW'] and r['GW']['flatD5first'] and r['GW']['B'] > 0]
print(f'K2: bounded D5 minimum in P1 at {len(bP1)} points, in P2 at {len(bP2)}; GW with D5 flat first and B > 0 at {len(gw_ok)}')
out['K2'] = dict(P1_bounded=len(bP1), P2_bounded=len(bP2), GW_ok=len(gw_ok))
# --- K3: natural lambda_N in [0.01, 1] with M_WR in band ---
inband = [r for r in gw_ok if 'MWR' in r['GW'] and BAND[0] <= r['GW']['MWR'] <= BAND[1] and 0.01 <= r['lambdaN'] <= 1.0]
print(f'K3: grid points with D5 GW vacuum and M_WR in band at natural lambda_N: {len(inband)}')
# M_WR range per (Lb, lambdaN), all f
tab = collections.defaultdict(list)
for r in gw_ok:
    if 'MWR' in r['GW']:
        tab[(r['Lb'], r['lambdaN'])].append((r['GW']['MWR'], r['GW']['mustar']))
print('   M_WR (GeV) [min, max over f patterns] and mu* by (Lambda_b, lambda_N):')
for Lb in sorted(set(k[0] for k in tab)):
    row = []
    for lN in sorted(set(k[1] for k in tab)):
        v = tab.get((Lb, lN))
        if v:
            m = [x[0] for x in v]; mu = [x[1] for x in v]
            row.append(f'{lN}: {min(m):.2e}-{max(m):.2e} (mu* {min(mu):.1e})')
    print(f'    Lb {Lb:.2e}: ' + ' | '.join(row))
# --- K4: spherical Hessian at D5 where D5 is selected ---
neg = [r for r in d5_P1 if r['sphHess_min_D5'] < -1e-9]
print(f'K4: points where D5 is the P1 minimiser but the spherical Hessian has a negative eigenvalue: {len(neg)}')
nLc = sum(1 for r in d5_P1 if r['P1']['info']['normL'] > r['P1']['info']['normR'])
print(f'   the P1 minimiser condenses Delta_R at {len(d5_P1) - nLc} points and its parity image Delta_L at {nLc}; '
      f'smallest P1 spherical-Hessian eigenvalue at D5 {min(r["sphHess_min_D5"] for r in d5_P1):+.4f}')
# --- K4 at the GW flat direction (added 6 Nov after the referee read, S3/S4). Class A is degenerate: V_4 vanishes
# identically at mu* = Lambda_b, so the flat-first and Hessian tests are vacuous there. ---
gwB = [r for r in R if r['lambdaN'] > 0 and r['GW']]; gwA = [r for r in R if r['lambdaN'] == 0 and r['GW']]
negGW = [r for r in gwB if r['GW']['sphHess_min_D5'] < -1e-9]
print(f'K4 (GW flat direction, Class B): {len(negGW)} points with a negative spherical Hessian at D5 at mu*; '
      f'smallest eigenvalue {min(r["GW"]["sphHess_min_D5"] for r in gwB):+.3e}')
print('   smallest by lambda_N: ' + ' | '.join(
    f'{lN}: {min(r["GW"]["sphHess_min_D5"] for r in gwB if r["lambdaN"] == lN):+.4f}' for lN in sorted(set(r['lambdaN'] for r in gwB))))
okB = [r for r in gwB if r['GW']['flatD5first'] and r['GW']['B'] > 0]
print(f'   GW with D5 flat first and B > 0 at {len(okB)}/{len(gwB)} Class B points (non-vacuous); Class A: {len(gwA)} '
      f'degenerate points (direction not decided at tree level); B > 0 at {sum(r["GW"]["B"] > 0 for r in R if r["GW"])}/{len(R)}')
out['K4_GW'] = dict(n_neg=len(negGW), min_eig=min(r['GW']['sphHess_min_D5'] for r in gwB)); out['GW_ok_classB'] = len(okB)
ib = [r for r in okB if 'MWR' in r['GW'] and BAND[0] <= r['GW']['MWR'] <= BAND[1] and 0.01 <= r['lambdaN'] <= 1.0]
for r in ib:
    print(f"   in band: Lb {r['Lb']:.1e} lambda_N {r['lambdaN']} f {r['fmax']} {r['pattern']}: M_WR {r['GW']['MWR']:.4e}, "
          f"B {r['GW']['B']:.4f}, GW spherical Hessian min {r['GW']['sphHess_min_D5']:+.4f}")
# --- VD5 at m_R and its sign by class ---
print('   V_4(D5) at m_R by (Lb, lambda_N), median over f:')
for Lb in sorted(set(r['Lb'] for r in R)):
    row = []
    for lN in sorted(set(r['lambdaN'] for r in R)):
        v = [r['VD5_mR'] for r in R if r['Lb'] == Lb and r['lambdaN'] == lN]
        if v: row.append(f'{lN}: {np.median(v):+.4f}')
    print(f'    Lb {Lb:.2e}: ' + ' | '.join(row))
# --- (ii): Phi portal at the P2 D5 vacuum: column a = 0 (up-type) vs a = 1 (down-type) ---
up = [0, 2, 4, 6]; dn = [1, 3, 5, 7]
spl = []
for r in d5_P2:
    if 'Phi_block' in r['P2']:
        B = np.array(r['P2']['Phi_block'])
        # the vacuum may be D5_L (parity image); the block was computed at D5_R; record which
        ku = np.mean(np.linalg.eigvalsh(B[np.ix_(up, up)])); kd = np.mean(np.linalg.eigvalsh(B[np.ix_(dn, dn)]))
        offn = np.abs(B[np.ix_(up, dn)]).max()
        spl.append((r['fmax'], r['pattern'], r['Lb'], r['lambdaN'], ku, kd, offn))
if spl:
    s = np.array([x[4] - x[5] for x in spl])
    print(f'(ii): portal(up) - portal(down) at D5_R: min {s.min():+.3e}, max {s.max():+.3e}, median {np.median(s):+.3e} '
          f'over {len(s)} points; up lighter (negative) at {int((s < 0).sum())}, heavier at {int((s > 0).sum())}; max |up-down mixing| {max(x[6] for x in spl):.1e}')
    for fm in sorted(set(x[0] for x in spl)):
        v = [x[4] - x[5] for x in spl if x[0] == fm]
        print(f'    f_max {fm:.0e}: median split {np.median(v):+.3e}, range [{min(v):+.3e}, {max(v):+.3e}]')
# --- tier 2 vs tier 1 ---
if T2:
    worst = 0
    for t in T2:
        match = [r for r in R if r['Lb'] == t['Lb'] and r['lambdaN'] == t['lambdaN'] and r['fmax'] == t['fmax'] and r['pattern'] == t['pattern']]
        for r in match:
            for rd in ('P1', 'P2'):
                worst = max(worst, r[rd]['minV'] - t[rd]['minV'])
    print(f'tier 2: largest amount by which tier 2 found a lower minimum than tier 1: {worst:.2e}')
    out['tier2_worst'] = worst
json.dump(out, open('w1_analysis.json', 'w'), indent=1)
