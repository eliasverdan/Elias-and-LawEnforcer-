"""Referee (GL-S): re-tabulate GL-S's own E1 / E3 / X1 / VOUT / VNOY records (no recomputation), to check the
report's quoted ranges and the scale dependence of Delta_iv per fit. Reads ../../gls/*.jsonl read-only.
Usage: python ref_records_summary.py > ref_records_summary_output.txt"""
import json, glob, pathlib, collections, sys
sys.stdout.reconfigure(encoding='utf-8')
G = pathlib.Path(__file__).resolve().parents[2] / 'gls'

def load(pat):
    out = []
    for f in sorted(glob.glob(str(G / pat))):
        if 'stopped' in f:
            continue
        for l in open(f, encoding='utf-8'):
            try:
                out.append(json.loads(l))
            except json.JSONDecodeError:
                pass
    return out

def fk(r):
    F = r['fit']; return f"{F['family']}({F['sin2']})"

E1 = load('gls_run_E1.jsonl')
adm = [r for r in E1 if r['admissible']]
print(f'E1 records {len(E1)}, admissible {len(adm)}; inadmissible fits: {sorted(set(fk(r) for r in E1 if not r["admissible"]))}')
print(f"max coupling over admissible up-runs: {max(r['max_coupling_uprun'] for r in adm):.4f}")
print(f"max coupling over inadmissible up-runs: {[round(r['max_coupling_uprun'],3) for r in E1 if not r['admissible']]}")
mw = [r['GW']['MWR'] for r in adm]; mu = [r['GW']['mustar'] for r in adm]; B = [r['GW']['B'] for r in adm]
print(f'M_WR {min(mw):.4e} - {max(mw):.4e}; mu* {min(mu):.4e} - {max(mu):.4e}; B {min(B):.5f} - {max(B):.5f}')
for sc in ('mR', 'mustar', '2mustar', 'v'):
    A = [r['analysis'][sc] for r in adm]
    dii = [a['Delta_ii'] for a in A]; div = [a['Delta_iv'] for a in A]
    print(f"{sc:8s}: Delta_ii [{min(dii):+.4e}, {max(dii):+.4e}] neg {sum(x < 0 for x in dii)}; "
          f"Delta_iv [{min(div):+.4e}, {max(div):+.4e}] pos {sum(x > 0 for x in div)}; "
          f"light [{min(a['lam_light'] for a in A):.4f}, {max(a['lam_light'] for a in A):.4f}] "
          f"col [{min(a['lam_col'] for a in A):.4f}, {max(a['lam_col'] for a in A):.4f}] "
          f"sectors {dict(collections.Counter(a['lam_col_sector'] for a in A))}; sph_nd min {min(a['sph_min_nondoublet'] for a in A):+.4f}")
print('\nDelta_iv by fit and scale (min, max over the ten E1 points):')
byfit = collections.defaultdict(list)
for r in adm:
    byfit[fk(r)].append(r)
for k, rs in byfit.items():
    row = []
    for sc in ('mR', 'mustar', '2mustar', 'v'):
        d = [r['analysis'][sc]['Delta_iv'] for r in rs]
        row.append(f"{sc} [{min(d):+.4f},{max(d):+.4f}]")
    y = rs[0]['fit']['y']; s = rs[0]['fit']['s']
    print(f'  {k:8s} y {y:.4f} s {s:+.4f}: ' + '  '.join(row))
print('\nDelta_ii by fit at mu* and m_R (min, max):')
for k, rs in byfit.items():
    a = [r['analysis']['mustar']['Delta_ii'] for r in rs]; b = [r['analysis']['mR']['Delta_ii'] for r in rs]
    sf = [r['analysis']['mustar']['sigma_frac_dn'] for r in rs]; su = [r['analysis']['mustar']['sigma_frac_up'] for r in rs]
    print(f'  {k:8s}: mu* [{min(a):+.3e},{max(a):+.3e}]  mR [{min(b):+.3e},{max(b):+.3e}]  sigma frac lightest dn '
          f'[{min(sf):.3f},{max(sf):.3f}] up [{min(su):.3f},{max(su):.3f}]')
print('\nE1 detail at the D-pattern points, F(0.5) and F(0.7): (point) mu* v/mu* Delta_iv(mu*, 2mu*, v)')
for r in adm:
    if fk(r) in ('F(0.5)', 'F(0.7)', "F'(0.5)"):
        a = r['analysis']
        print(f"  ({r['fmax']}, {r['pattern']}, lN {r['lambdaN']}) {fk(r):8s} mu* {r['GW']['mustar']:.3e} v/mu* "
              f"{r['GW']['v'] / r['GW']['mustar']:.3f} M_WR {r['GW']['MWR']:.3e} Div {a['mustar']['Delta_iv']:+.5f} "
              f"{a['2mustar']['Delta_iv']:+.5f} {a['v']['Delta_iv']:+.5f} | Dii {a['mustar']['Delta_ii']:+.2e}")

for nm in ('E3', 'X1', 'VOUT', 'VNOY'):
    R = [r for r in (load(f'gls_run_{nm}.jsonl') + (load('gls_run_E3_part*.jsonl') if nm == 'E3' else [])) if r.get('set') == nm]
    A = [r for r in R if r['admissible'] and r.get('analysis') and 'mustar' in r['analysis']]
    if not A:
        continue
    print(f'\n{nm}: records {len(R)}, admissible with mu* {len(A)}')
    dii = [r['analysis']['mustar']['Delta_ii'] for r in A]; div = [r['analysis']['mustar']['Delta_iv'] for r in A]
    print(f'  mu*: Delta_ii [{min(dii):+.3e}, {max(dii):+.3e}] neg {sum(x < 0 for x in dii)}; Delta_iv [{min(div):+.4f}, {max(div):+.4f}] pos {sum(x > 0 for x in div)}')
    mwr = [r['GW'].get('MWR') for r in A if r['GW'].get('MWR')]
    print(f'  M_WR [{min(mwr):.3e}, {max(mwr):.3e}]; in band {sum(bool(r["GW"].get("MWR_in_band")) for r in A)}')
    if nm == 'E3':
        for r in A:
            a = r['analysis']['mustar']
            if a['Delta_ii'] < 0 or a['Delta_iv'] > 0:
                print(f"   E3 exception: Lb {r['Lb']:.3e} lN {r['lambdaN']} ({r['fmax']},{r['pattern']}) {fk(r)}: Dii {a['Delta_ii']:+.3e} Div {a['Delta_iv']:+.3e}")
    if nm == 'X1':
        inb = [r for r in A if r['GW'].get('MWR_in_band')]
        print('  X1 in-band points (Lb, lN, f pattern, fit, M_WR, Div mu*, Div v):')
        for r in inb:
            a = r['analysis']
            print(f"   {r['Lb']:.2e} {r['lambdaN']} ({r['fmax']},{r['pattern']}) {fk(r):8s} {r['GW']['MWR']:.3e} {a['mustar']['Delta_iv']:+.4f} {a['v']['Delta_iv']:+.4f}")
E2 = [r for r in load('gls_run_E2.jsonl') if r.get('set') == 'E2curve']
print('\nE2 curves (lambda_N: M_WR):')
for r in E2:
    c = r['curve']
    print(f"  ({r['fmax']},{r['pattern']}): first {c[0][0]:.3g}:{c[0][1]:.3e}  lN=1 nearest {min(c, key=lambda x: abs(x[0]-1))}  last {c[-1][0]:.3g}:{c[-1][1]:.3e}; entry {r['band_entry']}")
