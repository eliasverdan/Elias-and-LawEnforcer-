"""GL-S aggregation: apply the frozen decision rules (working/GLS_PROTOCOL.txt s.5-6) to gls_run_E1.jsonl and
gls_flat_E1*.jsonl, and summarise the reported sets (E2, E3) and variants (VOUT, VNOY, VLL) where present.
Usage: python gls_analyze.py  -> gls_analysis.json (and printed log gls_analyze_run<N>_output.txt)"""
import sys, json, glob, math, hashlib, pathlib, collections
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'working' / 'GLS_PROTOCOL.txt'
FROZEN = '0ae8e0c8f0176f2e9e22ad7e67ade6c6d54ea494deb883e41def9aa843d82684'
_b = PROTO.read_bytes(); _mk = b'----- marker: everything above this line is frozen -----'
assert hashlib.sha256(_b[:_b.index(_mk) + len(_mk)]).hexdigest() == FROZEN, 'protocol prefix changed'
FLOOR = 1e-9; NEAR = 1e-4

def load(pattern):
    R = []
    for f in sorted(glob.glob(str(HERE / pattern))):
        if 'stopped' in f:
            continue
        for l in open(f, encoding='utf-8'):
            try:
                R.append(json.loads(l))
            except json.JSONDecodeError:
                pass                      # a line cut by a stopped process is not a record
    return R

def fkey(F):
    return (F['family'], F['sin2'])

def pkey(r):
    return (r['fmax'], r['pattern'], round(r['lambdaN'], 10))

E1 = load('gls_run_E1.jsonl')
def _safe(lines):
    for l in lines:
        try:
            yield json.loads(l)
        except json.JSONDecodeError:
            pass                                              # a line cut by a stopped process
FL = [r for f in sorted(HERE.glob('gls_flat_E1*.jsonl')) if 'stopped' not in f.name
      for r in _safe(open(f, encoding='utf-8'))]                                         # not the *_stopped_* files
flat = {(pkey(r), fkey(r['fit'])): r for r in FL}
out = dict(n_E1_records=len(E1), n_flat_records=len(FL))
print(f'E1 records {len(E1)} (expected 100), flat-first records {len(FL)} (expected 100)')

points = collections.OrderedDict()
for r in E1:
    points.setdefault(pkey(r), []).append(r)
rows = []
symmax = dict(hol=0.0, off=0.0, psd=0.0, par=0.0, dcomp=0.0)
for pk, recs in points.items():
    for r in recs:
        row = dict(point=pk, fit=fkey(r['fit']), admissible=r['admissible'])
        if not r['admissible']:
            row.update(UP=False, ABOVE=False, reason='inadmissible'); rows.append(row); continue
        gw = r['GW']; vac = bool(gw and gw.get('vacuum'))
        a = r['analysis']['mustar'] if (gw and 'mustar' in r['analysis']) else r['analysis']['mR']
        aR = r['analysis']['mR']
        row.update(GW_vacuum=vac, mustar=(gw or {}).get('mustar'), MWR=(gw or {}).get('MWR'), MWR_in_band=(gw or {}).get('MWR_in_band'),
                   Delta_ii=a['Delta_ii'], Delta_iv=a['Delta_iv'], Delta_iv_up=a['Delta_iv_up'], lam_up=a['lam_up'],
                   lam_dn=a['lam_dn'], lam_col=a['lam_col'], col_sector=a['lam_col_sector'], coloured=a['coloured_min'],
                   sfrac_up=a['sigma_frac_up'], sfrac_dn=a['sigma_frac_dn'], sph_min=a['sph_min'],
                   sph_min_nd=a['sph_min_nondoublet'], up_second=a['up_second'], dn_second=a['dn_second'],
                   Delta_ii_mR=aR['Delta_ii'], Delta_iv_mR=aR['Delta_iv'])
        for nm, an in r['analysis'].items():
            sc = max(an['block_scale'], 1e-300)
            symmax['hol'] = max(symmax['hol'], an['hol_max'] / sc); symmax['off'] = max(symmax['off'], an['off_sector_max'] / sc)
            symmax['psd'] = max(symmax['psd'], an['PS_Delta_coupling'] / sc); symmax['par'] = max(symmax['par'], an['parity_rel'])
            symmax['dcomp'] = max(symmax['dcomp'], an['doublet_complement_coupling'] / sc)
        # robustness across scales
        scs = [s for s in ('mR', 'mustar', 'v', '2mustar') if s in r['analysis']]
        row['ii_signs'] = {s: int(np.sign(r['analysis'][s]['Delta_ii'])) for s in scs}
        row['iv_signs'] = {s: int(np.sign(r['analysis'][s]['Delta_iv'])) for s in scs}
        row['ii_robust'] = len(set(row['ii_signs'].values())) == 1 and len(scs) == 4
        row['iv_robust'] = len(set(row['iv_signs'].values())) == 1 and len(scs) == 4
        row['UP'] = a['Delta_ii'] < -FLOOR
        fr = flat.get((pk, fkey(r['fit'])))
        ff = bool(fr and fr.get('flat', {}).get('flat_first'))
        row['flat_first'] = ff if fr else None
        if fr and 'flat' in fr:
            row['flat_detail'] = {k: fr['flat'][k] for k in ('minV_recomputed', 'D5_up_to_doublets', 'coloured_sigma_norm', 'sigma_singlet_norm')}
        row['ABOVE'] = bool(vac and a['Delta_iv'] > FLOOR and a['sph_min_nondoublet'] >= -FLOOR and ff)
        row['near_degenerate_ii'] = abs(a['Delta_ii']) < NEAR; row['near_degenerate_iv'] = abs(a['Delta_iv']) < NEAR
        rows.append(row)
out['rows'] = rows; out['symmetry_max'] = symmax

def verdict(flag):
    per_point = collections.OrderedDict()
    for row in rows:
        per_point.setdefault(row['point'], []).append(row)
    all_pts_have_adm = all(any(x['admissible'] for x in v) for v in per_point.values())
    every = all_pts_have_adm and all(all(x[flag] for x in v if x['admissible']) for v in per_point.values())
    none = not any(x[flag] for x in rows)
    return ('FLIPPED' if every else 'UNCHANGED' if none else 'MIXED'), per_point
v_ii, pp = verdict('UP'); v_iv, _ = verdict('ABOVE')
r5 = 'COUNT-FALLS' if 'FLIPPED' in (v_ii, v_iv) else 'NO-CHANGE'
out['verdicts'] = dict(ii=v_ii, iv=v_iv, R5=r5)
print(f'symmetry checks (max over E1 records and scales, relative): holomorphic {symmax["hol"]:.1e}, off-sector {symmax["off"]:.1e}, '
      f'Phi/Sigma-Delta {symmax["psd"]:.1e}, doublet-complement {symmax["dcomp"]:.1e}, parity {symmax["par"]:.1e}')
adm = [x for x in rows if x['admissible']]
print(f'admissible (point, fit) pairs: {len(adm)} of {len(rows)}; inadmissible fits: '
      f'{sorted(set(x["fit"] for x in rows if not x["admissible"]))}')
print(f'GW vacuum at {sum(x.get("GW_vacuum", False) for x in adm)} of {len(adm)}; M_WR in band at {sum(bool(x.get("MWR_in_band")) for x in adm)}')
print('\nPer E1 point (admissible fits): M_WR range | Delta_ii range | Delta_iv range (sector of the lightest coloured) | '
      'flat first | UP count | ABOVE count')
for pk, v in pp.items():
    va = [x for x in v if x['admissible']]
    if not va:
        print(f'  {pk}: no admissible fit'); continue
    mw = [x['MWR'] for x in va if x.get('MWR')]
    sects = collections.Counter(x['col_sector'] for x in va)
    print(f"  f {pk[0]} {pk[1]} lN {pk[2]:.4f}: M_WR {min(mw) if mw else float('nan'):.3e}-{max(mw) if mw else float('nan'):.3e} | "
          f"Dii [{min(x['Delta_ii'] for x in va):+.3e}, {max(x['Delta_ii'] for x in va):+.3e}] | "
          f"Div [{min(x['Delta_iv'] for x in va):+.3e}, {max(x['Delta_iv'] for x in va):+.3e}] {dict(sects)} | "
          f"flat {sum(bool(x['flat_first']) for x in va)}/{len(va)} | UP {sum(x['UP'] for x in va)} | ABOVE {sum(x['ABOVE'] for x in va)}")
print('\nE1 detail (fit: lam_up, lam_dn, lam_col, Sigma fraction of the lightest up/down state, sph min outside doublets):')
for x in adm:
    print(f"  {x['point']} {x['fit']}: up {x['lam_up']:+.5f} dn {x['lam_dn']:+.5f} col {x['lam_col']:+.5f} ({x['col_sector']}) "
          f"sfrac up/dn {x['sfrac_up']:.3f}/{x['sfrac_dn']:.3f} sph_nd {x['sph_min_nd']:+.5f} | Dii(mR) {x['Delta_ii_mR']:+.2e} "
          f"Div(mR) {x['Delta_iv_mR']:+.2e} | robust ii {x['ii_robust']} iv {x['iv_robust']}")
print(f'\nVERDICTS (frozen rules): (ii) {v_ii}; (iv) {v_iv}; R5 {r5}')

# ---------------- reported sets and variants ----------------
def summ(name, recs, key='mustar'):
    recs = [r for r in recs if r.get('admissible') and 'analysis' in r]
    if not recs:
        return None
    A = [r['analysis'].get(key, r['analysis']['mR']) for r in recs]
    d = dict(n=len(recs), Dii=(min(a['Delta_ii'] for a in A), max(a['Delta_ii'] for a in A)),
             Div=(min(a['Delta_iv'] for a in A), max(a['Delta_iv'] for a in A)),
             n_up=sum(a['Delta_ii'] < -FLOOR for a in A), n_col_above=sum(a['Delta_iv'] > FLOOR for a in A),
             sectors=dict(collections.Counter(a['lam_col_sector'] for a in A)),
             n_sph_nd_neg=sum(a['sph_min_nondoublet'] < -FLOOR for a in A))
    print(f"{name} ({key}): n {d['n']}; Delta_ii [{d['Dii'][0]:+.3e}, {d['Dii'][1]:+.3e}], up lighter at {d['n_up']}; "
          f"Delta_iv [{d['Div'][0]:+.3e}, {d['Div'][1]:+.3e}], coloured above at {d['n_col_above']}; sectors {d['sectors']}; "
          f"negative non-doublet spherical Hessian at {d['n_sph_nd_neg']}")
    return d
print('\nReported sets and variants:')
for s in ('VOUT', 'VNOY', 'E2', 'E3', 'X1'):
    R = [r for r in load(f'gls_run_{s}.jsonl') + (load('gls_run_E3_part*.jsonl') if s == 'E3' else []) if r.get('set') == s]
    if R:
        out[s] = dict(mustar=summ(s, R, 'mustar'), mR=summ(s, R, 'mR'))
        if s == 'E3':
            byLb = collections.defaultdict(list)
            for r in R: byLb[(r['Lb'], r['lambdaN'])].append(r)
            out['E3_by'] = {}
            for k, rr in sorted(byLb.items()):
                out['E3_by'][str(k)] = summ(f'  E3 Lb {k[0]:.3e} lN {k[1]}', rr, 'mustar')
VLL = load('gls_run_VLL.jsonl')
if VLL:
    for key in ('LL_full', 'LL_W1style'):
        A = [r[key] for r in VLL]
        print(f"VLL {key}: Delta_ii [{min(a['Delta_ii'] for a in A):+.3e}, {max(a['Delta_ii'] for a in A):+.3e}]; Delta_iv "
              f"[{min(a['Delta_iv'] for a in A):+.3e}, {max(a['Delta_iv'] for a in A):+.3e}]; sectors "
              f"{dict(collections.Counter(a['lam_col_sector'] for a in A))}")
        out[f'VLL_{key}'] = dict(Dii=(min(a['Delta_ii'] for a in A), max(a['Delta_ii'] for a in A)),
                                 Div=(min(a['Delta_iv'] for a in A), max(a['Delta_iv'] for a in A)))
E2c = [r for r in load('gls_run_E2.jsonl') if r.get('set') == 'E2curve']
for r in E2c:
    print(f"E2 curve {r['fmax']} {r['pattern']}: band entry lambda_N {r['band_entry']}; M_WR range "
          f"{min(m for l, m in r['curve'] if m):.3e}-{max(m for l, m in r['curve'] if m):.3e}")
json.dump(out, open(HERE / 'gls_analysis.json', 'w'), indent=1, default=float)
