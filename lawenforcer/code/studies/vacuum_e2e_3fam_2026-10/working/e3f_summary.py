"""E3F summary and labels (E3F_FROZEN.txt DECISION RULE). Reads the band and multi-start JSON files; computes nothing new.

  python e3f_summary.py <run_id> <bands_json> [...] --ms=<multistart_json>[,<multistart_json>...]
                        [--a3=<a3_scan_json>] [--a4=<a4_map_json>] [--direct=<direct_json>[,...]]

A5(a): the fixed-coupling reading. The declared exchange coupling held at its one-family value puts a texture at
kappa_eff = 1.07/rho_M of its own window; read off against the band's islands (the scan grid ends at 1.20, past the
tree window's 8/7); widths in fixed-coupling units are the kappa widths x rho_M. Nothing is recomputed.
"""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e3f_deps  # noqa: E402,F401  (numpy 2.5.3, scipy 1.18.1 from scripts/_deps; before numpy)
import e3f_common as C  # noqa: E402

RUN = sys.argv[1]
BANDS = [a for a in sys.argv[2:] if not a.startswith('--')]
MS = []
A3 = A4 = None
DIRECT = []
for a in sys.argv[2:]:
    if a.startswith('--ms='):
        MS += a.split('=', 1)[1].split(',')
    elif a.startswith('--a3='):
        A3 = a.split('=', 1)[1]
    elif a.startswith('--a4='):
        A4 = a.split('=', 1)[1]
    elif a.startswith('--direct='):
        DIRECT += a.split('=', 1)[1].split(',')
GRID_MAX = 1.20                    # the band scans' grid ends here (0.98-1.20); tree window (1, 8/7)
RES = 5e-4                         # bisection resolution of the band edges
RECORD_CLASS = ['P-H', 'P-U', 'A(0.1)', 'A(0.25)', 'A(0.5)', 'A(1)', 'B(0)', 'B(0.5)', 'T2(0)', 'T2(0.023)',
                'A(0.375)', 'A(0.3125)', 'A(0.28125)', 'A(0.296875)']          # + the path-A bisection textures (Q3)

bands = {}
for b in BANDS:
    d = json.loads((HERE / b).read_text(encoding='utf-8'))
    key = (d['treatment'], d['config'], d.get('alt_scale', False))
    for nm, rec in d['textures'].items():
        bands[(nm,) + key] = rec
ms = {}
for m in MS:
    d = json.loads((HERE / m).read_text(encoding='utf-8'))
    for r in d['results']:
        t = r['task']
        ms[(t['texture'], t['treatment'], t['config'], round(t['kappa'], 7))] = r

OUT = dict(protocol_sha256=C.protocol_sha(), sources=dict(bands=BANDS, multistart=MS, direct=DIRECT, a3=A3, a4=A4),
           textures={})
lines = []


def d7_at(nm, tr, cf, k, rec):
    """D7 at kappa: RC from the band file (rec['points'] or RC_at_kref) and the multi-start where RC holds."""
    pts = rec['points']
    key = min(pts, key=lambda s: abs(float(s) - k))
    rc = pts[key]['RC'] if abs(float(key) - k) < 1e-9 else rec.get('RC_at_kref') if abs(k - C.KAP_REF) < 1e-12 else None
    m = ms.get((nm, tr, cf, round(k, 7)))
    if rc is False:
        return False, 'RC fails: ' + (pts[key].get('fail') or '')
    if m is None:
        return None, 'RC holds; no multi-start yet'
    if 'error' in m:
        return None, 'multi-start error ' + m['error']
    b = m['best_nonD5']
    return bool(m['D7']), (f"multi-start: {m['n_D5']}/{m['n']} on D5's orbit, bad {m['n_bad']}"
                           + ('' if b is None else f", best non-D5 dV/|V| {b['dV_rel']:+.2e}"))


for (nm, tr, cf, alt), rec in sorted(bands.items(), key=lambda kv: (kv[0][1], kv[0][2], kv[0][3], kv[0][0])):
    fam = rec['family']
    band = rec.get('ray_band')
    row = dict(texture=nm, treatment=tr, config=cf, alt_scale=alt, rho_M=fam['rho_M'], c=fam['c'], fhat=fam['fhat'],
               r_w=rec['r_w'], ray_band=band, islands=rec.get('islands'), LL_only=rec.get('LL_only_edges'),
               Q_at_kref=rec.get('Q_at_kref'))
    if cf == 'R' and not alt:
        ok, why = d7_at(nm, tr, cf, C.KAP_REF, rec)
        row['D7_kref'] = ok
        row['D7_kref_detail'] = why
        conf = []
        for t in rec.get('multistart_tasks', []):
            m = ms.get((nm, tr, cf, round(t['kappa'], 7)))
            conf.append(dict(label=t['label'], kappa=t['kappa'], D7=None if (m is None or 'error' in m) else m['D7']))
        row['confirmations'] = conf
        row['D7_band_confirmed'] = bool(band) and all(x['D7'] is True for x in conf if x['label'] != 'kref') and \
            any(x['label'] != 'kref' for x in conf)
    OUT['textures'][f'{nm}|{tr}|{cf}' + ('|alt' if alt else '')] = row
    bs = 'none' if not band else f"[{band['low']:.4f}, {band['high']:.4f}] w {band['width']:.4f}"
    ll = row['LL_only'] or {}
    lls = f"[{ll.get('low') or float('nan'):.4f}, {ll.get('high') or float('nan'):.4f}]"
    lines.append(f"{nm:10s} {tr} {cf}{'(alt)' if alt else ''}: rho_M {fam['rho_M']:.4f} c {fam['c']:.4f} | ray band {bs}"
                 f" | LL-only {lls}" + (f" | D7(1.07) {row['D7_kref']} ({row['D7_kref_detail']})"
                                       f" | band confirmed {row['D7_band_confirmed']}" if 'D7_kref' in row else ''))

# direct N2 flows (N9, A6): RC at each kappa, attached to the texture's row
for dj in DIRECT:
    d = json.loads((HERE / dj).read_text(encoding='utf-8'))
    for nm, rec in d['textures'].items():
        key = f"{nm}|{d['treatment']}|{d['config']}" + ('|alt' if d.get('alt_scale') else '')
        row = OUT['textures'].setdefault(key, dict(texture=nm, treatment=d['treatment'], config=d['config'],
                                                   rho_M=rec['family']['rho_M'], c=rec['family']['c']))
        pts = {k: dict(RC=v['RC'], dV0=v.get('dV0'), fail=v.get('fail')) for k, v in rec['points'].items()}
        row.setdefault('direct_RC', {}).update(pts)
        row.setdefault('direct_sources', []).append(dj)
        lines.append(f'{key}: direct N2 flows ' + ', '.join(f"{float(k):.4f} RC {v['RC']}" for k, v in sorted(pts.items())))

# labels (R, record class)
status = {}
for nm in RECORD_CLASS + ['X3']:
    vals = [OUT['textures'][k].get('D7_kref') for k in OUT['textures'] if k.startswith(nm + '|') and k.endswith('|R')]
    vals = [v for v in vals if v is not None]
    if not vals:
        status[nm] = 'PENDING'
    elif all(vals):
        status[nm] = 'ADMITS'
    elif not any(vals):
        status[nm] = 'EXCLUDES'
    else:
        status[nm] = 'TREATMENT-DEPENDENT'
OUT['status'] = status
rec_lab = {'ADMITS': 'INSIDE', 'EXCLUDES': 'OUTSIDE'}.get(status['P-H'], status['P-H'])
cls = [status[n] for n in RECORD_CLASS]
if 'PENDING' in cls:
    hl = 'PENDING'
elif any(s == 'ADMITS' for s in cls):
    hl = 'HIERARCHY-DEPENDENT'
elif all(s == 'EXCLUDES' for s in cls):
    hl = 'OUTSIDE-FOR-THE-CLASS'
else:
    hl = 'TREATMENT-LIMITED'
OUT['labels'] = dict(record_texture=rec_lab, hierarchy=hl)


def fixed(rho, islands, points=None):
    """A5(a): kappa_eff = 1.07/rho against the islands ([lo, hi] lists or band dicts); a stored point verdict
    when kappa_eff is one of the computed kappas."""
    ke = C.KAP_REF/rho
    for kk, v in (points or {}).items():
        if abs(float(kk) - ke) < 1e-9:
            return dict(kappa_eff=ke, inside=bool(v['RC']), margin=None, note='point verdict at kappa_eff')
    isl = [(b['low'], b['high']) if isinstance(b, dict) else (b[0], b[1]) for b in (islands or [])]
    if ke > GRID_MAX + 1e-12:
        return dict(kappa_eff=ke, inside=False, margin=None,
                    note='beyond the scanned grid (> 1.20; the tree window ends at 8/7)')
    if islands is None:                # a kappa_ref-only row: no band to read kappa_eff off
        return dict(kappa_eff=ke, inside=None, margin=None, note='not computed at kappa_eff (kappa_ref only)')
    marg = [min(ke - lo, hi - ke) for lo, hi in isl]
    m = max(marg) if marg else None
    inside = m is not None and m >= 0
    return dict(kappa_eff=ke, inside=inside, margin=m,
                note='within the edge resolution' if (m is not None and abs(m) < RES) else '')


FX = OUT['fixed_coupling'] = dict(bands={}, a3={}, a4={})
lines.append('A5(a) fixed-coupling reading (kappa_eff = 1.07/rho_M; band and width x rho_M):')
for key, row in OUT['textures'].items():
    band = row.get('ray_band')
    rec = bands.get(tuple(key.split('|')[:3]) + (key.endswith('|alt'),))
    if rec is None:                    # a row from direct flows only
        continue
    f = fixed(row['rho_M'], rec.get('islands'), rec.get('points') if not rec.get('islands') else None)
    if 'islands' not in rec and f['inside'] is False and 'beyond' not in f['note'] and 'point' not in f['note']:
        f['inside'] = None
    if band:
        f['band_fixed'] = [band['low']*row['rho_M'], band['high']*row['rho_M']]
        f['width_fixed'] = band['width']*row['rho_M']
    if abs(row['rho_M'] - 1) < 1e-6 and 'D7_kref' in row:
        f['D7_at_kappa_eff'] = row['D7_kref']
    FX['bands'][key] = f
    mg = '' if f['margin'] is None else f"margin {f['margin']:+.4f}"
    lines.append(f"  {key:24s} rho_M {row['rho_M']:.4f} kappa_eff {f['kappa_eff']:.4f} inside {f['inside']} {mg} {f['note']}"
                 + (f" | fixed band [{f['band_fixed'][0]:.4f}, {f['band_fixed'][1]:.4f}] w {f['width_fixed']:.4f}"
                    if band else ''))
if A3:
    a3 = json.loads((HERE / A3).read_text(encoding='utf-8'))['textures']
    for nm, r in a3.items():
        f = fixed(r['rho_M'], r['islands'])
        b = r['ray_band']
        m = ms.get((nm, 'N1', 'R', round(C.KAP_REF, 7)))
        d7 = False if not r['RC_kref'] else (None if (m is None or 'error' in m) else bool(m['D7']))
        f.update(c=r['c'], rho_M=r['rho_M'], RC_kref=r['RC_kref'], D7_kref=d7, ray_band=b,
                 width_fixed=None if not b else (b[1] - b[0])*r['rho_M'],
                 multistart=None if m is None or 'error' in m else dict(n_D5=m['n_D5'], n=m['n'], n_bad=m['n_bad']))
        FX['a3'][nm] = f
    n_f = sum(1 for v in FX['a3'].values() if v['inside'])
    n_k = sum(1 for v in FX['a3'].values() if v['RC_kref'])
    adm = [nm for nm, v in FX['a3'].items() if v['inside']]
    n_d7 = sum(1 for v in FX['a3'].values() if v['D7_kref'])
    n_pend = sum(1 for v in FX['a3'].values() if v['D7_kref'] is None)
    lines.append(f'  A3 ({len(a3)} BAU textures): RC(1.07) holds for {n_k}, D7(1.07) for {n_d7} ({n_pend} without a '
                 f'multi-start); kappa_eff inside the band for {n_f} {adm}; '
                 f"rho_M range [{min(v['rho_M'] for v in FX['a3'].values()):.4f}, "
                 f"{max(v['rho_M'] for v in FX['a3'].values()):.4f}]")
if A4:
    a4 = json.loads((HERE / A4).read_text(encoding='utf-8'))
    for cv, pts in a4['grids'].items():
        rho = a4['curves'][cv]['rho_M']
        res = [dict(c=q['c'], **fixed(rho, q['islands'])) for q in pts]
        FX['a4'][cv] = dict(rho_M=rho, kappa_eff=C.KAP_REF/rho, points=res)
        ins = [q['c'] for q in res if q['inside']]
        lines.append(f'  A4 {cv}: rho_M {rho:.5f} kappa_eff {C.KAP_REF/rho:.4f}; inside at c = {ins} '
                     f'of {[q["c"] for q in res]}')
for ln in lines:
    print(ln)
print('status:', status)
print('labels:', OUT['labels'])
C.jdump(HERE / f'e3f_summary_run{RUN}.json', OUT)
