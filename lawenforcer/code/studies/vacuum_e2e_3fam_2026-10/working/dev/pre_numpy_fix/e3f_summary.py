"""E3F summary and labels (E3F_FROZEN.txt DECISION RULE). Reads the band and multi-start JSON files; computes nothing new.

  python e3f_summary.py <run_id> <bands_json> [...] --ms=<multistart_json>[,<multistart_json>...]
"""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e3f_common as C  # noqa: E402

RUN = sys.argv[1]
BANDS = [a for a in sys.argv[2:] if not a.startswith('--')]
MS = []
for a in sys.argv[2:]:
    if a.startswith('--ms='):
        MS += a.split('=', 1)[1].split(',')
RECORD_CLASS = ['P-H', 'P-U', 'A(0.1)', 'A(0.25)', 'A(0.5)', 'A(1)', 'B(0)', 'B(0.5)', 'T2(0)', 'T2(0.023)']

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

OUT = dict(protocol_sha256=C.protocol_sha(), sources=dict(bands=BANDS, multistart=MS), textures={})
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

# labels (R, record class)
status = {}
for nm in RECORD_CLASS + ['X3']:
    vals = [OUT['textures'][k]['D7_kref'] for k in OUT['textures'] if k.startswith(nm + '|') and k.endswith('|R')]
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
for ln in lines:
    print(ln)
print('status:', status)
print('labels:', OUT['labels'])
C.jdump(HERE / f'e3f_summary_run{RUN}.json', OUT)
