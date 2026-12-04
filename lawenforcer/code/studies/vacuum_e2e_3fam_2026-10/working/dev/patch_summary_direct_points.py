"""Patch e3f_summary.py (after its run 1): (1) --direct=<json>[,...] attaches the RC of direct N2 flows (N9, A6) to the
texture's N2 row instead of loading them as band files (their records have no band and would replace the band row);
(2) the A5(a) read-off uses a stored point verdict when kappa_eff coincides with a computed kappa (the kappa_ref-only
rows have no islands)."""
import pathlib
W = pathlib.Path(__file__).resolve().parents[1]
p = W / 'e3f_summary.py'
s = p.read_bytes().decode('utf-8')
reps = [
    ("                        [--a3=<a3_scan_json>] [--a4=<a4_map_json>]\n",
     "                        [--a3=<a3_scan_json>] [--a4=<a4_map_json>] [--direct=<direct_json>[,...]]\n"),
    ("A3 = A4 = None\n",
     "A3 = A4 = None\nDIRECT = []\n"),
    ("    elif a.startswith('--a4='):\n        A4 = a.split('=', 1)[1]\n",
     "    elif a.startswith('--a4='):\n        A4 = a.split('=', 1)[1]\n"
     "    elif a.startswith('--direct='):\n        DIRECT += a.split('=', 1)[1].split(',')\n"),
    ("OUT = dict(protocol_sha256=C.protocol_sha(), sources=dict(bands=BANDS, multistart=MS), textures={})\n",
     "OUT = dict(protocol_sha256=C.protocol_sha(), sources=dict(bands=BANDS, multistart=MS, direct=DIRECT, a3=A3, a4=A4),\n"
     "           textures={})\n"),
    ("# labels (R, record class)\n",
     "# direct N2 flows (N9, A6): RC at each kappa, attached to the texture's row\n"
     "for dj in DIRECT:\n"
     "    d = json.loads((HERE / dj).read_text(encoding='utf-8'))\n"
     "    for nm, rec in d['textures'].items():\n"
     "        key = f\"{nm}|{d['treatment']}|{d['config']}\" + ('|alt' if d.get('alt_scale') else '')\n"
     "        row = OUT['textures'].setdefault(key, dict(texture=nm, treatment=d['treatment'], config=d['config'],\n"
     "                                                   rho_M=rec['family']['rho_M'], c=rec['family']['c']))\n"
     "        pts = {k: dict(RC=v['RC'], dV0=v.get('dV0'), fail=v.get('fail')) for k, v in rec['points'].items()}\n"
     "        row.setdefault('direct_RC', {}).update(pts)\n"
     "        row.setdefault('direct_sources', []).append(dj)\n"
     "        lines.append(f'{key}: direct N2 flows ' + ', '.join(f\"{float(k):.4f} RC {v['RC']}\" for k, v in sorted(pts.items())))\n"
     "\n"
     "# labels (R, record class)\n"),
    ("    vals = [OUT['textures'][k]['D7_kref'] for k in OUT['textures'] if k.startswith(nm + '|') and k.endswith('|R')]\n",
     "    vals = [OUT['textures'][k].get('D7_kref') for k in OUT['textures'] if k.startswith(nm + '|') and k.endswith('|R')]\n"),
    ("def fixed(rho, islands):\n"
     "    \"\"\"A5(a): kappa_eff = 1.07/rho against the islands ([lo, hi] lists or band dicts).\"\"\"\n"
     "    ke = C.KAP_REF/rho\n",
     "def fixed(rho, islands, points=None):\n"
     "    \"\"\"A5(a): kappa_eff = 1.07/rho against the islands ([lo, hi] lists or band dicts); a stored point verdict\n"
     "    when kappa_eff is one of the computed kappas.\"\"\"\n"
     "    ke = C.KAP_REF/rho\n"
     "    for kk, v in (points or {}).items():\n"
     "        if abs(float(kk) - ke) < 1e-9:\n"
     "            return dict(kappa_eff=ke, inside=bool(v['RC']), margin=None, note='point verdict at kappa_eff')\n"),
    ("    f = fixed(row['rho_M'], rec.get('islands'))\n",
     "    f = fixed(row['rho_M'], rec.get('islands'), rec.get('points') if not rec.get('islands') else None)\n"),
]
# applied by hand after this script (the same edit): in the A5(a) loop,
#     band = row.get('ray_band'); rec = bands.get(...); if rec is None: continue   (rows from direct flows only)
for o, n in reps:
    assert s.count(o) == 1, o[:70]
    s = s.replace(o, n)
p.write_bytes(s.encode('utf-8'))
print('ok')
