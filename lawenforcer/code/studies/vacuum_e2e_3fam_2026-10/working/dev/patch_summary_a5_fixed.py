"""Patch e3f_summary.py: the A5(a) fixed-coupling reading (E3F_FROZEN.txt A5). Read-off only: kappa_eff = 1.07/rho_M
against each band's islands (band files, the A3 scan, the A4 grids), widths in fixed-coupling units (x rho_M)."""
import pathlib
W = pathlib.Path(__file__).resolve().parents[1]
p = W / 'e3f_summary.py'
s = p.read_bytes().decode('utf-8')
reps = [
    ("  python e3f_summary.py <run_id> <bands_json> [...] --ms=<multistart_json>[,<multistart_json>...]\n",
     "  python e3f_summary.py <run_id> <bands_json> [...] --ms=<multistart_json>[,<multistart_json>...]\n"
     "                        [--a3=<a3_scan_json>] [--a4=<a4_map_json>]\n"
     "\n"
     "A5(a): the fixed-coupling reading. The declared exchange coupling held at its one-family value puts a texture at\n"
     "kappa_eff = 1.07/rho_M of its own window; read off against the band's islands (the scan grid ends at 1.20, past the\n"
     "tree window's 8/7); widths in fixed-coupling units are the kappa widths x rho_M. Nothing is recomputed.\n"),
    ("for a in sys.argv[2:]:\n    if a.startswith('--ms='):\n        MS += a.split('=', 1)[1].split(',')\n",
     "A3 = A4 = None\n"
     "for a in sys.argv[2:]:\n    if a.startswith('--ms='):\n        MS += a.split('=', 1)[1].split(',')\n"
     "    elif a.startswith('--a3='):\n        A3 = a.split('=', 1)[1]\n"
     "    elif a.startswith('--a4='):\n        A4 = a.split('=', 1)[1]\n"
     "GRID_MAX = 1.20                    # the band scans' grid ends here (0.98-1.20); tree window (1, 8/7)\n"
     "RES = 5e-4                         # bisection resolution of the band edges\n"),
    ("OUT['labels'] = dict(record_texture=rec_lab, hierarchy=hl)\n",
     "OUT['labels'] = dict(record_texture=rec_lab, hierarchy=hl)\n"
     "\n"
     "\n"
     "def fixed(rho, islands):\n"
     "    \"\"\"A5(a): kappa_eff = 1.07/rho against the islands ([lo, hi] lists or band dicts).\"\"\"\n"
     "    ke = C.KAP_REF/rho\n"
     "    isl = [(b['low'], b['high']) if isinstance(b, dict) else (b[0], b[1]) for b in (islands or [])]\n"
     "    if ke > GRID_MAX + 1e-12:\n"
     "        return dict(kappa_eff=ke, inside=False, margin=None, note='beyond the scanned grid (> 1.20)')\n"
     "    marg = [min(ke - lo, hi - ke) for lo, hi in isl]\n"
     "    m = max(marg) if marg else None\n"
     "    inside = m is not None and m >= 0\n"
     "    return dict(kappa_eff=ke, inside=inside, margin=m,\n"
     "                note='within the edge resolution' if (m is not None and abs(m) < RES) else '')\n"
     "\n"
     "\n"
     "FX = OUT['fixed_coupling'] = dict(bands={}, a3={}, a4={})\n"
     "lines.append('A5(a) fixed-coupling reading (kappa_eff = 1.07/rho_M; band and width x rho_M):')\n"
     "for key, row in OUT['textures'].items():\n"
     "    band = row['ray_band']\n"
     "    rec = bands[tuple(key.split('|')[:3]) + (key.endswith('|alt'),)]\n"
     "    f = fixed(row['rho_M'], rec.get('islands'))\n"
     "    if band:\n"
     "        f['band_fixed'] = [band['low']*row['rho_M'], band['high']*row['rho_M']]\n"
     "        f['width_fixed'] = band['width']*row['rho_M']\n"
     "    if abs(row['rho_M'] - 1) < 1e-6 and 'D7_kref' in row:\n"
     "        f['D7_at_kappa_eff'] = row['D7_kref']\n"
     "    FX['bands'][key] = f\n"
     "    mg = '' if f['margin'] is None else f\"margin {f['margin']:+.4f}\"\n"
     "    lines.append(f\"  {key:24s} rho_M {row['rho_M']:.4f} kappa_eff {f['kappa_eff']:.4f} inside {f['inside']} {mg} {f['note']}\"\n"
     "                 + (f\" | fixed band [{f['band_fixed'][0]:.4f}, {f['band_fixed'][1]:.4f}] w {f['width_fixed']:.4f}\"\n"
     "                    if band else ''))\n"
     "if A3:\n"
     "    a3 = json.loads((HERE / A3).read_text(encoding='utf-8'))['textures']\n"
     "    for nm, r in a3.items():\n"
     "        f = fixed(r['rho_M'], r['islands'])\n"
     "        b = r['ray_band']\n"
     "        f.update(c=r['c'], rho_M=r['rho_M'], RC_kref=r['RC_kref'], ray_band=b,\n"
     "                 width_fixed=None if not b else (b[1] - b[0])*r['rho_M'])\n"
     "        FX['a3'][nm] = f\n"
     "    n_f = sum(1 for v in FX['a3'].values() if v['inside'])\n"
     "    n_k = sum(1 for v in FX['a3'].values() if v['RC_kref'])\n"
     "    adm = [nm for nm, v in FX['a3'].items() if v['inside']]\n"
     "    lines.append(f'  A3 ({len(a3)} BAU textures): RC(1.07) holds for {n_k}; kappa_eff inside the band for {n_f} {adm}; '\n"
     "                 f\"rho_M range [{min(v['rho_M'] for v in FX['a3'].values()):.4f}, \"\n"
     "                 f\"{max(v['rho_M'] for v in FX['a3'].values()):.4f}]\")\n"
     "if A4:\n"
     "    a4 = json.loads((HERE / A4).read_text(encoding='utf-8'))\n"
     "    for cv, pts in a4['grids'].items():\n"
     "        rho = a4['curves'][cv]['rho_M']\n"
     "        res = [dict(c=q['c'], **fixed(rho, q['islands'])) for q in pts]\n"
     "        FX['a4'][cv] = dict(rho_M=rho, kappa_eff=C.KAP_REF/rho, points=res)\n"
     "        ins = [q['c'] for q in res if q['inside']]\n"
     "        lines.append(f'  A4 {cv}: rho_M {rho:.5f} kappa_eff {C.KAP_REF/rho:.4f}; inside at c = {ins} '\n"
     "                     f'of {[q[\"c\"] for q in res]}')\n"),
]
for o, n in reps:
    assert s.count(o) == 1, o[:70]
    s = s.replace(o, n)
p.write_bytes(s.encode('utf-8'))
print('ok')
