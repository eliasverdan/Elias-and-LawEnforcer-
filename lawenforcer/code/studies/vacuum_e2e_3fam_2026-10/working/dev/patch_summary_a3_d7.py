"""Patch e3f_summary.py (after its run 2, with patch_summary_not_computed.py): the A3 line also reports D7 at kappa_ref
from the A3 multi-starts (A3: 'the multi-start at kappa_ref where RC holds'), when their JSON is given with --ms."""
import pathlib
W = pathlib.Path(__file__).resolve().parents[1]
p = W / 'e3f_summary.py'
s = p.read_bytes().decode('utf-8')
reps = [
    ("        f.update(c=r['c'], rho_M=r['rho_M'], RC_kref=r['RC_kref'], ray_band=b,\n"
     "                 width_fixed=None if not b else (b[1] - b[0])*r['rho_M'])\n",
     "        m = ms.get((nm, 'N1', 'R', round(C.KAP_REF, 7)))\n"
     "        d7 = False if not r['RC_kref'] else (None if (m is None or 'error' in m) else bool(m['D7']))\n"
     "        f.update(c=r['c'], rho_M=r['rho_M'], RC_kref=r['RC_kref'], D7_kref=d7, ray_band=b,\n"
     "                 width_fixed=None if not b else (b[1] - b[0])*r['rho_M'],\n"
     "                 multistart=None if m is None or 'error' in m else dict(n_D5=m['n_D5'], n=m['n'], n_bad=m['n_bad']))\n"),
    ("    lines.append(f'  A3 ({len(a3)} BAU textures): RC(1.07) holds for {n_k}; kappa_eff inside the band for {n_f} {adm}; '\n",
     "    n_d7 = sum(1 for v in FX['a3'].values() if v['D7_kref'])\n"
     "    n_pend = sum(1 for v in FX['a3'].values() if v['D7_kref'] is None)\n"
     "    lines.append(f'  A3 ({len(a3)} BAU textures): RC(1.07) holds for {n_k}, D7(1.07) for {n_d7} ({n_pend} without a '\n"
     "                 f'multi-start); kappa_eff inside the band for {n_f} {adm}; '\n"),
]
for o, n in reps:
    assert s.count(o) == 1, o[:70]
    s = s.replace(o, n)
p.write_bytes(s.encode('utf-8'))
print('ok')
