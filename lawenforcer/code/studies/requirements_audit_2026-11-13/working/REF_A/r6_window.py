"""r6_window.py -- referee side check on Part B of r4_iv_free.py: in the free-field content F (one (1,2,2) + one
(15,2,2), family matrices fixed by the data with a common composition), for Y_nu = 0, r = 0.3, r = 0.01, find the
(iv)-lift delta_c below which the top-coupled doublet is still the lowest colour-singlet level (and the octets and
(3,2)_{7/6} sit at delta, above it); fine delta grid. Same forms as r4 (imported functions)."""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import r_lib as L
import r_data as Dt

src = (HERE / 'r4_iv_free.py').read_text(encoding='utf-8')
defs = src.split("Yu, Yd, Ye = Dt.base_yukawas()\nfor tname, Ynu in Dt.textures():")[0]
ns = {'__file__': str(HERE / 'r4_iv_free.py'), '__name__': 'r4_defs'}
exec(compile(defs, 'r4_defs', 'exec'), ns)
TQ, TL = ns['TQ'], ns['TL']
out = {}
Yu, Yd, Ye = Dt.base_yukawas()
for tname, Ynu in Dt.textures():
    if tname not in ('r=0.3', 'r=0.01', 'Ynu=0'):
        continue
    Y1 = (TL * Yu - TQ * Ynu) / (TL - TQ); Y3 = (Yu - Ynu) / (TQ - TL)
    Y2 = (TL * Yd - TQ * Ye) / (TL - TQ); Y4 = (Yd - Ye) / (TQ - TL)
    mats = []
    for q in L.QB:
        mats.append(L.K_general(np.eye(4), L.W_of(q, (Y1 + Y2) / 2)))
        mats.append(L.K_general(np.eye(4), L.W_of(1j * q, (Y1 - Y2) / 2)))
    for mu in L.herm4():
        mu0 = mu - np.trace(mu) / 4 * np.eye(4)
        if np.linalg.norm(mu0) < 1e-12:
            continue
        for q in L.QB:
            mats.append(L.K_general(mu0, L.W_of(q, (Y3 + Y4) / 2)))
            mats.append(L.K_general(mu0, L.W_of(1j * q, (Y3 - Y4) / 2)))
    FB = L.orthoK(np.array(mats))
    sing, octs, lq7 = ns['sector_bases'](FB)
    sn = ns['kernel'](sing, ns['ext_charged'])
    B, G, G15 = ns['forms'](sn)
    Ball, Gall, _ = ns['forms'](sing)
    lmax = float(L.gen_eig(Ball, Gall)[0].max())
    rows = []
    for d in np.concatenate([[0.0], np.logspace(-10, -6, 17)]):
        cl = ns['level_table'](B, G, G15, sn, d * lmax)
        top_first = cl[0]['ytt_max'] >= 0.5 * Dt.YT
        rows.append(dict(delta=float(d), lowest_level=float('%.4g' % (cl[0]['level'] / lmax)),
                         lowest_ytt=round(cl[0]['ytt_max'], 4), lowest_ybb=round(cl[0]['ybb_max'], 4),
                         second_level=float('%.4g' % (cl[1]['level'] / lmax)), second_ytt=round(cl[1]['ytt_max'], 4),
                         top_is_lowest=bool(top_first)))
    dc = [r['delta'] for r in rows if r['top_is_lowest']]
    out[tname] = dict(delta_c_over_lmax_last_top_lowest=max(dc) if dc else None, rows=rows)
    print(tname, json.dumps(out[tname]), flush=True)
(HERE / 'r6_window.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
print('DONE')
