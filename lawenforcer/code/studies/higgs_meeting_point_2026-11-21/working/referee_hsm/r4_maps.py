"""Referee of Test HSM, script 4 (read-only, no engine): the saved maps' admissible region and the large-s end.

Per setting (maps/<setting>.npz and out/<setting>.jsonl):
 - for each y row, the largest admissible s node, the next node, and the blow-up scale t_ok there against ln Lambda_b
   (where the interpolant stops and whether a strip between the last admissible node and the admissibility edge
   exists, as in GL-HS's C-M2);
 - every interpolant model-G root with s > 1.2, with its interpolant S1 margin, |E| and sigma share, and whether it was
   refined;
 - the GW convention counts and M_WR range over the map.
Usage (from this folder): py -3.11 r4_maps.py
"""
import glob
import json
import math
import pathlib
import sys

sys.stdout.reconfigure(encoding='utf-8')
import numpy as np   # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
WK = HERE.parent
for fn in sorted(glob.glob(str(WK / 'maps' / '*_mpsc_t*.npz'))):
    name = pathlib.Path(fn).stem
    d = np.load(fn, allow_pickle=True)
    yg, sg, adm, tok = d['yg'], d['sg'], d['adm'][:, :, 0], d['t_ok']
    Lb = float(d['combos'][0][0]); lnLb = math.log(Lb)
    print(f'=== {name}: Lb {Lb:.6e}; admissible nodes {int(adm.sum())}/{adm.size}; conv M1 {int((d["conv"] == 1).sum())} '
          f'EXT {int((d["conv"] == 2).sum())}; M_WR/4.518e13 over the map {np.nanmin(d["MWR"]) / 4.518e13:.3f}-'
          f'{np.nanmax(d["MWR"]) / 4.518e13:.3f}')
    for i, y in enumerate(yg):
        js = np.where(adm[i])[0]
        if len(js) == 0:
            print(f'   y {y:.2f}: no admissible node'); continue
        j = js[-1]
        nxt = f'next s {sg[j + 1]:.3f}: t_ok - ln Lb {tok[i, j + 1] - lnLb:+.3f}' if j + 1 < len(sg) else 'last node'
        # admissibility edge in s by linear interpolation of t_ok - ln Lb in s between node j and j+1
        edge = ''
        if j + 1 < len(sg):
            a, b = tok[i, j] - lnLb, tok[i, j + 1] - lnLb
            if a > 0 > b:
                edge = f'; edge s ~ {sg[j] + (sg[j + 1] - sg[j]) * a / (a - b):.3f}'
        print(f'   y {y:.2f}: last admissible s {sg[j]:.3f} (t_ok - ln Lb {tok[i, j] - lnLb:+.3f}); {nxt}{edge}')
    recs = [json.loads(l) for l in open(WK / 'out' / f'{name}.jsonl', encoding='utf-8')]
    refined = {(r['sig'], r['tb_grid'], round(r['interp']['y'], 6)) for r in recs
               if r['kind'] == 'solution' and r['model'] == 'G' and isinstance(r.get('interp'), dict)}
    for r in recs:
        if r['kind'] == 'roots' and r['model'] == 'G':
            for x in r['roots']:
                if x['s'] > 1.2:
                    print(f"   large-s interp root sig {r['sig']:+d} tb {x['tb']}: y {x['y']:.5f} s {x['s']:.5f} S1 {int(x['S1'])} "
                          f"margin {x['S1_margin']:+.2e} |E| {x['E']:.2e} sigma_u {x['sigma_u']:.4f} flag {x['flag']} refined "
                          f"{(r['sig'], x['tb'], round(x['y'], 6)) in refined}")
