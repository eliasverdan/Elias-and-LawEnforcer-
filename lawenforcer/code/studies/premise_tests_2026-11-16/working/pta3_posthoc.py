"""Test PT-A3, POST HOC (not in the frozen protocol): my own check of referee 3's MUST 1. The best (+++) normal-ordering
end points of stage C, refitted with the scale windows released (scales 'free'); and the same with theta12 at
0.3088 +- 0.0067. Usage: python -u pta3_posthoc.py > pta3_posthoc_output.txt"""
import sys, json, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pta3_run as P
import pta2_analyse_lib as L
import numpy as np
R, T = P.R, P.T
d60 = T.data_at(T.MR, 'NO', 'SK', None, True)
d61 = dict(d60); d61['vals'], d61['sig'] = d60['vals'].copy(), d60['sig'].copy()
k = T.OBS_NAMES.index('s12sq'); d61['vals'][k], d61['sig'][k] = 0.3088, 0.0067
C = {(q['cls'], q['ordering']): q for q in P.jl(HERE / 'pta3_stageC.jsonl')}
for ci in (0, 2):
    q = C[(ci, 'NO')]
    mp, mf = R.mk(ci), R.mk(ci, 'free')
    x0 = R.to_free(mp, q['x'])
    for tag, dat in (('NuFIT 6.0', d60), ('theta12 6.1', d61)):
        x = x0
        for _ in range(3):
            rec = T.fit_one(mf, dat, x, None, 3000); x = rec['x']
        row = R.row(mf, x, dat); row['cls'] = ci
        print(f"{R.cname(ci)} NO free scales, {tag}: {row['label']} chi2 {row['chi2']:.4f} max pull {row['max_pull']:.2f} viol {row['viol']:.2e}")
        L.detail(row, dat, 'free')
        print(f"    v_t / record band {row['vt'] / np.array(mp.vt_band)}; v126 {row['v126']:.4g}", flush=True)
