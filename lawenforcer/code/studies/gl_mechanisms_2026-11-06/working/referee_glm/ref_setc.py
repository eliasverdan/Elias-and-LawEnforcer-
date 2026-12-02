"""Referee GL-M, check of set C (W5's frozen form) with the referee's step and down-run (ref_window.py):
M_WR at Lambda_b = Lambda_* for S1s (4 pi f = 3.0910e16), S2s (6.3095e15) and S4s (3.3200e14, M_b = 1.125 m_R), class N,
lambda_N = 1e4, F(0.5), for (1e-5, H) and (0.5681, D); and the same for the referee's beyond-grid case (0.97, D)."""
import sys, math, json, importlib.util, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('rw', HERE / 'ref_window.py'); rw = importlib.util.module_from_spec(spec)
sys.argv = [sys.argv[0]]
spec.loader.exec_module(rw)
fit = rw.gr.fit_F(0.5)
out = []
for fm, pat in ((1e-5, 'H'), (0.5681, 'D'), (0.97, 'D')):
    fam = [{'f': fm * rw.PATS[pat][i], 'y': fit['y'] if i == 2 else 0.0, 's': fit['s'] if i == 2 else 0.0} for i in range(3)]
    upA = rw.UpRun(fam, 1.003331e15, -2.5, top=4e16)
    upC = rw.UpRun(fam, 5.08277e13, -2.5, top=4e16)
    for nm, up, Lam in (('S1s', upA, 3.0910e16), ('S2s', upA, 6.3095e15), ('S4s', upC, 3.3200e14)):
        r = rw.gw(up, Lam, 1e4)
        rec = dict(case=(fm, pat), point=nm, Lambda_star=Lam, cross=r.get('cross'),
                   MWR_mustar_over_mR=(r['MWR'][1.0] / rw.MR if r.get('cross') else None),
                   MWR_2mustar_over_mR=(r['MWR'][2.0] / rw.MR if r.get('cross') else None), lam_mR=r['lam_mR'])
        out.append(rec)
        print(json.dumps(rec, default=float), flush=True)
json.dump(out, open(HERE / 'ref_setc_output.json', 'w'), indent=1, default=float)
