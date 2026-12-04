"""Check ST, post-hoc diagnostic (not in the frozen protocol; DEVIATIONS_ST D1): at T1 the ORDER starts 17
(D5_R+Sig15_up) and 61 (its parity image) end 1.7e-13 above D5 and are not flagged D5. Is that end D5 within the
minimiser's tolerance, or a second, degenerate vacuum?
Expected (written before the first run): D5 within tolerance: the end's non-triplet norms are tiny, and a tighter
minimisation from it reaches |V| < 1e-15 with the D5 flag. T1's Hessian at D5 has no soft non-zero level.
Usage: py -3.11 st_diag17.py     Writes out/ST_DIAG17.json. Imports st_run's machinery read-only (no variant is run)."""
import json, sys, time, pathlib
sys.argv = sys.argv[:1]
import st_run as S
np = S.np; HE = S.HE; E4 = S.E4; gr = S.gr; R = S.R
d = S.C4.load(S.OUT / 'ST_T1.json')
spec = S.SPEC['T1']; x = (d['boundary']['a'], d['boundary']['y'], d['boundary']['s'])
S.EN.restore_setting(); S.EN.set_majorana(S.F_IN); HE.LN = float(spec[0])
fb = S.boundary(spec, x)
r = HE.evaluate(R, E4.c0_of(R, fb), fb['y'], fb['s'], want_gw=True)
ce = np.asarray(r['gw']['c_e'])
starts, dbl, nL2 = E4.order_starts(R, r, S.SIG)
fv = gr.FastVS(R.S, ce)
out = dict(hess_D5=dict(lowest_nonzero=d['record']['hess']['lowest_nonzero'], nzero=d['record']['hess']['nzero'],
                        n_neg=d['record']['hess']['n_neg']), rows=[])
nD5 = {'R': R.S.nD5, 'L': R.S.sp['D5_L']}


def describe(v, xx):
    info = gr.orbit_info_S(R.S, xx)
    keep = {k: (float(val) if isinstance(val, (float, np.floating)) else int(val) if isinstance(val, (int, np.integer))
                else None) for k, val in info.items()}
    return dict(V=float(v), isD5=bool(gr.is_D5_S(info)), info={k: q for k, q in keep.items() if q is not None})


for i in (17, 61):
    nm, grp, x0, ft = starts[i]
    v, xx = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-10, ftol=ft)[0]
    a = describe(v, xx)
    v2, x2 = gr.sphere_min_lbfgs(fv, np.array([xx]), gtol=1e-14, ftol=1e-22)[0]
    b = describe(v2, x2)
    h = E4.hess_at(R, ce, x2 / np.linalg.norm(x2))
    row = dict(i=i, name=nm, ftol=ft, first=a, tightened=b,
               hess_at_end=dict(nzero=h['nzero'], rankT=h['rankT'], n_neg=h['n_neg'], lowest_nonzero=h['lowest_nonzero'],
                                grad_tan=h['grad_tan'], low=h['low'][:4]))
    out['rows'].append(row)
    print(json.dumps(row, indent=1), flush=True)
HE.LN = 1.0; S.EN.restore_setting()
(S.OUT / 'ST_DIAG17.json').write_text(json.dumps(out, indent=1), encoding='utf-8', newline='\n')
