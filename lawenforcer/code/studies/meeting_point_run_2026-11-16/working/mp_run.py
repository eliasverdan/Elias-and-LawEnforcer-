"""Test MP: the gauge-loop start at the gauge couplings' meeting point. Protocol ../PROTOCOL_MP.txt (frozen).
Imports GL-W's library read-only. Usage: python mp_run.py > mp_run_run1_output.txt ; appends to mp_points.jsonl
(resume: points already written are skipped)."""
import sys, math, json, time, pathlib, hashlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
GLW_DIR = HERE.parents[1] / 'gl_mechanisms_2026-11-06' / 'glw'
sys.path.insert(0, str(GLW_DIR))
import numpy as np
from scipy.optimize import brentq
import glw_lib as L

proto = (HERE.parent / 'PROTOCOL_MP.txt').read_bytes()
MARK = b'----- marker: everything above this line is frozen -----'
PH = hashlib.sha256(proto[:proto.index(MARK)]).hexdigest()
print('MP protocol prefix sha256', PH, flush=True)
print('GL-W frozen prefix', L.assert_frozen(L.FROZEN), flush=True)

R3 = [(0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')]
FITS = ['F:0.5', 'F:0.7', 'F:0.8', "F':0.5"]
LTOP = 3e16
fout = HERE / 'mp_points.jsonl'
done = set()
if fout.exists():
    for l in open(fout, encoding='utf-8'):
        q = json.loads(l); done.add((tuple(q['case']), q['fit'], q['which']))

T0 = time.time()
W = L.GLW('sigma')
G2 = L.Gauge2L(W)
print(f'engine built in {time.time() - T0:.0f} s; one-loop b = {W.S.b}', flush=True)


def meet(sol):
    """scale where g_4 = g_L; the state vector starts (g_4, g_L, g_R, ...) as in glw_lib.run_up_2L's pack."""
    if getattr(sol, 'sol', None) is not None:
        f = lambda t: sol.sol(t)[0] - sol.sol(t)[1]
    else:                                                   # no dense output: interpolate the stored steps
        tt = np.asarray(sol.t); d = np.asarray(sol.y[0]) - np.asarray(sol.y[1])
        f = lambda t: float(np.interp(t, tt, d))
    ts = np.linspace(math.log(L.MR), math.log(LTOP), 400)
    v = [f(t) for t in ts]
    for a, b, va, vb in zip(ts[:-1], ts[1:], v[:-1], v[1:]):
        if va * vb < 0:
            return math.exp(brentq(f, a, b, xtol=1e-12))
    return None


for (fm, pat) in R3:
    for flab in FITS:
        fit = L.fit_by_label(flab)
        t0 = time.time()
        su, info = W.up(fm, pat, fit, LTOP)
        g_start = [float(np.asarray(su.y)[k][0]) for k in range(3)]
        assert abs(g_start[0] - L.G0['4']) < 1e-9 and abs(g_start[1] - L.G0['L']) < 1e-9, g_start   # ordering check
        m1 = meet(su)
        s2 = L.run_up_2L(W, G2, fm, pat, fit, LTOP)
        m2 = meet(s2)
        print(f'combo ({fm}, {pat}) {flab}: mu_meet 1L {m1}, 2L {m2} ({time.time() - t0:.0f} s)', flush=True)
        for which, Lb in (('meet_1L', m1), ('meet_2L', m2)):
            if Lb is None or ((fm, pat), flab, which) in done:
                continue
            t1 = time.time()
            rec = dict(case=[fm, pat], fit=flab, which=which, Lb=Lb, protocol_sha256=PH,
                       admissible=bool(W.admissible(info, Lb)))
            p, r = L.scan_point(W, su, Lb, 1e4)
            rec.update(crossing=p['crossing'], MWR=p['MWR'], MWR_over_mR=(p['MWR'] / L.MR if p['MWR'] else None),
                       Lb_over_MWR=(Lb / p['MWR'] if p['MWR'] else None), B=p['B'], v=p['v'],
                       mustar=p.get('mustar'), lam_D5_at_eval=p.get('lam_mR', r.get('lam_m')),
                       t_eval_GeV=math.exp(r['t_eval']))
            ff = L.flat_first(W, r['c'])
            rec['flat_first'] = ff
            try:
                smin, smin_nd = W.sph_mins(r['c'])
                rec.update(sph_min=smin, sph_min_nondoublet=smin_nd)
            except Exception as e:                                   # recorded, not hidden
                rec['sph_mins_error'] = repr(e)
            isd5 = bool(ff.get('D5_up_to_doublets', False))
            rec['order_word'] = 'D5-FIRST' if isd5 else 'OTHER-FIRST'
            x = rec['MWR_over_mR']
            rec['scale_word'] = 'IN-BAND' if (x is not None and 0.6 <= x <= 1.7) else 'OUT'
            rec['sec'] = round(time.time() - t1, 1)
            with open(fout, 'a', encoding='utf-8') as fh:
                fh.write(json.dumps(L.jclean(rec)) + '\n')
            print(f"  {which} Lb {Lb:.4e}: crossing {p['crossing']}, M_WR/m_R {x}, Lb/M_WR {rec['Lb_over_MWR']}, "
                  f"minV {ff['minV']:.3e}, second {ff.get('second')}, D5 strict {ff.get('isD5_strict')}, "
                  f"D5 up to doublets {ff.get('D5_up_to_doublets')} -> {rec['order_word']}, {rec['scale_word']} "
                  f"({rec['sec']} s)", flush=True)
print(f'done in {time.time() - T0:.0f} s', flush=True)
