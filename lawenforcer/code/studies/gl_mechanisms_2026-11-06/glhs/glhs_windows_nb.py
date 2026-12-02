"""Test GL-HS: the decoupled boundaries' own strong-limit windows (protocol s.2.11; asserts the frozen prefix hash).
For each MAIN case and boundary (rho, s_b) in {(0.3, 0.5), (1, 0.5)}: GL-W's window rule (glw_lib.windows_at_limit,
re-implemented for a general boundary) at lambda_N = 1e4 with the reference fit F(0.8) (y, |s|) at m_R: the grid
Lambda_b = 2e14 x 100^(k/24), k = 0..24; L_hi where M_WR = 1.7 m_R (brentq in ln Lambda_b, xtol 1e-4); L_cross by
bisection to 1e-5; L_0.6; L_lo^M1; L_c = sqrt(L_lo^M1 L_hi). Secondary points: LO = L_lo^M1 x 1.001, L_c,
HI = L_hi (GL-W's convention). Usage: python glhs_windows_nb.py -> glhs_windows_nb.json,
glhs_windows_nb_run<N>_output.txt"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import brentq
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glhs_lib as G
FROZEN = G.assert_frozen()
gr = G.gr
hs = G.HS(); ev = G.Evaluator(hs)
F8 = gr.fit_F(0.8); Y8, S8 = F8['y'], abs(F8['s'])
LBS = [2e14 * 100 ** (k / 24) for k in range(25)]
MAIN = [(1e-05, 'H'), (0.4, 'D'), (0.5681, 'D'), (0.5681, 'S')]
CFGS = [(0.3, 0.5)]          # (1, 0.5) shares its trajectory (K6); checked point by point in glhs_run.py SEC
print(f'frozen {FROZEN[:16]}; reference F(0.8) y {Y8:.6f} |s| {S8:.6f}', flush=True)


def point(st, Lb, cfg):
    r = ev.at(st, Lb, cfg, Y8, S8, want_gw=True)
    if not r['adm']:
        return None
    return r['gw']


rows = []
T0 = time.time()
for case in MAIN:
    st = G.Setting(case[0], case[1])
    for cfg in CFGS:
        adm = [Lb for Lb in LBS if hs.admissible(ev.up(st, Y8, S8), Lb)]
        recs = []
        for Lb in adm:
            g = point(st, Lb, cfg)
            recs.append(dict(Lb=Lb, conv=g['conv'], MWR=g['MWR'], B=g['B'], mu_e=g['mu_e']))
        w = {}
        lo, hi = math.log(adm[0]), math.log(adm[-1])

        def lnM(x):
            g = point(st, math.exp(x), cfg)
            if g is None or g['MWR'] is None:
                raise ValueError('no M_WR')
            return math.log(g['MWR'])
        for nm, target in (('L_hi', G.BAND[1]), ('L_06', G.BAND[0])):
            try:
                w[nm] = math.exp(brentq(lambda x: lnM(x) - math.log(target), lo, hi, xtol=1e-4))
            except ValueError:
                w[nm] = None
        cross = [r['Lb'] for r in recs if r['conv'] == 'M1']
        if cross:
            Lmin = min(cross); idx = adm.index(Lmin); a_ = math.log(Lmin)
            if idx > 0:
                b_ = math.log(adm[idx - 1])
                for _ in range(60):
                    mid = 0.5 * (a_ + b_)
                    if point(st, math.exp(mid), cfg)['conv'] == 'M1':
                        a_ = mid
                    else:
                        b_ = mid
                    if abs(a_ - b_) < 1e-5:
                        break
            w['L_cross'] = math.exp(a_)
            ge = point(st, w['L_cross'] * (1 + 1e-6), cfg)
            w['MWR_at_L_cross'] = ge['MWR']
            w['L_lo_M1'] = w['L_06'] if (ge['conv'] == 'M1' and ge['MWR'] < G.BAND[0] and w['L_06']) else w['L_cross']
        else:
            w['L_cross'] = None; w['L_lo_M1'] = None
        pts = []
        if w.get('L_hi') and w.get('L_lo_M1') and w['L_hi'] > w['L_lo_M1']:
            w['L_c'] = math.sqrt(w['L_hi'] * w['L_lo_M1'])
            pts = [('LO', w['L_lo_M1'] * 1.001), ('Lc', w['L_c']), ('HI', w['L_hi'])]
        else:
            w['L_c'] = None
        rows.append(dict(case=list(case), cfg=list(cfg), window=w, points=pts, grid=recs))
        print(f'{case} cfg {cfg}: window {w} -> points {pts} ({time.time() - T0:.0f} s)', flush=True)
json.dump(G.clean(dict(protocol_sha256=FROZEN, reference=dict(y=Y8, s=S8), secondary=rows)),
          open(HERE / 'glhs_windows_nb.json', 'w'), indent=1)
print(f'done {time.time() - T0:.0f} s', flush=True)
