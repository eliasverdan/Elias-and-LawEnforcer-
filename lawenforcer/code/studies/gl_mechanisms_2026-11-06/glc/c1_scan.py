"""Test GL-C, C1 (decisive; protocol working/GLC_PROTOCOL.txt s.2): the strong-coupling limit on the Lambda_b grid,
convergence in lambda_N, windows, K-conditions (B, spherical Hessian). Direction checks: c1_direction.py.
Usage: python c1_scan.py <worker> <nworkers> > c1_scan_w<worker>_run<N>_output.txt ; writes c1_scan_out/worker<k>.json.
The verdict rule and tables are applied by c1_merge.py."""
import sys, math, json, time
import numpy as np
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
import glc_common as G

H = G.assert_frozen()
print('frozen protocol prefix sha256', H, flush=True)
t0 = time.time()
m = G.Model(npts=44)
w = m.w
LBS = [2e15 * 50 ** (k / 32) for k in range(33)]
LNS = [30.0, 1e2, 1e3, 1e4]
CASES = [(fm, p) for fm in (1e-5, 0.3, 0.4, 0.5, 0.5681) for p in ('S', 'H', 'D')]
WK, NW = int(sys.argv[1]), int(sys.argv[2])
CASES = [cs for i, cs in enumerate(CASES) if i % NW == WK]
tR = math.log(G.MR)


def gw_point(su, Lb, lN):
    sd = m.run_down_1L(su, lN * w.cN, Lb, tR)
    r = m.gw_method1(sd, su)
    if r is not None and 'MWR' in r:
        out = dict(crossing=True, mustar=r['mustar'], A=r['A'], B=r['B'], v=r['v'], MWR=r['MWR'], scalar_min=r['scalar_min'])
        out['sph_hess_min'] = m.sph_hess_min(r['cs'])
        out['_cs'] = r['cs']
        return out
    # extended convention: method 2 at mu = m_R
    r2 = m.gw_method2(sd, su, tR)
    return dict(crossing=False, MWR_ext=r2['MWR'], v_ext=r2['v'], lam_mR=r2['lam'], B_mR=r2['B'])


def MWR_any(rec):
    return rec['MWR'] if rec['crossing'] else rec['MWR_ext']


res = []
for (fm, pat) in CASES:
    su = m.run_up(G.fam0_of(fm, pat), 2.435e18)
    case = dict(fmax=fm, pattern=pat, points=[])
    for Lb in LBS:
        pt = dict(Lb=Lb)
        for lN in LNS:
            r = gw_point(su, Lb, lN)
            r.pop('_cs', None)
            pt[str(lN)] = r
        lim = pt['10000.0']
        if lim['crossing'] and pt['1000.0']['crossing']:
            pt['conv_1e4_1e3'] = lim['MWR'] / pt['1000.0']['MWR'] - 1
        if pt['1000.0']['crossing'] and pt['100.0']['crossing']:
            pt['conv_1e3_1e2'] = pt['1000.0']['MWR'] / pt['100.0']['MWR'] - 1
        if pt['100.0']['crossing'] and pt['30.0']['crossing']:
            pt['conv_1e2_30'] = pt['100.0']['MWR'] / pt['30.0']['MWR'] - 1
        if lim['crossing']:
            pt['Lb_over_MWR'] = Lb / lim['MWR']
        case['points'].append(pt)
    # windows at the limit
    def lnM(lnL):
        return math.log(MWR_any(gw_point(su, math.exp(lnL), 1e4)))
    lo, hi = math.log(LBS[0]), math.log(LBS[-1])
    w_ = {}
    try:
        w_['L_hi'] = math.exp(brentq(lambda x: lnM(x) - math.log(G.BAND[1]), lo, hi, xtol=1e-4))
    except ValueError:
        w_['L_hi'] = None
    # mu* = m_R edge: find the smallest Lb with a crossing (bisection on the crossing indicator)
    cross = [p['Lb'] for p in case['points'] if p['10000.0']['crossing']]
    if cross:
        a_ = math.log(min(cross)); idx = [p['Lb'] for p in case['points']].index(min(cross))
        b_ = math.log(case['points'][idx - 1]['Lb']) if idx > 0 else lo
        if idx > 0:
            for _ in range(40):
                mid = 0.5 * (a_ + b_)
                if gw_point(su, math.exp(mid), 1e4)['crossing']:
                    a_ = mid
                else:
                    b_ = mid
                if abs(a_ - b_) < 1e-5:
                    break
        L_cross = math.exp(a_)
    else:
        L_cross = None
    w_['L_cross'] = L_cross
    try:
        L06 = math.exp(brentq(lambda x: lnM(x) - math.log(G.BAND[0]), lo, hi, xtol=1e-4))
    except ValueError:
        L06 = None
    w_['L_0.6'] = L06
    # M1 window lower edge: larger of the crossing edge and the 0.6 m_R edge (if the latter is in the crossing region)
    if L_cross is not None:
        r_edge = gw_point(su, L_cross * (1 + 1e-6), 1e4)
        w_['MWR_at_L_cross'] = MWR_any(r_edge)
        if r_edge['crossing'] and r_edge['MWR'] < G.BAND[0] and L06 is not None:
            w_['L_lo_M1'] = L06
        else:
            w_['L_lo_M1'] = L_cross
    else:
        w_['L_lo_M1'] = None
    w_['L_lo_ext'] = L06 if (L06 is not None and (L_cross is None or L06 <= L_cross)) else w_['L_lo_M1']
    if w_['L_hi'] and w_['L_lo_M1'] and w_['L_hi'] > w_['L_lo_M1']:
        w_['L_c'] = math.sqrt(w_['L_hi'] * w_['L_lo_M1'])
        rc = gw_point(su, w_['L_c'], 1e4); w_['MWR_at_L_c'] = MWR_any(rc); w_['crossing_at_L_c'] = rc['crossing']
    else:
        w_['L_c'] = None
    case['window'] = w_
    res.append(case)
    conv = [abs(p['conv_1e4_1e3']) for p in case['points'] if 'conv_1e4_1e3' in p]
    print(f"case f {fm:g} {pat}: crossings at {len(conv)}/33 grid points; max |M(1e4)/M(1e3)-1| {max(conv) if conv else float('nan'):.2e}; "
          f"window M1 [{w_['L_lo_M1'] or float('nan'):.4e}, {w_['L_hi'] or float('nan'):.4e}], ext lower {w_['L_lo_ext'] or float('nan'):.4e}, "
          f"crossing edge {w_['L_cross'] or float('nan'):.4e} (M_WR there {w_.get('MWR_at_L_cross', float('nan')):.4e}); "
          f"{time.time() - t0:.0f} s", flush=True)

(G.HERE / 'c1_scan_out').mkdir(exist_ok=True)
json.dump(dict(protocol_sha256=H, worker=WK, nworkers=NW, cases=res), open(G.HERE / 'c1_scan_out' / f'worker{WK}.json', 'w'),
          indent=1, default=float)
print(f'worker {WK} done in {time.time() - t0:.0f} s')
