"""Referee job 4.5 (Q11): the trend of M_h (with dK1) with f_3 on A's boundary family, at two more values of f_3
(families 1 and 2 as at C1): the amplitude and (y, s) re-solved, then the matching. No ORDER, no (iv) (cut): a reading
of N1 and N3 only. f_3 = 0.026 (the smallest admitted fit of S1), 0.15 and 0.24 (an admitted fit of S1)."""
import importlib, math
from scipy.optimize import brentq
import ref_lib as RL_
importlib.reload(RL_)
import gljn_eng as EN

d = RL_.stored(1, 1); fb = d['final_boundary']
p = fb['p']; bhat = np.array(fb['bhat'], float); sig = 1
out = dict(points=[])


def solve_amp(a0, y0, s0, lo, hi):
    last = {}

    def F(a):
        stt = last.get('ys', (y0, s0))
        lf, r = HE.fixed_point(R, HE.c0_L1(R, p, a * bhat), sig, *stt, tol=1e-11)
        if lf is None:
            lf, r = HE.fixed_point(R, HE.c0_L1(R, p, a * bhat), sig, y0, s0, tol=1e-11)
        if lf is None:
            raise ValueError(r)
        last['ys'] = (lf['y'], lf['s'])
        return lf['RG']
    fa, fb_ = F(lo * a0), F(hi * a0)
    if fa * fb_ > 0:
        return None
    a = brentq(F, lo * a0, hi * a0, xtol=1e-10, rtol=1e-12)
    lf, r = HE.fixed_point(R, HE.c0_L1(R, p, a * bhat), sig, *last['ys'], tol=1e-11)
    return a, lf['y'], lf['s'], lf['RG']


try:
    for f3, a0, y0, s0 in ((0.026, 0.8119, 0.5128, 0.006668), (0.15, 0.83, 0.515, 0.0066), (0.24, 0.87, 0.518, 0.0064)):
        st = RL_.my_setting([d['f_in'][0], d['f_in'][1], f3])
        sol = solve_amp(a0, y0, s0, 0.85, 1.2)
        if sol is None:
            log(f'f3 {f3}: no bracket'); out['points'].append(dict(f3=f3, fail='nobracket')); continue
        a, y, s, RG = sol
        c0 = HE.c0_L1(R, p, a * bhat)
        base = HE.full_record(R, c0, sig, y, s, 'ref', do_order=False, do_iv=False)
        mt = base['match']
        r = HE.evaluate(R, c0, y, s, want_gw=True)
        lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
        dk = EN.dk1(R, r, lf, mt['lam_mR'], mt['K'], st)
        ent = dict(f3=f3, a=a, y=y, s=s, RG=RG, conv=base['GW']['conv'], k=base['MWR_over_mR'], v=base['GW']['v'],
                   band=base['band'], S3=base['S3'], Mh=mt['Mh'], Mh_dK1=dk['Mh_dK1'], long_lived=dk['long_lived'],
                   Lh_min=base.get('Lh_min'), B=base['GW']['B'])
        log(f"f3 {f3}: a {a:.6f} y {y:.6f} s {s:.6f} RG {RG:+.2e} GW {ent['conv']} k {ent['k']:.6f} v {ent['v']:.6e} band "
            f"{ent['band']} S3 {ent['S3']} Mh {mt['Mh']:.4f} Mh_dK1 {dk['Mh_dK1']:.4f} long-lived {dk['long_lived']}")
        out['points'].append(ent)
finally:
    RL_.restore()
RL_.dump(OUT / f'j045_trend_run{RUN}.json', out)
