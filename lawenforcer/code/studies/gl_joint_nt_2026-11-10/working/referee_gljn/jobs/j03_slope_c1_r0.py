"""Referee job 3 (Q2, Q3, Q4): how M_h at C1 moves with the top-Yukawa target of the third-family fit. The amplitude a
is re-solved (own root finder on GL-HE's fixed point) for RG = delta instead of RG = 0, i.e. for a top Yukawa of the
light state y_t = YT + delta at m_R; then the matching (engine's functions and the test's dK1; own exact variant)."""
import importlib, math
from scipy.optimize import brentq
import ref_lib as RL_
importlib.reload(RL_)
import gljn_eng as EN

d = RL_.stored(1, 1); fb = d['final_boundary']
st = RL_.my_setting(d['f_in'])
p = fb['p']; bhat = np.array(fb['bhat'], float); sig = 1
out = dict(points=[])


def solve_for(delta, a0, y0, s0, lo=0.96, hi=1.04):
    last = {}

    def F(a):
        stt = last.get('ys', (y0, s0))
        lf, r = HE.fixed_point(R, HE.c0_L1(R, p, a * bhat), sig, *stt, tol=1e-11)
        if lf is None:
            lf, r = HE.fixed_point(R, HE.c0_L1(R, p, a * bhat), sig, y0, s0, tol=1e-11)
        if lf is None:
            raise ValueError(r)
        last['ys'] = (lf['y'], lf['s'])
        return lf['RG'] - delta
    a = brentq(F, lo * a0, hi * a0, xtol=1e-10, rtol=1e-12)
    lf, r = HE.fixed_point(R, HE.c0_L1(R, p, a * bhat), sig, *last['ys'], tol=1e-11)
    return a, lf['y'], lf['s'], lf['RG']


try:
    for delta in (0.0, 0.0011, 0.002, -0.002):
        a, y, s, RG = solve_for(delta, fb['a'], fb['y'], fb['s'])
        c0 = HE.c0_L1(R, p, a * bhat)
        base = HE.full_record(R, c0, sig, y, s, 'ref', do_order=False, do_iv=False)
        mt = base['match']
        r = HE.evaluate(R, c0, y, s, want_gw=True)
        lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
        dk = EN.dk1(R, r, lf, mt['lam_mR'], mt['K'], st)
        om = RL_.own_matching(R, r)
        ent = dict(delta=delta, a=a, y=y, s=s, RG=RG, k=base['MWR_over_mR'], v=base['GW']['v'], conv=base['GW']['conv'],
                   Mh=mt['Mh'], Mh_dK1=dk['Mh_dK1'], lam=mt['lam_mR'], lam_dK1=dk['lam_dK1'],
                   own_proj=om['modes']['proj']['Mh_dK1'], own_exact=om['modes']['exact']['Mh_dK1'], tb=lf['tb'])
        log(f"delta {delta:+.4f}: a {a:.8f} y {y:.8f} s {s:.8f} RG {RG:+.3e} k {ent['k']:.6f} Mh {mt['Mh']:.5f} "
            f"Mh_dK1 {dk['Mh_dK1']:.5f} own proj {ent['own_proj']:.5f} exact {ent['own_exact']:.5f}")
        out['points'].append(ent)
finally:
    RL_.restore()
RL_.dump(OUT / f'j03_slope_c1_run{RUN}.json', out)
