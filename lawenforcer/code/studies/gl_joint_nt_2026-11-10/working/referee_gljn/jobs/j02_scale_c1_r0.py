"""Referee job 2 (Q2): the matching at C1 evaluated at other scales mu' above m_R (the engine's own runs give
c(mu'), g(mu'), the Yukawas at mu'); lambda(mu') is converted to M_h with the two-loop SM from mu'. A complete one-loop
matching would give the same M_h at every mu' up to two-loop terms. B and v of the GW point are held."""
import importlib, math
import ref_lib as RL_
importlib.reload(RL_)

d = RL_.stored(1, 1); fb = d['final_boundary']
st = RL_.my_setting(d['f_in'])
c0 = RL_.boundary(R, fb)
out = dict(points=[])
try:
    r = HE.evaluate(R, c0, fb['y'], fb['s'], want_gw=True)
    gw = r['gw']
    log(f"GW {gw['conv']} mu* {gw['mu_e']:.6e} v {gw['v']:.6e} B {gw['B']:.6e}")
    for x in (1.0, gw['mu_e'] / RL_.MR, 1.25, 1.5, 2.0, 3.0, 5.0):
        om = RL_.own_matching(R, r, t=math.log(x * RL_.MR), log=log)
        pl = om['plane']
        ent = dict(x=x, mu=om['mu'], lam_h=om['lam_h'], Lh=pl['Lh'], K=pl['K'], lD=pl['lD'], tree=om['tree']['dl'],
                   yuk=om['yuk_own'], modes=om['modes'])
        for mode in ('proj', 'exact'):
            e = om['modes'][mode]
            log(f"   x {x:.4f} {mode}: K+dK1 {pl['K'] + e['dK1']:.8f} (K {pl['K']:.8f}) 4Lh+dl1 "
                f"{4 * pl['Lh'] + e['dl_1loop']:.8f} lam {e['lam_dK1']:+.7f} Mh_dK1 {e['Mh_dK1']}")
        out['points'].append(ent)
finally:
    RL_.restore()
RL_.dump(OUT / f'j02_scale_c1_run{RUN}.json', out)
