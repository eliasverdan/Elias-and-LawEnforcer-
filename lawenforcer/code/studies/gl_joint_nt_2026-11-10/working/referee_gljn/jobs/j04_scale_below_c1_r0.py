"""Referee job 4 (Q2): the scale variation of job 2 continued below m_R (the engine's one-loop running integrated
downwards from m_R, for this test only), and the same variation with the GW coefficient B recomputed at mu'
(own_AB at c(mu'), g(mu'), Yukawas(mu')) instead of held at mu*. Also X5 and A-like checks are not done here."""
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
    below = RL_.run_below(R, r, x_min=0.45)
    # consistency of the continued run at m_R
    g1, f1 = R.hs.unpack(below[0].sol(math.log(RL_.MR))); g0, f0 = R.hs.unpack(r['su'].sol(math.log(RL_.MR)))
    log(f"continued run at m_R: dg {max(abs(g1[k] - g0[k]) for k in g0):.2e} dc "
        f"{float(np.abs(below[1].sol(math.log(RL_.MR)) - r['c_m']).max()):.2e}")
    for x in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3):
        t = math.log(x * RL_.MR)
        om = RL_.own_matching(R, r, t=t, log=log, below=below, modes=('proj',))
        pl = om['plane']; e = om['modes']['proj']
        # B recomputed at mu' (one-loop sum with the couplings at mu'), v held
        ab = RL_.own_AB(R, om['_c'], om['_g'], om['_fam'])
        lam_B = 4 * (pl['Lh'] - (pl['K'] + e['dK1']) ** 2 / (4 * ab['B'])) + om['tree']['dl'] + e['dl_1loop']
        mh_B = RL_.mh_of(lam_B, om['mu'])[0]
        ent = dict(x=x, lam_h=om['lam_h'], Lh=pl['Lh'], K=pl['K'], lD=pl['lD'], dK1=e['dK1'], dl1=e['dl_1loop'],
                   lam=e['lam_dK1'], Mh_dK1=e['Mh_dK1'], Mh_noK1=e['Mh'], B_at_mu=ab['B'], lam_Bmu=lam_B, Mh_dK1_Bmu=mh_B,
                   yuk=om['yuk_own'])
        log(f"   x {x:.2f}: K+dK1 {pl['K'] + e['dK1']:.8f} lD {pl['lD']:+.6f} lam {e['lam_dK1']:+.7f} Mh_dK1 {e['Mh_dK1']} | "
            f"B(mu') {ab['B']:.6e} lam {lam_B:+.7f} Mh_dK1 {mh_B}")
        out['points'].append(ent)
finally:
    RL_.restore()
RL_.dump(OUT / f'j04_scale_below_c1_run{RUN}.json', out)
