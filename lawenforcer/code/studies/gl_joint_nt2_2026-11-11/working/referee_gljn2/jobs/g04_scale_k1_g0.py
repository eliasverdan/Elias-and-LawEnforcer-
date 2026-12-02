# Referee job g04 (Q7): the two matching-scale rows at K1 with own code (rg2_lib pieces), x = mu'/m_R in
# (0.5, 0.7, 1, 1.5, 2, 2.2, 2.5): plane, tree exchange, thresholds and dK1 at mu' with the GW point's v held;
# lambda with the GW point's B ("B held") and with the one-loop B recomputed from the couplings at mu' ("B at mu'").
# Below m_R the engine's one-loop running is continued downwards by the referee's own call of the engine's beta
# functions (hs.run_up integrated from m_R down; FastBeta for the quartics), as the first referee did.
import math, json, time, importlib
import rg2_lib as RL2
importlib.reload(RL2)
from scipy.integrate import solve_ivp
t0 = time.time()
d = RL2.stored('S2_c1_it1.json'); fb = d['final_boundary']
mg = RL2.stored('M_c1_it1.json')
RL2.restore(); st = RL2.setting(d['f_in'])
try:
    r = HE.evaluate(R, RL2.boundary(R, fb), fb['y'], fb['s'], want_gw=True)
    gw = RL2.gw_own(R, r)
    Bg = gw['M1']['B']; v = gw['M1']['v']
    hs = R.hs
    tm = math.log(st.mend)
    g_m, fam_m = hs.unpack(r['su'].sol(tm))
    su_dn = hs.run_up(st.fm, st.pat, fam_m[2]['y'], fam_m[2]['s'], 0.45 * st.mend, g0=st.g0, mR=st.mend)
    sc_dn = solve_ivp(lambda t, c: hs.FB.beta(c, su_dn.sol(t)), (tm, math.log(0.45 * st.mend)),
                      np.asarray(r['c_m'], float), method='RK45', rtol=1e-9, atol=1e-13, dense_output=True)
    log('continuation below m_R: couplings at m_R from the down-run start equal the up-run:',
        float(np.abs(su_dn.sol(tm) - r['su'].sol(tm)).max()))
    tab = []
    for x in (0.5, 0.7, 1.0, 1.5, 2.0, 2.2, 2.5):
        t = math.log(x * st.mend); mu = math.exp(t)
        if x < 1.0:
            c = sc_dn.sol(t); g, fam = hs.unpack(su_dn.sol(t))
        else:
            c = r['sd'].sol(t); g, fam = hs.unpack(r['su'].sol(t))
        li = RL2.light_own(R, c, 1)
        pl = RL2.plane_own(R, c, li['r'], li['Vpp'])
        tr = RL2.tree_own(R, c, li['r'], li['lam_h'], li['Vpp'])
        W = RL2.Loop(R, c, g, fam, v, li['r'], li['lam_h'], mu)
        d1, _ = W.thresholds('proj'); k1, _ = W.dK1('proj')
        dk = float(k1.sum()); dl = float(d1.sum())
        A2, B2, _ = RL2.AB(R, c, g, fam)
        lam_held = 4 * (pl['Lh'] - (pl['K'] + dk) ** 2 / (4 * Bg)) + tr['dl'] + dl
        lam_mu = 4 * (pl['Lh'] - (pl['K'] + dk) ** 2 / (4 * B2)) + tr['dl'] + dl
        mh_h = RL2.sm_side(lam_held, mu); mh_m = RL2.sm_side(lam_mu, mu)
        ent = dict(x=x, K=pl['K'], Lh=pl['Lh'], dK1=dk, dl=dl, tree=tr['dl'], B_mu=B2, lam_held=lam_held, lam_mu=lam_mu,
                   Mh_B_held=mh_h.get('Mh'), Mh_B_mu=mh_m.get('Mh'), ll_held=mh_h.get('long_lived'),
                   ll_mu=mh_m.get('long_lived'), counts=W.counts, deg=li['deg'])
        tab.append(ent)
        log(f"x {x:.2f}: K {pl['K']:.7f} Lh {pl['Lh']:.7f} dK1 {dk:+.5e} dl {dl:+.4e} B(mu') {B2:.5e} | M_h B held "
            f"{ent['Mh_B_held']} | B at mu' {ent['Mh_B_mu']} (long-lived {ent['ll_mu']}) counts {W.counts} deg {li['deg']}")
    bt = {round(q['x'], 2): q for q in mg['scale']}
    for e in tab:
        b = bt.get(round(e['x'], 2))
        if b:
            log(f"   x {e['x']}: own minus builder: B held {e['Mh_B_held'] - b['Mh_B_held']:+.5f}, B at mu' "
                f"{e['Mh_B_mu'] - b['Mh_B_mu']:+.5f}")
    RL2.dump(OUT / f'g04_scale_k1_run{RUN}.json', dict(tab=tab, B_gw=Bg, v=v))
finally:
    RL2.restore()
log(f'g04 done in {time.time() - t0:.0f} s')
