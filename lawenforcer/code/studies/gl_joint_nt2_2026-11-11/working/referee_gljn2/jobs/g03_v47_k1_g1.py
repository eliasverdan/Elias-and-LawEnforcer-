# Referee job g03 (Q3): V4-V7 at K1 by a route that is not the builder's function.
# Own steps: (1) y_t(m_R) from the two-loop SM run at the varied (M_t, alpha_s) and at the central values, both at
# K1's V0 lambda(m_R) (own matching of job g01); delta = the difference. (2) The amplitude a re-solved for
# RG(a) = delta by an own secant iteration on GL-HE's fixed point (HE.fixed_point; not gljn2_eng.solve_delta, not
# brentq). (3) The engine's runs at the solved boundary, then the referee's own matching (rg2_lib.matching: own GW
# point, plane, tree exchange, thresholds, dK1) and the own SM read-out at the varied (M_t, alpha_s).
# Order: V6, V7 (the extremes), then V4, V5. Then one reading that the builder's V6/V7 do not contain: alpha_s also
# moves the Pati-Salam colour coupling g_4(m_R) = g_3(m_R); V6 repeated with g_4(m_R) scaled by the SM ratio.
import math, json, time, importlib
import rg2_lib as RL2
importlib.reload(RL2)
G = RL2.G
t00 = time.time()
d = RL2.stored('S2_c1_it1.json'); fb = d['final_boundary']
mg = RL2.stored('M_c1_it1.json')
p = fb['p']; bhat = np.array(fb['bhat'], float); a0 = fb['a']; y0 = fb['y']; s0 = fb['s']
MT0, ALS0 = 172.57, 0.1180
out = dict(base=dict(a=a0, y=y0, s=s0))


def solve_for(delta, ys0, log):
    """secant on a: RG(a) on the fixed point (y, s) equals delta."""
    hist = []

    def F(a, ys):
        lf, r = HE.fixed_point(R, HE.c0_L1(R, p, a * bhat), 1, ys[0], ys[1], tol=1e-11)
        if lf is None:
            raise RuntimeError('fixed point failed at a %r: %r' % (a, r))
        hist.append((a, lf['RG'] - delta))
        return lf['RG'] - delta, (lf['y'], lf['s'])
    f0, ys = F(a0, ys0)
    a1 = a0 - f0 / 0.2485
    f1, ys = F(a1, ys)
    aa, ff = [a0, a1], [f0, f1]
    for it in range(10):
        if abs(ff[-1]) < 3e-12:
            break
        an = aa[-1] - ff[-1] * (aa[-1] - aa[-2]) / (ff[-1] - ff[-2])
        fn, ys = F(an, ys)
        aa.append(an); ff.append(fn)
    return aa[-1], ys, ff[-1], hist


def one(name, Mt, als, g4_scale=None):
    t0 = time.time()
    RL2.restore(); st = RL2.setting(d['f_in'])
    if g4_scale is not None:
        g0 = dict(st.g0); g0['4'] = g0['4'] * g4_scale
        HE.ST = G.Setting(st.fm, st.pat, g0=g0)
    lam0 = CTX['lam_V0']
    smc = RL2.sm_side(lam0, HE.ST.mend, MT0, ALS0); smv = RL2.sm_side(lam0, HE.ST.mend, Mt, als)
    delta = smv['yt'] - smc['yt']
    a, ys, res, hist = solve_for(delta, (y0, s0), log)
    r = HE.evaluate(R, HE.c0_L1(R, p, a * bhat), ys[0], ys[1], want_gw=True)
    m = RL2.matching(R, r, sig=1, conv='M1', modes=('proj',), Mt=Mt, als=als)
    mm = m['modes']['proj']
    mc = RL2.sm_side(mm['lam_dK1'], HE.ST.mend, MT0, ALS0)
    ent = dict(Mt=Mt, als=als, g4_scale=g4_scale, delta_yt=delta, yt_central=smc['yt'], Mh_SM_side_only=smv['Mh'], a=a,
               y=ys[0], s=ys[1], RG_minus_delta=res, n_fp=len(hist), k=m['k'], B=m['B'], lam_dK1=mm['lam_dK1'],
               Mh=mm['Mh_dK1'], Mh_noK1=mm['Mh'], Mh_central_SM=mc['Mh'], long_lived=mm['sm']['long_lived'],
               margin=mm['sm']['margin_min'], RG_fit=m['RG'], sec=round(time.time() - t0, 1))
    b = mg['V'].get(name[:2], {})
    log(f"{name} (M_t {Mt:.2f}, alpha_s {als:.4f}, g4 x {g4_scale}): delta y_t {delta:+.6f} (builder {b.get('delta_yt')}); "
        f"SM side alone {smv['Mh']:.4f}; own secant a {a:.8f} (builder {b.get('a')}) in {len(hist)} fixed points, RG - delta "
        f"{res:+.1e}; k {m['k']:.6f}; own matching M_h {mm['Mh_dK1']:.6f} (builder {b.get('Mh')}); long-lived "
        f"{mm['sm']['long_lived']} margin {mm['sm']['margin_min']:.4f} [{time.time() - t0:.0f} s]")
    out[name] = ent
    return ent


try:
    RL2.restore(); RL2.setting(d['f_in'])
    if 'k1' in CTX and 'lam_V0' not in CTX:
        CTX['lam_V0'] = CTX['k1']['M']['M1']['modes']['proj']['lam_dK1']
    if 'lam_V0' not in CTX:
        r = HE.evaluate(R, RL2.boundary(R, fb), y0, s0, want_gw=True)
        CTX['lam_V0'] = RL2.matching(R, r, modes=('proj',))['modes']['proj']['lam_dK1']
    log('V0 lambda(m_R) with dK1 (own):', CTX['lam_V0'], ' builder:', mg['V']['V0']['lam'], ' engine YT', HE.YT,
        ' y_t(m_R) of the SM run at central inputs', RL2.sm_side(CTX['lam_V0'], HE.ST.mend)['yt'])
    one('V6', MT0, ALS0 + 0.0009)
    RL2.dump(OUT / f'g03_v47_k1_part1_run{RUN}.json', out)
    one('V7', MT0, ALS0 - 0.0009)
    RL2.dump(OUT / f'g03_v47_k1_part2_run{RUN}.json', out)
    one('V4', MT0 + 0.30, ALS0)
    one('V5', MT0 - 0.30, ALS0)
    RL2.dump(OUT / f'g03_v47_k1_part3_run{RUN}.json', out)
    # the reading with g_4(m_R) moved with alpha_s: ratio of g_3(m_R) of the two SM runs
    lam0 = CTX['lam_V0']
    l_c = RL2.sm_side(lam0, MR := HE.MR, MT0, ALS0)['lMt']
    g3c = RL2.sm_run(l_c, MT0, ALS0, MR).y[2, -1]
    for nm, als in (('V6g', ALS0 + 0.0009), ('V7g', ALS0 - 0.0009)):
        l_v = RL2.sm_side(lam0, MR, MT0, als)['lMt']
        g3v = RL2.sm_run(l_v, MT0, als, MR).y[2, -1]
        log(f'{nm}: g_3(m_R) of the SM run {g3v:.6f} against central {g3c:.6f} (ratio {g3v / g3c:.6f}); engine g_4(m_R) '
            f'{RL2.gr.G0["4"]:.6f}')
        one(nm, MT0, als, g4_scale=g3v / g3c)
        RL2.dump(OUT / f'g03_v47_k1_{nm}_run{RUN}.json', out)
    RL2.dump(OUT / f'g03_v47_k1_run{RUN}.json', out)
finally:
    RL2.restore()
log(f'g03 done in {time.time() - t00:.0f} s')
