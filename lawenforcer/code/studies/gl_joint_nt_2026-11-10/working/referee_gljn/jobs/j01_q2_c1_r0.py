"""Referee job 1 (Q2, Q3, Q5): the matching at C1's final boundary (out/S2_c1_it1.json) through the engine's own
functions (reproduction) and with ref_lib's own read-outs; GW conventions; the top-mass dependence of the SM side."""
import importlib, math, json
import ref_lib as RL_
importlib.reload(RL_)
import gljn_eng as EN            # the test's read-outs, imported read-only, for the reproduction only

d = RL_.stored(1, 1); fb = d['final_boundary']; fin = d['final']
st = RL_.my_setting(d['f_in'])
log(f'setting fm {st.fm} pat {st.pat} PATS {RL_.gr.PATS[st.pat]}')
c0 = RL_.boundary(R, fb)
y, s, sig = fb['y'], fb['s'], 1
out = dict(f_in=d['f_in'], a=fb['a'], y=y, s=s)
try:
    # ---- reproduction through the engine's and the test's functions
    base = HE.full_record(R, c0, sig, y, s, 'ref', do_order=False, do_iv=False)
    mt = base['match']
    log(f"engine: GW {base['GW']['conv']} k {base['MWR_over_mR']:.9f} v {base['GW']['v']:.9e} B {base['GW']['B']:.9e} "
        f"S3 {base['S3']} RG {base['RG']:+.3e}")
    log(f"engine: Lam_h {mt['Lam_h']:.10f} K {mt['K']:.10f} two_field {mt['two_field']:+.9f} dl_mf {mt['dl_mf']:+.3e} "
        f"dl_1loop {mt['dl_1loop']:+.9e} lam {mt['lam_mR']:+.9f} Mh {mt['Mh']:.6f}")
    log(f"stored: Lam_h {fin['base']['match']['Lam_h']:.10f} K {fin['base']['match']['K']:.10f} lam "
        f"{fin['base']['match']['lam_mR']:+.9f} Mh {fin['Mh']:.6f} Mh_dK1 {fin['Mh_dK1']:.6f}")
    r = HE.evaluate(R, c0, y, s, want_gw=True)
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
    dk = EN.dk1(R, r, lf, mt['lam_mR'], mt['K'], st)
    log(f"test's dK1: {dk['dK1']:+.9e} ({dk['dK1_over_K']:+.5f} K) lam {dk['lam_dK1']:+.9f} Mh_dK1 {dk['Mh_dK1']:.6f}")
    out['engine'] = dict(GW=base['GW'], k=base['MWR_over_mR'], match=mt, dk1=dk, RG=base['RG'], S3=base['S3'])
    # ---- the running: the three Majorana couplings at m_R, mu_e, Lambda_b
    g_m, fam_m = R.hs.unpack(r['su'].sol(math.log(st.mend)))
    g_b, fam_b = R.hs.unpack(r['su'].sol(math.log(HE.LB)))
    gw = r['gw']
    out['fam_mR'] = fam_m; out['fam_mue'] = gw['fam']; out['fam_Lb'] = fam_b; out['g_mR'] = g_m; out['g_mue'] = gw['g']
    log(f"f at m_R {[c['f'] for c in fam_m]} | at mu_e {[c['f'] for c in gw['fam']]} | at Lb {[c['f'] for c in fam_b]}")
    log(f"y, s family 3 at m_R {fam_m[2]['y']:.8f} {fam_m[2]['s']:.8f}; families 1, 2: "
        f"{[(c['y'], c['s']) for c in fam_m[:2]]}")
    # ---- own GW: A, B, v at mu* (M1) and in the extended convention at m_R
    ab_e = RL_.own_AB(R, gw['c_e'], gw['g'], gw['fam'])
    v_M1 = gw['mu_e'] * math.exp(-(ab_e['lam'] + ab_e['A']) / (2 * ab_e['B']) - 0.25)
    ab_m = RL_.own_AB(R, r['c_m'], g_m, fam_m)
    v_EXT = st.mend * math.exp(-(ab_m['lam'] + ab_m['A']) / (2 * ab_m['B']) - 0.25)
    MWR = lambda v, g: g['R'] * v / math.sqrt(2)
    log(f"own GW at mu* {gw['mu_e']:.6e}: lam_D5 {ab_e['lam']:+.3e} A {ab_e['A']:+.9f} B {ab_e['B']:.9e} (S {ab_e['BS']:.4e} "
        f"V {ab_e['BV']:.4e} F {ab_e['BF']:.4e}) v {v_M1:.9e} MWR/mR {MWR(v_M1, gw['g']) / RL_.MR:.9f}")
    log(f"own GW at m_R (EXT): lam_D5 {ab_m['lam']:+.6e} A {ab_m['A']:+.9f} B {ab_m['B']:.9e} v {v_EXT:.9e} MWR/mR "
        f"{MWR(v_EXT, g_m) / RL_.MR:.9f}")
    out['own_GW'] = dict(M1=dict(ab_e, v=v_M1, k=MWR(v_M1, gw['g']) / RL_.MR),
                         EXT=dict(ab_m, v=v_EXT, k=MWR(v_EXT, g_m) / RL_.MR))
    # ---- own matching at m_R (projected and exact heavy spectra)
    log('own matching at m_R, GW in convention M1')
    om = RL_.own_matching(R, r, log=log)
    out['own_M1'] = om
    log(f"  own light: w8 {om['w8'][:4]} lam_h engine {om['lam_h_engine']:.12f}; engine dir in own pair "
        f"{om['engine_dir_in_own_pair']:.12f}; outside the 8 coords {om['engine_dir_outside_idx']:.2e}")
    log(f"  own Yukawas of the light state x sqrt2: {om['yuk_own']} (targets YT {HE.YT} YB {HE.YB:.7f} YTAU {HE.YTAU:.7f})")
    log(f"  own plane {om['plane']}")
    log(f"  own tree {om['tree']}")
    for mode in ('proj', 'exact'):
        e = om['modes'][mode]
        log(f"  {mode}: dl_1loop parts (S, V, F1, F2, F3) {e['dl_1loop_parts']} spread {e['dl_1loop_spread']:.2e}")
        log(f"  {mode}: dK1 parts {e['dK1_parts']} spread {e['dK1_spread']:.2e}")
    # ---- the same with the extended GW convention (B and v at m_R)
    log('own matching at m_R, GW in the extended convention (B, v at m_R)')
    out['own_EXT'] = RL_.own_matching(R, r, Bgw=ab_m['B'], v=v_EXT, log=log)
    # ---- SM side: M_h for the same lambda(m_R) with other top masses and alpha_s
    lam1 = om['modes']['proj']['lam_dK1']
    sm = {}
    for Mt in (172.57, 172.27, 172.87, 171.57, 173.57):
        sm[f'Mt{Mt}'] = RL_.mh_of(lam1, RL_.MR, Mt=Mt)[0]
    for als in (0.1171, 0.1189):
        sm[f'als{als}'] = RL_.mh_of(lam1, RL_.MR, als=als)[0]
    log(f'SM side at lambda(m_R) = {lam1:+.8f}: {sm}')
    out['sm_side'] = dict(lam=lam1, Mh=sm)
finally:
    RL_.restore()
RL_.dump(OUT / f'j01_q2_c1_run{RUN}.json', out)
