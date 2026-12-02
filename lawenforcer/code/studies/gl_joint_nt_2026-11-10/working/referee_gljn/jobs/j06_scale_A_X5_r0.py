"""Referee job 6 (Q2, Q3, Q11 context): the same own matching and scale variation at point A itself (GL-HE's setting
(0.4, D), out/A.json) and at the exploratory X5 (out/S2_c5_it0.json): is the convention spread found at C1 inherited
from GL-HE's matching, and does X5 stay inside the window under it?"""
import importlib, math, json
import ref_lib as RL_
importlib.reload(RL_)

out = {}
try:
    cases = []
    A = json.load(open(RL_.NOTE.parent / 'gl_mechanisms_2026-11-06' / 'glhe' / 'out' / 'A.json'))
    bA = np.zeros(HE.KTOT - HE.NN)
    for k, v in A['b_nonzero'].items():
        bA[int(k) - HE.NN] = v
    cases.append(('A', None, HE.c0_L1(R, dict(HE.P134), bA), A['y'], A['s']))
    d5 = RL_.stored(5, 0); fb5 = d5['final_boundary']
    cases.append(('X5', d5['f_in'], None, fb5['y'], fb5['s']))
    for nm, f_in, c0, y, s in cases:
        if f_in is None:
            RL_.restore()
        else:
            RL_.my_setting(f_in); c0 = RL_.boundary(R, fb5)
        r = HE.evaluate(R, c0, y, s, want_gw=True)
        gw = r['gw']
        log(f"{nm}: GW {gw['conv']} mu*/mR {gw['mu_e'] / RL_.MR:.5f} v {gw['v']:.6e} B {gw['B']:.6e} MWR/mR {gw['MWR'] / RL_.MR:.6f}")
        below = RL_.run_below(R, r, x_min=0.45)
        pts = []
        for x in (0.5, 0.7, 0.85, 1.0, 1.25, 1.5, 2.0):
            om = RL_.own_matching(R, r, t=math.log(x * RL_.MR), below=below,
                                  modes=('proj', 'exact') if x == 1.0 else ('proj',))
            pl = om['plane']; e = om['modes']['proj']
            ab = RL_.own_AB(R, om['_c'], om['_g'], om['_fam'])
            lam_B = 4 * (pl['Lh'] - (pl['K'] + e['dK1']) ** 2 / (4 * ab['B'])) + om['tree']['dl'] + e['dl_1loop']
            ent = dict(x=x, K=pl['K'], Lh=pl['Lh'], dK1=e['dK1'], dl1=e['dl_1loop'], Mh=e['Mh'], Mh_dK1=e['Mh_dK1'],
                       B_mu=ab['B'], Mh_dK1_Bmu=RL_.mh_of(lam_B, om['mu'])[0])
            if x == 1.0:
                ex = om['modes']['exact']
                ent.update(exact_Mh_dK1=ex['Mh_dK1'], exact_dl1_parts=ex['dl_1loop_parts'],
                           proj_dl1_parts=e['dl_1loop_parts'], yuk=om['yuk_own'])
            log(f"  {nm} x {x:.2f}: K {pl['K']:.6f} dK1 {e['dK1']:+.6f} Mh {e['Mh']} Mh_dK1 {e['Mh_dK1']} | B(mu') "
                f"{ab['B']:.5e} Mh_dK1 {ent['Mh_dK1_Bmu']}" + (f" | exact {ent['exact_Mh_dK1']}" if x == 1.0 else ''))
            pts.append(ent)
        out[nm] = dict(conv=gw['conv'], mu_e=gw['mu_e'], v=gw['v'], B=gw['B'], points=pts)
finally:
    RL_.restore()
RL_.dump(OUT / f'j06_scale_A_X5_run{RUN}.json', out)
