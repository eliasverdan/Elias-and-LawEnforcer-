"""Referee of Check ST: the matching-scale row and the M_t / alpha_s variations (GL-JN4's reported 'limits of in the
window', gljn4_eng.margin3) at a boundary built here (ref_st.c0_own; no q, no glhe_lib.LN).

Usage: py -3.11 ref_scale.py <tag> <lA> <pF> <pS> <a> <y> <s> [V4 V7 ...]
Control: tag K1 at (1, 0.3, 0.9) with K1's stored (a, y, s) must reproduce GLJN4_REPORT's table
  x 0.5 ... 2:  B recomputed at mu'  122.973 123.635 124.163 124.692 125.552 126.366 127.829;  V4 125.521, V7 125.725.
The scale table follows margin3's lines 816-828 (the GL-JN referee's ref_lib: run_below, own_matching, own_AB, mh_of);
V4-V7 follow lines 829-855 with my own solve (scipy hybr on y_fit = y, s_fit = s, RG = delta)."""
import json, math, sys, time
import numpy as np
from scipy.optimize import root
import ref_st as RS
HE = RS.HE; R = RS.R; E4 = RS.E4; EN = RS.EN; E2 = RS.E2; RF = E4.RF; C4 = E4.C4; SIG = RS.SIG; log = RS.log
MR = HE.MR


def resid(x, spec, delta):
    a, y, s = (float(q) for q in x)
    r = HE.evaluate(R, RS.c0_own(*spec, a), y, s, want_gw=False)
    if not r['adm']:
        return np.array([1e3, 1e3, 1e3])
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], SIG)
    return np.array([(lf['y'] - y), (lf['s'] - s) * 100.0, lf['RG'] - delta])


def main(tag, lA, pF, pS, a, y, s, vs):
    f = RS.OUT / f'REFSCALE_{tag}.json'
    spec = (lA, pF, pS); st = RS.setting(); t0 = time.time()
    c0 = RS.c0_own(lA, pF, pS, a)
    base = HE.full_record(R, c0, SIG, y, s, 'ref', do_order=False, do_iv=False); mt = base['match']
    r = HE.evaluate(R, c0, y, s, want_gw=True)
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], SIG)
    dk = EN.dk1(R, r, lf, mt['lam_mR'], mt['K'], st)
    out = dict(tag=tag, spec=spec, a=a, y=y, s=s, V0=dk['Mh_dK1'], k=base['MWR_over_mR'], RG=base['RG'], S3=base['S3'])
    log(f"{tag}: V0 {dk['Mh_dK1']} k {base['MWR_over_mR']} S3 {base['S3']} [{time.time() - t0:.0f} s]")
    below = RF.run_below(R, r, x_min=0.45)
    tab = []
    for x in C4.SCALE_X:
        o = RF.own_matching(R, r, t=math.log(x * MR), below=below, modes=('proj',))
        pl = o['plane']; e = o['modes']['proj']
        ab = RF.own_AB(R, o['_c'], o['_g'], o['_fam'])
        lam_B = 4 * (pl['Lh'] - (pl['K'] + e['dK1']) ** 2 / (4 * ab['B'])) + o['tree']['dl'] + e['dl_1loop']
        tab.append(dict(x=x, Mh_B_held=e['Mh_dK1'], B_mu=float(ab['B']), Mh_B_mu=RF.mh_of(lam_B, o['mu'])[0]))
        log(f"  scale x {x:.2f}: B held {e['Mh_dK1']} | B(mu') {ab['B']:.5e} -> {tab[-1]['Mh_B_mu']}")
    out['scale'] = tab
    f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    lam = dk['lam_dK1']
    yt0 = E2.sm_side(lam, st.mend)['yt']
    allv = dict(V4=(C4.MT0 + C4.DMT, C4.ALS0), V5=(C4.MT0 - C4.DMT, C4.ALS0), V6=(C4.MT0, C4.ALS0 + C4.DALS),
                V7=(C4.MT0, C4.ALS0 - C4.DALS))
    out['V'] = {}
    for nm in vs:
        Mt, als = allv[nm]; t1 = time.time()
        smv = E2.sm_side(lam, st.mend, Mt=Mt, als=als)
        delta = smv['yt'] - yt0
        sol = root(resid, np.array([a, y, s]), args=(spec, delta), method='hybr', options=dict(xtol=1e-13, factor=0.1))
        fr = resid(sol.x, spec, delta)
        av, yv, sv = (float(q) for q in sol.x)
        cv = RS.c0_own(lA, pF, pS, av)
        bv = HE.full_record(R, cv, SIG, yv, sv, 'ref', do_order=False, do_iv=False)
        rv = HE.evaluate(R, cv, yv, sv, want_gw=True)
        lfv = HE.light_fit(rv['Mu'], rv['Md'], rv['E'], SIG)
        dkv = EN.dk1(R, rv, lfv, bv['match']['lam_mR'], bv['match']['K'], st)
        smx = E2.sm_side(dkv['lam_dK1'], st.mend, Mt=Mt, als=als)
        out['V'][nm] = dict(Mt=Mt, als=als, delta_yt=delta, a=av, resid=[float(q) for q in fr], Mh=smx['Mh'],
                            long_lived=smx['long_lived'], k=bv['MWR_over_mR'], band=bv['band'])
        log(f"{nm} (M_t {Mt:.2f}, alpha_s {als:.4f}): delta y_t {delta:+.6f}; a {av:.6f} resid {np.abs(fr).max():.1e} -> "
            f"M_h {smx['Mh']} long-lived {smx['long_lived']} [{time.time() - t1:.0f} s]")
        f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    out['sec'] = round(time.time() - t0, 1)
    f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    log(f'=== {tag} done [{out["sec"]} s]')
    EN.restore_setting()


if __name__ == '__main__':
    main(sys.argv[1], *(float(q) for q in sys.argv[2:8]), sys.argv[8:])
