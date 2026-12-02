# Referee job, POST-HOC and INDICATIVE (Q2 iii / Q12): the other CP-even parity-invariant completion (partners x -1)
# with the test's own S2b step (sAF alone, secant with -400 GeV per unit, accepted within 1 GeV of 125), at GL-JN2's
# iteration-1 couplings (Check PP's setting). No ORDER search, no neutrino side.
import importlib, math, time, json
import rf3_lib as F3
importlib.reload(F3)
import gljn_eng as EN
import rg2_lib as RG2
S = R.S; C = S.C; B = S.M.B
d3 = F3.load(F3.J3 / 'gljn3' / 'out' / 'S2_c1_it1.json'); fb3 = d3['final_boundary']
d2 = F3.load(F3.NOTES / 'gl_joint_nt2_2026-11-11' / 'gljn2' / 'out' / 'S2_c1_it1.json'); fb2 = d2['final_boundary']
prev = F3.load(OUT / 'a03_flip_run1.json')['flipped_sAF1']
sig = 1
bf = F3.complete(np.array(fb3['bhat_src'], float), -1)
res = dict(job=JOBNAME, run=RUN, trials=[])
q0 = [q for q in prev['solutions'] if q['ok']][0]
pts = [dict(sAF=1.0, a=q0['a'], y=q0['y'], s=q0['s'], Mh_dK1=prev['record']['Mh_dK1'])]
RG2.setting(d2['f_in'])
try:
    x1 = 1.0 + (pts[0]['Mh_dK1'] - 125.0) / 400.0
    got = None
    for it in range(4):
        t1 = time.time()
        p = dict(fb2['p']); p['sAF'] = float(x1)
        st = pts[-1]
        x, ok, hist = F3.newton_own(HE, R, p, bf, sig, (st['a'], st['y'], st['s']))
        if not ok:
            res['trials'].append(dict(sAF=x1, ok=False)); log(f'sAF {x1:.6f}: no solution'); break
        c0 = HE.c0_L1(R, p, x[0] * bf)
        q = EN.record(R, c0, sig, float(x[1]), float(x[2]), do_order=False, do_iv=False, do_t2=False)
        t = dict(sAF=float(x1), a=float(x[0]), y=float(x[1]), s=float(x[2]), Mh=q.get('Mh'), Mh_dK1=q.get('Mh_dK1'),
                 N1=q.get('N1'), S3=q.get('N3_selfcons'), long_lived=q.get('N3_longlived'), k=q.get('MWR_over_mR'),
                 tb=(q.get('yuk') or {}).get('tb'))
        res['trials'].append(t); pts.append(t)
        log(f"sAF {x1:.6f}: a {t['a']:.8f} y {t['y']:.8f} s {t['s']:.8f} k {t['k']} M_h {t['Mh']} with dK1 {t['Mh_dK1']} N1 "
            f"{t['N1']} S3 {t['S3']} long-lived {t['long_lived']} tan beta {t['tb']} [{time.time() - t1:.0f} s]")
        if t['Mh_dK1'] is None:
            break
        if abs(t['Mh_dK1'] - 125.0) <= 1.0 and t['S3']:
            got = (t, p, c0); break
        a_, b_ = pts[-2], pts[-1]
        x1 = b_['sAF'] + (125.0 - b_['Mh_dK1']) * (b_['sAF'] - a_['sAF']) / (b_['Mh_dK1'] - a_['Mh_dK1'])
        x1 = min(max(x1, 0.90), 1.10)
    res['accepted'] = None if got is None else got[0]
    if got is not None:
        t, p, c0 = got
        r = HE.evaluate(R, c0, t['y'], t['s'], want_gw=True)
        lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
        gw = RG2.gw_own(R, r)
        m = RG2.matching(R, r, sig=sig, conv='M1', gw=gw, modes=('proj', 'exact'))
        h = RG2.hessian_own(R, gw['M1']['c'])
        P = F3.own_parity_matrix(C); nL = P @ S.nD5
        ce = np.asarray(gw['M1']['c'], float)
        vL = float(ce @ np.asarray(B.val(nL)))
        try:
            iv = RG2.iv_own(R, gw['M1'], m['_light']['r'])
        except Exception as e_:
            iv = dict(error=repr(e_))
        res['record'] = dict(k=gw['M1']['k'], v=gw['M1']['v'], B=gw['M1']['B'], gap=lf['gap'], Enorm=lf['Enorm'], tb=lf['tb'],
                             Mh_proj=m['modes']['proj']['Mh_dK1'], Mh_exact=m['modes']['exact']['Mh_dK1'],
                             exact_spreads=[m['modes']['exact']['dl_spread'], m['modes']['exact']['dK1_spread']],
                             long_lived=m['modes']['proj']['sm'].get('long_lived'), margin=m['modes']['proj']['sm'].get('margin_min'),
                             hess=dict(nzero=h['nzero'], rankT=h['rankT'], n_neg=h['n_neg'], lowest_nonzero=h['lowest_nonzero']),
                             V_mirror=vL, iv=iv)
        log('record at the accepted point (own read-outs):', json.dumps(F3.clean(res['record']))[:1500])
finally:
    RG2.restore(); EN.restore_setting()
F3.dump(OUT / f'a06_flip_saf_run{RUN}.json', res)
log('written')
