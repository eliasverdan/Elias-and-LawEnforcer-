# Referee job: (1) Check PP's two re-solved points (K1 and point A, completed boundary, sAF = 1) with my Newton and
# the rg2 matching; (2) POST-HOC, INDICATIVE (Q12): b84 alone (its partner tied) in place of sAF, at sAF = 1.
import importlib, math, time, json
import rf3_lib as F3
importlib.reload(F3)
import gljn_eng as EN
import rg2_lib as RG2
S = R.S; C = S.C
NN = F3.NN
d2 = F3.load(F3.NOTES / 'gl_joint_nt2_2026-11-11' / 'gljn2' / 'out' / 'S2_c1_it1.json'); fb2 = d2['final_boundary']
sig = 1
bsrc = np.array(fb2['bhat'], float)
res = dict(job=JOBNAME, run=RUN)


def point(p, b, start, tag):
    t1 = time.time()
    x, ok, hist = F3.newton_own(HE, R, p, b, sig, start)
    o = dict(ok=ok, a=float(x[0]), y=float(x[1]), s=float(x[2]), steps=len(hist))
    if ok:
        r = HE.evaluate(R, HE.c0_L1(R, p, x[0] * np.asarray(b)), float(x[1]), float(x[2]), want_gw=True)
        lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
        if r['gw']['B'] > 0 and r['gw']['MWR']:
            m = RG2.matching(R, r, sig=sig, conv='M1', modes=('proj',))
            pr = m['modes']['proj']
            o.update(Mh=pr['Mh'], Mh_dK1=pr['Mh_dK1'], k=m['k'], long_lived=pr['sm'].get('long_lived'),
                     margin=pr['sm'].get('margin_min'), tb=lf['tb'], gap=lf['gap'], Enorm=lf['Enorm'], RG=lf['RG'],
                     c84_mR=float(r['c_m'][84]), d_Phi=float(lf['d'][0]))
        else:
            o.update(note='no GW point')
    log(f"{tag}: ok {ok} a {o['a']:.10f} y {o['y']:.10f} s {o['s']:.10f} k {o.get('k')} M_h {o.get('Mh')} with dK1 "
        f"{o.get('Mh_dK1')} long-lived {o.get('long_lived')} tan beta {o.get('tb')} gap {o.get('gap')} |E| {o.get('Enorm')} "
        f"c_84(m_R) {o.get('c84_mR')} [{time.time() - t1:.0f} s]")
    return o


try:
    # (1a) K1 (GL-JN2's iteration-1 couplings), completed, sAF = 1
    RG2.setting(d2['f_in'])
    res['PP_K1'] = point(fb2['p'], F3.complete(bsrc, +1), (fb2['a'], fb2['y'], fb2['s']),
                         'Check PP K1 (completed, sAF 1; PP: a 0.6038048133, 117.355640 / 115.650206, k 1.1417500433)')
    # (2) b84 scaled by t (partner 125 tied), sAF = 1, K1's couplings
    res['b84'] = []
    def b_t(t):
        b = bsrc.copy(); b[84 - NN] *= t
        return F3.complete(b, +1)
    pts = [dict(t=1.0, **res['PP_K1'])]
    t = 1.33
    for it in range(4):
        st = pts[-1]
        o = point(fb2['p'], b_t(t), (max(st['a'], 0.6) if it else fb2['a'], st['y'] if it else fb2['y'], st['s'] if it else fb2['s']),
                  f'b84 x {t:.5f} (partner tied), sAF 1')
        o['t'] = t; res['b84'].append(o); pts.append(o)
        if not o['ok'] or o.get('Mh_dK1') is None:
            break
        if abs(o['Mh_dK1'] - 125.0) <= 0.3:
            break
        a_, b_ = pts[-2], pts[-1]
        t = b_['t'] + (125.0 - b_['Mh_dK1']) * (b_['t'] - a_['t']) / (b_['Mh_dK1'] - a_['Mh_dK1'])
        t = min(max(t, 0.5), 3.0)
    F3.dump(OUT / f'a07_part_run{RUN}.json', res)
    # (1b) point A (its own Majorana setting 0.4 x (1, 1, 1)), completed, sAF = 1
    RG2.restore(); EN.restore_setting()
    A = EN.point_A(R)
    res['A_stored_check'] = point(A['p'], np.asarray(A['bhat'], float), (A['a'], A['y'], A['s']),
                                  'point A stored (GL-JN control: 126.212167 / 125.103962, k 1.1229661820)')
    res['PP_A'] = point(A['p'], F3.complete(A['bhat'], +1), (A['a'], A['y'], A['s']),
                        'Check PP point A (completed; PP: a 0.6054506349, 117.126078 / 115.888451, k 1.1202696666)')
    res['A_flipped'] = point(A['p'], F3.complete(A['bhat'], -1), (A['a'], A['y'], A['s']),
                             'point A with the partners x -1 (the other CP-even completion)')
finally:
    RG2.restore(); EN.restore_setting()
F3.dump(OUT / f'a07_pp_points_run{RUN}.json', res)
log('written')
