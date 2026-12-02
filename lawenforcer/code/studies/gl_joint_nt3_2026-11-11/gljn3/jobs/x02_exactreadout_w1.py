# POST-HOC READ-OUT, second version (16:27Z): x01 failed at its second point on a formatting bug of mine (the
# exact-spectra M_h is None there; the log line could not print it). Same computation; the log prints with %s.
# Not pinned; enters no flag and no word. Output out/X1_exact_readout_run<RUN>.json.
import sys, importlib
import numpy as np
import gljn3_common as C3, gljn3_eng as E3
sys.path.insert(0, str(C3.J2 / 'working' / 'referee_gljn2'))
import rg2_lib as RL2                      # GL-JN2's referee (read-only)
EN = E3.EN; HE = E3.HE
A = EN.point_A(R); sig = A['sig']
out = dict(utc=C3.utc(), label='POST-HOC read-out; not part of the verdict',
           rg2_lib_sha256=C3.sha256_file(C3.J2 / 'working' / 'referee_gljn2' / 'rg2_lib.py'))
for tag, src, at_sAF1 in (('K1_it1_final', 'S2_c1_it1.json', False), ('K1_it0_solved_sAF1', 'S2_c1_it0.json', True),
                          ('K2_it1_final', 'S2_c2_it1.json', False)):
    d = C3.load(C3.OUT / src)
    fb = E3._base_of(d['final_boundary'])
    if at_sAF1:
        fb['p'] = dict(fb['p']); fb['p']['sAF'] = 1.0
        fb.update(a=d['solve']['a'], y=d['solve']['y'], s=d['solve']['s'])
    EN.restore_setting(); EN.set_majorana(d['f_in'])
    try:
        r = HE.evaluate(R, E3.c0_of(R, fb), fb['y'], fb['s'], want_gw=True)
        lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
        om = E3.RF.own_matching(R, r)
        e1 = {m: {k: om['modes'][m][k] for k in ('Mh', 'Mh_dK1', 'lam', 'lam_dK1', 'dl_1loop', 'dl_1loop_spread',
                                                  'dK1', 'dK1_spread')} for m in ('proj', 'exact')}
        gw = RL2.gw_own(R, r)
        M = RL2.matching(R, r, sig=sig, conv='M1', gw=gw)
        e2 = {m: {k: M['modes'][m][k] for k in ('Mh', 'Mh_dK1', 'lam', 'lam_dK1', 'dl_1loop', 'dl_spread', 'dK1',
                                                 'dK1_spread')} for m in ('proj', 'exact')}
        out[tag] = dict(sAF=fb['p']['sAF'], a=fb['a'], second_doublet_gap=float(lf['gap']),
                        M4_eig=[float(x) for x in lf['M4_eig']], ref_lib=e1, rg2_lib=e2,
                        usable_by_the_protocol_rule=bool(e1['exact']['dl_1loop_spread'] < C3.V2_SPREAD_DL
                                                         and e1['exact']['dK1_spread'] < C3.V2_SPREAD_DK),
                        rg2_k=M['k'], rg2_heavy_min=M['heavy_min'])
        log('%s: sAF %.6f a %.8f; second doublet above the light one %.6f; usable by the rule of s.4.1: %s'
            % (tag, fb['p']['sAF'], fb['a'], lf['gap'], out[tag]['usable_by_the_protocol_rule']))
        log('   ref_lib  projected %s  exact %s  (lambda %s; spreads %.2e, %.2e)'
            % (e1['proj']['Mh_dK1'], e1['exact']['Mh_dK1'], e1['exact']['lam_dK1'], e1['exact']['dl_1loop_spread'],
               e1['exact']['dK1_spread']))
        log('   rg2_lib  projected %s  exact %s  (lambda %s; spreads %.2e, %.2e)'
            % (e2['proj']['Mh_dK1'], e2['exact']['Mh_dK1'], e2['exact']['lam_dK1'], e2['exact']['dl_spread'],
               e2['exact']['dK1_spread']))
    finally:
        EN.restore_setting()
C3.dump(C3.OUT / f'X1_exact_readout_run{RUN}.json', out)
