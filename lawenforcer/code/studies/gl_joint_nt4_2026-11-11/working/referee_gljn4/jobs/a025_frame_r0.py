# Referee job Q7 / Q9: the frames for the neutrino side from own read-outs (GW point, M_WR, v, the Majorana
# couplings at the GW scale, the left-triplet levels from the Hessian block at D5), for K1's final tied point and for
# the opposite-sign point (iteration-0 couplings, and the tied K1's iteration-1 couplings from job a02).
import importlib, math, time, json
import rf4_lib as F4
importlib.reload(F4)
import rg2_lib as RG2
S = R.S; C = S.C; B = S.M.B
p = dict(HE.P134); sig = 1
blkL = np.arange(C.off['L'], C.off['L'] + 2 * C.nc['L'])
d41 = F4.load(F4.BOUT / 'S2_c1_it1.json'); oth = F4.load(F4.BOUT / 'OTHER_c1_it0.json')
a02 = F4.load(OUT / 'a02_construction_run1.json')
b_opp = np.array(a02['b_rule']['-1'])
targets = []
fb = d41['final_boundary']
targets.append(('tied_K1_it1', d41['f_in'], np.array(fb['a']) * np.array(fb['bhat'], float), fb['y'], fb['s'], d41['final']))
so = oth['solve']
targets.append(('opp_it0', oth['f_in'], so['a'] * F4.tied(b_opp, -1.0), so['y'], so['s'], oth['record']))
c1 = a02['C']['it1 couplings of the tied K1']
targets.append(('opp_it1couplings', c1['f'], np.array(c1['b108']), c1['x'][1], c1['x'][2], None))
res = dict(job=JOBNAME, run=RUN, frames={})
for nm, f, b108, y, s, brec in targets:
    RG2.setting(f)
    try:
        r = F4.ev(HE, R, p, b108, y, s, gw=True)
        lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
        gw = RG2.gw_own(R, r); g1 = gw['M1']
        ce = np.asarray(g1['c'], float)
        Vpp = np.tensordot(ce, np.array(B.hess(S.nD5)), axes=1); Vpp = 0.5 * (Vpp + Vpp.T)
        off = float(np.abs(np.delete(Vpp[blkL, :], blkL, axis=1)).max())
        wL = np.linalg.eigvalsh(Vpp[np.ix_(blkL, blkL)])
        lv = []
        for x in wL:
            if lv and abs(x - lv[-1][0]) < 1e-8:
                lv[-1][1] += 1
            else:
                lv.append([float(x), 1])
        f_e = [float(cp['f']) for cp in g1['fam']]
        six = lv[0][0] if lv[0][1] == 6 else None
        ent = dict(f_in=f, y=y, s=s, RG=lf['RG'], dy=lf['y'] - y, ds=lf['s'] - s, mu_e=g1['mu'], B=g1['B'], v=g1['v'],
                   MWR=g1['MWR'], k=g1['k'], gR=float(g1['g']['R']), f_mu_e=f_e, L_levels=lv, L_block_offdiag=off,
                   md=None if six is None else math.sqrt(six) * g1['v'],
                   md_over_MWR=None if six is None else math.sqrt(six) * g1['v'] / g1['MWR'], Lb=HE.LB)
        if brec is not None:
            bg = brec['base']['GW']
            ent['builder'] = dict(MWR=bg['MWR'], v=bg['v'], six=brec['L_levels']['six_M_over_MWR'],
                                  f_mu_e=brec['majorana']['f_mu_e'], levels=brec['L_levels']['levels'],
                                  typeII=brec.get('typeII'))
            ent['minus_builder_rel'] = dict(MWR=g1['MWR'] / bg['MWR'] - 1, v=g1['v'] / bg['v'] - 1,
                                            six=ent['md_over_MWR'] / brec['L_levels']['six_M_over_MWR'] - 1,
                                            f=[a_ / b_ - 1 for a_, b_ in zip(f_e, brec['majorana']['f_mu_e'])])
        res['frames'][nm] = ent
        log(f"{nm}: closure RG {lf['RG']:+.2e}; mu_e {g1['mu']:.8e} v {g1['v']:.9e} M_WR {g1['MWR']:.9e} k {g1['k']:.10f} g_R "
            f"{g1['g']['R']:.8f}; f(mu_e) {f_e}; L levels {lv} (off-block {off:.1e}); M_Delta/M_WR {ent['md_over_MWR']}; "
            f"own/builder - 1: {ent.get('minus_builder_rel')}")
    finally:
        RG2.restore()
F4.dump(OUT / f'a025_frame_run{RUN}.json', res)
log('written')
