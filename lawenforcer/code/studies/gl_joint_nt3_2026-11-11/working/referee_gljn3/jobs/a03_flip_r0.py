# Referee job Q3 / Q2(iii) / Q12: (1) the mechanism, attributed entry by entry at m_R; (2) my own Newton against
# Check PP's root at sAF = 1; (3) the OTHER CP-even parity-invariant completion (partners with the opposite sign):
# the fit re-solved at sAF = 1 and the Higgs mass there.
import importlib, math, time, json
import rf3_lib as F3
importlib.reload(F3)
import gljn_eng as EN
import rg2_lib as RG2
S = R.S; C = S.C; B = S.M.B
NN = F3.NN
d3 = F3.load(F3.J3 / 'gljn3' / 'out' / 'S2_c1_it1.json'); fb3 = d3['final_boundary']
d2 = F3.load(F3.NOTES / 'gl_joint_nt2_2026-11-11' / 'gljn2' / 'out' / 'S2_c1_it1.json'); fb2 = d2['final_boundary']
sig = 1
bsrc = np.array(fb3['bhat_src'], float)
bc = F3.complete(bsrc, +1); bf = F3.complete(bsrc, -1)
p1 = dict(fb2['p']); a2, y2, s2 = fb2['a'], fb2['y'], fb2['s']          # sAF = 1, the stored (a, y, s)
res = dict(job=JOBNAME, run=RUN)


def lfc(c):
    Mu, Md, E, _ = HE.M4_parts(R, c)
    return HE.light_fit(Mu, Md, E, sig)


def quick(c0, y, s, tag):
    """the engine's quick record (frozen convention) and the rg2 matching at a solved point."""
    q = EN.record(R, c0, sig, y, s, do_order=False, do_iv=False, do_t2=False)
    yk = q.get('yuk') or {}
    o = dict(Mh=q.get('Mh'), Mh_dK1=q.get('Mh_dK1'), N1=q.get('N1'), S3=q.get('N3_selfcons'),
             long_lived=q.get('N3_longlived'), k=q.get('MWR_over_mR'), tb=yk.get('tb'), RG=yk.get('RG'))
    log(f"   {tag}: engine quick record: M_h {o['Mh']} with dK1 {o['Mh_dK1']} N1 {o['N1']} S3 {o['S3']} long-lived "
        f"{o['long_lived']} k {o['k']} tan beta {o['tb']}")
    return o


RG2.setting(d2['f_in'])                    # GL-JN2's iteration-1 couplings: Check PP's setting
try:
    # ---- (1) the mechanism at the stored (a, y, s), sAF = 1
    t0 = time.time()
    runs = {}
    for nm, b in (('stored', bsrc), ('completed', bc), ('flipped', bf)):
        r = HE.evaluate(R, HE.c0_L1(R, p1, a2 * b), y2, s2, want_gw=False)
        runs[nm] = np.asarray(r['c_m'], float)
    cs = runs['stored']
    lf0 = lfc(cs)
    def rowof(lf):
        return dict(d_Phi=float(lf['d'][0]), d_Sig=float(lf['d'][1]), tb=float(lf['tb']), y_fit=float(lf['y']),
                    s_fit=float(lf['s']), RG=float(lf['RG']), gap=float(lf['gap']), lam_h=float(lf['lam_h']))
    mech = dict(stored=rowof(lf0), completed=rowof(lfc(runs['completed'])), flipped=rowof(lfc(runs['flipped'])))
    log(f'as is at the stored (a, y, s), sAF 1 [{time.time() - t0:.0f} s]:')
    for k_, v_ in mech.items():
        log(f'   {k_:10s} {v_}')
    for nm in ('completed', 'flipped'):
        dc = runs[nm] - cs
        order = np.argsort(-np.abs(dc))[:14]
        att = []
        for k in order:
            c1 = cs.copy(); c1[k] += dc[k]
            l1 = lfc(c1)
            att.append(dict(k=int(k), dc=float(dc[k]), c_stored=float(cs[k]), d_dPhi=float(l1['d'][0] - lf0['d'][0]),
                            d_tb=float(l1['tb'] - lf0['tb']), d_yfit=float(l1['y'] - lf0['y']),
                            d_RG=float(l1['RG'] - lf0['RG'])))
        grp = {}
        sets = dict(only_85=[85], only_84=[84], only_86=[86], only_93=[93], R_type_four=[84, 85, 86, 93],
                    L_partners=[125, 127, 128, 136], all_charged=list(range(NN, len(cs))), all_neutral=list(range(NN)),
                    charged_but_eight=[k for k in range(NN, len(cs)) if k not in (84, 85, 86, 93, 125, 127, 128, 136)])
        for gname, idx in sets.items():
            c1 = cs.copy(); c1[idx] += dc[idx]
            l1 = lfc(c1)
            grp[gname] = dict(d_dPhi=float(l1['d'][0] - lf0['d'][0]), d_tb=float(l1['tb'] - lf0['tb']),
                              d_yfit=float(l1['y'] - lf0['y']), d_RG=float(l1['RG'] - lf0['RG']),
                              dc_max=float(np.abs(dc[idx]).max()))
        mech['attribution_' + nm] = dict(top=att, groups=grp)
        log(f'  attribution of the shift {nm} - stored at m_R (one entry or group moved, the rest stored):')
        for q in att[:10]:
            log(f"     c_{q['k']:3d}: dc {q['dc']:+.3e} (stored {q['c_stored']:+.3e}) -> d(d_Phi) {q['d_dPhi']:+.5f} "
                f"d(tan beta) {q['d_tb']:+.5f} d(y_fit) {q['d_yfit']:+.5f} d(RG) {q['d_RG']:+.5f}")
        for gname, q in grp.items():
            log(f"     {gname:20s}: max |dc| {q['dc_max']:.3e} -> d(d_Phi) {q['d_dPhi']:+.5f} d(y_fit) {q['d_yfit']:+.5f} "
                f"d(RG) {q['d_RG']:+.5f}")
    res['mechanism'] = mech
    F3.dump(OUT / f'a03_mechanism_run{RUN}.json', res['mechanism'])

    # ---- (2) my Newton (the engine's own residuals) on the test's completion at sAF = 1: Check PP's root?
    t1 = time.time()
    x, ok, hist = F3.newton_own(HE, R, p1, bc, sig, (a2, y2, s2), log=log)
    res['own_newton_completed_sAF1'] = dict(ok=ok, a=float(x[0]), y=float(x[1]), s=float(x[2]), steps=len(hist),
                                            resid=hist[-1]['r'], checkPP=dict(a=0.6038048133, y=0.4987531683, s=0.0075900831))
    log(f'own Newton on the completed boundary at sAF 1 from the stored point: ok {ok} a {x[0]:.10f} y {x[1]:.10f} s '
        f'{x[2]:.10f} (Check PP: 0.6038048133 0.4987531683 0.0075900831) [{time.time() - t1:.0f} s]')

    # ---- (3) the other CP-even completion (partners x -1) at sAF = 1
    t1 = time.time()
    sols = []
    for st in ((a2, y2, s2), (1.3 * a2, y2, s2), (0.7 * a2, y2, s2)):
        xf, okf, hf = F3.newton_own(HE, R, p1, bf, sig, st, log=log)
        sols.append(dict(start=list(st), ok=okf, a=float(xf[0]), y=float(xf[1]), s=float(xf[2]), steps=len(hf),
                         resid=hf[-1]['r'] if hf else None))
        log(f'flipped completion, sAF 1, start a {st[0]:.4f}: ok {okf} a {xf[0]:.10f} y {xf[1]:.10f} s {xf[2]:.10f} '
            f'[{time.time() - t1:.0f} s]')
        if okf and len([q for q in sols if q['ok']]) >= 2:
            break
    res['flipped_sAF1'] = dict(solutions=sols)
    good = [q for q in sols if q['ok']]
    if good:
        q = good[0]
        c0f = HE.c0_L1(R, p1, q['a'] * bf)
        lfp, rr = HE.fixed_point(R, c0f, sig, q['y'], q['s'], tol=1e-11)
        res['flipped_sAF1']['engine_fixed_point'] = None if lfp is None else dict(y=lfp['y'], s=lfp['s'], RG=lfp['RG'],
                                                                                 iters=lfp['iters'], tb=lfp['tb'])
        log(f"   engine fixed point from it: {res['flipped_sAF1']['engine_fixed_point']}")
        res['flipped_sAF1']['record'] = quick(c0f, q['y'], q['s'], 'flipped completion at sAF 1')
        rv = HE.evaluate(R, c0f, q['y'], q['s'], want_gw=True)
        mv = RG2.matching(R, rv, sig=sig, conv='M1', modes=('proj',))
        res['flipped_sAF1']['rg2'] = dict(Mh=mv['modes']['proj']['Mh'], Mh_dK1=mv['modes']['proj']['Mh_dK1'], k=mv['k'],
                                          long_lived=mv['modes']['proj']['sm'].get('long_lived'))
        log(f"   rg2 matching: {res['flipped_sAF1']['rg2']}")
        P = F3.own_parity_matrix(C); U = F3.pq_matrix(C, math.pi / 2)
        pts = F3.sphere_points(C.n, 40, 9311119)
        V0 = np.array([B.val(x_) for x_ in pts]); VH = np.array([B.val(P @ (U @ x_)) for x_ in pts])
        VP = np.array([B.val(P @ x_) for x_ in pts])
        cm = np.asarray(rv['c_m'], float); ce = np.asarray(rv['gw']['c_e'], float)
        res['flipped_sAF1']['invariance'] = dict(
            Lb_P_half=float(np.abs((VH - V0) @ c0f).max()), Lb_P=float(np.abs((VP - V0) @ c0f).max()),
            mR_P_half=float(np.abs((VH - V0) @ cm).max()), mR_P=float(np.abs((VP - V0) @ cm).max()),
            mu_e_P_half=float(np.abs((VH - V0) @ ce).max()))
        log(f"   invariance of the flipped boundary: {res['flipped_sAF1']['invariance']}")
finally:
    RG2.restore(); EN.restore_setting()
F3.dump(OUT / f'a03_flip_run{RUN}.json', res)
log('written')
