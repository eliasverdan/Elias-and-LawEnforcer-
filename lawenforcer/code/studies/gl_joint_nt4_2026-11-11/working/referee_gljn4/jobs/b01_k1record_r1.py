# Referee job Q5: K1's final record (iteration 1) by a route that is not the builder's: my own rule direction
# (forward 1e-3, computed here again), my completion, the GL-JN3 referee's Newton from a displaced start, the
# GL-JN2 referee's matching; V4-V7; the Hessian; (iv); the parity control with two maps of the GL-JN3 referee.
import importlib, math, time, json
import rf4_lib as F4
importlib.reload(F4)
import rf3_lib as F3
import rg2_lib as RG2
K64 = 1.0 / (64.0 * math.pi ** 2)
S = R.S; C = S.C; B = S.M.B
d4 = F4.load(F4.BOUT / 'S2_c1_it1.json'); fin = d4['final']; fb = d4['final_boundary']
p = dict(HE.P134); sig = 1
res = dict(job=JOBNAME, run=RUN, f_in=d4['f_in'])
# the rule, own, GL-HE's setting
RG2.restore()
y6, s6 = float(HE.R6['y']), float(HE.R6['s'])
ER6, r0 = F4.target_r6(HE, R, p, y6, s6, sig)
J, D, _ = F4.response(HE, R, p, y6, s6, [F4.col(i, 1.0) for i in range(4)], 1e-3, r0=r0)
b4, sv, rr = F4.lsq(J, ER6)
bdir = F4.tied(b4, 1.0)
res['b4'] = b4.tolist(); res['bdir_minus_builder'] = float(np.abs(bdir - np.array(fb['bhat'], float)).max())
log("own rule direction b'", b4.tolist(), 'max |bdir - builder bhat|', res['bdir_minus_builder'])
RG2.setting(d4['f_in'])
try:
    t0 = time.time()
    x, ok, hist = F3.newton_own(HE, R, p, bdir, sig, (0.90, 0.531, 0.00600), log=log)
    a, y, s = [float(q) for q in x]
    res['newton'] = dict(ok=ok, a=a, y=y, s=s, steps=len(hist), resid=hist[-1]['r'],
                         minus_builder=[a - fb['a'], y - fb['y'], s - fb['s']])
    log(f"own Newton from (0.90, 0.531, 0.0060): ok {ok} a {a:.10f} y {y:.10f} s {s:.10f}; minus the builder's "
        f"{a - fb['a']:+.2e} {y - fb['y']:+.2e} {s - fb['s']:+.2e} [{time.time() - t0:.0f} s]")
    x2, ok2, h2 = F3.newton_own(HE, R, p, bdir, sig, (1.25, 0.52, 0.0062), log=None)
    res['newton_second_start'] = dict(ok=ok2, x=[float(q) for q in x2], minus_first=[float(q) for q in (x2 - x)])
    log(f"second start (1.25, 0.52, 0.0062): ok {ok2}, minus first {(x2 - x).tolist()}")
    rec, r, gw, m = F4.record(HE, R, RG2, p, a * bdir, y, s, sig, log=log, modes=('proj', 'exact'), full=True)
    res['record'] = rec
    g1 = gw['M1']
    st = fin['base']['GW']
    log(f"own GW (M1): mu {g1['mu']:.8e} (stored {st['mu_e']:.8e}) B {g1['B']:.8e} ({st['B']:.8e}) v {g1['v']:.8e} "
        f"({st['v']:.8e}) k {g1['k']:.10f} (stored {fin['MWR_over_mR']:.10f}); EXT k {gw['EXT']['k']:.8f}; sign changes "
        f"{gw['n_sign_changes']}")
    log(f"M_h {rec['Mh']:.6f} / {rec['Mh_dK1']:.6f} (stored {fin['Mh']:.6f} / {fin['Mh_dK1']:.6f}); exact "
        f"{rec['exact']}; lam_dK1 {rec['lam_dK1']:+.9f} (stored {fin['dk1']['lam_dK1']:+.9f})")
    res['E_minus_builder'] = (np.array(rec['E']) - np.array(fin['lowE']['E'])).tolist()
    # boundary entries
    bb = a * bdir
    res['boundary'] = {str(k): float(bb[k - F4.NN]) for k in F4.SRC + F4.PART}
    log('boundary a b:', res['boundary'])
    # parity control: the boundary quartic at Lambda_b, at m_R and at the GW scale, two maps
    P = F3.own_parity_matrix(C)
    Pd, pres, prank = F3.derived_parity_matrix(S.M, C)
    Uh = F3.pq_matrix(C, math.pi / 2)
    pts = F3.sphere_points(C.n, 60, 90211411)
    V0 = np.array([np.asarray(B.val(q)) for q in pts])
    VP = np.array([np.asarray(B.val(P @ q)) for q in pts])
    VD = np.array([np.asarray(B.val(Pd @ q)) for q in pts])
    VH = np.array([np.asarray(B.val(P @ (Uh @ q))) for q in pts])
    par = dict(map_diff=float(np.abs(P - Pd).max()), derived_res=pres, derived_rank=prank)
    for nm, c in (('Lb', np.asarray(HE.c0_L1(R, p, bb), float)), ('mR', np.asarray(r['c_m'], float)),
                  ('GW', np.asarray(g1['c'], float))):
        par[nm] = dict(dV_P=float(np.abs((VP - V0) @ c).max()), dV_Pderived=float(np.abs((VD - V0) @ c).max()),
                       dV_Phalf=float(np.abs((VH - V0) @ c).max()), V_max=float(np.abs(V0 @ c).max()))
    res['parity'] = par
    log('parity control (own map, map derived from the Yukawa side, P after a PQ rotation by pi/2):', par)
    # the mirror image at one loop
    nL = P @ S.nD5
    def AB_at(phi):
        ms, mv, mf, _ = RG2.spectra_unit(R, g1['c'], g1['g'], g1['fam'], phi=phi)
        A_ = 0.0; B_ = 0.0
        for m2, cst, mult in ((ms, 1.5, 1.0), (mv, 5.0 / 6.0, 3.0), (np.concatenate(mf), 1.5, -2.0)):
            m2 = m2[np.abs(m2) > 1e-14]
            B_ += K64 * mult * float(np.sum(m2 ** 2)); A_ += K64 * mult * float(np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst)))
        return A_, B_, float(np.asarray(g1['c']) @ np.asarray(B.val(phi)))
    AR = AB_at(S.nD5); AL = AB_at(nL)
    res['mirror_one_loop'] = dict(D5=AR, mirror=AL, dA=AL[0] - AR[0], dB=AL[1] - AR[1], dlam=AL[2] - AR[2])
    log(f"one-loop (A, B, lam) at D5 {AR} and at the mirror {AL}: differences {AL[0] - AR[0]:+.2e} {AL[1] - AR[1]:+.2e} "
        f"{AL[2] - AR[2]:+.2e}")
    h = RG2.hessian_own(R, g1['c'])
    res['hessian'] = h
    log(f"own Hessian at D5: zero modes {h['nzero']} (rank {h['rankT']} + 1), negative {h['n_neg']}, lowest non-zero "
        f"{h['lowest_nonzero']:.10f} (stored {fin['hess']['lowest_nonzero']:.10f}), zero-mode residual {h['zres']:.1e}")
    log('   levels', h['levels'])
    for dsc in h['desc']:
        log('   mode', {k_: round(v_, 6) for k_, v_ in dsc.items()})
    try:
        iv = RG2.iv_own(R, g1, m['_light']['r'])
        res['iv'] = iv
        log(f"own (iv): tree {iv['tree']:+.7f} with CW {iv['CW']:+.7f} (stored {fin['iv_full']['CW']:+.7f}); fd err {iv['fd_err']}")
    except Exception as e_:
        res['iv'] = dict(error=repr(e_)); log('own (iv) failed:', repr(e_))
    F4.dump(OUT / f'b01_k1record_part_run{RUN}.json', res)
    # V4-V7 by an own route
    lam = rec['lam_dK1']; mu = HE.ST.mend
    sm0 = RG2.sm_side(lam, mu)
    res['V'] = {}
    for nm, Mt, als, bld in (('V4', 172.57 + 0.30, 0.1180, 125.521), ('V5', 172.57 - 0.30, 0.1180, 123.988),
                             ('V6', 172.57, 0.1180 + 0.0009, 123.785), ('V7', 172.57, 0.1180 - 0.0009, 125.725)):
        t1 = time.time()
        smv = RG2.sm_side(lam, mu, Mt, als); delta = smv['yt'] - sm0['yt']
        xv, okv, hv = F3.newton_own(HE, R, p, bdir, sig, (a, y, s), log=None, delta=delta)
        ent = dict(Mt=Mt, als=als, delta_yt=delta, ok=okv, a=float(xv[0]), y=float(xv[1]), s=float(xv[2]), builder=bld)
        if okv:
            rv = F4.ev(HE, R, p, xv[0] * bdir, float(xv[1]), float(xv[2]), gw=True)
            mv = RG2.matching(R, rv, sig=sig, conv='M1', modes=('proj',), Mt=Mt, als=als)
            ent.update(Mh_dK1=mv['modes']['proj']['Mh_dK1'], long_lived=mv['modes']['proj']['sm'].get('long_lived'))
        res['V'][nm] = ent
        log(f"{nm} (M_t {Mt:.2f}, alpha_s {als:.4f}): delta y_t {delta:+.6f}; own Newton ok {okv} a {xv[0]:.6f} -> M_h "
            f"with dK1 {ent.get('Mh_dK1')} (builder {bld}) [{time.time() - t1:.0f} s]")
finally:
    RG2.restore()
F4.dump(OUT / f'b01_k1record_run{RUN}.json', res)
log('written')
