# Referee job Q4: K1's final record with read-outs that are not the builder's functions (the GL-JN2 referee's
# library rg2_lib on the engine primitives; my own Newton for the shifted top target), V4 and V6 by that route.
import importlib, math, time, json
import rf3_lib as F3
importlib.reload(F3)
import rg2_lib as RG2
K64 = 1.0 / (64.0 * math.pi ** 2)
S = R.S; C = S.C; B = S.M.B
d3 = F3.load(F3.J3 / 'gljn3' / 'out' / 'S2_c1_it1.json'); fb = d3['final_boundary']; fin = d3['final']
p = fb['p']; a, y, s = fb['a'], fb['y'], fb['s']; sig = 1
bc = F3.complete(np.array(fb['bhat_src'], float), +1)
c0 = HE.c0_L1(R, p, a * bc)
res = dict(job=JOBNAME, run=RUN, a=a, y=y, s=s, sAF=p['sAF'], f_in=d3['f_in'])
RG2.setting(d3['f_in'])
try:
    t0 = time.time()
    r = HE.evaluate(R, c0, y, s, want_gw=True)
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
    res['fit'] = dict(dy=lf['y'] - y, ds=lf['s'] - s, RG=lf['RG'], tb=lf['tb'], gap=lf['gap'], M4_eig=lf['M4_eig'])
    log(f"engine fixed point at the stored (a, y, s): y_fit - y {lf['y'] - y:+.2e}, s_fit - s {lf['s'] - s:+.2e}, RG "
        f"{lf['RG']:+.2e}; tan beta {lf['tb']:.6f}; second doublet above the light one {lf['gap']:.6f} [{time.time() - t0:.0f} s]")
    gw = RG2.gw_own(R, r)
    g1 = gw['M1']
    res['gw'] = dict(M1={k: g1[k] for k in ('mu', 'A', 'B', 'v', 'MWR', 'k', 'parts')},
                     EXT={k: gw['EXT'][k] for k in ('mu', 'A', 'B', 'v', 'MWR', 'k', 'lam')},
                     n_sign_changes=gw['n_sign_changes'], lam_at_Lb=gw['lam_at_Lb'], lam_at_mR=gw['lam_at_mR'])
    st = fin['base']['GW']
    log(f"own GW (M1): mu {g1['mu']:.8e} (stored {st['mu_e']:.8e}) B {g1['B']:.8e} ({st['B']:.8e}) v {g1['v']:.8e} "
        f"({st['v']:.8e}) k {g1['k']:.10f} (stored {fin['MWR_over_mR']:.10f}); EXT k {gw['EXT']['k']:.8f}; sign changes "
        f"{gw['n_sign_changes']}")
    # the mirror image at one loop: A, B at D5_L with the same couplings
    P = F3.own_parity_matrix(C); nL = P @ S.nD5
    def AB_at(phi):
        ms, mv, mf, _ = RG2.spectra_unit(R, g1['c'], g1['g'], g1['fam'], phi=phi)
        A_ = 0.0; B_ = 0.0
        for m2, cst, mult in ((ms, 1.5, 1.0), (mv, 5.0 / 6.0, 3.0), (np.concatenate(mf), 1.5, -2.0)):
            m2 = m2[np.abs(m2) > 1e-14]
            B_ += K64 * mult * float(np.sum(m2 ** 2)); A_ += K64 * mult * float(np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst)))
        return A_, B_, float(np.asarray(g1['c']) @ np.asarray(B.val(phi)))
    AR = AB_at(S.nD5); AL = AB_at(nL)
    res['mirror_one_loop'] = dict(D5=AR, mirror=AL, dA=AL[0] - AR[0], dB=AL[1] - AR[1], dlam=AL[2] - AR[2])
    log(f"one-loop GW coefficients at D5 (A, B, lam) {AR} and at its mirror image {AL}: differences "
        f"{AL[0] - AR[0]:+.2e} {AL[1] - AR[1]:+.2e} {AL[2] - AR[2]:+.2e}")
    m = RG2.matching(R, r, sig=sig, conv='M1', gw=gw, log=log)
    res['matching_M1'] = {k: v for k, v in m.items() if not k.startswith('_')}
    pr = m['modes']['proj']; ex = m['modes']['exact']
    log(f"own matching (rg2_lib): projected M_h {pr['Mh']:.6f} / {pr['Mh_dK1']:.6f} with dK1 (stored {fin['Mh']:.6f} / "
        f"{fin['Mh_dK1']:.6f}); exact {ex['Mh']} / {ex['Mh_dK1']} (spreads {ex['dl_spread']:.1e}, {ex['dK1_spread']:.1e}); "
        f"lam_dK1 {pr['lam_dK1']:+.9f} (stored {fin['dk1']['lam_dK1']:+.9f}); long-lived {pr['sm']['long_lived']} margin "
        f"{pr['sm']['margin_min']:.6f} [{time.time() - t0:.0f} s]")
    m2 = RG2.matching(R, r, sig=sig, conv='EXT', gw=gw, modes=('proj', 'exact'))
    res['matching_EXT'] = {k: v for k, v in m2.items() if not k.startswith('_')}
    log(f"own matching EXT: projected {m2['modes']['proj']['Mh_dK1']} exact {m2['modes']['exact']['Mh_dK1']}")
    h = RG2.hessian_own(R, g1['c'])
    res['hessian'] = h
    log(f"own Hessian at D5: zero modes {h['nzero']} (rank {h['rankT']} + 1), negative {h['n_neg']}, lowest non-zero "
        f"{h['lowest_nonzero']:.10f} (stored {fin['hess']['lowest_nonzero']:.10f}), zero-mode residual {h['zres']:.1e}, "
        f"levels {h['levels'][:4]}")
    try:
        iv = RG2.iv_own(R, g1, m['_light']['r'])
        res['iv'] = iv
        log(f"own (iv): tree {iv['tree']:+.7f} with CW {iv['CW']:+.7f} (stored {fin['iv_full']['CW']:+.7f}); fd err {iv['fd_err']}")
    except Exception as e_:
        res['iv'] = dict(error=repr(e_)); log('own (iv) failed:', repr(e_))
    # V4 and V6 by an own route
    lam = pr['lam_dK1']; mu = HE.ST.mend
    sm0 = RG2.sm_side(lam, mu)
    res['V'] = {}
    for nm, Mt, als, bld in (('V4', 172.57 + 0.30, 0.1180, 125.833), ('V6', 172.57, 0.1180 + 0.0009, 124.300),
                             ('V5', 172.57 - 0.30, 0.1180, 124.450)):
        t1 = time.time()
        smv = RG2.sm_side(lam, mu, Mt, als); delta = smv['yt'] - sm0['yt']
        x, ok, hist = F3.newton_own(HE, R, p, bc, sig, (a, y, s), log=None, delta=delta)
        ent = dict(Mt=Mt, als=als, delta_yt=delta, ok=ok, a=float(x[0]), y=float(x[1]), s=float(x[2]), steps=len(hist),
                   resid=hist[-1]['r'], builder=bld)
        if ok:
            rv = HE.evaluate(R, HE.c0_L1(R, p, x[0] * bc), float(x[1]), float(x[2]), want_gw=True)
            mv = RG2.matching(R, rv, sig=sig, conv='M1', modes=('proj',), Mt=Mt, als=als)
            ent.update(Mh_dK1=mv['modes']['proj']['Mh_dK1'], long_lived=mv['modes']['proj']['sm'].get('long_lived'),
                       k=mv['k'])
        res['V'][nm] = ent
        log(f"{nm} (M_t {Mt:.2f}, alpha_s {als:.4f}): delta y_t {delta:+.6f}; own Newton ok {ok} a {x[0]:.6f} -> M_h with "
            f"dK1 {ent.get('Mh_dK1')} (builder {bld}) [{time.time() - t1:.0f} s]")
finally:
    RG2.restore()
F3.dump(OUT / f'a02_k1record_run{RUN}.json', res)
log('written')
