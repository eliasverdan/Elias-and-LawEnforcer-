# Referee job g01 (Q3, Q4, Q6): K1 at its iteration-1 boundary with own read-outs (rg2_lib).
# Stored numbers of the builder are read only for the comparison printed at the end.
import math, json, time, importlib
import rg2_lib as RL2
importlib.reload(RL2)
t0 = time.time()
d = RL2.stored('S2_c1_it1.json'); fb = d['final_boundary']; fin = d['final']
s3p = RL2.stored('S3_c1_it0.json')
log('Q6: f_in of iteration 1 minus f_need of S3 iteration 0:', [a - b for a, b in zip(d['f_in'], s3p['f_need'])])
A = json.load(open(HE.GLMF / 'glhe' / 'out' / 'A.json'))
log('boundary: p', fb['p'], 'equal to P134', fb['p'] == HE.P134, '| bhat minus A b_R6 max',
    float(np.abs(np.array(fb['bhat']) - np.array(A['b_R6'])).max()), '| a', fb['a'], 'A a', A['a'], '| Lb', fb['Lb'])
RL2.restore(); RL2.setting(d['f_in'])
try:
    c0 = RL2.boundary(R, fb)
    r = HE.evaluate(R, c0, fb['y'], fb['s'], want_gw=True)
    assert r['adm']
    gw = RL2.gw_own(R, r)
    m1 = gw['M1']; ex = gw['EXT']
    log(f"own GW M1: mu* {m1['mu']:.9e} A {m1['A']:+.10f} B {m1['B']:.10e} v {m1['v']:.9e} MWR {m1['MWR']:.9e} k "
        f"{m1['k']:.10f} | parts {m1['parts']} | sign changes of lam_D5 on [m_R, Lb] {gw['n_sign_changes']}; lam at Lb "
        f"{gw['lam_at_Lb']:+.5f}, at m_R {gw['lam_at_mR']:+.3e}")
    log(f"own GW EXT (at m_R): lam {ex['lam']:+.6e} A {ex['A']:+.10f} B {ex['B']:.10e} v {ex['v']:.9e} k {ex['k']:.10f}")
    eg = r['gw']
    log(f"engine GW: conv {eg['conv']} mu_e {eg['mu_e']:.9e} A {eg['A']:+.10f} B {eg['B']:.10e} v {eg['v']:.9e} MWR "
        f"{eg['MWR']:.9e}")
    out = dict(f_in=d['f_in'], fb={k: v for k, v in fb.items()}, gw=gw)
    # Majorana couplings at the GW point (own read: the packed couplings of the up-run at mu*)
    g_e, fam_e = R.hs.unpack(r['su'].sol(math.log(m1['mu'])))
    f_e = [float(cp['f']) for cp in fam_e]
    M_e = [fi * m1['v'] / math.sqrt(2) for fi in f_e]
    log('f_i(mu*) own', f_e, ' M_i = f_i v / sqrt2', M_e, ' stored f_mu_e', fin['majorana']['f_mu_e'], ' stored M',
        fin['majorana']['M'])
    out['majorana'] = dict(f_mu_e=f_e, M=M_e)
    # Delta_L levels at the GW coefficients
    C = R.S.C
    sl = slice(C.off['L'], C.off['L'] + 2 * C.nc['L'])
    VppE = np.tensordot(np.asarray(m1['c']), np.array(R.S.M.B.hess(R.S.nD5)), axes=1)
    wL = np.linalg.eigvalsh(0.5 * (VppE[sl, sl] + VppE[sl, sl].T))
    lv = []
    for x in wL:
        if lv and abs(x - lv[-1][0]) < 1e-7:
            lv[-1][1] += 1
        else:
            lv.append([float(x), 1])
    ML = [(math.sqrt(a) * m1['v'] / m1['MWR'], n_) for a, n_ in lv]
    log('Delta_L levels (M/M_WR, multiplicity) own', ML, ' stored', fin['L_levels']['M_over_MWR'])
    out['L_levels'] = ML
    # the matching, both GW readings, projected and exact spectra
    M = {}
    for conv in ('M1', 'EXT'):
        M[conv] = RL2.matching(R, r, sig=1, conv=conv, gw=gw, log=log)
        mm = M[conv]
        log(f"  {conv}: lam_h {mm['lam_h']:.12f} (deg {mm['deg']}), engine direction inside the level {mm['overlap']:.12f}, "
            f"RG {mm['RG']:+.3e}, plane chk {mm['plane']['chk']:+.1e} odd {mm['plane']['odd']:+.1e}, lD {mm['plane']['lD']:+.6e}, "
            f"tree heavy {mm['tree']['n_heavy']} min {mm['tree']['heavy_min']:.6f} J dropped {mm['tree']['J_dropped']:.1e}, "
            f"counts {mm['counts']}, poly chk {mm['chk_poly']:.1e}")
    out['matching'] = M
    # independence of the direction inside the 4-fold light level: rotate r inside the level and redo the plane
    li = M['M1']['_light']
    rng = np.random.default_rng(271828)
    rot = []
    for _ in range(3):
        q = li['E0'] @ rng.normal(size=li['deg']); q /= np.linalg.norm(q)
        pl = RL2.plane_own(R, r['sd'].sol(math.log(HE.ST.mend)), q, li['Vpp'])
        rot.append((pl['K'], pl['Lh']))
    log('plane (K, Lh) for three random directions inside the light level:', rot, ' against', M['M1']['plane']['K'],
        M['M1']['plane']['Lh'])
    out['rot'] = rot
    # (iv)
    gwp = dict(c=m1['c'], g=m1['g'], fam=m1['fam'], v=m1['v'], mu=m1['mu'])
    # light direction at the GW coefficients: own lowest doublet level, the engine's neutral direction projected on it
    liE = RL2.light_own(R, m1['c'], 1)
    iv = RL2.iv_own(R, gwp, liE['r'])
    log(f"(iv) own: dim {iv['dim']} lam_col {iv['lam_col']:.10f} lam_light {iv['lam_light']:.10f} tree {iv['tree']:+.8f} "
        f"dcol {iv['dcol']:+.8f} dlight {iv['dlight']:+.8f} CW {iv['CW']:+.8f} fd {iv['fd_err']} | stored tree "
        f"{fin['iv_full']['tree']:+.8f} dcol {fin['iv_full']['dcol']:+.8f} CW {fin['iv_full']['CW']:+.8f}")
    out['iv'] = iv
    # the Hessian on the sphere at the GW coefficients
    hs_ = RL2.hessian_own(R, m1['c'])
    log(f"Hessian own: dim {hs_['dim']}, V(D5) {hs_['V_D5']:+.2e}, generators {hs_['n_gen']}, rank(T n) {hs_['rankT']}, zero "
        f"modes {hs_['nzero']} (largest |eig| among them {hs_['gap_zero']:.1e}), outside span(T n, n) {hs_['zres']:.1e}, "
        f"H on the orbit {hs_['orbit_is_zero']:.1e}, negative {hs_['n_neg']}, lowest non-zero {hs_['lowest_nonzero']:.10f}, "
        f"tangent gradient {hs_['grad_tan']:.1e}")
    log('  low levels (value, multiplicity):', hs_['levels'])
    log('  lowest modes:', hs_['desc'][:6])
    out['hess'] = hs_
    # Lam_h along the light direction from mu_e to Lambda_b (N2's second clause)
    ts = np.linspace(math.log(m1['mu']), math.log(HE.LB), 60)
    rr = M['M1']['_light']['r']
    lhs = [float(r['sd'].sol(t) @ np.asarray(R.S.M.B.val(rr))) for t in ts]
    log(f'Lam_h(mu) along the light direction on [mu*, Lambda_b]: min {min(lhs):.6f} max {max(lhs):.6f}; stored Lh_min',
        fin['base'].get('Lh_min'))
    out['Lh_range'] = [min(lhs), max(lhs)]
    # comparison with the stored record
    mm = M['M1']['modes']['proj']; mt = fin['base']['match']; dk = fin['dk1']
    cmp_ = dict(k=M['M1']['k'] - fin['MWR_over_mR'], B=m1['B'] - fin['base']['GW']['B'], v=m1['v'] / fin['base']['GW']['v'] - 1,
                K=M['M1']['plane']['K'] - mt['K'], Lh=M['M1']['plane']['Lh'] - mt['Lam_h'], tree=M['M1']['tree']['dl'] - mt['dl_mf'],
                dl1=mm['dl_1loop'] - mt['dl_1loop'], lam=mm['lam'] - mt['lam_mR'], Mh=mm['Mh'] - fin['Mh'],
                dK1=mm['dK1'] - dk['dK1'], lam_dK1=mm['lam_dK1'] - dk['lam_dK1'], Mh_dK1=mm['Mh_dK1'] - fin['Mh_dK1'],
                iv=iv['CW'] - fin['iv_full']['CW'], hess=hs_['lowest_nonzero'] - fin['hess']['lowest_nonzero'])
    log('OWN minus STORED:', cmp_)
    log(f"OWN: M_h {mm['Mh']:.6f} / with dK1 {mm['Mh_dK1']:.6f} (stored {fin['Mh']:.6f} / {fin['Mh_dK1']:.6f}); exact "
        f"spectra {M['M1']['modes']['exact']['Mh_dK1']:.6f}; EXT {M['EXT']['modes']['proj']['Mh_dK1']:.6f}; EXT exact "
        f"{M['EXT']['modes']['exact']['Mh_dK1']:.6f}")
    mgb = RL2.stored('M_c1_it1.json')
    log('builder V0-V3:', [mgb['V'][k]['Mh'] for k in ('V0', 'V1', 'V2', 'V3')], 'other convention', mgb['other_convention'])
    out['cmp'] = cmp_
    CTX['k1'] = dict(r=r, gw=gw, fb=fb, f_in=d['f_in'], M=M)
    RL2.dump(OUT / f'g01_record_k1_run{RUN}.json', out)
finally:
    RL2.restore()
log(f'g01 done in {time.time() - t0:.0f} s')
