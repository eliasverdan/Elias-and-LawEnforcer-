# Referee job g05: K2 at its iteration-1 boundary with own read-outs (short form of g01): GW point, matching in both
# GW readings with projected and exact spectra, the Hessian's zero modes, (iv).
import math, json, time, importlib
import rg2_lib as RL2
importlib.reload(RL2)
t0 = time.time()
d = RL2.stored('S2_c2_it1.json'); fb = d['final_boundary']; fin = d['final']
s3p = RL2.stored('S3_c2_it0.json')
log('f_in of iteration 1 minus f_need of S3 iteration 0:', [a - b for a, b in zip(d['f_in'], s3p['f_need'])])
RL2.restore(); RL2.setting(d['f_in'])
try:
    r = HE.evaluate(R, RL2.boundary(R, fb), fb['y'], fb['s'], want_gw=True)
    gw = RL2.gw_own(R, r); m1 = gw['M1']
    log(f"own GW M1: mu* {m1['mu']:.9e} B {m1['B']:.10e} v {m1['v']:.9e} k {m1['k']:.10f} (stored k {fin['MWR_over_mR']:.10f}, "
        f"B {fin['base']['GW']['B']:.10e})")
    M = {c: RL2.matching(R, r, sig=1, conv=c, gw=gw, log=log) for c in ('M1', 'EXT')}
    hs_ = RL2.hessian_own(R, m1['c'])
    log(f"Hessian own: rank(T n) {hs_['rankT']}, zero modes {hs_['nzero']}, outside the span {hs_['zres']:.1e}, negative "
        f"{hs_['n_neg']}, lowest non-zero {hs_['lowest_nonzero']:.10f} (stored {fin['hess']['lowest_nonzero']:.10f}); levels "
        f"{hs_['levels'][:3]}")
    liE = RL2.light_own(R, m1['c'], 1)
    iv = RL2.iv_own(R, dict(c=m1['c'], g=m1['g'], fam=m1['fam'], v=m1['v'], mu=m1['mu']), liE['r'])
    log(f"(iv) own CW {iv['CW']:+.8f} (stored {fin['iv_full']['CW']:+.8f})")
    g_e, fam_e = R.hs.unpack(r['su'].sol(math.log(m1['mu'])))
    f_e = [float(cp['f']) for cp in fam_e]
    mgb = RL2.stored('M_c2_it1.json')
    mm = M['M1']['modes']
    log(f"OWN K2: M_h {mm['proj']['Mh']:.6f} / with dK1 {mm['proj']['Mh_dK1']:.6f} (stored {fin['Mh']:.6f} / "
        f"{fin['Mh_dK1']:.6f}); exact {mm['exact']['Mh_dK1']:.6f}; EXT {M['EXT']['modes']['proj']['Mh_dK1']:.6f}; EXT exact "
        f"{M['EXT']['modes']['exact']['Mh_dK1']:.6f}; builder V0-V3 {[mgb['V'][k]['Mh'] for k in ('V0', 'V1', 'V2', 'V3')]}")
    log('f(mu*) own', f_e, 'stored', fin['majorana']['f_mu_e'])
    RL2.dump(OUT / f'g05_record_k2_run{RUN}.json', dict(gw=gw, matching=M, hess=hs_, iv=iv, f_mu_e=f_e))
finally:
    RL2.restore()
log(f'g05 done in {time.time() - t0:.0f} s')
