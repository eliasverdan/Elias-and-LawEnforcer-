# Referee job g02 (Q4): ORDER at K1's iteration-1 GW coefficients with the referee's own seed.
# GL-S's multistart (gls_rg.flat_first: 11 special + 9 Sigma + nrand random starts, L-BFGS on the unit sphere) called
# directly, with 24 random starts and seed 9041311 (builder 20261147; GL-JN 77; its referee 20261111, 5150).
# Then own starts, not from GL-JN's kick routine: (a) 8 starts displaced from D5 along the lowest non-zero modes of the
# spherical Hessian (the light doublet level and the next one), sizes 0.05 and 0.3; (b) 8 starts displaced by 0.3 and
# 1.0 times a random tangent vector (seed 60221); (c) 4 starts in the doublet block alone (no Delta_R at all).
import math, json, time, importlib
import rg2_lib as RL2
importlib.reload(RL2)
gr = RL2.gr
t0 = time.time()
d = RL2.stored('S2_c1_it1.json'); fb = d['final_boundary']
RL2.restore(); RL2.setting(d['f_in'])
try:
    if 'k1' in CTX:
        r = CTX['k1']['r']; gw = CTX['k1']['gw']
    else:
        r = HE.evaluate(R, RL2.boundary(R, fb), fb['y'], fb['s'], want_gw=True); gw = RL2.gw_own(R, r)
    ce = np.asarray(gw['M1']['c'])
    log('max |own c_e - engine c_e|', float(np.abs(ce - np.asarray(r['gw']['c_e'])).max()))
    S = R.S; n = S.nD5; C = S.C
    SEED = 9041311; NRAND = 24
    ff, fv = gr.flat_first(S, ce, nrand=NRAND, seed=SEED)
    vD5 = float(fv.val_grad(n[None, :])[0][0])
    info = {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in ff['info'].items()}
    log(f"flat_first: {ff['nstarts']} starts (seed {SEED}, {NRAND} random): lowest {ff['minV']:+.3e}, D5 {ff['isD5']}, second "
        f"{ff['second']}, V(D5) {vD5:+.3e}, info {info} [{time.time() - t0:.0f} s]")
    out = dict(seed=SEED, nrand=NRAND, minV=float(ff['minV']), isD5=bool(ff['isD5']), second=ff['second'],
               nstarts=ff['nstarts'], info=info, V_D5=vD5, sec_flat=round(time.time() - t0, 1))
    RL2.dump(OUT / f'g02_order_k1_part1_run{RUN}.json', out)
    # own displaced starts
    Vpp = np.tensordot(ce, np.array(S.M.B.hess(n)), axes=1); g = ce @ np.array(S.M.B.grad(n))
    P = np.eye(C.n) - np.outer(n, n)
    w, U = np.linalg.eigh(P @ (0.5 * (Vpp + Vpp.T) - (g @ n) * np.eye(C.n)) @ P)
    nz = np.where(np.abs(w) > 1e-9)[0]
    starts = []; tags = []
    for j in (0, 1, 4, 5):
        for size in (0.05, 0.3):
            starts.append(n + size * U[:, nz[j]]); tags.append(f'mode{j}(eig {w[nz[j]]:.4f}) x {size}')
    rng = np.random.default_rng(60221)
    for size in (0.3, 0.3, 0.3, 0.3, 1.0, 1.0, 1.0, 1.0):
        k = rng.normal(size=C.n); k -= (k @ n) * n; k /= np.linalg.norm(k)
        starts.append(n + size * k); tags.append(f'random tangent x {size}')
    D = list(R.H.DOUB)
    for _ in range(4):
        k = np.zeros(C.n); k[D] = rng.normal(size=len(D)); starts.append(k); tags.append('doublet block only')
    starts = np.array([s / np.linalg.norm(s) for s in starts])
    res = []
    for st_, tg in zip(starts, tags):
        v, x = gr.sphere_min_lbfgs(fv, np.array([st_]), gtol=1e-10, ftol=1e-15)[0]
        inf = gr.orbit_info_S(S, x)
        res.append(dict(tag=tg, value=float(v), isD5=bool(gr.is_D5_S(inf)), normR=inf['normR'], normL=inf['normL'],
                        normP=inf['normP'], normS=inf['normS'], rankR=inf['rankR'], stab=inf['stab']))
        log(f"  own start [{tg}]: V {v:+.3e} D5 {res[-1]['isD5']} |R| {inf['normR']:.4f} |L| {inf['normL']:.4f} |P| "
            f"{inf['normP']:.4f} |S| {inf['normS']:.4f} stab {inf['stab']}")
    out['own_starts'] = res
    out['own_min'] = min(x['value'] for x in res)
    out['own_all_nonneg'] = bool(out['own_min'] >= vD5 - 1e-9)
    out['sec'] = round(time.time() - t0, 1)
    log(f"ORDER (referee): flat_first lowest {out['minV']:+.3e} D5 {out['isD5']}; own starts min {out['own_min']:+.3e}; "
        f"values of the own starts that do not return to D5: {[ (x['tag'], x['value']) for x in res if not x['isD5']]}")
    RL2.dump(OUT / f'g02_order_k1_run{RUN}.json', out)
finally:
    RL2.restore()
log(f'g02 done in {time.time() - t0:.0f} s')
