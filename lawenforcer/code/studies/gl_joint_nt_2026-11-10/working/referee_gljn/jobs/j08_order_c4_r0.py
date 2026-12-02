"""Referee job 8 (Q6, extra): the same second-order analysis at C4 (the JOINT candidate at the best-fit angles), with a
reduced multistart (8 random starts, another seed) and four kicks. Reduced for time."""
import importlib, math, time
import ref_lib as RL_
importlib.reload(RL_)
gr = RL_.gr

d = RL_.stored(4, 1); fb = d['final_boundary']
st = RL_.my_setting(d['f_in'])
c0 = RL_.boundary(R, fb)
out = {}
try:
    r = HE.evaluate(R, c0, fb['y'], fb['s'], want_gw=True)
    gw = r['gw']; ce = np.asarray(gw['c_e']); S = R.S; C = S.C; n = S.nD5
    log(f"C4: GW {gw['conv']} MWR/mR {gw['MWR'] / RL_.MR:.6f} v {gw['v']:.6e} (stored {d['final']['base']['GW']['v']:.6e})")
    Vpp = np.tensordot(ce, S.H_D5, axes=1); g = ce @ S.gD5
    P = np.eye(C.n) - np.outer(n, n)
    Hs = P @ (Vpp - (g @ n) * np.eye(C.n)) @ P
    w = np.linalg.eigvalsh(0.5 * (Hs + Hs.T))
    rankT = int(np.linalg.matrix_rank(C.t @ n, tol=1e-9))
    nzero = int((np.abs(w) < 1e-9).sum())
    low = w[np.abs(w) >= 1e-9][:6]
    log(f"(a) zero modes {nzero} (rank T n {rankT} + 1); negative eigenvalues {(w < -1e-9).sum()}; lowest non-zero "
        f"{low.tolist()}")
    out['hessian'] = dict(nzero=nzero, rankT=rankT, n_neg=int((w < -1e-9).sum()), low=low.tolist())
    t0 = time.time()
    ff, fv = gr.flat_first(S, ce, nrand=8, seed=5150)
    log(f"(b) flat_first, 8 random starts, seed 5150: minV {ff['minV']:+.3e} isD5 {ff['isD5']} second {ff['second']} nstarts "
        f"{ff['nstarts']} [{time.time() - t0:.0f} s]")
    out['order'] = dict(minV=float(ff['minV']), isD5=bool(ff['isD5']), second=ff['second'], nstarts=ff['nstarts'])
    rng = np.random.default_rng(99); kicks = []
    for size in (0.1, 0.5):
        for nm in ('all', 'PS'):
            idx = np.arange(C.n) if nm == 'all' else np.concatenate([np.arange(C.off[x], C.off[x] + 2 * C.nc[x])
                                                                     for x in ('P', 'S')])
            k = np.zeros(C.n); k[idx] = rng.normal(size=len(idx)); k -= (k @ n) * n
            s0 = n + size * k / np.linalg.norm(k); s0 /= np.linalg.norm(s0)
            v, x = gr.sphere_min_lbfgs(fv, np.array([s0]), gtol=1e-10, ftol=1e-15)[0]
            kicks.append(dict(size=size, block=nm, value=float(v), isD5=bool(gr.is_D5_S(gr.orbit_info_S(S, x)))))
            log(f"(c) kick {size} in {nm}: -> {v:+.3e} isD5 {kicks[-1]['isD5']}")
    out['kicks'] = kicks
finally:
    RL_.restore()
RL_.dump(OUT / f'j08_order_c4_run{RUN}.json', out)
