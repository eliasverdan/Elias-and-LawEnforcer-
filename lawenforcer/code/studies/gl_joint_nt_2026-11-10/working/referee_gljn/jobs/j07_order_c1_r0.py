"""Referee job 5 (Q6): ORDER and the local minimum at C1 with own seeds and an own second-order analysis.
(a) own spherical Hessian at D5 at the GW coefficients: full spectrum, number of zero modes against the number of
    Goldstone directions (rank of T n), the lowest non-zero eigenvalues and what they are;
(b) GL-S's multistart (flat_first) with another seed and 24 random starts;
(c) kicked starts from D5 with other seeds and larger kicks (0.05 and 0.3), every block."""
import importlib, math, time
import ref_lib as RL_
importlib.reload(RL_)
gr = RL_.gr

d = RL_.stored(1, 1); fb = d['final_boundary']
st = RL_.my_setting(d['f_in'])
c0 = RL_.boundary(R, fb)
out = {}
try:
    r = HE.evaluate(R, c0, fb['y'], fb['s'], want_gw=True)
    gw = r['gw']; ce = np.asarray(gw['c_e']); S = R.S; C = S.C; n = S.nD5
    log(f"GW {gw['conv']} mu* {gw['mu_e']:.6e}; max |c_e - stored| not available (c_e is not stored); V4(n) {float(ce @ S.vD5):+.3e}")
    # ---- (a) own spherical Hessian
    Vpp = np.tensordot(ce, S.H_D5, axes=1); g = ce @ S.gD5
    P = np.eye(C.n) - np.outer(n, n)
    Hs = P @ (Vpp - (g @ n) * np.eye(C.n)) @ P
    w, U = np.linalg.eigh(0.5 * (Hs + Hs.T))
    Tn = (C.t @ n)                                     # (n_gen, n)
    rankT = int(np.linalg.matrix_rank(Tn, tol=1e-9))
    nzero = int((np.abs(w) < 1e-9).sum())
    grad_tan = float(np.linalg.norm(P @ g))
    low = w[np.abs(w) >= 1e-9][:12]
    # which block carries the lowest non-zero modes
    blk = {nm: np.arange(C.off[nm], C.off[nm] + 2 * C.nc[nm]) for nm in ('R', 'L', 'P', 'S')}
    desc = []
    for k in np.where(np.abs(w) >= 1e-9)[0][:8]:
        u = U[:, k]
        desc.append(dict(eig=float(w[k]), **{nm: float(np.sum(u[idx] ** 2)) for nm, idx in blk.items()},
                         doublet=float(np.sum(u[list(R.H.DOUB)] ** 2))))
    # zero modes: are they all Goldstone directions?
    Z = U[:, np.abs(w) < 1e-9]
    Ug, sv, _ = np.linalg.svd(np.concatenate([Tn.T, n[:, None]], axis=1), full_matrices=False)
    Ug = Ug[:, sv > 1e-9 * sv.max()]
    zres = float(np.linalg.norm(Z - Ug @ (Ug.T @ Z)))
    log(f"(a) spherical Hessian: tangent gradient {grad_tan:.2e}; zero modes {nzero} (expected rank T n {rankT} + 1 for n "
        f"= {rankT + 1}); zero modes outside span(T n, n): {zres:.2e}; min eig {w.min():+.3e}; lowest non-zero {low.tolist()}")
    for e in desc:
        log(f"    {e}")
    out['hessian'] = dict(grad_tan=grad_tan, nzero=nzero, rankT=rankT, zres=zres, min=float(w.min()), low=low.tolist(),
                          desc=desc, n_neg=int((w < -1e-9).sum()))
    # ---- (b) multistart with another seed
    t0 = time.time()
    ff, fv = gr.flat_first(S, ce, nrand=24, seed=20261111)
    vD5 = float(fv.val_grad(n[None, :])[0][0])
    log(f"(b) flat_first, 24 random starts, seed 20261111: minV {ff['minV']:+.3e} isD5 {ff['isD5']} second {ff['second']} "
        f"nstarts {ff['nstarts']} info {ff['info']} V(D5) {vD5:+.3e} [{time.time() - t0:.0f} s]")
    out['order'] = dict(minV=float(ff['minV']), isD5=bool(ff['isD5']), second=ff['second'], nstarts=ff['nstarts'],
                        info={k: (float(v) if not isinstance(v, int) else v) for k, v in ff['info'].items()}, V_D5=vD5)
    # ---- (c) kicks
    t0 = time.time()
    rng = np.random.default_rng(424242)
    idxs = dict(blk); idxs['all'] = np.arange(C.n)
    kicks = []
    for size in (0.05, 0.3):
        for nm, idx in idxs.items():
            k = np.zeros(C.n); k[idx] = rng.normal(size=len(idx)); k -= (k @ n) * n
            s0 = n + size * k / np.linalg.norm(k); s0 /= np.linalg.norm(s0)
            v, x = gr.sphere_min_lbfgs(fv, np.array([s0]), gtol=1e-10, ftol=1e-15)[0]
            info = gr.orbit_info_S(S, x)
            kicks.append(dict(size=size, block=nm, value=float(v), isD5=bool(gr.is_D5_S(info)), start_V=float(
                fv.val_grad(s0[None, :])[0][0])))
            log(f"(c) kick {size} in {nm}: start V {kicks[-1]['start_V']:+.3e} -> {v:+.3e} isD5 {kicks[-1]['isD5']}")
    out['kicks'] = kicks
    log(f"(c) kicks done [{time.time() - t0:.0f} s]; min {min(k['value'] for k in kicks):+.3e}; all D5 "
        f"{all(k['isD5'] for k in kicks)}")
finally:
    RL_.restore()
RL_.dump(OUT / f'j05_order_c1_run{RUN}.json', out)
