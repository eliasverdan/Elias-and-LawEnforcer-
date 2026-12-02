# Referee job g07 (Q4, the second candidate): ORDER at K2's iteration-1 GW coefficients with the referee's own seed
# (GL-S's multistart called directly: 24 random + 11 special + 9 Sigma starts, seed 9041312), and 6 own displaced
# starts (lowest non-zero Hessian modes x 0.3; random tangent vectors x 1.0, seed 60222).
import math, json, time, importlib
import rg2_lib as RL2
importlib.reload(RL2)
gr = RL2.gr
t0 = time.time()
d = RL2.stored('S2_c2_it1.json'); fb = d['final_boundary']
RL2.restore(); RL2.setting(d['f_in'])
try:
    r = HE.evaluate(R, RL2.boundary(R, fb), fb['y'], fb['s'], want_gw=True); gw = RL2.gw_own(R, r)
    ce = np.asarray(gw['M1']['c'])
    S = R.S; n = S.nD5; C = S.C
    SEED = 9041312; NRAND = 24
    ff, fv = gr.flat_first(S, ce, nrand=NRAND, seed=SEED)
    vD5 = float(fv.val_grad(n[None, :])[0][0])
    info = {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in ff['info'].items()}
    log(f"flat_first at K2: {ff['nstarts']} starts (seed {SEED}, {NRAND} random): lowest {ff['minV']:+.3e}, D5 {ff['isD5']}, "
        f"second {ff['second']}, V(D5) {vD5:+.3e}, info {info} [{time.time() - t0:.0f} s]")
    out = dict(seed=SEED, nrand=NRAND, minV=float(ff['minV']), isD5=bool(ff['isD5']), second=ff['second'],
               nstarts=ff['nstarts'], info=info, V_D5=vD5, sec_flat=round(time.time() - t0, 1))
    RL2.dump(OUT / f'g07_order_k2_part1_run{RUN}.json', out)
    Vpp = np.tensordot(ce, np.array(S.M.B.hess(n)), axes=1); g = ce @ np.array(S.M.B.grad(n))
    P = np.eye(C.n) - np.outer(n, n)
    w, U = np.linalg.eigh(P @ (0.5 * (Vpp + Vpp.T) - (g @ n) * np.eye(C.n)) @ P)
    nz = np.where(np.abs(w) > 1e-9)[0]
    starts = [n + 0.3 * U[:, nz[0]], n + 0.3 * U[:, nz[4]]]; tags = ['mode0 x 0.3', 'mode4 x 0.3']
    rng = np.random.default_rng(60222)
    for _ in range(4):
        k = rng.normal(size=C.n); k -= (k @ n) * n; k /= np.linalg.norm(k)
        starts.append(n + k); tags.append('random tangent x 1.0')
    res = []
    for st_, tg in zip(starts, tags):
        st_ = st_ / np.linalg.norm(st_)
        v, x = gr.sphere_min_lbfgs(fv, np.array([st_]), gtol=1e-10, ftol=1e-15)[0]
        inf = gr.orbit_info_S(S, x)
        res.append(dict(tag=tg, value=float(v), isD5=bool(gr.is_D5_S(inf))))
        log(f"  own start [{tg}]: V {v:+.3e} D5 {res[-1]['isD5']}")
    out['own_starts'] = res
    out['sec'] = round(time.time() - t0, 1)
    RL2.dump(OUT / f'g07_order_k2_run{RUN}.json', out)
finally:
    RL2.restore()
log(f'g07 done in {time.time() - t0:.0f} s')
