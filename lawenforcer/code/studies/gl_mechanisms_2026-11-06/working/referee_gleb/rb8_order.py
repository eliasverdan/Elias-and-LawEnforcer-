"""Item 4: ORDER at H*'s GW coefficients c_e = c(mu*) (191 couplings, the PQ-charged ones included; from rb1_hstar's
own down-run). V_4 and its gradient from GL-S's FastVS evaluator (model code); the starts and the minimiser are the
referee's own: f(p) = V_4(p/|p|) + (|p|^2 - 1)^2, scipy L-BFGS-B. Starts: W1's 11 special directions and GL-S's 9 Sigma
starts (as the record), 32 Gaussian starts (seed 2029), and 16 mixed starts n_D5 + t x (x random in Phi + Sigma, in
Phi + Sigma + Delta_L, or in all fields; t in 0.3-1). Then a stress test: the charged part of c_e scaled by 2, 3, 5
(not a physics point). At mu*, V_4(n_D5) = 0 exactly, so ORDER holds iff min V_4 on the sphere >= -1e-9 and sits at D5.
Usage: python rb8_order.py -> rb8_order.json"""
import sys, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import minimize
import rb_lib as R
gr = R.gr

HERE = pathlib.Path(__file__).resolve().parent
arr = np.load(HERE / 'rb1_hstar_P1_arrays.npz')
c_e = arr['c_e']
S = R.build_model(); C = S.C; n = S.nD5
R.log(f'c_e: V_4(n_D5) {float(c_e @ S.vD5):+.3e}; max |charged| {np.abs(c_e[R.NN:]).max():.5f}; max |neutral| '
      f'{np.abs(c_e[:R.NN]).max():.5f}')


def minimise(fv, x0):
    def obj(p):
        r = np.sqrt(p @ p); q = p / r
        v, g = fv.val_grad(q[None, :]); v = float(v[0]); g = g[0]
        gp = (g - (g @ q) * q) / r
        return v + (r * r - 1) ** 2, gp + 4 * (r * r - 1) * p
    res = minimize(obj, x0 / np.linalg.norm(x0), jac=True, method='L-BFGS-B',
                   options=dict(maxiter=20000, gtol=1e-12, ftol=1e-15))
    q = res.x / np.linalg.norm(res.x)
    return float(fv.val_grad(q[None, :])[0][0]), q


rng = np.random.default_rng(2029)
blk = {nm: np.arange(C.off[nm], C.off[nm] + 2 * C.nc[nm]) for nm in ('R', 'L', 'P', 'S')}
starts = [('special:' + k, v) for k, v in S.sp.items()] + [('sigma:' + k, v) for k, v in gr.sigma_starts(S).items()]
starts += [(f'gauss{i}', rng.normal(size=C.n)) for i in range(32)]
for i in range(16):
    x = np.zeros(C.n)
    sel = [('P', 'S'), ('P', 'S', 'L'), ('R', 'L', 'P', 'S')][i % 3]
    for nm in sel:
        x[blk[nm]] = rng.normal(size=len(blk[nm]))
    x /= np.linalg.norm(x)
    t = [0.3, 0.5, 0.7, 1.0][i % 4]
    starts.append((f'mixed{i}:{"+".join(sel)}:t{t}', n + t * x))
res = dict(nstarts=len(starts), runs={})
for tag, scale in (('c_e', 1.0), ('charged x2', 2.0), ('charged x3', 3.0), ('charged x5', 5.0)):
    t0 = time.time()
    c = c_e.copy(); c[R.NN:] *= scale
    fv = gr.FastVS(S, c)
    vD5 = float(fv.val_grad(n[None, :])[0][0])
    sts = starts if scale == 1.0 else starts[:20] + starts[20:20 + 12] + starts[52:]
    out = []
    for nm, x0 in sts:
        v, q = minimise(fv, x0)
        out.append((v, nm, q))
    out.sort(key=lambda z: z[0])
    vmin, nmin, qmin = out[0]
    info = gr.orbit_info_S(S, qmin)
    isd5 = bool(gr.is_D5_S(info))
    # the lowest minimum that is not on the D5 orbit
    nond5 = None
    for v, nm, q in out:
        inf = gr.orbit_info_S(S, q)
        if not gr.is_D5_S(inf):
            nond5 = dict(v=v, start=nm, info={k: (float(x) if isinstance(x, (float, np.floating)) else x) for k, x in inf.items()})
            break
    nd5 = sum(1 for v, nm, q in out if gr.is_D5_S(gr.orbit_info_S(S, q)))
    res['runs'][tag] = dict(V_D5=vD5, minV=vmin, start_of_min=nmin, min_isD5=isd5, n_D5_basins=nd5, n_starts=len(sts),
                            lowest_nonD5=nond5, info_min={k: (float(x) if isinstance(x, (float, np.floating)) else x)
                                                          for k, x in info.items()},
                            sec=round(time.time() - t0, 1))
    R.log(f'{tag}: V(D5) {vD5:+.3e}; min V {vmin:+.4e} from {nmin} (D5: {isd5}); D5 basins {nd5}/{len(sts)}; lowest '
          f'non-D5 {None if nond5 is None else round(nond5["v"], 8)} ({None if nond5 is None else nond5["start"]}; '
          f'{None if nond5 is None else nond5["info"]}) [{time.time() - t0:.0f} s]')
    del fv
    R.jdump(res, HERE / 'rb8_order.json')
R.log('done')
