"""Referee GL-M, check 2b: the direction rule at the decisive point nearest R, with the referee's own couplings at mu*
(ref_window.py's step and down-run) and a different multistart: W1's 11 special starts + GL-S's 9 Sigma starts + 24 random
starts with seed 20261107 (GL-M used seed 77 and 16 random). Minimiser: GL-S's FastVS / W1's sphere_min_lbfgs (engine).
Point: P_A (0.5681, D) at Lambda_b = 2.43062e15 GeV (GL-M's L_hi), and P_A (1e-5, H) at 2.18938e15 GeV."""
import sys, math, json, importlib.util, pathlib, time
sys.dont_write_bytecode = True
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('rw', HERE / 'ref_window.py'); rw = importlib.util.module_from_spec(spec)
JOBS = [(float(a.split(',')[0]), a.split(',')[1], float(a.split(',')[2])) for a in sys.argv[1:]] or \
       [(0.5681, 'D', 2.43062e15), (1e-5, 'H', 2.18938e15)]
sys.argv = [sys.argv[0]]
spec.loader.exec_module(rw)
S = rw.S; gr = rw.gr
fit = gr.fit_F(0.5)
out = []
for fm, pat, Lb in JOBS:
    t0 = time.time()
    fam = [{'f': fm * rw.PATS[pat][i], 'y': fit['y'] if i == 2 else 0.0, 's': fit['s'] if i == 2 else 0.0} for i in range(3)]
    up = rw.UpRun(fam, 1.003331e15, -2.5, top=5e15)
    sd = rw.down(up, Lb, 1e4)
    ts = np.linspace(math.log(Lb), math.log(rw.MR), 600)
    v = np.array([rw.lamD5(sd, t) for t in ts]); k = np.where(v <= 0)[0][0]
    from scipy.optimize import brentq
    tstar = brentq(lambda t: rw.lamD5(sd, t), ts[k], ts[k - 1], xtol=1e-13)
    cs = sd.sol(tstar)
    fv = gr.FastVS(S, cs)
    rng = np.random.default_rng(20261107)
    starts = list(S.sp.values()) + list(gr.sigma_starts(S).values()) + [rng.normal(size=S.C.n) for _ in range(24)]
    pol = gr.sphere_min_lbfgs(fv, np.array(starts), gtol=1e-10, ftol=1e-14)
    vbest, xbest = pol[0]
    info = gr.orbit_info_S(S, xbest)
    # value of V_4 at the unit D5 vector, and the lowest non-D5 local minimum found
    vD5 = float(cs @ S.vD5)
    others = []
    for val, x in pol:
        inf = gr.orbit_info_S(S, x)
        if not gr.is_D5_S(inf):
            others.append(float(val))
    r = dict(case=(fm, pat), Lb=Lb, mustar=math.exp(tstar), minV=float(vbest), V_D5_at_mustar=vD5, isD5=bool(gr.is_D5_S(info)),
             stab=info['stab'], n_starts=len(starts), lowest_nonD5=(min(others) if others else None), n_nonD5=len(others),
             sph_hess_min=S.sph_hess_min(cs), sec=round(time.time() - t0, 1))
    out.append(r)
    print(json.dumps(r, default=float), flush=True)
with open(HERE / 'ref_flat_output.jsonl', 'a', encoding='utf-8') as fo:
    for r in out:
        fo.write(json.dumps(r, default=float) + '\n')
