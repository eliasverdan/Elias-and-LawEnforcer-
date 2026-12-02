"""rz_bubble (d) redone (its LSODA call with dense output crashed on a repeated time, as GL-Z's D4): one F_UV = 400 point
(Z-A D F(0.5), Lambda_b = 2.0609e15) with GLS.beta_c itself and LSODA (no dense output; events still located), against
my DOP853 run: the D5 zero before the stop is not an integrator artefact."""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '2'
import sys, math, json, pathlib, time
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.integrate import solve_ivp
import rz_common as R
import rz_point as P

ctx = P.Ctx(); S = ctx.S; fit = R.gr.fit_F(0.5)
out = {}
for Lb in (2.0609e15, 7.517e14):
    tr = P.traj_ZA(ctx, Lb, 'D', fit, 400.0)
    tb = math.log(Lb)

    def rhsB(t, c):
        Y = tr.Y(t); g2 = ctx.gauge.g2(t)
        g = {'4': math.sqrt(g2[0]), 'L': math.sqrt(g2[1]), 'R': math.sqrt(g2[2])}
        fam = [{s: float(Y[i, jj]) for jj, s in enumerate(S.names)} for i in range(3)]
        return R.gr.GLS.beta_c(S, c, g, fam)

    def evc(t, c):
        return 1e9 - np.abs(c).max()
    evc.terminal = True

    def evd(t, c):
        return c @ ctx.vD5
    evd.direction = -1
    t0 = time.time()
    res = {}
    for meth in ('LSODA', 'Radau'):
        try:
            sB = solve_ivp(rhsB, (tb, R.TR), 1e4 * S.cN, method=meth, rtol=1e-9, atol=1e-12, dense_output=False,
                           events=[evc, evd])
            zB = sB.t_events[1]
            res[meth] = dict(stop=float(math.exp(sB.t[-1] - tb)), zero=(float(math.exp(zB[0] - tb)) if len(zB) else None),
                             status=int(sB.status), nfev=int(sB.nfev))
        except Exception as e:                                   # noqa: BLE001
            res[meth] = dict(error=str(e))
    p, _ = P.gw(ctx, tr, Lb, 1e4)
    res['mine_DOP853'] = dict(stop=p['stop_over_Lb'], zero=p.get('mustar_over_Lb'), MWR_over_mR=p['MWR'] / R.MR, B=p['B'])
    out[f'{Lb:.4e}'] = res
    print(f'Z-A D F(0.5), F_UV 400, Lambda_b {Lb:.4e}: {res} ({time.time() - t0:.0f} s)', flush=True)
json.dump(out, open(HERE / 'rz_cross400_output.json', 'w'), indent=1, default=float)
