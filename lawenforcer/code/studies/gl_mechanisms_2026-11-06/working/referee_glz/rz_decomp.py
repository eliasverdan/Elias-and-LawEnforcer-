"""Priority 1: the mechanism behind LOST and RUNAWAY at one reference point (Z-A D F(0.5), Lambda_b = 1e16 GeV,
F_UV = 100, lambda_N = 1e4), with my own trajectory (upward shooting) and my own integrators:
  run A: my vectorised functional (= GLS.beta_c to 5e-16), DOP853 rtol 1e-10, with the cumulative contribution of each
         term (scalar loops S, gauge box G, Yukawa box F, anomalous dimensions A) to V_4 along every probe;
  run B: GLS.beta_c itself (GL-S's loop code), LSODA rtol 1e-9 atol 1e-12 (another integrator family).
Also the same at the grid point 1.2039e16 for a direct comparison with the REF record (f(m_R), y_3, s_3 at Lambda_b,
mu*/Lambda_b, stop/Lambda_b)."""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '2'
import sys, math, time, json, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.integrate import solve_ivp
import rz_common as R
import rz_point as P

t00 = time.time()
ctx = P.Ctx(); S = ctx.S; K = S.K; NP = len(ctx.pnames)
fit = R.gr.fit_F(0.5)
print(f'engine {ctx.build:.1f} s; fit F(0.5): y = {fit["y"]:.6f}, s = {fit["s"]:.6f}', flush=True)
res = {}
for Lb in (1.0e16, float(np.logspace(14, math.log10(2.4e18), 41)[19])):
    t0 = time.time()
    tr = P.traj_ZA(ctx, Lb, 'D', fit, 100.0)
    tb = math.log(Lb)
    Yt = tr.Y(tb); Ym = tr.Y(R.TR)
    print(f'\nLambda_b = {Lb:.6e}: trajectory {time.time() - t0:.1f} s, info {tr.info}', flush=True)
    print(f'   at Lambda_b: f = {Yt[:, 0]}, y3 = {Yt[2, 1]:.6f}, s3 = {Yt[2, 2]:.6f}; at m_R: f = {Ym[:, 0]}, '
          f'y3 = {Ym[2, 1]:.10f}, s3 = {Ym[2, 2]:.10f}', flush=True)
    t1 = time.time()
    sol = P.down(ctx, tr, Lb, 1e4, with_terms=True)
    p, _ = P.gw(ctx, tr, Lb, 1e4, sol=sol)
    print(f'   down-run (DOP853, with terms) {time.time() - t1:.1f} s: status {sol.status}, stop/Lb {p["stop_over_Lb"]:.6f}, '
          f'runaway {p["runaway"]}, D5 zeros {p["n_d5_zeros"]}, mu*/Lb {p.get("mustar_over_Lb")}, B {p.get("B")}, '
          f'MWR/m_R {p.get("MWR", float("nan")) / R.MR:.5f}, probe min at mu* {p.get("probe_min")}', flush=True)
    rec = dict(Lb=Lb, traj=tr.info, Y_top=Yt.tolist(), Y_mR=Ym.tolist(), gw={k: v for k, v in p.items() if k[0] != '_'})
    # probes along the run: first negative (other than D5_R, D5_L), and the decomposition there
    ts = np.linspace(tb, sol.t[-1], 4001)
    Z = sol.sol(ts)
    V = ctx.PI @ Z[:K]                                   # [probe, k]
    cum = Z[K:].reshape(4, NP, -1)                       # [term, probe, k] (cumulative, from Lambda_b)
    first = {}
    for j, nm in enumerate(ctx.pnames):
        neg = np.where(V[j] < 0)[0]
        if len(neg):
            k = neg[0]
            first[nm] = (float(math.exp(ts[k] - tb)), int(k))
    order = sorted(first.items(), key=lambda x: -x[1][0])
    print('   first negative scale (mu/Lambda_b) per probe, in order:', [(nm, round(v[0], 5)) for nm, v in order],
          flush=True)
    rec['first_negative'] = {nm: v[0] for nm, v in first.items()}
    # decomposition at the first negative scale of the first probe, and at mu*
    sel = ['S8_R', 'D5_R', 'D5_R+D5_L', 'Sinv_R', 'rank2colour_R', 'Phi_up', 'Phi_diag', 'Sig15_up', 'Sig_oct']
    marks = []
    if order:
        marks.append(('first neg (' + order[0][0] + ')', order[0][1][1]))
    if p.get('mustar'):
        km = int(np.argmin(np.abs(ts - math.log(p['mustar']))))
        marks.append(('mu*', km))
    for frac in (0.999, 0.995, 0.99):
        marks.append((f'{frac} Lambda_b', int(np.argmin(np.abs(ts - (tb + math.log(frac)))))))
    rec['decomp'] = {}
    for lab, k in marks:
        print(f'   decomposition at {lab}: mu/Lambda_b = {math.exp(ts[k] - tb):.5f}, f_3 = {tr.Y(ts[k])[2, 0]:.3f}')
        print(f'      {"probe":15s} {"V start":>10s} {"V now":>11s} {"scalar S":>12s} {"gauge G":>11s} {"Yukawa F":>12s} '
              f'{"anomal. A":>12s}')
        dd = {}
        for nm in sel:
            j = ctx.pnames.index(nm)
            v0 = float(ctx.PI[j] @ (1e4 * S.cN))
            parts = [float(cum[q, j, k]) for q in range(4)]
            print(f'      {nm:15s} {v0:10.3f} {V[j, k]:11.4f} {parts[0]:+12.3f} {parts[1]:+11.4f} {parts[2]:+12.3f} '
                  f'{parts[3]:+12.3f}   (sum check {v0 + sum(parts) - V[j, k]:+.2e})')
            dd[nm] = dict(V0=v0, V=float(V[j, k]), S=parts[0], G=parts[1], F=parts[2], A=parts[3])
        rec['decomp'][lab] = dict(mu_over_Lb=float(math.exp(ts[k] - tb)), probes=dd)
    # instantaneous terms (per e-fold, dV/dt) at the start
    c0 = 1e4 * S.cN; Y0 = tr.Y(tb); g20 = ctx.gauge.g2(tb)
    tS, tG, tF, tA = ctx.RB.terms(c0, g20, Y0)
    print('   instantaneous 16pi^2 dV/dt at Lambda_b (per probe): S, G, F, A')
    for nm in sel:
        j = ctx.pnames.index(nm)
        print(f'      {nm:15s} {ctx.PI[j] @ tS:+.4e} {ctx.PI[j] @ tG:+.4e} {ctx.PI[j] @ tF:+.4e} {ctx.PI[j] @ tA:+.4e}')
    # run B: GLS.beta_c itself with LSODA
    t2 = time.time()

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
    solB = solve_ivp(rhsB, (tb, R.TR), c0, method='LSODA', rtol=1e-9, atol=1e-12, dense_output=True,
                     events=[evc, evd])
    zB = solB.t_events[1]
    print(f'   run B (GLS.beta_c, LSODA) {time.time() - t2:.1f} s: status {solB.status}, stop/Lb '
          f'{math.exp(solB.t[-1] - tb):.6f}, runaway {len(solB.t_events[0]) > 0}, D5 zero mu*/Lb '
          f'{math.exp(zB[0] - tb) if len(zB) else None}; run A: stop/Lb {p["stop_over_Lb"]:.6f}, mu*/Lb '
          f'{p.get("mustar_over_Lb")}', flush=True)
    rec['runB'] = dict(stop_over_Lb=float(math.exp(solB.t[-1] - tb)), runaway=bool(len(solB.t_events[0]) > 0),
                       mustar_over_Lb=(float(math.exp(zB[0] - tb)) if len(zB) else None), nfev=int(solB.nfev))
    if len(zB) and p.get('mustar'):
        cB = solB.sol(zB[0]); cA = sol.sol(math.log(p['mustar']))[:K]
        rec['runB']['rel_diff_c_at_mustar'] = float(np.abs(cB - cA).max() / np.abs(cA).max())
        print(f'   c(mu*) run A vs run B: max rel diff {rec["runB"]["rel_diff_c_at_mustar"]:.2e}', flush=True)
    res[f'{Lb:.6e}'] = rec
json.dump(res, open(HERE / 'rz_decomp_output.json', 'w'), indent=1, default=float)
print(f'\ndone in {time.time() - t00:.1f} s', flush=True)
