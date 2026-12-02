"""Priority 2, first bullet, and the 'pole time' structure.
 (a) Fermion loops only (Yukawa box F + anomalous dimensions A; no scalar loops S, no gauge box G), from c = 0 (an NJL/BHL
     start: no bare quartic) and from B1's lambda_N c_N, at Lambda_b = 1e16 GeV, F_UV = 100, for Z-A D F(0.5), Z-A S F(0.5)
     and Z-F: the probes at 0.99, 0.95 and 0.86 Lambda_b, D5's rank among them, and the ratio V(D5)/V(S8_R).
 (b) The full flow (all four terms) for Z-A S F(0.5) and Z-F at the same point: the order in which the probes go negative.
 (c) Pole time: for Z-A D F(0.5) at Lambda_b = 7.517e14, F_UV = 100, 400, 1000: eps F_UV^2 at the first negative probe,
     at the D5 zero and at the runaway stop (eps = ln(Lambda_b/mu)), B, M_WR and S8_R at mu*.
 (d) A cross-check of one F_UV = 400 point with GLS.beta_c itself and LSODA (the zero before the stop is not an
     artefact of my integrator)."""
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

t00 = time.time()
ctx = P.Ctx(); S = ctx.S; K = S.K
fit = R.gr.fit_F(0.5)
out = {}
POLE = (1.0, 1 / math.sqrt(8), 1 / math.sqrt(2))
sel = ['D5_R', 'D5_R+D5_L', 'Sinv_R', 'rank2colour_R', 'S8_R', 'Phi_up', 'Phi_diag', 'Sig15_up', 'Sig_oct', 'Sig_LQ1']


def traj(kind, Lb, FUV):
    if kind == 'ZA-D':
        return P.traj_ZA(ctx, Lb, 'D', fit, FUV)
    if kind == 'ZA-S':
        return P.traj_ZA(ctx, Lb, 'S', fit, FUV)
    return P.traj_ZF(ctx, Lb, FUV, ratios=POLE)


def run_partial(tr, Lb, c0, use=('F', 'A'), t_end_frac=0.86):
    tb = math.log(Lb)

    def rhs(t, c):
        Y = tr.Y(t); g2 = ctx.gauge.g2(t)
        tS, tG, tF, tA = ctx.RB.terms(c, g2, Y)
        d = 0.0
        if 'S' in use: d = d + tS
        if 'G' in use: d = d + tG
        if 'F' in use: d = d + tF
        if 'A' in use: d = d + tA
        return d / R.K16
    return solve_ivp(rhs, (tb, tb + math.log(t_end_frac)), c0, method='DOP853', rtol=1e-10, atol=1e-12,
                     dense_output=True)


Lb = 1e16
out['a'] = {}
for kind in ('ZA-D', 'ZA-S', 'ZF'):
    tr = traj(kind, Lb, 100.0)
    for lab, c0 in (('c=0 (NJL)', np.zeros(K)), ('lambda_N c_N', 1e4 * S.cN)):
        sol = run_partial(tr, Lb, c0)
        rows = {}
        for frac in (0.99, 0.95, 0.86):
            c = sol.sol(math.log(Lb) + math.log(frac))
            v = ctx.PI @ c
            f3 = tr.Y(math.log(Lb) + math.log(frac))[2, 0]
            d = {nm: float(v[ctx.pnames.index(nm)]) for nm in sel}
            order = sorted(d, key=d.get)
            rows[frac] = dict(f3=float(f3), V=d, order=order, D5_rank_from_top=sorted(d, key=d.get, reverse=True).index('D5_R') + 1,
                              ratio_D5_S8=(d['D5_R'] / d['S8_R'] if abs(d['S8_R']) > 1e-12 else None))
            print(f"(a) {kind} {lab} at {frac} Lambda_b (f3 {f3:.2f}): lowest {order[:3]}, D5 rank from top "
                  f"{rows[frac]['D5_rank_from_top']}/{len(sel)}; V(D5)/V(S8_R) {rows[frac]['ratio_D5_S8']}; "
                  f"V/f3^2: " + ', '.join(f'{nm} {d[nm] / f3 ** 2:+.4f}' for nm in sel), flush=True)
        out['a'][f'{kind}|{lab}'] = rows
# (b)
out['b'] = {}
for kind in ('ZA-S', 'ZF'):
    tr = traj(kind, Lb, 100.0)
    sol = P.down(ctx, tr, Lb, 1e4)
    tb = math.log(Lb)
    ts = np.linspace(tb, sol.t[-1], 4001)
    V = ctx.PI @ sol.sol(ts)[:K]
    first = {}
    for j, nm in enumerate(ctx.pnames):
        neg = np.where(V[j] < 0)[0]
        if len(neg):
            first[nm] = float(math.exp(ts[neg[0]] - tb))
    order = sorted(first.items(), key=lambda x: -x[1])
    zs = sol.t_events[1]
    print(f"(b) {kind}: stop/Lb {math.exp(sol.t[-1] - tb):.5f}; D5 zero {math.exp(zs[0] - tb) if len(zs) else None}; "
          f"first negative (mu/Lambda_b): {[(nm, round(x, 5)) for nm, x in order]}", flush=True)
    out['b'][kind] = dict(order=order, stop=float(math.exp(sol.t[-1] - tb)),
                          d5_zero=(float(math.exp(zs[0] - tb)) if len(zs) else None))
# (c)
out['c'] = []
Lb = 7.517e14
for FUV in (100.0, 400.0, 1000.0):
    tr = traj('ZA-D', Lb, FUV)
    sol = P.down(ctx, tr, Lb, 1e4)
    p, _ = P.gw(ctx, tr, Lb, 1e4, sol=sol)
    tb = math.log(Lb)
    ts = np.linspace(tb, sol.t[-1], 6001)
    V = ctx.PI @ sol.sol(ts)[:K]
    j = ctx.pnames.index('S8_R')
    k = int(np.where(V[j] < 0)[0][0])
    eps1 = tb - ts[k]; epsz = -math.log(p['mustar_over_Lb']); epss = -math.log(p['stop_over_Lb'])
    jS = ctx.pnames.index('S8_R'); cs = sol.sol(math.log(p['mustar']))[:K]
    rec = dict(F_UV=FUV, eps_S8_F2=eps1 * FUV ** 2, eps_zero_F2=epsz * FUV ** 2, eps_stop_F2=epss * FUV ** 2, B=p['B'],
               MWR_over_mR=p['MWR'] / R.MR, S8R_at_mustar=float(ctx.PI[jS] @ cs), maxc_at_mustar=float(np.abs(cs).max()))
    out['c'].append(rec)
    print(f"(c) F_UV {FUV:g}: eps*F^2 at S8_R<0 {rec['eps_S8_F2']:.1f}, at the D5 zero {rec['eps_zero_F2']:.1f}, at the stop "
          f"{rec['eps_stop_F2']:.1f}; B {p['B']:.4g}; M_WR/m_R {rec['MWR_over_mR']:.5f}; S8_R at mu* {rec['S8R_at_mustar']:.2f}; "
          f"max|c| at mu* {rec['maxc_at_mustar']:.3g}", flush=True)
# (d)
Lb = 2.0609e15
tr = traj('ZA-D', Lb, 400.0)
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
solB = solve_ivp(rhsB, (tb, R.TR), 1e4 * S.cN, method='LSODA', rtol=1e-9, atol=1e-12, dense_output=True, events=[evc, evd])
p, _ = P.gw(ctx, tr, Lb, 1e4)
zB = solB.t_events[1]
print(f"(d) Z-A D F(0.5), F_UV 400, Lambda_b {Lb:.4e}: GLS.beta_c + LSODA: stop/Lb {math.exp(solB.t[-1] - tb):.6f}, "
      f"D5 zero {math.exp(zB[0] - tb) if len(zB) else None}; mine: stop/Lb {p['stop_over_Lb']:.6f}, zero {p['mustar_over_Lb']:.6f}, "
      f"M_WR/m_R {p['MWR'] / R.MR:.5f} ({time.time() - t0:.0f} s)", flush=True)
out['d'] = dict(stopB=float(math.exp(solB.t[-1] - tb)), zeroB=(float(math.exp(zB[0] - tb)) if len(zB) else None),
                stopA=p['stop_over_Lb'], zeroA=p['mustar_over_Lb'], MWR=p['MWR'] / R.MR)
json.dump(out, open(HERE / 'rz_bubble_output.json', 'w'), indent=1, default=float)
print(f'done in {time.time() - t00:.0f} s', flush=True)
