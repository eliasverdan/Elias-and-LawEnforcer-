"""Priority 2, second bullet: where do the compositeness trajectories sit against the weak-coupling threshold?
 (a) Leading log at the trajectory's own couplings: at scales mu in [m_R, Lambda_f] (below Lambda_f every composite
     coupling is < sqrt(4 pi)) the margin of D5 as the first flat direction, min over the probes of
     beta_V(D5) - beta_V(n) at c = 0 (gauge box and Yukawa boxes with f, y, s, g at mu), and the spherical Hessian of
     -beta_V at D5. Negative margin: some direction goes flat before D5 in a weak-coupling start at that scale.
 (b) A weak shape-blind start below the strong region: c = lambda c_N at Lambda_f (f = sqrt(4 pi)), lambda = 0.3, 1, 3,
     run down on the same trajectory (all four terms): which probe goes negative first, and where the D5 zero is.
Starts: Z-A D F(0.5), Z-A S F(0.5), Z-F, F_UV = 100, Lambda_b = 1e15, 1e16, 2.4e18 GeV."""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '2'
import sys, math, json, pathlib, time
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import rz_common as R
import rz_point as P

t00 = time.time()
ctx = P.Ctx(); S = ctx.S; K = S.K
fit = R.gr.fit_F(0.5)
POLE = (1.0, 1 / math.sqrt(8), 1 / math.sqrt(2))
iD = [j for j, nm in enumerate(ctx.pnames) if nm not in ('D5_R', 'D5_L')]
out = []
for kind in ('ZA-D', 'ZA-S', 'ZF'):
    for Lb in (1e15, 1e16, 2.4e18):
        if kind == 'ZA-D':
            tr = P.traj_ZA(ctx, Lb, 'D', fit, 100.0); comp = [(0, 0), (1, 0), (2, 0)]
        elif kind == 'ZA-S':
            tr = P.traj_ZA(ctx, Lb, 'S', fit, 100.0); comp = [(2, 0)]
        else:
            tr = P.traj_ZF(ctx, Lb, 100.0, ratios=POLE); comp = [(2, 0), (2, 1), (2, 2)]
        tb = math.log(Lb)
        cmax = lambda t: max(abs(tr.Y(t)[ij]) for ij in comp)
        tf = brentq(lambda t: cmax(t) - R.SQ4PI, R.TR, tb, xtol=1e-10) if cmax(R.TR) < R.SQ4PI else R.TR
        rows = []
        for x in np.linspace(0.0, 1.0, 9):
            t = R.TR + x * (tf - R.TR)
            Y = tr.Y(t); g2 = ctx.gauge.g2(t)
            tS, tG, tF, tA = ctx.RB.terms(np.zeros(K), g2, Y)
            b = tG + tF
            pv = ctx.PI @ b
            bD5 = float(b @ ctx.vD5)
            j = max(iD, key=lambda k: pv[k])
            margin = bD5 - float(pv[j])
            cp = -b + 4.0 * bD5 * S.cN
            h = S.sph_hess_min(cp)
            rows.append(dict(mu=math.exp(t), f=[float(v) for v in Y[:, 0]], y3=float(Y[2, 1]), s3=float(Y[2, 2]),
                             gR=math.sqrt(g2[2]), r=float(Y[2, 0] / math.sqrt(g2[2])), margin=margin, best=ctx.pnames[j],
                             sph_hess=h))
        neg = sum(1 for r in rows if r['margin'] < 0 or r['sph_hess'] < -1e-9)
        print(f"(a) {kind} Lambda_b {Lb:.2e}: Lambda_f {math.exp(tf):.3e}; D5 not first (leading log) at {neg}/9 scales "
              f"in [m_R, Lambda_f]; r = f3/gR from {rows[0]['r']:.3f} (m_R) to {rows[-1]['r']:.3f}; margins "
              f"{[round(r['margin'], 4) for r in rows]}; winners {sorted(set(r['best'] for r in rows))}; sph. Hessian "
              f"{[round(r['sph_hess'], 4) for r in rows]}", flush=True)
        rec = dict(kind=kind, Lb=Lb, Lambda_f=math.exp(tf), LL=rows, weak={})
        # (b) weak shape-blind start at Lambda_f
        for lam in (0.3, 1.0, 3.0):
            def rhs(t, c):
                return ctx.RB.beta(c, ctx.gauge.g2(t), tr.Y(t))

            def evd(t, c):
                return c @ ctx.vD5
            evd.direction = -1
            sol = solve_ivp(rhs, (tf, R.TR), lam * S.cN, method='DOP853', rtol=1e-10, atol=1e-13, dense_output=True,
                            events=[evd])
            ts = np.linspace(tf, sol.t[-1], 3001)
            V = ctx.PI @ sol.sol(ts)
            first = None
            for k in range(len(ts)):
                negs = [ctx.pnames[jj] for jj in iD if V[jj, k] < -1e-12]
                if negs:
                    first = (negs, math.exp(ts[k])); break
            z = sol.t_events[0]
            rec['weak'][lam] = dict(first_negative=(first[0], first[1]) if first else None,
                                    d5_zero=(float(math.exp(z[0])) if len(z) else None), status=int(sol.status))
            print(f"   weak start lambda {lam} at Lambda_f: first negative probe {first[0] if first else None} at "
                  f"{first[1] if first else None}; D5 zero {math.exp(z[0]) if len(z) else None}; "
                  f"(D5 first: {bool(len(z) and (first is None or math.exp(z[0]) >= first[1]))})", flush=True)
        out.append(rec)
json.dump(out, open(HERE / 'rz_landing_output.json', 'w'), indent=1, default=float)
print(f'done in {time.time() - t00:.0f} s', flush=True)
