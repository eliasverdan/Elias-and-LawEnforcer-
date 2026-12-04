"""Referee SMR, Q4 on X (x = 1, convention F), read-only use of Check VC's engine (vc_common). Own code for:
(a) the D5-mirror saddle by symmetry (minimum of V on the diagonal s = s_L, d = 0) and a direct 2-D check by a min-max
    along straight-line-relaxed paths; the curvature across the saddle against 4 H^2 (Hawking-Moss vs CdL regime);
(b) B_hop(H) and the H at which B_hop = 180;
(c) own overdamped Langevin (Euler-Maruyama with the engine's analytic gradient restricted to the plane, no grid),
    300 walkers, H = 0.35, 0.42; first passage to |A| >= 0.5;
(d) doublet masses at the origin for xi_d = 1/6 (light doublet spread at the origin)."""
import os, sys, math, json, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
os.environ['VC_CACHE'] = str(HERE)          # any cache write would land here (none expected: G is read below)
sys.path.insert(0, str(NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working'))
import numpy as np
from scipy.optimize import minimize_scalar
t0 = time.time()
import vc_common as VC
SMRC = HERE.parent / 'cache'


def hb(self, lg):
    fs = sorted(SMRC.glob(f'G_x{self.x:g}_*.npy')); assert len(fs) == 1
    return np.load(fs[0])
VC.Sub._hessian_bilinears = hb
print(f'engine imported {time.time()-t0:.0f}s', flush=True)
P = VC.Sub(1.0, log=lambda m: None)
P.retune_joint('F')
DIM = VC.DIM; s0 = float(P.y_fv[0]); Vfv = P.V(P.y_fv, 'F')
print(f's0 {s0:.8f} mt2 {P.mt2:.10f} V_fv {Vfv:.6f}', flush=True)


def Vp(s, sl):
    y = np.zeros(DIM); y[0] = s; y[1] = sl; return float(P.V(y, 'F'))


def gp(s, sl):
    y = np.zeros(DIM); y[0] = s; y[1] = sl
    v, g = P.V_and_grad(y, 'F'); return g[0], g[1]
out = {}
# (a) saddle on the diagonal
r = minimize_scalar(lambda u: Vp(u, u), bounds=(0.05, 2.5 * s0), method='bounded', options=dict(xatol=1e-10))
us = r.x; Vs = r.fun
h = 1e-3
d2_diag = (Vp(us + h, us + h) + Vp(us - h, us - h) - 2 * Vs) / (2 * h * h)        # along (1,1)/sqrt2
d2_anti = (Vp(us + h, us - h) + Vp(us - h, us + h) - 2 * Vs) / (2 * h * h)        # along (1,-1)/sqrt2
# also the origin as alternative route
V0 = Vp(0, 0)
out['saddle'] = dict(u=us, V=Vs, dV_hop=Vs - Vfv, m2_along=d2_diag, m2_across=d2_anti, V_origin=V0, dV_origin=V0 - Vfv)
print('saddle', out['saddle'], flush=True)
# check no lower pass: max along a family of arcs between D5 and mirror at fixed radius rho, minimised over rho
best = None
for rho in np.linspace(0.3 * s0, 1.6 * s0, 27):
    th = np.linspace(0, math.pi / 2, 91)
    vm = max(Vp(rho * math.cos(t), rho * math.sin(t)) for t in th)
    best = vm if best is None or vm < best else best
out['arc_pass_min'] = best - Vfv
print('min over circular arcs of the arc maximum (dV):', best - Vfv, flush=True)
# (b) B_hop
dV = Vs - Vfv
Hhop = (8 * math.pi ** 2 * dV / (3 * 180)) ** 0.25
out['H_hop180'] = Hhop
for H in (0.35, 0.38, 0.42, 0.45, 0.46):
    print(f'H {H}: B_hop {8*math.pi**2*dV/(3*H**4):.1f}; |m2_across|/H^2 {abs(d2_anti)/H**2:.2f} (HM regime if < 4)', flush=True)
# (d) doublet block at the origin
Hd = np.zeros((DIM - 2, DIM - 2)); e = 1e-4
y0 = np.zeros(DIM)
for a in range(2, DIM):
    ea = np.zeros(DIM); ea[a] = e
    Hd[:, a - 2] = ((P.V_and_grad(y0 + ea, 'F')[1] - P.V_and_grad(y0 - ea, 'F')[1]) / (2 * e))[2:]
w = np.linalg.eigvalsh(0.5 * (Hd + Hd.T))
out['m2_doublet_origin'] = w.tolist()
print('doublet block at origin, lowest eigenvalues', w[:4], 'H_on', math.sqrt(-w[0] / 2), flush=True)
for H in (0.35, 0.38, 0.42):
    m2 = w[0] + 2 * H * H
    print(f'H {H}: lightest doublet at origin m2 {m2:+.4f} = {m2/H**2:.3f} H^2; stochastic spread per component '
          f'{math.sqrt(3*H**4/(8*math.pi**2*m2)) if m2>0 else float("nan"):.3f} m_R', flush=True)
# (c) own Langevin on the plane, analytic gradient
rng = np.random.default_rng(777)
for H in (0.35, 0.42):
    n = 300; dN = 0.02; Y = np.zeros((n, 2)); tfp = np.full(n, np.nan); alive = np.ones(n, bool); N = 0.0
    while N < 600 and alive.any():
        ia = np.where(alive)[0]
        G = np.array([gp(Y[i, 0], Y[i, 1]) for i in ia])
        Y[ia] += -G / (3 * H * H) * dN + H / (2 * math.pi) * math.sqrt(dN) * rng.standard_normal((ia.size, 2))
        N += dN
        A = (Y[ia, 0] ** 2 - Y[ia, 1] ** 2) / s0 ** 2
        hit = np.abs(A) >= 0.5; tfp[ia[hit]] = N; alive[ia[hit]] = False
    f = tfp[~np.isnan(tfp)]
    out[f'langevin_{H}'] = dict(frac=float(np.mean(~np.isnan(tfp))), median=float(np.median(f)), p90=float(np.percentile(f, 90)),
                               p99=float(np.percentile(f, 99)))
    print(f'Langevin H {H}: reached {out[f"langevin_{H}"]}', f'{time.time()-t0:.0f}s', flush=True)
json.dump(out, open(HERE / 'ref_q4_out.json', 'w'), indent=1, default=float)
