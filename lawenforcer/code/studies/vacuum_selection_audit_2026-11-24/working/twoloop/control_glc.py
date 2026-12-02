"""Controls against the record, and the record's strong-coupling limit point at two loops with a direction search.
 K1  GL-C limit point D_c ((0.5681, D), Lambda_b = 1.178710e16 GeV, start 1e4 c_N): M_0 (one loop), M_b (two-loop gauge),
     M_abc (two-loop gauge + two-loop quartics below the matched start lambda_1 = 1) -- GL-C: 5.94165e13, x1.06623,
     x1.01948 (source iteration; the GL-C referee's coupled integration gave F = 1.161 instead of 1.165).
     Here: coupled integration with the polynomial two-loop beta.
 K2  direction at mu* for the two-loop limit flow (global search) -- not done in the record.
 K3  rg_report.txt T3 one-loop numbers: (1e16, 1, D 0.5681): mu* 6.5535e13, M_WR 6.621e13; (1e16, 0.1, D 0.3): mu* 5.2518e14.
Usage: py -3.11 control_glc.py > control_glc.log"""
import sys, math, time, json
import numpy as np
from scipy.optimize import brentq
import tl_paths
import glc_common as G
import tl_common as T

sys.stdout.reconfigure(encoding='utf-8')
t0 = time.time()
m = T.model(); poly = T.Poly(); w = m.w; C = m.C; B = w.M.B
tR = math.log(T.MR)
lib = T.library(C)
names = list(lib); IV = np.array([B.val(lib[k]) for k in names])

def gw(fl, gy):
    f = lambda t: fl.c(t) @ m.vD5
    ts = np.linspace(fl.t_start, fl.t_end, 800)
    vals = np.array([f(t) for t in ts])
    k = np.where(vals <= 0)[0]
    if not len(k):
        return None
    k = k[0]
    tstar = ts[0] if k == 0 else brentq(f, ts[k], ts[k - 1], xtol=1e-12)
    cs = fl.c(tstar); g, fam = gy.at(tstar)
    A, Bc, msmin, bp = m.cw_AB(cs, g, fam)
    v = math.exp(tstar - A / (2 * Bc) - 0.25)
    return dict(tstar=tstar, mustar=math.exp(tstar), A=A, B=Bc, v=v, MWR=m.MWR_at(v, g), cs=cs)

# ---- K1
Lb = 1.1787098003866594e16; fam0 = T.fam0_of(0.5681, 'D')
A1 = 2 * (128 + 8) / T.K16
tb = math.log(Lb)
gy1 = T.GY(m, fam0, loops=1, t_hi=tb + 1e-9); gy2 = T.GY(m, fam0, loops=2, t_hi=tb + 1e-9)
fl0 = T.Flow(m, gy1, 1e4 * w.cN, tb, tR, two=False, blow_at=1e9)
R0 = gw(fl0, gy1)
print(f'K1 R0 (one loop): M_0 = {R0["MWR"]:.5e} (GL-C 5.94165e+13), mu* = {R0["mustar"]:.5e} (GL-C 5.82278e+13)', flush=True)
flb = T.Flow(m, gy2, 1e4 * w.cN, tb, tR, two=False, blow_at=1e9)
Rb = gw(flb, gy2)
print(f'K1 Rb (two-loop gauge): M_b/M_0 = {Rb["MWR"] / R0["MWR"]:.5f} (GL-C 1.06623)', flush=True)
for lam1 in (1.0, 0.5, 2.0):
    t1 = tb - 1 / (A1 * lam1)
    up2 = T.Flow(m, gy2, 1e4 * w.cN, tb, t1, two=False, blow_at=1e9)
    cst = up2.c(t1)
    fl2 = T.Flow(m, gy2, cst, t1, tR, two=True, poly=poly)
    Rabc = gw(fl2, gy2)
    ref = {1.0: '1.01948 source-iterated; GL-C referee coupled: 1.017 at lambda_1 = 2, F 1.161 at 1', 0.5: '1.062 first order', 2.0: '1.051 first order, 1.017 referee coupled'}[lam1]
    print(f'K1 Rabc (two-loop gauge + two-loop quartics below lambda_1 = {lam1}; coupled): M_abc/M_0 = {Rabc["MWR"] / R0["MWR"]:.5f}, '
          f'mu* = {Rabc["mustar"]:.5e}, B = {Rabc["B"]:.4e}   (GL-C: {ref})', flush=True)
    if lam1 == 1.0:
        keep = (fl2, Rabc)
# ---- K2 direction at mu* of the two-loop limit flow
fl2, Rabc = keep
ts, name = T.first_flat(fl2, IV, names)
cs = fl2.c(ts)
res = T.global_search(m, cs, lib, n_random=40, n_each=3, seed=1)
mins = T.cluster_minima(m, res)
wt, v = T.tangent_hessian(m, cs, lib[name])
print(f'K2 two-loop limit flow D_c: library-first {name} at mu* = {math.exp(ts):.5e}; global search ({len(res)} starts): min V = {res[0][0]:.3e}, '
      f'D5 {T.is_D5(C, res[0][2])}; fraction of starts ending on D5 {np.mean([T.is_D5(C, x) for _, _, x, _ in res]):.2f}')
print(f'   Hessian at D5: {T.hess_summary(wt)}')
for o in mins[:5]:
    print(f'   local minimum V = {o["V"]:+.5e} (x{o["count"]}) D5 {o["D5"]}: {o["desc"]}')
resb = T.global_search(m, fl2.c(ts - 0.05), lib, n_random=20, n_each=1, seed=2)
print(f'   just below mu*: lowest V = {resb[0][0]:.3e}, D5 {T.is_D5(C, resb[0][2])}', flush=True)
# same for the one-loop limit flow
ts0, name0 = T.first_flat(fl0, IV, names)
res0 = T.global_search(m, fl0.c(ts0), lib, n_random=40, n_each=3, seed=1)
mins0 = T.cluster_minima(m, res0)
print(f'K2 one-loop limit flow D_c: library-first {name0} at mu* = {math.exp(ts0):.5e}; min V = {res0[0][0]:.3e}, D5 {T.is_D5(C, res0[0][2])}')
for o in mins0[:5]:
    print(f'   local minimum V = {o["V"]:+.5e} (x{o["count"]}) D5 {o["D5"]}: {o["desc"]}')
# ---- K3 rg_report controls (one loop)
for (Lb_, lam, pat, fm, ref) in ((1e16, 1.0, 'D', 0.5681, 'mu* 6.5535e13, M_WR 6.621e13, B 7.6351e-3, smallest+ 8.149e-2, Phi min 1.751e-2'),
                                 (1e16, 0.1, 'D', 0.3, 'mu* 5.2518e14, M_WR 4.5794e14, B 4.9094e-3, smallest+ 4.456e-2, Phi min 1.500e-2')):
    tb_ = math.log(Lb_)
    gy = T.GY(m, T.fam0_of(fm, pat), loops=1, t_hi=tb_ + 1e-9)
    fl = T.Flow(m, gy, lam * w.cN, tb_, tR - 3, two=False)
    r = gw(fl, gy)
    wt, v = T.tangent_hessian(m, r['cs'], lib['D5 (R rank-1)'])
    print(f'K3 one loop ({Lb_:.0e}, {lam}, {pat} {fm}): mu* = {r["mustar"]:.4e}, M_WR = {r["MWR"]:.4e}, B = {r["B"]:.4e}, '
          f'Hessian {T.hess_summary(wt)}, V(Phi unitary) = {IV[names.index("Phi identity (unitary)")] @ r["cs"]:.4e}   (rg_report: {ref})')
print(f'done in {time.time() - t0:.0f} s')
