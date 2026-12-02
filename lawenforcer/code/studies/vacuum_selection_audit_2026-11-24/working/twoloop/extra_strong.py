"""Extra stress tests of the direction at two loops in the strong-coupling corner (outside the requested grid):
 (a) lambda_N = 3 at Lambda_b, two-loop flow started directly at Lambda_b (perturbatively uncontrolled; stress test);
 (b) the record's limit lambda_N -> infinity (start 1e4 c_N at Lambda_b) with GL-C's matched start: one-loop quartics
     down to where the one-loop norm coupling is lambda_1 in {0.5, 1, 2}, two-loop quartics below; two-loop gauge.
For each: first-flat scale on the library, global search on S^127 at mu*, Hessian at D5, lowest direction just below.
Usage: py -3.11 extra_strong.py > extra_strong.log"""
import sys, math, time
import numpy as np
import tl_paths
import tl_common as T

sys.stdout.reconfigure(encoding='utf-8')
t0 = time.time()
m = T.model(); poly = T.Poly(); w = m.w; C = m.C; B = w.M.B
lib = T.library(C); names = list(lib); IV = np.array([B.val(lib[k]) for k in names])
A1 = 2 * (128 + 8) / T.K16
tR = math.log(T.MR)

def report(tagline, fl, seed=0):
    ts, name = T.first_flat(fl, IV, names)
    if ts is None:
        print(f'{tagline}: no zero down to {math.exp(fl.t_end):.3e} (blew up {fl.blew})', flush=True); return
    cs = fl.c(ts)
    res = T.global_search(m, cs, lib, n_random=30, n_each=2, seed=seed)
    mins = T.cluster_minima(m, res)
    wt, v = T.tangent_hessian(m, cs, lib[name]); hs = T.hess_summary(wt)
    resb = T.global_search(m, fl.c(ts - 0.05), lib, n_random=14, n_each=1, seed=seed + 50)
    non = [o for o in mins if not o['D5']]
    print(f'{tagline}: mu* {math.exp(ts):.4e}; library-first {name}; global min V {res[0][0]:.2e} D5 {T.is_D5(C, res[0][2])}; '
          f'{100 * np.mean([T.is_D5(C, x) for _, _, x, _ in res]):.0f}% of {len(res)} starts on D5; Hessian zero modes {hs["nzero"]}, negative {hs["nneg"]}, '
          f'smallest+ {hs["smallest_pos"]:.3e}; V(R=L rank-1) {IV[names.index("R=L rank-1 same vector")] @ cs:.3e}; '
          f'best non-D5 local min {non[0]["V"] if non else float("nan"):.4e} [{non[0]["desc"][:70] if non else ""}]; '
          f'just below: D5 {T.is_D5(C, resb[0][2])} (V {resb[0][0]:.2e}); {time.time() - t0:.0f} s', flush=True)

for (Lb, pat, fm) in ((1e16, 'D', 0.5681), (1e16, 'S', 1e-5), (1e17, 'D', 0.3)):
    tb = math.log(Lb)
    gy1 = T.GY(m, T.fam0_of(fm, pat), loops=1, t_hi=tb + 1e-9, t_lo=tR - 3)
    gy2 = T.GY(m, T.fam0_of(fm, pat), loops=2, t_hi=tb + 1e-9, t_lo=tR - 3)
    for lamN in (3.0,):
        report(f'({Lb:.0e}, lam_N {lamN}, {pat} {fm:g}) 1L', T.Flow(m, gy1, lamN * w.cN, tb, tR - 3, two=False))
        report(f'({Lb:.0e}, lam_N {lamN}, {pat} {fm:g}) 2L direct', T.Flow(m, gy2, lamN * w.cN, tb, tR - 3, two=True, poly=poly))
    for lam1 in (0.5, 1.0, 2.0):
        t1 = tb - 1 / (A1 * lam1)
        up = T.Flow(m, gy2, 1e4 * w.cN, tb, t1, two=False, blow_at=1e9)
        report(f'({Lb:.0e}, pole limit, {pat} {fm:g}) 2L matched at lambda_1 = {lam1}', T.Flow(m, gy2, up.c(t1), t1, tR - 3, two=True, poly=poly))
print(f'done in {time.time() - t0:.0f} s')
