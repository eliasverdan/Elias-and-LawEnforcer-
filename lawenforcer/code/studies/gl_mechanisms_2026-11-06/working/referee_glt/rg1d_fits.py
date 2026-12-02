"""Referee check 1D (GL-T): numerical stability of dK1 and of the b-expansion at the example point.
(a) dK1 = w2'(1)/2 against the step d in a. The tuned second doublet and the charged would-be Goldstones (mass^2
    0.0017-0.0027 v^2 at a = 1, slope d m^2/da = 2 x 0.16) reach zero mass at a ~ 0.992-0.995, so w2(a) has a log
    singularity there and central differences with d >= 0.005 (GL-T: d = 0.01, 0.02) leave its Taylor disc.
(b) w2, w4 against the window in b, for the GL-T physics (projected) and the consistent full one loop (V4).
(c) the 2D minimisation of V4's potential (ray and plane from the same function), b^4 coefficient against the formula.
Usage: python rg1d_fits.py   (run 1 failed: the 2D minimisation was also tried with the GL-T-physics plane potential,
whose b = 0 restriction is not GL-T's ray, so a = 1 is not its minimum; kept as rg1d_fits_run1_output_failed_proj2D.txt)"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.optimize import minimize_scalar
import rg_lib as R

key, Lb, sig, y, s = '0.4D_mR', 322528425916166.1, 1, 0.5125940081257933, 0.00668022688554732
Mo = R.Model()
P = R.P1Point(Mo, key, Lb, y, s, sig)
HS_ = R.HeavySplit(P)
ray_glt = R.solve_mu2(P, HS_, selfcons=True, ray_style='glt')
ray_full = R.solve_mu2(P, HS_, selfcons=True, mode='full')
out = {}
BSMALL = np.linspace(0.002, 0.016, 8); BBIG = np.linspace(0.005, 0.04, 8)
for lab, mode, ray in (('GL-T physics (proj)', 'proj', ray_glt), ('V4 full', 'full', ray_full)):
    m = ray['m']; K, B = P.K, ray['B_rad']
    print(f'== {lab}: m {m:.8f} B_rad {B:.8f}', flush=True)
    w2a = {}
    def w2_at(a, bs):
        k = (round(a, 12), bs[0])
        if k not in w2a:
            co, _ = R.polyfit_even(lambda b: R.W_heavy(P, HS_, a, b, m, mode=mode), bs, deg=(2, 4, 6, 8))
            w2a[k] = co
        return w2a[k]
    for bs, bl in ((BSMALL, 'b in [0.002,0.016]'), (BBIG, 'b in [0.005,0.04]')):
        c1 = w2_at(1.0, bs)
        print(f'  {bl}: w2 {c1[2]:.10f} w4 {c1[4]:.9f}', flush=True)
        out[f'{lab}|{bl}'] = dict(w2=c1[2], w4=c1[4])
    # (a) steps in a, with the small b window
    Ds = {}
    for d in (0.00025, 0.0005, 0.001, 0.002, 0.004, 0.005, 0.01, 0.02):
        cp = w2_at(1 + d, BSMALL); cm = w2_at(1 - d, BSMALL)
        Ds[d] = (cp[2] - cm[2]) / (2 * d) / 2
    print('  dK1 by central difference, step d: ' + ', '.join(f'{d}: {Ds[d]:.8f}' for d in Ds), flush=True)
    rich = lambda d1, d2: (4 * Ds[d1] - Ds[d2]) / 3
    print(f'  Richardson (0.00025, 0.0005) {rich(0.00025, 0.0005):.8f}; (0.0005, 0.001) {rich(0.0005, 0.001):.8f}; '
          f'(0.001, 0.002) {rich(0.001, 0.002):.8f}; GL-T (0.01, 0.02) {rich(0.01, 0.02):.8f}', flush=True)
    dK1_true = rich(0.0005, 0.001)
    c1 = w2_at(1.0, BSMALL)
    for nm, dk in (('true derivative', dK1_true), ('GL-T steps', rich(0.01, 0.02))):
        fz = 4 * (P.Lh + c1[4] - (K + dk) ** 2 / (4 * B))
        st = 4 * P.Lh - K * K / P.lD + K * K * (B - P.lD) / P.lD ** 2 - 2 * K * dk / P.lD + 4 * c1[4]
        print(f'  with dK1 = {dk:.8f} ({nm}): frozen lam {fz:.7f} Mh {R.Mh_of(fz)[0]:.3f}; strict lam {st:.7f} Mh {R.Mh_of(st)[0]:.3f}', flush=True)
        out[f'{lab}|{nm}'] = dict(dK1=dk, lam_frozen=fz, lam_strict=st, Mh_frozen=R.Mh_of(fz)[0], Mh_strict=R.Mh_of(st)[0])
    out[f'{lab}|steps'] = {str(k): v for k, v in Ds.items()}
    if mode != 'full':
        continue
    # (c) 2D minimisation (consistent potential only)
    def V2(a, b):
        return -m * a * a + P.lD * a ** 4 + P.K * (a * a - 1) * b * b + P.Lh * b ** 4 + R.W_heavy(P, HS_, a, b, m, mode=mode)
    f0 = minimize_scalar(lambda a: V2(a, 0.0), bracket=(0.999, 1.0, 1.001), tol=1e-12)
    print(f'  2D: a_min(0) - 1 = {f0.x - 1:.2e}', flush=True)
    for bs, bl in ((BSMALL, 'b in [0.002,0.016]'), (BBIG, 'b in [0.005,0.04]')):
        vals = []
        for b in bs:
            mres = minimize_scalar(lambda a: V2(a, b), bracket=(0.998, 0.9999, 1.0005), tol=1e-12)
            vals.append(mres.fun - f0.fun)
        X = np.array([[b ** k for k in (2, 4, 6, 8)] for b in bs]); co, *_ = np.linalg.lstsq(X, np.array(vals), rcond=None)
        c1 = w2_at(1.0, bs)
        formula = P.Lh + c1[4] - (K + dK1_true) ** 2 / (4 * B)
        print(f'  2D {bl}: b^2 {co[0]:.10f} (w2 {c1[2]:.10f}) b^4 {co[1]:.8f} vs formula with the true dK1 {formula:.8f} '
              f'(rel {co[1] / formula - 1:+.2e}); lambda {4 * co[1]:.7f} Mh {R.Mh_of(4 * co[1])[0]:.3f}', flush=True)
        out[f'{lab}|2D|{bl}'] = dict(b2=co[0], b4=co[1], formula=formula)
json.dump(out, open(HERE / 'rg1d_fits.json', 'w'), indent=1)
print('done', flush=True)
