"""Referee check R-D (creative round HC): post-processing of K-S1's stored Stage 3(a) scans (no engine run).

Inputs (read-only): ../K/out/ks1_stage2_{0,1,2}.json (final runs). For each solution the scan holds A(t), B(t) and
lam(t) on 31 points of [0, pi/2] at mu_e (units mu_e = 1).

What is computed:
 (1) D(t) = -(B/2) exp(-2 (lam + A)/B - 1) recomputed from the stored A, B, lam (formula check against gls_rg.gw:
     v = mu exp(-(lam + A)/(2B) - 1/4) and V_min = -(B/2) v^4); the ratio D(pi/2)/D(0) and the deepest t.
 (2) The one-loop Cartesian mass^2 of h at the D5 minimum, kappa_1 v0^2 with kappa_1 = A''(0) + B''(0) L0,
     L0 = ln v0^2 = -(lam + A0)/B0 - 1/2 (the tree plane is isotropic, so the tree part cancels against the one-loop
     radial gradient). A(t), B(t) are fitted as cosine series in 2t (even about 0 and pi/2).
 (3) The global minimum over (phi, t) of V = phi^4 [lam + A(t) + B(t) ln phi^2] + (1/2) m2 phi^2 sin^2 t for:
       m2 = 0                 (the frozen comparison);
       m2 = -kappa_1 v0^2     (declared mass tuned so that h is massless at the one-loop D5 minimum);
       m2 = -4 lam v0^2       (the record's tree prescription: subtract lam_h = 4 lam_D5 on the doublet entries).
 (4) The same frozen comparison (m2 = 0) with lam replaced by 0, 0.00196 and 0.0060 for every solution's A(t), B(t):
     is D5-WINS / CONE-LOST set by the common tree value lam_D5(mu_e) or by the solution's profile?
 (5) Cut directions: largest Delta_R / Delta_L norm among the stored cuts.

EXPECTED OUTCOME (written before the first run):
 - (1) reproduces the stored D(t) to < 1e-10 relative; ratios 0.076, 2.29, 3.21; deepest t 0, 1.10, 1.20.
 - (2) kappa_1 > 0 at solution 0 (D5-WINS, monotone) and < 0 at solutions 1 and 2 (about -0.01 to -0.02,
   the size of GLW's one-loop doublet shift).
 - (3) m2 = -kappa_1 v0^2: positive at solutions 1 and 2; I expect D5 to become the global minimum there, or the
   Higgs-rich point to lose most of its advantage. At solution 0 m2 is negative; I expect D5 still to win.
   m2 = -4 lam v0^2 (negative at solutions 0 and 1, zero at 2): I expect the Higgs-rich end to win at all three.
 - (4) lam = 0 gives CONE-LOST at all three profiles; lam = 0.006 gives D5-WINS at all three.
 - (5) every cut has Delta norms below 1e-5.
"""
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize_scalar

HERE = pathlib.Path(__file__).resolve().parent
KOUT = HERE.parent / 'K' / 'out'


def depth(lam, A, B):
    return -(B / 2) * math.exp(-2 * (lam + A) / B - 1)


def cosfit(t, y, kmax=10):
    X = np.array([[math.cos(2 * k * tt) for k in range(kmax + 1)] for tt in t])
    co, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = float(np.abs(X @ co - y).max())
    return co, res


def cos_eval(co, t, der=0):
    k = np.arange(len(co))
    if der == 0:
        return float(np.sum(co * np.cos(2 * k * t)))
    if der == 2:
        return float(np.sum(-co * (2 * k) ** 2 * np.cos(2 * k * t)))
    raise ValueError


def ray_min(a, B, c):
    """min over u = phi^2 > 0 of u^2 (a + B ln u) + c u; returns (value, u). Value 0 at u -> 0 is a candidate."""
    f = lambda lu: math.exp(2 * lu) * (a + B * lu) + c * math.exp(lu)
    grid = np.linspace(-12, 12, 4801)
    vals = np.array([f(x) for x in grid])
    k = int(np.argmin(vals))
    lo, hi = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
    r = minimize_scalar(f, bounds=(lo, hi), method='bounded', options=dict(xatol=1e-12))
    best = (float(r.fun), math.exp(r.x))
    if best[0] > 0:
        return 0.0, 0.0
    return best


def analyse(sol):
    d = json.loads((KOUT / f'ks1_stage2_{sol}.json').read_text(encoding='utf-8'))
    sc = d['stage3a']['scan']
    t = np.array([z['t'] for z in sc]); A = np.array([z['A'] for z in sc]); B = np.array([z['B'] for z in sc])
    lam = np.array([z['lam'] for z in sc]); Ds = np.array([z['D'] for z in sc])
    out = dict(sol=sol, src=d['src'], conv=d['conv'], tanb=d['tanb'])
    # (1)
    Dr = np.array([depth(l, a, b) for l, a, b in zip(lam, A, B)])
    out['D_formula_maxrel'] = float(np.max(np.abs(Dr - Ds) / np.abs(Ds)))
    out['ratio_end'] = float(Dr[-1] / Dr[0]); out['deepest_t'] = float(t[int(np.argmin(Dr))])
    out['lam_common'] = float(lam.mean()); out['lam_spread'] = float(lam.max() - lam.min())
    out['B_deformed_vs_scan0'] = [d['B_deformed'], float(B[0])]
    out['AoverB_0'] = float(A[0] / B[0]); out['AoverB_end'] = float(A[-1] / B[-1])
    # (2)
    coA, rA = cosfit(t, A); coB, rB = cosfit(t, B)
    out['fit_res_A'] = rA; out['fit_res_B'] = rB
    lam0 = float(lam[0])
    A0, B0 = cos_eval(coA, 0.0), cos_eval(coB, 0.0)
    A2, B2 = cos_eval(coA, 0.0, 2), cos_eval(coB, 0.0, 2)
    L0 = -(lam0 + A0) / B0 - 0.5
    v0sq = math.exp(L0)
    kap = A2 + B2 * L0
    # finite-difference cross-check of A'', B'' from the first two grid points (even functions)
    h = t[1] - t[0]
    out['A2_fd'] = float(2 * (A[1] - A[0]) / h ** 2); out['B2_fd'] = float(2 * (B[1] - B[0]) / h ** 2)
    out.update(A2=A2, B2=B2, L0=L0, v0_over_mu=math.sqrt(v0sq), v_record_over_mu=(d['v'] / d['mu_e']) if d['v'] else None,
               kappa1=kap, D0=depth(lam0, A0, B0))
    # (3)
    tg = np.linspace(0, math.pi / 2, 1571)
    Af = np.array([cos_eval(coA, x) for x in tg]); Bf = np.array([cos_eval(coB, x) for x in tg])
    variants = {'frozen_m2_0': 0.0, 'oneloop_tuned': -kap * v0sq, 'record_tree_tuning': -4 * lam0 * v0sq}
    out['variants'] = {}
    D0 = depth(lam0, A0, B0)
    for nm, m2 in variants.items():
        best = None; prof = []
        for x, a_, b_ in zip(tg, Af, Bf):
            val, u = ray_min(lam0 + a_, b_, 0.5 * m2 * math.sin(x) ** 2)
            prof.append(val)
            if best is None or val < best[0]:
                best = (val, x, u)
        prof = np.array(prof)
        # local behaviour at t -> 0 along the optimal-phi profile
        out['variants'][nm] = dict(m2=m2, m2_over_v0sq=m2 / v0sq, global_min=best[0], global_t=best[1],
                                   global_phi=math.sqrt(best[2]) if best[2] > 0 else 0.0, D5=D0,
                                   ratio_global_over_D5=best[0] / D0, D5_global=bool(best[1] < 1e-9),
                                   prof_t0p05_minus_D5=float(prof[50] - prof[0]), prof_t0p2_minus_D5=float(prof[200] - prof[0]))
    # (4)
    out['lam_swap'] = {}
    for lsw in (0.0, 0.00196, 0.0060):
        Dl = np.array([depth(lsw, a_, b_) for a_, b_ in zip(Af, Bf)])
        k = int(np.argmin(Dl))
        out['lam_swap'][str(lsw)] = dict(deepest_t=float(tg[k]), ratio_deepest_over_D5=float(Dl[k] / Dl[0]),
                                         ratio_end=float(Dl[-1] / Dl[0]), D5_WINS=bool(k == 0))
    # (5)
    cuts = d['stage2']['cut_info']
    out['ncuts'] = len(cuts)
    out['cut_max_normR'] = max([c['normR'] for c in cuts], default=None)
    out['cut_max_normL'] = max([c['normL'] for c in cuts], default=None)
    out['stage3b'] = {k: d['stage3b'].get(k) for k in ('Lam_h', 'K', 'lam_h', 'Enorm', 'B', 'two_field', 'dl_1loop',
                                                        'lam_mR', 'Mh', 'heavy_min')}
    return out


if __name__ == '__main__':
    res = []
    for s in (0, 1, 2):
        o = analyse(s)
        res.append(o)
        print(json.dumps(o, indent=1, default=float), flush=True)
    (HERE / 'ref_depth_tuning.json').write_text(json.dumps(res, indent=1, default=float), encoding='utf-8')
    print('done')
