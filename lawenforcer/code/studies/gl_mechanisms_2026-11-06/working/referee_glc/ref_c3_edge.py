"""Referee follow-up to ref_c3.py: for the three R3 cases, the part of the window where W1's own convention (method 1:
the D5 quartic crosses zero ABOVE the matching scale) holds AFTER the self-consistent rematch (matching at m_R(own)),
and whether rho' = M_WR'/m_R(own) lies inside the own band there. For each case: the rematched crossing edge
(mu*' = mu_m), the Lambda_b where |ln rho'| = u on the crossing side, and the K-conditions at the middle of that interval
(B' > 0, smallest spherical-Hessian eigenvalue of V_4 at n_D5 at mu*', W1's flat-first multistart at mu*').
Definitions and machinery: ref_c3.py (executed up to its point list).
Usage: python ref_c3_edge.py > ref_c3_edge_run1_output.txt"""
import sys, math, json, time, pathlib
import numpy as np
from scipy.optimize import brentq
HERE = pathlib.Path(__file__).resolve().parent
src = (HERE / 'ref_c3.py').read_text(encoding='utf-8')
cut = src.index('GLC = RG.NOTES')
g = {'__file__': str(HERE / 'ref_c3.py'), '__name__': 'ref_c3_defs'}
exec(compile(src[:cut], 'ref_c3_defs', 'exec'), g)
full_point, E, RG = g['full_point'], g['E'], g['RG']
from fastv2 import FastV2, sphere_min_lbfgs          # W1 (read-only), path set by ref_gw
from w1_rg import orbit_info, is_D5, special_starts
t0 = time.time()
w = E.w; n5 = E.n5; C = E.C
SP = special_starts(w)
def sph_hess_min(c):
    Vpp = np.tensordot(c, E.H5, axes=1)
    grad = np.array(w.M.B.grad(n5)); gr = c @ grad
    Pp = np.eye(C.n) - np.outer(n5, n5)
    Hs = Pp @ (Vpp - (gr @ n5) * np.eye(C.n)) @ Pp
    ev = np.linalg.eigvalsh(Hs); ev = ev[np.abs(ev) > 1e-12 * max(1.0, np.abs(ev).max())]
    return float(ev.min())
def flat_first(c, nrand=16, seed=77):
    rng = np.random.default_rng(seed)
    fv = FastV2(w, c)
    S = np.array(list(SP.values()) + [rng.normal(size=C.n) for _ in range(nrand)])
    pol = sphere_min_lbfgs(fv, S, gtol=1e-10, ftol=1e-14)
    return float(pol[0][0]), bool(is_D5(orbit_info(w, pol[0][1])))
def rematch_c(case, Lb):
    """couplings at mu*' of the rematched run (for the K-checks)"""
    r = full_point(case, Lb)
    su = E.run_up(RG.fam0_of(*case))
    gw = E.limit_point(su, Lb, 1e4)
    teval = gw['tstar'] if gw['crossing'] else math.log(RG.MR)
    cl, m2v, MWR, _ = g['spectrum'](gw['c'], su.unpack(su.sol(teval))[0], gw['v'])
    o = g['mR_own'](g['thresholds'](cl, m2v, MWR))
    su_m = E.run_up(RG.fam0_of(case[0], case[1], y3=o['yt']), g0={'4': o['g4'], 'L': o['gL'], 'R': o['gL']}, mlow=o['mu'])
    gw2 = E.limit_point(su_m, Lb, 1e4, t_match=math.log(o['mu']))
    return r, gw2
out = {}
GLC_EDGE = {(1e-5, 'H'): 7.648390e15, (0.5681, 'S'): 8.088400e15, (0.5681, 'D'): 9.099943e15}
GLC_SC = {(1e-5, 'H'): 7.094320e15, (0.5681, 'S'): 7.541688e15, (0.5681, 'D'): 8.584879e15}
for case in ((0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')):
    lo, hi = math.log(GLC_SC[case]), math.log(GLC_EDGE[case] * 1.01)
    assert not full_point(case, math.exp(lo))['crossing_re'] and full_point(case, math.exp(hi))['crossing_re']
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if full_point(case, math.exp(mid))['crossing_re']:
            hi = mid
        else:
            lo = mid
        if hi - lo < 1e-6:
            break
    Le = math.exp(hi); re = full_point(case, Le)
    line = (f"case {case}: rematched crossing edge Lambda_b = {Le:.5e} (C1's M1 lower edge, matching at m_R: {GLC_EDGE[case]:.5e}); "
            f"rho' there {re['rho_re']:.5f}, u {re['u']:.4f}, |ln rho'| {abs(math.log(re['rho_re'])):.4f}")
    if abs(math.log(re['rho_re'])) <= re['u']:
        f = lambda x: (lambda r: abs(math.log(r['rho_re'])) - r['u'])(full_point(case, math.exp(x)))
        Lu = math.exp(brentq(f, math.log(Le), math.log(GLC_EDGE[case] * 1.01), xtol=1e-6))
        Lm = math.sqrt(Le * Lu)
        rm, gw2 = rematch_c(case, Lm)
        mv, isd5 = flat_first(gw2['c'])
        line += (f"\n   INSIDE the own band with method 1 (W1's convention at the self-consistent matching scale) for Lambda_b in "
                 f"[{Le:.4e}, {Lu:.4e}] GeV (width {Lu / Le:.4f}); at the middle {Lm:.4e}: rho' {rm['rho_re']:.5f}, u {rm['u']:.4f}, "
                 f"crossing {gw2['crossing']} (mu*' {gw2['mustar']:.4e} >= mu_m {rm['mu_m']:.4e}), B' {gw2['B']:.5f}, "
                 f"smallest spherical-Hessian eigenvalue {sph_hess_min(gw2['c']):+.4f}, flat-first minimum {mv:+.2e}, D5 first {isd5}")
        out[str(case)] = dict(edge=Le, upper=Lu, mid=Lm, rho_mid=rm['rho_re'], u_mid=rm['u'], B=gw2['B'], D5=isd5)
    else:
        line += " -> outside the own band; closest approach in W1's convention after the rematch"
        out[str(case)] = dict(edge=Le, rho_edge=re['rho_re'], u_edge=re['u'])
    print(line + f"; {time.time() - t0:.0f} s", flush=True)
json.dump(out, open(HERE / 'ref_c3_edge_output.json', 'w'), indent=1, default=float)
print(f'done in {time.time() - t0:.0f} s')
