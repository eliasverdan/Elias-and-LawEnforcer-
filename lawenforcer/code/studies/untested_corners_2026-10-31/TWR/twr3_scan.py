"""twr3_scan.py -- TWR-3: phase scan of A1 = A3 = Tr f(D_A^dag D_A / Lambda^2) on the reached twisted arena (31 Oct 2026).
Arena (TWR-1): H+- = comp(X+-), X+- in C^(4x2) independent (32 real). Inherited field H = (H+ + H-)/2 on the sphere
||H||^2 = M (Lambda = 1); twist field Delta = (H+ - H-)/2 in the box ||Delta|| <= B ||H|| (B = 1; penalty outside).
Minimise at fixed ||H|| by scaling X+- -> t X+- (H, Delta scale by t^2). >= 200 starts, seeds 31301 + i.
Li: the minimum's H is rank one (sigma2/sigma1 < 1e-3). On the arena every rank-one H is in the D5 orbit (TWR-1 / REPORT).
Usage: python twr3_scan.py [nstarts] > twr3_scan_output.txt
"""
import sys, json, time
import numpy as np
from scipy.optimize import minimize
import twr_common as tc
from twr_common import comp, comp_grad, V_A1, H_D5, H_conespread, H_E, takagi

NST = int(sys.argv[1]) if len(sys.argv) > 1 else 200
B = 1.0
KAPPA = 1e4


def unpack(z):
    Xp = (z[0:8] + 1j * z[8:16]).reshape(4, 2)
    Xm = (z[16:24] + 1j * z[24:32]).reshape(4, 2)
    return Xp, Xm


def pack_grad(gp, gm):
    return np.concatenate([gp.real.ravel(), gp.imag.ravel(), gm.real.ravel(), gm.imag.ravel()])


def objective(z, M, name, Vref):
    Xp, Xm = unpack(z)
    Hp, Hm = comp(Xp), comp(Xm)
    H, Dl = (Hp + Hm) / 2, (Hp - Hm) / 2
    Nn = float(np.sum(np.abs(H) ** 2)); Dn = float(np.sum(np.abs(Dl) ** 2))
    if Nn < 1e-30:
        return 1e6, np.zeros_like(z)
    t = (M / Nn) ** 0.25
    V, gHp, gHm = V_A1(t * t * Hp, t * t * Hm, name, grad=True)          # H(tX) = t^2 H(X)
    # dV/dz at y = t z: chain through comp, then through the normalisation t(z)
    gy = pack_grad(comp_grad(gHp, t * Xp), comp_grad(gHm, t * Xm))     # gradient w.r.t. y = t z
    gN = pack_grad(comp_grad(H, Xp), comp_grad(H, Xm))                  # dN = Re<H, dH+ + dH->
    gD = pack_grad(comp_grad(Dl, Xp), -comp_grad(Dl, Xm))               # dD = Re<Delta, dH+ - dH->
    g = t * gy - (t / (4 * Nn)) * np.dot(gy, z) * gN
    obj = (V - Vref) / M ** 2
    gobj = g / M ** 2
    r2 = Dn / Nn
    if r2 > B * B:
        pen = KAPPA * (r2 - B * B) ** 2
        gr2 = (gD - r2 * gN) / Nn
        obj += pen
        gobj = gobj + 2 * KAPPA * (r2 - B * B) * gr2
    return obj, gobj


def state(z, M):
    Xp, Xm = unpack(z)
    Hp, Hm = comp(Xp), comp(Xm)
    H, Dl = (Hp + Hm) / 2, (Hp - Hm) / 2
    t2 = np.sqrt(M / float(np.sum(np.abs(H) ** 2)))
    return t2 * Hp, t2 * Hm, t2 * H, t2 * Dl


if __name__ == '__main__':
    # gradient check
    rng = np.random.default_rng(31300)
    z0 = rng.normal(size=32)
    for name in tc.CUTOFFS:
        f0, g0 = objective(z0, 1e-2, name, 0.0)
        h = 1e-6
        num = np.array([(objective(z0 + h * e, 1e-2, name, 0.0)[0] - objective(z0 - h * e, 1e-2, name, 0.0)[0]) / (2 * h)
                        for e in np.eye(32)])
        print(f'gradient check [{name}]: max |analytic - numeric| / max|g| = {np.max(np.abs(num - g0)) / np.max(np.abs(g0)):.1e}')
    results = {}
    t0 = time.time()
    for name in ('exp', 'pow3'):
        for M in (3e-4, 1e-2, 0.3):
            s = np.sqrt(M)
            V_D5 = V_A1(s * H_D5, s * H_D5, name)
            V_sp = V_A1(s * H_conespread, s * H_conespread, name)
            V_E = V_A1(s * H_E, s * H_E, name)
            best, mins = None, []
            for i in range(NST):
                rng = np.random.default_rng(31301 + i)
                z = rng.normal(size=32)
                res = minimize(objective, z, args=(M, name, V_D5), jac=True, method='L-BFGS-B',
                               options={'maxiter': 3000, 'gtol': 1e-10, 'ftol': 1e-15})
                Hp, Hm, H, Dl = state(res.x, M)
                sv = takagi(H)
                Vtrue = V_A1(Hp, Hm, name)
                r = float(np.linalg.norm(Dl) / np.linalg.norm(H))
                mins.append((Vtrue, sv[1] / sv[0], r, float(sv[3] / sv[0])))
                if best is None or Vtrue < best[0]:
                    best = (Vtrue, sv, r, res.x.copy())
            Vb, svb, rb_, xb = best
            rank1 = svb[1] / svb[0] < 1e-3
            n_r1 = sum(1 for m in mins if m[1] < 1e-3)
            n_box = sum(1 for m in mins if m[2] > B + 1e-6)
            spread_like = abs(Vb - V_sp) < 1e-9 * max(1.0, abs(V_sp)) + 1e-3 * abs(V_D5 - V_sp)
            key = f'{name}_M{M:g}'
            results[key] = dict(V_min=Vb, V_D5=V_D5, V_conespread=V_sp, V_E_formal=V_E, sv_min=list(map(float, svb / svb[0])),
                                r_min=rb_, rank_one=bool(rank1), n_rank_one=n_r1, n_box=n_box, n_starts=NST)
            print(f'[{name} M={M:g}] min V = {Vb:.10e} | V(D5,Delta=0) = {V_D5:.10e} | V(cone spread,Delta=0) = {V_sp:.10e} | '
                  f'formal V(E) - V(D5) = {V_E - V_D5:.1e}')
            print(f'    minimum: Takagi(H)/sigma1 = {np.round(svb / svb[0], 5)}; ||Delta||/||H|| = {rb_:.2e}; rank one: {rank1}; '
                  f'starts ending rank one: {n_r1}/{NST}; ending outside box: {n_box}; min equals cone spread: {spread_like}; '
                  f'V(D5) - V(min) = {V_D5 - Vb:.3e}  [{time.time() - t0:.0f}s]')
    json.dump(results, open('twr3_scan_results.json', 'w'), indent=1)
