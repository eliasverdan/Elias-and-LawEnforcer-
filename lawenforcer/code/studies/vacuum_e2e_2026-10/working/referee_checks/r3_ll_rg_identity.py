"""Referee r3: the one-step leading-log quartics from the one-loop RG identity, with no engine call (r0_indep only).

Identity (MS-bar, Landau gauge, one loop): for any field point q,
   beta_lambda^(no legs) q^4/24 = (1/2) STr M^4(q)|_quartic,   legs: 4 gamma_10 V_4 on the pure-10 block,
so on a pure-10 unit-T direction X (D5, C4):
   16 pi^2 dQ_X/dt = (1/2) STr4(X) + 4 gamma_10 Q_X,      gamma_10 = yM^2/2 - 3 g^2 (C2(10) + C2(3)) = -15.5 g^2,
and the block mass factors of the record's convention (bidoublet mass at mu0 set equal to m0^2):
   u_10 = 1 + t [tr K(D5) + 2 gamma_10 + sum_8 mu(D5)]/16pi^2,  u_6 likewise on a pure-6 point with gamma_6 = -3.5 g^2.
Checks: Q_D5(kappa, t) against e2e_ll_windows_run1.json for R, M1, M2, W at every kappa; u_10, u_6 against the JSON.
Then: the edges (upper Q_D5 = 0; lower Q_D5 = Q_C4, both pure 10 so the mass factor drops out), the piece budget of
beta_Q(D5), the effect of the bidoublet-mass convention on u, and a three-family variant of the fermion pieces.
"""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import r0_indep as I  # noqa: E402

WK = HERE.parent
LL = json.loads((WK/'e2e_ll_windows_run1.json').read_text(encoding='utf-8'))
g2 = I.GSQ
gam10 = I.YM2/2 - 3*g2*(I.casimir(I.D5, I.GEN4) + I.casimir(I.D5, I.GEN2))
S6 = np.zeros((8, 8), complex); S6[0, 3] = S6[3, 0] = 1; S6[1, 2] = S6[2, 1] = -1
SEXT = I.unitT(S6)
gam6 = I.YM2/2 - 3*g2*(I.casimir(SEXT, I.GEN4) + I.casimir(SEXT, I.GEN2))
print(f'gamma_10 = {gam10:.6f} (= -15.5 g^2 = {-15.5*g2:.6f}); gamma_6 = {gam6:.6f} (= -3.5 g^2 = {-3.5*g2:.6f})', flush=True)
OUT = dict(gamma10=gam10, gamma6=gam6)


def betaQ(X, kap, nfam=1):
    sp = I.ray_spectrum(X, kap)
    s4, parts = I.str4(sp)
    if nfam != 1:
        s4 += (nfam - 1)*parts['ferm']
    gY = nfam*I.YM2/2
    gam = gY - 3*g2*(I.casimir(X, I.GEN4) + I.casimir(X, I.GEN2))
    return 0.5*s4 + 4*gam*sp['Qtree'], sp, parts, gam


# (1) Q_D5 against the record's engine-based A4 values, all configurations and kappa
worst = 0.0
for cfg_, d in LL['configs'].items():
    t = d['t']
    for k, p in d['points'].items():
        kap = float(k)
        bq, sp, _, _ = betaQ(I.D5, kap)
        Q = sp['Qtree'] + t*bq/I.P16
        worst = max(worst, abs(Q - p['Q_D5'])/max(abs(p['Q_D5']), 1e-3))
print(f'(1) Q_D5(kappa, t) from the RG identity vs the engine-based A4 JSON (4 configs, {sum(len(d["points"]) for d in LL["configs"].values())} points): '
      f'max rel (floor 1e-3) {worst:.2e}', flush=True)
OUT['Q_D5_vs_A4_maxrel'] = worst

# (2) u_10, u_6 in the record's convention and with the bidoublet mass a = 0
worst_u = 0.0
urows = {}
for cfg_, d in LL['configs'].items():
    t = d['t']
    for k in ('1.03', '1.07'):
        kap = float(k)
        spD = I.ray_spectrum(I.D5, kap)
        spS = I.ray_spectrum(SEXT, kap)
        phiD, phiS = float(np.sum(spD['mu'])), float(np.sum(spS['mu']))
        u10 = 1 + t*(np.sum(spD['k']) + 2*gam10 + phiD)/I.P16
        u6 = 1 + t*(np.sum(spS['k']) + 2*gam6 + phiS)/I.P16
        u10c = 1 + t*(np.sum(spD['k']) + 2*gam10)/I.P16
        u6c = 1 + t*(np.sum(spS['k']) + 2*gam6)/I.P16
        ref = d['points'][k]['u']
        worst_u = max(worst_u, abs(u10 - ref[0])/ref[0], abs(u6 - ref[1])/ref[1])
        urows[f'{cfg_}|{k}'] = dict(u10=u10, u6=u6, ref=ref[:2], u10_a0=u10c, u6_a0=u6c, phi_term=t*phiD/I.P16,
                                    ratio=u10/u6, ratio_a0=u10c/u6c, ratio_exp=np.exp(u10c - 1)/np.exp(u6c - 1))
        print(f"(2) {cfg_} k={k}: u10 {u10:.6f} (JSON {ref[0]:.6f}), u6 {u6:.6f} (JSON {ref[1]:.6f}); bidoublet-mass term "
              f"t sum mu/16pi^2 = {t*phiD/I.P16:+.4f}; with a = 0: u10 {u10c:.4f}, u6 {u6c:.4f}; ratio u10/u6 {u10/u6:.4f} -> "
              f"{u10c/u6c:.4f} (a = 0), {np.exp(u10c - 1)/np.exp(u6c - 1):.4f} (a = 0, exponentiated)", flush=True)
print(f'    max rel deviation of u from the JSON: {worst_u:.2e}', flush=True)
OUT['u'] = urows
OUT['u_vs_A4_maxrel'] = worst_u

# (3) edges from the identity: upper Q_D5 = 0, lower Q_D5 = Q_C4
from scipy.optimize import brentq  # noqa: E402


def QLL(X, kap, t, nfam=1):
    bq, sp, _, _ = betaQ(X, kap, nfam)
    return sp['Qtree'] + t*bq/I.P16


edges = {}
for cfg_, d in LL['configs'].items():
    t = d['t']
    up = brentq(lambda k: QLL(I.D5, k, t), 1.0, 1.15, xtol=1e-12)
    lo = brentq(lambda k: QLL(I.D5, k, t) - QLL(I.C4, k, t), 0.95, 1.1, xtol=1e-12)
    isl = d['islands'][0]
    edges[cfg_] = dict(t=t, low=lo, high=up, width=up - lo, A4_low=[isl['fails_below'], isl['kappa_low']],
                       A4_high=[isl['kappa_high'], isl['fails_above']])
    ok = isl['fails_below'] <= lo <= isl['kappa_low'] and isl['kappa_high'] <= up <= isl['fails_above']
    print(f"(3) {cfg_} t={t:+.4f}: identity edges [{lo:.5f}, {up:.5f}] width {up - lo:.5f}; A4 brackets low "
          f"({isl['fails_below']}, {isl['kappa_low']}], high [{isl['kappa_high']}, {isl['fails_above']}) -> "
          f"{'consistent' if ok else 'INCONSISTENT'}", flush=True)
# tree check and t at which kappa_ref = 1.07 leaves the window
print(f"    tree edges: low {brentq(lambda k: QLL(I.D5, k, 0.0) - QLL(I.C4, k, 0.0), 0.95, 1.1):.6f}, "
      f"high {brentq(lambda k: QLL(I.D5, k, 0.0), 1.0, 1.2):.6f} (1, 8/7 = {8/7:.6f})", flush=True)
tstar = brentq(lambda t: QLL(I.D5, 1.07, t), -5, 0)
print(f"    Q_D5(1.07) = 0 at t = {tstar:.4f}", flush=True)
OUT['edges'] = edges
OUT['t_star_1.07'] = tstar

# (4) budget of 16pi^2 dQ_D5/dt at kappa = 1.07 (and 1.02)
for kap in (1.02, 1.07):
    bq, sp, parts, gam = betaQ(I.D5, kap)
    legsY = 4*(I.YM2/2)*sp['Qtree']
    legsG = 4*(gam - I.YM2/2)*sp['Qtree']
    bud = dict(H_self=0.5*parts['hloop'], bidoublet=0.5*parts['phi'], vector=0.5*parts['vec'], fermion=0.5*parts['ferm'],
               legs_yukawa=legsY, legs_gauge=legsG)
    print(f"(4) k={kap}: 16pi^2 dQ_D5/dt = {bq:.4f} = " + ', '.join(f'{k} {v:+.4f}' for k, v in bud.items())
          + f"  (Q_tree {sp['Qtree']:.5f})", flush=True)
    OUT[f'budget|{kap}'] = dict(total=bq, **bud)
    bqC, spC, partsC, _ = betaQ(I.C4, kap)
    print(f"    C4: 16pi^2 dQ_C4/dt = {bqC:.4f} (Q_tree {spC['Qtree']:.5f}); H_self {0.5*partsC['hloop']:+.4f}, "
          f"bidoublet {0.5*partsC['phi']:+.4f}, vector {0.5*partsC['vec']:+.4f}, fermion {0.5*partsC['ferm']:+.4f}", flush=True)

# (5) three equal families coupled to H (fermion STr and Yukawa legs x3): edges
for cfg_, d in LL['configs'].items():
    t = d['t']
    try:
        up3 = brentq(lambda k: QLL(I.D5, k, t, 3), 1.0, 1.3, xtol=1e-12)
    except ValueError:
        up3 = float('nan')
    lo3 = brentq(lambda k: QLL(I.D5, k, t, 3) - QLL(I.C4, k, t, 3), 0.9, 1.2, xtol=1e-12)
    print(f"(5) three families, {cfg_}: edges [{lo3:.5f}, {up3:.5f}] (one family: [{edges[cfg_]['low']:.5f}, {edges[cfg_]['high']:.5f}]); "
          f"16pi^2 dQ_D5/dt at 1.07: {betaQ(I.D5, 1.07, 3)[0]:.3f} (one family {betaQ(I.D5, 1.07)[0]:.3f})", flush=True)
    OUT[f'three_families|{cfg_}'] = dict(low=lo3, high=up3)
(HERE/'r3_ll_rg_identity_run1.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
