"""Referee checks of the ingredients (no GL-Z code imported):
 (1) my hard-coded Yukawa coefficients against W1's betacore at random points;
 (2) my vectorised quartic functional against GLS.beta_c (GL-S's own loop code) at random points;
 (3) c_N . I(n) = 1 on the unit sphere (B1's norm^2);
 (4) the sign structure of the four terms along a direction n (unit):
       S(n) = 1/2 Gm(c,c) . I(n)          against  Tr[(V''(n))^2]      (scalar loop, >= 0 if proportional)
       G(n) = 3/2 sum g^2 g^2 T . I(n)    against  Tr[(M_V^2(n))^2]    (gauge box)
       F(n) = sum prod F . I(n), f only   against  Tr[(M M^+)^2]       (Majorana box)
     at random directions and at the probes;
 (5) the probe names and the Majorana trace ratio H(n) = Tr[(MM^+)^2]/(Tr MM^+)^2 at the probes."""
import sys, math, time, json, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import rz_common as R

t0 = time.time()
S, pnames, PI_, probes = R.engine()
print(f'engine built in {time.time() - t0:.1f} s; K = {S.K}; probes {pnames}', flush=True)
out = {}
# (1)
out['yukawa_vs_betacore'] = R.check_yukawa(S)
print(f"(1) Yukawa: max rel deviation from betacore {out['yukawa_vs_betacore']:.2e}", flush=True)
# (2)
RB = R.RBeta(S)
rng = np.random.default_rng(3); worst = 0.0
for _ in range(6):
    c = rng.normal(size=S.K) * 10
    g = {'4': rng.uniform(0.4, 1.2), 'L': rng.uniform(0.4, 1.2)}; g['R'] = g['L']
    fam = [{s: rng.uniform(-3, 3) for s in S.names} for _ in range(3)]
    ref = R.gr.GLS.beta_c(S, c, g, fam)
    Y = np.array([[fam[i][s] for s in S.names] for i in range(3)])
    mine = RB.beta(c, np.array([g['4'] ** 2, g['L'] ** 2, g['R'] ** 2]), Y)
    worst = max(worst, float(np.abs(mine - ref).max() / np.abs(ref).max()))
out['beta_vs_GLS_beta_c'] = worst
print(f'(2) quartic functional: max rel deviation from GLS.beta_c {worst:.2e}', flush=True)
# (3)
dirs = [rng.normal(size=S.C.n) for _ in range(4)]
dirs = [d / np.linalg.norm(d) for d in dirs]
In = [S.M.B.val(d) for d in dirs]
out['cN_dot_I'] = [float(S.cN @ I) for I in In] + [float(S.cN @ I) for I in PI_]
print(f"(3) c_N . I(n): random {out['cN_dot_I'][:4]}, probes min/max {min(out['cN_dot_I'][4:]):.12f} "
      f"{max(out['cN_dot_I'][4:]):.12f}", flush=True)


# (4)
def Mf(n):
    return S.M.ys['f'](n)


def trH(n):
    M = Mf(n); MM = M @ M.conj().T
    return float(np.real(np.trace(MM @ MM))), float(np.real(np.trace(MM)))


fkeys = [k for k in RB.Fk if set(k) == {'f'}]
assert len(fkeys) == 1
Fff = S.Fm[fkeys[0]]
rows = []
c_test = S.cN * 3.0 + rng.normal(size=S.K)
g2 = np.array([0.6, 0.5, 0.5])
for nm, n, I in [(f'rand{k}', d, I) for k, (d, I) in enumerate(zip(dirs, In))] + \
                [(nm, probes[nm] / np.linalg.norm(probes[nm]), PI_[j]) for j, nm in enumerate(pnames)]:
    h4, h2 = trH(n)
    Fn = float(Fff @ I)
    Hn = np.tensordot(c_test, S.M.B.hess(n), axes=1)
    Sn = float(0.5 * (RB.G2 @ np.outer(c_test, c_test).ravel()) @ I)
    trS = float(np.trace(Hn @ Hn))
    gdict = {0: math.sqrt(g2[0]), 1: math.sqrt(g2[1]), 2: math.sqrt(g2[2])}
    MV = S.C.mass2(n, gdict)
    trV = float(np.trace(MV @ MV))
    Gn = float((1.5 * (g2[RB.Ti[:, 0]] * g2[RB.Ti[:, 1]]) @ RB.Ta) @ I)
    rows.append(dict(name=nm, F_ffff_I=Fn, trMM4=h4, trMM2=h2, ratio_F=(Fn / h4 if h4 > 1e-14 else None),
                     S_I=Sn, trV2=trS, ratio_S=Sn / trS, G_I=Gn, trMV4=trV, ratio_G=(Gn / trV if trV > 1e-14 else None),
                     H_norm=(h4 / h2 ** 2 if h2 > 1e-14 else None)))
for r in rows:
    print(f"   {r['name']:16s} F.I {r['F_ffff_I']:+.6e} TrMM4 {r['trMM4']:.6e} ratio {r['ratio_F']}; "
          f"S.I/Tr(V''^2) {r['ratio_S']:.6f}; G.I {r['G_I']:+.5e} TrMV4 {r['trMV4']:.5e} ratio {r['ratio_G']}; "
          f"H = TrMM4/(TrMM2)^2 {r['H_norm']}", flush=True)
out['rows'] = rows
json.dump(out, open(HERE / 'rz_checks_output.json', 'w'), indent=1, default=float)
print(f'done in {time.time() - t0:.1f} s', flush=True)
