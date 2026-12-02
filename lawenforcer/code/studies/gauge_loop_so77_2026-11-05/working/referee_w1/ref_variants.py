"""Referee check C4/C6: band edges with own integrator; V-2L with own two-loop coefficients (including the Majorana
Yukawa term that v2l.py omits); renormalisation-scale variation with own A, B; tree-level unitarity of the boundary
condition lambda_N (phi.phi)^2/4 for n = 128.
Two-loop gauge (product group, general formula as verified in ref_sm.py on the SM):
  B_aa = -34/3 C2(G)^2 + sum_Weyl S2_a (10/3 C2(G_a) + 2 C2_a) + sum_cs S2_a (2/3 C2(G_a) + 4 C2_a); B_ac = ... 2 C2_c / 4 C2_c
  Yukawa: -Tr[C2_a(F) sum_b Y^b Y^b dag] / d(G_a), evaluated numerically from the model's Yukawa structures."""
import sys, math, json, pathlib
from fractions import Fraction as F
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_rg_gw as R
from scipy.optimize import brentq
K16 = 16 * math.pi**2
# ---- own two-loop matrix for the W1 content ----
d4 = {'1': 1, '4': 4, '10': 10}; T4 = {'1': F(0), '4': F(1, 2), '10': F(3)}; C4 = {'1': F(0), '4': F(15, 8), '10': F(9, 2)}
d2 = {'1': 1, '2': 2, '3': 3}; T2 = {'1': F(0), '2': F(1, 2), '3': F(2)}; C2 = {'1': F(0), '2': F(3, 4), '3': F(2)}
weyl = [('4', '2', '1')] * 3 + [('4', '1', '2')] * 3
cs = [('10', '1', '3'), ('10', '3', '1'), ('1', '2', '2')]
CG = [F(4), F(2), F(2)]
def S2(rep, a):
    r4, rL, rR = rep
    return [T4[r4] * d2[rL] * d2[rR], T2[rL] * d4[r4] * d2[rR], T2[rR] * d4[r4] * d2[rL]][a]
def Cas(rep, a):
    r4, rL, rR = rep
    return [C4[r4], C2[rL], C2[rR]][a]
B2 = np.zeros((3, 3))
for a in range(3):
    for c in range(3):
        if a == c:
            v = -F(34, 3) * CG[a]**2 + sum(S2(r, a) * (F(10, 3) * CG[a] + 2 * Cas(r, a)) for r in weyl) \
                + sum(S2(r, a) * (F(2, 3) * CG[a] + 4 * Cas(r, a)) for r in cs)
        else:
            v = sum(S2(r, a) * 2 * Cas(r, c) for r in weyl) + sum(S2(r, a) * 4 * Cas(r, c) for r in cs)
        B2[a, c] = float(v)
print('own two-loop B (4, L, R):', B2.tolist())
# ---- Yukawa coefficients of the two-loop gauge beta, numerically ----
import ps_model
M = ps_model.build(); C = M.C
Ya = {s: np.array([M.ys[s](e) for e in np.eye(C.n)]) for s in M.ys}
dG = {'4': 15, 'L': 3, 'R': 3}
ycoef = {}
for s in ('f', 'y'):
    YY = np.einsum('aij,akj->ik', Ya[s], Ya[s].conj())          # sum_a Y^a Y^a dag (unit coupling)
    for fac in ('4', 'L', 'R'):
        C2F = sum(G @ G for ff, G in M.fg if ff == fac)
        ycoef[(s, fac)] = np.trace(C2F @ YY).real / dG[fac]
print('two-loop gauge Yukawa coefficients Tr[C2_a(F) Y Y^dag]/d(G_a) per unit coupling:', {f'{k[0]},{k[1]}': round(v, 6) for k, v in ycoef.items()})

def beta_up2(v, majorana=True):
    base = R.beta_up(v)
    g = v[:3]; f = v[3:6]; y = v[6]
    yt = np.array([ycoef[('y', fac)] for fac in ('4', 'L', 'R')]) * y * y
    if majorana:
        yt = yt + np.array([ycoef[('f', fac)] for fac in ('4', 'L', 'R')]) * np.sum(f * f)
    base[:3] += g**3 * (B2 @ (g * g) - yt) / K16**2
    return base

def gw_with(upfun, fm, pat, Lb, lN):
    mult = R.PATS[pat]
    v0 = np.array([R.G0['4'], R.G0['L'], R.G0['R'], fm * mult[0], fm * mult[1], fm * mult[2], R.Y3])
    ts, ys = R.rk4(lambda t, v: upfun(v), v0, math.log(R.MR), math.log(2.435e18), 6000)
    up = R.Interp(ts, ys, lambda t, v: upfun(v))
    tb, tR = math.log(Lb), math.log(R.MR)
    f_dn = lambda t, c: R.beta_c(c, *R.unpack(up(t)))
    td, cd = R.rk4(f_dn, lN * R.cN, tb, tR, max(200, int(400 * (tb - tR))))
    dn = R.Interp(td, cd, f_dn)
    lam = cd @ R.ID5; k = np.where(lam <= 0)[0][0]
    tstar = td[0] if k == 0 else brentq(lambda t: dn(t) @ R.ID5, td[k], td[k - 1], xtol=1e-13)
    g, fam = R.unpack(up(tstar)); A, Bc, parts, _ = R.AB(dn(tstar), g, fam)
    v = math.exp(tstar - A / (2 * Bc) - 0.25)
    return dict(mustar=math.exp(tstar), MWR=g['R'] * v / math.sqrt(2), A=A, B=Bc, up=up, dn=dn, tstar=tstar)

if __name__ == '__main__':
    out = {}
    one = lambda v: R.beta_up(v)
    # band upper edges, one-loop gauge (own integrator)
    for fm, pat in ((0.5681, 'S'), (0.5681, 'H'), (0.5681, 'D'), (1e-5, 'H'), (0.3, 'H')):
        fn = lambda l: math.log(gw_with(one, fm, pat, 1e16, l)['MWR'] / R.BAND[1])
        edge = brentq(fn, 0.3, 3.0, xtol=1e-4)
        out[f'edge1L {fm} {pat}'] = edge
        print(f'one-loop gauge, Lb 1e16, f {fm} {pat}: band upper edge at lambda_N = {edge:.4f}', flush=True)
    # V-2L
    for fm, pat in ((0.5681, 'S'), (0.5681, 'D'), (1e-5, 'H')):
        r1 = gw_with(one, fm, pat, 1e16, 1.0)
        r2 = gw_with(lambda v: beta_up2(v, majorana=False), fm, pat, 1e16, 1.0)
        r3 = gw_with(lambda v: beta_up2(v, majorana=True), fm, pat, 1e16, 1.0)
        try:
            e3 = brentq(lambda l: math.log(gw_with(lambda v: beta_up2(v, True), fm, pat, 1e16, l)['MWR'] / R.BAND[1]), 0.3, 3.0, xtol=1e-4)
        except ValueError:
            e3 = None
        out[f'V2L {fm} {pat}'] = dict(MWR_1L=r1['MWR'], MWR_2L_noMaj=r2['MWR'], MWR_2L_withMaj=r3['MWR'], edge_2L_withMaj=e3)
        print(f'V-2L f {fm} {pat}, lambda_N 1: M_WR one-loop {r1["MWR"]:.5e}; two-loop (as v2l.py, y only) {r2["MWR"]:.5e} '
              f'({(r2["MWR"] / r1["MWR"] - 1) * 100:+.2f} %); two-loop incl. Majorana Yukawa term {r3["MWR"]:.5e} '
              f'({(r3["MWR"] / r1["MWR"] - 1) * 100:+.2f} %); band edge (2L incl. Maj) lambda_N = {e3}', flush=True)
    # scale variation with own A, B, for D at lambda_N = 1 and S at lambda_N = 1
    for fm, pat in ((0.5681, 'D'), (0.5681, 'S')):
        r = gw_with(one, fm, pat, 1e16, 1.0)
        rows = []
        for x in (-0.5, 0.0, 0.5, 0.75, 1.0):
            t = r['tstar'] + x
            c = r['dn'](t); g, fam = R.unpack(r['up'](t)); lam = c @ R.ID5
            A, Bc, _, _ = R.AB(c, g, fam)
            phi = math.exp(t - (lam + A) / (2 * Bc) - 0.25)
            rows.append((math.exp(x), g['R'] * phi / math.sqrt(2)))
        out[f'scale {fm} {pat}'] = rows
        print(f'scale variation f {fm} {pat} lambda_N 1: ' + ', '.join(f'mu/mu* {a:.3f}: M_WR {b:.4e} ({b / rows[1][1]:.4f})' for a, b in rows), flush=True)
    # unitarity of the boundary condition
    n = 128
    amp = lambda lN: 2 * lN * (n + 2)
    print(f'tree-level O({n})-singlet amplitude |M| = 2 lambda_N (n+2) = {amp(1.0):.1f} lambda_N; |a0| = |M|/(32 pi) <= 1/2 '
          f'(identical-particle normalisation) gives lambda_N <= 8 pi/(n+2) = {8 * math.pi / (n + 2):.4f}; '
          f'with a0 = M/(16 pi): lambda_N <= {4 * math.pi / (n + 2):.4f}. One-loop rate (n+8) lambda_N/(8 pi^2) = {(n + 8) / (8 * math.pi**2):.4f} lambda_N.')
    json.dump(out, open(HERE / 'ref_variants_output.json', 'w'), indent=1, default=float)
