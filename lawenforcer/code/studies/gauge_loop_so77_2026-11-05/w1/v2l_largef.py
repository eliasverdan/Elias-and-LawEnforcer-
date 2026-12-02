"""Variant V-2L (W1 protocol s.5, reported, cannot change a verdict): two-loop gauge running in the up-run (general
product-group coefficients, own implementation in w2/w2_scales.py, for the W1 content; Yukawa term 4 y^2 for the
bidoublet coupling), quartics one loop as in the grid. Case: f = 1e-5 (H); Lambda_b = 1e16 and 3e16; M_WR at
lambda_N = 1 and the lambda_N where M_WR enters the band, with one-loop and two-loop gauge running."""
import sys, math, json, pathlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'w2'))
from w1_rg import W1, special_starts
from ps_model import fermion_C2
from betacore import yukawa_beta_matrices
import importlib.util
spec = importlib.util.spec_from_file_location('w2s', HERE.parent / 'w2' / 'w2_scales.py')
MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480; BAND = (0.6 * MR, 1.7 * MR)
PI = math.pi; KK = 16 * PI * PI
# two-loop B matrix for the W1 content (K1), from the general formula (recomputed here to avoid running w2_scales)
from fractions import Fraction as F
def rep4(r): return {'1': (1, F(0), F(0)), '4': (4, F(1, 2), F(15, 8)), '10': (10, F(3), F(9, 2))}[r]
def rep2(r): return {'1': (1, F(0), F(0)), '2': (2, F(1, 2), F(3, 4)), '3': (3, F(2), F(2))}[r]
groups = [('4', F(4)), ('L', F(2)), ('R', F(2))]
weyl = [([rep4('4'), rep2('2'), rep2('1')], 3), ([rep4('4'), rep2('1'), rep2('2')], 3)]
csc = [([rep4('10'), rep2('1'), rep2('3')], 1), ([rep4('10'), rep2('3'), rep2('1')], 1), ([rep4('1'), rep2('2'), rep2('2')], 1)]
def S2(rep, a):
    p = F(1)
    for b, (d, T, C) in enumerate(rep):
        if b != a: p *= d
    return rep[a][1] * p
B = np.zeros((3, 3))
for a, (na, CG) in enumerate(groups):
    for c, (nc, CGc) in enumerate(groups):
        if a == c:
            v = -F(34, 3) * CG * CG + sum(m * S2(r, a) * (F(10, 3) * CG + 2 * r[a][2]) for r, m in weyl) \
                + sum(m * S2(r, a) * (F(2, 3) * CG + 4 * r[a][2]) for r, m in csc)
        else:
            v = sum(m * S2(r, a) * 2 * r[c][2] for r, m in weyl) + sum(m * S2(r, a) * 4 * r[c][2] for r, m in csc)
        B[a, c] = float(v)
print('two-loop B (4, L, R):', B.tolist())
w = W1(); C = w.C; sp = special_starts(w); nD5 = sp['D5_R']
H_D5 = np.array(w.M.B.hess(nD5)); vD5 = w.M.B.val(nD5)

def run_up(fam0, Lb, loops):
    nf = len(fam0)
    def pack(g, fam): return np.array([g['4'], g['L'], g['R']] + [fam[i][s] for i in range(nf) for s in ('f', 'y')])
    def unpack(v): return {'4': v[0], 'L': v[1], 'R': v[2]}, [{'f': v[3 + 2 * i], 'y': v[4 + 2 * i]} for i in range(nf)]
    def rhs(t, v):
        g, fam = unpack(v)
        gv = np.array([g['4'], g['L'], g['R']]); bv = np.array([w.b['4'], w.b['L'], w.b['R']])
        dg = -bv * gv**3 / KK
        if loops == 2:
            y2 = sum(cp['y']**2 for cp in fam)
            dg = dg + gv**3 * (B @ (gv * gv) - 4.0 * y2) / KK**2
        by, res = yukawa_beta_matrices(w.M.Ya, fam, fermion_C2(w.M, g))
        return pack(dict(zip(['4', 'L', 'R'], dg)), [{s: v / KK for s, v in d.items()} for d in by])
    sol = solve_ivp(rhs, (math.log(MR), math.log(Lb)), pack(G0, fam0), method='RK45', rtol=1e-9, atol=1e-12, dense_output=True)
    w.unpack = unpack
    return sol

def MWR(su, Lb, lN):
    sd = w.run_down(su, lN * w.cN, Lb, MR)
    vals = np.array([sd.y[:, k] @ vD5 for k in range(len(sd.t))]); neg = np.where(vals <= 0)[0]
    if not len(neg): return None
    k = neg[0]; ts = sd.t
    tstar = ts[0] if k == 0 else brentq(lambda t: sd.sol(t) @ vD5, ts[k], ts[k - 1], xtol=1e-12)
    cs = sd.sol(tstar); g, fam = w.unpack(su.sol(tstar))
    Vpp = np.tensordot(cs, H_D5, axes=1); ms = np.linalg.eigvalsh(Vpp)
    MV = np.linalg.eigvalsh(C.mass2(nD5, {0: g['4'], 1: g['L'], 2: g['R']}))
    mf = []
    for cp in fam:
        mf += list(np.linalg.svd(cp['f'] * w.M.ys['f'](nD5) + cp['y'] * w.M.ys['y'](nD5), compute_uv=False)**2)
    def part(m2, cst, mult):
        m2 = np.array(m2); m2 = m2[np.abs(m2) > 1e-14]
        return mult * np.sum(m2**2), mult * np.sum(m2**2 * (np.log(np.abs(m2)) - cst))
    bS, aS = part(ms, 1.5, 1); bV, aV = part(MV, 5 / 6, 3); bF, aF = part(mf, 1.5, -2)
    A = (aS + aV + aF) / (64 * PI * PI); Bc = (bS + bV + bF) / (64 * PI * PI)
    v = math.exp(tstar) * math.exp(-A / (2 * Bc) - 0.25)
    M2 = C.mass2(v * nD5, {0: g['4'], 1: g['L'], 2: g['R']})
    return math.sqrt(M2[18, 18])

out = {}
for name, fam0 in (('f=0.5681 S', [{'f': 0.0, 'y': 0.0}, {'f': 0.0, 'y': 0.0}, {'f': 0.5681, 'y': Y3}]),
                   ('f=0.5681 D', [{'f': 0.5681, 'y': 0.0}, {'f': 0.5681, 'y': 0.0}, {'f': 0.5681, 'y': Y3}])):
    for loops in (1, 2):
        Lb = 1.0e16
        su = run_up(fam0, Lb, loops)
        m1 = MWR(su, Lb, 1.0)
        try:
            le = brentq(lambda l: math.log(MWR(su, Lb, l)) - math.log(BAND[1]), 0.3, 30.0, xtol=1e-3)
        except Exception:
            le = None
        out[f'{name} {loops}loop'] = dict(MWR_lambdaN_1=m1, lambdaN_band_upper_edge=le)
        print(f'{name}, {loops}-loop gauge, Lb 1e16: M_WR(lambda_N = 1) = {m1:.4e}; band upper edge at lambda_N = {le}', flush=True)
json.dump(out, open('v2l_largef_output.json', 'w'), indent=1, default=float)
