"""Variant V-y (W1 protocol s.5, reported, cannot change a verdict): the third-family Dirac coupling at m_R set to
y_3 = 0.484704 (own one-loop y_t) instead of 0.458480. Run only where the GW verdict is decided: Lambda_b = 1e16,
(f_max, pattern) in {(1e-5, H), (0.5681, S), (0.5681, D)}; M_WR at lambda_N = 1 and the lambda_N where M_WR enters the
band. Same functions as k3_scan.py (GW formula of the protocol)."""
import sys, math, json, pathlib
import numpy as np
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
from w1_rg import W1, special_starts
MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; BAND = (0.6 * MR, 1.7 * MR)
PI = math.pi
w = W1(); C = w.C; sp = special_starts(w); nD5 = sp['D5_R']
H_D5 = np.array(w.M.B.hess(nD5)); vD5 = w.M.B.val(nD5)
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}

def AB(c, g, fam):
    Vpp = np.tensordot(c, H_D5, axes=1); ms = np.linalg.eigvalsh(Vpp)
    MV = np.linalg.eigvalsh(C.mass2(nD5, {0: g['4'], 1: g['L'], 2: g['R']}))
    mf = []
    for cp in fam:
        mf += list(np.linalg.svd(cp['f'] * w.M.ys['f'](nD5) + cp['y'] * w.M.ys['y'](nD5), compute_uv=False)**2)
    A = B = 0.0
    for m2, n, cst in ((ms, 1.0, 1.5), (MV, 3.0, 5 / 6), (np.array(mf), -2.0, 1.5)):
        m2 = m2[np.abs(m2) > 1e-14]
        B += n * np.sum(m2**2); A += n * np.sum(m2**2 * (np.log(np.abs(m2)) - cst))
    return A / (64 * PI * PI), B / (64 * PI * PI)

def MWR(su, Lb, lN):
    sd = w.run_down(su, lN * w.cN, Lb, MR)
    vals = np.array([sd.y[:, k] @ vD5 for k in range(len(sd.t))]); neg = np.where(vals <= 0)[0]
    if not len(neg): return None
    k = neg[0]
    tstar = sd.t[0] if k == 0 else brentq(lambda t: sd.sol(t) @ vD5, sd.t[k], sd.t[k - 1], xtol=1e-12)
    cs = sd.sol(tstar); g, fam = w.unpack(su.sol(tstar)); A, B = AB(cs, g, fam)
    v = math.exp(tstar - A / (2 * B) - 0.25)
    return math.sqrt(C.mass2(v * nD5, {0: g['4'], 1: g['L'], 2: g['R']})[18, 18])

out = {}
for Y3 in (0.458480, 0.484704):
    for fm, pat in ((1e-5, 'H'), (0.5681, 'S'), (0.5681, 'D')):
        mult = PATS[pat]
        fam0 = [{'f': fm * mult[i], 'y': (Y3 if i == 2 else 0.0)} for i in range(3)]
        su = w.run_up(MR, G0, fam0, 2.435e18)
        m1 = MWR(su, 1.0e16, 1.0)
        try:
            le = brentq(lambda l: math.log(MWR(su, 1.0e16, l)) - math.log(BAND[1]), 0.3, 30.0, xtol=1e-4)
        except ValueError:
            le = None
        out[f'y3={Y3} f={fm} {pat}'] = dict(MWR_lambdaN_1=m1, lambdaN_band_upper_edge=le)
        print(f'y3 = {Y3}: f {fm:g} {pat}: M_WR(lambda_N = 1) = {m1:.4e}; band upper edge at lambda_N = {le}', flush=True)
json.dump(out, open(HERE / 'v_y_output.json', 'w'), indent=1)
