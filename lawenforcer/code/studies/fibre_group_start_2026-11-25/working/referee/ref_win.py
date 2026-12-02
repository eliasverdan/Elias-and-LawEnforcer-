"""Referee check C(ii): the Lambda_b window under the RECORD's criterion (GL-C C1 'M1 windows': lower edge where the
D5 crossing mu* reaches m_R, upper edge M_WR = 1.7 m_R), with the SX engine, lamN = 100 (SX's 'limit').
usage: py -3.11 -u ref_win.py CONTENT MODE   (CONTENT = B2 / S2 / S1, MODE = B2 / S2R / S1)"""
import os, sys, pathlib
sys.dont_write_bytecode = True
os.environ['SX_CONTENT'] = sys.argv[1]; mode = sys.argv[2]
SX = pathlib.Path(__file__).resolve().parents[1] / 'sextet'
os.chdir(SX); sys.path.insert(0, str(SX))
import numpy as np
from scipy.optimize import brentq
import rx, gx
MR = rx.MR
def probe(Lb, lam, pat, fm):
    r = gx.probe(Lb, lam, rx.pattern(pat, fm), mode, rx.LIB)
    gw = r['gw']; g2s = r['run'].cpl(r['t'])[1]
    phi = r['mu'] * np.exp(0.5 * (-0.5 - gw['A'] / gw['B']))
    return r['mu'], g2s * phi / np.sqrt(2), r
for lam in (100.0,):
    for pat, fm in (('D', 0.5681), ('S', 1e-5)):
        lo = brentq(lambda l: np.log(probe(10**l, lam, pat, fm)[0] / MR), 15.0, 16.5, xtol=1e-4)
        mu, M, r = probe(10**lo, lam, pat, fm)
        hi = brentq(lambda l: np.log(probe(10**l, lam, pat, fm)[1] / (1.7 * MR)), 15.0, 16.7, xtol=1e-4)
        mu2, M2, r2 = probe(10**hi, lam, pat, fm)
        print(f'{mode} lamN {lam:g} {pat} {fm:g}: record-criterion window [{10**lo:.4e}, {10**hi:.4e}] GeV, width x{10**(hi-lo):.3f};'
              f' at lower edge mu* {mu:.4e} M_WR/m_R {M/MR:.4f} D5 {r["d5"]}; at upper edge mu* {mu2:.4e} D5 {r2["d5"]}', flush=True)
