"""Referee check of GL-C C1 (the strong-coupling limit), independent of glc/c1_scan.py: W1's engine with the referee's
own runner and GW assembly (ref_gw.py). For (1e-5, H) and (0.5681, D):
 - M_WR at lambda_N = 1e3 and 1e4 at three grid points (k = 16, 24, 32 of GL-C's grid) against c1_scan_out;
 - the window edges: L_cross (mu* = m_R, bisection), L_hi (M_WR = 1.7 m_R), L_0.6 (extended convention = 0.6 m_R);
 - B, Lambda_b/M_WR at the window centre.
Usage: python ref_c1.py > ref_c1_run1_output.txt"""
import sys, math, json, glob, time, pathlib
import numpy as np
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ref_gw as RG

t0 = time.time()
E = RG.Engine()
tR = math.log(RG.MR)
GLC = RG.NOTES / 'gl_mechanisms_2026-11-06' / 'glc'
cases = {}
for f in glob.glob(str(GLC / 'c1_scan_out' / 'worker*.json')):
    for c in json.load(open(f))['cases']:
        cases[(c['fmax'], c['pattern'])] = c
LBS = [2e15 * 50 ** (k / 32) for k in range(33)]
out = {}
for case in ((1e-5, 'H'), (0.5681, 'D')):
    su = E.run_up(RG.fam0_of(*case))
    their = cases[case]
    print(f'case {case}:', flush=True)
    for k in (16, 24, 32):
        Lb = LBS[k]
        r4 = E.limit_point(su, Lb, 1e4); r3 = E.limit_point(su, Lb, 1e3)
        p = their['points'][k]
        t4 = p['10000.0']['MWR']; t3 = p['1000.0']['MWR']
        print(f'  Lb {Lb:.4e}: referee M_WR(1e4) {r4["MWR"]:.6e} (GL-C {t4:.6e}, ratio {r4["MWR"] / t4:.6f}); '
              f'M(1e4)/M(1e3) - 1 = {r4["MWR"] / r3["MWR"] - 1:+.3e} (GL-C {t4 / t3 - 1:+.3e}); mu* {r4["mustar"]:.4e}; '
              f'B {r4["B"]:.5f}; Lb/M_WR {Lb / r4["MWR"]:.2f}', flush=True)
    def cross(Lb):
        return E.limit_point(su, Lb, 1e4)['crossing']
    a, b = math.log(5e15), math.log(1.2e16)
    assert cross(math.exp(b)) and not cross(math.exp(a))
    for _ in range(40):
        mid = 0.5 * (a + b)
        if cross(math.exp(mid)):
            b = mid
        else:
            a = mid
        if b - a < 1e-6:
            break
    Lcross = math.exp(b); rc = E.limit_point(su, Lcross * (1 + 1e-7), 1e4)
    Lhi = math.exp(brentq(lambda x: math.log(E.limit_point(su, math.exp(x), 1e4)['MWR'] / (1.7 * RG.MR)), math.log(1e16), math.log(3e16), xtol=1e-6))
    L06 = math.exp(brentq(lambda x: math.log(E.limit_point(su, math.exp(x), 1e4)['MWR'] / (0.6 * RG.MR)), math.log(2e15), math.log(Lcross * 0.999), xtol=1e-6))
    Lc = math.sqrt(Lcross * Lhi); rcen = E.limit_point(su, Lc, 1e4)
    wd = their['window']
    print(f'  window: L_cross {Lcross:.5e} (GL-C {wd["L_lo_M1"]:.5e}), M_WR there {rc["MWR"]:.4e} = {rc["MWR"] / RG.MR:.4f} m_R '
          f'(GL-C {wd["MWR_at_L_cross"]:.4e}); L_hi {Lhi:.5e} (GL-C {wd["L_hi"]:.5e}); L_0.6 {L06:.5e} (GL-C {wd["L_lo_ext"]:.5e}); '
          f'width L_hi/L_cross {Lhi / Lcross:.4f}', flush=True)
    print(f'  centre {Lc:.5e}: M_WR {rcen["MWR"]:.5e} (GL-C {wd["MWR_at_L_c"]:.5e}); B {rcen["B"]:.5f}; Lb/M_WR {Lc / rcen["MWR"]:.2f}; '
          f'{time.time() - t0:.0f} s', flush=True)
    out[str(case)] = dict(Lcross=Lcross, Lhi=Lhi, L06=L06, Lc=Lc, MWR_c=rcen['MWR'], MWR_cross=rc['MWR'])
json.dump(out, open(pathlib.Path(__file__).resolve().parent / 'ref_c1_output.json', 'w'), indent=1)
print(f'done in {time.time() - t0:.0f} s')
