"""Referee r5c: T1's GW radius on the D5 ray under the scale variation, across the band (saved T1 tensors).
For kappa in a list and dt in {-1/2, 0, +1/2}: the analytic radius (referee's own spectrum, r_indep) with the one-step
tensor and the loops at t_D5 + dt, against the grid end 0.98/yM; at kappa = 1.04 and 1.07 also the code's radial_gw at
dt = -1/2 as a cross-check of the analytic radius.
Usage: python r5c_t1_scale_scan.py
"""
import os
import sys
import json
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '4')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
import gw_deps  # noqa: E402,F401
import numpy as np  # noqa: E402
import gw_common as GC  # noqa: E402
import e2e_common as EC  # noqa: E402
import r_indep as I  # noqa: E402

P16 = 16*np.pi**2
M = GC.load_T1()
q5 = EC.QD5
END = 0.98/EC.YM


def Rv(q, L):
    qq = np.kron(q, q)
    return float(qq @ (L @ qq))/24/float(q @ q)**2


r0 = {n: Rv(q5, M[n]) for n in ('LS', 'LX', 'P', 'Q', 'R')}


def Lof(kap, t):
    L = np.array(M['LS'])
    L += kap*np.asarray(M['LX'])
    for n_, c_ in (('P', 1.0), ('Q', kap), ('R', kap*kap)):
        L += (t*c_/P16)*np.asarray(M[n_])
    return L


out = {}
for kap in (1.0331, 1.04, 1.05, 1.06, 1.07, 1.08, 1.09, 1.095):
    t = -(r0['LS'] + kap*r0['LX'])/((r0['P'] + kap*r0['Q'] + kap*kap*r0['R'])/P16)
    row = {}
    for dt in (-0.5, 0.0, 0.5):
        L = Lof(kap, t + dt)
        Q, Bc, Dc, _ = I.ray_coeffs(q5, L, I.G_C, I.G_C, I.YM0, None)
        rho, _ = I.gw_radius(Q, Bc, Dc, np.exp(t + dt))
        row[dt] = (rho, Q, Bc)
        if dt == -0.5 and kap in (1.04, 1.07):
            rg = GC.radial_gw(GC.PotT1(L, t + dt), float(np.exp(t + dt)))
            row['code_radial_dt-0.5'] = (rg['rho'], rg['grid_index'], rg['GW'])
        del L
    out[str(kap)] = {str(k): v for k, v in row.items()}
    print(f'kappa {kap}: t_D5 {t:+.4f}; analytic rho* (dt -1/2, 0, +1/2) = {row[-0.5][0]:.4f}, {row[0.0][0]:.4f}, '
          f'{row[0.5][0]:.4f} (grid end {END:.4f}); Q at dt -1/2 {row[-0.5][1]:+.4f}, B {row[-0.5][2]:.4f} / {row[0.0][2]:.4f} '
          f'/ {row[0.5][2]:.4f}' + (f"; code radial_gw at dt -1/2: rho {row['code_radial_dt-0.5'][0]:.4f}, grid index "
                                       f"{row['code_radial_dt-0.5'][1]}, GW {row['code_radial_dt-0.5'][2]}" if 'code_radial_dt-0.5' in row else ''),
          flush=True)
(HERE/'r5c_t1_scale_scan_run1.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
print('done')
