"""Debug A3 (development; not cited): the reduction's deviations per component, absolute and scaled."""
import sys, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import e3f_deps
import numpy as np
import e3f_common as C
BD = C.SCRATCH / 'A3_basis'
B = {k: np.load(BD / f'{k}.npy') for k in ('A0', 'Bp', 'V', 'C0')}
for n in ('A(1)', 'A(0.5)', 'T2(0)', 'A(0.1)'):
    fd = C.family_data(n); r, c = fd['rho_M'], fd['c']
    P = np.load(C.tdir(n) / 'P_H.npy')
    Pp = r*r*B['A0'] + c*c*B['Bp'] + B['V'] + r*B['C0']
    d = np.abs(Pp - P)
    print(f'{n}: P max abs dev {d.max():.2e}, max|P| {np.abs(P).max():.2e}, rel {d.max()/np.abs(P).max():.2e}, Frobenius rel {np.linalg.norm(Pp-P)/np.linalg.norm(P):.2e}')
    del P, Pp, d
