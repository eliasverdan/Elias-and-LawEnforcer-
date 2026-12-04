"""Debug Q1h (development; not cited): the ray force against the full-arena force on the D5 ray, piece by piece."""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import numpy as np
import e3f_common as C
import e2e_common as EC

REF = HERE.parents[2] / 'vacuum_e2e_2026-10' / 'working' / 'referee_checks'
r6 = json.loads((REF / 'r6_nll_multistart_run1.json').read_text(encoding='utf-8'))
kap = 1.07
d = C.tdir('P-H')
cp = C.cfg('R')
t = cp['t']
LH = (np.load(d / 'spec_H.npy') + kap*np.load(d / 'X_H.npy')
      + t*(np.load(d / 'P_H.npy') + kap*np.load(d / 'Q_H.npy') + kap*kap*np.load(d / 'R_H.npy'))/C.P16)
ref = r6[str(kap)]
pot = C.NLLPot(LH, [ref['u10'], ref['u6'], 0.0], np.load(d / 'portal.npy'), C.G_COUP, C.G_COUP, [C.YM1, 0, 0],
               [C.YM1, 0, 0], cp['w']**2, cp['mu2'])
r = cp['r_w']
ray = C.Ray(pot, EC.named_points()['D5'])
for m0 in (ref['m0sq'], 1.1177618935e-03, 0.0, -1e-3):
    V, g, Vp, gp = pot.V_and_grad(r*EC.QD5, m0, parts=True)
    full = {k: float(gp[k] @ EC.QD5) for k in gp}
    # ray pieces
    p = pot
    tr = 2*m0*ray.A2*r + 4*ray.Q*r**3
    hl = ray._hloop(m0, r, 1)[1]
    ve = ray._simple(0.0, ray.v, r, p.mu2, C.VE)[1]
    fe = ray._simple(0.0, ray.f, r, p.mu2, C.FE)[1]
    ph = ray._simple(p.mphi(m0), ray.mu, r, p.mu2, C.SC)[1]
    print(f'm0 {m0:+.6e}: full total {sum(full.values()):+.6e}; ray total {ray.derivs(m0, r, 1)[1]:+.6e}')
    for k, v in (('tree', tr), ('hloop', hl), ('vec', ve), ('ferm', fe), ('phi', ph)):
        print(f'    {k:6s} full {full[k]:+.10e} ray {v:+.10e} diff {full[k] - v:+.2e}')
print('ray.v', ray.v)
print('ray.f', ray.f)
print('ray.mu', ray.mu)
