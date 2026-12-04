"""Debug Q1h (development; not cited): r6's V_NLL rebuilt verbatim on the E3F P-H tensor, against e3f NLLPot."""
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
u10, u6 = ref['u10'], ref['u6']
M = u10*EC.MODEL.P10[:72, :72] + u6*EC.MODEL.P6[:72, :72]
r = cp['r_w']
w2, mu02 = cp['w']**2, cp['mu2']
P64 = C.P64


def V_r6(q, m0):
    qq = np.kron(q, q)
    Lq = LH @ qq
    L2 = Lq.reshape(72, 72)
    Mq = M @ q
    out = {}
    out['tree'] = 0.5*m0*float(q @ Mq) + float(qq @ Lq)/24
    Hs = m0*M + L2/2
    x, U = np.linalg.eigh(Hs)
    ax = np.abs(x)
    msk = ax > 1e-300
    lg = np.zeros_like(x)
    lg[msk] = np.log(ax[msk]/w2)
    out['hloop'] = float(np.sum(np.where(msk, x*x*(lg - 1.5), 0.0)))/P64
    for k_, (v_, g_) in zip(('vec', 'ferm', 'phi', 'wall'), (EC.vec_part(q, w2), EC.ferm_part(q, w2), EC.phi_part(q, w2, 0.0),
                                                         EC.wall_part(q, mu02))):
        out[k_] = v_
    return out


qd = r*EC.QD5
Q = float(np.kron(qd, qd) @ (LH @ np.kron(qd, qd)))/24/r**4
print('Q_LL (mine) =', Q, ' r6 Q_LL =', ref['Q_LL'], ' m_LL', -2*Q*r*r/u10, 'r6', ref['m_LL'])
pot = C.NLLPot(LH, [u10, u6, 0.0], np.load(d / 'portal.npy'), C.G_COUP, C.G_COUP, [C.YM1, 0, 0], [C.YM1, 0, 0], w2, mu02)
m0 = ref['m0sq']
a = V_r6(qd, m0)
V, g, Vp, gp = pot.V_and_grad(qd, m0, parts=True)
for k_ in a:
    print(f'{k_:6s} r6-style {a[k_]:+.10e}  e3f {Vp[k_]:+.10e}  diff {a[k_] - Vp[k_]:+.2e}')
print('total r6-style', sum(a.values()), ' e3f', V, ' r6 JSON V_D5', ref['V_D5'])
print('r_w e2e', r, ' r_w e3f', cp['w']/C.family_data('P-H')['yhat_max'])
