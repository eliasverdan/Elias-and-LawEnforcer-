"""dt4_diag_w12a.py -- T4 diagnostic (recorded, not a protocol control): which scalar is tachyonic at W12a's solution
(every declared heavy mass x 3), where run 1 found (d') false with min m^2 = -9.9e-3 w^2.

Re-solves W12a at its recorded n* with its converged delta held fixed, builds the matching module's tree potential
with heavy masses 3 m_R, and prints the lowest eigenvalues of the tree Hessian at the vacuum with the block weights of
their eigenvectors, and whether the mass-setting iteration had converged.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import dt_common as D
D.startup(__file__, 'T4', imports=['pt_engine.py', 'pl_common.py', 'jl_common.py', 'mp_common.py', 'dt2_quartics.py',
                                   'dt4_match.py'])
import math, json
import numpy as np
import mp_common as M
import dt4_match as DM

E, C, J = M.E, M.C, M.J
say = D.say
MPL = 1.2209e19
MP = json.loads((D.RESULTS / 'mp_run.json').read_text(encoding='utf-8'))
DM.machinery(log=say)
DM.install()
QT = DM.QT
BLOCKS = [('Phi', QT.BLK['Phi']), ('XR', QT.BLK['XR']), ('XL', QT.BLK['XL'])]


def block_weights(v):
    out = {}
    for name, (o, n) in BLOCKS:
        out[name] = float(np.sum(v[o:o + 2 * n] ** 2))
    for name in ('TR', 'TL'):
        o = QT.TRI[name]
        out[name] = float(np.sum(v[o:o + 3] ** 2))
    return {k: round(x, 3) for k, x in out.items() if x > 1e-3}


for job, heavy in (('T4P_W12a', 3.0), ('T4P_central', 1.0)):
    rec = json.loads((D.RESULTS / ('dt4_job_%s.json' % job)).read_text(encoding='utf-8'))
    with J.swap_content(M.CONTENTS['LRT']):
        u0, Mt0 = M.content_guess('LRT', log=lambda *a: None)
        state = dict(u=np.array(u0, float), Mt=MP['central']['Mt'], s=None)
        kw = dict(k_tr=MPL, t4_delta=rec['delta'], t4_cT=0.0)
        s = M.q_at(rec['n'], kw, state, (np.array(u0, float), Mt0))
    pt = s['point']
    say('\n==== %s: n = %.6f, delta = %+.6e -> M_h %.4f, M_t %.4f ====' % (job, rec['n'], rec['delta'], pt['Mh'], pt['Mt']))
    y, c, w = DM.point_couplings(pt['tr'], pt['cfg'])
    mt = DM.Matcher(c, (y[0], y[1], y[2]), (y[3], y[4], y[5]), math.exp(pt['tr'].tm) / w, heavy_over_mR=heavy, model='M1')
    say('  kappa %.5f, m2 %s, M_heavy^2 %.5f, tau0 %.3e' % (mt.kappa, {k: round(v, 6) for k, v in mt.m2.items()},
                                                          mt.Mheavy ** 2, mt.tau0))
    V, g, H = mt.potential(mt.config(0.0, 1.0, mt.tau0))
    say('  gradient at the vacuum: max |g| = %.2e (dV/ds %.2e)' % (float(np.max(np.abs(g))), g[DM.I_S]))
    moved = mt._set_masses(H)
    say('  mass-setting iteration converged (no further move): %s' % (not moved))
    ev, V_ = np.linalg.eigh(H)
    for k in range(18):
        say('   eig %2d: %+.6e  %s' % (k, ev[k], block_weights(V_[:, k])))
    say('  coloured X_R eigenvalue %.6f ; X_L block min %.6f' % (mt._coloured_xr(H), DM.Matcher._block_eigs(mt, H, (QT.BLK['XL'][0], QT.BLK['XL'][0] + 2 * QT.BLK['XL'][1])).min()))
