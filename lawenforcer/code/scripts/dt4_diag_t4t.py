"""dt4_diag_t4t.py -- T4 diagnostic (recorded, not a protocol control): which heavy scalar is tachyonic in T4.T (the
triplet-generated vacuum M3, c_T at the window threshold and midpoint), where run 2 found (d') false.

Re-solves each T4.T job at its recorded n* with its converged delta held fixed, builds the matching module's M3 tree
potential (m_T = 8|m_X|), and prints the lowest eigenvalues of the tree Hessian at the tree vacuum with the block weights
of their eigenvectors, the triplet vev tau0, and the radiative triplet quartics.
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


for job in ('T4T_thr', 'T4T_mid'):
    p = D.RESULTS / ('dt4_job_%s.json' % job)
    if not p.exists():
        say('%s: no record' % job)
        continue
    rec = json.loads(p.read_text(encoding='utf-8'))
    if 'n' not in rec:
        say('%s: no fit in the record' % job)
        continue
    cT = rec['setup']['cT']
    with J.swap_content(M.CONTENTS['LRT']):
        u0, Mt0 = M.content_guess('LRT', log=lambda *a: None)
        state = dict(u=np.array(u0, float), Mt=MP['central']['Mt'], s=None)
        kw = dict(k_tr=MPL, t4_delta=rec['delta'], t4_cT=cT)
        s = M.q_at(rec['n'], kw, state, (np.array(u0, float), Mt0))
    pt = s['point']
    say('\n==== %s: c_T = %.6f, n = %.6f, delta = %+.6e -> M_h %.4f, M_t %.4f ====' % (job, cT, rec['n'], rec['delta'],
                                                                                  pt['Mh'], pt['Mt']))
    y, c, w = DM.point_couplings(pt['tr'], pt['cfg'])
    say('  radiative quartics at mu_m: lambda_T %+.5f, kappa_T %+.5f, lambda_TT %+.2e, alpha %+.5f, beta %+.5f'
        % (c[DM.IDX['TR']], c[DM.IDX['kRR']], c[DM.IDX['TT']], c[DM.IDX['tR']], c[DM.IDX['qR']]))
    mt = DM.Matcher(c, (y[0], y[1], y[2]), (y[3], y[4], y[5]), math.exp(pt['tr'].tm) / w, cT=cT, model='M3')
    say('  mu_T %.4f, m2 %s, tau0 %.5f' % (mt.muT, {k: round(v, 5) for k, v in mt.m2.items()}, mt.tau0))
    H = mt.tree_vacuum_H
    ev, V_ = np.linalg.eigh(H)
    for k in range(16):
        say('   tree-vacuum eig %2d: %+.6e  %s' % (k, ev[k], block_weights(V_[:, k])))
    pos, emin = mt.heavy_scalars_positive()
    say('  heavy scalars positive (run-2 check, before the one-loop re-tuning): %s, min %.3e' % (pos, emin))
