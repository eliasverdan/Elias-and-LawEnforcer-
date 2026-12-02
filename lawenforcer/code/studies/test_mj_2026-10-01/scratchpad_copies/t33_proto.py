"""Console only (a reproduction from the BAU-L record with Test BAU's own code; no fit): the target T_33 = 0.050 eV x
|(m_I)_33|/m3, with (m_I)_33 in the basis where T0's Dirac matrix is diagonal (m_D = V^dag diag(D) V, so the basis
change is m -> V m V^T and (V m_I V^T)_33 = D_3^2 [V (wG)^-1 V^T]_33), at n = 1; for the least-admixed pass and the
ladder's rungs; with T_33(n) (m_D -> sqrt(n) m_D, M_R fixed) and the u3 projection (Vu3's target) for comparison."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import json
import os
import sys

HERE = str(_REPO / "code/scripts")
os.chdir(HERE)
sys.path.insert(0, os.path.join(HERE, '_deps'))
sys.path.insert(0, HERE)
import bau_common as BC  # noqa: E402
import numpy as np  # noqa: E402

rec = json.loads(open(os.path.join(HERE, '..', 'results', 'baul_run_run1.json'), encoding='utf-8').read())
sr = rec['verdict']['V6-L pooled']['strict_records']
h1 = sorted(sr['H1'], key=lambda q: float(q['doublet']['sin2']))
h2 = sorted(sr['H2'], key=lambda q: float(q['doublet']['sin2']))
KIND = {'L-II': 'R', 'L-II+': 'R', 'L-II-U': 'R', 'L-II-Y': 'R', 'V-capG': 'R', 'V3-L': 'R', 'V4-L': 'R', 'V6-L': 'C'}
KW = {'V3-L': dict(free_osc=True), 'V4-L': dict(order='IO')}
mp = BC.mp
for lab, h, e in [('s_min', 'H1', h1[0]), ('L1', 'H2', h2[0]), ('L2', 'H1', h1[1]), ('L3', 'H1', h1[-1])]:
    kind = KIND[e['card']]
    card = BC.Card('T0-P(real)' if kind == 'R' else 'T0-P(complex vt)', kind, history=h, **KW.get(e['card'], {}))
    cls = [c for c in card.classes if c[0] == int(e['cls']) and (kind == 'C' or c[1] == int(e['sgn']))][0]
    p = card.point(e['u'], cls)
    vt = complex(e['sgn'] * e['avt']) if kind == 'R' else complex(e['avt'] * np.exp(1j * e['thvt']))
    with mp.workdps(40):
        G, ok, _, _ = BC.reconstruct_mp(p['mh'][0], p['V'][0], card.D, ('fixed', vt), BC.IN['w'], cls[2], dps=40)
        w = mp.mpf(float(BC.IN['w']))
        Vm = BC.unitary_mp(p['V'][0])
        mD = BC.dirac_mp(p['V'][0], card.D)
        Winv = mp.inverse(G * w)
        mI = mD * Winv * mD.T
        mII = mp.mpc(vt) * G.conjugate()
        mnu = mI + mII
        Sn, Un = BC.takagi_mp(mnu)
        m3 = Sn[2]
        mIp = Vm * mI * Vm.T                              # the basis where m_D is diagonal
        D3 = mp.mpf(float(card.D[2]))
        alt = D3 ** 2 * (Vm * Winv * Vm.T)[2, 2]          # D_3^2 [V (wG)^-1 V^T]_33
        diagcheck = mp.mnorm(Vm * mD * Vm.T - mp.diag([mp.mpf(float(d)) for d in card.D]), 1)
        u3 = Un[:, 2]
        aI = (u3.H * mI * u3.conjugate())[0, 0]
        t33 = 0.050 * float(abs(mIp[2, 2]) / m3)
        print('REPR', lab, repr(t33))
        print('%-5s %s %-7s cls %2d sin^2 %.10f : T_33 = %.15f eV (|(m_I)_33|/m3 %.6f ; formula check %.1e ; m_D diag check %.1e)'
              % (lab, h, e['card'], int(e['cls']), float(e['doublet']['sin2']), t33, float(abs(mIp[2, 2]) / m3),
                 float(abs(mIp[2, 2] - alt) / abs(alt)), float(diagcheck)))
        print('       flavour-basis |m_I33|/m3 %.6f ; u3 projection |a_I|/m3 %.6f (T_u3 %.12f eV) ; |u3.e3|^2 %.4f ; '
              '|u3 . (V^T e3)|^2 %.4f' % (float(abs(mI[2, 2]) / m3), float(abs(aI) / m3), 0.050 * float(abs(aI) / m3),
                                          float(abs(u3[2]) ** 2), float(abs((Vm * u3)[2]) ** 2)))
        tn = []
        for n in (1.26, 1.40, 1.5559, 1.73):
            Sk, _ = BC.takagi_mp(mI * n + mII)
            tn.append('%.4f: %.6f' % (n, 0.050 * float(abs(mIp[2, 2]) * n / Sk[2])))
        print('       T_33(n): %s' % tn)
