"""Console only (a reproduction from the BAU-L record with Test BAU's own code; no fit): why T_I = 0.0177 eV lies below
the referee's 0.026-0.034 eV.  For the least-admixed pass: the projections a_X = u3^dag m_X u3^* (T_I's definition),
the flavour (3,3) elements of m_I, m_II and m_nu, the overlap of u3 with e_3, and the type-I share with the phase of
a_II removed (|a_I| if the two shares were aligned)."""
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
KIND = {'L-II': 'R', 'L-II+': 'R', 'L-II-U': 'R', 'L-II-Y': 'R', 'V-capG': 'R', 'V3-L': 'R', 'V4-L': 'R', 'V6-L': 'C'}
KW = {'V3-L': dict(free_osc=True), 'V4-L': dict(order='IO')}
mp = BC.mp
for lab, h, e in [('s_min (H1 least)', 'H1', h1[0])]:
    kind = KIND[e['card']]
    card = BC.Card('T0-P(real)' if kind == 'R' else 'T0-P(complex vt)', kind, history=h, **KW.get(e['card'], {}))
    cls = [c for c in card.classes if c[0] == int(e['cls']) and (kind == 'C' or c[1] == int(e['sgn']))][0]
    p = card.point(e['u'], cls)
    vt = complex(e['sgn'] * e['avt']) if kind == 'R' else complex(e['avt'] * np.exp(1j * e['thvt']))
    with mp.workdps(40):
        G, ok, _, _ = BC.reconstruct_mp(p['mh'][0], p['V'][0], card.D, ('fixed', vt), BC.IN['w'], cls[2], dps=40)
        w = mp.mpf(float(BC.IN['w']))
        mD = BC.dirac_mp(p['V'][0], card.D)
        mI = mD * mp.inverse(G * w) * mD.T
        mII = mp.mpc(vt) * G.conjugate()
        mnu = mI + mII
        Sn, Un = BC.takagi_mp(mnu)
        u3 = Un[:, 2]
        m3 = Sn[2]
        aI = (u3.H * mI * u3.conjugate())[0, 0]
        aII = (u3.H * mII * u3.conjugate())[0, 0]
        print(lab, e['card'], 'cls', e['cls'], 'sin2 %.6f' % float(e['doublet']['sin2']))
        print('  m3(m_R) = %.6e GeV ; |a_I|/m3 = %.6f (T_I = %.9f eV) ; |a_II|/m3 = %.6f ; arg(a_II/a_I) = %+.4f rad'
              % (float(m3), float(abs(aI) / m3), 0.050 * float(abs(aI) / m3), float(abs(aII) / m3),
                 float(mp.arg(aII / aI))))
        print('  |a_I| + |a_II| = %.4f m3 ; aligned reading 1 - |a_II|/m3 = %.4f' % (float((abs(aI) + abs(aII)) / m3),
                                                                                    float(1 - abs(aII) / m3)))
        print('  flavour (3,3): |m_I33|/m3 = %.4f, |m_II33|/m3 = %.4f, |m_nu33|/m3 = %.4f ; |u3.e3|^2 = %.4f'
              % (float(abs(mI[2, 2]) / m3), float(abs(mII[2, 2]) / m3), float(abs(mnu[2, 2]) / m3),
                 float(abs(u3[2]) ** 2)))
        print('  |m_I|_2 (largest singular value of m_I)/m3 = %.4f ; of m_II: %.4f'
              % (float(BC.takagi_mp(mI)[0][2] / m3), float(BC.takagi_mp(mII)[0][2] / m3)))
        for n in (1.0, 1.26, 1.40, 1.5559, 1.73):
            Sk, Uk = BC.takagi_mp(mI * n + mII)
            uk = Uk[:, 2]
            print('  n = %.4f : m3 = %.4e GeV, type-I share |a_I(n)|/m3(n) = %.4f -> T_I(n) = %.6f eV'
                  % (n, float(Sk[2]), float(abs((uk.H * (mI * n) * uk.conjugate())[0, 0]) / Sk[2]),
                     0.050 * float(abs((uk.H * (mI * n) * uk.conjugate())[0, 0]) / Sk[2])))
