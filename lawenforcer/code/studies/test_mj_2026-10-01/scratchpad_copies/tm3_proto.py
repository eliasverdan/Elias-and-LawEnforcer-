"""Console only (the BAU-L record with Test BAU's own code; no fit): the heaviest-RH-neutrino reading
T_M3 = 0.050 eV x (D_3^2/M_3)/m3 for the least-admixed pass and the ladder (D_3 the engine's one-family Dirac mass,
M_3 the heaviest Majorana eigenvalue of wG, m3 the largest light mass of m_nu = m_I + m_II at m_R)."""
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
        mD = BC.dirac_mp(p['V'][0], card.D)
        mI = mD * mp.inverse(G * w) * mD.T
        mII = mp.mpc(vt) * G.conjugate()
        Sn, _ = BC.takagi_mp(mI + mII)
        Sm, _ = BC.takagi_mp(G * w)
        m3, M3 = Sn[2], Sm[2]
        D3 = mp.mpf(float(card.D[2]))
        tm3 = 0.050 * float(D3 ** 2 / M3 / m3)
        Vm = BC.unitary_mp(p['V'][0])
        t33 = 0.050 * float(abs((Vm * mI * Vm.T)[2, 2]) / m3)
        print('%-5s M = (%s) GeV ; D_3^2/M_3 = %.3f meV ; m3 = %.3f meV ; T_M3 = %r eV ; T_33 = %.10f eV ; T_M3/T_33 %.4f'
              % (lab, ', '.join('%.4e' % float(x) for x in Sm), float(D3 ** 2 / M3) * 1e12, float(m3) * 1e12, tm3, t33,
                 tm3 / t33))
