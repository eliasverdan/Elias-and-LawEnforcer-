"""Prototype: T_I = 0.050 eV x |u3^T m_I u3| / m3 for BAU-L's strict passes (least-admixed + ladder), from the record
with Test BAU's own code (bau_common, pinned).  Console only."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
import json
import pathlib
SR = pathlib.Path(str(_REPO / "code"))
sys.path.insert(0, str(SR / 'scripts' / '_deps'))
sys.path.insert(0, str(SR / 'scripts'))
import bau_common as B
mp = B.mp
np = B.np

rec = json.loads((SR / 'results' / 'baul_run_run1.json').read_text(encoding='utf-8'))
sr = rec['verdict']['V6-L pooled']['strict_records']
H1 = sorted(sr['H1'], key=lambda q: q['doublet']['sin2'])
H2 = sorted(sr['H2'], key=lambda q: q['doublet']['sin2'])
picks = [('s_min (H1 least)', 'H1', H1[0]), ('L1 (H2 least)', 'H2', H2[0]), ('L2 (H1 second)', 'H1', H1[1]),
         ('L3 (H1 largest)', 'H1', H1[-1])]
CARD_KIND = {'L-II': 'R', 'L-II+': 'R', 'L-II-U': 'R', 'L-II-Y': 'R', 'V-capG': 'R', 'V6-L': 'C', 'V3-L': 'R', 'V4-L': 'R'}
CARD_KW = {'V3-L': dict(free_osc=True), 'V4-L': dict(order='IO')}


def matrices(h, e, dps=40):
    kind = CARD_KIND[e['card']]
    card = B.Card('T0-P(real)' if kind == 'R' else 'T0-P(complex vt)', kind, history=h, **CARD_KW.get(e['card'], {}))
    cls = [c for c in card.classes if c[0] == int(e['cls']) and (kind == 'C' or c[1] == int(e['sgn']))][0]
    p = card.point(e['u'], cls)
    vt = complex(e['sgn'] * e['avt']) if kind == 'R' else complex(e['avt'] * np.exp(1j * e['thvt']))
    with mp.workdps(dps):
        G, ok, vt_used, cs = B.reconstruct_mp(p['mh'][0], p['V'][0], card.D, ('fixed', vt), B.IN['w'], cls[2], dps=dps)
        assert ok
        w = mp.mpf(float(B.IN['w']))
        mD = B.dirac_mp(p['V'][0], card.D)
        MR = G * w
        mI = mD * mp.inverse(MR) * mD.T
        mII = mp.mpc(vt) * G.conjugate()
        mnu = mI + mII
        mh = B.mp_mat(p['mh'][0])
        dev = mp.mnorm(mnu - mh, 1) / mp.mnorm(mh, 1)
        S, UM = B.takagi_mp(MR)
        Mh = [float(s) for s in S]
        Sn, Un = B.takagi_mp(mnu)
        m3 = Sn[2]
        u3 = Un[:, 2]
        aI = (u3.H * mI * u3.conjugate())[0, 0]
        aII = (u3.H * mII * u3.conjugate())[0, 0]
        res = dict(dev=float(dev), M=Mh, M_rec=e['M'], m3=float(m3), aI=complex(aI), aII=complex(aII),
                   TI=0.050 * float(abs(aI) / m3), fII=float(abs(aII) / m3),
                   phase=float(mp.arg(aII / aI)), sum_check=complex((aI + aII) / m3))
        # n-dependence: m_D -> sqrt(n) m_D (the engine's y_nu = sqrt(n) y_t), M_R fixed
        nd = []
        for n in (1.0, 1.26, 1.4, 1.5559, 1.73):
            mnu_n = mI * n + mII
            Sk, Uk = B.takagi_mp(mnu_n)
            uk = Uk[:, 2]
            nd.append((n, 0.050 * float(abs((uk.H * (mI * n) * uk.conjugate())[0, 0]) / Sk[2])))
        res['TI_n'] = nd
    return res


for lab, h, e in picks:
    r = matrices(h, e)
    print('%-18s card %-7s cls %2d sin2 %.10f vt %+.6e : repro mnu %.1e ; M %s vs rec %s' % (
        lab, e['card'], e['cls'], e['doublet']['sin2'], e['sgn'] * e['avt'], r['dev'],
        ['%.6e' % x for x in r['M']], ['%.6e' % x for x in r['M_rec']]))
    print('    m3(m_R) %.6e GeV ; aI %s aII %s ; T_I %.10f eV ; |aII|/m3 %.6f ; phase(aII/aI) %.6f rad ; (aI+aII)/m3 %s'
          % (r['m3'], r['aI'], r['aII'], r['TI'], r['fII'], r['phase'], r['sum_check']))
    print('    T_I(n): %s' % ['n %.4f -> %.6f' % t for t in r['TI_n']])

print('FULL PRECISION')
for lab, h, e in picks:
    r = matrices(h, e, dps=50)
    print(repr(lab), repr(e['doublet']['sin2']), repr(r['TI']), repr(r['fII']), repr(r['phase']))
