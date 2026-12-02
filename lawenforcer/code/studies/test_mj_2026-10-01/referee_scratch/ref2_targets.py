"""Referee scratch, round 2 (Test M-J): the seesaw targets re-derived from Test BAU-L's record.  No fit, no Q solve,
no engine call at all: Test BAU's own Card/point/reconstruct_mp rebuild each pass's light matrix at m_R and its
Majorana matrix G (the record's definition of the pass); everything after that is recomputed here in numpy (double)
and mpmath, independently of K14's formulas:
  - m_I = m_D (wG)^-1 m_D^T, m_II = vt G^*, m_nu = m_I + m_II (checked against the record's light matrix);
  - the basis where m_D is diagonal from numpy's eigh of m_D (Hermitian here), not from Test BAU's V;
  - T_33 = 0.050 x |(m_I)_33|/m3 there; the flavour-basis value; T_u3 = 0.050 x |u3^dag m_I u3^*|/m3;
  - the heavy spectrum (Takagi of wG) and the alternative mapping by the heaviest state, T_M3 = 0.050 x (D_3^2/M_3)/m3
    (the third family's seesaw scale set by the largest Majorana eigenvalue, i.e. by the stand-in's dominant f);
  - the overlap of the third Dirac direction with the heavy eigenstates, and [M^-1]_33 split by heavy state.
Writes nothing (console output tee'd by the referee)."""
import sys
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
SR = HERE.parents[2]
sys.path.insert(0, str(SR / 'scripts' / '_deps'))
sys.path.insert(0, str(SR / 'scripts'))
import numpy as np
import bau_common as BC

mp = BC.mp
rec = json.loads((SR / 'results' / 'baul_run_run1.json').read_text(encoding='utf-8'))
sr = rec['verdict']['V6-L pooled']['strict_records']
h1 = sorted(sr['H1'], key=lambda q: float(q['doublet']['sin2']))
h2 = sorted(sr['H2'], key=lambda q: float(q['doublet']['sin2']))
KIND = {'L-II': 'R', 'L-II+': 'R', 'L-II-U': 'R', 'L-II-Y': 'R', 'V-capG': 'R', 'V3-L': 'R', 'V4-L': 'R', 'V6-L': 'C'}
KW = {'V3-L': dict(free_osc=True), 'V4-L': dict(order='IO')}
DECL = dict(s_min=0.03230876735219541, L1=0.0402665194433571, L2=0.07739194590752838, L3=0.08539817408553094)
TU3_DECL = 0.017714112462151623


def takagi_np(Mx):
    s, U = BC.takagi(np.asarray(Mx, complex))
    return np.asarray(s), np.asarray(U)


def analyse(tag, h, e):
    kind = KIND[e['card']]
    card = BC.Card('T0-P(real)' if kind == 'R' else 'T0-P(complex vt)', kind, history=h, **KW.get(e['card'], {}))
    cls = [c for c in card.classes if c[0] == int(e['cls']) and (kind == 'C' or c[1] == int(e['sgn']))][0]
    p = card.point(e['u'], cls)
    vt = complex(e['sgn'] * e['avt']) if kind == 'R' else complex(e['avt'] * np.exp(1j * e['thvt']))
    with mp.workdps(40):
        G, ok, _, _ = BC.reconstruct_mp(p['mh'][0], p['V'][0], card.D, ('fixed', vt), BC.IN['w'], cls[2], dps=40)
    Gd = np.array([[complex(G[i, j]) for j in range(3)] for i in range(3)])
    w = float(BC.IN['w'])
    V = np.asarray(p['V'][0], complex)
    D = np.asarray(card.D, float)
    mD = V.conj().T @ np.diag(D) @ V                       # T0's Dirac matrix at n = 1 (GeV)
    MR = w * Gd
    mI = mD @ np.linalg.inv(MR) @ mD.T
    mII = vt * Gd.conj()
    mnu = mI + mII
    mh = np.asarray(p['mh'][0], complex)
    repro = np.abs(mnu - mh).max() / np.abs(mh).max()
    sn, Un = takagi_np(mnu)
    m3 = sn[2]
    # the basis where m_D is diagonal, from eigh (m_D Hermitian): columns = eigenvectors, ascending
    herm = np.abs(mD - mD.conj().T).max() / np.abs(mD).max()
    ev, W = np.linalg.eigh(mD)
    Wd = W.conj().T                                         # rows: the left basis vectors; Wd mD Wd^dag = diag(ev)
    diag_err = np.abs(Wd @ mD @ Wd.conj().T - np.diag(ev)).max() / ev.max()
    mI_rot = Wd @ mI @ Wd.T
    t33_rot = 0.050 * abs(mI_rot[2, 2]) / m3
    t33_flav = 0.050 * abs(mI[2, 2]) / m3
    u3 = Un[:, 2]
    aI = u3.conj() @ mI @ u3.conj()
    aII = u3.conj() @ mII @ u3.conj()
    tu3 = 0.050 * abs(aI) / m3
    # heavy spectrum and the heaviest-state mapping
    M, UM = takagi_np(MR)                                   # MR = UM diag(M) UM^T
    D3 = ev[2]
    tM3 = 0.050 * (D3 ** 2 / M[2]) / m3
    # [MR^-1]_33 in the m_D-diagonal basis, split by heavy state: MR^-1 = UM^* diag(1/M) UM^dag
    Minv = UM.conj() @ np.diag(1.0 / M) @ UM.conj().T
    Mi_rot = Wd @ Minv @ Wd.T
    parts = [(Wd @ UM.conj())[2, i] ** 2 / M[i] for i in range(3)]
    eff_M = 1.0 / abs(Mi_rot[2, 2])
    print('%-6s %s %-6s cls %2d sin^2 %.6f vt %+.4e GeV : m_nu repro %.1e ; m_D Hermitian %.1e, diagonal (eigh) %.1e'
          % (tag, h, e['card'], int(e['cls']), float(e['doublet']['sin2']), vt.real if kind == 'R' else abs(vt),
             repro, herm, diag_err))
    print('       m3(m_R) %.4f meV ; |(m_I)_33| rotated %.4f meV (share %.6f) -> T_33 %.12f eV (declared %s, rel %.1e) ;'
          ' flavour %.6f' % (m3 * 1e12, abs(mI_rot[2, 2]) * 1e12, abs(mI_rot[2, 2]) / m3, t33_rot,
                             DECL.get(tag), abs(t33_rot - DECL[tag]) / DECL[tag], abs(mI[2, 2]) / m3))
    print('       T_u3 %.12f eV%s ; |a_II|/m3 %.4f ; arg(a_II/a_I) %+.4f ; |a_I + a_II - m3|/m3 %.1e'
          % (tu3, (' (declared %.12f, rel %.1e)' % (TU3_DECL, abs(tu3 - TU3_DECL) / TU3_DECL)) if tag == 's_min' else '',
             abs(aII) / m3, np.angle(aII / aI), abs(abs(aI + aII) - m3) / m3))
    print('       heavy masses %s GeV (record %s) ; D_3 = %.4f GeV ; D_3^2/M_3 = %.4f meV -> T_M3 = %.6f eV (T_M3/T_33 = %.4f)'
          % (['%.4e' % x for x in M], ['%.4e' % x for x in e['M']], D3, D3 ** 2 / M[2] * 1e12, tM3, tM3 / t33_rot))
    print('       1/|[M^-1]_33| (m_D basis) = %.4e GeV = %.4f M_3 ; contributions to [M^-1]_33 by heavy state (|.| x M_3): %s'
          % (eff_M, eff_M / M[2], ['%.4f' % (abs(x) * M[2]) for x in parts]))
    return dict(tag=tag, T33=t33_rot, TM3=tM3, TU3=tu3, m3=m3, M=M, D3=D3)


out = [analyse('s_min', 'H1', h1[0]), analyse('L1', 'H2', h2[0]), analyse('L2', 'H1', h1[1]), analyse('L3', 'H1', h1[-1])]
s_min = float(h1[0]['doublet']['sin2'])
T33 = out[0]['T33']
for s in (0.05, 0.10):
    print('interpolated target at sin^2 %.2f: 0.050 + (T_33 - 0.050) s/s_min = %.9f eV' % (s, 0.050 + (T33 - 0.050) * s / s_min))
# the stand-in's coupling implied by each mapping: f_engine/f_3 = M_N/M_3 = (D_3^2/T)/(D_3^2/T_M3) = T_M3/T
for o in out:
    print('%-6s at the declared T_33 the one-family M_N is %.3f M_3 (f/f_3 = %.3f, f^4/f_3^4 = %.3f)'
          % (o['tag'], o['TM3'] / o['T33'], o['TM3'] / o['T33'], (o['TM3'] / o['T33']) ** 4))
