"""Referee scratch, round 3 (Test M-J): T_M3 = 0.050 eV x (D_3^2/M_3)/m3 for the least-admixed pass and the ladder's
rungs, re-derived from Test BAU-L's record at 40 digits and compared with msj_common's declared T_M3 and LADDER_TM3.
Test BAU's Card/point/reconstruct_mp rebuild each pass (the record's definition); the heavy spectrum (Takagi of wG),
D_3 (the largest eigenvalue of T0's Hermitian m_D) and m3 (the largest Takagi value of m_nu = m_I + m_II) are computed
here.  No fit, no Q solve, no engine call, no Sigma; nothing is written (console output tee'd by the referee)."""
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
DECL = dict(s_min=0.02576021926957981, L1=0.0258657690466627, L2=0.02590983422264383, L3=0.03639386973072864)
rec = json.loads((SR / 'results' / 'baul_run_run1.json').read_text(encoding='utf-8'))
sr = rec['verdict']['V6-L pooled']['strict_records']
h1 = sorted(sr['H1'], key=lambda q: float(q['doublet']['sin2']))
h2 = sorted(sr['H2'], key=lambda q: float(q['doublet']['sin2']))
for tag, h, e in (('s_min', 'H1', h1[0]), ('L1', 'H2', h2[0]), ('L2', 'H1', h1[1]), ('L3', 'H1', h1[-1])):
    card = BC.Card('T0-P(real)', 'R', history=h)
    cls = [c for c in card.classes if c[0] == int(e['cls']) and c[1] == int(e['sgn'])][0]
    p = card.point(e['u'], cls)
    vt = complex(e['sgn'] * e['avt'])
    with mp.workdps(40):
        G, ok, _, _ = BC.reconstruct_mp(p['mh'][0], p['V'][0], card.D, ('fixed', vt), BC.IN['w'], cls[2], dps=40)
        w = mp.mpf(float(BC.IN['w']))
        mD = BC.dirac_mp(p['V'][0], card.D)
        mI = mD * mp.inverse(G * w) * mD.T
        mnu = mI + mp.mpc(vt) * G.conjugate()
        Sn, _ = BC.takagi_mp(mnu)
        SM, _ = BC.takagi_mp(G * w)
        E, _ = mp.eighe(mD) if hasattr(mp, 'eighe') else mp.eigh(mD)
        D3 = max(mp.re(x) for x in E)
        tm3 = mp.mpf('0.050') * (D3 ** 2 / SM[2]) / Sn[2]
        print('%-6s M_3 %.10e GeV (record %.10e) ; D_3 %.12f GeV ; m3 %.10e GeV ; T_M3 %.17g eV ; declared %.17g ; '
              'rel %.1e' % (tag, float(SM[2]), e['M'][2], float(D3), float(Sn[2]), float(tm3), DECL[tag],
                            abs(float(tm3) - DECL[tag]) / DECL[tag]))
