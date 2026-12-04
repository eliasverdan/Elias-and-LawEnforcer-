# Check M-J-FW (fold windows of Test M-J), 12 November 2026.
# T_33(n): the seesaw target of Test M-J's map as a function of the fit's n, by the definition the frozen protocol
# records under caveat C-T0 (sec. 0.4): T0's Dirac matrix scaled by sqrt(n), M_R fixed,
#     T_33(n) = 0.050 eV x n |(m_I)_33| / m3(n),   m3(n) = the largest Takagi value of n m_I + m_II.
# The construction is copied from control K14 (scripts/msj_controls.py, type_shares) for the least-admixed pass
# (s_min, history H1). It imports the pinned modules only; it writes t33n_table.json and t33n_output.txt here.
# Usage: python t33n.py   (thread limits are set by bau_common at import)
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..'))
SCR = os.path.join(SR, 'scripts')
sys.dont_write_bytecode = True
sys.path.insert(0, SCR)
os.chdir(SCR)

import msj_common as MJ                           # frozen; puts scripts/_deps on sys.path
import numpy as np
import bau_common as BC                           # pinned

lines = []


def say(s=''):
    lines.append(s)
    print(s, flush=True)


rec = json.load(open(os.path.join(SR, 'results', 'baul_run_run1.json'), encoding='utf-8'))
sr = rec['verdict']['V6-L pooled']['strict_records']
h1s = sorted(sr['H1'], key=lambda q: float(q['doublet']['sin2']))
e = h1s[0]
KIND = {'L-II': 'R', 'L-II+': 'R', 'L-II-U': 'R', 'L-II-Y': 'R', 'V-capG': 'R', 'V3-L': 'R', 'V4-L': 'R', 'V6-L': 'C'}
KW = {'V3-L': dict(free_osc=True), 'V4-L': dict(order='IO')}
say('pass: history H1, card %s, class %s, sin^2 %.10f (s_min %.10f)'
    % (e['card'], e['cls'], float(e['doublet']['sin2']), MJ.S_MIN))
if abs(float(e['doublet']['sin2']) - MJ.S_MIN) > 1e-12:
    sys.exit('the least-admixed pass is not s_min')

mp = BC.mp
kind = KIND[e['card']]
card = BC.Card('T0-P(real)' if kind == 'R' else 'T0-P(complex vt)', kind, history='H1', **KW.get(e['card'], {}))
cls = [c for c in card.classes if c[0] == int(e['cls']) and (kind == 'C' or c[1] == int(e['sgn']))][0]
p = card.point(e['u'], cls)
vt = complex(e['sgn'] * e['avt']) if kind == 'R' else complex(e['avt'] * np.exp(1j * e['thvt']))
NS = [round(0.40 + 0.005 * i, 3) for i in range(321)]          # 0.40 ... 2.00
CHECK = {1.26: 0.037389, 1.40: 0.039582, 1.5559: 0.041634, 1.73: 0.043505}    # the controls log of run 2 (K14)
table = []
with mp.workdps(40):
    G, ok, _, _ = BC.reconstruct_mp(p['mh'][0], p['V'][0], card.D, ('fixed', vt), BC.IN['w'], cls[2], dps=40)
    w = mp.mpf(float(BC.IN['w']))
    mD = BC.dirac_mp(p['V'][0], card.D)
    Winv = mp.inverse(G * w)
    mI = mD * Winv * mD.T
    Vm = BC.unitary_mp(p['V'][0])
    mI33 = (Vm * mI * Vm.T)[2, 2]
    mII = mp.mpc(vt) * G.conjugate()

    def t33(n):
        Sk, _ = BC.takagi_mp(mI * n + mII)
        return 0.050 * float(abs(mI33) * n / Sk[2])

    t1 = t33(1.0)
    say('reconstruction ok: %s ; T_33(1) = %.17g eV ; declared %.17g ; relative difference %.1e'
        % (bool(ok), t1, MJ.T_33, abs(t1 / MJ.T_33 - 1)))
    good = bool(ok) and abs(t1 / MJ.T_33 - 1) < 1e-12
    for n, v in CHECK.items():
        tv = t33(n)
        say('  T_33(%.4f) = %.6f eV ; K14 recorded %.6f' % (n, tv, v))
        good = good and abs(tv - v) < 6e-7
    for n in NS:
        table.append([n, t33(n)])
say('table: %d values, n = %.3f to %.3f ; T_33 from %.6f to %.6f eV'
    % (len(table), table[0][0], table[-1][0], table[0][1], table[-1][1]))
for n in (0.60, 0.70, 0.75, 0.80, 0.90, 1.00, 1.10, 1.20, 1.30, 1.40, 1.50, 1.60):
    v = [t for t in table if abs(t[0] - n) < 1e-9][0][1]
    say('  n %.2f : %.6f eV (%+.1f %% against T_33)' % (n, v, 100 * (v / MJ.T_33 - 1)))
mono = all(b[1] > a[1] for a, b in zip(table[:-1], table[1:]))
say('monotonic increasing over the table: %s' % mono)
say('CHECKS %s' % ('PASS' if good else 'FAIL'))
if good:
    with open(os.path.join(HERE, 't33n_table.json'), 'w', encoding='ascii', newline='\n') as fh:
        json.dump(dict(definition='T_33(n) = 0.050 eV x n |(m_I)_33| / m3(n), m3(n) the largest Takagi value of '
                                  'n m_I + m_II; the least-admixed pass (s_min, H1); K14 construction',
                       T_33_declared=MJ.T_33, table=table), fh)
        fh.write('\n')
with open(os.path.join(HERE, 't33n_output.txt'), 'w', encoding='ascii', newline='\n') as fh:
    fh.write('\n'.join(lines) + '\n')
sys.exit(0 if good else 1)
