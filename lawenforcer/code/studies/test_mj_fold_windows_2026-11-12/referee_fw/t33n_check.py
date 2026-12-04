# Referee of Check M-J-FW: T_33(n) by my own arithmetic (numpy, double precision, singular values instead of the
# mpmath Takagi of t33n.py), the adequacy of the table's linear interpolation, and what the formula assumes: the
# light spectrum of n m_I + m_II against the pass's own (n = 1), and the alternative reading "M_N fixed" (n T_33).
# The pass's matrices (G, m_D, V, vt) are taken from Test BAU's pinned code exactly as K14 and t33n.py take them;
# that reconstruction is NOT independent. Everything after it is.
# usage: python t33n_check.py   -> t33n_check_output.txt
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.dirname(HERE)
SR = os.path.normpath(os.path.join(FW, '..', '..'))
SCR = os.path.join(SR, 'scripts')
for _k in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[_k] = '1'
sys.dont_write_bytecode = True
sys.path.insert(0, SCR)
os.chdir(SCR)

import msj_common as MJ
import numpy as np
import bau_common as BC

lines = []


def say(s=''):
    lines.append(s)
    print(s, flush=True)


rec = json.load(open(os.path.join(SR, 'results', 'baul_run_run1.json'), encoding='utf-8'))
sr = rec['verdict']['V6-L pooled']['strict_records']
h1s = sorted(sr['H1'], key=lambda q: float(q['doublet']['sin2']))
e = h1s[0]
say('pass: H1, card %s, class %s, sgn %s, sin^2 %.12f ; MJ.S_MIN %.12f ; number of H1 strict records %d'
    % (e['card'], e['cls'], e.get('sgn'), float(e['doublet']['sin2']), MJ.S_MIN, len(h1s)))
KIND = {'L-II': 'R', 'L-II+': 'R', 'L-II-U': 'R', 'L-II-Y': 'R', 'V-capG': 'R', 'V3-L': 'R', 'V4-L': 'R', 'V6-L': 'C'}
KW = {'V3-L': dict(free_osc=True), 'V4-L': dict(order='IO')}
kind = KIND[e['card']]
card = BC.Card('T0-P(real)' if kind == 'R' else 'T0-P(complex vt)', kind, history='H1', **KW.get(e['card'], {}))
cls = [c for c in card.classes if c[0] == int(e['cls']) and (kind == 'C' or c[1] == int(e['sgn']))][0]
p = card.point(e['u'], cls)
vt = complex(e['sgn'] * e['avt']) if kind == 'R' else complex(e['avt'] * np.exp(1j * e['thvt']))
mp = BC.mp
with mp.workdps(40):
    G, ok, _, _ = BC.reconstruct_mp(p['mh'][0], p['V'][0], card.D, ('fixed', vt), BC.IN['w'], cls[2], dps=40)
    mD_mp = BC.dirac_mp(p['V'][0], card.D)
    V_mp = BC.unitary_mp(p['V'][0])


def tonp(m):
    return np.array([[complex(m[i, j]) for j in range(m.cols)] for i in range(m.rows)], dtype=complex)


Gn, mD, V = tonp(G), tonp(mD_mp), tonp(V_mp)
w = float(BC.IN['w'])
D = np.array([float(d) for d in card.D])
say('reconstruction ok %s ; w = %.6e GeV ; D (GeV) = %s ; vt = %s' % (bool(ok), w, ['%.5e' % d for d in D], vt))
MR = Gn * w
mI = mD @ np.linalg.inv(MR) @ mD.T
mII = vt * np.conj(Gn)
say('checks: |V V^dag - 1| %.1e ; |V m_D V^dag - diag(D)| / |D| %.1e ; m_I symmetric to %.1e ; m_II symmetric to %.1e'
    % (np.abs(V @ V.conj().T - np.eye(3)).max(), np.abs(V @ mD @ V.conj().T - np.diag(D)).max() / D.max(),
       np.abs(mI - mI.T).max() / np.abs(mI).max(), np.abs(mII - mII.T).max() / np.abs(mII).max()))
mI33 = (V @ mI @ V.T)[2, 2]
say('|(m_I)_33| = %.6e GeV ; D_3^2 [V (wG)^-1 V^T]_33 = %.6e GeV'
    % (abs(mI33), abs(D[2] ** 2 * (V @ np.linalg.inv(MR) @ V.T)[2, 2])))
MRs = np.linalg.svd(MR, compute_uv=False)[::-1]
say('heavy masses (GeV): %s ; 1/|[M^-1]_33| in the m_D basis / M_3 = %.4f'
    % (['%.4e' % x for x in MRs], 1.0 / abs((V @ np.linalg.inv(MR) @ V.T)[2, 2]) / MRs[2]))


def spec(n):
    return np.linalg.svd(n * mI + mII, compute_uv=False)[::-1]          # ascending: m1, m2, m3


def t33(n):
    return 0.050 * n * abs(mI33) / spec(n)[2]


s1 = spec(1.0)
say('n = 1: light masses at m_R (meV) %s ; m3 = %.4e GeV ; T_33(1) = %.15f eV ; declared %.15f ; rel. diff %.1e'
    % (['%.4f' % (x * 1e12) for x in s1], s1[2], t33(1.0), MJ.T_33, abs(t33(1.0) / MJ.T_33 - 1)))
tab = json.load(open(os.path.join(FW, 't33n_table.json')))
tn = [a for a, _ in tab['table']]
tv = [b for _, b in tab['table']]
worst = max(abs(t33(a) / b - 1) for a, b in zip(tn, tv))
say('the frozen table (%d nodes, n %.3f-%.3f): largest relative difference from my values %.2e' % (len(tn), tn[0], tn[-1], worst))
mid = [(0.5 * (a + b), 0.5 * (x + y)) for a, b, x, y in zip(tn[:-1], tn[1:], tv[:-1], tv[1:])]
werr = max(abs(v / t33(m) - 1) for m, v in mid)
say('linear interpolation at the %d midpoints: largest relative error %.2e (%.1e eV)'
    % (len(mid), werr, max(abs(v - t33(m)) for m, v in mid)))
for n, v in ((1.26, 0.037389), (1.40, 0.039582), (1.5559, 0.041634), (1.73, 0.043505)):
    say('  K14 recorded T_33(%.4f) = %.6f ; mine %.6f' % (n, v, t33(n)))
say('')
say('What the formula assumes. T_33(n) = 0.050 eV x n |(m_I)_33| / m3(n): the share is computed with M_R and m_II fixed')
say('and then normalised to a heaviest light mass of 0.050 eV. With M_R and m_II held fixed the light spectrum is not the')
say('pass\'s: columns m3(n)/m3(1), the ratio dm21^2/dm31^2 against its n = 1 value, and the two targets:')
say('  T_33(n) (the check\'s) and n T_33 (the engine\'s M_N kept at the pass\'s (3,3) seesaw scale, 0.050/m3(1) fixed).')
r1 = (s1[1] ** 2 - s1[0] ** 2) / (s1[2] ** 2 - s1[0] ** 2)
say('  n      m1,m2,m3 at m_R (meV)          m3(n)/m3(1)  (dm21^2/dm31^2)(n)/(n=1)  T_33(n) eV   n T_33 eV   ratio')
for n in (0.60, 0.664, 0.70, 0.76, 0.80, 0.877, 0.90, 1.00, 1.10, 1.125, 1.19, 1.279, 1.30, 1.40, 1.457, 1.51, 1.592,
          1.70, 1.763):
    s = spec(n)
    r = (s[1] ** 2 - s[0] ** 2) / (s[2] ** 2 - s[0] ** 2)
    say('  %.3f  %8.4f %8.4f %8.4f     %.4f       %.4f                  %.6f     %.6f    %.4f'
        % (n, s[0] * 1e12, s[1] * 1e12, s[2] * 1e12, s[2] / s1[2], r / r1, t33(n), n * MJ.T_33, t33(n) / (n * MJ.T_33)))
say('')
say('T_33(n) across each T33n window of the check (edge to edge in n):')
for cell, a, b in (('F4', 0.66426, 0.87682), ('F5', 1.12458, 1.27882), ('F6', 1.45668, 1.59166), ('Z5', 1.20659, 1.39759),
                   ('Z6', 1.58416, 1.76311)):
    say('  %s: n %.4f-%.4f ; T_33(n) %.5f-%.5f eV (%+.1f %% across the window; %+.1f %% and %+.1f %% against T_33) ; '
        'm3(n)/m3(1) %.3f-%.3f' % (cell, a, b, t33(a), t33(b), 100 * (t33(b) / t33(a) - 1), 100 * (t33(a) / MJ.T_33 - 1),
                                  100 * (t33(b) / MJ.T_33 - 1), spec(a)[2] / s1[2], spec(b)[2] / s1[2]))
with open(os.path.join(HERE, 't33n_check_output.txt'), 'w', encoding='ascii', newline='\n') as fh:
    fh.write('\n'.join(lines) + '\n')
