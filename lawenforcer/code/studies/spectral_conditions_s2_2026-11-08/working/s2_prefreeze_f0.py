"""s2_prefreeze_f0.py -- Test S2, pre-freeze (no decisive quantity: no Majorana orbit enters any condition).

(1) The Dirac block alone (f = 0) on A_PS: conditions (a), (b), (b') on T3A's 121-point grid and on the 24 Y-SM draws
    of s2_scan.py (orbit-independent reference; fact F4 of the protocol).
(2) Bases: the dimension of each orbit's first-order equalizer A_EQ(H) and of its commutant in A_PS (fact F5), and
    the equalizer of the full D_F at f = 0.7 for draw 0 (algebra dimensions only; no condition is evaluated).
Usage: python s2_prefreeze_f0.py > s2_prefreeze_f0_run1_output.txt   (from working/)
"""
import sys
import time
import hashlib
import pathlib

sys.dont_write_bytecode = True
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import s2_lib as L


def say(*a):
    print(*a, flush=True)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def cg(rng):
    return complex(rng.normal(), rng.normal())


def ysm_draw(k):
    rng = np.random.default_rng(20261108 + k)
    return L.ps_yukawas(cg(rng), cg(rng), cg(rng), cg(rng))


T0 = time.time()
say('s2_prefreeze_f0.py started (UTC)', time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()))
say('source_sha256 s2_prefreeze_f0.py =', sha(__file__))
say('source_sha256 s2_lib.py          =', sha(HERE / 's2_lib.py'))
GRID = [-1.0, -0.5, -0.3, -0.0584, 0.0, 0.2, 1 / 3, 0.6, 1.0, 1.2835, 2.0]
rng = np.random.default_rng(55)
say('\n(1) A_PS, f = 0: T3A grid (rows r_u, columns r_d; symbols: A = (a) holds, b = only (b) holds, . = neither)')
cnt = {'a': 0, 'b': 0, 'bp': 0}
for ru in GRID:
    row = ''
    for rd in GRID:
        D = L.D_F(None, 0.0, (1 + ru, 1 - 3 * ru, 0.37 * (1 + rd), 0.37 * (1 - 3 * rd)), 'E')
        h = L.hodge(D, L.piA_PS, L.Jc, L.N1, rng)
        cnt['a'] += h['holds']
        cnt['b'] += h['okb']
        cnt['bp'] += h['okbp']
        row += 'A' if h['holds'] else ('b' if h['okb'] else '.')
    say('   %+7.4f %s' % (ru, row))
say('   grid: (a) holds at %d of 121, (b) at %d, (b\') at %d' % (cnt['a'], cnt['b'], cnt['bp']))
cnt = {'a': 0, 'b': 0, 'bp': 0}
r2s = []
for k in range(24):
    D = L.D_F(None, 0.0, ysm_draw(k), 'E')
    h = L.hodge(D, L.piA_PS, L.Jc, L.N1, rng)
    cnt['a'] += h['holds']
    cnt['b'] += h['okb']
    cnt['bp'] += h['okbp']
    r2s.append(h['r2'])
say('   24 Y-SM draws: (a) holds at %d, (b) at %d, (b\') at %d; r2 in [%.2e, %.2e]' % (cnt['a'], cnt['b'], cnt['bp'],
                                                                                 min(r2s), max(r2s)))
say('\n(2) bases: first-order equalizers of the Majorana blocks (A_EQ) and commutants in A_PS')
R = L.orbit_reps()
for o, H in R.items():
    DM = L.maj_L(H / np.linalg.norm(H))
    eq = L.equalizer(DM)
    cm = L.commutant_in(DM, L.piA_PS)
    Df = L.D_F(H, 0.7, ysm_draw(0), 'E')
    eqf = L.equalizer(Df)
    say('   %-11s dim A_EQ %2d ; commutant of D_M in A_PS %2d ; equalizer of the full D_F (draw 0, f = 0.7) %2d'
        % (o, len(eq), len(cm), len(eqf)))
say('\ndone, %.0f s ; finished (UTC) %s' % (time.time() - T0, time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())))
