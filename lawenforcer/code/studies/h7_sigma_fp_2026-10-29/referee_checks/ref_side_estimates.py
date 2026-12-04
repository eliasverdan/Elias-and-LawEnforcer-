"""ref_side_estimates.py -- REFEREE side estimates for Test FPS (not part of the frozen test; uses the engine):
  S1. The (6,1,1) above m_R is a REAL 6 of SU(4); the run treats it as a complex 6. For a real field the initial state
      is two identical bosons, so every partial wave carries an extra 1/sqrt 2: g^2 F_real >= 1/2  <=>  g^2 F >= 1/sqrt 2.
      E_U at that threshold, at the run's alpha*, for the SU(4)_6 rows.
  S2. The bidoublet at m_R: max over alpha of min(E_U(gamma gamma), E_U(hh(s))) on a coarse alpha grid.
Output: ref_side_estimates_output.txt."""
import sys, math, time, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
TEST = HERE.parent
sys.path.insert(0, str(TEST.parent.parent / 'scripts' / '_deps'))
sys.path.insert(0, str(TEST))
import numpy as np
import fps_engine as E
import fps_run as Rn

OUT = open(HERE / 'ref_side_estimates_output.txt', 'w', encoding='utf-8', newline='\n')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.write(s + '\n')
    OUT.flush()


t0 = time.time()
scan = Rn.Scan()
reps = Rn.reps()
data = json.loads((TEST / 'out' / 'fps_run_run1.json').read_text(encoding='utf-8'))
rows = data['W3']['rows']


def rep(name):
    T, Tf, TR = reps[name]
    chans, _, _ = E.colour_channels(T)
    return {'chans': chans, 'TR': TR}


R6 = rep('SU4_6')
for r in rows:
    if r['rep'] == 'SU4_6':
        e_real = scan.EU('gg', R6, r['g'], r['alpha_star'], thr=0.5 * math.sqrt(2))
        say(f"S1 (6,1,1) m = {r['m_GeV']:.3e}: complex-6 R = {r['R']:.4f}; real-6 estimate (threshold 1/sqrt2) = "
            f"{e_real:.4f}  ({time.time() - t0:.0f} s)")
R2 = rep('SU2')
r = [x for x in rows if x['component'] == '(1,2,2)' and abs(x['m_GeV'] - 4.52e13) < 1e9][0]
g = r['g']
best = (None, 0)
for a in np.round(np.arange(0.95, 1.3001, 0.05), 4):
    egg = scan.EU('gg', R2, g, float(a))
    ehh = scan.EU('hh', R2, g, float(a))
    say(f'S2 bidoublet at m_R, g = {g:.4f}, alpha = {a:+.2f}: E_U(gg) = {egg:.4f}, E_U(hh) = {ehh:.4f}, '
        f'min = {min(egg, ehh):.4f}  ({time.time() - t0:.0f} s)')
    if min(egg, ehh) > best[1]:
        best = (float(a), min(egg, ehh))
say(f'S2 best on this grid: alpha = {best[0]:+.2f}, min(E_U) = {best[1]:.4f}')
say(f'done ({time.time() - t0:.0f} s)')
OUT.close()
