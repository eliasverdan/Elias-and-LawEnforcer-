"""ref_compare_engine.py -- REFEREE: the engine's values at the spot points of ref_check_D.py (this script imports the
engine; ref_check_D.py does not), plus a procedural check of implementation note I1 (the alpha scan).
Output: ref_compare_engine_output.txt."""
import sys, math, time, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
TEST = HERE.parent
sys.path.insert(0, str(TEST.parent.parent / 'scripts' / '_deps'))
sys.path.insert(0, str(TEST))
import numpy as np
import fps_engine as E
import fps_run as Rn

OUT = open(HERE / 'ref_compare_engine_output.txt', 'w', encoding='utf-8', newline='\n')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.write(s + '\n')
    OUT.flush()


t0 = time.time()
scan = Rn.Scan()
reps = Rn.reps()
CH = {}
for name in ('U1', 'SU2', 'SU3', 'SU4_6'):
    T, Tf, TR = reps[name]
    chans, _, _ = E.colour_channels(T)
    CH[name] = {'chans': chans, 'TR': TR}

say('A. engine values at the referee spot points (g = 1; F = max over J <= 12, helicities, colour)')
for rs in (3.0, 4.0, 5.0, 10.0):
    for al in (0.0, 1.0, 1.42):
        pw = scan.pw_gg(rs)
        fu = float(Rn.Scan.Fval_gg(pw, CH['U1']['chans'], [al])[0])
        fs = float(Rn.Scan.Fval_gg(pw, CH['SU2']['chans'], [al])[0])
        fh = float(Rn.Scan.Fval_hh(scan.pw_hh(rs), 1.0, [al])[0])
        say(f'A sqrt s/m = {rs:5.1f} alpha = {al:4.2f}: engine F_U(1) = {fu:.6e}; F_SU(2) = {fs:.6e}; '
            f'F_hh(TR=1) = {fh:.6e}')
say(f'   ({time.time() - t0:.0f} s)')

# ---------------------------------------------------------------------------------------------- B. the alpha scan
say('B. procedural check of I1: E_U(alpha) on a fine energy grid (linear interpolation of log F), all 601 alphas')
data = json.loads((TEST / 'out' / 'fps_run_run1.json').read_text(encoding='utf-8'))
rows = data['W3']['rows']
cases = []
for r in rows:
    if (r['component'] == '(1,2,2)' and abs(r['m_GeV'] - 4.52e13) < 1e9) or \
            (r['component'] == '(6,1,1)' and abs(r['m_GeV'] - 1e3) < 1):
        cases.append((r['component'], r['m_GeV'], r['rep'], r['g'], r['alpha_star'], r['R']))
grid = np.arange(3.6, 5.6001, 0.002)
alphas = np.round(np.arange(-3, 3.0001, 0.01), 10)
say(f'   fine grid: {len(grid)} energies in [{grid[0]:.3f}, {grid[-1]:.3f}]')
PW = [scan.pw_gg(float(x)) for x in grid]
say(f'   grid done ({time.time() - t0:.0f} s)')
for comp, m, name, g, a_star, R_star in cases:
    chans = CH[name]['chans']
    Fg = np.array([Rn.Scan.Fval_gg(pw, chans, alphas) for pw in PW])          # (n_E, n_alpha)
    target = 0.5 / g ** 2
    EU = np.full(len(alphas), np.nan)
    for j in range(len(alphas)):
        hit = np.nonzero(Fg[:, j] >= target)[0]
        if len(hit) == 0:
            EU[j] = np.inf
            continue
        i = hit[0]
        if i == 0:
            EU[j] = -1.0                                                      # below the grid: E_U < 3.6
            continue
        y0, y1 = math.log(Fg[i - 1, j]), math.log(Fg[i, j])
        EU[j] = grid[i - 1] + (math.log(target) - y0) * (grid[i] - grid[i - 1]) / (y1 - y0)
    jb = int(np.nanargmax(EU))
    # finer alpha around the best
    af = np.linspace(alphas[jb] - 0.02, alphas[jb] + 0.02, 401)
    Ff = np.array([Rn.Scan.Fval_gg(pw, chans, af) for pw in PW])
    EUf = []
    for j in range(len(af)):
        hit = np.nonzero(Ff[:, j] >= target)[0]
        i = hit[0]
        y0, y1 = math.log(Ff[i - 1, j]), math.log(Ff[i, j])
        EUf.append(grid[i - 1] + (math.log(target) - y0) * (grid[i] - grid[i - 1]) / (y1 - y0))
    EUf = np.array(EUf)
    k = int(np.argmax(EUf))
    say(f'B {comp} m = {m:.3e} ({name}, g = {g:.6f}): run 1 alpha* = {a_star:+.4f}, R = {R_star:.5f} | '
        f'referee: argmax over the 601-point grid alpha = {alphas[jb]:+.2f} (E_U {EU[jb]:.5f}); refined '
        f'alpha = {af[k]:+.4f}, E_U = {EUf[k]:.5f}; E_U at the run-1 alpha* (interp.) = '
        f'{float(np.interp(a_star, af, EUf)):.5f}; number of alphas with E_U > 10: {int(np.sum(EU > 10))}')
    # where else is E_U large? a coarse profile
    prof = ', '.join(f'{a:+.1f}:{(EU[np.argmin(np.abs(alphas - a))]):.3f}' for a in (-3, -2, -1, 0, 0.5, 1, 1.5, 2, 3))
    say(f'   profile E_U(alpha) (-1 = below 3.6): {prof}')
say(f'done ({time.time() - t0:.0f} s)')
OUT.close()
