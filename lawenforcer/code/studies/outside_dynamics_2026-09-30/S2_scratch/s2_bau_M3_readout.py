"""s2_bau_M3_readout.py -- read-only extraction (30 Sep 2026, Test S scoping): the heaviest right-handed neutrino mass M_3
at the passing points of Test BAU run 1 and Test BAU-S run 1, from their committed/uncommitted JSON records.

The per-point 'strict' flag is not stored, so this uses a SUPERSET filter: R_lo >= R_thr = 0.980392, HIERARCHICAL,
Delta < 10 (not TUNED). The frozen strict counts are printed alongside; the true strict sets are subsets of these.
No Test S quantity is computed here.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import json, pathlib
R = pathlib.Path(str(_REPO / "code/results"))
out = []


def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)


def superset(ex):
    return [e for e in ex if e['R_lo'] >= 0.980392 and e.get('hierarchical') and e.get('Delta', 99) < 10]


d = json.loads((R / 'bau_run_run1.json').read_text(encoding='utf-8'))
for key in ('T0-P(real)|H1', 'T0-P(real)|H2'):
    card = d['cards'][key]
    st = superset(card['exact'])
    M3 = sorted(max(e['M']) for e in st)
    say('Test BAU run 1 %-15s frozen strict %2d | superset %2d | M_3 in [%.3g, %.3g] GeV' % (
        key, card['summary']['n_passing_strict'], len(st), M3[0], M3[-1]))

d = json.loads((R / 'bau_sign_run_run1.json').read_text(encoding='utf-8'))
allM3 = []
for key, j in d['jobs'].items():
    if not (key.startswith('S|') or key.startswith('S-profile')):
        continue
    allM3 += [max(e['M']) for e in superset(j.get('exact', []))]
allM3.sort()
say('Test BAU-S run 1 (cards S and S-profile, P_F rule): superset n = %d, M_3 in [%.3g, %.3g] GeV, fraction below 1e14 = %.2f'
    % (len(allM3), allM3[0], allM3[-1], sum(1 for m in allM3 if m < 1e14) / len(allM3)))
say('cap (DIP B3 primary, f_max w) = 1.8765e14 GeV')
(pathlib.Path(__file__).with_name('s2_bau_M3_readout_output.txt')).write_text('\n'.join(out) + '\n', encoding='utf-8')
