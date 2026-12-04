"""g_meh_filters.py -- post hoc, no kill condition (15 Oct 2026).

What the scoping's Haar quench (MEH) selects when its Chern-Simons filter is replaced by the filters that the kill test
of KILL_TEST.txt actually produced (g_checks.json), on G = SU(4) x SU(2)_L x SU(2)_R and on the faithful G_PS:
  CS      integral CS in every factor (the scoping's filter; reproduces its 0.949 / 0.956 within Monte Carlo error)
  FULL    no fractional induced term from the factors' own double-trace CS terms
  NA      no fractional non-abelian theta from those terms
  PSYM    the sector is mapped to itself by parity (the most a parity rule could ask of a sector)
  none    no filter
For each: relaxation to the nearest class inside the filter, and (for comparison) nearest class overall, then
conditioned on the filter. The MEH machinery (Haar sampling, torus distances, lifts) is imported read-only from the
scoping's h22_post_referee_meh_gps.py; nothing there is modified.
Output: g_meh_filters_output.txt beside this file.  Usage: python g_meh_filters.py
"""
import os
import sys
import io
import json

sys.dont_write_bytecode = True      # leave the scoping's folder untouched (no __pycache__ there)
HERE = os.path.dirname(os.path.abspath(__file__))
SCOPING = os.path.normpath(os.path.join(HERE, '..', '..', 'door_h22_sector_selection_2026-10', 'working'))
sys.path.insert(0, SCOPING)
import h22_post_referee_meh_gps as MEH      # noqa: E402  (imports numpy from SR/scripts/_deps via the scoping's modules)
import numpy as np                          # noqa: E402

OUT = io.StringIO()


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')


def classify_set(a4, aL, aR, allowed, faithful):
    """Nearest class among an arbitrary set of sectors (names 'X-y-z'; B covers B and B^-1)."""
    names4 = list(MEH.REP4.keys())
    names2 = list(MEH.REP2.keys())
    lifts = [(a4, aL, aR)]
    if faithful:
        lifts.append((a4 + np.pi, aL + np.pi, aR + np.pi))
    best_tot = None
    best_lab = None
    for (b4, bL, bR) in lifts:
        d4 = MEH.dist2_classes(b4, MEH.REP4, MEH.PERM4)
        dL = MEH.dist2_classes(bL, MEH.REP2, MEH.PERM2)
        dR = MEH.dist2_classes(bR, MEH.REP2, MEH.PERM2)
        for lab in allowed:
            x, y, z = lab.split('-')
            cols4 = [names4.index(x)] + ([names4.index('Binv')] if x == 'B' else [])
            tot = d4[:, cols4].min(1) + dL[:, names2.index(y)] + dR[:, names2.index(z)]
            if best_tot is None:
                best_tot = tot.copy()
                best_lab = np.full(tot.shape, lab, dtype=object)
            else:
                better = tot < best_tot
                best_tot = np.where(better, tot, best_tot)
                best_lab = np.where(better, lab, best_lab)
    u, n = np.unique(best_lab.astype(str), return_counts=True)
    return dict(zip(u, n / len(best_lab)))


def main():
    with open(os.path.join(HERE, 'g_checks.json'), encoding='utf-8') as fh:
        G = json.load(fh)
    all16 = ['%s-%s-%s' % (x, y, z) for x in 'ABCD' for y in ('I', 'w') for z in ('I', 'w')]
    filters = {'CS': G['filt_cs'], 'FULL': G['filt_full'], 'NA': G['filt_na'], 'PSYM': G['psym'], 'none': all16}
    say('g_meh_filters.py (post hoc; no kill condition). Filters from g_checks.json:')
    for k, v in filters.items():
        say('  %-5s %s' % (k, v))
    say('')
    rng = np.random.default_rng(20261015)
    N = 400_000
    a4 = MEH.haar_su(4, N, rng)
    aL = MEH.haar_su(2, N, rng)
    aR = MEH.haar_su(2, N, rng)
    for faithful in (False, True):
        grp = 'G_PS' if faithful else 'G'
        say('=' * 100)
        say('%s (trace metric, equal couplings; Monte Carlo N = %d; standard error at most %.4f)'
            % (grp, N, np.sqrt(0.25 / N)))
        say('=' * 100)
        Pall = classify_set(a4, aL, aR, all16, faithful)
        for k, allowed in filters.items():
            P = classify_set(a4, aL, aR, allowed, faithful)
            ranked = sorted(P.items(), key=lambda kv: -kv[1])
            bii = P.get('B-I-I', 0.0)
            rank = [x for x, _ in ranked].index('B-I-I') + 1 if 'B-I-I' in P else None
            cond = {x: Pall.get(x, 0.0) for x in allowed}
            tot = sum(cond.values())
            cbii = cond.get('B-I-I', 0.0) / tot if tot > 0 else float('nan')
            ctop = max(cond.items(), key=lambda kv: kv[1])
            say('  %-5s nearest-in-filter: top %s ; P(B-I-I) = %.4f (rank %s of %d)'
                % (k, ', '.join('%s %.3f' % kv for kv in ranked[:3]), bii, rank, len(allowed)))
            say('        nearest-then-filter: top %s %.3f ; P(B-I-I | filter) = %.4f'
                % (ctop[0], ctop[1] / tot if tot > 0 else float('nan'), cbii))
        say('')
    with open(os.path.join(HERE, 'g_meh_filters_output.txt'), 'w', newline='\n', encoding='utf-8') as fh:
        fh.write(OUT.getvalue())


if __name__ == '__main__':
    main()
