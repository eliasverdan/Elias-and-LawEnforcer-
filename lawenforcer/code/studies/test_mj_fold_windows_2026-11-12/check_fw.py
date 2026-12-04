# Check M-J-FW: the main session's cross-check of the traces (written while the lanes ran, before any result was
# read; not part of the frozen files). Standard library. It recomputes no solution.
#  1. every solved sample: M_h on target, the mode's seesaw target, the cell's declaration, the phi_d mass^2 formula;
#  2. the traces against points computed independently by Test M-J's referee and by the run itself (mode T33);
#  3. the windows of the collector, recomputed here by separate code.
# Usage: python -I check_fw.py out_A.jsonl out_B.jsonl   -> check_fw_output.txt
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MT0, HALF, MH0 = 172.57, 0.58, 125.20
T33 = 0.03230876735219541
S2 = 0.13169759452656368
DECL = {'F1': (0.128, 'f'), 'F2': (1.0 / 3.0, 'f'), 'F3': (1.0, 'f'), 'F4': (3.0, 'f'), 'F5': (7.9, 'f'),
        'F6': (15.8, 'f'), 'Z5': (7.9, 'zero'), 'Z6': (15.8, 'zero')}
# (cell, n, log10 k_tr, M_t): roots of the referee (referee_run2/analyse_output.txt) and two grid fits of the run
KNOWN = [('F3', 0.752821, 15.375, 172.5110), ('F3', 0.922985, 15.375, 170.7303), ('F3', 0.970112, 15.4375, 170.5692),
         ('F4', 0.900734, 15.625, 172.4568), ('F4', 0.997085, 15.625, 171.3596), ('F4', 0.818968, 15.6875, 173.6968),
         ('F4', 1.095174, 15.6875, 170.5408), ('F5', 1.071358, 16.085, 173.0737), ('F5', 1.169637, 16.085, 171.8317),
         ('F5', 1.035663, 16.095, 173.5664), ('F5', 1.208142, 16.095, 171.3864), ('F5', 0.976232, 16.125, 174.4427),
         ('F5', 1.276011, 16.125, 170.6521), ('F6', 1.326634, 16.57, 172.2513), ('F6', 1.180340, 16.57, 174.2374),
         ('F6', 1.365684, 16.58, 171.7586), ('Z5', 1.147885, 16.21, 172.7876), ('Z5', 0.953677, 16.21, 175.1740),
         ('Z5', 1.205053, 16.25, 172.2574), ('Z5', 0.899764, 16.25, 176.0094), ('Z5', 1.236626, 16.28, 171.9983),
         ('Z6', 1.394912, 16.875, 172.7223), ('Z6', 1.478515, 17.00, 172.0605), ('F1', 0.830100, 15.25, 170.979),
         ('F2', 0.843600, 15.25, 170.838)]
lines, fails = [], []


def say(s=''):
    lines.append(s)
    print(s)


def check(ok, what):
    say('  [%s] %s' % ('ok' if ok else 'FAIL', what))
    if not ok:
        fails.append(what)


def quad(xs, ys, x):
    (x1, x2, x3), (y1, y2, y3) = xs, ys
    return (y1 * (x - x2) * (x - x3) / ((x1 - x2) * (x1 - x3)) + y2 * (x - x1) * (x - x3) / ((x2 - x1) * (x2 - x3))
            + y3 * (x - x1) * (x - x2) / ((x3 - x1) * (x3 - x2)))


def main():
    table = json.load(open(os.path.join(HERE, 't33n_table.json')))['table']

    def t33n(n):
        for (a, va), (b, vb) in zip(table[:-1], table[1:]):
            if a <= n <= b:
                return va + (vb - va) * (n - a) / (b - a)
        raise ValueError(n)
    jobs = {}
    for name in sys.argv[1:]:
        for line in open(os.path.join(HERE, name), encoding='ascii'):
            d = json.loads(line)
            if d.get('job') == 'trace':
                jobs[(d['cell'], d['mode'])] = d
    coll = json.load(open(os.path.join(HERE, 'collect.json')))['results']
    say('1. Every solved sample')
    for (cell, mode), j in sorted(jobs.items()):
        g = [s for s in j['samples'] if s.get('ok')]
        if not g:
            say('  %s %s: no solved sample' % (cell, mode))
            continue
        kap, fl = DECL[cell]
        bad = []
        for s in g:
            tg = T33 if mode == 'T33' else t33n(s['n'])
            phid = S2 * kap - 2.0 * s['pi2R'] / s['gR_mR'] ** 2
            okk = (abs(s['Mh'] - MH0) < 1e-3 and abs(s['target_eV'] / tg - 1) < 1e-9
                   and abs(s['m_nu3_phys_eV'] / tg - 1) < 1e-6 and s['fl'] == fl and abs(s['kappa_H'] - kap) < 1e-12
                   and abs(s['s2'] - S2) < 1e-15 and abs(phid - s['phid']) < 1e-9
                   and s['consistent'] == all(s[k] for k in 'abcd'))
            if not okk:
                bad.append(s['n'])
        dec = j['declaration']
        check(not bad and dec['fl'] == fl and abs(dec['kappa_H'] - kap) < 1e-12 and abs(dec['target'] - T33) < 1e-15,
              '%s %-4s: %d solved samples; M_h, target, achieved m_nu3, declaration, phi_d formula, flags%s'
              % (cell, mode, len(g), '' if not bad else ' -- bad at n = %s' % bad))
    say()
    say('2. The T33 traces against independently computed points (local quadratic interpolation in n)')
    for cell, n, lk, mt in KNOWN:
        j = jobs.get((cell, 'T33'))
        g = sorted([s for s in (j['samples'] if j else []) if s.get('ok') and s.get('valid')], key=lambda s: s['n'])
        if len(g) < 3 or not (g[0]['n'] - 1e-9 <= n <= g[-1]['n'] + 1e-9):
            say('  [--] %s n %.6f: outside the trace (n %s)' % (cell, n, ('%.3f-%.3f' % (g[0]['n'], g[-1]['n']))
                                                               if g else 'none'))
            continue
        near = sorted(sorted(g, key=lambda s: abs(s['n'] - n))[:3], key=lambda s: s['n'])
        xs = [s['n'] for s in near]
        if len(set(round(x, 9) for x in xs)) < 3:
            say('  [--] %s n %.6f: fewer than three distinct neighbours' % (cell, n))
            continue
        dlk = quad(xs, [s['lk'] for s in near], n) - lk
        dmt = quad(xs, [s['Mt'] for s in near], n) - mt
        check(abs(dlk) < 1e-3 and abs(dmt) < 0.02, '%s n %.6f: trace gives log10 k %+.5f and M_t %+.4f GeV from the '
              'known point (%.4f, %.4f)' % (cell, n, dlk, dmt, lk, mt))
    say()
    say('3. The collector\'s windows, recomputed')
    for (cell, mode), j in sorted(jobs.items()):
        g = sorted([s for s in j['samples'] if s.get('ok') and s.get('valid')], key=lambda s: s['n'])
        win = [s for s in g if abs(s['Mt'] - MT0) <= HALF and all(s[k] for k in 'abcd')]
        r = coll[cell + ':' + mode]
        if win:
            w = max(s['lk'] for s in win) - min(s['lk'] for s in win)
            check(r['label'] == 'WINDOW' and abs(w - r['width_inner']) < 1e-12 and r['n_win'] == len(win),
                  '%s %-4s: WINDOW, %d points inside, inside width %.4f decades' % (cell, mode, len(win), w))
        else:
            check(r['label'] in ('NO WINDOW', 'UNDECIDED'), '%s %-4s: %s (no consistent sample inside)'
                  % (cell, mode, r['label']))
    say()
    say('ALL CHECKS PASS' if not fails else 'CHECKS FAILED: %d' % len(fails))
    with open(os.path.join(HERE, 'check_fw_output.txt'), 'w', encoding='ascii', newline='\n') as fh:
        fh.write('\n'.join(lines) + '\n')
    sys.exit(1 if fails else 0)


if __name__ == '__main__':
    main()
