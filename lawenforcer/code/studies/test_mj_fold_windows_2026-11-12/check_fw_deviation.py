# Check M-J-FW: the main session's cross-check of deviation D1 (F3), with the same tests as check_fw.py parts 1, 2.
# Standard library. Usage: python -I check_fw_deviation.py   -> check_fw_deviation_output.txt
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('check_fw', os.path.join(HERE, 'check_fw.py'))
K = importlib.util.module_from_spec(spec)
spec.loader.exec_module(K)
table = json.load(open(os.path.join(HERE, 't33n_table.json')))['table']
dev = json.load(open(os.path.join(HERE, 'collect_deviation.json')))
out, fails = [], []


def say(s=''):
    out.append(s)
    print(s)


def check(ok, what):
    say('  [%s] %s' % ('ok' if ok else 'FAIL', what))
    if not ok:
        fails.append(what)


def t33n(n):
    for (a, va), (b, vb) in zip(table[:-1], table[1:]):
        if a <= n <= b:
            return va + (vb - va) * (n - a) / (b - a)
    raise ValueError(n)


jobs = {}
for line in open(os.path.join(HERE, 'out_C_deviation.jsonl'), encoding='ascii'):
    d = json.loads(line)
    if d.get('job') == 'trace':
        jobs[d['mode']] = d
say('Deviation D1 (F3): every solved sample')
for mode, j in sorted(jobs.items()):
    g = [s for s in j['samples'] if s.get('ok')]
    bad = []
    for s in g:
        tg = K.T33 if mode == 'T33' else t33n(s['n'])
        phid = K.S2 * 1.0 - 2.0 * s['pi2R'] / s['gR_mR'] ** 2
        if not (abs(s['Mh'] - K.MH0) < 1e-3 and abs(s['target_eV'] / tg - 1) < 1e-9
                and abs(s['m_nu3_phys_eV'] / tg - 1) < 1e-6 and s['fl'] == 'f' and abs(s['kappa_H'] - 1.0) < 1e-12
                and abs(phid - s['phid']) < 1e-9 and s['consistent'] == all(s[k] for k in 'abcd')):
            bad.append(s['n'])
    check(not bad, 'F3 %-4s: %d solved samples; M_h, target, achieved m_nu3, declaration, phi_d formula, flags'
          % (mode, len(g)))
say('Deviation D1 (F3, mode T33) against the referee\'s roots and the run\'s grid fit')
g = sorted([s for s in jobs['T33']['samples'] if s.get('ok') and s.get('valid')], key=lambda s: s['n'])
known = [k for k in K.KNOWN if k[0] == 'F3'] + [('F3', 1.011300, 15.50, 170.459)]
for cell, n, lk, mt in known:
    if not (g[0]['n'] - 1e-9 <= n <= g[-1]['n'] + 1e-9):
        say('  [--] n %.6f: outside the trace (n %.3f-%.3f)' % (n, g[0]['n'], g[-1]['n']))
        continue
    near = sorted(sorted(g, key=lambda s: abs(s['n'] - n))[:4], key=lambda s: s['n'])
    xs, seen = [], []
    for s in near:
        if all(abs(s['n'] - t['n']) > 1e-5 for t in seen):
            seen.append(s)
    seen = seen[:3]
    xs = [s['n'] for s in seen]
    dlk = K.quad(xs, [s['lk'] for s in seen], n) - lk
    dmt = K.quad(xs, [s['Mt'] for s in seen], n) - mt
    check(abs(dlk) < 1e-3 and abs(dmt) < 0.02, 'n %.6f: trace gives log10 k %+.5f and M_t %+.4f GeV from the known '
          'point (%.4f, %.3f)' % (n, dlk, dmt, lk, mt))
r = dev['F3:T33']
win = [s for s in g if abs(s['Mt'] - K.MT0) <= K.HALF and all(s[k] for k in 'abcd')]
check(r['label'] == 'WINDOW' and len(win) == r['n_win']
      and abs(max(s['lk'] for s in win) - min(s['lk'] for s in win) - r['width_inner']) < 1e-12,
      'mode T33: WINDOW, %d points inside, inside width %.4f decades (recomputed)' % (len(win), r['width_inner']))
check(dev['F3:T33n']['label'] == 'UNDECIDED', 'mode T33n: UNDECIDED (the trace ends below the M_t window)')
say('ALL CHECKS PASS' if not fails else 'CHECKS FAILED: %d' % len(fails))
with open(os.path.join(HERE, 'check_fw_deviation_output.txt'), 'w', encoding='ascii', newline='\n') as fh:
    fh.write('\n'.join(out) + '\n')
sys.exit(1 if fails else 0)
