# Referee of Check M-J-FW: the numbers of R1-R7 recomputed from the tracing records by my own code (standard
# library; it imports nothing of the check and recomputes no solution).
# usage: python -I numbers_check.py -> numbers_check_output.txt
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.dirname(HERE)
E_HI, E_LO = 172.57 + 0.58, 172.57 - 0.58
SQ = math.sqrt(4 * math.pi)
lines = []


def say(s=''):
    lines.append(s)
    print(s)


jobs = {}
for name, tag in (('out_A.jsonl', ''), ('out_B.jsonl', ''), ('out_C_deviation.jsonl', 'D1')):
    for line in open(os.path.join(FW, name), encoding='ascii'):
        d = json.loads(line)
        if d.get('job') == 'trace':
            jobs[(d['cell'], d['mode'], tag)] = d
tab = json.load(open(os.path.join(FW, 't33n_table.json')))['table']


def interp(n):
    for (a, x), (b, y) in zip(tab[:-1], tab[1:]):
        if a <= n <= b:
            return x + (y - x) * (n - a) / (b - a)
    raise ValueError


def par_min(p):
    (x1, y1), (x2, y2), (x3, y3) = p
    d = (x1 - x2) * (x1 - x3) * (x2 - x3)
    a = (x3 * (y2 - y1) + x2 * (y1 - y3) + x1 * (y3 - y2)) / d
    b = (x3 * x3 * (y1 - y2) + x2 * x2 * (y3 - y1) + x1 * x1 * (y2 - y3)) / d
    c = (x2 * x3 * (x2 - x3) * y1 + x3 * x1 * (x3 - x1) * y2 + x1 * x2 * (x1 - x2) * y3) / d
    return -b / (2 * a), c - b * b / (4 * a), a


for key in sorted(jobs, key=lambda k: (k[2], k[1], k[0])):
    d = jobs[key]
    cell, mode, tag = key
    sam = d['samples']
    g = sorted([s for s in sam if s.get('ok') and s.get('valid')], key=lambda s: s['n'])
    say('')
    say('=== %s %s %s: samples %d, solved+valid %d, failed %d, invalid %d'
        % (cell, mode, tag, len(sam), len(g), sum(1 for s in sam if not s.get('ok')),
           sum(1 for s in sam if s.get('ok') and not s.get('valid'))))
    if not g:
        continue
    # every solved sample: M_h, the target, the flags
    bad = []
    for s in g:
        tg = 0.03230876735219541 if mode == 'T33' else interp(s['n'])
        if abs(s['Mh'] - 125.20) > 1e-3 or abs(s['target_eV'] / tg - 1) > 1e-12 or abs(s['m_nu3_phys_eV'] / tg - 1) > 1e-6 \
                or s['consistent'] != (s['a'] and s['b'] and s['c'] and s['d']) or (s['lam_s'] > 0) != s['d']:
            bad.append(s['n'])
    say('  M_h within 1e-3, target = the mode\'s at the sample\'s n (my interpolation), m_nu3 = target, flags: %s'
        % ('all ok' if not bad else 'MISMATCH at n = %s' % bad))
    mono_t = all(b['Mt'] < a['Mt'] for a, b in zip(g[:-1], g[1:]))
    mono_k = all(b['lk'] > a['lk'] for a, b in zip(g[:-1], g[1:]))
    say('  n %.4f-%.4f ; M_t %.4f-%.4f ; M_t falls monotonically with n: %s ; k_tr rises monotonically with n: %s'
        % (g[0]['n'], g[-1]['n'], min(s['Mt'] for s in g), max(s['Mt'] for s in g), mono_t, mono_k))
    say('  dM_t/dn over the trace %.2f GeV per unit n ; d log10 k/dn end to end %.3f ; lam_s %.5f to %.5f ; max M_t at n %.4f'
        % ((g[-1]['Mt'] - g[0]['Mt']) / (g[-1]['n'] - g[0]['n']), (g[-1]['lk'] - g[0]['lk']) / (g[-1]['n'] - g[0]['n']),
           min(s['lam_s'] for s in g), max(s['lam_s'] for s in g), max(g, key=lambda s: s['Mt'])['n']))
    i = min(range(len(g)), key=lambda j: g[j]['lk'])
    fold = None
    if 0 < i < len(g) - 1:
        fold = par_min([(g[i - 1]['n'], g[i - 1]['lk']), (g[i]['n'], g[i]['lk']), (g[i + 1]['n'], g[i + 1]['lk'])])
        say('  lowest k: %.5f at n %.5f (M_t %.4f, interior) ; parabola minimum %.5f at n %.5f'
            % (g[i]['lk'], g[i]['n'], g[i]['Mt'], fold[1], fold[0]))
    else:
        say('  lowest k: %.5f at n %.5f (M_t %.4f, an end of the trace)' % (g[i]['lk'], g[i]['n'], g[i]['Mt']))
    win = [s for s in g if abs(s['Mt'] - 172.57) <= 0.58 and s['consistent']]
    ins = [s for s in g if abs(s['Mt'] - 172.57) <= 0.58]
    if not win:
        above = [s for s in g if s['Mt'] > E_HI]
        below = [s for s in g if s['Mt'] < E_LO]
        say('  no consistent sample inside ; inside %d ; above the window %d, below %d -> %s'
            % (len(ins), len(above), len(below), 'NO WINDOW' if above and below else 'UNDECIDED'))
        continue
    idx = [j for j, s in enumerate(g) if s in win]
    lks = [s['lk'] for s in win]
    ext = list(win) + ([g[idx[0] - 1]] if idx[0] > 0 else []) + ([g[idx[-1] + 1]] if idx[-1] < len(g) - 1 else [])
    elk = [s['lk'] for s in ext]
    outer = [min(elk), max(elk)]
    if fold and (i - 1 in idx or i in idx or i + 1 in idx) and fold[2] > 0:
        outer[0] = min(outer[0], fold[1])
    say('  WINDOW: %d consistent inside ; inside width %.4f (%.5f-%.5f) ; outer bound %.4f (%.5f-%.5f) ; sliver by the '
        'frozen rule (outer < 0.01): %s' % (len(win), max(lks) - min(lks), min(lks), max(lks), outer[1] - outer[0],
                                             outer[0], outer[1], (outer[1] - outer[0]) < 0.01))
    # the two samples nearest the M_t edges (the "edge samples") and the edge-to-edge range in k
    ehi = min(g, key=lambda s: abs(s['Mt'] - E_HI))
    elo = min(g, key=lambda s: abs(s['Mt'] - E_LO))
    span = [s for s in g if min(ehi['n'], elo['n']) <= s['n'] <= max(ehi['n'], elo['n'])]
    klo, khi = min(s['lk'] for s in span), max(s['lk'] for s in span)
    if fold and min(ehi['n'], elo['n']) < fold[0] < max(ehi['n'], elo['n']):
        klo = min(klo, fold[1])
    say('  edge samples: n %.5f (M_t %.4f, %+.4f from 173.15, role %s, lk %.5f) and n %.5f (M_t %.4f, %+.4f from 171.99, '
        'role %s, lk %.5f)' % (ehi['n'], ehi['Mt'], ehi['Mt'] - E_HI, ehi['role'], ehi['lk'], elo['n'], elo['Mt'],
                               elo['Mt'] - E_LO, elo['role'], elo['lk']))
    say('  edge to edge: log10 k %.4f-%.4f, width %.4f decades = %.1f %% in k_tr ; n %.3f-%.3f ; target %.5f-%.5f eV'
        % (klo, khi, khi - klo, 100 * (10 ** (khi - klo) - 1), min(ehi['n'], elo['n']), max(ehi['n'], elo['n']),
           min(ehi['target_eV'], elo['target_eV']), max(ehi['target_eV'], elo['target_eV'])))
    say('  over the consistent inside samples: lam_s %+.5f to %+.5f ; phid %+.4f to %+.4f ; f/sqrt(4pi) %.3f-%.3f ; c_light '
        'true at %d of %d ; target %.5f-%.5f ; n %.4f-%.4f'
        % (min(s['lam_s'] for s in win), max(s['lam_s'] for s in win), min(s['phid'] for s in win),
           max(s['phid'] for s in win), min(s['f_ktr'] for s in win) / SQ, max(s['f_ktr'] for s in win) / SQ,
           sum(1 for s in win if s['c_light']), len(win), min(s['target_eV'] for s in win),
           max(s['target_eV'] for s in win), win[0]['n'], win[-1]['n']))
    say('  over the span between the edge samples: lam_s %+.5f to %+.5f ; phid %+.4f to %+.4f ; f/sqrt(4pi) %.3f-%.3f ; '
        'dM_t/dn %.2f ; dlog10k/dn %.3f'
        % (min(s['lam_s'] for s in span), max(s['lam_s'] for s in span), min(s['phid'] for s in span),
           max(s['phid'] for s in span), min(s['f_ktr'] for s in span) / SQ, max(s['f_ktr'] for s in span) / SQ,
           (elo['Mt'] - ehi['Mt']) / (elo['n'] - ehi['n']), (elo['lk'] - ehi['lk']) / (elo['n'] - ehi['n'])))
    say('  nearest neighbours beyond the window: %s' % ', '.join(
        'n %.4f M_t %.4f cons %s' % (s['n'], s['Mt'], s['consistent']) for s in ext if s not in win))
with open(os.path.join(HERE, 'numbers_check_output.txt'), 'w', encoding='ascii', newline='\n') as fh:
    fh.write('\n'.join(lines) + '\n')
