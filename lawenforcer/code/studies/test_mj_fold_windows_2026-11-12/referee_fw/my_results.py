# Referee of Check M-J-FW: tables from my own engine records (outA-outE.jsonl of this folder) and the check's.
# Standard library, plus the check's frozen collect.py loaded as a module (its analyse() only; nothing is written by it).
# usage: python -I my_results.py -> my_results_output.txt
import importlib.util
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.dirname(HERE)
E_HI, E_LO, MT0 = 173.15, 171.99, 172.57
lines = []


def say(s=''):
    lines.append(s)
    print(s)


def load(name):
    p = os.path.join(HERE, name)
    if not os.path.exists(p):
        return []
    return [json.loads(x) for x in open(p, encoding='ascii')]


spec = importlib.util.spec_from_file_location('collect_frozen', os.path.join(FW, 'collect.py'))
COL = importlib.util.module_from_spec(spec)
spec.loader.exec_module(COL)

check = {}
for name, tag in (('out_A.jsonl', ''), ('out_B.jsonl', ''), ('out_C_deviation.jsonl', 'D1')):
    for line in open(os.path.join(FW, name), encoding='ascii'):
        d = json.loads(line)
        if d.get('job') == 'trace':
            check[(d['cell'], d['mode'], tag)] = d


def lam_light(r):
    return r['lam_tree'] - r['lam_hs_eff'] ** 2 / r['lam_s']


def interp_edge(rows, edge):
    """log10 k and n where M_t = edge, linear between the two neighbouring roots (sorted by n)."""
    out = []
    for a, b in zip(rows[:-1], rows[1:]):
        if (a['Mt'] - edge) * (b['Mt'] - edge) <= 0 and a['Mt'] != b['Mt']:
            x = (edge - a['Mt']) / (b['Mt'] - a['Mt'])
            out.append((a['n'] + x * (b['n'] - a['n']), a['lk'] + x * (b['lk'] - a['lk'])))
    return out


# ---------------------------------------------------------------------------------------------------------------
say('1. Q2: five samples of the check recomputed (lane A: root in n at fixed k_tr and fixed target, started from the')
say('   run-2 grid fit of the cell, pure continuation, no fallback)')
A = load('outA.jsonl')
if A:
    say('   header: %s' % json.dumps({k: A[0]['integrity'][k] for k in ('msj_common.py', 'msj_run.py', 'prefix', 'pins',
                                                                      'inputs', 'rebindings_ok', 'threads')}))
for d in A[1:]:
    if d.get('job') == 'path':
        say('   path %s: %d steps, reached %s, source n %.6f lk %.4f ; M_h along the path %.2f to %.2f ; lam_s > 0 at '
            'every step: %s' % (d['cell'], len(d['rows']) - 1, d['reached'], d['source']['n'], d['source']['lk'],
                                min(r['Mh'] for r in d['rows'] if 'Mh' in r), max(r['Mh'] for r in d['rows'] if 'Mh' in r),
                                all(r.get('lam_s', -1) > 0 for r in d['rows'])))
    if d.get('job') == 'nscan':
        for q in d['roots']:
            if 'Mt' in q:
                e = d['spec']['expect']
                say('   %s: lk %.6f target %.7f : my root n = %.7f, M_t = %.5f, lam_s %+.6f, valid %s, consistent %s, '
                    'c_light %s' % (d['cell'], d['lk'], d['target'], q['n'], q['Mt'], q['lam_s'], q['valid'],
                                    q['consistent'], q['c_light']))
                say('       the check: n = %.7f, M_t = %.5f, lam_s %+.6f ; differences %+.1e in n, %+.1e GeV, %+.1e ; '
                    'lam_light(m_R) = %+.5f = lam_tree %+.5f - lam_hs^2/lam_s %.5f'
                    % (e['n'], e['Mt'], e['lam_s'], q['n'] - e['n'], q['Mt'] - e['Mt'], q['lam_s'] - e['lam_s'],
                       lam_light(q), q['lam_tree'], q['lam_hs_eff'] ** 2 / q['lam_s']))
        say('       M_h - 125.20 against n at this k_tr and target: %s'
            % ' '.join('(%.2f %+.4f)' % (r['n'], r['Mh'] - 125.20) for r in sorted(d['rows'], key=lambda r: r['n'])
                       if 'Mh' in r))

# ---------------------------------------------------------------------------------------------------------------
say('')
say('2. Q6: F2 and F1 with the frozen target (mode T33) on the lower-n side of the fold, lambda_s > 0')
B = load('outB.jsonl')
D = load('outD.jsonl')
mine = {}
for src, recs in (('B', B), ('D', D)):
    for d in recs[1:]:
        if d.get('job') == 'path':
            last = d['rows'][-1]
            if 'Mh' in last:
                say('   lane %s path %s to n %.4f lk %.6f: M_h = %.5f, M_t = %.4f, lam_s %+.6f (the check\'s sample there: '
                    '%s)' % (src, d['cell'], last['n'], last['lk'], last['Mh'], last['Mt'], last['lam_s'],
                             ', '.join('M_t %.4f lam_s %+.6f' % (s['Mt'], s['lam_s'])
                                       for s in check[(d['cell'], 'T33', '')]['samples']
                                       if s.get('ok') and abs(s['n'] - last['n']) < 1e-9) or 'none at this n'))
        if d.get('job') == 'ktrace':
            good = [q for q in d['roots'] if 'Mt' in q]
            bad = [q for q in d['roots'] if 'Mt' not in q]
            mine.setdefault(d['cell'], [])
            mine[d['cell']] += good
            say('   lane %s ktrace %s: %d roots, %d n without a root (%s)'
                % (src, d['cell'], len(good), len(bad), '; '.join('n %.3f: %s' % (q['n'], q['error'][:60]) for q in bad)))
for cell in ('F2', 'F1'):
    rows = sorted({round(q['n'], 6): q for q in mine.get(cell, [])}.values(), key=lambda q: q['n'])
    if not rows:
        continue
    say('   %s, my roots (each: brentq in log10 k between two solves with lambda_s > 0, P._valid, the engine\'s record):' % cell)
    say('     n       log10 k    M_t       in W  (a)-(d) c_light valid  lam_s       lam_hs_eff  lam_tree   lam_light  phid'
        '     f/sqrt4pi  k/Lambda(dec)')
    for q in rows:
        say('     %.4f  %.5f  %.4f  %-4s  %s%s%s%s    %-5s   %-5s  %+.6f  %+.5f    %+.5f   %+.5f   %+.4f  %.3f      %+.4f'
            % (q['n'], q['lk'], q['Mt'], 'yes' if abs(q['Mt'] - MT0) <= 0.58 else 'no', 'T' if q['a'] else 'F',
               'T' if q['b'] else 'F', 'T' if q['c'] else 'F', 'T' if q['d'] else 'F', q['c_light'], q['valid'],
               q['lam_s'], q['lam_hs_eff'], q['lam_tree'], lam_light(q), q['phid'], q['f_ktr'] / math.sqrt(4 * math.pi),
               q['lk'] - q['log10_Lambda']))
    # the frozen per-job rule on (the check's samples with lambda_s > 0) + (my roots)
    cs = [s for s in check[(cell, 'T33', '')]['samples'] if s.get('ok') and s['lam_s'] > 0]
    pseudo = [dict(ok=True, valid=bool(q['valid']), n=q['n'], lk=q['lk'], Mt=q['Mt'], consistent=q['consistent'],
                   a=q['a'], b=q['b'], c=q['c'], d=q['d'], lam_s=q['lam_s'], phid=q['phid'], f_ktr=q['f_ktr'],
                   c_light=q['c_light'], target_eV=q['target']) for q in rows]
    r = COL.analyse(dict(cell=cell, mode='T33', samples=cs + pseudo))
    say('     the check\'s frozen per-job rule (collect.analyse) on its own lambda_s > 0 samples plus my roots: %s'
        % r['label'])
    if r['label'] == 'WINDOW':
        say('     inside width %.4f (%.4f-%.4f), outer bound %.4f (%.4f-%.4f), n %.3f-%.3f, lam_s %+.6f to %+.6f, phid '
            '%+.4f to %+.4f, c_light true at %d of %d, ends: %s / %s, fold interior %s at n %.4f lk %.4f'
            % (r['width_inner'], r['lk_inner'][0], r['lk_inner'][1], r['width_outer'], r['lk_outer'][0], r['lk_outer'][1],
               r['n_window'][0], r['n_window'][1], r['lam_s'][0], r['lam_s'][1], r['phid'][0], r['phid'][1],
               r['c_light_true'], r['n_win'], r['end_low_n'], r['end_high_n'], r['fold']['interior'], r['fold']['n'],
               r['fold']['lk']))
    allr = sorted(cs + pseudo, key=lambda s: s['n'])
    eh, el = interp_edge(allr, E_HI), interp_edge(allr, E_LO)
    if eh and el:
        say('     M_t edges by linear interpolation between neighbouring roots: 173.15 at n %.4f, log10 k %.4f ; 171.99 '
            'at n %.4f, log10 k %.4f ; edge to edge %.4f decades (%.1f %% in k_tr)'
            % (eh[0][0], eh[0][1], el[0][0], el[0][1], abs(eh[0][1] - el[0][1]), 100 * (10 ** abs(eh[0][1] - el[0][1]) - 1)))
    say('     M_t falls monotonically with n over these samples: %s'
        % all(b['Mt'] < a['Mt'] for a, b in zip(allr[:-1], allr[1:])))
# the sheet with lambda_s < 0 seen in lane B (F1)
for d in B[1:]:
    if d.get('job') == 'ktrace' and d['cell'] == 'F1':
        for sc in d['scans']:
            neg = [r for r in sc['rows'] if 'Mh' in r and r['lam_s'] < 0]
            if neg:
                say('   F1 n = %.2f, the solution with lambda_s < 0 (continuation in k_tr from the first solve that landed '
                    'on it): log10 k %.3f-%.3f, lam_s %+.6f to %+.6f, M_h %.2f to %.2f ; it never returns to lambda_s > 0'
                    % (sc['n'], neg[0]['lk'], neg[-1]['lk'], neg[0]['lam_s'], neg[-1]['lam_s'], neg[0]['Mh'],
                       neg[-1]['Mh']))

say('   second route (lanes G and H): the root in n at fixed k_tr, reached from the run-2 grid fit by a straight path')
for name in ('outG.jsonl', 'outH.jsonl'):
    for d in load(name)[1:]:
        if d.get('job') != 'nscan':
            continue
        say('   %s %s at log10 k = %.5f: (n, M_h - 125.20, lam_s) in the order solved: %s'
            % (name[3], d['cell'], d['lk'], ' '.join('(%.4f %+.3f %+.6f)' % (r['n'], r['Mh'] - 125.20, r['lam_s'])
                                                     for r in d['rows'] if 'Mh' in r)))
        for q in d['roots']:
            if q.get('pole'):
                say('       between n = %.4f and %.4f lambda_s changes sign: the pole, no root taken' % tuple(q['bracket']))
            elif 'Mt' in q:
                e = d['spec']['expect']
                say('       ROOT n = %.6f, M_t = %.4f, lam_s %+.6f, valid %s, consistent %s, c_light %s ; my k-route root: '
                    'n = %.2f, M_t = %.4f, lam_s %+.6f ; differences %+.1e in n, %+.1e GeV'
                    % (q['n'], q['Mt'], q['lam_s'], q['valid'], q['consistent'], q['c_light'], e['n'], e['Mt'], e['lam_s'],
                       q['n'] - e['n'], q['Mt'] - e['Mt']))
            else:
                say('       refinement failed: %s' % str(q.get('error'))[:100])

# ---------------------------------------------------------------------------------------------------------------
say('')
say('3. Q7: the second solution at F3, n = 0.75, log10 k = 15.375 (lane C)')
C = load('outC.jsonl')
for d in C[1:]:
    if d.get('job') == 'jump':
        r = d['row']
        if 'error' in r:
            say('   jump, fallback %s: NO SOLUTION (%s)' % (d['fallback'], r['error'][:90].replace('\n', ' ')))
        else:
            say('   %s, fallback %s: M_h = %.4f, M_t = %.4f, lam_s %+.6f, (a)-(d) %s%s%s%s, max |res| %.1e, u = %s, '
                'f(k_tr) = %.5f' % ('jump from the grid fit' if d['source'] else 'at the continuation state', d['fallback'],
                                    r['Mh'], r['Mt'], r['lam_s'], 'T' if r['a'] else 'F', 'T' if r['b'] else 'F',
                                    'T' if r['c'] else 'F', 'T' if r['d'] else 'F', max(abs(v) for v in r['res']),
                                    ['%.5f' % v for v in r['u']], r['y_ktr'][5]))
    if d.get('job') == 'path' and d['cell'] == 'F3':
        say('   continuation from the grid fit in %d steps: M_h at the end %.4f, M_t %.4f, lam_s %+.6f'
            % (len(d['rows']) - 1, d['rows'][-1]['Mh'], d['rows'][-1]['Mt'], d['rows'][-1]['lam_s']))

say('')
say('4. Q5: M_h against k_tr at fixed n and fixed target (lane C scans)')
scans = {}
for d in C[1:]:
    if d.get('job') == 'kscan':
        scans.setdefault((d['cell'], d['n'], d['target']), [])
        scans[(d['cell'], d['n'], d['target'])] += [r for r in d['rows'] if 'Mh' in r]
for (cell, n, tg), rows in scans.items():
    rows = sorted({round(r['lk'], 5): r for r in rows}.values(), key=lambda r: r['lk'])
    mono = all(b['Mh'] > a['Mh'] for a, b in zip(rows[:-1], rows[1:]))
    monot = all(b['Mt'] > a['Mt'] for a, b in zip(rows[:-1], rows[1:]))
    cross = sum(1 for a, b in zip(rows[:-1], rows[1:]) if (a['Mh'] - 125.2) * (b['Mh'] - 125.2) < 0)
    say('   %s n = %.2f target %.6f: %d points, log10 k %.2f to %.2f ; M_h %.2f to %.2f, rising monotonically: %s ; M_t '
        'rising monotonically: %s ; lam_s %+.4f to %+.4f ; sign changes of M_h - 125.20 between scan points: %d'
        % (cell, n, tg, len(rows), rows[0]['lk'], rows[-1]['lk'], rows[0]['Mh'], rows[-1]['Mh'], mono, monot,
           min(r['lam_s'] for r in rows), max(r['lam_s'] for r in rows), cross))
    near = [r for r in rows if abs(r['Mh'] - 125.2) < 3.5]
    if len(near) >= 2:
        a, b = near[0], near[-1]
        say('       near the root: dM_h/dlog10k = %.1f GeV per decade, dM_t/dlog10k = %.2f GeV per decade'
            % ((b['Mh'] - a['Mh']) / (b['lk'] - a['lk']), (b['Mt'] - a['Mt']) / (b['lk'] - a['lk'])))

say('')
say('5. Q5: F5 at the FIXED target 0.036155 eV = T_33(1.19) (lane E): the root set and its window')
E = load('outE.jsonl')
rows = []
for d in E[1:]:
    if d.get('job') == 'ktrace':
        rows += [q for q in d['roots'] if 'Mt' in q]
rows = sorted({round(q['n'], 6): q for q in rows}.values(), key=lambda q: q['n'])
if rows:
    say('     n       log10 k    M_t       in W  consistent valid  lam_s')
    for q in rows:
        say('     %.4f  %.5f  %.4f  %-4s  %-5s      %-5s  %+.5f' % (q['n'], q['lk'], q['Mt'],
                                                                 'yes' if abs(q['Mt'] - MT0) <= 0.58 else 'no',
                                                                 q['consistent'], q['valid'], q['lam_s']))
    i = min(range(len(rows)), key=lambda j: rows[j]['lk'])
    fold = None
    if 0 < i < len(rows) - 1:
        fold = COL.parabola_min([(rows[j]['n'], rows[j]['lk']) for j in (i - 1, i, i + 1)])
        say('     lowest k %.5f at n %.4f (M_t %.4f) ; parabola through the three lowest: minimum %s'
            % (rows[i]['lk'], rows[i]['n'], rows[i]['Mt'], ('%.5f at n %.4f' % (fold[1], fold[0])) if fold else 'none'))
    eh, el = interp_edge(rows, E_HI), interp_edge(rows, E_LO)
    say('     M_t = 173.15 at %s ; M_t = 171.99 at %s' % (['n %.4f lk %.5f' % e for e in eh], ['n %.4f lk %.5f' % e for e in el]))
    if eh and el:
        ks = [eh[0][1], el[0][1]] + [q['lk'] for q in rows if abs(q['Mt'] - MT0) <= 0.58]
        if fold and min(eh[0][0], el[0][0]) < fold[0] < max(eh[0][0], el[0][0]):
            ks.append(fold[1])
        say('     the window at this fixed target: log10 k %.4f to %.4f = %.4f decades (%.1f %% in k_tr) ; n %.3f to %.3f'
            % (min(ks), max(ks), max(ks) - min(ks), 100 * (10 ** (max(ks) - min(ks)) - 1), min(eh[0][0], el[0][0]),
               max(eh[0][0], el[0][0])))
        say('     the check\'s T33n window of F5: log10 k 16.2086 to 16.3485 = 0.1399 decades, over which the target runs '
            'from 0.03491 to 0.03770 eV')
say('')
say('6. Q3: F5 with the alternative n-dependent target n x T_33 (lane F)')
F = load('outF.jsonl')
rows = []
for d in F[1:]:
    if d.get('job') == 'ktrace':
        rows += [q for q in d['roots'] if 'Mt' in q]
        bad = [q for q in d['roots'] if 'Mt' not in q]
        if bad:
            say('   n without a root: %s' % '; '.join('n %.3f: %s' % (q['n'], q['error'][:70]) for q in bad))
rows = sorted({round(q['n'], 6): q for q in rows}.values(), key=lambda q: q['n'])
if rows:
    say('     n       target eV  log10 k    M_t       in W  (a)-(d) c_light valid  lam_s     phid')
    for q in rows:
        say('     %.4f  %.6f   %.5f  %.4f  %-4s  %s%s%s%s    %-5s   %-5s  %+.5f  %+.4f'
            % (q['n'], q['target'], q['lk'], q['Mt'], 'yes' if abs(q['Mt'] - MT0) <= 0.58 else 'no',
               'T' if q['a'] else 'F', 'T' if q['b'] else 'F', 'T' if q['c'] else 'F', 'T' if q['d'] else 'F',
               q['c_light'], q['valid'], q['lam_s'], q['phid']))
    eh, el = interp_edge(rows, E_HI), interp_edge(rows, E_LO)
    say('     M_t = 173.15 at %s ; M_t = 171.99 at %s' % (['n %.4f lk %.5f' % e for e in eh], ['n %.4f lk %.5f' % e for e in el]))
    if eh and el:
        say('     edge to edge: log10 k %.4f to %.4f = %.4f decades (%.1f %% in k_tr) ; n %.3f to %.3f ; target %.5f to '
            '%.5f eV' % (min(eh[0][1], el[0][1]), max(eh[0][1], el[0][1]), abs(eh[0][1] - el[0][1]),
                         100 * (10 ** abs(eh[0][1] - el[0][1]) - 1), min(eh[0][0], el[0][0]), max(eh[0][0], el[0][0]),
                         0.03230876735219541 * min(eh[0][0], el[0][0]), 0.03230876735219541 * max(eh[0][0], el[0][0])))
    say('     M_t falls monotonically with n: %s ; k_tr rises monotonically with n: %s'
        % (all(b['Mt'] < a['Mt'] for a, b in zip(rows[:-1], rows[1:])),
           all(b['lk'] > a['lk'] for a, b in zip(rows[:-1], rows[1:]))))
tot = 0
tsec = 0.0
for name in ('outA.jsonl', 'outB.jsonl', 'outC.jsonl', 'outD.jsonl', 'outE.jsonl', 'outF.jsonl', 'outG.jsonl',
             'outH.jsonl'):
    recs = load(name)
    q = sum(d.get('q_solves', 0) for d in recs[1:])
    s = sum(d.get('seconds', 0) for d in recs[1:])
    tot += q
    tsec += s
    say('%s: %d jobs, %d Q solves, %.0f s in jobs ; integrity of the header all true: %s ; exceptions: %d'
        % (name, len(recs) - 1, q, s,
           bool(recs) and all(recs[0]['integrity'][k] for k in ('msj_common.py', 'msj_run.py', 'prefix', 'pins', 'inputs',
                                                                'rebindings_ok')),
           sum(1 for d in recs[1:] if d.get('exception'))))
say('all lanes: %d Q solves, %.0f s (%.1f min) of engine time in jobs' % (tot, tsec, tsec / 60))
with open(os.path.join(HERE, 'my_results_output.txt'), 'w', encoding='ascii', newline='\n') as fh:
    fh.write('\n'.join(lines) + '\n')
