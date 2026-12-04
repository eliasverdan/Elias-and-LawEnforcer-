# Check M-J-FW (fold windows of Test M-J), 12 November 2026: the collector.
# Standard library only. Reads the tracing records out_<lane>.jsonl of this folder and applies the frozen rules of
# CHECK_MJ_FW.txt (sec. 3). It recomputes no solution.
# Usage: python -I collect.py out_A.jsonl out_B.jsonl ...   -> collect_output.txt, collect.json
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MT0, HALF = 172.57, 0.58
E_HI, E_LO = MT0 + HALF, MT0 - HALF
SQ4PI = 3.5449077018110318
SLIVER = 0.01                      # decades of k_tr
CELLS = ['F1', 'F2', 'F3', 'F4', 'F5', 'F6', 'Z5', 'Z6']
PARITY = ['F1', 'F2', 'F3', 'F4', 'F5', 'F6']
lines = []


def say(s=''):
    lines.append(s)
    print(s)


def parabola_min(p):
    (x1, y1), (x2, y2), (x3, y3) = p
    d = (x1 - x2) * (x1 - x3) * (x2 - x3)
    if d == 0:
        return None
    a = (x3 * (y2 - y1) + x2 * (y1 - y3) + x1 * (y3 - y2)) / d
    b = (x3 * x3 * (y1 - y2) + x2 * x2 * (y3 - y1) + x1 * x1 * (y2 - y3)) / d
    c = (x2 * x3 * (x2 - x3) * y1 + x3 * x1 * (x3 - x1) * y2 + x1 * x2 * (x1 - x2) * y3) / d
    if a <= 0:
        return None
    xm = -b / (2 * a)
    if not (x1 < xm < x3):
        return None
    return xm, c - b * b / (4 * a)


def analyse(job):
    sam = job['samples']
    failed = [s for s in sam if not s.get('ok')]
    invalid = [s for s in sam if s.get('ok') and not s.get('valid')]
    g = sorted([s for s in sam if s.get('ok') and s.get('valid')], key=lambda s: s['n'])
    out = dict(cell=job['cell'], mode=job['mode'], declaration=job.get('declaration'), n_samples=len(sam),
               n_solved=len(g), n_failed=len(failed), n_invalid=len(invalid), exception=bool(job.get('exception')),
               failed_n=[s['n'] for s in failed], q_solves=job.get('q_solves'), seconds=job.get('seconds'))
    if not g:
        out.update(label='UNDECIDED', reason='no solved sample')
        return out
    for s in g:
        s['inside'] = abs(s['Mt'] - MT0) <= HALF
    # was the M_t window crossed? samples above and below it, and no failed sample between the two nearest ones
    above = [s for s in g if s['Mt'] > E_HI]
    below = [s for s in g if s['Mt'] < E_LO]
    crossed = bool(above) and bool(below)
    if crossed:
        n_lo = max(s['n'] for s in above)          # M_t falls as n rises
        n_hi = min(s['n'] for s in below)
        lo, hi = min(n_lo, n_hi), max(n_lo, n_hi)
        if any(lo < s['n'] < hi for s in failed + invalid):
            crossed = False
    mono = all(b['Mt'] < a['Mt'] for a, b in zip(g[:-1], g[1:]))
    win = [s for s in g if s['inside'] and s['consistent']]
    ins = [s for s in g if s['inside']]
    out.update(crossed=crossed, Mt_monotonic_in_n=mono, n_inside=len(ins), n_inside_consistent=len(win),
               n_range=[g[0]['n'], g[-1]['n']], Mt_range=[min(s['Mt'] for s in g), max(s['Mt'] for s in g)],
               lk_range_all=[min(s['lk'] for s in g), max(s['lk'] for s in g)])
    # the minimum of k_tr(n) over all solved samples: the fold
    i = min(range(len(g)), key=lambda j: g[j]['lk'])
    fold = dict(interior=(0 < i < len(g) - 1), n=g[i]['n'], lk=g[i]['lk'], Mt=g[i]['Mt'],
                consistent=g[i]['consistent'], inside=g[i]['inside'])
    if fold['interior']:
        pm = parabola_min([(g[i - 1]['n'], g[i - 1]['lk']), (g[i]['n'], g[i]['lk']), (g[i + 1]['n'], g[i + 1]['lk'])])
        if pm:
            fold.update(n_parabola=pm[0], lk_parabola=pm[1])
    out['fold'] = fold
    if not win:
        if crossed:
            why = {}
            for s in ins:
                key = ''.join(k for k in 'abcd' if not s[k]) or 'none'
                why[key] = why.get(key, 0) + 1
            out.update(label='NO WINDOW', failing_inside=why)
        else:
            out.update(label='UNDECIDED', reason='the M_t window was not crossed by solved samples'
                       + (' (failed samples in between)' if above and below else ''))
        return out
    # the consistent in-window samples must be contiguous in n among the solved samples
    idx = [j for j, s in enumerate(g) if s in win]
    contiguous = idx == list(range(idx[0], idx[-1] + 1))
    lks = [s['lk'] for s in win]
    inner = [min(lks), max(lks)]
    ext = list(win)
    if idx[0] > 0:
        ext.append(g[idx[0] - 1])
    if idx[-1] < len(g) - 1:
        ext.append(g[idx[-1] + 1])
    elk = [s['lk'] for s in ext]
    outer = [min(elk), max(elk)]
    if fold['interior'] and (i - 1 in idx or i + 1 in idx or i in idx) and fold.get('lk_parabola') is not None:
        outer[0] = min(outer[0], fold['lk_parabola'])
    bounded = idx[0] > 0 and idx[-1] < len(g) - 1

    def end(nb):
        if nb is None:
            return 'end of the trace'
        if not nb['inside']:
            return 'M_t edge'
        return 'consistency (%s)' % ''.join(k for k in 'abcd' if not nb[k])
    nb_lo = g[idx[0] - 1] if idx[0] > 0 else None
    nb_hi = g[idx[-1] + 1] if idx[-1] < len(g) - 1 else None
    out.update(label='WINDOW', contiguous=contiguous, bounded_both_sides=bounded,
               n_window=[win[0]['n'], win[-1]['n']], Mt_window=[win[-1]['Mt'], win[0]['Mt']],
               lk_inner=inner, width_inner=inner[1] - inner[0], lk_outer=outer, width_outer=outer[1] - outer[0],
               sliver=(outer[1] - outer[0]) < SLIVER,
               contains_fold=bool(fold['interior'] and idx[0] <= i <= idx[-1]),
               lam_s=[min(s['lam_s'] for s in win), max(s['lam_s'] for s in win)],
               phid=[min(s['phid'] for s in win), max(s['phid'] for s in win)],
               c_light_true=sum(1 for s in win if s['c_light']), n_win=len(win),
               f_over_sqrt4pi=[min(s['f_ktr'] for s in win) / SQ4PI, max(s['f_ktr'] for s in win) / SQ4PI],
               target_eV=[min(s['target_eV'] for s in win), max(s['target_eV'] for s in win)],
               end_low_n=end(nb_lo), end_high_n=end(nb_hi))
    return out


def main():
    jobs = {}
    headers = []
    for name in sys.argv[1:]:
        with open(os.path.join(HERE, name), encoding='ascii') as fh:
            for line in fh:
                d = json.loads(line)
                if d.get('job') == 'header':
                    headers.append((name, d))
                elif d.get('job') == 'trace' and not (d.get('spec') or {}).get('smoke'):
                    key = (d['cell'], d['mode'])
                    if key in jobs:
                        sys.exit('job %s %s appears twice' % key)
                    jobs[key] = d
    say('Check M-J-FW -- collector')
    say('=' * 110)
    ok_int = True
    for name, h in headers:
        it = h['integrity']
        good = (all(it[k] for k in ('msj_common.py', 'msj_run.py', 'prefix', 'pins', 'inputs', 'rebindings_ok'))
                and not any(bool(v) for v in it['switches'].values())
                and all(v == '1' for v in it['threads'].values()) and h.get('start_guess_diff') == 0.0)
        ok_int = ok_int and good
        say('%s: started %s ; integrity %s ; driver %s ; table %s'
            % (name, h.get('started'), 'ok' if good else 'FAILED', it['this_script'][:16], it['t33n_table'][:16]))
    res = {}
    for mode in ('T33', 'T33n'):
        say()
        say('MODE %s (%s)' % (mode, 'the map\'s frozen target, 0.0323 eV' if mode == 'T33'
                             else 'the target at the fit\'s own n, T_33(n)'))
        say('-' * 110)
        for cell in CELLS:
            j = jobs.get((cell, mode))
            if j is None:
                say('%s: no record' % cell)
                res[cell + ':' + mode] = dict(cell=cell, mode=mode, label='UNDECIDED', reason='no record')
                continue
            r = analyse(j)
            res[cell + ':' + mode] = r
            dec = r.get('declaration') or {}
            say('%s (kappa_H %.4g, f_L %s): %s' % (cell, dec.get('kappa_H', float('nan')), dec.get('fl'), r['label']))
            say('    samples %d, solved and valid %d, failed %d, invalid %d ; n %.3f-%.3f ; M_t %.3f-%.3f ; '
                'crossed %s' % (r['n_samples'], r['n_solved'], r['n_failed'], r['n_invalid'],
                                r.get('n_range', [0, 0])[0], r.get('n_range', [0, 0])[1],
                                r.get('Mt_range', [0, 0])[0], r.get('Mt_range', [0, 0])[1], r.get('crossed')))
            if r.get('fold'):
                f = r['fold']
                say('    lowest k_tr on the trace: log10 k = %.4f at n = %.4f (M_t %.3f) ; interior minimum (a fold): %s'
                    % (f['lk'], f['n'], f['Mt'], f['interior']))
                if f.get('lk_parabola') is not None:
                    say('    parabola through the three lowest: minimum %.4f at n = %.4f'
                        % (f['lk_parabola'], f['n_parabola']))
            if r['label'] == 'WINDOW':
                say('    window, computed points inside: log10 k %.4f to %.4f (width %.4f decades, %.1f %% in k_tr), '
                    '%d points' % (r['lk_inner'][0], r['lk_inner'][1], r['width_inner'],
                                   100 * (10 ** r['width_inner'] - 1), r['n_win']))
                say('    window, outer bound: log10 k %.4f to %.4f (width %.4f decades, %.1f %% in k_tr)%s'
                    % (r['lk_outer'][0], r['lk_outer'][1], r['width_outer'], 100 * (10 ** r['width_outer'] - 1),
                       ' ; SLIVER' if r['sliver'] else ''))
                say('    n %.4f-%.4f ; M_t %.3f-%.3f ; contains the fold %s ; contiguous %s'
                    % (r['n_window'][0], r['n_window'][1], r['Mt_window'][0], r['Mt_window'][1], r['contains_fold'],
                       r['contiguous']))
                say('    ends: low n by %s ; high n by %s ; bounded on both sides %s'
                    % (r['end_low_n'], r['end_high_n'], r['bounded_both_sides']))
                say('    lambda_s %+.4f to %+.4f ; phi_d mass^2 %+.3f to %+.3f ; (c) on the light direction true at '
                    '%d of %d' % (r['lam_s'][0], r['lam_s'][1], r['phid'][0], r['phid'][1], r['c_light_true'],
                                  r['n_win']))
                say('    f/sqrt(4 pi) %.2f-%.2f ; target %.4f-%.4f eV'
                    % (r['f_over_sqrt4pi'][0], r['f_over_sqrt4pi'][1], r['target_eV'][0], r['target_eV'][1]))
            elif r['label'] == 'NO WINDOW':
                say('    inside the M_t window: %d samples, none consistent ; failing conditions: %s'
                    % (r['n_inside'], r.get('failing_inside')))
            else:
                say('    %s' % r.get('reason'))
    say()
    say('SUMMARY (rule 3.4)')
    say('-' * 110)
    summ = {}
    for mode in ('T33', 'T33n'):
        w = [c for c in PARITY if res[c + ':' + mode]['label'] == 'WINDOW']
        nw = [c for c in PARITY if res[c + ':' + mode]['label'] == 'NO WINDOW']
        und = [c for c in PARITY if res[c + ':' + mode]['label'] == 'UNDECIDED']
        widest = max(w, key=lambda c: res[c + ':' + mode]['width_inner']) if w else None
        summ[mode] = dict(window=w, no_window=nw, undecided=und, widest=widest)
        say('f_L = f, mode %s: WINDOW %s ; NO WINDOW %s ; UNDECIDED %s' % (mode, w or '-', nw or '-', und or '-'))
        if widest:
            r = res[widest + ':' + mode]
            say('    widest: %s, %.4f decades inside (outer bound %.4f)' % (widest, r['width_inner'], r['width_outer']))
    both = [c for c in PARITY if res[c + ':T33']['label'] == 'WINDOW' and res[c + ':T33n']['label'] == 'WINDOW']
    if not ok_int:
        verdict = 'BROKEN (an integrity check failed)'
    elif both:
        verdict = 'PARITY-WINDOW-KEPT (cells %s)' % ', '.join(both)
    elif summ['T33']['window'] and not summ['T33n']['undecided']:
        verdict = 'PARITY-WINDOW-TARGET-ONLY'
    elif not summ['T33']['window'] and not summ['T33']['undecided']:
        verdict = 'PARITY-WINDOW-NONE'
    else:
        verdict = 'UNDECIDED'
    say('VERDICT: %s' % verdict)
    for z in ('Z5', 'Z6'):
        say('%s: mode T33 %s ; mode T33n %s' % (z, res[z + ':T33']['label'], res[z + ':T33n']['label']))
    with open(os.path.join(HERE, 'collect.json'), 'w', encoding='ascii', newline='\n') as fh:
        json.dump(dict(verdict=verdict, summary=summ, both=both, integrity_ok=ok_int, results=res), fh, indent=1)
        fh.write('\n')
    with open(os.path.join(HERE, 'collect_output.txt'), 'w', encoding='ascii', newline='\n') as fh:
        fh.write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
