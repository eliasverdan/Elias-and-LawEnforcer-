# Check M-J-FW: the frozen collector's per-job rule (collect.analyse, unchanged) applied to the labelled deviation
# D1 (cell F3 traced from a start next to its stored grid fit; out_C_deviation.jsonl). Written after the frozen
# lanes; it changes no frozen outcome. Standard library.
# Usage: python -I collect_deviation.py   -> collect_deviation_output.txt, collect_deviation.json
import importlib.util
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('collect', os.path.join(HERE, 'collect.py'))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)
lines = []


def say(s=''):
    lines.append(s)
    print(s)


res = {}
say('Check M-J-FW -- deviation D1 (F3 from n0 = 1.00 at the stored grid fit of 10^15.50 GeV)')
say('=' * 110)
for line in open(os.path.join(HERE, 'out_C_deviation.jsonl'), encoding='ascii'):
    d = json.loads(line)
    if d.get('job') == 'header':
        it = d['integrity']
        good = (all(it[k] for k in ('msj_common.py', 'msj_run.py', 'prefix', 'pins', 'inputs', 'rebindings_ok'))
                and not any(bool(v) for v in it['switches'].values())
                and all(v == '1' for v in it['threads'].values()) and d.get('start_guess_diff') == 0.0)
        say('started %s ; integrity %s ; driver %s ; table %s'
            % (d.get('started'), 'ok' if good else 'FAILED', it['this_script'][:16], it['t33n_table'][:16]))
        continue
    if d.get('job') != 'trace':
        continue
    r = C.analyse(d)
    res[d['cell'] + ':' + d['mode']] = r
    say()
    say('%s mode %s: %s' % (d['cell'], d['mode'], r['label']))
    say('    samples %d, solved and valid %d, failed %d, invalid %d ; n %.3f-%.3f ; M_t %.3f-%.3f ; crossed %s'
        % (r['n_samples'], r['n_solved'], r['n_failed'], r['n_invalid'], r.get('n_range', [0, 0])[0],
           r.get('n_range', [0, 0])[1], r.get('Mt_range', [0, 0])[0], r.get('Mt_range', [0, 0])[1], r.get('crossed')))
    f = r.get('fold')
    if f:
        say('    lowest k_tr on the trace: log10 k = %.4f at n = %.4f (M_t %.3f) ; interior minimum (a fold): %s'
            % (f['lk'], f['n'], f['Mt'], f['interior']))
    if r['label'] == 'WINDOW':
        say('    window, computed points inside: log10 k %.4f to %.4f (width %.4f decades, %.1f %% in k_tr), %d points'
            % (r['lk_inner'][0], r['lk_inner'][1], r['width_inner'], 100 * (10 ** r['width_inner'] - 1), r['n_win']))
        say('    window, outer bound: log10 k %.4f to %.4f (width %.4f decades, %.1f %% in k_tr)'
            % (r['lk_outer'][0], r['lk_outer'][1], r['width_outer'], 100 * (10 ** r['width_outer'] - 1)))
        say('    n %.4f-%.4f ; M_t %.3f-%.3f ; contains the fold %s ; contiguous %s'
            % (r['n_window'][0], r['n_window'][1], r['Mt_window'][0], r['Mt_window'][1], r['contains_fold'],
               r['contiguous']))
        say('    ends: low n by %s ; high n by %s ; bounded on both sides %s'
            % (r['end_low_n'], r['end_high_n'], r['bounded_both_sides']))
        say('    lambda_s %+.4f to %+.4f ; phi_d mass^2 %+.3f to %+.3f ; (c) on the light direction true at %d of %d'
            % (r['lam_s'][0], r['lam_s'][1], r['phid'][0], r['phid'][1], r['c_light_true'], r['n_win']))
        say('    f/sqrt(4 pi) %.2f-%.2f ; target %.4f-%.4f eV'
            % (r['f_over_sqrt4pi'][0], r['f_over_sqrt4pi'][1], r['target_eV'][0], r['target_eV'][1]))
    elif r['label'] == 'NO WINDOW':
        say('    inside the M_t window: %d samples, none consistent ; failing: %s'
            % (r['n_inside'], r.get('failing_inside')))
    else:
        say('    %s ; failed at n = %s' % (r.get('reason'), r.get('failed_n')))
with open(os.path.join(HERE, 'collect_deviation.json'), 'w', encoding='ascii', newline='\n') as fh:
    json.dump(res, fh, indent=1)
    fh.write('\n')
with open(os.path.join(HERE, 'collect_deviation_output.txt'), 'w', encoding='ascii', newline='\n') as fh:
    fh.write('\n'.join(lines) + '\n')
