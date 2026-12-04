# Referee of Check M-J-FW: dump every sample of the tracing records (standard library; reads only).
# usage: python -I dump_samples.py  -> dump_samples_output.txt
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.dirname(HERE)
lines = []


def say(s=''):
    lines.append(s)


def f(v, fmt):
    return (fmt % v) if isinstance(v, (int, float)) and not isinstance(v, bool) else str(v)


for name in ('out_smoke.jsonl', 'out_A.jsonl', 'out_B.jsonl', 'out_C_deviation.jsonl'):
    with open(os.path.join(FW, name), encoding='ascii') as fh:
        for line in fh:
            d = json.loads(line)
            if d.get('job') == 'header':
                say('### %s header: started %s ; start_guess_diff %r ; jobfile %s'
                    % (name, d.get('started'), d.get('start_guess_diff'), d.get('jobfile')))
                say('    integrity %s' % json.dumps(d['integrity'])[:900])
                continue
            say('')
            say('### %s %s %s spec %s ; q_solves %s ; seconds %s ; exception %s'
                % (name, d['cell'], d['mode'], json.dumps(d['spec']), d.get('q_solves'), d.get('seconds'),
                   bool(d.get('exception'))))
            say('    declaration %s' % json.dumps(d.get('declaration')))
            for s in d['samples']:
                if s.get('ok'):
                    say('  %-8s n %.6f lk %.6f guess %.5f Mh %.6f Mt %.5f valid %s cons %s abcd %s%s%s%s cl %s lam_s %+.6f '
                        'f %.4f phid %s tgt %.7f mnu %.7f gR %.5f pi2R %s kH %s fl %s s2 %.6f ev %d w %s'
                        % (s['role'], s['n'], s['lk'], s['lk_guess'], s['Mh'], s['Mt'], s['valid'], s['consistent'],
                           'T' if s['a'] else 'F', 'T' if s['b'] else 'F', 'T' if s['c'] else 'F',
                           'T' if s['d'] else 'F', s['c_light'], s['lam_s'], s['f_ktr'], f(s['phid'], '%+.5f'),
                           s['target_eV'], s['m_nu3_phys_eV'], s['gR_mR'], f(s['pi2R'], '%+.6f'), s['kappa_H'],
                           s['fl'], s['s2'], len(s['evals']), s['wall_s']))
                else:
                    say('  %-8s n %.6f FAILED guess %.5f tgt %.7f : %s' % (s['role'], s['n'], s['lk_guess'],
                                                                         s['target_eV'], s['error'][:160]))
                say('           evals: ' + ' '.join('(%.5f %+.4f)' % (a, b) for a, b in s['evals']))
with open(os.path.join(HERE, 'dump_samples_output.txt'), 'w', encoding='ascii', newline='\n') as fh:
    fh.write('\n'.join(lines) + '\n')
print('written', len(lines), 'lines')
