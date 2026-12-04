# Referee of Check M-J-FW: the run's stored grid fits of the cells (standard library; reads only), and the
# Lambda and m_R of the check's samples from their snapshots.
# usage: python -I grid_points.py -> grid_points_output.txt
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.dirname(HERE)
SR = os.path.normpath(os.path.join(FW, '..', '..'))
L10 = math.log(10.0)
lines = []


def say(s=''):
    lines.append(s)


for cell in ('F1', 'F2', 'F3', 'F4', 'F5', 'F6', 'Z5', 'Z6'):
    cur = json.load(open(os.path.join(SR, 'results', 'msj_curve_%s_run2.json' % cell), encoding='utf-8'))
    say('### %s curve keys: %s' % (cell, sorted(cur.keys())))
    say('    curve: %s' % json.dumps(cur['curve'])[:400])
    pts = cur['points']
    for k in sorted(pts, key=lambda q: float(q)):
        p = pts[k]
        sn = p.get('snap')
        c = p.get('consistency') or {}
        if 'Mt' in p:
            say('  %s: status %s n %.6f Mh %.4f Mt %.4f cons %s lam_s %+.5f f %.3f ; snap %s ; log10 Lambda %.4f mR %.4f'
                % (k, p.get('status'), p['n'], p['Mh'], p['Mt'], p.get('consistent'), c.get('lam_s_removal', float('nan')),
                   c.get('f_ktr', float('nan')), 'yes' if sn else 'no',
                   (sn['u'][0] + sn['u'][1]) / L10 if sn else float('nan'), sn['u'][0] / L10 if sn else float('nan')))
        else:
            say('  %s: status %s n %s error %s ; snap %s' % (k, p.get('status'), p.get('n'), str(p.get('error'))[:80],
                                                           'yes' if sn else 'no'))
        if float(k) > 17.6:
            break

say('')
say('### Lambda and m_R of the check\'s samples (from the snapshots: u0 = ln m_R, u1 = ln(Lambda/m_R))')
for name in ('out_A.jsonl', 'out_B.jsonl', 'out_C_deviation.jsonl'):
    with open(os.path.join(FW, name), encoding='ascii') as fh:
        for line in fh:
            d = json.loads(line)
            if d.get('job') != 'trace':
                continue
            for s in sorted([q for q in d['samples'] if q.get('ok')], key=lambda q: q['n']):
                u = s['snap']['u']
                say('  %s %-4s %s n %.5f lk %.5f log10 Lambda %.5f (k/Lambda %+.5f dec) log10 mR %.5f mR_rec %.4e Mt %.4f '
                    'lam_s %+.5f' % (name[4], d['mode'], d['cell'], s['n'], s['lk'], (u[0] + u[1]) / L10,
                                     s['lk'] - (u[0] + u[1]) / L10, u[0] / L10, s['mR'], s['Mt'], s['lam_s']))
with open(os.path.join(HERE, 'grid_points_output.txt'), 'w', encoding='ascii', newline='\n') as fh:
    fh.write('\n'.join(lines) + '\n')
print('written', len(lines))
