"""b3_table.py -- compact sec. 5 table from b3_analyse_<scheme>.json (no new physics).
usage: python -B b3_table.py [scheme] -> stdout (redirect to b3_table_<scheme>_output.txt)"""
import sys, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
SCHEME = sys.argv[1] if len(sys.argv) > 1 else 'CCM'
A = json.loads((HERE / ('b3_analyse_%s.json' % SCHEME)).read_text(encoding='utf-8'))
print('scheme', SCHEME, '; levels in s_max units; t_R = ln(m_R/Lambda); y read-out II-3F (y = 2 g x)')
hdr = ('case', 'tR', 'lowest singlet: level ytt ybb ytau G15', 'next singlet: level ytt G15', 'octet', 'lq76',
       'a', 'a_margin', 'b', 'b_margin', 'c(yb,ytau ratios)', 'PC max|shift| (mean, spread)')
print(' | '.join(hdr))
for key, r in A.items():
    for tR in ('-2.0', '-4.0', '-6.0'):
        x = r['tR'][tR]
        s = x['singlet_levels']
        lo = s[0]; nx = s[1] if len(s) > 1 else None
        print('%-22s %5s | %.5f %.4f %.4f %.4f %.3f | %s | %.5f | %.5f | %s %s | %s %.5f | %s(%.3g,%.3g) | %.4f (%.4f, %.4f)' % (
            key, tR, lo['level'], lo['ytt'], lo['ybb'], lo['ytautau'], lo['G15'],
            ('%.5f %.4f %.3f' % (nx['level'], nx['ytt'], nx['G15'])) if nx else '-',
            x['octet_levels'][0][0], x['lq76_levels'][0][0],
            'Y' if x['a_top_lowest'] else 'N', ('%.5f' % x['a_margin']) if x['a_margin'] is not None else '-',
            'Y' if x['b_colour_above'] else 'N', x['b_margin'],
            'Y' if x['c_sm_like'] else 'N', x['c_ybb_ratio'], x['c_ytau_ratio'],
            x['pc_max_abs_shift'], x['pc_mean_shift'], x['pc_shift_spread']))
print()
print('N0 beta decomposition at the boundary (16 pi^2 dM/dt / s_max), per N0 singlet level at t_R = -4 (lowest first):')
for key, r in A.items():
    s = r['tR']['-4.0']['singlet_levels']
    print(key, ' || '.join('lev %.5f G15 %.3f ytt %.3f: scal %.4f (p1 %.4f p2 %.4f) vec %.4f ferm %.2e legs %.2e tot %.4f' % (
        l['level'], l['G15'], l['ytt'], l['pieces']['scal'], l['pieces']['scal_part1'], l['pieces']['scal_part2'],
        l['pieces']['vec'], l['pieces']['ferm'], l['pieces']['legs'], l['pieces']['total']) for l in s))
print()
print('coloured N0 sectors, piece ranges (min, max) of 16 pi^2 dM/dt / s_max:')
for key, r in A.items():
    pr = r['beta_piece_ranges']
    print(key, 'O:', {k: v for k, v in pr['O'].items()}, 'T7:', {k: v for k, v in pr['T7'].items()})
print()
print('B4 windows (delta/s_max: lo, hi, hi/lo), modes full singlet block / N0:')
for key, r in A.items():
    print(key, json.dumps(r['B4']))
