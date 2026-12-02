"""Scoping FUB, case A: table from out/fub_mp_N<N>.jsonl, fub_mp_sub_N<N>.jsonl, fub_mp_thr_N<N>.jsonl (* = 1 TeV).   Usage: py -3.11 fub_mp_table.py > out/fub_mp_table.txt"""
import json, pathlib, sys
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
print('N  case        fit     start    Lambda_b    m_R(N)      conv  k=M_WR/m_R  Lb/M_WR  B          lam_D5(eval)  '
      'minimiser      band')
summ = {}
for N, stem in [(n, s) for s in ('fub_mp_N%d', 'fub_mp_sub_N%d', 'fub_mp_thr_N%d') for n in (2, 3, 4, 5)]:
    f = HERE / 'out' / ((stem % N) + '.jsonl')
    if not f.exists():
        continue
    thr = 'thr' in stem
    if thr:
        print('-- post hoc: added families switched on at 1 TeV (fub_mp_thr.py)')
    for l in open(f, encoding='utf-8'):
        q = json.loads(l)
        if thr:
            q['which'] = q['which'] + '*'
        ff = q['flat_first']
        print('%d  (%-6g, %s)  %-6s  %-8s %.4e  %.4e  %-4s  %-10.4f  %-7.2f  %.3e  %+.3e    %-13s  %s'
              % (N, q['case'][0], q['case'][1], q['fit'], q['which'], q['Lb'], q['mR'], 'M1' if q['crossing'] else 'EXT',
                 q['k'], q['Lb_over_MWR'], q['B'], q['lam_D5_at_eval'], q['order_word'], q['scale_word']))
        summ.setdefault((N, q['which']), []).append((q['k'], q['order_word'], q['scale_word'], q['Lb']))
print()
print('summary: N, start, points, Lambda_b range, k range, D5-FIRST count, IN-BAND count')
for (N, w), v in sorted(summ.items()):
    ks = [x[0] for x in v]; lb = [x[3] for x in v]
    print('  %d  %-8s %2d  %.4e-%.4e  %.3f-%.3f  %d  %d' % (N, w, len(v), min(lb), max(lb), min(ks), max(ks),
                                                           sum(x[1] == 'D5-FIRST' for x in v),
                                                           sum(x[2] == 'IN-BAND' for x in v)))
