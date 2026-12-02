"""Referee check 5 (Test MP): what IN-BAND means in Lambda_b, from GL-W's own window edges (read only), and the
look-elsewhere numbers. No engine. Usage: py -3.11 ref_lookelsewhere.py > ref_lookelsewhere_output.txt"""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
rows = [json.loads(l) for l in open(HERE.parent / 'mp_points.jsonl', encoding='utf-8')]
rec = {(tuple(r['case']), r['fit'], r['which']): r for r in rows}
win = {}
for p in sorted((NOTES / 'gl_mechanisms_2026-11-06' / 'glw' / 'glw_thr_out').glob('worker*.json')):
    for cb in json.load(open(p, encoding='utf-8'))['combos']:
        win[(tuple(cb['case']), cb['fit'])] = cb['window']
R3 = [(0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')]
FITS = ['F:0.5', 'F:0.7', 'F:0.8', "F':0.5"]
print('per combo: GL-W extended window [L_lo_ext, L_hi] (M_WR = 0.6 and 1.7 m_R), the meeting scales, and the log10 width')
wd = []; lo_all = []; hi_all = []
for c in R3:
    for f in FITS:
        w = win[(c, f)]
        a, b = w['L_lo_ext'], w['L_hi']
        m1 = rec[(c, f, 'meet_1L')]['Lb']; m2 = rec[(c, f, 'meet_2L')]['Lb']
        wd.append(math.log10(b / a)); lo_all.append(a); hi_all.append(b)
        print(f'  {c} {f:7s}: [{a:.4e}, {b:.4e}] width {math.log10(b / a):.3f} dex; L_cross {w["L_cross"]:.4e}; '
              f'mu1 {m1:.4e} ({m1 / a:.3f} x L_lo_ext, inside: {a <= m1 <= b}); mu2 {m2:.4e} ({m2 / a:.3f} x L_lo_ext, '
              f'inside: {a <= m2 <= b}); mu1 below L_cross by {w["L_cross"] / m1:.3f}')
print(f'extended-band widths {min(wd):.3f}-{max(wd):.3f} dex; union [{min(lo_all):.4e}, {max(hi_all):.4e}] = '
      f'{math.log10(max(hi_all) / min(lo_all)):.3f} dex')
print(f'P(log-uniform scale over 2.5 dex lands IN-BAND for one combo) = {min(wd) / 2.5:.3f}-{max(wd) / 2.5:.3f}; '
      f'for the union {math.log10(max(hi_all) / min(lo_all)) / 2.5:.3f}')
print('b1 scoping T4 (frozen rule, W1 window [1.52e15, 2.52e15]): COINCIDES 0.22/2.5 = 0.088; NEAR-or-better '
      '(0.22 + 2 x 0.176)/2.5 = 0.229; its words: one loop NEAR (F 1.413), two loops MISSES (F 1.515)')
print(f'W1-window test on the run\'s scales: mu1 inside [1.52e15, 2.52e15]: {1.52e15 <= rec[(R3[0], FITS[0], "meet_1L")]["Lb"] <= 2.52e15}')
