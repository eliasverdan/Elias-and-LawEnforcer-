"""Referee check 7 (Test MP): the frozen words recomputed from the raw fields of the 24 records, the derived fields
re-derived, the log lines against the records, and the ranges NOTE.md quotes. Reads only.
Usage: py -3.11 ref_words.py > ref_words_output.txt"""
import sys, json, math, re, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
WK = HERE.parent
MR = 4.518e13
rows = [json.loads(l) for l in open(WK / 'mp_points.jsonl', encoding='utf-8')]
log = (WK / 'mp_run_run3_output.txt').read_text(encoding='utf-8')
bad = []
for r in rows:
    ff = r['flat_first']
    order = 'D5-FIRST' if (ff['flat_first'] and ff['D5_up_to_doublets']) else 'OTHER-FIRST'
    x = r['MWR'] / MR
    scale = 'IN-BAND' if 0.6 <= x <= 1.7 else 'OUT'
    chk = dict(order=order == r['order_word'], scale=scale == r['scale_word'], ratio=abs(x / r['MWR_over_mR'] - 1) < 1e-12,
               lbm=abs(r['Lb'] / r['MWR'] / r['Lb_over_MWR'] - 1) < 1e-12, minV_is_lamD5=abs(ff['minV'] - r['lam_D5_at_eval']) < 1e-15,
               second_degenerate=abs(ff['second'] - ff['minV']) < 1e-12, strict=ff['isD5_strict'], nstarts=ff['nstarts'] == 36,
               eval_at_mR=abs(r['t_eval_GeV'] / MR - 1) < 1e-9, extended=(r['crossing'] is False), sph_pos=r['sph_min'] > 0,
               in_log=(f"M_WR/m_R {r['MWR_over_mR']}" in log))
    if not all(chk.values()):
        bad.append((r['case'], r['fit'], r['which'], {k: v for k, v in chk.items() if not v}))
print(f'records {len(rows)}; checks failing: {bad if bad else "none"}')
words = [(r['order_word'], r['scale_word']) for r in rows]
overall = 'MP-PASS' if all(w == ('D5-FIRST', 'IN-BAND') for w in words) else (
    'MP-ORDER-FAIL' if any(w[0] == 'OTHER-FIRST' for w in words) else 'MP-SCALE-FAIL')
print(f'order words: {sorted(set(w[0] for w in words))}; scale words: {sorted(set(w[1] for w in words))}; overall (frozen rule): {overall}')
for which in ('meet_1L', 'meet_2L'):
    sel = [r for r in rows if r['which'] == which]
    print(f'{which}: Lb {min(r["Lb"] for r in sel):.6e}-{max(r["Lb"] for r in sel):.6e}; '
          f'M_WR/m_R {min(r["MWR_over_mR"] for r in sel):.4f}-{max(r["MWR_over_mR"] for r in sel):.4f}; '
          f'Lb/M_WR {min(r["Lb_over_MWR"] for r in sel):.2f}-{max(r["Lb_over_MWR"] for r in sel):.2f}; '
          f'lam_D5(m_R) {min(r["lam_D5_at_eval"] for r in sel):.5f}-{max(r["lam_D5_at_eval"] for r in sel):.5f}; '
          f'B {min(r["B"] for r in sel):.5f}-{max(r["B"] for r in sel):.5f}; sph_min {min(r["sph_min"] for r in sel):.4f}-'
          f'{max(r["sph_min"] for r in sel):.4f}')
    for pat in ('D', 'S', 'H'):
        s2 = [r['MWR_over_mR'] for r in sel if r['case'][1] == pat]
        print(f'   case {pat}: M_WR/m_R {min(s2):.4f}-{max(s2):.4f}')
allx = [r['MWR_over_mR'] for r in rows]
print(f'all 24: M_WR/m_R {min(allx):.4f}-{max(allx):.4f}, i.e. {100 * (1 - max(allx)):.1f}-{100 * (1 - min(allx)):.1f} % below m_R; '
      f'ln(M_WR/0.6 m_R) {math.log(min(allx) / 0.6):.3f}-{math.log(max(allx) / 0.6):.3f}')
one = [r['MWR_over_mR'] for r in rows if r['which'] == 'meet_1L']
print(f'1L only: {100 * (1 - max(one)):.1f}-{100 * (1 - min(one)):.1f} % below m_R; ln(m_R/M_WR) {math.log(1 / max(one)):.3f}-{math.log(1 / min(one)):.3f}')
print(f'all 24: ln(m_R/M_WR) {math.log(1 / max(allx)):.3f}-{math.log(1 / min(allx)):.3f} (NOTE l.61: "D5\'s quartic reaches zero 0.2-0.35 e-fold lower")')
