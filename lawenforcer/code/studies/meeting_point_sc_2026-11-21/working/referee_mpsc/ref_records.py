"""Referee check of Test MP-SC's freeze, file times and records (no engine). Reads only; writes nothing but stdout.
Usage: py -3.11 ref_records.py > ref_records_output.txt"""
import sys, os, math, json, glob, hashlib, pathlib, datetime
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
WK = HERE.parent
TOP = WK.parent
LN125 = math.log(1.25)

# ------------------------------------------------------------------ 1. hashes
b = (TOP / 'PROTOCOL_MPSC.txt').read_bytes()
MARK = b'----- marker: everything above this line is frozen -----'
i = b.index(MARK)
pre = hashlib.sha256(b[:i]).hexdigest()
whole = hashlib.sha256(b).hexdigest()
wit = (WK / 'FREEZE_WITNESS_MPSC.txt').read_text(encoding='utf-8')
print('prefix sha256 (bytes before marker):', pre, '| in witness:', pre in wit)
print('whole-file sha256:', whole, '| in witness:', whole in wit)
print('size', len(b), 'CRLF', b.count(b'\r\n'), '| bytes after marker:', len(b) - i - len(MARK),
      repr(b[i + len(MARK):]))
print('marker occurrences:', b.count(MARK))
# script hashes (for the report)
for f in ('mpsc_run.py', 'mpsc_analyze.py', 'freeze_witness.py'):
    print(f, 'sha256', hashlib.sha256((WK / f).read_bytes()).hexdigest())

# ------------------------------------------------------------------ 2. file times (Windows: st_ctime = creation time)
def ts(x):
    return datetime.datetime.fromtimestamp(x, datetime.timezone.utc).strftime('%H:%M:%S.%f')[:-3]
rows = []
for p in [TOP / 'PROTOCOL_MPSC.txt'] + sorted(WK.glob('*.*')):
    st = os.stat(p)
    rows.append((st.st_ctime, st.st_mtime, p.name))
rows.sort()
print('\nfile                                   created(UTC)   modified(UTC)')
for c, m, n in rows:
    print(f'  {n:38s} {ts(c)}  {ts(m)}')
T = {n: (c, m) for c, m, n in rows}
first_out = min(T[n][0] for n in T if n.endswith('_output.txt') or n.endswith('.jsonl'))
first_rec = min(T[n][0] for n in T if n.startswith('mpsc_points_w') and n.endswith('.jsonl'))
last_rec = max(T[n][1] for n in T if n.startswith('mpsc_points_w') and n.endswith('.jsonl'))
chk = {
    'protocol created == modified (never edited)': abs(T['PROTOCOL_MPSC.txt'][0] - T['PROTOCOL_MPSC.txt'][1]) < 1.0,
    'protocol modified < witness created': T['PROTOCOL_MPSC.txt'][1] < T['FREEZE_WITNESS_MPSC.txt'][0],
    'witness created < run script created': T['FREEZE_WITNESS_MPSC.txt'][0] < T['mpsc_run.py'][0],
    'run script modified < first output created': T['mpsc_run.py'][1] < first_out,
    'analysis script modified < first point record created': T['mpsc_analyze.py'][1] < first_rec,
    'analysis output created > last point record modified': T['mpsc_analyze_run1_output.txt'][0] > last_rec,
    'witness modified == created': abs(T['FREEZE_WITNESS_MPSC.txt'][0] - T['FREEZE_WITNESS_MPSC.txt'][1]) < 1.0,
}
for k, v in chk.items():
    print(f'  CHECK {k}: {v}')
print(f'  first point record created {ts(first_rec)}; analysis script modified {ts(T["mpsc_analyze.py"][1])}; '
      f'margin {first_rec - T["mpsc_analyze.py"][1]:.0f} s')

# ------------------------------------------------------------------ 3. point records, reclassified independently
P = []
for fn in sorted(WK.glob('mpsc_points_w*.jsonl')):
    for l in open(fn, encoding='utf-8'):
        P.append(json.loads(l))
print(f'\n{len(P)} point records; distinct keys', len({(tuple(r["case"]), r["fit"], r["which"]) for r in P}))
mp = {}
for l in open(TOP.parent / 'meeting_point_run_2026-11-16' / 'working' / 'mp_points.jsonl', encoding='utf-8'):
    q = json.loads(l); mp[(tuple(q['case']), q['fit'], q['which'])] = q
bad = []
cnt = {}
for r in sorted(P, key=lambda r: (r['case'][1], r['fit'], r['which'])):
    key = (tuple(r['case']), r['fit'], r['which'])
    rho = r['MWR_re'] / r['mR_own']
    a = abs(math.log(rho))
    K = (r['B_re'] > 0) and (r['sph_min'] >= -1e-9) and r['ff_D5_up_to_doublets']
    w = ('SC-CHECK-FAIL' if not K else 'SC-CONSISTENT' if a <= r['u'] else 'SC-WITHIN-HO' if a <= LN125 else 'SC-OUTSIDE')
    cnt[(r['which'], w)] = cnt.get((r['which'], w), 0) + 1
    h = r['fp_hist']
    last = h[-1]
    conv = abs(math.log(last[1] / last[0]))
    mpk = (tuple(r['case']), r['fit'], 'meet_' + r['which'])
    L0ok = abs(r['L0_MP'] / mp[mpk]['Lb'] - 1) < 1e-14
    ok = (abs(rho / r['rho_re'] - 1) < 1e-12 and w == r['word'] and conv < 1e-5 and r['Lstar'] == last[1] and L0ok
          and abs(r['u'] - r['u_spec'] - r['u_match']) < 1e-15 and r['crossing'] is False and r['crossing_re'] is False
          and r['admissible'] and r['admissible_re'] and r['ff_isD5_strict'])
    if not ok:
        bad.append(key)
    # slope of the map mu'(Lambda) from the first two iterates
    s = math.log(h[1][1] / h[0][1]) / math.log(h[1][0] / h[0][0])
    print(f"{str(r['case']):16s} {r['fit']:7s} {r['which']}  L* {r['Lstar']:.6e}  rho' {rho:.5f}  |ln| {a:.4f}  u {r['u']:.4f}"
          f"  ln1.25-|ln| {LN125 - a:+.4f}  -> {w:14s} conv {conv:.1e}  dln mu'/dln L {s:+.4f}  minV {r['ff_minV']:.5f}"
          f"  second {r['ff_second']:.5f}  iter {r['iter_change']:+.2e}")
print('records with a failed consistency check:', bad)
print('counts:', {f'{k[0]} {k[1]}': v for k, v in sorted(cnt.items())})

# 1L vs 2L at the same combo
print('\n1L vs 2L (same combo): ratio rho2L/rho1L, ln; L*2L/L*1L')
by = {(tuple(r['case']), r['fit'], r['which']): r for r in P}
for (c, f, wch), r in sorted(by.items()):
    if wch != '1L':
        continue
    r2 = by[(c, f, '2L')]
    print(f"  {str(list(c)):16s} {f:7s} rho2/rho1 {r2['rho_re'] / r['rho_re']:.4f} (ln {math.log(r2['rho_re'] / r['rho_re']):+.4f})"
          f"  L2/L1 {r2['Lstar'] / r['Lstar']:.4f} (ln {math.log(r2['Lstar'] / r['Lstar']):+.4f})"
          f"  dln rho/dln L {math.log(r2['rho_re'] / r['rho_re']) / math.log(r2['Lstar'] / r['Lstar']):.3f}")

# ------------------------------------------------------------------ 4. alpha_s records
print('\nALPHA_S records')
for fn in sorted(WK.glob('mpsc_alphas_w*.jsonl')):
    for l in open(fn, encoding='utf-8'):
        a = json.loads(l)
        ev = a['evals']
        e0 = [e for e in ev if abs(e['alphas'] - 0.118) < 1e-12][0]
        e1 = [e for e in ev if abs(e['alphas'] - 0.119) < 1e-12][0]
        sl = (e1['ln_rho_re'] - e0['ln_rho_re']) / 0.001
        lo = [e for e in ev if abs(e['alphas'] - 0.112) < 1e-12][0]; hi = [e for e in ev if abs(e['alphas'] - 0.130) < 1e-12][0]
        sl_lo = (e0['ln_rho_re'] - lo['ln_rho_re']) / 0.006; sl_hi = (hi['ln_rho_re'] - e0['ln_rho_re']) / 0.012
        root = [e for e in ev if abs(e['alphas'] - a['alphas_SC']) < 1e-15]
        sc = a['alphas_SC']
        w = LN125 / sl
        # slope near the root from the last two evaluations
        evs = sorted(ev, key=lambda e: abs(e['alphas'] - sc))[:3]
        evs.sort(key=lambda e: e['alphas'])
        sl_root = (evs[-1]['ln_rho_re'] - evs[0]['ln_rho_re']) / (evs[-1]['alphas'] - evs[0]['alphas'])
        print(f"  {a['case']} {a['fit']}: alpha_s^SC {sc:.5f}; ln rho' there {root[0]['ln_rho_re'] if root else None}; "
              f"slope(0.118->0.119) {sl:.3f} (record {a['slope']:.3f}); slope 0.112-0.118 {sl_lo:.2f}, 0.118-0.130 {sl_hi:.2f},"
              f" near root {sl_root:.2f}")
        print(f"     pull (exp only) {(sc - 0.118) / 0.0009:.2f} (record {a['pull']:.2f}); HO width {w:.5f}; "
              f"(alpha_s^SC - 0.118)/HO width {(sc - 0.118) / w:.2f}; combined pull {(sc - 0.118) / math.hypot(0.0009, w):.2f};"
              f" with the slope near the root the width is {LN125 / sl_root:.5f}")
print('done')
