"""Check PP: the parts put together (standard library only; no engine). Reads working/out/ and applies the brief's
thresholds (s.3) at K1. Usage: python pp_merge.py RUN  -> out/SUMMARY_run<RUN>.json and ..._output.txt (printed)."""
import sys, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'out'
RUN = int(sys.argv[1])
outp = OUT / ('SUMMARY_run%d.json' % RUN)
assert not outp.exists(), 'never overwrite'


def load(name):
    p = OUT / name
    return json.loads(p.read_text(encoding='utf-8')) if p.exists() else None


def latest(pattern):
    fs = sorted(OUT.glob(pattern), key=lambda p: int(p.stem.rsplit('run', 1)[1]))
    return json.loads(fs[-1].read_text(encoding='utf-8')) if fs else None, (fs[-1].name if fs else None)


S = dict(files={})
for nm in ('A', 'K1'):
    for st in ('C0', 'S1', 'S2'):
        d, f = latest('%s_%s_run*.json' % (st, nm))
        S.setdefault(nm, {})[st] = d; S['files']['%s_%s' % (st, nm)] = f
c1, f = latest('C1_run*.json'); S['files']['C1'] = f
s3c, f = latest('S3_K1_stored_run*.json'); S['files']['S3_stored'] = f
s3, f = latest('S3_K1_completed_run*.json'); S['files']['S3_completed'] = f

# ---- ORDER: the parts of the latest run that is complete
rows = []; parts = []; meta = None
for p in sorted(OUT.glob('ORDER_K1_part*of*_run*.json')):
    d = json.loads(p.read_text(encoding='utf-8'))
    parts.append(p.name); rows += d['rows']; meta = d if d.get('plane_scan') or meta is None else meta
    if d.get('plane_scan'):
        scan = d['plane_scan']
order = None
if rows:
    seen = sorted(set(r['i'] for r in rows))
    n_all = meta['n_starts']
    flat = [r for r in rows if r['group'] == 'flat']
    kD5 = [r for r in rows if r['group'] == 'kickD5']; kL = [r for r in rows if r['group'] == 'kickD5L']
    mir = [r for r in rows if r['group'] == 'mirror']; mix = [r for r in rows if r['group'] == 'mixed']
    lo = min(flat, key=lambda r: r['value']) if flat else None
    allmin = min(rows, key=lambda r: r['value'])
    order = dict(parts=parts, n_starts=n_all, n_done=len(seen), complete=bool(len(seen) == n_all),
                 n_flat=len(flat), flat_lowest=lo, flat_second=sorted(r['value'] for r in flat)[1] if len(flat) > 1 else None,
                 flat_D5=sum(1 for r in flat if r['isD5']), flat_D5_R=sum(1 for r in flat if r['isD5'] and r['side'] == 'R'),
                 flat_D5_L=sum(1 for r in flat if r['isD5'] and r['side'] == 'L'),
                 flat_not_D5=sorted([(r['name'], r['value'], r['normR'], r['normL'], r['normP'], r['normS'], r['stab'])
                                     for r in flat if not r['isD5']], key=lambda x: x[1]),
                 V_D5=meta['V_D5'], V_D5L=meta['V_D5L'], Lh_min=meta['Lh_min'], hess=meta['hess'],
                 kick_min=min(r['value'] for r in kD5) if kD5 else None, kick_all_D5=all(r['isD5'] for r in kD5),
                 kick_sides=[r['side'] for r in kD5],
                 kickL_min=min(r['value'] for r in kL) if kL else None, kickL_all_D5=all(r['isD5'] for r in kL),
                 kickL_sides=[r['side'] for r in kL],
                 mirror=[(r['name'], r['value'], r['isD5'], r['side']) for r in mir],
                 mixed=[(r['name'], r['value'], r['isD5'], r['side'], r['normR'], r['normL'], r['normP'], r['normS'])
                        for r in mix],
                 mixed_min=min(r['value'] for r in mix) if mix else None,
                 all_min=allmin['value'], all_min_name=allmin['name'],
                 below=[(r['name'], r['group'], r['value']) for r in rows if r['value'] < -1e-9],
                 triple=[(r['name'], r['value']) for r in rows
                         if r['normR'] > 1e-3 and r['normL'] > 1e-3 and (r['normP'] > 1e-3 or r['normS'] > 1e-3)])
    order['N2_order'] = bool(lo is not None and lo['isD5'] and lo['value'] >= -1e-9 and order['Lh_min'] is not None
                             and order['Lh_min'] > 0 and len(flat) >= 44)
    order['N2_kicks'] = bool(kD5 and order['kick_min'] >= order['V_D5'] - 1e-9)
    order['N2_hess'] = bool(order['hess']['ok'])
    order['no_lower_direction'] = bool(order['all_min'] >= -1e-9)
    order['N2'] = bool(order['N2_order'] and order['N2_kicks'] and order['N2_hess'] and order['no_lower_direction'])
    try:
        order['plane_scan_min'] = min(e['min'] for e in scan)
        order['plane_scan_interior_min'] = min(e['min_interior'] for e in scan)
        order['plane_scan_negative'] = sum(e['n_negative'] for e in scan)
        order['plane_arc_max'] = max(e['arc_R_to_L_max'] for e in scan)
    except Exception:
        pass
S['order_K1'] = order

# ---- the outcome word at K1
word = None; why = []
k1 = S['K1'].get('S2')
if k1 and k1.get('brief') and k1['brief'].get('adm'):
    b = k1['brief']; sh = k1['shift']
    flags = dict(N1=b['N1'], N2_hess=b['N2_hess'], N3=b['N3'], N4=b['N4'], S3_fit=b['S3'],
                 window=b['N3_window'], long_lived=b['N3_longlived'],
                 ORDER=None if order is None else order['N2'],
                 N5=None if s3 is None else s3.get('N5'), N6=None if s3 is None else s3.get('N6'))
    thr = dict(Mh_dK1=(abs(sh['Mh_dK1']['abs']), 0.1), a=(abs(sh['a']['rel']), 0.01), k=(abs(sh['k']['rel']), 0.005),
               MDelta_over_MWR=(abs(sh['six_M_over_MWR']['rel']), 0.01))
    S['K1_flags'] = flags; S['K1_thresholds'] = {k: dict(value=v[0], limit=v[1], inside=bool(v[0] < v[1]))
                                                 for k, v in thr.items()}
    missing = [k for k, v in flags.items() if v is None]
    failed = [k for k, v in flags.items() if v is False]
    over = [k for k, v in thr.items() if not v[0] < v[1]]
    if failed:
        word = 'PP-BREAK'; why = failed
    elif missing:
        word = 'UNDETERMINED (missing: %s)' % missing
    elif over:
        word = 'PP-SHIFT'; why = over
    else:
        word = 'PP-IMMATERIAL'
elif k1:
    word = 'PP-BREAK'; why = ['no admissible re-solved point']
S['word'] = word; S['why'] = why
S['S3_stored_control'] = None if s3c is None else dict(ok=s3c.get('control_ok'), cmp=s3c.get('against_stored_S3'))
S['S3_completed'] = None if s3 is None else dict(N5=s3.get('N5'), N6=s3.get('N6'), rel=s3.get('rel'),
                                                 f_need=s3.get('f_need'), f_used=s3.get('f_used'),
                                                 best=s3.get('best'), cmp=s3.get('against_stored_S3'),
                                                 frame=s3.get('frame'))
S['C1'] = None if c1 is None else dict(ok=c1['ok'], relations={k: (v['text'], v['residual']) for k, v in
                                                             c1['relations'].items()},
                                       running=c1.get('running_respects_parity'))
lines = []
P = lines.append
P('CHECK PP summary run %d' % RUN)
P('files: %s' % json.dumps(S['files']))
for nm in ('A', 'K1'):
    c0 = S[nm].get('C0')
    if c0:
        P('C0 %s: ok %s ; deviations from the stored record %s' % (nm, c0.get('ok'), json.dumps(c0.get('dev_vs_stored'))))
if c1:
    P('C1: ok %s ; relations %s ; running respects parity %s' % (c1['ok'], json.dumps(S['C1']['relations']),
                                                               c1.get('running_respects_parity')))
KEYS = ('a', 'y', 's', 'tb', 'k', 'v', 'MWR', 'B', 'Mh', 'Mh_dK1', 'long_lived', 'margin_min', 'iv_CW', 'six_M_over_MWR',
        'L_levels', 't2_c_eng', 't2_ratio', 'hess_nzero', 'hess_rankT', 'hess_lowest', 'hess_nneg', 'RG', 'fit_res', 'S3',
        'Lh_min', 'N1', 'N2_hess', 'N3', 'N4')
for nm in ('K1', 'A'):
    s1, s2 = S[nm].get('S1'), S[nm].get('S2')
    st = (s2 or s1 or {}).get('stored_brief')
    if not st:
        continue
    P('--- %s: stored | S1 (as is) | S2 (re-solved)' % nm)
    for k in KEYS:
        P('  %-16s %s | %s | %s' % (k, st.get(k), None if not s1 else s1['brief'].get(k),
                                    None if not (s2 and s2.get('brief')) else s2['brief'].get(k)))
if order:
    o = order
    P('ORDER K1: parts %s ; starts %d of %d done ; flat 44: lowest %s (%s, D5 %s side %s), D5 endpoints %d (R %d, L %d), '
      'not D5 %s' % (o['parts'], o['n_done'], o['n_starts'], o['flat_lowest']['value'], o['flat_lowest']['name'],
                     o['flat_lowest']['isD5'], o['flat_lowest']['side'], o['flat_D5'], o['flat_D5_R'], o['flat_D5_L'],
                     [(x[0], x[1]) for x in o['flat_not_D5']]))
    P('   kicks at D5: min %s all D5 %s sides %s ; at the mirror: min %s all D5 %s sides %s' % (
        o['kick_min'], o['kick_all_D5'], o['kick_sides'], o['kickL_min'], o['kickL_all_D5'], o['kickL_sides']))
    P('   mirror starts: %s' % o['mirror'])
    P('   mixed starts: %s' % [(x[0], x[1], x[2], x[3]) for x in o['mixed']])
    P('   endpoints with both triplets and a doublet non-zero: %s' % o['triple'])
    P('   lowest of all %s (%s); below -1e-9: %s ; plane scan min %s interior %s negative %s' % (
        o['all_min'], o['all_min_name'], o['below'], o.get('plane_scan_min'), o.get('plane_scan_interior_min'),
        o.get('plane_scan_negative')))
    P('   N2_order %s N2_kicks %s N2_hess %s no lower direction %s -> N2 %s' % (
        o['N2_order'], o['N2_kicks'], o['N2_hess'], o['no_lower_direction'], o['N2']))
if s3c:
    P('S3 control (stored record): %s' % json.dumps(S['S3_stored_control']))
if s3:
    P('S3 completed: N5 %s N6 %s rel %s BR %s' % (s3.get('N5'), s3.get('N6'), s3.get('rel'),
                                                 (s3.get('best') or {}).get('BR_adm')))
P('K1 flags: %s' % json.dumps(S.get('K1_flags')))
P('K1 thresholds: %s' % json.dumps(S.get('K1_thresholds')))
P('WORD: %s %s' % (word, why))
txt = '\n'.join(lines) + '\n'
print(txt)
outp.write_text(json.dumps(S, indent=1), encoding='utf-8', newline='\n')
(OUT / ('SUMMARY_run%d_output.txt' % RUN)).write_text(txt, encoding='utf-8', newline='\n')
