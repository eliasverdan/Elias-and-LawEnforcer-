"""Referee of Check ST-E: integrity and the labels / predictions re-derived from out/STE_*.json (no engine import;
does not import ste_score.py). Usage: py -3.11 ref_labels_ste.py"""
import datetime, hashlib, json, pathlib, re
HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE.parent; ST = WORK.parent; OUT = WORK / 'out'; NOTES = ST.parent
MARK = b'----- marker: everything above this line is frozen -----'
sha = lambda p: hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()
utc = lambda s: datetime.datetime.strptime(s, '%Y-%m-%dT%H:%M:%SZ').replace(tzinfo=datetime.timezone.utc)
mt = lambda p: datetime.datetime.fromtimestamp(pathlib.Path(p).stat().st_mtime, datetime.timezone.utc)

print('=== 1. INTEGRITY')
b = (ST / 'PROTOCOL_STE.txt').read_bytes()
h = hashlib.sha256(b[:b.index(MARK)]).hexdigest()
w = (ST / 'FREEZE_WITNESS_STE.txt').read_text(encoding='utf-8')
tf = utc(re.search(r'frozen at (\S+)', w).group(1))
print('prefix sha256', h, '| in witness:', h in w, '| CR bytes:', b.count(b'\r'), '| bytes after the marker line:',
      len(b[b.index(MARK) + len(MARK):].strip()))
print('freeze', tf.isoformat(), '| mtime PROTOCOL', mt(ST / 'PROTOCOL_STE.txt').isoformat(), '| witness',
      mt(ST / 'FREEZE_WITNESS_STE.txt').isoformat())
for f in ('ste_run.py', 'ste_score.py', 'ste_controls_run1_output.txt', 'ste_score_run1_output.txt'):
    print(f'  mtime {f}: {mt(WORK / f).isoformat()}')
print('  mtime DEVIATIONS_STE:', mt(ST / 'DEVIATIONS_STE.txt').isoformat(), '| NOTE.md', mt(ST / 'NOTE.md').isoformat())
code_disk = sha(WORK / 'ste_run.py')
print('ste_run.py sha256 on disk', code_disk)
D = {}
for f in sorted(OUT.glob('STE_*.json')):
    n = f.stem[4:]; d = json.loads(f.read_text(encoding='utf-8')); D[n] = d
    t0 = utc(d['utc']); end = t0 + datetime.timedelta(seconds=d['sec'])
    prov_bad = [k for k, v in d['provenance'].items() if (NOTES.parent / k).exists() and sha(NOTES.parent / k) != v]
    prov_missing = [k for k in d['provenance'] if not (NOTES.parent / k).exists()]
    print(f"  {n:6s} utc {d['utc']} {'AFTER ' if t0 > tf else 'BEFORE'} the freeze | sec {d['sec']:8.1f} -> end "
          f"{end.strftime('%H:%M:%S')} mtime {mt(f).strftime('%H:%M:%S')} (diff {(mt(f) - end).total_seconds():+.0f} s) | "
          f"prefix {'ok' if d.get('prefix') == h else d.get('prefix')} | code "
          f"{'ok' if d['code'] == code_disk else 'DIFFERS'} | provenance: {len(d['provenance'])} files, changed since "
          f"{prov_bad}, missing {prov_missing} | error {d.get('error')}")
print('one provenance set in all outputs:', len({json.dumps(d['provenance'], sort_keys=True) for d in D.values()}) == 1)
print('logs (UTC clock times, gaps above 15 min, restarts):')
for f in sorted(WORK.glob('ste_run_*_run1_output.txt')) + [WORK / 'ste_controls_run1_output.txt']:
    L = f.read_text(encoding='utf-8').splitlines()
    ts = []
    for ln in L:
        m = re.match(r'(\d\d):(\d\d):(\d\d) ', ln)
        if m:
            ts.append(int(m.group(1)) * 3600 + int(m.group(2)) * 60 + int(m.group(3)))
    gaps = [(L[i][:8], L[i + 1][:8], ts[i + 1] - ts[i]) for i in range(len(ts) - 1) if ts[i + 1] - ts[i] > 900]
    back = sum(1 for i in range(len(ts) - 1) if ts[i + 1] < ts[i])
    ncont = sum('continuation:' in ln for ln in L); nend = sum(ln[9:].startswith('===') for ln in L)
    nexist = sum('exists' in ln for ln in L); nerr = sum('ERROR' in ln or 'Traceback' in ln for ln in L)
    idx = [int(m.group(1)) for ln in L for m in [re.search(r'\[\s*(\d+)\] ', ln)] if m]
    names = [m.group(1) for ln in L for m in [re.search(r'=== (\w+):', ln)] if m]
    print(f'  {f.name}: {len(L)} lines, first {L[0][:8]} last {L[-1][:8]}, clock going back {back}, gaps {gaps}, '
          f'continuation lines {ncont}, "===" lines {nend} {names}, "exists" {nexist}, errors {nerr}, ORDER rows {len(idx)}, '
          f'stderr bytes {(f.parent / f.name.replace("output", "stderr")).stat().st_size}')

print('\n=== 2. LABELS AND PREDICTIONS (re-derived)')
WIN = (122.2, 128.2)
K1 = json.loads((NOTES / 'gl_joint_nt4_2026-11-11' / 'gljn4' / 'out' / 'S2_c1_it1.json').read_text(encoding='utf-8'))
MH_K1 = K1['final']['Mh_dK1']; ET = K1['final']['lowE']['E'][0][1]
print('K1 stored: M_h dK1', MH_K1, 'M_h', K1['final']['Mh'], 'E_ud', repr(ET), 'k', K1['final']['MWR_over_mR'],
      'dK1/K', K1['final']['dk1']['dK1_over_K'], 'C2 M_h dK1', D['C2'].get('brief', '')[:0])
# Check ST's held-direction values, from its files
H = {}
for f in sorted(OUT.glob('ST_*.json')):
    d = json.loads(f.read_text(encoding='utf-8')); sp = d.get('spec') or {}
    if d.get('Mh_dK1') is not None and sp:
        H[f.stem] = (sp.get('lA'), sp.get('pF'), sp.get('pS'), d['Mh_dK1'], d.get('Mh'), d.get('Enorm'), d.get('k'))
for k, v in H.items():
    print('  Check ST', k, v)
MAP = [('E070', 0.7), ('E080', 0.8), ('E100', 1.0), ('E110', 1.1), ('E125', 1.25), ('E140', 1.4)]
ALLV = [n for n, _ in MAP] + ['KE03', 'KE3', 'FE020', 'FE045']
res = {}
print('variant  pS/spec          t84        b84/b86    a        y        s         tb      k        (iv)     M3e13  '
      'Mh_dK1      Mh        dK1/K    dK1(GeV)  hess_low  conv six OR n lowest-nonD5 - V_D5  nD5ends V_D5')
for n in ALLV:
    d = D[n]; rec = d['record']; sp = d['spec']
    six = dict(F=bool(rec.get('N3_selfcons')), N1=bool(rec.get('N1')), N2_hess=bool(rec.get('N2_hess')),
               N3=bool(rec.get('N3')), N4=bool(rec.get('N4')), parity_ok=bool(rec.get('parity_ok')))
    # N3 recomputed from its parts; the window from the number
    n3 = bool(rec['N3_selfcons'] and WIN[0] <= rec['Mh_dK1'] <= WIN[1] and rec['dk1']['long_lived'])
    assert n3 == six['N3'], n
    eud = rec['lowE']['E'][0][1]
    sixok = all(six.values()) and abs(eud - ET) <= 1e-9
    o = d.get('order') or {}; rows = o.get('rows') or []
    OR = None; nd = None; nD5 = None; lowest = None
    if rows:
        lowest = min(rows, key=lambda z: z['value']); OR = bool(lowest['isD5'])
        ndv = [z['value'] for z in rows if not z['isD5']]; nd = min(ndv) if ndv else None
        nD5 = sum(z['isD5'] for z in rows)
        exp_idx = list(range(103)) if n in ('E070', 'E100', 'E140', 'KE03', 'KE3') else list(range(0, 103, 4))
        assert [z['i'] for z in rows] == exp_idx, (n, 'ORDER indices')
        assert o['n_starts'] == 103 and not any('first_stop' in z for z in rows)
        # a D5 end must sit at V_D5 (to 1e-9); a non-D5 end below V_D5 + 1e-9 would be a failure of OR
        assert all(abs(z['value'] - o['V_D5']) < 1e-9 for z in rows if z['isD5']), (n, 'D5 ends not at V_D5')
        assert not any(z['value'] < o['V_D5'] - 1e-9 for z in rows), n
    PASS = (bool(sixok and OR) if n[0] in 'EK' else None)
    assert d['flags'] == dict(six, **({'OR': OR} if n[0] in 'EK' else {})), (n, d['flags'], six, OR)
    assert d.get('PASS') == PASS and d['FLAGS_HOLD'] == sixok, n
    dk = rec['dk1']; mj = rec['majorana']['M']
    res[n] = dict(six=sixok, OR=OR, PASS=PASS, Mh=rec['Mh_dK1'], Mh0=rec['Mh'], k=rec['MWR_over_mR'])
    print(f"{n:6s} ({sp['lA']}, {sp['pF']}, {sp['pS']}) {d['boundary']['t84']:.6f} {d['b84_over_b86']:.6f} "
          f"{d['boundary']['a']:.5f} {d['boundary']['y']:.5f} {d['boundary']['s']:.6f} {rec['lowE']['tb']:.4f} "
          f"{rec['MWR_over_mR']:.4f} {rec['iv_full']['CW']:+.4f} {mj[2] / 1e13:.3f} {rec['Mh_dK1']:.4f} {rec['Mh']:.4f} "
          f"{dk['dK1_over_K']:+.4f} {rec['Mh_dK1'] - rec['Mh']:+.3f} {rec['hess']['lowest_nonzero']:.5f} {rec['conv']} "
          f"{sixok} {OR} {len(rows)} {None if nd is None else round(nd - o['V_D5'], 6)} {nD5} "
          f"{None if not rows else '%.3e' % o['V_D5']} resid {max(abs(q) for q in d['solve']['resid']):.1e} "
          f"dE {abs(eud - ET):.1e} path {len(d['continuation'])}")
    print(f"        E(m_R) {rec['lowE']['E']} |E| {rec['lowE']['Enorm']:.9f} Lh_min {rec['base'].get('Lh_min'):.5f} "
          f"band {rec['base'].get('band')} long-lived {dk['long_lived']} margin {dk['stability']['margin_min']:.4f} "
          f"K {rec['base']['match']['K']:.6f} dK1 {dk['dK1']:+.3e} B {rec['base']['GW']['B']:.4e} lam_mR "
          f"{rec['base']['match']['lam_mR']:+.5f} lam_dK1 {dk['lam_dK1']:+.5f} six/MWR "
          f"{rec['L_levels']['six_M_over_MWR']:.4f} M_i {['%.3e' % q for q in mj]}")
pts = [(ps, res[n]['Mh']) for n, ps in MAP]
dev = max(abs(m - 124.754) for _, m in pts); dev2 = max(abs(m - MH_K1) for _, m in pts)
allm = [m for _, m in pts] + [MH_K1]; span = max(allm) - min(allm)
hv = {0.9: MH_K1}
for k, v in H.items():
    if v[0] == 1.0 and v[1] == 0.3 and k.startswith(('ST_W', 'ST_T1')):
        hv[v[2]] = v[3]
print('held-direction values used:', sorted(hv.items()))
spanH = max(hv.values()) - min(hv.values())
lever = 'MIXING-ABSORBS' if dev <= 0.5 else ('MIXING-REDUCES' if span <= 0.5 * spanH else 'MIXING-KEEPS')
print(f'max |M_h - 124.754| {dev:.4f} (against the stored K1 {dev2:.4f}); span with K1 {span:.4f}; reference span '
      f'{spanH:.4f} over {len(hv)} points; ratio {span / spanH:.4f} -> {lever}')
m0 = [res[n]['Mh0'] for n, _ in MAP] + [K1['final']['Mh']]
print(f'without dK1: span {max(m0) - min(m0):.4f} (from {min(m0):.4f} to {max(m0):.4f})')
PS = all(res[n]['PASS'] for n, _ in MAP); LN = bool(res['KE03']['PASS'] and res['KE3']['PASS'])
print('pS INERT-AT-FIXED-MIXING', PS, '| LAMBDA_N INERT-AT-FIXED-MIXING', LN)
Q = dict(Q1=lever == 'MIXING-REDUCES', Q2=lever == 'MIXING-ABSORBS',
         Q3=all(124.4 <= res[n]['Mh'] <= 125.9 for n in ('E080', 'E110', 'E125')), Q4=PS,
         Q5=bool(126.3 <= res['KE03']['Mh'] <= 127.6 and 123.2 <= res['KE3']['Mh'] <= 124.2), Q6=LN,
         Q7=all(res[n]['six'] and abs(res[n]['Mh'] - 124.754) <= 1.5 for n in ('FE020', 'FE045')))
print('predictions', Q)
S = json.loads((OUT / 'SCORE_STE.json').read_text(encoding='utf-8'))
print('SCORE_STE: lever', S['LEVER'], S['max_dev_from_K1'], S['span'], S['span_H'], S['PS_INERT_AT_FIXED_MIXING'],
      S['LAMBDA_N_INERT_AT_FIXED_MIXING'], S['predictions'], '| equal predictions:', S['predictions'] == Q)
print('SCORE inputs unchanged:', all(sha(OUT / k) == v for k, v in S['inputs'].items()), len(S['inputs']))
print('\n=== 3. derived numbers for the note')
import math
for n, lab in (('FE020', 0.2), ('FE045', 0.45)):
    print(f"  pF {lab}: M_h - K1 {res[n]['Mh'] - MH_K1:+.3f}; per unit ln pF {(res[n]['Mh'] - MH_K1) / math.log(lab / 0.3):+.3f}; "
          f"window distance {min(res[n]['Mh'] - WIN[0], WIN[1] - res[n]['Mh']):+.3f}")
x = math.log(0.3) + (WIN[0] - MH_K1) / (res['FE045']['Mh'] - MH_K1) * math.log(0.45 / 0.3)
print('  pF where the lower window edge is met (linear in ln pF between 0.3 and 0.45):', math.exp(x))
print(f"  lambda_N: KE03 - K1 {res['KE03']['Mh'] - MH_K1:+.3f}, KE3 - K1 {res['KE3']['Mh'] - MH_K1:+.3f}, KE03 - KE3 "
      f"{res['KE03']['Mh'] - res['KE3']['Mh']:.3f}; margins {WIN[1] - res['KE03']['Mh']:.3f}, {res['KE3']['Mh'] - WIN[0]:.3f}")
print('  k ratio E140 / E070', res['E140']['k'] / res['E070']['k'], '| M3 ratio',
      D['E140']['record']['majorana']['M'][2] / D['E070']['record']['majorana']['M'][2], '| M3 vs K1:',
      [D[n]['record']['majorana']['M'][2] / K1['final']['majorana']['M'][2] - 1 for n in ('E070', 'E140', 'KE03', 'KE3')])
print('  1.7 - k(E140) =', 1.7 - res['E140']['k'], '=', (1.7 - res['E140']['k']) / 1.7 * 100, '% of 1.7')
for n in ('E100',):
    rows = D[n]['order']['rows']
    print('  E100: D5 ends', sum(z['isD5'] for z in rows), 'of', len(rows))
