"""Referee of Check ST-L and Audit AA-R: integrity and labels re-derived from the stored json files alone.
Reads no SCORE_*.json, no scorer and no CLASSIFICATION_AAR file. Writes nothing but stdout.
Usage: py -3.11 ref_labels_aar.py"""
import datetime, hashlib, json, pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
ST = NOTES / 'sigma_tie_st_2026-11-24'; AAR = NOTES / 'added_items_reaudit_aar_2026-11-24'
IC = NOTES / 'inertness_checks_ic_2026-11-23'; J4 = NOTES / 'gl_joint_nt4_2026-11-11' / 'gljn4' / 'out'
MARK = b'----- marker: everything above this line is frozen -----'
WIN = (122.2, 128.2); ROOM = (123.2, 127.2)


def J(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


def mt(p):
    return datetime.datetime.fromtimestamp(pathlib.Path(p).stat().st_mtime, datetime.timezone.utc).strftime(
        '%Y-%m-%dT%H:%M:%SZ')


def inw(x, w):
    return x is not None and w[0] <= x <= w[1]


print('=' * 100); print('1. FREEZES'); print('=' * 100)
PRE = {}
for nm, d in (('STL', ST), ('AAR', AAR)):
    b = (d / f'PROTOCOL_{nm}.txt').read_bytes(); w = (d / f'FREEZE_WITNESS_{nm}.txt').read_text(encoding='utf-8')
    i = b.index(MARK); h = hashlib.sha256(b[:i]).hexdigest(); PRE[nm] = h
    after = b[i + len(MARK):]
    print(f'{nm}: prefix sha256 {h}; in witness {h in w}; CR bytes {b.count(13)}; bytes after the marker line '
          f'{after!r}; protocol mtime {mt(d / f"PROTOCOL_{nm}.txt")}; witness mtime '
          f'{mt(d / f"FREEZE_WITNESS_{nm}.txt")}; witness: {w.splitlines()[0]}')
    mx = max(len(l) for l in b.decode('utf-8').splitlines()); print(f'   longest line {mx}; non-ASCII bytes '
                                                                     f'{sum(c > 127 for c in b)}')

print(); print('=' * 100); print('2. ORDER OF EVENTS AND PROVENANCE'); print('=' * 100)
SO = ST / 'working' / 'out'; AO = AAR / 'working' / 'out'
for d, pat, drv in ((ST / 'working', 'stl_*', None), (AAR / 'working', 'aar_*', None)):
    for p in sorted(d.glob(pat), key=lambda q: q.stat().st_mtime):
        print(f'   {mt(p)}  {p.name}  ({p.stat().st_size} bytes)')
codes = {}
for nm, d, pat, drv in (('STL', SO, 'STL_*.json', ST / 'working' / 'stl_run.py'),
                        ('AAR', AO, 'AAR_*.json', AAR / 'working' / 'aar_run.py')):
    hdrv = hashlib.sha256(drv.read_bytes()).hexdigest()
    print(f'{nm}: driver sha256 now {hdrv} (mtime {mt(drv)})')
    for p in sorted(d.glob(pat), key=lambda q: J(q).get('utc', '')):
        o = J(p)
        prov = o.get('provenance') or {}
        bad = []
        for rel, hh in prov.items():
            q = NOTES.parent / rel
            if not q.exists() or hashlib.sha256(q.read_bytes()).hexdigest() != hh:
                bad.append(rel)
        utc = o.get('utc'); sec = o.get('sec')
        t_end = None
        if utc and sec is not None:
            t_end = (datetime.datetime.strptime(utc, '%Y-%m-%dT%H:%M:%SZ') + datetime.timedelta(seconds=sec)
                     ).strftime('%H:%M:%SZ')
        pf = o.get('prefix')
        print(f"   {p.name:26s} utc {utc} sec {sec} -> ends {t_end}; file mtime {mt(p)[11:]}; prefix "
              f"{'none' if pf is None else ('= frozen' if pf == PRE[nm] else 'DIFFERENT')}; code "
              f"{'= driver' if o.get('code') == hdrv else 'OTHER ' + str(o.get('code'))[:12]}; provenance "
              f"{len(prov)} files, changed since: {bad if bad else 'none'}; error {o.get('error')}")

print(); print('=' * 100); print('3. CHECK ST-L: FLAGS, OR, MARGINS (from the files)'); print('=' * 100)


def flags_of(o):
    rec = o['record']
    n3 = bool(rec.get('N3_selfcons') and inw(rec.get('Mh_dK1'), WIN) and rec.get('N3_longlived'))
    f = dict(F=bool(rec.get('N3_selfcons')), N1=bool(rec.get('N1')), N2_hess=bool(rec.get('N2_hess')), N3=n3,
             N4=bool(rec.get('N4')), parity_ok=bool(rec.get('parity_ok')))
    same = (n3 == bool(rec.get('N3'))) and all(bool(o['flags'].get(k)) == v for k, v in f.items())
    return f, same


def or_of(o, expect_idx=None):
    od = o.get('order') or {}
    rows = od.get('rows') or []
    if not rows:
        return None, 'no rows'
    vD5 = od.get('V_D5')
    low = min(rows, key=lambda z: z['value'])
    d5 = [z for z in rows if z['isD5']]; nd = [z for z in rows if not z['isD5']]
    spread = max(abs(z['value'] - vD5) for z in d5) if d5 and vD5 is not None else None
    below = [z for z in rows if vD5 is not None and z['value'] < vD5 - 1e-9]
    idx = sorted(z['i'] for z in rows)
    okidx = None if expect_idx is None else (idx == expect_idx)
    OR = bool(low['isD5'] and not below)
    return OR, dict(n=len(rows), nD5=len(d5), V_D5=vD5, D5_spread=spread, lowest_nonD5=(min(z['value'] for z in nd)
                    if nd else None), gap=((min(z['value'] for z in nd) - vD5) if nd and vD5 is not None else None),
                    idx_ok=okidx, first_stops=sum('first_stop' in z for z in rows), conv=od.get('conv'),
                    n_starts=od.get('n_starts'))


def standing_of(m):
    """m = the margin3 dict. N3R rebuilt from its V entries; the scale row against the window."""
    V = m['V']; n04 = ('V0', 'V1', 'V2', 'V3'); n47 = ('V4', 'V5', 'V6', 'V7')
    have = all(k in V and V[k].get('Mh') is not None and V[k].get('usable') for k in n04 + n47)
    inner = all(k in V and V[k].get('usable') and inw(V[k].get('Mh'), ROOM) and V[k].get('long_lived') for k in n04)
    outer = all(k in V and inw(V[k].get('Mh'), WIN) and V[k].get('long_lived') for k in n47)
    n3r = bool(have and inner and outer)
    row = [q['Mh_B_mu'] for q in m['scale']]
    row_in = all(inw(x, WIN) for x in row)
    worst_in = min(min(V[k]['Mh'] - ROOM[0], ROOM[1] - V[k]['Mh']) for k in n04 if V[k].get('Mh') is not None)
    worst_out = min(min(V[k]['Mh'] - WIN[0], WIN[1] - V[k]['Mh']) for k in n47 if V[k].get('Mh') is not None)
    worst_row = min(min(x - WIN[0], WIN[1] - x) for x in row)
    return dict(N3R=n3r, defined=bool(have), inner=bool(inner), outer=bool(outer), row_in=bool(row_in),
                V={k: (None if V[k].get('Mh') is None else round(V[k]['Mh'], 4)) for k in n04 + n47},
                unusable=[k for k in n04 + n47 if not V[k].get('usable')],
                not_ll=[k for k in n04 + n47 if not V[k].get('long_lived')],
                row=[round(x, 4) for x in row], margin_inner=worst_in, margin_outer=worst_out,
                margin_row=worst_row, same_as_stored=(n3r == bool(m.get('N3R'))),
                x=[q['x'] for q in m['scale']])


STL = {}
for tag, mtag, full in (('L03', 'M03', True), ('L055', 'M055', False), ('L17', 'M17', False), ('L3', 'M3', True)):
    o = J(SO / f'STL_{tag}.json'); m = J(SO / f'STL_{mtag}.json')
    f, same = flags_of(o)
    OR, od = or_of(o, list(range(103)) if full else list(range(0, 103, 4)))
    sd = standing_of(m['margin'])
    rec = o['record']; dk = rec.get('dk1') or {}
    same_pt = (abs(m['margin']['V']['V0']['Mh'] - o['Mh_dK1']), abs(m['margin']['k'] - o['k']),
               abs(m['margin']['a'] - o['boundary']['a']))
    six = all(f.values()); PASS = bool(six and OR); standing = bool(PASS and sd['N3R'] and sd['row_in'])
    STL[tag] = dict(PASS=PASS, six=six, OR=OR, standing=standing, sd=sd, Mh=o['Mh_dK1'], k=o['k'], conv=o['conv'])
    print(f"{tag}: spec {o['spec']} a {o['boundary']['a']:.8f} y {o['boundary']['y']:.8f} "
          f"s {o['boundary']['s']:.8f}; "
          f"continuation steps {len(o['continuation'])} (failed {sum('fail' in q for q in o['continuation'])})")
    print(f"   M_h dK1 {o['Mh_dK1']:.6f} without {o['Mh']:.6f} k {o['k']:.6f} conv {o['conv']} tb {o['tb']:.5f} E_ud "
          f"{o['E_ud']:.7f} (iv) {o['iv']:+.5f} dK1/K {dk.get('dK1_over_K')} M_i {o['M_i']}")
    print(f"   flags {f} (equal to the stored flags and N3 rebuilt: {same}); OR {OR} {od}")
    print(f"   margin (same point: dV0 {same_pt[0]:.1e} dk {same_pt[1]:.1e} da {same_pt[2]:.1e}): N3R {sd['N3R']} "
          f"(defined {sd['defined']} inner {sd['inner']} outer {sd['outer']}; = stored {sd['same_as_stored']}) "
          f"unusable {sd['unusable']} not long-lived {sd['not_ll']}")
    print(f"   V {sd['V']}")
    print(f"   scale row B(mu') {sd['row']} inside {sd['row_in']}; margins: inner {sd['margin_inner']:+.4f} outer "
          f"{sd['margin_outer']:+.4f} row {sd['margin_row']:+.4f}")
    print(f"   -> PASS {PASS}; HAS K1'S STANDING {standing}; stored PASS {o.get('PASS')} STANDING "
          f"{m.get('STANDING')}")
print('I1 INERT-BY-FLAGS:', all(v['PASS'] for v in STL.values()), '; I1 INERT-WITH-STANDING:',
      all(v['standing'] for v in STL.values()))
q = {t: STL[t] for t in STL}
print('Predictions of PROTOCOL_STL s.4 (my scoring):')
print('  Q1 six flags at all four:', all(v['six'] for v in q.values()))
print('  Q2 OR at L03 and L3:', bool(q['L03']['OR'] and q['L3']['OR']))
print('  Q3 L055 in [125.2,126.2] and L17 in [123.8,124.6]:', 125.2 <= q['L055']['Mh'] <= 126.2
      and 123.8 <= q['L17']['Mh'] <= 124.6, q['L055']['Mh'], q['L17']['Mh'])
r3 = q['L3']['sd']
print('  Q4 L3 lacks standing, row leaves the window at 0.5 m_R:', (not q['L3']['standing'])
      and not inw(r3['row'][0], WIN), r3['row'][0])
print('  Q5 L03 has standing:', q['L03']['standing'])
print('  Q6 INERT-WITH-STANDING:', all(v['standing'] for v in q.values()))
print('  Q7 L3 EXT and L03 M1:', q['L3']['conv'] == 'EXT' and q['L03']['conv'] == 'M1',
      {t: q[t]['conv'] for t in q})
for c in ('C1', 'C2', 'C3', 'C4'):
    for suf in ('', '_firstdriver'):
        o = J(SO / f'STL_{c}{suf}.json')
        keep = {k: o[k] for k in ('dMh', 'dk', 'flags', 'flags_stored', 'dev', 'dV', 'dScale', 'N3R', 'N3R_stored')
                if k in o}
        if c == 'C4':
            keep = [q_['dev'] for q_ in o['rows']]
        print(f"  STL_{c}{suf}: PASS {o.get('PASS')} utc {o.get('utc')} code {o.get('code')[:12]} {keep}")

print(); print('=' * 100); print('4. AUDIT AA-R: THE ROWS OF s.5 (from the files)'); print('=' * 100)
AARJ = {}
for tag in ('C1', 'E070', 'E080', 'E100', 'E110', 'E125', 'E140', 'KE03', 'KE3', 'O1', 'T2c', 'T1b'):
    o = J(AO / f'AAR_{tag}.json')
    sd = standing_of(o['margin'])
    same = bool(o['dV0'] <= 1e-6 and o['dk'] <= 1e-9)
    AARJ[tag] = dict(sd=sd, same=same, standing_rows=bool(same and sd['N3R'] and sd['row_in']))
    print(f"{tag}: src {o['src']}; same point {same} (dV0 {o['dV0']:.1e}, dk {o['dk']:.1e}); N3R {sd['N3R']} "
          f"(defined "
          f"{sd['defined']} inner {sd['inner']} outer {sd['outer']}; = stored {sd['same_as_stored']}); unusable "
          f"{sd['unusable']}; not long-lived {sd['not_ll']}")
    print(f"   V {sd['V']}")
    print(f"   row {sd['row']} inside {sd['row_in']}; margins inner {sd['margin_inner']:+.4f} outer "
          f"{sd['margin_outer']:+.4f} row {sd['margin_row']:+.4f} -> rows give standing {AARJ[tag]['standing_rows']}"
          f" (stored STANDING_ROWS {o.get('STANDING_ROWS')})")
    if tag == 'C1':
        print(f"   C1: dV {max(o['dV'].values()):.1e} dScale {max(o['dScale']):.1e} PASS {o.get('PASS')}")

print(); print('=' * 100); print('5. THE SEVEN FLAGS AT THE OTHER STORED VARIANTS'); print('=' * 100)
STE = {}
for tag, full in (('E070', True), ('E080', False), ('E100', True), ('E110', False), ('E125', False), ('E140', True),
                  ('KE03', True), ('KE3', True)):
    o = J(SO / f'STE_{tag}.json'); f, same = flags_of(o)
    OR, od = or_of(o, list(range(103)) if full else list(range(0, 103, 4)))
    STE[tag] = dict(PASS=bool(all(f.values()) and OR), Mh=o['Mh_dK1'], k=o['k'])
    print(f"STE_{tag}: M_h {o['Mh_dK1']:.4f} k {o['k']:.4f} six {all(f.values())} (same {same}) OR {OR} n "
          f"{od['n']} gap {od['gap']} conv {od['conv']} idx_ok {od['idx_ok']} -> PASS {STE[tag]['PASS']}")
ICV = {}
for p in sorted((IC / 'working' / 'out').glob('IC_*.json')):
    tag = p.stem[3:]
    if tag.startswith('C'):
        continue
    o = J(p); f, same = flags_of(o); OR, od = or_of(o)
    ICV[tag] = dict(PASS=bool(all(f.values()) and OR), Mh=o['Mh_dK1'], k=o['k'])
    print(f"IC_{tag}: M_h {o['Mh_dK1']:.4f} k {o['k']:.5f} six {all(f.values())} (same {same}) OR {OR} n {od['n']} "
          f"gap {od['gap']} -> PASS {ICV[tag]['PASS']}")
STW = {}
for tag in ('W070', 'W080', 'W110', 'W125', 'W140', 'T1'):
    o = J(SO / f'ST_{tag}.json'); f, same = flags_of(o)
    OR, od = or_of(o) if o.get('order', {}).get('rows') else (None, {})
    STW[tag] = dict(six=all(f.values()), OR=OR, f=f, Mh=o['Mh_dK1'], k=o['k'])
    print(f"ST_{tag}: spec {o.get('spec')} M_h {o['Mh_dK1']:.4f} k {o['k']:.4f} flags {f} OR {OR}")

print(); print('=' * 100); print('6. MY CLASSIFICATION (PROTOCOL_AAR s.1-s.4; four cells)'); print('=' * 100)
# R-FLAGS: the seven flags at every sampled value (frozen evidence, with ORDER).
# R-STANDING: R-FLAGS and every sampled variant has K1's standing (pass, N3R true, row inside).
i1_aa_flags = all(v['PASS'] for v in STL.values())
i1_aa_stand = all(v['standing'] for v in STL.values())
i1_re_flags = STE['KE03']['PASS'] and STE['KE3']['PASS']
i1_re_stand = i1_re_flags and AARJ['KE03']['standing_rows'] and AARJ['KE3']['standing_rows']
q_aa_flags = all(STW[t]['six'] and STW[t]['OR'] for t in STW)          # the W points have no ORDER
q_aa_six = {t: STW[t]['six'] for t in STW}
q_re = ('E070', 'E080', 'E100', 'E110', 'E125', 'E140')
q_re_flags = all(STE[t]['PASS'] for t in q_re)
q_re_stand = q_re_flags and all(AARJ[t]['standing_rows'] for t in q_re)
d2_flags = ICV['O1']['PASS']; d2_stand = d2_flags and AARJ['O1']['standing_rows']
d3_tags = ('T1', 'T1b', 'T2', 'T2b', 'T2c', 'T3', 'T4', 'T4b')
d3_flags = all(ICV[t]['PASS'] for t in d3_tags)
d3_stand = d3_flags and AARJ['T2c']['standing_rows'] and AARJ['T1b']['standing_rows']
print('I1: AA list R-FLAGS', i1_aa_flags, '| AA list R-STANDING', i1_aa_stand, '| restated R-FLAGS', i1_re_flags,
      '| restated R-STANDING', i1_re_stand)
print('q : AA list: six flags per W point', q_aa_six, '; ORDER present at all:', q_aa_flags,
      '| restated R-FLAGS', q_re_flags, '| restated R-STANDING', q_re_stand)
print('D2: R-FLAGS', d2_flags, '| R-STANDING (O1)', d2_stand)
print('D3: R-FLAGS', d3_flags, '| R-STANDING (T2c, T1b)', d3_stand,
      {t: AARJ[t]['standing_rows'] for t in ('T2c', 'T1b')})
cells = {}
for lst in ('AA', 'RE'):
    for rd in ('FLAGS', 'STANDING'):
        c = dict(pF='C', portals='X', PQ_lever='X', D1='D', D4='C')
        if lst == 'AA':
            c['I1'] = 'R' if (i1_aa_flags if rd == 'FLAGS' else i1_aa_stand) else 'C'
            c['q'] = 'R' if (q_aa_flags if rd == 'FLAGS' else False) else 'C'
            c['D2'] = 'R' if (d2_flags if rd == 'FLAGS' else d2_stand) else 'C'
            c['D3'] = 'R' if (d3_flags if rd == 'FLAGS' else d3_stand) else 'C'
        else:
            c['I1'] = 'R' if (i1_re_flags if rd == 'FLAGS' else i1_re_stand) else 'C'
            c['q'] = 'R' if (q_re_flags if rd == 'FLAGS' else q_re_stand) else 'C'
            c['D2'] = 'R' if (d2_flags if rd == 'FLAGS' else d2_stand) else 'C'
            c['D3'] = 'R'                                 # carried (s.2), on both readings
        c['T_hard'] = sum(v in ('C', 'X', 'D') for v in c.values())
        cells[(lst, rd)] = c
        print(f'cell ({lst}, R-{rd}):', c)
print('largest sub-range with standing: q restated:', {t: AARJ[t]['standing_rows'] for t in q_re}, '; I1 AA list:',
      {t: STL[t]['standing'] for t in STL}, '; I1 restated:', {t: AARJ[t]['standing_rows'] for t in ('KE03', 'KE3')})
