"""GL-HR analysis (protocol s.3.4-4): per boundary margins of C1-C4, feasible points, least-violating boundaries."""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glhr_lib as RL
HASH = RL.assert_frozen()
MR = RL.MR; T = RL.LAM_TARGET

recs = {}
for fn in sorted((HERE / 'out').glob('run_w*.jsonl')):
    for ln in fn.read_text(encoding='utf-8').splitlines():
        r = json.loads(ln); recs[r['idx']] = r


def summarise(r):
    s = dict(idx=r['idx'], family=r['family'], params=r['params'], status=r['status'])
    if r['status'] != 'done':
        s['fails'] = ['C3(S4/line)']; s['feasible'] = False; s['cheap_two_field_closest'] = None; s['C1'] = None; s['C2'] = s['C3'] = s['C4'] = False; return s
    row = [x for x in r['line'] if x['adm'] and abs(x['y'] - 0.8) < 1e-9]
    row = row[0] if row else next(x for x in r['line'] if x['adm'])
    s['B'] = row['B']; s['MWR_over_mR'] = None if not row['MWR'] else row['MWR'] / MR
    s['C2'] = bool(row['B'] and row['B'] > 0 and row['MWR'] and 0.6 <= row['MWR'] / MR <= 1.7)
    best_S1 = -1e9; best_tf = None; Dii = []; phi_u = []; sig_d0 = []; tf_S1 = []
    for sig, cur in r['curve'].items():
        for c in cur:
            Dii.append(c['Delta_ii']); phi_u.append(c['phi_u0']); sig_d0.append(c['sig_d0'])
            g = c.get('G')
            if g and g['Enorm'] <= 0.01:
                best_S1 = max(best_S1, g['S1_margin'])
            if g and g['two_field'] is not None:
                if best_tf is None or abs(g['two_field'] - T) < abs(best_tf - T):
                    best_tf = g['two_field']
                if g['S1_margin'] > 0 and g['Enorm'] <= 0.01:
                    tf_S1.append(g['two_field'])
    s['S1_margin_max_G'] = best_S1 if best_S1 > -1e9 else None
    s['Delta_ii_range'] = [min(Dii), max(Dii)] if Dii else None
    s['phi_u0_range'] = [min(phi_u), max(phi_u)] if phi_u else None
    s['sig_d0_range'] = [min(sig_d0), max(sig_d0)] if sig_d0 else None
    s['cheap_two_field_closest'] = best_tf
    s['cheap_two_field_S1_range'] = [min(tf_S1), max(tf_S1)] if tf_S1 else None
    ch = r.get('chains', [])
    s['chains'] = [dict(model=c['model'], sig=c['sig'], y=c['y'], s=c['s'], tanb=c.get('tanb'), sc=c.get('self_consistent'),
                        S1=c.get('S1'), S1m=c.get('S1_margin'), S2=c.get('S2'), S3=c.get('S3'), ORDER=c.get('ORDER'),
                        band=c.get('band'), MWR=c.get('MWR_over_mR'), lam_mR=(c.get('match') or {}).get('lam_mR'),
                        two_field=(c.get('match') or {}).get('two_field'), Mh=(c.get('match') or {}).get('Mh'),
                        stab=(c.get('match') or {}).get('stability'), C4=c.get('C4'), adm=c.get('admissible'),
                        iv=(c.get('iv') or {}).get('Delta_iv_CW')) for c in ch]
    order = r.get('ORDER_multistart') or next((c['ORDER'] for c in ch if c.get('ORDER')), None)
    s['ORDER'] = order
    C1 = None if order is None else bool(order.get('isD5') and order.get('minV', -1) >= -1e-9 and order.get('Lh_min', 1) > 0)
    s['C1'] = C1
    C3 = any(c.get('self_consistent') for c in ch) or (s['S1_margin_max_G'] is not None and s['S1_margin_max_G'] > 0)
    s['C3'] = bool(C3)
    C4 = any(c.get('C4') for c in ch)
    s['C4_proxy_label'] = 'chainless: two-field at C3-valid (S1>0, |E|<=0.01) screen points within 0.006 of target'
    if not ch:
        C4 = bool(tf_S1) and min(abs(x - T) for x in tf_S1) < 0.006
    s['C4'] = bool(C4)
    s['fails'] = [n for n, v in (('C1', C1), ('C2', s['C2']), ('C3', s['C3']), ('C4', s['C4'])) if v is False]
    s['feasible'] = any(c.get('admissible') for c in ch)
    return s


S = [summarise(recs[i]) for i in sorted(recs)]
out = dict(hash=HASH, n=len(S), families={})
for fam in ('L0', 'L1'):
    F = [s for s in S if s['family'] == fam]
    if not F:
        continue
    feas = [s for s in F if s['feasible']]
    cnt = {}
    for s in F:
        for f in s['fails']:
            cnt[f] = cnt.get(f, 0) + 1
    lv = sorted(F, key=lambda s: (len(s['fails']), abs((s['cheap_two_field_closest'] or 9) - T)))[:6]
    mh = [c['Mh'] for s in feas for c in s['chains'] if c['adm']]
    out['families'][fam] = dict(n=len(F), feasible=len(feas), Mh_range=[min(mh), max(mh)] if mh else None,
                                fail_counts=cnt, least_violating=lv,
                                n_C3_ok=sum(s['C3'] for s in F), n_C2_ok=sum(s['C2'] for s in F),
                                n_C1_ok=sum(1 for s in F if s['C1']), n_C1_tested=sum(1 for s in F if s['C1'] is not None))
    print(fam, json.dumps({k: v for k, v in out['families'][fam].items() if k != 'least_violating'}))
    for s in lv:
        print('  LV', s['idx'], s['params'], s['fails'], 'S1max', s.get('S1_margin_max_G'), 'tf', s['cheap_two_field_closest'],
              'MWR', s.get('MWR_over_mR'), 'chains', [(c['model'], c['sig'], c['sc'], c['Mh'], c['adm']) for c in s.get('chains', [])])
out['all'] = S
json.dump(RL.L.clean(out), open(HERE / 'glhr_analysis.json', 'w'), indent=1)
print('records', len(S))
