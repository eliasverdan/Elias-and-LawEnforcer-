"""Referee of Check ST-E: my recomputed points (out/REFSTE_*.json) against the check's (../out/STE_*.json), the scan
of E_ud(t) and my ORDER rows. No engine. Usage: py -3.11 ref_compare_ste.py"""
import collections, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'out'; STOUT = HERE.parent / 'out'
for f in sorted(OUT.glob('REFSTE_*.json')):
    d = json.loads(f.read_text(encoding='utf-8')); tag = d['tag']
    print(f"== {tag} {d['spec']} dial {d['dial']}")
    print('   scan t: E_ud - target (a):  ' + '  '.join(
        f"{q['t']:.2f}: fail" if q.get('fail') else f"{q['t']:.2f}: {q['g']:+.4e} ({q['a']:.3f})" for q in d['scan']))
    g = [q['g'] for q in d['scan'] if not q.get('fail')]
    print('   monotone in t:', all(b > a for a, b in zip(g[:-1], g[1:])), '| sign changes:',
          sum(a * b < 0 for a, b in zip(g[:-1], g[1:])), '| roots found:', len(d.get('roots_nested', [])))
    if not d.get('roots_nested'):
        continue
    rt = d['roots_nested'][0]
    cname = tag[:4] if tag.startswith(('E', 'K')) else tag
    cname = 'KE03' if tag.startswith('KE03') else tag[:4]
    c = json.loads((STOUT / f'STE_{cname}.json').read_text(encoding='utf-8'))
    if d['dial'] == 84:
        b = c['boundary']
        print(f"   nested root: t {rt['t']!r} a {rt['a']!r} y {rt['y']!r} s {rt['s']!r}; max |resid| "
              f"{max(abs(x) for x in rt['resid']):.1e}")
        print(f"   minus the check's: dt {rt['t'] - b['t84']:+.1e} da {rt['a'] - b['a']:+.1e} dy {rt['y'] - b['y']:+.1e} "
              f"ds {rt['s'] - b['s']:+.1e}")
    else:
        b = c['boundary']
        print(f"   nested root (dial {d['dial']}): t {rt['t']:.10f} a {rt['a']:.10f} y {rt['y']:.10f} s {rt['s']:.10f}; "
              f"a * t = {rt['a'] * rt['t']:.10f} against the check's a = {b['a']:.10f}; 1/t = {1 / rt['t']:.8f} against "
              f"t84 = {b['t84']:.8f}; dy {rt['y'] - b['y']:+.1e}")
    for q in d.get('lm', []):
        print(f"   lm from {[round(x, 4) for x in q['start']]}: resid {q['resid']:.1e}, max dev from nested "
              f"{max(abs(x) for x in q['dev_from_nested']):.1e} ({q['nev']} evaluations)")
    for q in d.get('inner_alt', []):
        print(f"   inner fit from {[round(x, 4) for x in q['start']]}: ok {q['ok']}, max dev {max(abs(x) for x in q['dev']):.1e}")
    r = d.get('record')
    if r:
        cr = c['record']
        print(f"   record: M_h dK1 {r['Mh_dK1']!r} (check {cr['Mh_dK1']!r}, diff {r['Mh_dK1'] - cr['Mh_dK1']:+.2e}); M_h "
              f"{r['Mh']:.6f} ({r['Mh'] - cr['Mh']:+.2e}); k {r['k']:.10f} ({r['k'] - cr['MWR_over_mR']:+.1e}); tb {r['tb']:.6f}; "
              f"(iv) {r['iv']:+.6f} ({r['iv'] - cr['iv_full']['CW']:+.1e}); hess {r['hess_low']:.7f} "
              f"({r['hess_low'] - cr['hess']['lowest_nonzero']:+.1e}); dK1/K {r['dK1_over_K']:+.5f}; {r['conv']}; flags {r['flags']}; "
              f"E {r['E']}")
print()
for f in sorted(OUT.glob('REFORDER_*.json')):
    d = json.loads(f.read_text(encoding='utf-8')); rows = d['rows']
    cnt = collections.Counter((round(z['value'] - d['V_D5'], 6), z['isD5'],
                               'P' if z['normP'] > 0.5 else ('S' if z['normS'] > 0.5 else ('RL' if z['normR'] + z['normL'] > 0.5 else 'mixed')))
                              for z in rows)
    modes = collections.Counter(z['mode'] for z in rows)
    print(f"== {d['tag']} ({d['where']}; {d['info']}): {len(rows)} starts, seed {d['seed']}, minimisation "
          f"{sum(z['sec'] for z in rows):.0f} s; V_D5 {d['V_D5']:+.4e} V_mirror {d['V_D5L']:+.4e}")
    print('   modes:', dict(modes))
    print('   ends (V - V_D5, isD5, dominant block): count ->', sorted(cnt.items()))
    print(f"   D5 or mirror ends {sum(z['isD5'] for z in rows)}; ends below V_D5 - 1e-9: "
          f"{sum(z['value'] < d['V_D5'] - 1e-9 for z in rows)}; lowest non-D5 minus V_D5 "
          f"{min([z['value'] - d['V_D5'] for z in rows if not z['isD5']] or [float('nan')]):+.4e}")
