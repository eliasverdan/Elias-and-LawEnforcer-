"""Check ST-L: the frozen labels and predictions (PROTOCOL_STL s.3, s.4) from working/out/STL_*.json. Written before
any variant ran; reads every number from the files. Run once: py -3.11 stl_score.py > stl_score_run1_output.txt"""
import hashlib, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'out'
WIN = (122.2, 128.2)
LS = ('L03', 'L055', 'L17', 'L3'); MS = dict(L03='M03', L055='M055', L17='M17', L3='M3')
SIX = ('F', 'N1', 'N2_hess', 'N3', 'N4', 'parity_ok')


def load(n):
    p = OUT / f'STL_{n}.json'
    return (json.loads(p.read_text(encoding='utf-8')), hashlib.sha256(p.read_bytes()).hexdigest()) if p.exists() else (None, None)


res = {}; hashes = {}
for n in LS:
    d, h = load(n); m, hm = load(MS[n]); hashes[n] = h; hashes[MS[n]] = hm
    r = dict(ran=d is not None and 'error' not in (d or {}), margin_ran=m is not None and 'error' not in (m or {}))
    if r['ran']:
        fl = d.get('flags') or {}
        r.update(spec=d.get('spec'), six=bool(all(fl.get(k) for k in SIX)), OR=fl.get('OR'), PASS=bool(d.get('PASS')),
                 Mh_dK1=d.get('Mh_dK1'), Mh=d.get('Mh'), k=d.get('k'), tb=d.get('tb'), iv=d.get('iv'),
                 E_ud=d.get('E_ud'), conv=d.get('conv') or (d.get('order') or {}).get('conv'),
                 a=(d.get('boundary') or {}).get('a'), y=(d.get('boundary') or {}).get('y'),
                 n_run=(d.get('order') or {}).get('n_run'), V_D5=(d.get('order') or {}).get('V_D5'),
                 lowest_nonD5=(d.get('order') or {}).get('lowest_nonD5'), flags=fl)
    if r['margin_ran']:
        row = [q[1] for q in m.get('scale_B_mu') or []]
        r.update(V=m.get('V'), scale_B_mu=m.get('scale_B_mu'), scale_B_held=m.get('scale_B_held'), N3R=m.get('N3R'),
                 N3R_inner=m.get('N3R_inner'), N3R_outer=m.get('N3R_outer'),
                 ROW_IN=bool(row and all(WIN[0] <= x <= WIN[1] for x in row)),
                 row_min=min(row) if row else None, row_max=max(row) if row else None)
        r['STANDING'] = bool(r.get('PASS') and r['N3R'] and r['ROW_IN'])
    res[n] = r

complete = all(res[n]['ran'] for n in LS)
by_flags = ('INCOMPLETE' if not complete else 'INERT-BY-FLAGS' if all(res[n]['PASS'] for n in LS) else 'NOT-INERT')
mcomplete = all(res[n]['margin_ran'] for n in LS)
with_standing = (None if not (complete and mcomplete) else bool(all(res[n].get('STANDING') for n in LS)))


def inr(x, lo, hi):
    return x is not None and lo <= x <= hi


Q = dict(
    Q1=bool(complete and all(res[n]['six'] for n in LS)),
    Q2=bool(res['L03'].get('OR') and res['L3'].get('OR')),
    Q3=bool(inr(res['L055'].get('Mh_dK1'), 125.2, 126.2) and inr(res['L17'].get('Mh_dK1'), 123.8, 124.6)),
    Q4=bool(res['L3'].get('margin_ran') and not res['L3'].get('STANDING') and res['L3'].get('scale_B_mu')
            and res['L3']['scale_B_mu'][0][1] < WIN[0]),
    Q5=bool(res['L03'].get('STANDING')),
    Q6=bool(with_standing),
    Q7=bool(res['L3'].get('conv') == 'EXT' and res['L03'].get('conv') == 'M1'))
out = dict(variants=res, I1_by_flags=by_flags, I1_with_standing=with_standing, predictions=Q, input_sha256=hashes)
(OUT / 'SCORE_STL.json').write_text(json.dumps(out, indent=1), encoding='utf-8', newline='\n')
for n in LS:
    r = res[n]
    print(n, {k: r.get(k) for k in ('spec', 'six', 'OR', 'PASS', 'Mh_dK1', 'Mh', 'k', 'conv', 'tb', 'iv', 'E_ud', 'a',
                                    'y', 'n_run', 'V_D5', 'lowest_nonD5')})
    print('   margin', {k: r.get(k) for k in ('N3R', 'N3R_inner', 'N3R_outer', 'ROW_IN', 'row_min', 'row_max',
                                              'STANDING')})
    print('   V', r.get('V')); print('   scale B(mu\')', r.get('scale_B_mu'))
print('I1', by_flags, '| with standing:', with_standing)
print('predictions', Q)
