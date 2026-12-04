"""Audit AA-R: the four cells of PROTOCOL_AAR s.4 from the stored files, and the predictions P1-P6, P8. Written
before the freeze; every number is read from a file; no judgement enters. Run once:
py -3.11 aar_score.py > aar_score_run1_output.txt"""
import hashlib, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
ST = NOTES / 'sigma_tie_st_2026-11-24' / 'working' / 'out'
IC = NOTES / 'inertness_checks_ic_2026-11-23' / 'working' / 'out'
OUT = HERE / 'out'
WIN = (122.2, 128.2)
hashes = {}


def load(p):
    if not p.exists():
        return None
    hashes[str(p.relative_to(NOTES)).replace('\\', '/')] = hashlib.sha256(p.read_bytes()).hexdigest()
    return json.loads(p.read_text(encoding='utf-8'))


def rows_of(d):
    """K1's rows at one stored margin output: (defined, N3R, row inside, lowest, highest row entry, V0-V7)."""
    if d is None or 'error' in d:
        return dict(ran=False)
    row = [q[1] for q in d.get('scale_B_mu') or []]
    return dict(ran=True, same_point=d.get('SAME_POINT', True), N3R=bool(d.get('N3R')),
                N3R_inner=bool(d.get('N3R_inner')), N3R_outer=bool(d.get('N3R_outer')),
                N3R_defined=bool(d.get('N3R_defined')),
                ROW_IN=bool(row and all(WIN[0] <= x <= WIN[1] for x in row)),
                row_min=min(row) if row else None, row_max=max(row) if row else None, V=d.get('V'),
                rows_ok=bool(d.get('same_point', d.get('SAME_POINT', True)) and d.get('N3R') and row
                             and all(WIN[0] <= x <= WIN[1] for x in row)))


E_PTS = ('E070', 'E080', 'E100', 'E110', 'E125', 'E140'); K_PTS = ('KE03', 'KE3')
L_PTS = ('L03', 'L055', 'L17', 'L3'); L_M = dict(L03='M03', L055='M055', L17='M17', L3='M3')
W_PTS = ('W070', 'W080', 'W110', 'W125', 'W140')
T_PTS = ('T1', 'T1b', 'T2', 'T2b', 'T2c', 'T3', 'T4', 'T4b')

pt = {}
for n in E_PTS + K_PTS:
    d = load(ST / f'STE_{n}.json'); r = rows_of(load(OUT / f'AAR_{n}.json'))
    pt[n] = dict(passes=bool(d and d.get('PASS')), Mh_dK1=(d or {}).get('Mh_dK1'), k=(d or {}).get('k'), rows=r,
                 standing=bool(d and d.get('PASS') and r.get('rows_ok')))
for n in L_PTS:
    d = load(ST / f'STL_{n}.json'); r = rows_of(load(ST / f'STL_{L_M[n]}.json'))
    pt[n] = dict(passes=bool(d and d.get('PASS')), Mh_dK1=(d or {}).get('Mh_dK1'), k=(d or {}).get('k'), rows=r,
                 ran=d is not None, standing=bool(d and d.get('PASS') and r.get('rows_ok')))
for n in ('O1',) + T_PTS:
    d = load(IC / f'IC_{n}.json')
    r = rows_of(load(OUT / f'AAR_{n}.json')) if n in ('O1', 'T2c', 'T1b') else None
    pt[n] = dict(passes=bool(d and d.get('PASS')), Mh_dK1=(d or {}).get('Mh_dK1'), k=(d or {}).get('k'), rows=r,
                 standing=(None if r is None else bool(d and d.get('PASS') and r.get('rows_ok'))))
wmap = {}
for n in W_PTS:
    d = load(ST / f'ST_{n}.json'); wmap[n] = dict(six=bool(d and d.get('FLAGS_HOLD')), Mh_dK1=(d or {}).get('Mh_dK1'))
dT1 = load(ST / 'ST_T1.json'); wmap['T1'] = dict(passes=bool(dT1 and dT1.get('PASS')), Mh_dK1=(dT1 or {}).get('Mh_dK1'))


def cls(is_R):
    return 'R' if is_R else 'C'


q_AA_six = all(wmap[n]['six'] for n in W_PTS) and wmap['T1']['passes']
cells = {}
for lst in ('AA', 'restated'):
    for rd in ('R-FLAGS', 'R-STANDING'):
        st = rd == 'R-STANDING'
        if lst == 'AA':
            # q: the width map has no ORDER and no rows; R needs the six flags at every point first
            q = cls(False) if not q_AA_six else 'INCOMPLETE (six flags hold; no ORDER, no rows on AA\'s list)'
            i1 = cls(all(pt[n]['standing' if st else 'passes'] for n in L_PTS))
            d3 = cls(all(pt[n]['passes'] for n in T_PTS) and (not st or (pt['T2c']['standing'] and pt['T1b']['standing'])))
        else:
            q = cls(all(pt[n]['standing' if st else 'passes'] for n in E_PTS))
            i1 = cls(all(pt[n]['standing' if st else 'passes'] for n in K_PTS))
            d3 = 'R'                      # carried (PROTOCOL_AAR s.2)
        d2 = cls(pt['O1']['passes'] and (not st or pt['O1']['standing']))
        hard = 5 + sum(1 for c in (q, i1, d2, d3) if c != 'R')
        cells[f'{lst} | {rd}'] = dict(I1=i1, q=q, D2=d2, D3=d3, carried='pF C, portals X, PQ lever X, D1 D, D4 C',
                                      T_hard=hard)

sub = dict(q_restated=[n for n in E_PTS if pt[n]['standing']], I1_AA=[n for n in L_PTS if pt[n]['standing']],
           I1_restated=[n for n in K_PTS if pt[n]['standing']])
c_rs = cells['restated | R-STANDING']; c_rf = cells['restated | R-FLAGS']
P = dict(
    P1=bool(c_rs['q'] != 'R' and not pt['E070']['standing']),
    P2=bool(all(pt[n]['standing'] for n in ('E080', 'E100', 'E110', 'E125', 'E140'))),
    P3=bool(not pt['KE03']['standing'] and not pt['KE3']['standing']),
    P4=bool(pt['O1']['standing'] and pt['T2c']['standing'] and pt['T1b']['standing']),
    P5=dict(restated_flags_is_5=bool(c_rf['T_hard'] == 5), AA_flags_is_6=bool(cells['AA | R-FLAGS']['T_hard'] == 6)),
    P6=dict(seven=bool(c_rs['T_hard'] == 7), eight_or_nine=bool(c_rs['T_hard'] in (8, 9)),
            six_or_less=bool(c_rs['T_hard'] <= 6)),
    P7='scored after the referee', P8=True)
out = dict(points=pt, width_map_AA=wmap, cells=cells, standing_subsets=sub, predictions=P, input_sha256=hashes)
(OUT / 'SCORE_AAR.json').write_text(json.dumps(out, indent=1), encoding='utf-8', newline='\n')
for n, r in pt.items():
    rr = r.get('rows') or {}
    print(f"{n:5s} passes {r['passes']!s:5s} M_h {r['Mh_dK1']} k {r['k']} | N3R {rr.get('N3R')} (inner "
          f"{rr.get('N3R_inner')}, outer {rr.get('N3R_outer')}, defined {rr.get('N3R_defined')}) row "
          f"{rr.get('row_min')} - {rr.get('row_max')} inside {rr.get('ROW_IN')} | standing {r.get('standing')}")
    if rr.get('V'):
        print('       V', {k: (round(v, 3) if v is not None else None) for k, v in rr['V'].items()})
print('width map on AA\'s list', wmap)
for k, v in cells.items():
    print(k, v)
print('subsets with K1\'s standing', sub)
print('predictions', P)
