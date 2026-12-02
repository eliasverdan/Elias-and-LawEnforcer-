"""Referee (Test SP): re-classify every output from the raw per-job JSONs (not SP_summary.json), with label rules
re-coded from the riders' tl_score.py (incl. the vacuum check) and inf_score.py, and the PROTOCOL_SP s.6 rule.
Read-only. Usage: py -3.11 -B ref_reclassify.py"""
import json, pathlib
H = pathlib.Path(__file__).resolve().parents[1]           # working/
NOTES = H.parents[1]
RT = NOTES / 'benchmark_sextet_riders_2026-11-26' / 'working' / 'twoloop' / 'out'
RIN = NOTES / 'benchmark_sextet_riders_2026-11-26' / 'working' / 'inflation'
TL = H / 'out' / 'tl'; OUT = H / 'out'; INF = H / 'inflation'
W = (122.2, 128.2)
inw = lambda m: isinstance(m, float) and W[0] <= m <= W[1]
S = ['Hb', 'f0270_s0900', 'f0300_s1000', 'f0250_s1000', 'f0200_s1000', 'f0330_s1000', 'f0250_s1250', 'f0330_s1250',
     'f0200_s1400']
C = ['f0230_s0850', 'f0400_s1000', 'f0575_s0575']


def L(p):
    p = pathlib.Path(p)
    return json.loads(p.read_text(encoding='utf-8')) if p.exists() else None


def tl(P, n):
    d = L(TL / n.format(P=P))
    if d is None and P == 'Hb':
        d = L(RT / n.format(P='H_b'))
    return d


def get(P):
    o = {}
    o1 = L(OUT / f'SP_{P}_O1.json')
    o['k'] = o1['MWR_over_mR']; o['MWR'] = o1['MWR_GeV']; o['mono'] = o1['monopole_GeV']; o['MZp'] = o1['MZp_over_MWR']
    o['scalon'] = o1['scalon_over_MWR']; o['sextet'] = o1['sextet_over_MWR']; o['dbl2'] = o1['second_doublet_over_MWR']
    o['gap'] = o1['order_gap']['gap']; o['Mh_dK1'] = o1['Mh_dK1']; o['dMh_ctrl'] = o1['control_vs_WR']['dMh']
    o['P_min'] = o1['spectrum_groups']['P']['min']; o['S_min'] = o1['spectrum_groups']['S']['min']
    o['R_min'] = o1['spectrum_groups']['R']['min']; o['L_min'] = o1['spectrum_groups']['L']['min']
    # independent M_Z'/M_WR and monopole from the stored couplings
    g = o1['couplings_mu_e']
    o['MZp_re'] = ((3 * g['g4'] ** 2 + 2 * g['gR'] ** 2) / g['gR'] ** 2) ** 0.5
    import math
    o['mono_re'] = 4 * math.pi * (o1['MWR_GeV'] / g['gR']) / g['g4']
    # BV
    b1 = tl(P, 'bv_run_{P}_x1.json'); s0 = b1['scales'][0]
    one, two, vac = s0['one']['Mh'], (s0.get('two') or {}).get('Mh'), (s0.get('two') or {}).get('vacuum')
    bb = {x: (tl(P, 'bv_btreat_{P}_x%g.json' % x) or {}).get('row', {}).get('Mh_b') for x in (0.5, 2.0)}
    o['BV1'], o['BV2'], o['BVb05'], o['BVb2'] = one, two, bb[0.5], bb[2.0]
    o['BV'] = ('BV-FAILS' if not (inw(one) and inw(two) and vac) else
               ('BV-HOLDS' if inw(bb[0.5]) and inw(bb[2.0]) else 'BV-SHIFTS'))
    l1 = tl(P, 'ld_bv_{P}_x1.json'); s0 = l1['scales'][0]
    lone, ltwo = s0['one']['Mh'], (s0.get('two') or {}).get('Mh')
    lb = {x: (tl(P, 'ld_btreat_{P}_x%g.json' % x) or {}).get('row', {}).get('Mh_b') for x in (0.5, 2.0)}
    o['LD2'], o['LDb2'] = ltwo, lb[2.0]
    o['LD'] = ('LD-FAILS' if not (inw(lone) and inw(ltwo)) else
               ('LD-HOLDS' if all(inw(m) for m in lb.values()) else 'LD-SHIFTS'))
    lr = {k: ((tl(P, 'ld_ri_{P}_k%g.json' % k) or {}).get('F') or {}).get('Mh') for k in (0.5, 1.0, 2.0)}
    o['LDRI2'] = lr[2.0]
    o['LDRI'] = ('LD-RI-HOLDS' if all(inw(m) for m in lr.values()) else ('LD-RI-MARGINAL' if inw(lr[1.0]) else 'LD-RI-FAILS'))
    rt = {k: ((tl(P, 'ri_run_{P}_k%g.json' % k) or {}).get('two') or {}).get('Mh') for k in (0.5, 1.0, 2.0)}
    o['RI1'] = rt[1.0]
    o['RI'] = ('RI-FAILS' if not inw(rt[1.0]) else ('RI-HOLDS' if inw(rt[0.5]) and inw(rt[2.0]) else 'RI-MARGINAL'))
    al = {k: ((tl(P, 'ri_dir_{P}_k%g.json' % k) or {}).get('F') or {}).get('Mh') for k in (0.5, 1.0, 2.0)}
    o['RIal_min'] = min(v for v in al.values() if v); o['RIal_max'] = max(v for v in al.values() if v)
    # O3
    if P == 'Hb':
        x1 = L(INF / 'out' / 'inf_xi_Hb.json') or L(RIN / 'out' / 'inf_xi_H_b.json')
        sc = L(RIN / 'out' / 'inf_score_H_b_FINAL.json'); ip = L(RIN / 'inputs_H_b_FINAL.json')
        th = L(OUT / 'SP_Hb_thm_stored.json')
    else:
        x1 = L(INF / 'out' / f'inf_xi_{P}.json')
        sc = L(INF / 'out' / f'inf_score_{P}_F.json'); ip = L(INF / f'inputs_{P}_F.json')
        th = L(OUT / f'SP_{P}_thm_F.json')
        o['tags'] = sorted(set(e.get('tag') for e in ip['IHR'].values()))
    o['m2H2'] = x1['VCH']['m2H2']
    xi = {k: (1 / 6) * (1 - e['K2B']) + e['delta_thr'] for k, e in ip['IHR'].items()}
    o['xi1'] = xi['1']
    # IH-R re-labelled from the per-k 'passes'
    p = {k: sc['IHR'][k]['passes'] for k in ('0.5', '1', '2')}
    o['IHR'] = 'IHR-FAILS' if not p['1'] else ('IHR-HOLDS' if all(p.values()) else 'IHR-MARGINAL')
    o['IHR_stored'] = sc.get('IHR_label')
    o['IHR_Mh1'] = sc['IHR']['1']['Mh']; o['IHR_req1'] = sc['IHR']['1'].get('Mh_req')
    o['IHR_ratio1'] = sc['IHR']['1'].get('ratio'); o['IHR_flags1'] = sc['IHR']['1'].get('flags')
    pi = [v['passes'] for v in sc['IH'].values()]
    o['IH'] = 'IH-SAFE' if all(pi) else ('IH-VIOLATED' if not any(pi) else 'IH-MARGINAL')
    o['IH_stored'] = sc['IH_label']['label']
    o['IH_fail_cases'] = [k for k, v in sc['IH'].items() if not v['passes']]
    o['Mt1'] = th['rows']['1']['Mt_star']; o['Mt05'] = th['rows']['0.5']['Mt_star']; o['Mt2'] = th['rows']['2']['Mt_star']
    o['Mt_xi_check'] = abs(th['rows']['1']['xi'] - xi['1'])
    o['Mt_als'] = (th['rows']['1'].get('Mt_star_als_0.1171'), th['rows']['1'].get('Mt_star_als_0.1189'))
    o4 = L(OUT / f'SP_{P}_O4.json')
    o['N5'], o['N6'] = o4['N5'], o4['N6']; o['Mfit3'] = o4['M_fit'][2]; o['fneed3'] = o4['f_need'][2]
    o['BR'] = o4['best']['BR_adm']; o['TRH'] = o4['best']['T_RH']; o['mphi'] = o4['best']['m_phi']
    o['rel3'] = o4['rel'][2]
    return o


D = {P: get(P) for P in S + C}
REL = dict(k=.05, MWR=.05, mono=.06, MZp=.02, scalon=.10, sextet=.10, dbl2=.10, gap=.25, P_min=.10, S_min=.10,
           R_min=.10, L_min=.10, Mfit3=.02, fneed3=.02, BR=.02, TRH=.02, mphi=.02)
ABS = dict(Mh_dK1=.6, BV1=.6, BV2=.6, BVb05=.6, BVb2=.6, LD2=.6, LDb2=.6, LDRI2=.6, RI1=.6, m2H2=.12, xi1=.01,
           Mt1=.15, Mt05=.15, Mt2=.15)
LAB = ['BV', 'LD', 'LDRI', 'RI', 'IH', 'IHR', 'N5', 'N6']
print('point'.ljust(12), ' '.join(f'{P[:11]:>11s}' for P in S + C))
for key in list(REL) + list(ABS) + LAB + ['MZp_re', 'mono_re', 'IHR_req1', 'IHR_ratio1', 'Mt_xi_check', 'dMh_ctrl']:
    row = []
    for P in S + C:
        v = D[P].get(key)
        row.append(f'{v:11.5g}' if isinstance(v, float) else f'{str(v)[:11]:>11s}')
    print(key.ljust(12), ' '.join(row))
print('\nCLASSIFICATION (S = 9 points; S-noedge without f0330_s1000)')
res = {}
for nm, pts in (('S', S), ('S-noedge', [p for p in S if p != 'f0330_s1000'])):
    for key, sig in list(REL.items()) + list(ABS.items()):
        xs = [D[p][key] for p in pts if isinstance(D[p][key], float)]
        sp = max(xs) - min(xs)
        spn = sp / abs(D['Hb'][key]) if key in REL else sp
        res[(nm, key)] = ('STABLE' if spn <= sig else 'DEPENDENT', round(spn / sig, 3), len(xs))
    for key in LAB:
        labs = sorted(set(str(D[p][key]) for p in pts))
        res[(nm, key)] = ('STABLE' if len(labs) == 1 else 'DEPENDENT', labs, len(pts))
for key in list(REL) + list(ABS) + LAB:
    print(f'{key:8s} S: {res[("S", key)]}   noedge: {res[("S-noedge", key)]}')
print('\nstored vs re-derived labels:')
for P in S + C:
    d = D[P]
    print(P, 'IHR', d['IHR'], d['IHR_stored'], '| IH', d['IH'], d['IH_stored'], d['IH_fail_cases'], '| tags', d.get('tags'),
          '| IHR k1 flags', d['IHR_flags1'])
summ = json.loads((OUT / 'SP_summary.json').read_text(encoding='utf-8'))['classification']
print('\nauthor classification (SP_summary.json, S):')
for k, v in summ.items():
    print(f'  {k:18s} {v["S"]["cls"]}')
(H / 'referee' / 'ref_reclassify_out.json').write_text(json.dumps({'data': D, 'cls': {f'{a}|{b}': v for (a, b), v in res.items()}},
                                                                  indent=1, default=str), encoding='utf-8')
