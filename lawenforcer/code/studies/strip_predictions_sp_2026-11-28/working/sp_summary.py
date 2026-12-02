"""Test SP: collect every point's outputs, apply PROTOCOL_SP s.6's rule (STRIP-STABLE iff spread over S <= sigma_th),
write out/SP_summary.json and sp_table.txt. Descriptive; reads only. H_b's rider numbers are the stored ones (the
riders' files) where this test did not re-run them (PROTOCOL_SP s.2). Usage: py -3.11 -B sp_summary.py"""
import json, math, pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sp_common as SC     # noqa: E402
T = SC.TLOUT; RT = SC.RIDW / 'twoloop' / 'out'; RIO = SC.RIDW / 'inflation' / 'out'; RIN = SC.RIDW / 'inflation'
INF = HERE / 'inflation'
W = (122.2, 128.2)
inw = lambda m: m is not None and W[0] <= m <= W[1]
PTS = ['Hb', 'f0270_s0900', 'f0300_s1000', 'f0250_s1000', 'f0200_s1000', 'f0330_s1000', 'f0250_s1250', 'f0330_s1250',
       'f0200_s1400', 'f0230_s0850', 'f0400_s1000', 'f0575_s0575']
S = [p for p in PTS if p in SC.STRIP]
S_noedge = [p for p in S if p != 'f0330_s1000']


def ld(p):
    p = pathlib.Path(p)
    return json.loads(p.read_text(encoding='utf-8')) if p.exists() else None


def tl(P, name):
    """this test's two-loop output, or for Hb the riders' stored one (tag H_b)."""
    d = ld(T / name.format(P=P))
    if d is None and P == 'Hb':
        d = ld(RT / name.format(P='H_b'))
    return d


def g(d, *ks):
    for k in ks:
        if d is None:
            return None
        d = d.get(k) if isinstance(d, dict) else (d[k] if isinstance(d, list) and isinstance(k, int) and k < len(d) else None)
    return d


def collect(P):
    o = {}
    o1 = ld(SC.OUT / f'SP_{P}_O1.json')
    if o1:
        o.update(MWR_over_mR=o1['MWR_over_mR'], MWR_GeV=o1['MWR_GeV'], v_GeV=o1['v_GeV'], MZp_over_MWR=o1['MZp_over_MWR'],
                 monopole_GeV=o1['monopole_GeV'], scalon=o1['scalon_over_MWR'], sextet=o1['sextet_over_MWR'],
                 doublet2=o1['second_doublet_over_MWR'], Mh_dK1=o1['Mh_dK1'],
                 gap=g(o1, 'order_gap', 'gap'), standing_margin=g(o1, 'standing', 'margin'), WR_label=o1.get('WR_label'))
        for k_, v in (o1.get('spectrum_groups') or {}).items():
            o[f'grp_{k_}_min'] = v['min']; o[f'grp_{k_}_max'] = v['max']
    # ---- O2
    b1 = tl(P, 'bv_run_{P}_x1.json')
    bb = {x: tl(P, 'bv_btreat_{P}_x%g.json' % x) for x in (0.5, 2.0)}
    o['BV_x1_one'] = g(b1, 'scales', 0, 'one', 'Mh'); o['BV_x1_two'] = g(b1, 'scales', 0, 'two', 'Mh')
    o['BV_b0.5'] = g(bb[0.5], 'row', 'Mh_b'); o['BV_b2'] = g(bb[2.0], 'row', 'Mh_b')
    if o['BV_x1_one'] is None or o['BV_x1_two'] is None:
        o['BV_label'] = None
    elif not (inw(o['BV_x1_one']) and inw(o['BV_x1_two'])):
        o['BV_label'] = 'BV-FAILS'
    elif o['BV_b0.5'] is None or o['BV_b2'] is None:
        o['BV_label'] = None
    else:
        o['BV_label'] = 'BV-HOLDS' if inw(o['BV_b0.5']) and inw(o['BV_b2']) else 'BV-SHIFTS'
    l1 = tl(P, 'ld_bv_{P}_x1.json')
    lb = {x: tl(P, 'ld_btreat_{P}_x%g.json' % x) for x in (0.5, 2.0)}
    o['LD_x1_one'] = g(l1, 'scales', 0, 'one', 'Mh'); o['LD_x1_two'] = g(l1, 'scales', 0, 'two', 'Mh')
    o['LD_b0.5'] = g(lb[0.5], 'row', 'Mh_b'); o['LD_b2'] = g(lb[2.0], 'row', 'Mh_b')
    if o['LD_x1_one'] is None or o['LD_x1_two'] is None:
        o['LD_label'] = None
    elif not (inw(o['LD_x1_one']) and inw(o['LD_x1_two'])):
        o['LD_label'] = 'LD-FAILS'
    elif o['LD_b0.5'] is None or o['LD_b2'] is None:
        o['LD_label'] = None
    else:
        o['LD_label'] = 'LD-HOLDS' if inw(o['LD_b0.5']) and inw(o['LD_b2']) else 'LD-SHIFTS'
    lr = {k: g(tl(P, 'ld_ri_{P}_k%g.json' % k), 'F', 'Mh') for k in (0.5, 1.0, 2.0)}
    for k, v in lr.items():
        o[f'LDRI_k{k:g}'] = v
    o['LDRI_label'] = (None if None in lr.values() else
                       ('LD-RI-HOLDS' if all(inw(m) for m in lr.values()) else ('LD-RI-MARGINAL' if inw(lr[1.0]) else 'LD-RI-FAILS')))
    rt = {k: g(tl(P, 'ri_run_{P}_k%g.json' % k), 'two', 'Mh') for k in (0.5, 1.0, 2.0)}
    for k, v in rt.items():
        o[f'RI_k{k:g}'] = v
    o['RI_label'] = (None if None in rt.values() else ('RI-FAILS' if not inw(rt[1.0]) else
                                                       ('RI-HOLDS' if inw(rt[0.5]) and inw(rt[2.0]) else 'RI-MARGINAL')))
    for k in (0.5, 1.0, 2.0):
        o[f'RIal_k{k:g}'] = g(tl(P, 'ri_dir_{P}_k%g.json' % k), 'F', 'Mh')
    # ---- O3
    if P == 'Hb':
        x1 = ld(INF / 'out' / 'inf_xi_Hb.json') or ld(RIO / 'inf_xi_H_b.json')
        x2 = ld(RIO / 'inf_xi_H_b_0.5_2.json'); sc = ld(RIO / 'inf_score_H_b_FINAL.json'); ip = ld(RIN / 'inputs_H_b_FINAL.json')
        th = ld(SC.OUT / 'SP_Hb_thm_stored.json'); o['O3_tag'] = 'R (riders FINAL)'
    else:
        x1 = ld(INF / 'out' / f'inf_xi_{P}.json'); x2 = ld(INF / 'out' / f'inf_xi_{P}_0.5_2.json')
        tag = 'F' if (INF / 'out' / f'inf_score_{P}_F.json').exists() else 'E'
        sc = ld(INF / 'out' / f'inf_score_{P}_{tag}.json'); ip = ld(INF / f'inputs_{P}_{tag}.json')
        th = ld(SC.OUT / f'SP_{P}_thm_{tag}.json'); o['O3_tag'] = tag if sc else None
    o['VCH_m2H2'] = g(x1, 'VCH', 'm2H2'); o['VCH_K2B'] = g(x1, 'VCH', 'K2B')
    for xs, d in (('1', x1), ('0.5', x2), ('2', x2)):
        o[f'A_K2B_x{xs}'] = g(d, 'x', xs, 'k2b', 'K2B'); o[f'A_dthr_x{xs}'] = g(d, 'x', xs, 'delta_thr')
    if ip:
        c = ip.get('IH', {}).get('two_x1')
        if c:
            o['xi_eff_x1'] = (1 / 6) * (1 - c['K2B']) + c['delta_thr']; o['IH_Mh_matched'] = c.get('Mh', c.get('Mh_est'))
        for k, e in ip.get('IHR', {}).items():
            o[f'xi_eff_k{k}'] = (1 / 6) * (1 - e['K2B']) + e['delta_thr']; o[f'x_k{k}'] = e['x']
            o[f'IHR_tag_k{k}'] = e.get('tag')
    if sc:
        o['IH_label'] = g(sc, 'IH_label', 'label'); o['IH_central_ratio'] = g(sc, 'IH', 'central', 'ratio')
        o['IH_Mh_req'] = sc.get('IH_Mh_req')
        for k in ('0.5', '1', '2'):
            r = g(sc, 'IHR', k)
            if r:
                o[f'IHR_Mh_k{k}'] = r['Mh']; o[f'IHR_req_k{k}'] = r.get('Mh_req')
                o[f'IHR_margin_k{k}'] = (r['Mh'] - r['Mh_req']) if isinstance(r.get('Mh_req'), float) else None
                o[f'IHR_ratio_k{k}'] = r.get('ratio'); o[f'IHR_pass_k{k}'] = r.get('passes')
        o['IHR_label'] = sc.get('IHR_label')
    if th:
        for k in ('0.5', '1', '2'):
            o[f'Mtstar_k{k}'] = g(th, 'rows', k, 'Mt_star')
        o['Mtstar_als_lo'] = g(th, 'rows', '1', 'Mt_star_als_0.1171'); o['Mtstar_als_hi'] = g(th, 'rows', '1', 'Mt_star_als_0.1189')
    # ---- O4
    o4 = ld(SC.OUT / f'SP_{P}_O4.json')
    if o4:
        o['N5'] = o4.get('N5'); o['N6'] = o4.get('N6')
        for i in range(3):
            o[f'Mfit_{i + 1}'] = g(o4, 'M_fit', i); o[f'Meng_{i + 1}'] = g(o4, 'M_engine', i)
            o[f'fneed_{i + 1}'] = g(o4, 'f_need', i); o[f'N6rel_{i + 1}'] = g(o4, 'rel', i)
        o['BR'] = g(o4, 'best', 'BR_adm'); o['T_RH'] = g(o4, 'best', 'T_RH'); o['m_phi'] = g(o4, 'best', 'm_phi')
        o['mbb'] = g(o4, 'light', 'mbb'); o['Sigma'] = g(o4, 'light', 'Sigma'); o['m_light'] = g(o4, 'light', 'm_lightest')
    return o


# (key, sigma, kind) kind: 'rel' relative to H_b's value, 'abs', 'label'
RULES = [('MWR_over_mR', 0.05, 'rel'), ('MWR_GeV', 0.05, 'rel'), ('v_GeV', 0.05, 'rel'), ('MZp_over_MWR', 0.02, 'rel'),
         ('monopole_GeV', 0.06, 'rel'), ('scalon', 0.10, 'rel'), ('sextet', 0.10, 'rel'), ('doublet2', 0.10, 'rel'),
         ('grp_R_min', 0.10, 'rel'), ('grp_L_min', 0.10, 'rel'), ('grp_P_min', 0.10, 'rel'), ('grp_S_min', 0.10, 'rel'),
         ('gap', 0.25, 'rel'), ('Mh_dK1', 0.6, 'abs'),
         ('BV_x1_one', 0.6, 'abs'), ('BV_x1_two', 0.6, 'abs'), ('BV_b0.5', 0.6, 'abs'), ('BV_b2', 0.6, 'abs'),
         ('BV_label', None, 'label'), ('LD_x1_one', 0.6, 'abs'), ('LD_x1_two', 0.6, 'abs'), ('LD_b0.5', 0.6, 'abs'),
         ('LD_b2', 0.6, 'abs'), ('LD_label', None, 'label'), ('LDRI_k0.5', 0.6, 'abs'), ('LDRI_k1', 0.6, 'abs'),
         ('LDRI_k2', 0.6, 'abs'), ('LDRI_label', None, 'label'), ('RI_k0.5', 0.6, 'abs'), ('RI_k1', 0.6, 'abs'),
         ('RI_k2', 0.6, 'abs'), ('RI_label', None, 'label'), ('RIal_k0.5', 0.6, 'abs'), ('RIal_k1', 0.6, 'abs'),
         ('RIal_k2', 0.6, 'abs'),
         ('VCH_m2H2', 0.12, 'abs'), ('VCH_K2B', 0.06, 'abs'), ('A_K2B_x1', 0.06, 'abs'), ('A_dthr_x1', 0.01, 'abs'),
         ('A_K2B_x0.5', 0.06, 'abs'), ('A_K2B_x2', 0.06, 'abs'), ('xi_eff_x1', 0.01, 'abs'), ('xi_eff_k1', 0.01, 'abs'),
         ('xi_eff_k0.5', 0.01, 'abs'), ('xi_eff_k2', 0.01, 'abs'), ('IH_label', None, 'label'),
         ('IH_Mh_req', 0.6, 'abs'), ('IHR_Mh_k1', 0.6, 'abs'), ('IHR_req_k1', 0.6, 'abs'), ('IHR_margin_k0.5', 0.6, 'abs'),
         ('IHR_margin_k1', 0.6, 'abs'), ('IHR_margin_k2', 0.6, 'abs'), ('IHR_label', None, 'label'),
         ('Mtstar_k1', 0.15, 'abs'), ('Mtstar_k0.5', 0.15, 'abs'), ('Mtstar_k2', 0.15, 'abs'),
         ('Mfit_1', 0.02, 'rel'), ('Mfit_2', 0.02, 'rel'), ('Mfit_3', 0.02, 'rel'), ('Meng_3', 0.02, 'rel'),
         ('fneed_3', 0.02, 'rel'), ('BR', 0.02, 'rel'), ('T_RH', 0.02, 'rel'), ('m_phi', 0.02, 'rel'),
         ('N5', None, 'label'), ('N6', None, 'label'), ('mbb', 0.02, 'rel'), ('Sigma', 0.02, 'rel')]


def classify(data, pts, key, sig, kind):
    vals = [(p, data[p].get(key)) for p in pts if data[p].get(key) is not None]
    nonnum = {}
    if kind != 'label':
        nonnum = {p: v for p, v in vals if not isinstance(v, (int, float)) or isinstance(v, bool)}
        vals = [(p, v) for p, v in vals if p not in nonnum]
    n = len(vals)
    if n == 0:
        return dict(n=0, cls='NOT RUN')
    if kind == 'label':
        labs = sorted(set(str(v) for _, v in vals))
        cls = 'STRIP-STABLE' if len(labs) == 1 else 'STRIP-DEPENDENT'
        r = dict(n=n, labels={p: v for p, v in vals}, distinct=labs, cls=cls)
    else:
        xs = [v for _, v in vals]
        sp = max(xs) - min(xs)
        ref = data['Hb'].get(key) if data['Hb'].get(key) else xs[0]
        spn = sp / abs(ref) if kind == 'rel' else sp
        cls = 'STRIP-STABLE' if spn <= sig else 'STRIP-DEPENDENT'
        r = dict(n=n, min=min(xs), max=max(xs), spread=sp, spread_norm=spn, sigma=sig, ratio=spn / sig, cls=cls,
                 argmin=min(vals, key=lambda q: q[1])[0], argmax=max(vals, key=lambda q: q[1])[0])
    if n < 5:
        r['cls'] = f'INCOMPLETE ({n} of {len(pts)}); provisional {r["cls"]}'
    if nonnum:
        r['non_numeric'] = {p: str(v)[:80] for p, v in nonnum.items()}
    return r


data = {p: collect(p) for p in PTS}
cl = {}
for key, sig, kind in RULES:
    cl[key] = dict(S=classify(data, S, key, sig, kind), S_noedge=classify(data, S_noedge, key, sig, kind),
                   contrast={p: data[p].get(key) for p in SC.CONTRAST})
(SC.OUT / 'SP_summary.json').write_text(json.dumps(dict(points=data, classification=cl), indent=1, default=str),
                                         encoding='utf-8')


def fmt(v):
    if v is None:
        return '-'
    if isinstance(v, bool):
        return 'T' if v else 'F'
    if isinstance(v, str):
        return v.replace('-HOLDS', '-H').replace('-MARGINAL', '-M').replace('-FAILS', '-F').replace('-SHIFTS', '-S')[:9]
    a = abs(v)
    if a >= 1e5 or (a < 1e-2 and a > 0):
        return f'{v:.3e}'
    return f'{v:.4f}' if a < 10 else f'{v:.3f}'


lines = ['Test SP table (sp_summary.py; [C] unless the point is Hb, whose rider numbers are the stored ones [R])',
         'points: ' + ' | '.join(f'{p}={SC.POINTS[p][0]},{SC.POINTS[p][1]}' for p in PTS), '']
hdr = f'{"output":18s}' + ''.join(f'{p[:11]:>12s}' for p in PTS)
lines.append(hdr)
keys = [k for k, _, _ in RULES] + ['O3_tag', 'IH_central_ratio', 'IHR_ratio_k0.5', 'IHR_ratio_k1', 'IHR_ratio_k2',
                                     'Mtstar_als_lo', 'Mtstar_als_hi', 'N6rel_3', 'standing_margin', 'grp_X_min']
for k in keys:
    lines.append(f'{k:18s}' + ''.join(f'{fmt(data[p].get(k)):>12s}' for p in PTS))
lines += ['', 'CLASSIFICATION over S (9 points incl. the knife-edge f0330_s1000) | without it | contrast values']
for key, sig, kind in RULES:
    c = cl[key]['S']; c2 = cl[key]['S_noedge']
    if kind == 'label':
        lines.append(f'{key:18s} {c["cls"]:34s} {c.get("distinct")} | {c2["cls"]} | '
                     + ', '.join(f'{p[:5]}:{fmt(v)}' for p, v in cl[key]['contrast'].items()))
    else:
        lines.append(f'{key:18s} {c["cls"]:34s} n {c["n"]} range {fmt(c.get("min"))}..{fmt(c.get("max"))} spread/sig '
                     f'{fmt(c.get("ratio"))} | {c2["cls"][:16]} {fmt(c2.get("ratio"))} | '
                     + ', '.join(f'{p[:5]}:{fmt(v)}' for p, v in cl[key]['contrast'].items()))
(HERE / 'sp_table.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8')
print('\n'.join(lines))
