"""Test GL-JN4: the verdict rule of the protocol s.5 applied mechanically to the stored outputs (standard library).
A copy of GL-JN3's gljn3_summary.py with the S2c stage, the rule, the other sign and the comparison rows added.
Usage: python gljn4_summary.py RUN        -> out/summary_run<RUN>.json and out/summary_run<RUN>_output.txt
Reads out/S2_c<C>_it<I>.json, S3_c<C>_it<I>.json, O_c<C>_it<I>_part<k>of<n>_run*.json, M_c<C>_it<I>.json,
F_c<C>_it<I>.json, CMP_c<C>_it<I>.json for C = 1 (K1), 2 (K2), RULE_tied.json, RULE_opp.json, OTHER_c1_it0.json.
It decides nothing that the protocol does not fix."""
import sys, json, re, pathlib
sys.dont_write_bytecode = True
import gljn4_common as C4

OUT = C4.OUT
CHAIN = ('N1', 'N2', 'N3', 'N4', 'N5', 'N6')
WORD = dict(N1='GLJN4-NOWINDOW', N2='GLJN4-ORDER', N3='GLJN4-HIGGS', N4='GLJN4-HIGGS', N5='GLJN4-NEUTRINO',
            N6='GLJN4-NEUTRINO')
LINES = []


def say(s=''):
    print(s); LINES.append(s)


def order_merge(c, it):
    """N2 from the ORDER parts at iteration it: None if a part is missing."""
    fs = sorted(OUT.glob('O_c%d_it%d_part*of*_run*.json' % (c, it)))
    parts = {}
    for f in fs:
        m = re.search(r'_part(\d+)of(\d+)_run(\d+)\.json$', f.name)
        d = C4.load(f)
        parts[(int(m.group(1)), int(m.group(2)))] = (f.name, d)
    if not parts:
        return None
    nparts = max(k[1] for k in parts)
    have = [k for k in parts if k[1] == nparts]
    if len(have) != nparts:
        return dict(complete=False, files=[v[0] for v in parts.values()], N2=None)
    rows = []
    for k in sorted(have):
        rows += parts[k][1].get('rows', [])
    d0 = parts[sorted(have)[0]][1]
    if not rows or 'hess' not in d0:
        return dict(complete=True, N2=False, note=d0.get('note'), files=[parts[k][0] for k in sorted(have)])
    n_starts = d0['n_starts']
    vD5, vD5L = d0['V_D5'], d0['V_D5L']
    lh = d0.get('Lh_min')
    low = min(rows, key=lambda r: r['value'])
    flat = [r for r in rows if r['value'] <= 1e-9]
    n2_order = bool(low['value'] >= -1e-9 and all(r['isD5'] for r in flat) and lh is not None and lh > 0)
    kR = [r for r in rows if r['group'] == 'kickD5']; kL = [r for r in rows if r['group'] == 'kickD5L']
    n2_kicks = bool(kR and all(r['value'] >= vD5 - 1e-9 for r in kR) and all(r['value'] >= vD5L - 1e-9 for r in kL))
    hs = d0['hess']; hm = d0.get('hess_mirror') or {}
    mirror_ok = bool(hm and hm['n_neg'] == 0 and hm['nzero'] == hm['rankT'] + 1 and hm['lowest_nonzero'] > 0)
    groups = {}
    for r in rows:
        g = groups.setdefault(r['group'], dict(n=0, D5_R=0, D5_L=0, other=0, min=None, min_other=None))
        g['n'] += 1
        if r['isD5']:
            g['D5_' + r['side']] += 1
        else:
            g['other'] += 1
            g['min_other'] = r['value'] if g['min_other'] is None else min(g['min_other'], r['value'])
        g['min'] = r['value'] if g['min'] is None else min(g['min'], r['value'])
    both = [r for r in rows if not r['isD5'] and r['normR'] > 1e-3 and r['normL'] > 1e-3]
    both_d = [r for r in both if r['normP'] > 1e-3 or r['normS'] > 1e-3]
    others = sorted([r for r in rows if not r['isD5']], key=lambda r: r['value'])
    scan = d0.get('plane_scan')
    return dict(complete=bool(len(rows) == n_starts), n_rows=len(rows), n_starts=n_starts,
                files=[parts[k][0] for k in sorted(have)], lowest=low['value'], lowest_name=low['name'],
                lowest_isD5=low['isD5'], lowest_side=low['side'], V_D5=vD5, V_D5L=vD5L, Lh_min=lh,
                n_D5_R=sum(1 for r in rows if r['isD5'] and r['side'] == 'R'),
                n_D5_L=sum(1 for r in rows if r['isD5'] and r['side'] == 'L'), groups=groups,
                lowest_not_D5=None if not others else dict(name=others[0]['name'], value=others[0]['value'],
                                                           normR=others[0]['normR'], normL=others[0]['normL'],
                                                           normP=others[0]['normP'], normS=others[0]['normS']),
                n_ends_both_triplets=len(both), n_ends_both_triplets_and_doublet=len(both_d),
                min_both_triplets=min([r['value'] for r in both] or [None], key=lambda x: (x is None, x)),
                hess=dict(nzero=hs['nzero'], rankT=hs['rankT'], n_neg=hs['n_neg'], lowest_nonzero=hs['lowest_nonzero'],
                          zres=hs['zres'], ok=hs['ok']),
                hess_mirror=None if not hm else dict(nzero=hm['nzero'], rankT=hm['rankT'], n_neg=hm['n_neg'],
                                                     lowest_nonzero=hm['lowest_nonzero'], V=hm['V'], ok=mirror_ok),
                plane_scan=None if not isinstance(scan, list) else dict(
                    planes=len(scan), min=min(x['min'] for x in scan), n_negative=sum(x['n_negative'] for x in scan),
                    min_interior=min(x['min_interior'] for x in scan)),
                N2_order=n2_order, N2_kicks=n2_kicks, N2_hess=bool(hs['ok']),
                N2=(bool(n2_order and n2_kicks and hs['ok']) if len(rows) == n_starts else None))


def candidate(c):
    its = sorted(int(re.search(r'_it(\d+)\.json$', f.name).group(1)) for f in OUT.glob('S2_c%d_it*.json' % c))
    if not its:
        return dict(cand=c, run=False)
    last = its[-1]
    res = dict(cand=c, run=True, iterations=its, last=last, per_it={})
    retuned = []
    for it in its:
        d = C4.load(OUT / ('S2_c%d_it%d.json' % (c, it)))
        fin = d['final']; fb = d['final_boundary']
        s3f = OUT / ('S3_c%d_it%d.json' % (c, it))
        s3 = C4.load(s3f) if s3f.exists() else None
        for x in d.get('retuned', []):
            if x not in retuned:
                retuned.append(x)
        e = dict(f_in=d['f_in'], sAF=fb['p']['sAF'], t84=fb.get('t84'), sign=fb.get('sign'),
                 direction=fb.get('direction'), a=fb['a'], y=fb['y'], s=fb['s'], retuned=d.get('retuned'),
                 b_nonzero=fb.get('b_nonzero'), adm=fin.get('adm'), N1=fin.get('N1'), N2_hess=fin.get('N2_hess'),
                 N3=fin.get('N3'), N3_selfcons=fin.get('N3_selfcons'), N3_window=fin.get('N3_window'),
                 N3_longlived=fin.get('N3_longlived'), N4=fin.get('N4'), parity_ok=fin.get('parity_ok'),
                 Mh=fin.get('Mh'), Mh_dK1=fin.get('Mh_dK1'), k=fin.get('MWR_over_mR'), code=d.get('code'),
                 lowE=fin.get('lowE'),
                 S2a=None if not d.get('solved') else dict(a=d['solved_boundary']['a'], Mh=d['solved'].get('Mh'),
                                                           Mh_dK1=d['solved'].get('Mh_dK1'), N3=d['solved'].get('N3'),
                                                           k=d['solved'].get('MWR_over_mR'),
                                                           tb=(d['solved'].get('yuk') or {}).get('tb')),
                 S2b=None if 'S2c' not in d else dict(success=d['S2c'].get('success'),
                                                      exhausted=d['S2c'].get('exhausted'),
                                                      n_trials=len(d['S2c'].get('trials', [])),
                                                      trials=[(t.get('t84'), t.get('a'), t.get('Mh_dK1'), t.get('fail'))
                                                              for t in d['S2c'].get('trials', [])]),
                 solve=d.get('solve'), strict=d.get('strict'))
        if fin.get('adm'):
            b = fin['base']; gw = b['GW']; dk = fin.get('dk1') or {}; stb = dk.get('stability') or {}
            hs = fin.get('hess') or {}; iv = fin.get('iv_full') or {}; lv = fin.get('L_levels') or {}
            t2 = (fin.get('typeII') or {}).get('at_mR') or {}; mj = fin.get('majorana') or {}; yk = fin.get('yuk') or {}
            par = fin.get('parity') or {}
            e.update(conv=fin.get('conv'), v=gw['v'], MWR=gw['MWR'], B=gw['B'], tb=yk.get('tb'), RG=yk.get('RG'),
                     fit_res=None if not yk else abs(yk['dy']) + abs(yk['ds']), Enorm=yk.get('Enorm'),
                     dK1=dk.get('dK1'), lam_dK1=dk.get('lam_dK1'), long_lived=dk.get('long_lived'),
                     margin_min=stb.get('margin_min'), iv=iv.get('CW'), six_M_over_MWR=lv.get('six_M_over_MWR'),
                     L_levels=lv.get('M_over_MWR'), t2_c=(t2.get('c_eng') or [None])[0], t2_ratio=t2.get('ratio'),
                     hess=dict(nzero=hs.get('nzero'), rankT=hs.get('rankT'), n_neg=hs.get('n_neg'),
                               lowest_nonzero=hs.get('lowest_nonzero'), ok=hs.get('ok')),
                     hess_mirror=fin.get('hess_mirror'), Lh_min=b.get('Lh_min'), M_i=mj.get('M'),
                     f_mu_e=mj.get('f_mu_e'), second_doublet_gap=(fin.get('second_doublet') or {}).get('gap'),
                     parity=dict(at_Lb=(par.get('at_Lb') or {}).get('dV_max'), at_mR=(par.get('at_mR') or {}).get('dV_max'),
                                 at_mu_e=(par.get('at_mu_e') or {}).get('dV_max'),
                                 P_eng=(par.get('at_Lb') or {}).get('dV_P'), P_own=(par.get('at_Lb') or {}).get('dV_Pown'),
                                 P_half=(par.get('at_Lb') or {}).get('dV_Phalf'), gLgR=par.get('gL_minus_gR_max')))
        if s3 is not None:
            b = s3.get('best') or {}; ro = s3.get('readouts') or {}
            rv = ro.get('N6_residual_by_vt') or {}
            e['S3'] = dict(frame=s3.get('frame') is not None, N5=s3.get('N5'), N6=s3.get('N6'), rel=s3.get('rel'),
                           f_need=s3.get('f_need'), f_used=s3.get('f_used'), M_fit=s3.get('M_fit'),
                           vt_used=s3.get('vt_used'), vt_S1=(s3.get('fit_S1') or {}).get('vt'),
                           moved=s3.get('moved_vt') is not None, BR=b.get('BR_adm'), T_RH=b.get('T_RH'),
                           m_phi=b.get('m_phi'), z_p=b.get('z_p'), p=b.get('p'),
                           window=(s3.get('fixed_vt') or {}).get('window'),
                           n_adm_rows=(s3.get('fixed_vt') or {}).get('n_admitted'),
                           resid_by_vt={k: (None if (v is None or 'rel' not in v) else v['rel']) for k, v in rv.items()},
                           typeII=ro.get('typeII'), tuning=(ro.get('tuning') or {}).get('factor'))
        e['ORDER'] = order_merge(c, it)
        for nm, key in (('M', 'margin'), ('F', 'fine'), ('CMP', 'compare')):
            f = OUT / ('%s_c%d_it%d.json' % (nm, c, it))
            e[key] = C4.load(f) if f.exists() else None
        res['per_it'][it] = e
    e = res['per_it'][last]
    s3 = e.get('S3') or {}
    o = e.get('ORDER') or {}
    flags = dict(N1=e.get('N1'), N2=o.get('N2'), N3=e.get('N3'), N4=e.get('N4'), N5=s3.get('N5'), N6=s3.get('N6'))
    parity_all = all(res['per_it'][it].get('parity_ok') for it in its)
    stop = None
    for k in CHAIN:
        if not flags[k]:
            stop = k; break
    closed = last in (1, 2)
    if stop is None and not (closed and parity_all):
        stop = 'N6'
    notes = []
    if flags['N2'] is None and (stop == 'N2'):
        notes.append('N2 not evaluated (ORDER missing or incomplete): counts as not met')
    if stop is None or CHAIN.index(stop) > 1:
        pass
    if not closed:
        notes.append('last iteration is %d: not closed' % last)
    if not parity_all:
        notes.append('the parity control failed at a record')
    s2b = e.get('S2b') or {}
    incomplete = bool(s2b.get('exhausted') or (stop is not None and flags[stop] is None)
                      or (stop == 'N6' and flags['N6'] and not closed))
    res.update(flags=flags, parity_all=parity_all, closed=closed, stop=stop, outcome='JOINT' if stop is None else stop,
               depth=len(CHAIN) if stop is None else CHAIN.index(stop), retuned=retuned, notes=notes,
               incomplete=incomplete)
    return res


def fmt(x, f='%.6f'):
    return 'n/a' if x is None else (f % x)


def show(res):
    c = res['cand']; nm = 'K%d' % c
    if not res['run']:
        say('%s: NOT RUN' % nm); return
    say('%s: iterations %s, last %d; outcome %s; flags at the last iteration %s; re-tuned %s (n = %d); parity control '
        'at every record %s%s' % (nm, res['iterations'], res['last'], res['outcome'], res['flags'], res['retuned'],
                                  len(res['retuned']), res['parity_all'],
                                  '' if not res['studies'] else '; NOTES: ' + '; '.join(res['studies'])))
    for it in res['iterations']:
        e = res['per_it'][it]
        say('  iteration %d: f_in %s' % (it, e['f_in']))
        if not e.get('adm'):
            say('    INADMISSIBLE'); continue
        say('    direction: %s; sAF %.6f  t84 %s  sign %s  a %.10f  y %.10f  s %.10f  tan beta %s  re-tuned %s'
            % (e.get('direction'), e['sAF'], fmt(e.get('t84'), '%.10f'), fmt(e.get('sign'), '%+.0f'), e['a'], e['y'],
               e['s'], fmt(e.get('tb')), e['retuned']))
        if e.get('S2a'):
            say('    S2a solved (before any S2c): %s' % e['S2a'])
        say('    b (completed): %s' % e.get('b_nonzero'))
        lw = e.get('lowE') or {}
        say('    at m_R: E %s; c_84, c_85, c_86, c_93, c_125, c_127, c_128, c_136 %s'
            % (lw.get('E'), [(lw.get('c_mR') or {}).get(str(k)) for k in C4.SRC + C4.PART]))
        say('    GW %s  k = M_WR/m_R %s  v %.8e  M_WR %.8e  B %.7e   N1 %s' % (e.get('conv'), fmt(e['k'], '%.10f'), e['v'],
                                                                              e['MWR'], e['B'], e['N1']))
        say('    fit: RG %s  |dy|+|ds| %s  closes (S3) %s; |E| %s' % (fmt(e.get('RG'), '%+.2e'), fmt(e.get('fit_res'), '%.1e'),
                                                                     e['N3_selfcons'], fmt(e.get('Enorm'))))
        say('    M_h %s  with dK1 %s GeV  (dK1 %s, lambda(m_R) %s); in 122.2-128.2 %s; long-lived %s (margin %s)   N3 %s'
            % (fmt(e['Mh']), fmt(e['Mh_dK1']), fmt(e.get('dK1'), '%+.5e'), fmt(e.get('lam_dK1'), '%+.7f'), e['N3_window'],
               e.get('long_lived'), fmt(e.get('margin_min')), e['N3']))
        say('    (iv) %s   N4 %s' % (fmt(e.get('iv'), '%+.7f'), e['N4']))
        h = e.get('hess') or {}; hm = e.get('hess_mirror') or {}
        say('    Hessian at D5: zero modes %s (rank %s + 1), negative %s, lowest non-zero %s, ok %s; at the mirror image: '
            'zero modes %s, negative %s, lowest non-zero %s; Lam_h min %s   N2_hess %s'
            % (h.get('nzero'), h.get('rankT'), h.get('n_neg'), fmt(h.get('lowest_nonzero'), '%+.7f'), h.get('ok'),
               hm.get('nzero'), hm.get('n_neg'), fmt(hm.get('lowest_nonzero'), '%+.7f'), fmt(e.get('Lh_min'), '%.7f'),
               e['N2_hess']))
        say('    Delta_L M/M_WR %s; type II c %s (%s of the log); second doublet above the light one %s'
            % (e.get('L_levels'), fmt(e.get('t2_c'), '%.7f'), fmt(e.get('t2_ratio'), '%.5f'),
               fmt(e.get('second_doublet_gap'))))
        p = e.get('parity') or {}
        say('    parity control: max |V(P phi) - V(phi)| at Lambda_b: engine map %s, referee own map %s (P_(pi/2): %s); '
            'at m_R %s, at mu_e %s; max |g_L - g_R| %s -> %s'
            % (fmt(p.get('P_eng'), '%.2e'), fmt(p.get('P_own'), '%.2e'), fmt(p.get('P_half'), '%.2e'),
               fmt(p.get('at_mR'), '%.2e'), fmt(p.get('at_mu_e'), '%.2e'), fmt(p.get('gLgR'), '%.1e'), e.get('parity_ok')))
        say('    heavy masses (engine) %s; f(mu_e) %s' % (e.get('M_i'), e.get('f_mu_e')))
        if e.get('S2b'):
            s = e['S2b']
            say('    S2c: success %s, exhausted %s; trials (t84, a, M_h with dK1, fail): %s'
                % (s['success'], s['exhausted'], s['trials']))
        s3 = e.get('S3')
        if s3:
            say('    S3: frame %s; N5 %s (vt used %s, S1 vt %s, moved %s; P_F window %s; admitted rows %s); BR %s  T_RH %s '
                ' m_phi %s  z_p %s' % (s3['frame'], s3['N5'], s3['vt_used'], s3['vt_S1'], s3['moved'], s3['window'],
                                       s3['n_adm_rows'], fmt(s3['BR'], '%.6e'), fmt(s3['T_RH'], '%.6e'),
                                       fmt(s3['m_phi'], '%.6e'), s3['z_p']))
            say('        N6 %s: f_used/f_need - 1 = %s ; f_need %s ; fit masses %s' % (s3['N6'], s3['rel'], s3['f_need'],
                                                                                     s3['M_fit']))
            say('        N6 residual by vt (three families): %s' % s3['resid_by_vt'])
            t2 = s3.get('typeII') or {}
            say('        with the engine type-II coefficient: c %s (ratio to the frame c_eff %s), vt %s: fit %s admitted %s '
                'BR %s; cancellation factor %s' % (t2.get('c_eng'), t2.get('ratio_to_c_eff'), t2.get('vt_eng'),
                                                   t2.get('fit'), t2.get('admitted'), t2.get('BR'), s3.get('tuning')))
        else:
            say('    S3: not run')
        o = e.get('ORDER')
        if o is None:
            say('    ORDER: not run')
        elif o.get('N2') is None or 'groups' not in o:
            say('    ORDER: incomplete or no GW point: %s' % o)
        else:
            say('    ORDER: %d of %d starts; lowest %+.3e (%s; D5 %s, side %s); V(D5) %+.3e V(mirror) %+.3e; ends at D5 %d, '
                'at its mirror %d; lowest end that is neither: %s' % (o['n_rows'], o['n_starts'], o['lowest'],
                                                                     o['lowest_name'], o['lowest_isD5'], o['lowest_side'],
                                                                     o['V_D5'], o['V_D5L'], o['n_D5_R'], o['n_D5_L'],
                                                                     o['lowest_not_D5']))
            say('           by group: %s' % o['groups'])
            say('           ends with both triplets non-zero %d (lowest %s), of them with a doublet %d; plane scan %s'
                % (o['n_ends_both_triplets'], o['min_both_triplets'], o['n_ends_both_triplets_and_doublet'],
                   o['plane_scan']))
            say('           N2_order %s  N2_kicks %s  N2_hess %s (mirror %s)  ->  N2 %s' % (
                o['N2_order'], o['N2_kicks'], o['N2_hess'], (o.get('hess_mirror') or {}).get('ok'), o['N2']))
        m = e.get('margin')
        if m and 'V' in m:
            V = m['V']
            say('    margin: ' + '  '.join('%s %s%s' % (k, fmt(V[k].get('Mh')), '' if V[k].get('usable', True) else
                                                        ' (NOT USABLE)') for k in ('V0', 'V1', 'V2', 'V3', 'V4', 'V5',
                                                                                  'V6', 'V7') if k in V))
            say('            exact-spectra fit spreads (V2): %s, %s; (V3): %s, %s; second doublet above the light one %s; '
                'long-lived at each: %s' % (V['V2'].get('dl_1loop_spread'), V['V2'].get('dK1_spread'),
                                           V['V3'].get('dl_1loop_spread'), V['V3'].get('dK1_spread'),
                                           m.get('second_doublet_gap'), {k: V[k].get('long_lived') for k in V}))
            say('            V4-V7 re-solved amplitudes %s' % {k: V[k].get('a') for k in ('V4', 'V5', 'V6', 'V7') if k in V})
            say('            N3R (reported) %s (inner %s, outer %s, defined %s); over the usable variants %s'
                % (m.get('N3R'), m.get('N3R_inner'), m.get('N3R_outer'), m.get('N3R_defined'), m.get('N3R_usable_only')))
            if m.get('scale'):
                say('            scale x:        ' + '  '.join('%7.2f' % t['x'] for t in m['scale']))
                say('            B and v held:   ' + '  '.join('%7.3f' % t['Mh_B_held'] if t['Mh_B_held'] is not None
                                                               else '    n/a' for t in m['scale']))
                say('            B at mu\':       ' + '  '.join('%7.3f' % t['Mh_B_mu'] if t['Mh_B_mu'] is not None
                                                                else '    n/a' for t in m['scale']))
                say('            the second row leaves 122.2-128.2 at x = %s (ESTIMATE: linear in ln x between the two '
                    'neighbouring points; None = inside over the whole row)' % scale_exit(m['scale']))
            say('            deeper doublet point (ESTIMATE): %s' % m.get('doublet_point'))
        else:
            say('    margin: not run')
        f = e.get('fine')
        if f:
            say('    b84 factor: slope %s GeV per unit of the factor; edges (ESTIMATE): 128.2 at %s, 122.2 at %s; '
                'interval %s; points (factor, t84, a, M_h with dK1, N1, S3, long-lived) %s'
                % (f.get('slope_central'), f.get('edge_high_Mh'), f.get('edge_low_Mh'), f.get('interval'),
                   [(q['f'], q.get('t84'), q.get('a'), q.get('Mh_dK1'), q.get('N1'), q.get('S3'), q.get('long_lived'))
                    for q in f.get('points', [])]))
        else:
            say('    b84 factor: not run')
        cm = e.get('compare')
        if cm and 'rows' in cm:
            for nm_, q in cm['rows'].items():
                say('    compare %s: a %s tan beta %s k %s M_h %s / %s second doublet %s E %s c(m_R) %s'
                    % (nm_, fmt(q.get('a'), '%.10f'), fmt(q.get('tb')), fmt(q.get('k'), '%.10f'), fmt(q.get('Mh')),
                       fmt(q.get('Mh_dK1')), fmt(q.get('gap')), q.get('E'), q.get('c_mR')))
            say('    compare: GL-JN4 minus GL-JN2 %s' % cm['GLJN4_minus'].get('GLJN2'))
            say('    compare: GL-JN4 minus GL-JN3 %s' % cm['GLJN4_minus'].get('GLJN3'))
            say('    Newton from 0.6 and 1.5 times the amplitude (relative deviation of (a, y, s)): %s'
                % [(s_.get('start_factor'), s_.get('dev'), s_.get('fail')) for s_ in cm.get('other_starts', [])])
        else:
            say('    compare: not run')


def scale_exit(tab):
    """where the row 'B recomputed at mu' leaves the window: for each window edge the x between two neighbouring
    points of the table at which the row crosses it (linear in ln x). ESTIMATE."""
    import math
    out = {}
    pts = [(t['x'], t['Mh_B_mu']) for t in tab if t.get('Mh_B_mu') is not None]
    for edge in C4.MH_WINDOW:
        for (x0, m0), (x1, m1) in zip(pts[:-1], pts[1:]):
            if (m0 - edge) * (m1 - edge) < 0:
                lx = math.log(x0) + (edge - m0) * (math.log(x1) - math.log(x0)) / (m1 - m0)
                out[str(edge)] = round(math.exp(lx), 4)
    return out or None


def show_rule():
    out = {}
    for nm in ('RULE_tied', 'RULE_opp'):
        f = OUT / (nm + '.json')
        if not f.exists():
            say('%s: not run' % nm); continue
        d = C4.load(f); out[nm] = d
        say('%s (sign %+.0f): ok %s; rank %s; singular values %s; condition %s; residual %s; linearity %s (column %s)'
            % (nm, d['sign'], d['ok'], d['J_rank'], d['J_sv'], fmt(d['J_cond'], '%.4f'), fmt(d['residual'], '%.3e'),
               fmt(d['lin'], '%.3e'), d['lin_col']))
        say("    J' (rows vec E, columns 84, 85, 86, 93): %s" % d['J'])
        say('    E_R6 %s' % d['E_R6'])
        say("    b' (84, 85, 86, 93)   %s" % d['b'])
        say("    A's stored direction  %s" % d['b_A'])
        say("    ratio b'/b_A %s; |b'|/|b_A| %s; cos of the angle %s" % (d['ratio_to_A'], fmt(d['norm_ratio_to_A']),
                                                                         fmt(d['cos_angle_to_A'], '%.8f')))
        say('    full direction (eight entries): %s' % d['b_full_nonzero'])
    return out


def show_other():
    f = OUT / 'OTHER_c1_it0.json'
    if not f.exists():
        say('THE OTHER SIGN (K1, iteration 0): not run'); return None
    d = C4.load(f); rec = d.get('record') or {}
    say('THE OTHER SIGN (K1, iteration 0; reported, NOT part of the word): solve %s' % d.get('solve'))
    if rec.get('adm'):
        dk = rec.get('dk1') or {}; hs = rec.get('hess') or {}; hm = rec.get('hess_mirror') or {}
        par = (rec.get('parity') or {}).get('at_Lb') or {}
        say('    a %s; k %s; M_h %s / with dK1 %s; long-lived %s; (iv) %s; Hessian zero modes %s (rank %s + 1) negative %s '
            'lowest non-zero %s; mirror image V %s, lowest non-zero %s; flags %s'
            % (fmt(d['boundary']['a'], '%.10f'), fmt(rec.get('MWR_over_mR'), '%.10f'), fmt(rec.get('Mh')),
               fmt(rec.get('Mh_dK1')), dk.get('long_lived'), fmt((rec.get('iv_full') or {}).get('CW'), '%+.7f'),
               hs.get('nzero'), hs.get('rankT'), hs.get('n_neg'), fmt(hs.get('lowest_nonzero'), '%+.7f'),
               fmt(hm.get('V'), '%+.3e'), fmt(hm.get('lowest_nonzero'), '%+.7f'), d.get('flags')))
        say('    parity control at Lambda_b: under P_(pi/2) %s (the control); under the engine parity %s; under the '
            'referee own parity %s' % (fmt(par.get('dV_Phalf'), '%.2e'), fmt(par.get('dV_P'), '%.2e'),
                                       fmt(par.get('dV_Pown'), '%.2e')))
        say('    boundary (eight entries): %s' % d['boundary'].get('b_nonzero'))
    say('    against the tied S2a point (opposite, tied): %s' % d.get('against_tied'))
    return d


def main(run):
    outj = OUT / ('summary_run%d.json' % run); outt = OUT / ('summary_run%d_output.txt' % run)
    if outj.exists() or outt.exists():
        raise SystemExit('ABORT: summary run %d exists' % run)
    h, n = C4.prefix_hash()
    wit = C4.WITNESS.read_text(encoding='utf-8') if C4.WITNESS.exists() else ''
    say('GL-JN4 summary run %d %s ; protocol prefix %s (in the witness: %s)' % (run, C4.utc(), h, bool(h and h in wit)))
    ctl = {}
    for nm in ('C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7', 'C8'):
        fs = sorted(OUT.glob('%s_run*.json' % nm), key=lambda f: int(re.search(r'_run(\d+)\.json$', f.name).group(1)))
        ctl[nm] = None if not fs else bool(C4.load(fs[-1]).get('ok'))
    say('controls (last run of each): %s' % ctl)
    say('code now: %s' % C4.code_hashes())
    say()
    rules = show_rule()
    cs = [candidate(1), candidate(2)]
    for r in cs:
        say(); show(r)
    say()
    other = show_other()
    ran = [r for r in cs if r['run']]
    say()
    rt = rules.get('RULE_tied')
    if not all(ctl.values()):
        word = 'NO VERDICT (a control failed or is missing)'; best = None
    elif not ran or rt is None:
        word = 'NO VERDICT (no candidate was run)'; best = None
    else:
        best = sorted(ran, key=lambda r: (-r['depth'], len(r['retuned']), r['cand']))[0]
        if best['outcome'] == 'JOINT':
            word = 'GLJN4-JOINT (re-tuned %d)' % len(best['retuned'])
        else:
            word = WORD[best['stop']]
            if best['stop'] == 'N4':
                word += ' ((iv) sign)'
        if not rt['ok']:
            word += ' [RULE FAILED: point A direction with S2c]'
        if best['incomplete']:
            word += ' INCOMPLETE'
    say('VERDICT: %s' % word)
    if best is not None:
        say('deciding candidate: K%d (outcome %s; re-tuned %s; without counting the amplitude: %d); the other: %s'
            % (best['cand'], best['outcome'], best['retuned'], len([x for x in best['retuned'] if x != 'a']),
               [('K%d' % r['cand'], r['outcome'] if r['run'] else 'NOT RUN', r.get('retuned')) for r in cs
                if r is not best]))
    C4.dump(outj, dict(utc=C4.utc(), prefix=h, controls=ctl, code=C4.code_hashes(), rules=rules, candidates=cs,
                       other_sign=None if other is None else {k: v for k, v in other.items() if k != 'record'},
                       verdict=word, deciding=None if best is None else best['cand']))
    outt.write_text('\n'.join(LINES) + '\n', encoding='utf-8', newline='\n')


if __name__ == '__main__':
    main(int(sys.argv[1]))
