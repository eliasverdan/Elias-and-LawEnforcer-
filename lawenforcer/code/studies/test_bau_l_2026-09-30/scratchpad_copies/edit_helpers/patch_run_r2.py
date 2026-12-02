"""Round-2 fixes to baul_run.py: the pooled labels, the own labels, TUNE-EDGE, the Delta counts and R_pass bests."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import pathlib

p = pathlib.Path(str(_REPO / "code/scripts/baul_run.py"))
s = p.read_text(encoding='utf-8')


def rep(old, new):
    global s
    assert s.count(old) == 1, old[:100]
    s = s.replace(old, new)


rep("""Jobs (each in H1 and H2, one pool, longest first; the record keys are '<card>|<history>'): L-II (X-parity P, vt < 0) and
L-II+ (X-parity P o Z2^L, vt > 0), co-decisive, primary sizes; V-capG and V6-L (option 1's complex vt), primary sizes;
V3-L, V4-L and the sub-scans L-II-U (untuned edge) and L-II-Y (ceiling at the RV-YT1 threshold), variant sizes.  Card
F-L in the main process.""",
    """Jobs (each in H1 and H2, one pool, longest first; the record keys are '<card>|<history>'): L-II (X-parity P, vt < 0) and
L-II+ (X-parity P o Z2^L, vt > 0), co-decisive, primary sizes; V-capG and V6-L (option 1's complex vt), primary sizes;
V3-L, V4-L and the sub-scans L-II-U (untuned edge) and L-II-Y (ceiling at the RV-YT1 threshold), variant sizes.  L-II's
label is taken over the union L-II + L-II-U + L-II-Y; V3-L and V-capG are pooled with that union, V6-L with it and
L-II+.  Card F-L in the main process.""")

rep('''def print_card(name, v):
    say('  %-12s %-16s [H1 %s, H2 %s]%s | RV-YT1 %s [H1 %s, H2 %s] | RV-HIER10 %s | RV-TUNE100 %s | RV-SEQ %s | reasons '
        '%s' % (name, v['label']['primary'], v['label']['H1'], v['label']['H2'], L._flags(v),
                v['label_RV_YT1']['primary'], v['label_RV_YT1']['H1'], v['label_RV_YT1']['H2'],
                v['label_RV_HIER10']['primary'], v['label_RV_TUNE100']['primary'], v['label_RV_SEQ']['primary'],
                v['reasons']))
    for h in ('H1', 'H2'):
        d = v['strict'][h]
        if d.get('n_strict'):
            say('     %s strict %d: m1 %s meV Sigma %s meV mbb %s meV |vt| %s GeV%s sin2 %s tan %s mu/(kL wd) %s w_L %s GeV '
                'y_t %s (bins %s) Delta %s classes %s M_dom %s z_dom %s (EW-dominated %d, ceiling points %d)'
                % (h, d['n_strict'], L.fmt_range(d['ml'], 1e3), L.fmt_range(d['Sigma'], 1e3),
                   L.fmt_range(d['mbb'], 1e3), L.fmt_range(d['avt'], f='%.6g'),
                   (' arg vt %s' % L.fmt_range(d['thvt'], f='%.4g')) if d.get('thvt') else '',
                   L.fmt_range(d['sin2'], f='%.8g'), L.fmt_range(d['tan_theta'], f='%.4g'),
                   L.fmt_range(d['mu_over_kLwd'], f='%.4g'), L.fmt_range(d['w_L'], f='%.6g'),
                   L.fmt_range(d['y_t_PS'], f='%.4g'), d['n_yt_bins'], L.fmt_range(d['Delta']), d['classes'],
                   L.fmt_range(d['M_dom']), L.fmt_range(d['z_dom']), d['n_ew_dominated'], d['n_ceiling_points']))
''', '''def print_card(name, v):
    say('  %-14s %-16s [H1 %s, H2 %s]%s | RV-YT1 %s [H1 %s, H2 %s] | RV-HIER10 %s | RV-TUNE100 %s | RV-SEQ %s | reasons '
        '%s%s' % (name, v['label']['primary'], v['label']['H1'], v['label']['H2'], L._flags(v),
                  v['label_RV_YT1']['primary'], v['label_RV_YT1']['H1'], v['label_RV_YT1']['H2'],
                  v['label_RV_HIER10']['primary'], v['label_RV_TUNE100']['primary'], v['label_RV_SEQ']['primary'],
                  v['reasons'], (' | components (own labels) %s' % v['components']) if v.get('components') else ''))
    for h in ('H1', 'H2'):
        d = v['strict'][h]
        if d.get('n_strict'):
            cards = sorted({r['card'] for r in v['strict_records'][h]})
            say('     %s strict %d (from %s): m1 %s meV Sigma %s meV mbb %s meV |vt| %s GeV%s sin2 %s tan %s mu/(kL wd) %s '
                'w_L %s GeV y_t %s (bins %s) Delta %s (<= 5: %d, > 9: %d) classes %s M_dom %s z_dom %s (EW-dominated %d, '
                'ceiling points %d)'
                % (h, d['n_strict'], ', '.join(cards), L.fmt_range(d['ml'], 1e3), L.fmt_range(d['Sigma'], 1e3),
                   L.fmt_range(d['mbb'], 1e3), L.fmt_range(d['avt'], f='%.6g'),
                   (' arg vt %s' % L.fmt_range(d['thvt'], f='%.4g')) if d.get('thvt') else '',
                   L.fmt_range(d['sin2'], f='%.8g'), L.fmt_range(d['tan_theta'], f='%.4g'),
                   L.fmt_range(d['mu_over_kLwd'], f='%.4g'), L.fmt_range(d['w_L'], f='%.6g'),
                   L.fmt_range(d['y_t_PS'], f='%.4g'), d['n_yt_bins'], L.fmt_range(d['Delta'], f='%.9g'),
                   d['n_delta_le_5'], d['n_tune_edge'], d['classes'], L.fmt_range(d['M_dom']), L.fmt_range(d['z_dom']),
                   d['n_ew_dominated'], d['n_ceiling_points']))
''')

rep("""    dc = V['doublet content']
    say('  doublet content (cone): %s under %s  [L-II %s ; L-II+ %s]' % (dc['label'], dc['parity'], dc['L_II'],
                                                                        dc['L_II_plus']))
    print_card('L-II union', V['L-II union'])
    for name in [s[0] for s in L.job_specs()]:
        print_card(name, V[name])
    say('  best R_lo among accepted untuned hierarchical points (L-II + L-II-U): H1 %s, H2 %s ; among points with '
        'y_t^PS <= 1 (L-II + L-II-U + L-II-Y): H1 %s, H2 %s'
        % (L.fmt_num(V['bests']['H1']['untuned_hierarchical']), L.fmt_num(V['bests']['H2']['untuned_hierarchical']),
           L.fmt_num(V['bests']['H1']['yt_le_1']), L.fmt_num(V['bests']['H2']['yt_le_1'])))
    say('  RV-YT1 (L-II-Y + the y_t^PS <= 1 points of L-II and L-II-U): %s [H1 %s, H2 %s] reasons %s'
        % (V['L-II union']['label_RV_YT1']['primary'], V['L-II union']['label_RV_YT1']['H1'],
           V['L-II union']['label_RV_YT1']['H2'], V['L-II union']['RV_YT1_reasons']))""",
    """    dc = V['doublet content']
    say('  doublet content (cone): %s%s under %s  [L-II union %s ; L-II+ %s]' % (dc['label'], L._flags(dc), dc['parity'],
                                                                               dc['L_II'], dc['L_II_plus']))
    say('  labels as printed in the verdict line (the L-II union, L-II+, the pooled labels, V4-L):')
    for name in ('L-II union', 'L-II+', 'V3-L pooled', 'V4-L', 'V-capG pooled', 'V6-L pooled'):
        print_card(name, V[name])
    say('  own labels of every card (recorded; the components of the unions):')
    for name in [s[0] for s in L.job_specs()]:
        print_card(name, V[name])
    say('  best R_pass = min(R_lo, 2 R_core_lo) over the accepted, non-DL2, hierarchical, untuned points of the L-II union '
        '(a strict pass iff >= R_thr = %.6f): H1 %s, H2 %s ; of those with y_t^PS <= 1: H1 %s, H2 %s'
        % (B.R_THR, L.fmt_num(V['bests']['H1']['untuned_hierarchical']),
           L.fmt_num(V['bests']['H2']['untuned_hierarchical']), L.fmt_num(V['bests']['H1']['yt_le_1']),
           L.fmt_num(V['bests']['H2']['yt_le_1'])))
    say('  RV-YT1 (the y_t^PS <= 1 points of the L-II union): %s [H1 %s, H2 %s] reasons %s'
        % (V['L-II union']['label_RV_YT1']['primary'], V['L-II union']['label_RV_YT1']['H1'],
           V['L-II union']['label_RV_YT1']['H2'], V['L-II union']['RV_YT1_reasons']))""")

rep("""                     constants=dict(vt_EW=L.VT_EW, vt_ceil=L.VT_CEIL, VT_HI_L=L.VT_HI_L, sin2_pert=L.SIN2_PERT,
                                    vt_yt1=L.VT_YT1, untuned_k=L.UNTUNED_K, w_d=L.W_D, sin2_yt1=L.SIN2_YT1,
                                    cap=L.CAP, cap_G=L.CAP_G, S_SCAN=L.S_SCAN_L),""",
    """                     constants=dict(vt_EW=L.VT_EW, vt_ceil=L.VT_CEIL, VT_HI_L=L.VT_HI_L, sin2_pert=L.SIN2_PERT,
                                    vt_yt1=L.VT_YT1, untuned_k=L.UNTUNED_K, w_d=L.W_D, sin2_yt1=L.SIN2_YT1,
                                    cap=L.CAP, cap_G=L.CAP_G, S_SCAN=L.S_SCAN_L, tune_edge=L.TUNE_EDGE,
                                    delta_good=L.DELTA_GOOD, yt_flag=L.YT_FLAG, ceil_frac=L.CEIL_FRAC),""")
p.write_bytes(s.encode('utf-8'))
print('patched', len(s))
