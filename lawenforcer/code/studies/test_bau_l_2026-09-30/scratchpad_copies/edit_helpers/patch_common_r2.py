"""Round-2 fixes to baul_common.py (referee r2): L-II-Y in L-II's union; pooled labels of V3-L, V-capG, V6-L; TUNE-EDGE
and the Delta <= 5 count; best R_pass = min(R_lo, 2 R_core_lo) at accepted non-DL2 hierarchical untuned points; flags on
the doublet-content label; L-II+ strict ranges in the verdict line; the CEILING/TUNE-EDGE thresholds typed and checked in
C0; the C1 (d) (iii) seed in C0's control-seed set; strict records (with the source card) on every labelled verdict."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import pathlib

p = pathlib.Path(str(_REPO / "code/scripts/baul_common.py"))
s = p.read_text(encoding='utf-8')


def rep(old, new, count=1):
    global s
    n = s.count(old)
    assert n == count, (n, old[:100])
    s = s.replace(old, new)


def rep_block(start, end, new):
    """Replace s[start marker : end marker) by new (the end marker is kept)."""
    global s
    i = s.index(start)
    j = s.index(end, i)
    assert s.count(start) == 1
    s = s[:i] + new + s[j:]


# ---- docstring ------------------------------------------------------------------------------------------------------
rep("""the per-point doublet quantities (w_L, sin^2 theta, tan theta, y_t^PS, mu_Phi/(kappa_L w_d)), the job runner, the labels
(Test BAU's per card; the L-II union with its untuned sub-scan L-II-U; RV-YT1 over L-II-Y and the y_t^PS <= 1 points; the
doublet-content label = the better of L-II and L-II+; EW-DOMINATED, CEILING), the verdict line and card F-L.  The Test BAU
scripts bau_common.py and bau_run.py are imported unchanged (their sha256 is pinned).""",
    """the per-point doublet quantities (w_L, sin^2 theta, tan theta, y_t^PS, mu_Phi/(kappa_L w_d)), the job runner, the labels
(Test BAU's per card; the L-II union of L-II and its sub-scans L-II-U and L-II-Y; the pooled labels of V3-L and V-capG
with the L-II union and of V6-L with the L-II union and L-II+; RV-YT1 over the y_t^PS <= 1 points of each union; the
doublet-content label = the better of L-II and L-II+, with its sub-flags; EW-DOMINATED, CEILING, TUNE-EDGE), the verdict
line and card F-L.  The Test BAU scripts bau_common.py and bau_run.py are imported unchanged (their sha256 is pinned).""")

rep("DRAFT_L = NOTES / 'protocol_draft_v3.txt'", "DRAFT_L = NOTES / 'protocol_draft_v4.txt'")

# ---- constants ------------------------------------------------------------------------------------------------------
rep("""YT_FLAG, CEIL_FRAC = 2.0, 0.9              # CEILING: every strict pass has y_t^PS > 2 or |vt| >= 0.9 vt_ceil
""", """YT_FLAG, CEIL_FRAC = 2.0, 0.9              # CEILING: every strict pass has y_t^PS > 2 or |vt| >= 0.9 vt_ceil
TUNE_EDGE = 9.0                            # TUNE-EDGE: every strict pass of every PASS history has Delta > 9
DELTA_GOOD = 5.0                           # reported: the number of strict passes with Delta <= 5
""")
rep("""             vt_ceil=2.519468732009486e-10, VT_HI_L=-9.598691027107778, vt_yt1=2.0231155068855378e-10,
             untuned_k=24.75)              # the numbers typed in the protocol (sec. 0.4)""",
    """             vt_ceil=2.519468732009486e-10, VT_HI_L=-9.598691027107778, vt_yt1=2.0231155068855378e-10,
             untuned_k=24.75, sin2_yt2=0.9473861956118746, sin2_ceilfrac=0.8849272553221676,
             yt_ceilfrac=1.352364035274489, tune_edge=9.0, delta_good=5.0)   # the numbers typed in the protocol (sec. 0.4)""")

# ---- implementation choices -------------------------------------------------------------------------------------------
rep("""    'the union labels (L-II with L-II-U; RV-YT1 over L-II-Y and the y_t^PS <= 1 points of L-II and L-II-U) follow '
    'Test BAU-S\\'s union rule: PASS if a strict pass exists in the union, FINE-TUNED-ONLY if a pass, otherwise from the '
    'component labels',""",
    """    'the union labels (L-II with L-II-U and L-II-Y; V3-L and V-capG pooled with the L-II union; V6-L pooled with the '
    'L-II union and L-II+; RV-YT1 over the y_t^PS <= 1 points of each union) follow Test BAU-S\\'s union rule: PASS if a '
    'strict pass exists in the union, FINE-TUNED-ONLY if a pass, otherwise from the component labels; every labelled '
    'verdict records its strict passes with their source card',
    'best R_pass = min(R_lo, 2 R_core_lo) over the accepted, non-DL2, HIERARCHICAL, untuned exact points: such a point is '
    'a strict pass iff R_pass >= R_thr (Test BAU\\'s pass rule)',""")

# ---- C0: the new typed constants and the C1 (d) (iii) control seed -----------------------------------------------
rep("""            ('L-II-U edge factor (TUNE^2 - 1)/4 (typed)', UNTUNED_K, TYPED['untuned_k'])]""",
    """            ('L-II-U edge factor (TUNE^2 - 1)/4 (typed)', UNTUNED_K, TYPED['untuned_k']),
            ('CEILING: sin^2 at y_t^PS = 2 (typed)', 1.0 - (MT_MR / (YT_FLAG * V174)) ** 2, TYPED['sin2_yt2']),
            ('CEILING: sin^2 at 0.9 vt_ceil (typed)', CEIL_FRAC * VT_CEIL / VT_EW, TYPED['sin2_ceilfrac']),
            ('CEILING: y_t^PS at 0.9 vt_ceil (typed)', doublet_of(CEIL_FRAC * VT_CEIL)['y_t_PS'], TYPED['yt_ceilfrac']),
            ('TUNE-EDGE threshold on Delta (typed)', TUNE_EDGE, TYPED['tune_edge']),
            ('reported Delta count threshold (typed)', DELTA_GOOD, TYPED['delta_good'])]""")
rep("""    ctrl = {S_CTRL_L + 10 * k for k in range(8)}""",
    """    ctrl = {S_CTRL_L + 10 * k for k in range(8)} | {S_CTRL_L + 15}          # + 15: C1 (d) (iii)""")

# ---- strict ranges, R_pass, job extras ------------------------------------------------------------------------------
rep("""    d['n_ceiling_points'] = sum(1 for e in strict if e['doublet']['ceiling_point'])
    md = [e['M'][e['dominant']] for e in strict if e.get('dominant') is not None]""",
    """    d['n_ceiling_points'] = sum(1 for e in strict if e['doublet']['ceiling_point'])
    d['n_delta_le_5'] = sum(1 for e in strict if float(e['Delta']) <= DELTA_GOOD)
    d['n_tune_edge'] = sum(1 for e in strict if float(e['Delta']) > TUNE_EDGE)
    md = [e['M'][e['dominant']] for e in strict if e.get('dominant') is not None]""")

rep_block("def best_R_lo(recs, cond):", "def job_extra(res, T_c, kind='R'):", '''def untuned_hier(e):
    return bool(e.get('hierarchical')) and float(e.get('Delta', 1.0)) <= B.TUNE


def r_pass(e):
    """min(R_lo, 2 R_core_lo): an accepted, non-DL2, HIERARCHICAL, untuned point is a strict pass iff r_pass >= R_thr
    (Test BAU's pass rule: R_lo >= R_thr and R_core_lo >= R_thr/2)."""
    return min(float(e['R_lo']), 2.0 * float(e['R_core_lo']))


def best_r_pass(points, cond=None):
    """The largest r_pass over the accepted, non-DL2, HIERARCHICAL, untuned points that satisfy cond (None if none)."""
    v = [r_pass(e) for e in points if e.get('accepted') and not e.get('DL2') and untuned_hier(e)
         and (cond is None or cond(e))]
    return max(v) if v else None


''')
rep("""               best_R_lo_untuned_hier=best_R_lo(allx, untuned_hier),
               best_R_lo_yt_le_1=best_R_lo(allx, lambda e: e['doublet']['yt_le_1']),""",
    """               best_R_pass=best_r_pass(allx),
               best_R_pass_yt_le_1=best_r_pass(allx, lambda e: e['doublet']['yt_le_1']),""")
rep("""        lines.append('  %s %s: RV-YT1 %s ; strict %d (EW-dominated %s, y_t bins %s, ceiling points %s) ; max |vt| %.10e '
                     'GeV (chart ceiling %.10e) ; sin^2 of accepted points %s ; best R_lo untuned hierarchical %s, '
                     'y_t <= 1 %s'
                     % (name, hist, lab_yt1_str(extra), extra['n_strict'], extra['strict'].get('n_ew_dominated'),
                        extra['strict'].get('n_yt_bins'), extra['strict'].get('n_ceiling_points'), extra['max_abs_vt'],
                        CHART_CEIL[chart], fmt_range(extra['sin2_range_accepted'], f='%.10g'),
                        fmt_num(extra['best_R_lo_untuned_hier']), fmt_num(extra['best_R_lo_yt_le_1'])))""",
    """        lines.append('  %s %s: RV-YT1 %s ; strict %d (EW-dominated %s, y_t bins %s, ceiling points %s, Delta %s, '
                     'Delta <= 5 %s, Delta > 9 %s) ; max |vt| %.10e GeV (chart ceiling %.10e) ; sin^2 of accepted '
                     'points %s ; best R_pass (hierarchical untuned) %s, y_t <= 1 %s'
                     % (name, hist, lab_yt1_str(extra), extra['n_strict'], extra['strict'].get('n_ew_dominated'),
                        extra['strict'].get('n_yt_bins'), extra['strict'].get('n_ceiling_points'),
                        fmt_range(extra['strict'].get('Delta'), f='%.9g'), extra['strict'].get('n_delta_le_5'),
                        extra['strict'].get('n_tune_edge'), extra['max_abs_vt'], CHART_CEIL[chart],
                        fmt_range(extra['sin2_range_accepted'], f='%.10g'), fmt_num(extra['best_R_pass']),
                        fmt_num(extra['best_R_pass_yt_le_1'])))""")

# ---- the labels -----------------------------------------------------------------------------------------------------
NEW_LABELS = '''def better(l1, l2):
    return l1 if B.RANK[l1] >= B.RANK[l2] else l2


FLAG_KEYS = ('marginal', 'ew_dominated', 'ceiling', 'tune_edge')
UNION_CARDS = ('L-II', 'L-II-U', 'L-II-Y')        # L-II's label: the union of the card and its two sub-scans


def card_flags(pass_strict_lists):
    """EW-DOMINATED, CEILING and TUNE-EDGE over the strict passes of the PASS histories (a list of lists of strict
    passes): each holds iff it holds at every strict pass of every PASS history."""
    if not pass_strict_lists:
        return False, False, False
    ew = all(s and all(e['doublet']['ew_dominated'] for e in s) for s in pass_strict_lists)
    ce = all(s and all(e['doublet']['ceiling_point'] for e in s) for s in pass_strict_lists)
    te = all(s and all(float(e['Delta']) > TUNE_EDGE for e in s) for s in pass_strict_lists)
    return bool(ew), bool(ce), bool(te)


def strict_of(exacts, passfn=None):
    """The strict passes (pass and HIERARCHICAL and not TUNED) among the accepted exact points."""
    passfn = passfn or _ORIG['passes']
    out = []
    for e in exacts:
        if e.get('accepted'):
            p, g = passfn(e)
            if p and g:
                out.append(e)
    return out


def strict_records(pairs):
    """Compact records of strict passes [(source card, exact point)] (for the report and for Test S)."""
    return [dict(card=n, cls=int(e['cls']), u=e['u'], seed_key=e.get('seed_key'), R_lo=e['R_lo'], R_hi=e['R_hi'],
                 R_core_lo=e['R_core_lo'], avt=e['avt'], sgn=e['sgn'], thvt=e.get('thvt'), Delta=e['Delta'],
                 ml=e['ml'], Sigma=e['Sigma'], mbb=e['mbb'], M=e['M'], doublet=e['doublet']) for n, e in pairs]


def card_verdict(name, rH1, rH2):
    """A card's own labels: per history, primary (the better history), MARGINAL, the sub-flags, the rule variants, the
    strict ranges and the strict records."""
    s1, s2 = rH1['summary'], rH2['summary']
    x1, x2 = rH1['extra'], rH2['extra']
    v = {}
    for key, get in (('label', lambda s, x: s['label']), ('label_RV_HIER10', lambda s, x: s['label_RV_HIER10']),
                     ('label_RV_TUNE100', lambda s, x: s['label_RV_TUNE100']),
                     ('label_RV_SEQ', lambda s, x: s['label_RV_SEQ']), ('label_RV_YT1', lambda s, x: x['label_RV_YT1'])):
        l1, l2 = get(s1, x1), get(s2, x2)
        v[key] = dict(primary=better(l1, l2), H1=l1, H2=l2)
    v['marginal'] = bool((s1['label'] == 'PASS' and s1['marginal']) or (s2['label'] == 'PASS' and s2['marginal'])) \\
        and not ((s1['label'] == 'PASS' and not s1['marginal']) or (s2['label'] == 'PASS' and not s2['marginal']))
    strict = {'H1': strict_of(rH1['res']['exact']), 'H2': strict_of(rH2['res']['exact'])}
    v['ew_dominated'], v['ceiling'], v['tune_edge'] = card_flags(
        [strict[h] for h, s in (('H1', s1), ('H2', s2)) if s['label'] == 'PASS'])
    v['reasons'] = dict(H1=s1.get('theory_limited_reasons', []), H2=s2.get('theory_limited_reasons', []))
    v['RV_YT1_reasons'] = dict(H1=x1.get('RV_YT1_reasons', []), H2=x2.get('RV_YT1_reasons', []))
    v['strict'] = dict(H1=x1['strict'], H2=x2['strict'])
    v['strict_records'] = {h: strict_records([(name, e) for e in strict[h]]) for h in ('H1', 'H2')}
    v['kind'] = x1.get('kind', 'R')
    return v


def pool_points(comps):
    """[(source card, exact point)] over the components [(card, job result)]."""
    return [(n, e) for n, r in comps for e in r['res']['exact']]


def history_union(comp_labels, pairs, passfn=None):
    """Test BAU-S's union rule for one history over pooled exact points [(card, point)]: PASS if some strict pass,
    FINE-TUNED-ONLY if some pass; with no pass, FAIL only if every component is FAIL or EMPTY with at least one FAIL, EMPTY
    only if all are EMPTY, otherwise THEORY-LIMITED if any component is THEORY-LIMITED, else SEARCH-LIMITED.  Returns
    (label, strict, passing) as lists of (card, point)."""
    passfn = passfn or _ORIG['passes']
    strict, passing = [], []
    for n, e in pairs:
        if e.get('accepted'):
            p, g = passfn(e)
            if p:
                passing.append((n, e))
                if g:
                    strict.append((n, e))
    if strict:
        return 'PASS', strict, passing
    if passing:
        return 'FINE-TUNED-ONLY', strict, passing
    vals = set(comp_labels)
    if vals <= {'FAIL', 'EMPTY'} and 'FAIL' in vals:
        lab = 'FAIL'
    elif vals == {'EMPTY'}:
        lab = 'EMPTY'
    elif 'THEORY-LIMITED' in vals:
        lab = 'THEORY-LIMITED'
    else:
        lab = 'SEARCH-LIMITED'
    return lab, strict, passing


UNION_KEYS = {'label': dict(), 'label_RV_HIER10': dict(hier_key='hierarchical_alt'),
              'label_RV_TUNE100': dict(tune=B.TUNE_ALT), 'label_RV_SEQ': dict(seq=True)}


def pooled_verdict(parts, T_c_by_h, kind='R'):
    """Labels over the union of the exact points of the components (protocol sec. 3), with Test BAU-S's union rule: the
    primary label and RV-HIER10, RV-TUNE100, RV-SEQ with their pass rules; RV-YT1 over the components' points with
    y_t^PS <= 1 (component labels: their RV-YT1 labels); MARGINAL and the sub-flags on the pooled strict passes; the
    strict ranges and records (with the source card); the components' own labels.
    parts: {history: [(card, job result), ...]}."""
    v = {}
    strict_by, marg_by, reasons_by = {}, {}, {}
    for key, kw in UNION_KEYS.items():
        labs = {}
        for h, comps in parts.items():
            lab, strict, passing = history_union([r['summary'][key] for n, r in comps], pool_points(comps),
                                                 lambda e, kw=kw: _ORIG['passes'](e, **kw))
            labs[h] = lab
            if key == 'label':
                strict_by[h] = strict
                marg_by[h] = bool(lab == 'PASS' and max(e['R_lo'] for n, e in strict) < 3 * B.R_THR)
                reasons_by[h] = (_clean_reasons([x for n, r in comps
                                                 for x in r['summary'].get('theory_limited_reasons', [])
                                                 if r['summary']['label'] == 'THEORY-LIMITED'])
                                 if lab == 'THEORY-LIMITED' else [])
        v[key] = dict(primary=better(labs['H1'], labs['H2']), H1=labs['H1'], H2=labs['H2'])
    labs, rs_by = {}, {}
    for h, comps in parts.items():
        pts = pool_points(comps)
        lab, _, _ = history_union([r['extra']['label_RV_YT1'] for n, r in comps],
                                  [(n, e) for n, e in pts if e['doublet']['yt_le_1']], passes_yt1)
        labs[h] = lab
        rs = []
        if lab == 'THEORY-LIMITED':
            if any(e.get('accepted') and _ORIG['passes'](e)[0] and not e['doublet']['yt_le_1'] for n, e in pts):
                rs.append('yt')
            rs += [x for n, r in comps for x in (r['extra'].get('RV_YT1_reasons') or [])
                   if r['extra']['label_RV_YT1'] == 'THEORY-LIMITED']
        rs_by[h] = _clean_reasons(rs)
    v['label_RV_YT1'] = dict(primary=better(labs['H1'], labs['H2']), H1=labs['H1'], H2=labs['H2'])
    v['RV_YT1_reasons'] = rs_by
    lab_ = v['label']
    v['marginal'] = bool((lab_['H1'] == 'PASS' and marg_by['H1']) or (lab_['H2'] == 'PASS' and marg_by['H2'])) and \\
        not ((lab_['H1'] == 'PASS' and not marg_by['H1']) or (lab_['H2'] == 'PASS' and not marg_by['H2']))
    v['ew_dominated'], v['ceiling'], v['tune_edge'] = card_flags(
        [[e for n, e in strict_by[h]] for h in ('H1', 'H2') if lab_[h] == 'PASS'])
    v['reasons'] = reasons_by
    v['strict'] = {h: strict_ranges([e for n, e in strict_by[h]], T_c_by_h[h], kind) for h in ('H1', 'H2')}
    v['strict_records'] = {h: strict_records(strict_by[h]) for h in ('H1', 'H2')}
    v['components'] = {n: dict(H1=r1['summary']['label'], H2=r2['summary']['label'])
                       for (n, r1), (_, r2) in zip(parts['H1'], parts['H2'])}
    v['kind'] = kind
    return v


def doublet_content(v_lii, v_plus):
    """The doublet-content (cone) label: the better of L-II (X-parity P; the union) and L-II+ (X-parity P o Z2^L), with the
    parity that gives it and that card's sub-flags (both: the flags both carry)."""
    a, b = v_lii['label']['primary'], v_plus['label']['primary']
    if B.RANK[a] > B.RANK[b]:
        out, src = dict(label=a, parity=PARITY['L-II']), [v_lii]
    elif B.RANK[b] > B.RANK[a]:
        out, src = dict(label=b, parity=PARITY['L-II+']), [v_plus]
    else:
        out, src = dict(label=a if a == b else '%s/%s' % (a, b), parity='both'), [v_lii, v_plus]
    out.update(L_II=a, L_II_plus=b)
    out.update({k: all(bool(x.get(k)) for x in src) for k in FLAG_KEYS})
    return out


def assemble(tasks, results):
    """Labels of every card (its own), the L-II union, the pooled labels and the composite items (protocol sec. 3)."""
    by = {}
    for t in tasks:
        by.setdefault(t[1], {})[t[9]] = results[t[0]]
    V = {name: card_verdict(name, d['H1'], d['H2']) for name, d in by.items()}
    T_c = {h: B.HISTORIES[h]['T_c'] for h in ('H1', 'H2')}
    union = {h: [(n, by[n][h]) for n in UNION_CARDS] for h in ('H1', 'H2')}
    V['L-II union'] = pooled_verdict(union, T_c)
    V['V3-L pooled'] = pooled_verdict({h: [('V3-L', by['V3-L'][h])] + union[h] for h in ('H1', 'H2')}, T_c)
    V['V-capG pooled'] = pooled_verdict({h: [('V-capG', by['V-capG'][h])] + union[h] for h in ('H1', 'H2')}, T_c)
    V['V6-L pooled'] = pooled_verdict({h: [('V6-L', by['V6-L'][h])] + union[h] + [('L-II+', by['L-II+'][h])]
                                       for h in ('H1', 'H2')}, T_c, kind='C')
    V['doublet content'] = doublet_content(V['L-II union'], V['L-II+'])
    V['bests'] = {}
    for h in ('H1', 'H2'):
        pts = [e for n, e in pool_points(union[h])]
        V['bests'][h] = dict(untuned_hierarchical=best_r_pass(pts),
                             yt_le_1=best_r_pass(pts, lambda e: e['doublet']['yt_le_1']))
    return V


def _flags(v):
    return (' (MARGINAL)' if v.get('marginal') else '') + (' EW-DOMINATED' if v.get('ew_dominated') else '') + \\
        (' CEILING' if v.get('ceiling') else '') + (' TUNE-EDGE' if v.get('tune_edge') else '')


def verdict_line(V, FL, fl_status='ok'):
    def lab(n, key='label', flags=True):
        x = V[n][key]
        return '%s%s [H1 %s, H2 %s]' % (x['primary'], _flags(V[n]) if (flags and key == 'label') else '', x['H1'], x['H2'])

    def rngs(n):
        out = []
        for h in ('H1', 'H2'):
            d = V[n]['strict'][h]
            if not d.get('n_strict'):
                out.append('%s none' % h)
                continue
            out.append('%s m1 %s meV Sigma %s meV mbb %s meV sin2 %s y_t %s tan %s Delta %s (Delta <= 5: %d of %d)' % (
                h, fmt_range(d['ml'], 1e3), fmt_range(d['Sigma'], 1e3), fmt_range(d['mbb'], 1e3),
                fmt_range(d['sin2'], f='%.6g'), fmt_range(d['y_t_PS'], f='%.4g'), fmt_range(d['tan_theta'], f='%.4g'),
                fmt_range(d['Delta'], f='%.9g'), d['n_delta_le_5'], d['n_strict']))
        return ', '.join(out)
    dc = V['doublet content']
    U = V['L-II union']
    bs = V['bests']
    fl = FL.get('counts') if FL else None
    line = ('Test BAU-L: doublet content (cone) %s%s under %s ; L-II (X-parity P, with L-II-U and L-II-Y) %s ; L-II+ '
            '(X-parity P o Z2^L) %s ; strict ranges L-II %s ; strict ranges L-II+ %s ; RV-YT1 (y_t <= 1 points of the '
            'L-II union) %s ; RV-HIER10 %s, RV-TUNE100 %s, RV-SEQ %s ; best R_pass (hierarchical untuned, L-II union) H1 '
            '%s H2 %s, y_t <= 1 H1 %s H2 %s ; V3-L (+ L-II union) %s ; V4-L (IO) %s ; V-capG (+ L-II union) %s ; option 1 '
            '(Test M content) V6-L (+ L-II union + L-II+) %s ; F-L: %s'
            % (dc['label'], _flags(dc), dc['parity'], lab('L-II union'), lab('L-II+'), rngs('L-II union'),
               rngs('L-II+'), lab('L-II union', 'label_RV_YT1', False), U['label_RV_HIER10']['primary'],
               U['label_RV_TUNE100']['primary'], U['label_RV_SEQ']['primary'], fmt_num(bs['H1']['untuned_hierarchical']),
               fmt_num(bs['H2']['untuned_hierarchical']), fmt_num(bs['H1']['yt_le_1']), fmt_num(bs['H2']['yt_le_1']),
               lab('V3-L pooled'), lab('V4-L'), lab('V-capG pooled'), lab('V6-L pooled'), fl))
    if fl_status != 'ok':
        line += '; card F-L FAILED'
    return line


'''
i0 = s.index("def better(l1, l2):")
j0 = s.index("# card F-L (determination")
k0 = s.rindex('\n', 0, j0 - 1) + 1          # the separator line before "# card F-L"
assert s[k0:j0].startswith('# ====') and s.count("def better(l1, l2):") == 1
s = s[:i0] + NEW_LABELS + s[k0:]

p.write_bytes(s.encode('utf-8'))
print('patched', len(s))
