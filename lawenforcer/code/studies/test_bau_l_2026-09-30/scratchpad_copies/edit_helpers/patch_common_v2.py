"""Patch baul_common.py for the author's decisions (ceiling, V6-L)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import pathlib

p = pathlib.Path(str(_REPO / "code/scripts/baul_common.py"))
s = p.read_text(encoding='utf-8')


def rep(a, b):
    global s
    assert s.count(a) == 1, 'pattern not unique/missing: ' + a[:80]
    s = s.replace(a, b)


rep("DRAFT_L = NOTES / 'protocol_draft_v1.txt'",
    "DRAFT_L = NOTES / 'protocol_draft_v2.txt'")

rep("""VT_HI_L = math.log10(VT_EW * (1.0 - B.U_EPS))   # chart ceiling of card L-II (Test BAU's chart with h -> this value)
MT_MR = float(B.IN['MD'][2])               # m_t(m_R) = 79.823 GeV (DIP's T0 Dirac mass, dip_run.json via Test BAU's K0)
""", """MT_MR = float(B.IN['MD'][2])               # m_t(m_R) = 79.823 GeV (DIP's T0 Dirac mass, dip_run.json via Test BAU's K0)
YT_PERT = math.sqrt(4 * math.pi)           # the decisive ceiling: y_t^PS(m_R) <= sqrt(4 pi)
SIN2_PERT = 1.0 - (MT_MR / (V174 * YT_PERT)) ** 2           # = 0.9832525059135196
VT_CEIL = min(VT_EW * (1.0 - B.U_EPS), SIN2_PERT * VT_EW)   # = 0.98325 vt_EW = 2.5194687320094863e-10 GeV
VT_HI_L = math.log10(VT_CEIL)              # chart ceiling of L-II, V3-L, V4-L, V-capG and V6-L (V-sgn: with w sigma_1^2/4)
""")

rep("""YT_PERT = math.sqrt(4 * math.pi)           # reported only: strict passes with y_t^PS <= sqrt(4 pi) (sin^2 <= 0.98325)
""", "")

rep("""             cap_G=3.753094693888588e14, m_t=79.82319316226037)      # the numbers typed in the protocol (sec. 0.4)""",
    """             cap_G=3.753094693888588e14, m_t=79.82319316226037, sin2_pert=0.9832525059135196,
             vt_ceil=2.5194687320094863e-10, VT_HI_L=-9.598691027107778)   # the numbers typed in the protocol (sec. 0.4)""")

rep("""    'the chart of |vt| is the frozen vt_chart and _vt_mp with VT_HI = log10(vt_EW (1 - 1e-9)); a card keeps the eight '
    'classes of its sign (L-II and its variants s = -1, ids 0-7; V-sgn s = +1, ids 8-15)',""",
    """    'the chart of |vt| is the frozen vt_chart and _vt_mp with VT_HI = log10(min(vt_EW (1 - 1e-9), 0.98325 vt_EW)), the '
    'y_t^PS <= sqrt(4 pi) ceiling; a card keeps the eight classes of its sign (L-II, V3-L, V4-L, V-capG: s = -1, ids '
    '0-7; V-sgn: s = +1, ids 8-15; V6-L: Test BAU\\'s complex-vt card, kind C, its eight branch classes 0-7)',""")

rep("""    'exact point at |vt| >= vt_EW or of the wrong sign raises (the job is INCOMPLETE)',""",
    """    'exact point above the chart ceiling or of the wrong sign raises (the job is INCOMPLETE)',""")

# seeds: job_specs now carries the kind
rep("""    for name, vi, kw, sizes, sgn, cap in job_specs():
        ids = range(0, 8) if sgn < 0 else range(8, 16)""",
    """    for name, vi, kind, kw, sizes, sgn, cap in job_specs():
        ids = range(8, 16) if sgn > 0 else range(0, 8)""")

rep("""    ok_s = (len(mine) == 160) and not (mine7 & other7) and not (ctrl & ctrl_other)
    log('C0 scan seeds: %d (5 jobs x 8 classes x 2 keys x 2 histories), disjoint (with the calibration offsets +7) '""",
    """    ok_s = (len(mine) == 192) and not (mine7 & other7) and not (ctrl & ctrl_other)
    log('C0 scan seeds: %d (6 jobs x 8 classes x 2 keys x 2 histories), disjoint (with the calibration offsets +7) '""")

rep("""            ('m_t(m_R) = T0 Dirac mass 3 (typed)', MT_MR, TYPED['m_t'])]""",
    """            ('m_t(m_R) = T0 Dirac mass 3 (typed)', MT_MR, TYPED['m_t']),
            ('sin^2 of the ceiling y_t^PS = sqrt(4 pi) (typed)', SIN2_PERT, TYPED['sin2_pert']),
            ('chart ceiling min(vt_EW (1 - 1e-9), sin^2 vt_EW) (typed)', VT_CEIL, TYPED['vt_ceil']),
            ('VT_HI_L = log10 of the ceiling (typed)', VT_HI_L, TYPED['VT_HI_L'])]""")

rep("""    log('C0 vt_EW = %.10e GeV ; chart ceiling vt_EW (1 - 1e-9) ; sin^2 threshold of RV-YT1 %.6f' % (VT_EW, SIN2_YT1))""",
    """    log('C0 vt_EW = %.10e GeV ; chart ceiling %.10e GeV (y_t^PS = sqrt(4 pi), sin^2 %.10f ; below vt_EW (1 - 1e-9): %s) ; '
        'sin^2 threshold of RV-YT1 %.6f' % (VT_EW, VT_CEIL, SIN2_PERT, VT_CEIL < VT_EW * (1 - B.U_EPS), SIN2_YT1))""")

# per-point doublet quantities
rep("""    return dict(w_L=math.sqrt(2.0 * W_BAU * avt), sin2=sin2, y_t_PS=yt, inside_edge=bool(avt < VT_EW),
                yt_le_1=bool(sin2 <= SIN2_YT1), yt_le_sqrt4pi=bool(yt <= YT_PERT), ew_dominated=bool(sin2 > SIN2_EWDOM))""",
    """    return dict(w_L=math.sqrt(2.0 * W_BAU * avt), sin2=sin2, y_t_PS=yt, inside_edge=bool(avt < VT_EW),
                inside_L=bool(avt <= VT_CEIL * (1 + 1e-12)), yt_le_1=bool(sin2 <= SIN2_YT1),
                yt_le_sqrt4pi=bool(yt <= YT_PERT * (1 + 1e-12)), ew_dominated=bool(sin2 > SIN2_EWDOM))""")

rep("""    \"\"\"Adds the doublet record to every exact point; raises on a point of the wrong sign or at |vt| >= vt_EW (the chart
    makes both impossible).\"\"\"
    for e in res['exact']:
        if e.get('sgn') != sgn:
            raise RuntimeError('exact point of the wrong sign (%s) in a card of sign %+d' % (e.get('sgn'), sgn))
        if not (float(e['avt']) < VT_EW):
            raise RuntimeError('exact point at |vt| = %.6e >= vt_EW' % float(e['avt']))""",
    """    \"\"\"Adds the doublet record to every exact point; raises on a point of the wrong sign (0 for the complex card V6-L) or
    above the chart ceiling (the chart makes both impossible).\"\"\"
    for e in res['exact']:
        if e.get('sgn') != sgn:
            raise RuntimeError('exact point of the wrong sign (%s) in a card of sign %+d' % (e.get('sgn'), sgn))
        if not (float(e['avt']) <= VT_CEIL * (1 + 1e-12)):
            raise RuntimeError('exact point at |vt| = %.10e above the chart ceiling %.10e' % (float(e['avt']), VT_CEIL))""")

# jobs
rep("""def job_specs():
    \"\"\"(name, variant index, card keywords, sizes, sign of vt, cap).\"\"\"
    return [('L-II', 0, dict(), R.SIZES['primary'], -1, CAP),
            ('V-sgn', 1, dict(), R.SIZES['primary'], +1, CAP),
            ('V3-L', 2, dict(free_osc=True), R.SIZES['variant'], -1, CAP),
            ('V4-L', 3, dict(order='IO'), R.SIZES['variant'], -1, CAP),
            ('V-capG', 4, dict(), R.SIZES['primary'], -1, CAP_G)]""",
    """def job_specs():
    \"\"\"(name, variant index, card kind, card keywords, sizes, sign of vt (0: complex), cap).\"\"\"
    return [('L-II', 0, 'R', dict(), R.SIZES['primary'], -1, CAP),
            ('V-sgn', 1, 'R', dict(), R.SIZES['primary'], +1, CAP),
            ('V3-L', 2, 'R', dict(free_osc=True), R.SIZES['variant'], -1, CAP),
            ('V4-L', 3, 'R', dict(order='IO'), R.SIZES['variant'], -1, CAP),
            ('V-capG', 4, 'R', dict(), R.SIZES['primary'], -1, CAP_G),
            ('V6-L', 5, 'C', dict(), R.SIZES['variant'], 0, CAP)]""")

rep("""def expected_seeds(vi, sgn, hist):
    ids = range(0, 8) if sgn < 0 else range(8, 16)""",
    """def expected_seeds(vi, sgn, hist):
    ids = range(8, 16) if sgn > 0 else range(0, 8)""")

rep("""def job_cost(task):
    idx, name, vi, kw, sizes, sgn, cap, hist = task""",
    """def job_cost(task):
    idx, name, vi, kind, kw, sizes, sgn, cap, hist = task""")

rep("""               n_outside_edge=sum(1 for e in allx if not e['doublet']['inside_edge']),""",
    """               n_outside_ceiling=sum(1 for e in allx if not e['doublet']['inside_L']),""")

rep("""    idx, name, vi, kw, sizes, sgn, cap, hist = task
    t0 = time.time()
    lines = []
    during = None
    try:
        install('L', 'f1', cap)
        during = state()
        card = B.Card('T0-P(real)', 'R', history=hist, **kw)""",
    """    idx, name, vi, kind, kw, sizes, sgn, cap, hist = task
    t0 = time.time()
    lines = []
    during = None
    try:
        install('L', 'f1', cap)
        during = state()
        card = B.Card('T0-P(real)' if kind == 'R' else 'T0-P(complex vt)', kind, history=hist, **kw)""")

rep("""        lines.append('  %s %s: RV-YT1 %s ; strict %d (EW-dominated %s, y_t <= 1: %s, y_t <= sqrt(4 pi): %s) ; max |vt| '
                     '%.10e GeV (vt_EW %.10e) ; sin^2 of accepted points %s'
                     % (name, hist, lab_yt1_str(extra), extra['n_strict'], extra['strict'].get('n_ew_dominated'),
                        extra['strict'].get('n_yt_le_1'), extra['strict'].get('n_yt_le_sqrt4pi'), extra['max_abs_vt'],
                        VT_EW, fmt_range(extra['sin2_range_accepted'], f='%.10g')))""",
    """        lines.append('  %s %s: RV-YT1 %s ; strict %d (EW-dominated %s, y_t <= 1: %s) ; max |vt| %.10e GeV (chart ceiling '
                     '%.10e) ; sin^2 of accepted points %s'
                     % (name, hist, lab_yt1_str(extra), extra['n_strict'], extra['strict'].get('n_ew_dominated'),
                        extra['strict'].get('n_yt_le_1'), extra['max_abs_vt'], VT_CEIL,
                        fmt_range(extra['sin2_range_accepted'], f='%.10g')))""")

# verdict line and assemble
rep("""    line = ('Test BAU-L: L-II %s ; strict ranges %s ; RV-YT1 %s ; RV-HIER10 %s, RV-TUNE100 %s, RV-SEQ %s ; V-sgn %s ; '
            'V3-L %s ; V4-L (IO) %s ; V-capG %s ; F-L: %s'
            % (lab('L-II'), rngs('L-II'), lab('L-II', 'label_RV_YT1', False), V['L-II']['label_RV_HIER10']['primary'],
               V['L-II']['label_RV_TUNE100']['primary'], V['L-II']['label_RV_SEQ']['primary'], lab('V-sgn'),
               lab('V3-L'), lab('V4-L'), lab('V-capG'), fl))""",
    """    line = ('Test BAU-L: L-II %s ; strict ranges %s ; RV-YT1 %s ; RV-HIER10 %s, RV-TUNE100 %s, RV-SEQ %s ; V-sgn %s ; '
            'V3-L %s ; V4-L (IO) %s ; V-capG %s ; V6-L (complex vt) %s ; F-L: %s'
            % (lab('L-II'), rngs('L-II'), lab('L-II', 'label_RV_YT1', False), V['L-II']['label_RV_HIER10']['primary'],
               V['L-II']['label_RV_TUNE100']['primary'], V['L-II']['label_RV_SEQ']['primary'], lab('V-sgn'),
               lab('V3-L'), lab('V4-L'), lab('V-capG'), lab('V6-L'), fl))""")

rep("""    by = {}
    for t in tasks:
        by.setdefault(t[1], {})[t[7]] = results[t[0]]""",
    """    by = {}
    for t in tasks:
        by.setdefault(t[1], {})[t[8]] = results[t[0]]""")

# card F-L: inside the L-II domain (the chart ceiling) and the EW edge
rep("""        row.update(evaluated=True, repro=dev, reproduced=bool(dev <= REPRO_TOL) and not synth, vt=f['sgn'] * f['avt'],
                   doublet=d, R_lo=f['R_lo'], R_hi=f['R_hi'], R_core_lo=f['R_core_lo'], R_c=f['R_c'],
                   R_seq_lo=f['R_seq_lo'], R_seq_hi=f['R_seq_hi'], Delta=f['Delta'], hierarchical=f['hierarchical'],
                   DL2=f['DL2'], DL2_max=f['DL2_max'], M=f['M'], n_configs=f['n_configs'], passes=bool(p),
                   strict=bool(p and g), passes_L=bool(p and d['inside_edge']),
                   strict_L=bool(p and g and d['inside_edge']), passes_yt1=bool(p and d['inside_edge'] and d['yt_le_1']))""",
    """        row.update(evaluated=True, repro=dev, reproduced=bool(dev <= REPRO_TOL) and not synth, vt=f['sgn'] * f['avt'],
                   doublet=d, R_lo=f['R_lo'], R_hi=f['R_hi'], R_core_lo=f['R_core_lo'], R_c=f['R_c'],
                   R_seq_lo=f['R_seq_lo'], R_seq_hi=f['R_seq_hi'], Delta=f['Delta'], hierarchical=f['hierarchical'],
                   DL2=f['DL2'], DL2_max=f['DL2_max'], M=f['M'], n_configs=f['n_configs'], passes=bool(p),
                   strict=bool(p and g), passes_L=bool(p and d['inside_L']),
                   strict_L=bool(p and g and d['inside_L']), passes_yt1=bool(p and d['inside_L'] and d['yt_le_1']))""")

rep("""                  inside_edge=sum(1 for x in ok_rows if x['doublet']['inside_edge']),""",
    """                  inside_edge=sum(1 for x in ok_rows if x['doublet']['inside_edge']),
                  inside_L=sum(1 for x in ok_rows if x['doublet']['inside_L']),""")

rep("""            log('  F-L %s cls %d vt %+.4e GeV (recorded %+.4e) sin2 %.4f inside %s | R_lo %.3e R_hi %.3e R_core_lo %.3e '""",
    """            log('  F-L %s cls %d vt %+.4e GeV (recorded %+.4e) sin2 %.4f inside L-II %s | R_lo %.3e R_hi %.3e R_core_lo %.3e '""")

rep("""                % (x['history'], x['cls'], x['vt'], x['vt_recorded'], x['doublet']['sin2'], x['doublet']['inside_edge'],""",
    """                % (x['history'], x['cls'], x['vt'], x['vt_recorded'], x['doublet']['sin2'], x['doublet']['inside_L'],""")

rep("""    \"\"\"Card F-L: each recorded vt < 0 strict pass of Test BAU run 1 evaluated with the f = 1 vertex at its recorded chart
    point (Test BAU's chart, so vt is the recorded value).  Inside the EW edge iff |vt| < vt_EW.  L-II pass = inside and
    the Test BAU pass rule; strict = also HIERARCHICAL and not TUNED; RV-YT1 as sec. 3.""",
    """    \"\"\"Card F-L: each recorded vt < 0 strict pass of Test BAU run 1 evaluated with the f = 1 vertex at its recorded chart
    point (Test BAU's chart, so vt is the recorded value).  Inside the EW edge iff |vt| < vt_EW; inside the L-II domain iff
    |vt| <= the chart ceiling (y_t^PS <= sqrt(4 pi)).  L-II pass = inside the L-II domain and the Test BAU pass rule;
    strict = also HIERARCHICAL and not TUNED; RV-YT1 as sec. 3.""")

p.write_bytes(s.encode('utf-8'))
print('patched')
