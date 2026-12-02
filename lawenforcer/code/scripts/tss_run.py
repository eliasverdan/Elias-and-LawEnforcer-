"""tss_run.py -- Test S, the decisive stage S2 (sigma_p for every strict pass of the comparison sets; label A under the link
L1 and label B on the r >= 1 subset at the generation W_R mass), the S-lin consistency check, the P_U card and the recorded
extras of the frozen protocol SR/RESULTS_2026-09-30_testS_superselected_D5.md (secs. 2-3; round-1 fixes F1-F16).

Aborts unless the controls JSON of the same run and prefix records every control passing (tss_controls.py first).
A real run reads Test BAU-L's record SR/results/baul_run_run<N>.json (N = --baul-run, default 1: the first complete Test
BAU-L run under its pinned frozen prefix; N is recorded) and the Test BAU and Test BAU-S run-1 records (sha256 pinned).

Set (a) (Test BAU-L v4): the strict passes of the cone cards L-II, L-II-U, L-II-Y (X-parity P; read from the L-II union's
strict records) and L-II+ (X-parity P o Z2^L; its strict records), checked against the jobs, plus card F-L's strict_L
rows; labels A and B on the whole set decide, and the same labels on each parity subset are recorded and printed, with
Test BAU-L's doublet-content label (its parity and flags) and the L-II and L-II+ labels.

Development: TSS_DRY=1 TSS_SYNTH=1 python tss_run.py --run N  (synthetic spectra, synthetic SM couplings, synthetic pins, a
synthetic holonomy, and set (a) read through the real loader from the SYNTHETIC Test BAU-L-format record written by control
LA of the same run; never the recorded spectra; outputs in SR/notes/test_s_2026-09-30/dry/).  With TSS_SYNTH_EMPTY_A=1 the
synthetic record without any strict pass is read, so that set (b) decides (the SCREEN branch); with TSS_SYNTH_R8_FAIL=1
the R8 table check is forced to fail (the record is written, the verdict reads "INCOMPLETE (R8 table)", exit code 4).
tss_run.py refuses TSS_DRY without TSS_SYNTH.
"""
import sys
import pathlib
import argparse
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import tss_common as T  # noqa: E402

ctx = T.startup('run', __file__)
np, math, json = T.np, T.math, T.json
say, hdr = T.say, T.hdr
_ap = argparse.ArgumentParser(add_help=False)
_ap.add_argument('--baul-run', type=int, default=1)
BAUL_RUN = _ap.parse_known_args()[0].baul_run
REC = dict(parts={}, sets={}, labels={}, recorded={}, baul_run=BAUL_RUN)

ctrl = T.require_controls(ctx.run)
s1_pass = bool(ctrl.get('s1_structural_pass'))
REC['control_gate'] = True
REC['s1_structural_pass'] = s1_pass
_st = ctrl.get('structural', {})
REC['recorded']['S1'] = dict(                                                   # R6 (round-1 F13)
    T1={k: dict(counts=v.get('counts'), pred=v.get('pred'), untwisted_negatives=v.get('untwisted_negatives'))
        for k, v in (_st.get('T1', {}).get('rows') or {}).items() if isinstance(v, dict)},
    T1_pure_majorana=(_st.get('T1', {}).get('rows') or {}).get('pure_majorana'),
    T3=dict(flat=_st.get('T3', {}).get('flat'), orth=_st.get('T3', {}).get('orth'), GTT=_st.get('T3', {}).get('GTT'),
            min_physical=min((r['min_physical'] for r in _st.get('T3', {}).get('rows', [])), default=None)),
    T4=dict(grad_check=_st.get('T4', {}).get('grad_check'), quadratic=_st.get('T4', {}).get('quadratic'),
            searches=_st.get('T4', {}).get('searches')),
    passes={k: _st.get(k, {}).get('pass') for k in T.STRUCTURAL_NAMES})

if T.SYNTH:
    CHAT4, TK, KA7 = T.SYNTH_PINS['CHAT4'], T.SYNTH_PINS['T_K'], T.SYNTH_PINS['K_A7']
    TKS = dict(scalar=TK * 0.998, S1=TK * 1.31, S5=TK * 0.89)
    SM_SCALE, CAP, M_GEN = T.SYNTH_SM_SCALE, T.SYNTH_CAP, T.SYNTH_M_R_GEN
    HOL = np.array([-1.0, -1.0, 1.0, 1.0], complex)
    say('SYNTHETIC MODE: pins %s, SM couplings x %s, cap %.3e, generation W_R mass %.3e, holonomy diag(-1,-1,1,1): NOT PHYSICS'
        % (T.SYNTH_PINS, SM_SCALE, CAP, M_GEN))
else:
    CHAT4, TK, KA7 = T.CHAT4, T.T_K, T.K_A7
    TKS = dict(scalar=T.T_K_SCALAR, S1=T.T_K_S1, S5=T.T_K_S5)
    SM_SCALE, CAP, M_GEN = (1.0, 1.0, 1.0), T.CAP, T.M_R_GEN
    HOL = T.WB_DIAG
REC['pins_used'] = dict(CHAT4=CHAT4, T_K=TK, K_A7=KA7, T_K_variants=TKS, CAP=CAP, M_R_GEN=M_GEN, SIGMA_HI=T.SIGMA_HI,
                        SIGMA_LO=T.SIGMA_LO, matching=T.PRIMARY_MATCHING, sm_scale=SM_SCALE)


def part(name):
    def deco(fn):
        def run(*a, **k):
            hdr(name)
            t0 = T.time.time()
            try:
                res = fn(*a, **k)
                ok = True
            except Exception:
                T.traceback.print_exc(file=sys.stdout)
                res, ok = None, False
            REC['parts'][name.split()[0]] = dict(ok=ok, seconds=T.time.time() - t0)
            say('-> %s: %s (%.1f s)' % (name.split()[0], 'done' if ok else 'CRASH', T.time.time() - t0))
            return res
        return run
    return deco


# ======================================================================================================================
@part('S2a chains and corners')
def chains():
    ch = {}
    for key, matching, loops in (('primary', T.PRIMARY_MATCHING, 2), ('tree', 'tree', 2), ('oneloop', T.PRIMARY_MATCHING, 1)):
        c = T.Chain(matching, loops=loops, sm_scale=SM_SCALE)
        corner = c.corner()
        ch[key] = (c, corner)
        say('  chain %-8s (matching %-5s, %d-loop): single-scale corner (mu_* = m_WR) = %.6e GeV' % (key, matching, loops, corner))
    REC['corners'] = {k: v[1] for k, v in ch.items()}
    return ch


CH = chains()
if CH is None:
    T.abort('chains crashed: Test S: INCOMPLETE')


# ======================================================================================================================
@part('S2b comparison sets: (a) Test BAU-L cone cards L-II, L-II-U, L-II-Y (X-parity P), L-II+ (X-parity P o Z2^L) strict + '
      'F-L strict_L (doublet content, the cone\'s type II); (b) vt > 0 (triplet reading with P_F); variants (a[P]), (a[PZ]), '
      '(a\'), (b-full), (b-neg)')
def sets():
    if T.SYNTH:
        case = 'empty' if T.SYNTH_EMPTY_A else 'ok'
        say('  SYNTHETIC Test BAU-L-format record: case "%s"' % case)
        A = T.load_set_a(run_n=1, root=T.OUT / 'tss_synth_baul' / ('run%d' % ctx.run) / case,
                         expected_prefix=T.SYNTH_BAUL_PREFIX, pattern=T.SYNTH_BAUL_PATTERN)
        full = T.synthetic_set(60, T.SYNTH_SEED + 1, CAP, neg_frac=0.1)
        Bd = dict(b=[e for e in full if e['vt'] > 0], full=full, neg=[e for e in full if e['vt'] < 0], counts='SYNTHETIC')
    else:
        A = T.load_set_a(run_n=BAUL_RUN)
        Bd = T.load_set_b()
    S = {'a': A['a'], 'a[P]': T.parity_subset(A['a'], 'P'), 'a[PZ]': T.parity_subset(A['a'], 'PZ'), "a'": A['a_prime'],
         'b': Bd['b'], 'b-full': Bd['full'], 'b-neg': Bd['neg']}
    say('  sizes: ' + ' ; '.join('(%s) %d' % (k, len(v)) for k, v in S.items()))
    return S, A, Bd


_S = sets()
if _S is None:
    T.abort('the comparison sets could not be loaded: Test S: INCOMPLETE (see the traceback above)')
SETS, INFO_A, INFO_B = _S
DECISIVE = 'a' if SETS['a'] else 'b'
BLAB = INFO_A['labels']
DC = BLAB['doublet_content']
REC['sets'] = dict(sizes={k: len(v) for k, v in SETS.items()}, decisive=DECISIVE, baul_run=INFO_A['run'],
                   baul_sha256=INFO_A['sha256'], baul_path=INFO_A['path'], set_a_counts=INFO_A['counts'],
                   set_a_by_card=INFO_A['by_card'], set_a_n_fl=INFO_A['n_fl'], set_a_n_dup=INFO_A['n_dup'],
                   set_a_n_parity=INFO_A['n_parity'], set_a_n_both=INFO_A['n_both'], set_b_counts=INFO_B['counts'],
                   readings={'a': 'doublet content (the cone\'s own type II, f = 1, |vt| <= vt_ceil), minimal (c_M = 0), under '
                                  'either X-parity declaration (the construction does not fix it): cards L-II, L-II-U, L-II-Y '
                                  '(X-parity P, vt < 0; the L-II union\'s strict records), L-II+ (X-parity P o Z2^L, vt > 0; '
                                  'its strict records), F-L strict_L rows (P); a screen in m_WR (generated at M_WR = m_R)',
                             'a[P]': 'the set (a) entries under X-parity P (vt < 0): a label here speaks for that declaration',
                             'a[PZ]': 'the set (a) entries under X-parity P o Z2^L (vt > 0): a label here speaks for that '
                                      'declaration',
                             "a'": 'the cone cards\' non-strict passes (variant, not decisive)',
                             'b': 'triplet content with P_F (vt > 0): a screen, not the cone\'s content; also a screen in m_WR',
                             'b-full': 'Test BAU run 1 free-nuisance vt (both signs) + BAU-S: no single realisable reading',
                             'b-neg': 'the class-2 entries (vt < 0, Test BAU run 1, H2, triplet vertex): excluded by P_F '
                                      '(sign); under the doublet reading those with |vt| > vt_ceil are excluded by size and '
                                      'the others are re-evaluated by card F-L (set (a))'})
REC['labels']['baul'] = BLAB
BAUL_TXT = 'Test BAU-L doublet content %s%s under %s ; L-II (with L-II-U and L-II-Y) %s ; L-II+ %s' % (
    DC['label'], T.baul_flags_str(DC), DC['parity'], T.baul_label_str(BLAB['L_II']), T.baul_label_str(BLAB['L_II_plus']))
say('decisive set: (%s)%s ; %s' % (
    DECISIVE, '' if SETS['a'] else ' -- the cone cards (both X-parities) and card F-L have no strict pass', BAUL_TXT))

VARIANTS = [('primary', dict()), ('tree matching (brief literal)', dict(chain_key='tree')),
            ('K_A7 = 16 (brief)', dict(K=T.K_A7_BRIEF)), ('L2 ceiling (cone)', dict(link='L2')),
            ('L2 ceiling (brief)', dict(link='L2brief')), ('one-loop running', dict(chain_key='oneloop')),
            ('t_K scalar towers', dict(tk=TKS['scalar'])), ('S^1 (lambda_1 = 1/9)', dict(tk=TKS['S1'])),
            ('S^5/Z3 (lambda_1 = 5)', dict(tk=TKS['S5']))]
TK_VARIANTS = ('t_K scalar towers', 'S^1 (lambda_1 = 1/9)', 'S^5/Z3 (lambda_1 = 5)')
CAP_ENTRY = dict(source='cap-level', card='(0, 0, cap)', M=[0.0, 0.0, CAP])
_CACHE = {}


def ev(entry, chain_key='primary', link='L1', K=None, tk=None, m_fixed=None):
    key = (chain_key, link, K, tk, m_fixed, T.spec_key(entry['M']))
    if key not in _CACHE:
        chain, corner = CH[chain_key]
        _CACHE[key] = T.evaluate_entry(entry, chain, corner, link=link, K=KA7 if K is None else K,
                                       tk=TK if tk is None else tk, chat4=CHAT4, m_fixed=m_fixed, m_gen=M_GEN)
    r = dict(_CACHE[key])
    r.update(source=entry.get('source'), card=entry.get('card'), vt=entry.get('vt'), cls=entry.get('cls'))
    return r


def summarise(rows, cap, label, n_excl, n_cap):
    sig = [r['sigma'] for r in rows if r['flag'] in T.LABEL_FLAGS]
    return dict(rows=rows, cap=cap, label=label, n=len(rows), n_excluded=n_excl, n_capped=n_cap,
                sigma_min=min(sig) if sig else None, sigma_median=float(np.median(sig)) if sig else None,
                sigma_max=max(sig) if sig else None, n_ge_hi=sum(1 for s in sig if s >= T.SIGMA_HI),
                n_le_lo=sum(1 for s in sig if s <= T.SIGMA_LO), n_r_lt_1=sum(1 for r in rows if r['r'] < 1))


def fmt(x):
    return ('%.4g' % x) if isinstance(x, (int, float)) and x is not None else '-'


@part('S2c label A: sigma_p under L1 for every set and variant (ABOVE-PLANCK / NO-CROSSING excluded and counted)')
def evaluate_all():
    out = {}
    for sname, lst in SETS.items():
        out[sname] = {}
        vlist = VARIANTS if sname in ('a', 'b') else VARIANTS[:1]
        for vname, kw in vlist:
            if vname in TK_VARIANTS:
                base = out[sname]['primary']
                rows = [dict(r, sigma=T.sigma_of(r['mu'], r['meff'], kw['tk'], CHAT4),
                             Meff_star=T.meff_star(r['mu'], kw['tk'], CHAT4)) for r in base['rows']]
                capr = dict(base['cap'], sigma=T.sigma_of(base['cap']['mu'], base['cap']['meff'], kw['tk'], CHAT4))
            else:
                rows = [ev(e, **kw) for e in lst]
                capr = ev(CAP_ENTRY, **kw)
            lab, n_excl, n_cap = T.label_of_rows(rows, capr, s1_pass)
            out[sname][vname] = summarise(rows, capr, lab, n_excl, n_cap)
            o = out[sname][vname]
            say('  set (%-6s) %-30s n %3d : sigma min %s median %s max %s ; cap-level %s ; >= hi %d ; <= lo %d ; capped %d ; '
                'excluded %d ; r < 1 %d -> %s' % (sname, vname, o['n'], fmt(o['sigma_min']), fmt(o['sigma_median']),
                                                  fmt(o['sigma_max']), fmt(capr['sigma']), o['n_ge_hi'], o['n_le_lo'],
                                                  n_cap, n_excl, o['n_r_lt_1'], lab))
    return out


EV = evaluate_all()
if EV is None:
    T.abort('the decisive evaluation crashed: Test S: INCOMPLETE')


# ======================================================================================================================
@part('S2d label B: the r >= 1 subset (r = m_WR(L1)/m_R) evaluated at the generation W_R mass m_WR = m_R')
def label_B():
    chain, corner = CH['primary']
    muB, flagB, _ = chain.mu_star(M_GEN, corner)
    say('  m_WR = m_R = %.10e GeV: mu_* = %.6e GeV (%s)' % (M_GEN, muB, flagB))
    out = {}
    for sname, lst in SETS.items():
        sub = T.select_B(lst, M_GEN, KA7)
        rows = [ev(e, m_fixed=M_GEN) for e in sub]
        capr = ev(CAP_ENTRY, m_fixed=M_GEN)
        lab, n_excl, n_cap = T.label_of_rows(rows, capr, s1_pass)
        o = summarise(rows, capr, lab, n_excl, n_cap)
        o['n_subset'], o['n_set'] = len(sub), len(lst)
        out[sname] = o
        say('  set (%-6s) r >= 1: %3d of %3d ; sigma min %s median %s max %s ; cap-level at m_R %s -> label B %s' % (
            sname, len(sub), len(lst), fmt(o['sigma_min']), fmt(o['sigma_median']), fmt(o['sigma_max']), fmt(capr['sigma']), lab))
    out['mu_at_m_R'] = dict(mu=muB, flag=flagB)
    return out


EVB = label_B() or {}


# ======================================================================================================================
@part('S2e recorded: single-scale corner, M_eff*(m_WR), the free-y_nu window, the elementary-gauge branch [L1, L2]')
def recorded():
    chain, corner = CH['primary']
    rec = {}
    dec = [r for r in EV[DECISIVE]['primary']['rows'] if r['flag'] in T.LABEL_FLAGS]
    med = float(np.median([r['meff'] for r in dec])) if dec else float('nan')
    rec['corner'] = dict(m_WR=corner, sigma_cap=T.sigma_of(corner, CAP, TK, CHAT4),
                         sigma_median_Meff=T.sigma_of(corner, med, TK, CHAT4) if dec else None, median_Meff=med)
    say('  single-scale corner m_WR = mu_* = %.4e GeV: sigma(M_eff = cap) = %.4g ; sigma(median M_eff = %.4e) = %s'
        % (corner, rec['corner']['sigma_cap'], med, fmt(rec['corner']['sigma_median_Meff'])))
    grid = list(np.logspace(6.0, math.log10(corner), 25))
    tab = []
    for m in grid:
        mu, flag, _ = chain.mu_star(m * (1 - 1e-12), corner)
        tab.append(dict(m_WR=m, mu=mu, Meff_star=T.meff_star(mu, TK, CHAT4), flag=flag))
    rec['Meff_star_grid'] = tab
    say('  M_eff*(m_WR) [sigma = 1] (flags: %s): ' % sorted(set(t['flag'] for t in tab))
        + ' ; '.join('%.2e -> %.3e' % (t['m_WR'], t['Meff_star']) for t in tab[::4]))
    good = [t for t in tab if t['mu'] is not None]
    lm = np.log([t['m_WR'] for t in good])
    lM = np.log([t['Meff_star'] for t in good])

    def m_max(meff, s):
        target = math.log(meff * math.sqrt(s))
        if lM[-1] >= target:
            return float(np.exp(lm[-1]))
        if lM[0] < target:
            return None
        j = int(np.max(np.where(lM >= target)[0]))
        f = (target - lM[j]) / (lM[j + 1] - lM[j])
        return float(np.exp(lm[j] + f * (lm[j + 1] - lm[j])))
    rec['free_ynu_window'] = [dict(M=r['M'], meff=r['meff'], mWR_L1=r['mWR'], mWR_max_sigma1=m_max(r['meff'], 1.0),
                                   mWR_max_sigma_hi=m_max(r['meff'], T.SIGMA_HI)) for r in dec]
    v = [w['mWR_max_sigma1'] for w in rec['free_ynu_window'] if w['mWR_max_sigma1'] is not None]
    say('  free-y_nu window (decisive set): sigma >= 1 needs m_WR <= m_max(p); m_max over the set: %s (uninformative alone,'
        ' Habit B)' % (('[%.3e, %.3e] GeV' % (min(v), max(v))) if v else 'none above 1e6 GeV'))
    L2rows = EV[DECISIVE]['L2 ceiling (cone)']['rows']
    br = [dict(M=r1['M'], sigma_L1=r1['sigma'], sigma_L2=r2['sigma'], mWR_L1=r1['mWR'], mWR_L2=r2['mWR'])
          for r1, r2 in zip(EV[DECISIVE]['primary']['rows'], L2rows)
          if r1['flag'] in T.LABEL_FLAGS and r2['flag'] in T.LABEL_FLAGS]
    rec['branch'] = br
    if br:
        rec['branch_label'] = ('BRANCH-EXCLUDED' if all(b['sigma_L2'] <= T.SIGMA_LO for b in br) else
                               ('BRANCH-OPEN' if any(b['sigma_L2'] >= T.SIGMA_HI for b in br) else 'BRANCH-MARGINAL'))
        say('  elementary-gauge branch (sigma(L1) <= sigma <= sigma(L2) per spectrum): %s' % rec['branch_label'])
    return rec


REC['recorded'].update(recorded() or {})


# ======================================================================================================================
@part('S2f recorded (not in the brief): vev-shifted twisted leptoquark towers in t_K (zeta scheme, path B)')
def vev_variant():
    mp = T.mp
    mp.mp.dps = 30
    coefs = T.tower_coefs()
    base = {k: T.zeta_mellin(*coefs[k]) for k in (('s', 0), ('s', 1), ('s', 2), ('co', 0), ('co', 1), ('co', 2))}
    dT = T.su4_character_dT()
    tab = T.content_table(dT['adj'], dT['fund'])
    xs = np.linspace(0.0, 0.6, 13)
    tks = np.array([T.t_k_vev(base, coefs, tab, T.DB0, float(x), 'B') for x in xs])
    chkA = max(abs(T.t_k_vev(base, coefs, tab, T.DB0, float(x), 'A') - tks[i]) for i, x in enumerate(xs) if i % 4 == 0)
    scale = TK / tks[0]
    if (not T.SYNTH or T.SYNTH_R8_FAIL) and abs(scale - 1) > 1e-9:
        # round-1 F9 (c), round-2 finding 6: no silent rescale in a real run; the run completes, writes its record and the
        # verdict reads "Test S: INCOMPLETE (R8 table)" (TSS_SYNTH_R8_FAIL=1 forces this branch in a synthetic run)
        msg = 'the vev table at x = 0 (%.12f) differs from T_K (%.12f)' % (tks[0], TK)
        R8_INCOMPLETE.append(msg)
        say('  R8 table check FAILS: %s ; R8 not computed ; the verdict will read "Test S: INCOMPLETE (R8 table)"' % msg)
        return dict(failed=msg)
    tks = tks * scale                                             # synthetic mode only: rescale to the synthetic pin
    say('  t_K(x), x = M_LQ,vev^2/gap^2 (path B; path A agrees to %.1e): %s' % (chkA, ' ; '.join(
        '%.2f -> %.6f' % (x, t) for x, t in zip(xs[::2], tks[::2]))))
    say('  omitted (each about 3 percent of the vector effect): the X Goldstone towers (at lambda + M_V^2 with the vectors) '
        'and the shape-tower shift -2 M_eff^2')
    out = {}
    for sname in ('a', 'b'):
        rows = []
        for r in EV[sname]['primary']['rows'] + [EV[sname]['primary']['cap']]:
            if r['flag'] not in T.LABEL_FLAGS:
                rows.append(dict(sigma=r['sigma'], flag=r['flag'], x=None, clamped=False))
                continue
            x, tk_ = 0.0, TK
            for _ in range(8):
                x = (r['g4'] / r['gR_mWR']) ** 2 * (r['mWR_eff'] / r['mu']) ** 2 * tk_ ** 2      # g_R at m_WR (round-1 F9 a)
                clamped = x > xs[-1]
                if clamped:
                    x = xs[-1]
                tk_ = float(np.interp(x, xs, tks))
            rows.append(dict(x=x, t_K=tk_, clamped=clamped, flag=r['flag'], sigma=T.sigma_of(r['mu'], r['meff'], tk_, CHAT4)))
        lab, n_excl, n_cap = T.label_of_rows(rows[:-1], rows[-1], s1_pass)
        sig = [q['sigma'] for q in rows[:-1] if q['flag'] in T.LABEL_FLAGS]
        out[sname] = dict(rows=rows, label=lab, x_max=max((q['x'] or 0.0) for q in rows),
                          n_clamped=sum(1 for q in rows if q.get('clamped')))
        say('  set (%s): sigma min %s median %s max %s ; x_max %.3f ; clamped %d -> %s' % (
            sname, fmt(min(sig)) if sig else '-', fmt(float(np.median(sig))) if sig else '-', fmt(max(sig)) if sig else '-',
            out[sname]['x_max'], out[sname]['n_clamped'], lab))
    out['table'] = dict(x=xs.tolist(), t_K=tks.tolist(), pathA_check=chkA)
    return out


R8_INCOMPLETE = []                              # the reason, if the R8 table check fails (rule 4)
REC['recorded']['vev_shifted_towers'] = vev_variant()


# ======================================================================================================================
@part('S-lin (consistency check): the linear (10,1,3) arena in the holonomy sector')
def slin():
    lin = T.slin_count(HOL)
    lin_full = T.slin_count(HOL, restrict_1013=False)
    cone = T.cone_untwisted_count(HOL)
    lab = 'CONE-NECESSARY' if lin['n_negative'] > 0 else 'LINEAR-STABILISABLE'
    say('  linear (10,1,3): untwisted coordinates %d, spectrum %s -> negatives %d' % (lin['n_untwisted'],
        np.round(lin['spectrum'], 6), lin['n_negative']))
    say('  linear Sym^2(C^8): untwisted %d, negatives %d ; cone (X lepton row): untwisted %d, spectrum %s, negatives %d'
        % (lin_full['n_untwisted'], lin_full['n_negative'], cone['n_untwisted'], np.round(cone['spectrum'], 6), cone['n_negative']))
    say('  S-lin label: %s%s' % (lab, ' (SYNTHETIC holonomy)' if T.SYNTH else ''))
    return dict(linear=lin, linear_full=lin_full, cone=cone, label=lab)


SL = slin() or dict(label='INCONCLUSIVE (crash)')
REC['slin'] = SL


# ======================================================================================================================
@part('P_U card (Test U-W; consistency check): cone + W_B with one precursor')
def pu():
    card = T.pu_card(hol_phase_BL=not T.SYNTH)
    for k, v in card['checks'].items():
        say('  %-26s %s' % (k, 'holds' if v else 'FAILS'))
    say('  card: %s ; details: carrier invariant dim %s rows %s, ranks %s, annihilator dims %s, centraliser %s centre %s '
        '(|centre - J_+| %s), J_- types %s spread %.3f, mirror invariant dim %s, 16 invariant dim %s'
        % ('HOLDS' if card['holds'] else 'FAILS', card['carrier_invariant_dim'], card['carrier_invariant_rows'],
           card['zero_mode_ranks'], card['zero_mode_annihilator_dims'], card['centraliser_dim'], card['centre_dim'],
           card['centre_vs_Jplus'], card['Jminus_types'], card.get('Jminus_spread', 0.0), card['mirror_invariant_dim'],
           card['family16_invariant_dim']))
    return card


PU = pu() or dict(holds=False, crashed=True)
REC['pu_card'] = PU

# ======================================================================================================================
hdr('LABELS AND VERDICT LINE')
dA = EV[DECISIVE]['primary']
label_A = dA['label']
label_Bd = EVB.get(DECISIVE, {}).get('label', 'INCONCLUSIVE (crash)')
pu_lab = T.pu_label(DECISIVE, label_A, label_Bd, bool(PU.get('holds')))
other = 'b' if DECISIVE == 'a' else 'a'
REC['labels'].update(test_s_A=label_A, test_s_B=label_Bd, decisive_set=DECISIVE, s_lin=SL.get('label'), p_u=pu_lab,
                     s1_structural='PASS' if s1_pass else 'FAIL',
                     other_set=EV[other]['primary']['label'] if SETS[other] else 'EMPTY',
                     other_set_B=EVB.get(other, {}).get('label', 'INCONCLUSIVE (crash)'),
                     variants_sets={k: EV[k]['primary']['label'] for k in ('a[P]', 'a[PZ]', "a'", 'b-full', 'b-neg')},
                     variants={v: EV[DECISIVE][v]['label'] for v, _ in VARIANTS},
                     label_B_all={k: v.get('label') for k, v in EVB.items() if isinstance(v, dict) and 'label' in v},
                     branch=REC['recorded'].get('branch_label'),
                     vev_shifted=((REC['recorded'].get('vev_shifted_towers') or {}).get(DECISIVE, {}).get('label')
                                  or ('NOT COMPUTED (R8 table)' if R8_INCOMPLETE else None)))
candidate = (label_A in ('OVERLAP', 'FULL') and label_Bd not in ('FULL', 'OVERLAP'))     # sec. 3.4 (round-1 F3)
REC['labels']['candidate_spectra_for_Test_S_nu'] = candidate
if DECISIVE == 'a':
    head = 'Test S%s: %s (label A, L1) ; label B (r >= 1 at m_WR = m_R) %s' % (
        ' (SYNTHETIC DRY RUN, NOT PHYSICS)' if T.SYNTH else '', label_A, label_Bd)
else:
    head = 'Test S%s: SCREEN %s (triplet content, P_F) (label A, L1) ; label B SCREEN %s (r >= 1 at m_WR = m_R)' % (
        ' (SYNTHETIC DRY RUN, NOT PHYSICS)' if T.SYNTH else '', label_A, label_Bd)
say('  %s' % head)
for v, _ in VARIANTS[1:]:
    say('    recorded variant %-30s %s' % (v, EV[DECISIVE][v]['label']))
PAR = {p: dict(A=EV['a[%s]' % p]['primary']['label'], B=EVB.get('a[%s]' % p, {}).get('label', 'INCONCLUSIVE (crash)'),
               n=len(SETS['a[%s]' % p]), n_B=EVB.get('a[%s]' % p, {}).get('n_subset', 0)) for p in ('P', 'PZ')}
REC['labels']['parity_subsets'] = PAR
PAR_TXT = ' ; '.join('%s: label A %s, label B %s (n %d, label B subset %d)' % (
    T.PARITY_NAMES[p], PAR[p]['A'], PAR[p]['B'], PAR[p]['n'], PAR[p]['n_B']) for p in ('P', 'PZ'))
say('  set (a) by X-parity: %s' % PAR_TXT)
say('  %s' % BAUL_TXT)
CARD_TXT = ' (%s, F-L %d, duplicates %d)' % (', '.join('%s %d' % (c, INFO_A['by_card'][c]) for c, _ in T.BAUL_CONE_CARDS),
                                             INFO_A['n_fl'], INFO_A['n_dup'])
line = ('%s [set (%s), %d strict passes%s, sigma min %s median %s max %s, cap-level %s, capped %d, excluded %d, r < 1 %d ; '
        'label B subset %d] ; %s ; %s ; S1 structural %s ; S-lin %s ; %s ; recorded: other set %s (label B %s) ; (a\') %s ; '
        '(b-full) %s ; (b-neg) %s ; tree matching %s ; K=16 %s ; L2 %s ; one-loop %s ; t_K scalar %s ; S^1 %s ; S^5/Z3 %s ; '
        'vev-shifted towers %s ; branch %s ; corner sigma (cap) %s (median) %s' % (
            head, DECISIVE, dA['n'], CARD_TXT if DECISIVE == 'a' else '', fmt(dA['sigma_min']), fmt(dA['sigma_median']),
            fmt(dA['sigma_max']), fmt(dA['cap']['sigma']), dA['n_capped'], dA['n_excluded'], dA['n_r_lt_1'],
            EVB.get(DECISIVE, {}).get('n_subset', 0), PAR_TXT, BAUL_TXT,
            'PASS' if s1_pass else 'FAIL', SL.get('label'), pu_lab, REC['labels']['other_set'], REC['labels']['other_set_B'],
            EV["a'"]['primary']['label'],
            EV['b-full']['primary']['label'], EV['b-neg']['primary']['label'],
            EV[DECISIVE]['tree matching (brief literal)']['label'], EV[DECISIVE]['K_A7 = 16 (brief)']['label'],
            EV[DECISIVE]['L2 ceiling (cone)']['label'], EV[DECISIVE]['one-loop running']['label'],
            EV[DECISIVE]['t_K scalar towers']['label'], EV[DECISIVE]['S^1 (lambda_1 = 1/9)']['label'],
            EV[DECISIVE]['S^5/Z3 (lambda_1 = 5)']['label'], REC['labels']['vev_shifted'], REC['recorded'].get('branch_label'),
            fmt(REC['recorded'].get('corner', {}).get('sigma_cap')), fmt(REC['recorded'].get('corner', {}).get('sigma_median_Meff'))))
if not SETS['a']:
    line += (' ; the cone cards L-II, L-II-U, L-II-Y, L-II+ (minimal doublet content, both X-parities) and card F-L have no '
             'strict pass (doublet content %s under %s)' % (DC['label'], DC['parity']))
if candidate and DECISIVE == 'a':
    line += (' ; label A %s without label B FULL/OVERLAP: candidate spectra for Test S-nu (the leptogenesis was computed at'
             ' a W_R mass the cone link does not give them)' % label_A)
elif candidate:                                 # set (b) decides: the note is a SCREEN statement (triplet content, P_F)
    line += (' ; SCREEN: label A %s without label B FULL/OVERLAP: candidate spectra of the triplet content (P_F) for Test S-nu'
             ' (the leptogenesis was computed at a W_R mass the cone link does not give them)' % label_A)
if R8_INCOMPLETE:                               # rule 4 (referee round 2, finding 6): the record is written first
    line = 'Test S%s: INCOMPLETE (R8 table: %s) ; the labels computed are recorded, not a verdict: %s' % (
        ' (SYNTHETIC DRY RUN, NOT PHYSICS)' if T.SYNTH else '', R8_INCOMPLETE[0], line)
    REC['incomplete'] = dict(reason='R8 table', detail=R8_INCOMPLETE[0])
say('\n' + line)
REC['verdict_line'] = line
REC['evaluations'] = EV
REC['evaluations_B'] = EVB
T.write_json(ctx, REC)
if R8_INCOMPLETE:
    T.abort('Test S: INCOMPLETE (R8 table); the record is written', code=4)
