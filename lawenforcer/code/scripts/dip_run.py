"""dip_run.py -- Test DIP Part B (B1-B10), cards T0 (B7) and T2 (B10), the variant sets U, R and C (secs. 1.6, 7), the
item labels (sec. 8.1), the overall labels (sec. 8.3) under readings N, G and PQ and the verdict line, for the frozen
protocol SR/RESULTS_2026-09-28_declared_input_predictions.md (frozen prefix sha256 2ac9f5c7...0690).

Written 28 Sep 2026 after the freeze and before any run.  Usage (rule 2):  python dip_run.py --run N
Log     SR/results/dip_run_runN_output.txt
Records SR/results/dip_run.json and SR/results/dip_run_runN.json.
Order (rule-12 / sec. 12): dip_controls.py, dip_structure.py, dip_run.py of the same --run N.  startup() aborts unless
results/dip_controls.json records run N with every control passed; load_structure() aborts unless
results/dip_structure.json records run N with every label below.

dip_structure.json schema read here (key 'labels'; a top-level key of the same name is accepted as a fallback):
    'S1'          HOLDS | UNDECIDED | FAILS            (U_F: decides FORCED for A4)
    'S1i_PQ_P'    PQ-CLOSED | PQ-OPEN | UNDECIDED      (S1(i), datum (P): reading N's potential, A10 in C0)
    'S1i_PQ_noP'  PQ-CLOSED | PQ-OPEN | UNDECIDED      (S1(i), datum (noP): V-noP)
    'S2_A4p', 'S2_A4n'          CONTRAST | NO-CONTRAST | UNDECIDED   (C0, with the P-symmetrised requirement)
    'S2_noP_A4p', 'S2_noP_A4n'  CONTRAST | NO-CONTRAST | UNDECIDED   (V-noP: no S_L)
    'S3c'         STRUCTURE-CERTIFIED | NOT-CERTIFIED
    'S3d_C0'      HOLDS | FAILS | UNDECIDED | NOT-RUN  (runs in C0 only if S1i_PQ_P = PQ-CLOSED, OD5)
    'S3d_VPQ'     HOLDS | FAILS | UNDECIDED
    'S5'          SR-PS-GENERIC | SR-NCG | SR-BROKEN
    'S4', 'S6', 'S7', 'S8'  recorded strings (S4/S6 certified iff PASS/HOLDS/CERTIFIED, S7 iff NO-RELATION;
                  S8 e.g. 'Z2-STRINGS(M2) / NONE(M3)')
    optional: 'S3a', 'S3b', 'S9', 'S10' (printed) and a free 'summary' dict (printed).

Implementation map (protocol item -> function):
    B1 parity scale, heavy vectors, over U, V-mu, V-noP N/E       b1_eval, b1_all
    B2 cutoff / perturbativity per content over U                  b2_eval, b2_all
    B3 Majorana ceiling over U (c_f = 17/2; c_f = 4; sqrt(2 pi))  b3_all
    B4 baryon number: rates, DISCRIMINATING (factor 10, RV-100)    b4_record, Evaluator.disc
    B5 strong CP                                                    Evaluator (A10), b5_report
    B6 light-neutrino map (a) (b) (c)                               b6_all
    B7 card T0 (sec. 5.1): primary grids, U points, corner, C variants, Haar   t0_all
    B8 electroweak vacuum over U                                    b8_all
    B9 defects                                                      b9_all
    B10 card T2 (sec. 5.2) over U                                  t2_all
    sec. 7 FRAGILE tuples; sec. 8.1 item labels; sec. 8.3 overall labels (N, G, PQ); RV-100; verdict line
                                                                    Evaluator, overall_label, verdict_line
Every IMPLEMENTATION CHOICE is marked in a comment and printed in the log.
"""
import sys
import pathlib

_HERE = pathlib.Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))
import pt_engine  # noqa: E402,F401  -- rule 3: first import (it puts SR/scripts/_deps on sys.path before numpy)
import dip_common as C  # noqa: E402
import math  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import numpy as np  # noqa: E402

say, hdr = C.say, C.hdr
PI = math.pi
D = C.DATA
CHOICES = []


def choice(txt):
    CHOICES.append(txt)
    say('  IMPLEMENTATION CHOICE: ' + txt)


def e(x, p=4):
    return 'None' if x is None else ('%.*e' % (p, x))


# ======================================================================================================================
# dip_structure.json (same run series)
# ======================================================================================================================
_TRI = ('CONTRAST', 'NO-CONTRAST', 'UNDECIDED')
_PQ = ('PQ-CLOSED', 'PQ-OPEN', 'UNDECIDED')
STRUCT_ALLOWED = {
    'S1': ('HOLDS', 'UNDECIDED', 'FAILS'), 'S1i_PQ_P': _PQ, 'S1i_PQ_noP': _PQ,
    'S2_A4p': _TRI, 'S2_A4n': _TRI, 'S2_noP_A4p': _TRI, 'S2_noP_A4n': _TRI,
    'S3c': ('STRUCTURE-CERTIFIED', 'NOT-CERTIFIED'), 'S3d_C0': ('HOLDS', 'FAILS', 'UNDECIDED', 'NOT-RUN'),
    'S3d_VPQ': ('HOLDS', 'FAILS', 'UNDECIDED'), 'S5': ('SR-PS-GENERIC', 'SR-NCG', 'SR-BROKEN'),
    'S4': None, 'S6': None, 'S7': None, 'S8': None,
}
STRUCT_OPTIONAL = ('S3a', 'S3b', 'S9', 'S10')
CERTIFIED = ('PASS', 'HOLDS', 'CERTIFIED', 'RECORDED')
# dip_structure.py's own label keys (its main(): rec['labels']) -> the flat keys used here
STRUCT_ALIASES = {'S1i_PQ_P': 'S1(i) PQ record (P) [C0]', 'S1i_PQ_noP': 'S1(i) PQ record (noP) [V-noP]',
                  'S3a': 'S3(a)', 'S3b': 'S3(b)', 'S3c': 'S3(c)', 'S3d_C0': 'S3(d) C0', 'S3d_VPQ': 'S3(d) V-PQ'}
# card name here -> variant key of dip_structure's per-variant S2 labels
S2_VARIANT_KEY = {'C0': 'C0', 'V-noP': 'V-noP', 'V-K': 'V-K', 'V-M1': 'V-M1', 'V-M3': 'V-M3', 'V-MIN': 'V-MIN',
                  'V-mu x3': 'V-mu', 'V-mu /3': 'V-mu', 'V-GF': 'V-GF', 'V-FL': 'V-FL'}


def normalise_structure(lab):
    """Accept the flat schema of this file's docstring or dip_structure.py's schema (keys 'S1(i) PQ record (P) [C0]',
    'S3(d) C0' with the value 'NOT RUN', and 'S2' = {variant: [A4p, A4n]}); returns the flat dict, with
    'S2_by_variant' = {variant: {'A4p': .., 'A4n': ..}} when per-variant S2 labels are present."""
    out = dict(lab)
    for flat, alias in STRUCT_ALIASES.items():
        if flat not in out and alias in lab:
            out[flat] = lab[alias]
    if out.get('S3d_C0') == 'NOT RUN':
        out['S3d_C0'] = 'NOT-RUN'
    s2 = lab.get('S2')
    if isinstance(s2, dict):
        by = {}
        for v, x in s2.items():
            if isinstance(x, dict):
                by[v] = dict(A4p=x.get('A4p'), A4n=x.get('A4n'))
            else:
                by[v] = dict(A4p=x[0], A4n=x[1])
        out['S2_by_variant'] = by
        for flat, v, part in (('S2_A4p', 'C0', 'A4p'), ('S2_A4n', 'C0', 'A4n'), ('S2_noP_A4p', 'V-noP', 'A4p'),
                              ('S2_noP_A4n', 'V-noP', 'A4n')):
            if flat not in out and v in by:
                out[flat] = by[v][part]
    return out


def load_structure(run):
    """Read results/dip_structure.json of the same run series; abort if missing, of another run, disagreeing with its
    per-run copy, or lacking a required label (rule-12 order)."""
    p = C.RESULTS / 'dip_structure.json'
    if not p.exists():
        C.abort('results/dip_structure.json not found: run dip_structure.py --run %d first' % run)
    rec = json.loads(p.read_text(encoding='utf-8'))
    if rec.get('run') != run:
        C.abort('results/dip_structure.json records run %s, not run %d' % (rec.get('run'), run))
    pr = C.RESULTS / ('dip_structure_run%d.json' % run)
    lab = rec.get('labels')
    if not isinstance(lab, dict):
        lab = {k: rec[k] for k in list(STRUCT_ALLOWED) + list(STRUCT_OPTIONAL) if k in rec}
    if pr.exists():
        rec2 = json.loads(pr.read_text(encoding='utf-8'))
        lab2 = rec2.get('labels') if isinstance(rec2.get('labels'), dict) else \
            {k: rec2[k] for k in list(STRUCT_ALLOWED) + list(STRUCT_OPTIONAL) if k in rec2}
        if lab2 != lab:
            C.abort('dip_structure.json and dip_structure_run%d.json disagree' % run)
    lab = normalise_structure(lab)
    by = lab.get('S2_by_variant')
    if by is not None:
        miss = sorted(set(S2_VARIANT_KEY.values()) - set(by))
        badv = ['%s %s = %r' % (v, part, by[v][part]) for v in by for part in ('A4p', 'A4n')
                if by[v][part] not in _TRI]
        if miss or badv:
            C.abort('dip_structure.json of run %d: per-variant S2 labels incomplete (missing %s; bad %s)'
                    % (run, miss, badv))
    for k in ('S1(i) internal controls passed', 'S2 control S_L S_R^dag'):
        if k in lab and lab[k] is not True:
            say('WARNING: dip_structure records %r = %r (an internal control of S1(i)/S2; rule-10 bug check)'
                % (k, lab[k]))
    bad = []
    for k, allowed in STRUCT_ALLOWED.items():
        if k not in lab:
            bad.append('%s missing' % k)
        elif allowed is not None and lab[k] not in allowed:
            bad.append('%s = %r not in %s' % (k, lab[k], allowed))
    if bad:
        C.abort('dip_structure.json of run %d is incomplete: %s' % (run, '; '.join(bad)))
    say('structure record (run %d, %s): %s' % (run, p.name, {k: lab[k] for k in lab}))
    if 'summary' in rec:
        say('structure summary: %s' % rec['summary'])
    return dict(lab), rec


# ======================================================================================================================
# B1-B3, B8: SM points over U, heavy vectors, PS running, ceiling
# ======================================================================================================================
SM_KW = {lab: kw for lab, kw in C.SM_U_POINTS}
U_LABELS = [lab for lab, _ in C.SM_U_POINTS]


def sm_points():
    pts = {}
    for lab, kw in C.SM_U_POINTS:
        pts[lab] = C.sm_point(label=lab, **kw)
        p = pts[lab]
        say('  U %-18s m_R = %.6e GeV ; g1 %.6f g2 %.6f g3 %.6f y_t %.6f lambda %+.6f ; PS start (g4, gL, gR) = '
            '(%.6f, %.6f, %.6f) ; eta(M_Z) %.5f eta(M_t) %.5f s %.5f%s'
            % (lab, p['mR'], p['g1'], p['g2'], p['g3'], p['yt'], p['lam'], p['g4'], p['gL'], p['gR'], p['eta_MZ'],
               p['eta_Mt'], p['s'], (' ; V7 d = %s, iterations %d' % (np.round(p['info']['d'], 8),
                                                                     p['info']['outer_iterations']))
               if p['v7'] else ''))
    return pts


def b1_eval(pt, factor=1.0):
    """B1 at one U point: heavy vectors of both carriers with M_WR = factor x m_R (V-mu: factor 3 or 1/3), the D12
    bounds (M_X > g4(m_R) x 1.28e6 GeV; M_WR > 6 TeV, M_Z' > 5 TeV), sin^2 theta_W(m_R)."""
    g4, gL, gR, mR = pt['g4'], pt['gL'], pt['gR'], pt['mR']
    out = dict(label=pt['label'], factor=factor, mR=mR, M_WR_phys=factor * mR, g2=pt['g2'], g3=pt['g3'], yt=pt['yt'],
               lam=pt['lam'], g4=g4, gL=gL, gR=gR, sin2w=C.sin2w_mR(g4, gL, gR))
    for car in ('M2', 'M3'):
        w = C.carrier_w(factor * mR, gR, car)
        hv = C.heavy_vectors(car, g4, gL, gR, w)
        out[car] = dict(w=w, M_WR=hv['M_WR'], M_X=hv['M_X'], M_Zp=hv['M_Zp'], ratio_X_WR=hv['ratio_X_WR'],
                        ratio_Zp_WR=hv['ratio_Zp_WR'], n_massless=hv['n_massless'], n_massive=hv['n_massive'])
    m = out['M2']
    KL = g4 * D['D12']['KL_coeff']
    out['bounds'] = dict(M_X_KL=KL, M_WR=D['D12']['M_WR_min'], M_Zp=D['D12']['M_Zp_min'])
    out['margins'] = dict(M_X_KL=m['M_X'] / KL, M_WR=m['M_WR'] / D['D12']['M_WR_min'],
                          M_Zp=m['M_Zp'] / D['D12']['M_Zp_min'])
    out['reported_M_X_vs_LQ_collider'] = m['M_X'] / D['D12']['M_LQ_min']
    out['pass'] = all(v > 1.0 for v in out['margins'].values())
    out['min_margin'] = min(out['margins'].values())
    return out


def consistency_over_U(rows, what):
    """Consistency rule (B1, B2): the most favourable U point is the one with the largest minimum margin;
    CONSISTENT iff it passes every condition.  Every failing U point is reported."""
    fav = max(rows, key=lambda k: rows[k]['min_margin'])
    lab = 'CONSISTENT' if rows[fav]['pass'] else 'INCONSISTENT'
    failing = [k for k in rows if not rows[k]['pass']]
    say('  %s: most favourable U point = %s (min margin %.4g) -> %s ; U points at which a condition fails: %s'
        % (what, fav, rows[fav]['min_margin'], lab, failing if failing else 'none'))
    return dict(label=lab, favourable=fav, failing=failing)


def b1_all(pts):
    hdr('B1 -- parity scale and heavy vectors (over U; V-mu x3 and /3; V-noP N/E)')
    choice('B1 most favourable U point = the point with the largest minimum margin (mass/bound) over the three D12 '
           'bounds of the C0 carrier M2; CONSISTENT iff that point passes all three (equivalently: some U point '
           'passes); M3 masses are reported; the 2 TeV leptoquark collider bound is reported against M_X (not in the '
           'rule); V-mu moves the physical M_WR (and w) to 3 m_R and m_R/3 at every U point')
    out = {}
    for fac, nm in ((1.0, 'C0'), (3.0, 'V-mu x3'), (1.0 / 3.0, 'V-mu /3')):
        rows = {}
        for lab in U_LABELS:
            r = b1_eval(pts[lab], fac)
            rows[lab] = r
            if nm == 'C0':
                m2, m3 = r['M2'], r['M3']
                say('  %-18s m_R %.5e g2 %.6f g3 %.6f y_t %.5f lambda %+.5f g4 %.5f gL=gR %.5f sin2w %.5f | M2: w '
                    '%.5e M_WR %.5e M_X %.5e M_Zp %.5e (X/WR %.5f, Zp/WR %.5f, %d massless, %d massive) | M3: w %.5e '
                    'M_WR %.5e M_X %.5e M_Zp %.5e (Zp/WR %.5f) | D12 margins M_X/(g4 1.28e6) %.3e, M_WR/6e3 %.3e, '
                    'M_Zp/5e3 %.3e ; M_X/2 TeV %.3e (reported)'
                    % (lab, r['mR'], r['g2'], r['g3'], r['yt'], r['lam'], r['g4'], r['gR'], r['sin2w'], m2['w'],
                       m2['M_WR'], m2['M_X'], m2['M_Zp'], m2['ratio_X_WR'], m2['ratio_Zp_WR'], m2['n_massless'],
                       m2['n_massive'], m3['w'], m3['M_WR'], m3['M_X'], m3['M_Zp'], m3['ratio_Zp_WR'],
                       r['margins']['M_X_KL'], r['margins']['M_WR'], r['margins']['M_Zp'],
                       r['reported_M_X_vs_LQ_collider']))
            else:
                say('  %s %-18s M_WR %.5e M_X %.5e M_Zp %.5e ; min margin %.3e ; pass %s'
                    % (nm, lab, r['M2']['M_WR'], r['M2']['M_X'], r['M2']['M_Zp'], r['min_margin'], r['pass']))
        rule = consistency_over_U(rows, 'B1 [%s]' % nm)
        mr = [rows[k]['mR'] for k in rows]
        say('  B1 [%s] ranges over U: m_R in [%.5e, %.5e] GeV ; M_WR (phys) in [%.5e, %.5e] GeV'
            % (nm, min(mr), max(mr), min(rows[k]['M2']['M_WR'] for k in rows), max(rows[k]['M2']['M_WR'] for k in rows)))
        out[nm] = dict(rows=rows, **rule)
    say('  B1 [V-noP]: N/E (gR(m_R) free, m_R undetermined)')
    out['V-noP'] = dict(label='N/E')
    say('  B1 CLASS: m_R NOT-A-PREDICTION (rule 1: surplus 0; the LR-generic D-parity scale); ratios PS-GENERIC. '
        'B1 = %s (numbers above).' % out['C0']['label'])
    return out


def b2_eval(pt, content, loops=2):
    r = C.ps_run(C.CONTENTS[content], pt['mR'], pt['g4'], pt['gL'], pt['gR'], pt['yt'], loops=loops)
    L = r['Lambda']
    cond = dict(unified=bool(r['unified']), above_mR=bool(L is not None and L > pt['mR']),
                below_MPl=bool(L is not None and L < C.MPL_RED), g_below_2=bool(r['gmax'] < 2.0 and not r['blowup']))
    ok = all(cond.values())
    if r['unified']:
        mm = min(math.log(L / pt['mR']), math.log(C.MPL_RED / L), math.log(2.0 / r['gmax']))
    else:
        mm = -math.inf
    return r, dict(content=content, loops=loops, label_U=pt['label'], Lambda=L, g_Lambda=r['g_Lambda'],
                   gmax=r['gmax'], gmax_each=r['gmax_each'], b=r['b'], blowup=r['blowup'], cond=cond, pass_=ok,
                   min_margin=mm, at_Lambda=r.get('at_Lambda'))


def b2_all(pts):
    hdr('B2 -- cutoff and perturbativity (two-loop PS gauge running from m_R per content, over U)')
    choice('B2 runs MENU-LR (primary), MIN-LR (= V-MIN) and COMP-LR (reported variant, not in sec. 7) at every U '
           'point, two-loop gauge, y_nu(m_R) = y_t(m_R), has_N = True, has_s = False, quartics frozen; the most '
           'favourable U point maximises min(ln(Lambda/m_R), ln(Mbar_Pl/Lambda), ln(2/g_max)); MENU-LR at one loop and '
           'the V-M3 content (reported only: B2 is not re-evaluated under V-M3) at the primary point')
    ps_menu, out = {}, {}
    for content in ('MENU-LR', 'MIN-LR', 'COMP-LR'):
        rows = {}
        for lab in U_LABELS:
            r, row = b2_eval(pts[lab], content)
            row['pass'] = row.pop('pass_')
            rows[lab] = row
            if content == 'MENU-LR':
                ps_menu[lab] = r
            say('  %-8s %-18s b = %s Lambda = %s GeV g(Lambda) = %s g_max = %.5f blow-up %s conditions %s'
                % (content, lab, np.round(row['b'], 4), e(row['Lambda'], 5),
                   'None' if row['g_Lambda'] is None else '%.5f' % row['g_Lambda'], row['gmax'], row['blowup'],
                   row['cond']))
        rule = consistency_over_U(rows, 'B2 [%s]' % content)
        Ls = [rows[k]['Lambda'] for k in rows if rows[k]['Lambda'] is not None]
        if Ls:
            say('  B2 [%s] Lambda over U in [%.5e, %.5e] GeV' % (content, min(Ls), max(Ls)))
        out[content] = dict(rows=rows, **rule)
    r1, row1 = b2_eval(pts['primary'], 'MENU-LR', loops=1)
    row1['pass'] = row1.pop('pass_')
    say('  MENU-LR one loop (primary): Lambda = %s GeV, g(Lambda) = %.5f (drafting 1.4352e15, 0.57353)'
        % (e(row1['Lambda'], 5), row1['g_Lambda']))
    rm3, rowm3 = b2_eval(pts['primary'], 'V-M3')
    rowm3['pass'] = rowm3.pop('pass_')
    say('  V-M3 content (reported): Lambda = %s GeV, g(Lambda) = %s, g_max %.5f'
        % (e(rowm3['Lambda'], 5), rowm3['g_Lambda'], rowm3['gmax']))
    out['MENU-LR one loop (primary)'] = row1
    out['V-M3 content (primary, reported)'] = rowm3
    out['V-K'] = dict(label='N/E')
    say('  B2 [V-K]: N/E (no unification condition; Lambda undefined)')
    p2 = out['MENU-LR']['rows']['primary']
    say('  B2 CLASS NOT-A-PREDICTION. B2 = %s (MENU-LR primary: Lambda %.5e GeV, g(Lambda) %.5f; expected 1.3527e15, '
        '0.5808)' % (out['MENU-LR']['label'], p2['Lambda'], p2['g_Lambda']))
    return out, ps_menu, rm3


def b3_all(pts, ps_menu, ps_m3):
    hdr('B3 -- Majorana ceiling f_max(m_R) (c_f = 17/2, ceiling sqrt(4 pi); recorded c_f = 4 and sqrt(2 pi)), over U')
    choice('B3 at each U point is computed on that point\'s own MENU-LR two-loop trajectory; the c_f = 4 (M3) value '
           'used by the V-M3 card and the T0 M3 variant is the recorded B3 value on the B2 primary (MENU-LR) '
           'trajectory (B2 is not re-evaluated under V-M3); the c_f = 4 value on the V-M3 content trajectory is '
           'reported only')
    out = {}
    for lab in U_LABELS:
        ps, pt = ps_menu[lab], pts[lab]
        fm = C.f_max(ps, 8.5, C.F_CEIL)
        f4 = C.f_max(ps, 4.0, C.F_CEIL)
        f2 = C.f_max(ps, 8.5, C.F_CEIL_2PI)
        w = C.carrier_w(pt['mR'], pt['gR'], 'M2')
        w3 = C.carrier_w(pt['mR'], pt['gR'], 'M3')
        out[lab] = dict(f_max=fm['f_max'], f_max_backward=fm['f_max_backward'], monotone=fm['monotone'],
                        f_max_cf4=f4['f_max'], f_max_2pi=f2['f_max'], w=w, w3=w3, cap=fm['f_max'] * w,
                        MN3_max=fm['f_max'] * w, cap_M3=f4['f_max'] * w3, Lambda=ps['Lambda'],
                        cross=dict(cf4_backward=f4['f_max_backward'], sqrt2pi_backward=f2['f_max_backward'],
                                   monotone_cf4=f4['monotone'], monotone_2pi=f2['monotone']))
        say('  %-18s f_max = %.6f (backward %.6f, monotone %s) -> M_N3 <= f_max w = %.5e GeV ; c_f = 4: %.6f ; '
            'sqrt(2 pi): %.6f ; cap(M3) = %.5e GeV' % (lab, fm['f_max'], fm['f_max_backward'], fm['monotone'],
                                                      fm['f_max'] * w, f4['f_max'], f2['f_max'], f4['f_max'] * w3))
    fs = [out[k]['f_max'] for k in out]
    say('  B3 over U: f_max in [%.5f, %.5f] ; M_N3 <= [%.5e, %.5e] GeV' % (min(fs), max(fs),
                                                                        min(out[k]['cap'] for k in out),
                                                                        max(out[k]['cap'] for k in out)))
    if ps_m3['unified']:
        fm3 = C.f_max(ps_m3, 4.0, C.F_CEIL)
        say('  (reported) c_f = 4 on the V-M3 content trajectory (primary): f_max = %.6f' % fm3['f_max'])
        out['V-M3 content cf4 (reported)'] = fm3['f_max']
    p = out['primary']
    say('  B3 CLASS LR-GENERIC; UNTESTABLE. Primary: f_max = %.5f (1.5882), c_f = 4: %.5f (2.1275), sqrt(2 pi): %.5f '
        '(1.4723); cap = %.5e GeV (1.8765e14)' % (p['f_max'], p['f_max_cf4'], p['f_max_2pi'], p['cap']))
    return out


def b8_all(pts):
    hdr('B8 -- electroweak vacuum (SM lambda over [M_t, m_R], over U)')
    out = {}
    for lab in U_LABELS:
        lp = pts[lab]['lambda_profile']
        out[lab] = lp
        say('  %-18s mu_inst = %s GeV ; lambda(m_R) = %+.6f ; min lambda on [M_t, m_R] = %+.6f at %.4e GeV ; '
            'crossings %s' % (lab, e(lp['mu_inst']), lp['lam_mR'], lp['lam_min'], lp['mu_lam_min'],
                              [e(x, 3) for x in lp['crossings_GeV']]))
    mi = [out[k]['mu_inst'] for k in out]
    say('  B8: mu_inst over U in [%.4e, %.4e] GeV ; lambda(m_R) in [%+.5f, %+.5f] -> RECORDED (metastable as the SM), '
        'SEESAW-GENERIC' % (min(mi), max(mi), min(out[k]['lam_mR'] for k in out), max(out[k]['lam_mR'] for k in out)))
    return out


def b9_all(pts, b1, S):
    hdr('B9 -- defects (monopole mass, G mu of the M2 Z2 strings, history condition)')
    choice('B9: string tension mu = pi w^2 (D9 estimate) with G = 1/(8 pi Mbar_Pl^2), i.e. G mu = w^2/(8 Mbar_Pl^2); '
           'monopole mass 4 pi M_X/g4^2; the Z2 strings exist for M2 iff S8 records them; monopoles formed after '
           'inflation overclose (D9, qualitative)')
    strings_M2 = 'Z2-STRINGS(M2)' in str(S.get('S8', ''))
    rows = {}
    for lab in U_LABELS:
        r = b1['C0']['rows'][lab]
        Mmon = 4 * PI * r['M2']['M_X'] / r['g4'] ** 2
        Gmu = r['M2']['w'] ** 2 / (8 * C.MPL_RED ** 2)
        rows[lab] = dict(M_monopole=Mmon, Gmu_M2=Gmu, w=r['M2']['w'])
    p = rows['primary']
    d13 = D['D13']
    viol = dict(CMB=p['Gmu_M2'] > d13['Gmu_CMB'], LVK_one_loop=p['Gmu_M2'] > d13['Gmu_LVK_A'],
                LVK_other=p['Gmu_M2'] > d13['Gmu_LVK_other'][0], NANOGrav=p['Gmu_M2'] > d13['Gmu_NANOGrav'])
    say('  primary: monopole mass %.4e GeV ; G mu (M2) = %.4e ; Z2 strings (S8 = %r): M2 %s, M3 none'
        % (p['M_monopole'], p['Gmu_M2'], S.get('S8'), strings_M2))
    say('  strings formed after inflation vs D13: CMB 1.5e-7 violated %s ; LVK one-loop 4e-15 violated %s (factor %.2e) '
        '; LVK other models ~1e-11 violated %s ; NANOGrav 1e-10 violated %s'
        % (viol['CMB'], viol['LVK_one_loop'], p['Gmu_M2'] / d13['Gmu_LVK_A'], viol['LVK_other'], viol['NANOGrav']))
    say('  over U: monopole mass in [%.4e, %.4e] GeV, G mu in [%.4e, %.4e]'
        % (min(r['M_monopole'] for r in rows.values()), max(r['M_monopole'] for r in rows.values()),
           min(r['Gmu_M2'] for r in rows.values()), max(r['Gmu_M2'] for r in rows.values())))
    strings_violate = strings_M2 and any(viol.values())
    monopoles_overclose = True                      # D9: pi_2(G/H) = Z for every carrier; overclosure (qualitative)
    hd = strings_violate   # audit defect 4 (pre-run fix): the frozen rule names D13 rows only (strings)
    choice('B9 HISTORY-DEPENDENT: D13 has rows for strings only; the flag is raised iff post-inflation M2 strings '
           'would violate a D13 row; post-inflation monopole overclosure (D9) is printed as a remark only')
    say('  history "PS breaks before the end of inflation, T_RH < m_R, no PS restoration" dilutes monopoles, strings '
        'and walls: compatible with every D13 row -> A9/B9 CONSISTENT ; post-inflation M2 strings violate a D13 row: '
        '%s ; post-inflation monopoles overclose (D9): %s -> HISTORY-DEPENDENT %s'
        % (strings_violate, monopoles_overclose, hd))
    return dict(rows=rows, strings_M2=strings_M2, violations_if_post_inflation=viol, history_exists=True,
                strings_violate_D13=strings_violate, monopoles_overclose=monopoles_overclose, label='CONSISTENT',
                history_dependent=hd)


# ======================================================================================================================
# B4: counterfactual rates (sec. 2 D2 frozen formulas)
# ======================================================================================================================
def tau_p_routes(yy, M_low, Lam):
    return C.tau_p_years(C.C_route1(yy, M_low)), C.tau_p_years(C.C_route2(yy, M_low, Lam))


def b4_record(mR, Lam, w):
    hdr('B4 -- baryon number: counterfactual R-PS rates (recorded), coupling bound, discriminating scale, n-nbar')
    D7, D9 = D['D7']['tau_p_epi0_yr'], D['D9']['tau_nnbar_s']
    out = dict(M_low=mR, Lambda=Lam, w=w, rates={})
    for yy in (1.0, 1e-2, 1e-4):
        t1, t2 = tau_p_routes(yy, mR, Lam)
        out['rates'][yy] = dict(route1=t1, route2=t2)
        say('  |y y\'| = %.0e, M_low = %.5e GeV, Lambda = %.5e GeV: route 1 tau(p -> e+ pi0) = %.4e yr ; route 2 %.4e yr'
            % (yy, mR, Lam, t1, t2))
    t1, t2 = tau_p_routes(1e-2, mR, Lam)
    b1 = 1e-2 * math.sqrt(t1 / D7)
    b2 = 1e-2 * math.sqrt(t2 / D7)
    say('  D7 (2.4e34 yr) alone requires |y y\'| < %.3e (route 1) and < %.3e (route 2) at M_low = m_R' % (b1, b2))
    Mmax = {}
    for fac in (10.0, 100.0):
        thr = D7 / fac
        Mmax[fac] = mR * (thr / t1) ** 0.25
        say('  largest heavy-state scale that discriminates (route 1, |y y\'| = 1e-2, threshold D7/%g = %.2e yr): '
            '%.4e GeV = %.3f m_R' % (fac, thr, Mmax[fac], Mmax[fac] / mR))
    nn = {}
    for lam, f in ((0.1, 0.1), (1.0, 1.0)):
        nn[(lam, f)] = C.tau_nnbar_s(lam, f, w, mR)
        say('  n-nbar (I_MM): lambda_MM = %.1f, f = %.1f, M_6 = m_R, w = %.4e GeV: tau = %.4e s (D9/10 = %.2e s)'
            % (lam, f, w, nn[(lam, f)], D9 / 10))
    tq = C.tau_p_years(1.0 / C.MPL_RED ** 2)
    say('  (reported) QQQL/Mbar_Pl^2: tau = %.3e yr (sec. 2 D2 quotes ~8e44 yr from the draft\'s chiral estimate; the '
        'direct form factor lengthens every lifetime by 3.83)' % tq)
    say('  A4p/A4n data: no published discovery (>= 5 sigma) of nucleon decay or n-nbar (D7 %.1e yr, D8 %.1e yr, D9 '
        '%.2e s): NOT-EXCLUDED' % (D7, D['D8']['tau_p_nuK_yr'], D9))
    out.update(coupling_bound=dict(route1=b1, route2=b2), M_max_discriminating=Mmax,
               nnbar={'%g,%g' % k: v for k, v in nn.items()}, tau_QQQL_Planck=tq)
    return out


# ======================================================================================================================
# B6: light-neutrino map
# ======================================================================================================================
B6_ML = (0.0, 1e-4, 1e-3, 1e-2, 3e-2, 0.1)
B6_PH = np.linspace(0.0, 2 * PI, 4, endpoint=False)


def b6a_scan(cap, eta, w, label):
    worst_rt, worst_sv, worst_cap, smin, fails, n = 0.0, 0.0, 0.0, 1.0, [], 0
    for order in ('NO', 'IO'):
        for ml in B6_ML:
            for a21 in B6_PH:
                for a31 in B6_PH:
                    r = C.b6a_point(order, ml, a21, a31, cap, eta, w)
                    n += 1
                    worst_rt = max(worst_rt, r['round_trip'])
                    worst_sv = max(worst_sv, r['max_sv_Y'])
                    worst_cap = max(worst_cap, r['M_N3'] / cap)
                    smin = min(smin, r['s'])
                    if not r['ok']:
                        fails.append((order, ml, a21, a31))
    ok = not fails
    say('  B6(a) [%s] cap %.5e GeV, eta %.5f: %d points ; worst round trip %.2e (<= 1e-10) ; largest singular value '
        'of Y_nu %.4f (<= 1) ; max M_N3/cap %.6f (<= 1) ; smallest s %.4f ; failures %d -> %s'
        % (label, cap, eta, n, worst_rt, worst_sv, worst_cap, smin, len(fails),
           'REACHABLE-ALL' if ok else 'FAILURE (bug: run BROKEN)'))
    return dict(label=label, cap=cap, eta=eta, n=n, worst_round_trip=worst_rt, max_sv_Y=worst_sv,
                max_MN3_over_cap=worst_cap, s_min=smin, failures=fails, ok=ok)


def mbb_band(order, P=None, n=2301):
    ml = np.linspace(0.0, D['D2p']['m_lightest_max'], n)
    ex = np.array([C.mbb_extremes(order, x, P) for x in ml])
    return float(ex[:, 0].min()), float(ex[:, 1].max())


def io_extremes():
    out = []
    for k in ('dm21', 'dm32'):
        rng_ = C.OSC_IO_3S[k]
        for side, v in zip(('lo', 'hi'), rng_):
            out.append(("D1' %s %s = %g" % (k, side, v), C.osc('IO', **{k: v})))
    return out


def b6_all(pts, b3):
    hdr('B6 -- light-neutrino map (C0): (a) reachability, (b) m_bb bands, (c) cosmology')
    choice('B6(a) phase grid (a21, a31) in {0, pi/2, pi, 3 pi/2}^2; evaluated at the primary cap/eta/w and at every '
           'SM-side U point (its own cap, eta(M_Z), w) and with eta(M_t) (U enters every B6 interval); V-M1 has no '
           'frozen ceiling formula of its own, so its B6 cap is the C0 cap; the M3 cap is also reported')
    a = {}
    for lab in U_LABELS:
        pt = pts[lab]
        a[lab] = b6a_scan(b3[lab]['cap'], pt['eta_MZ'], b3[lab]['w'], lab)
    p = pts['primary']
    a['eta(M_t)'] = b6a_scan(b3['primary']['cap'], p['eta_Mt'], b3['primary']['w'], 'eta(M_t)')
    a['M3 cap (reported)'] = b6a_scan(b3['primary']['cap_M3'], p['eta_MZ'], b3['primary']['w3'], 'M3 cap (reported)')
    reach = all(v['ok'] for k, v in a.items() if k != 'M3 cap (reported)')      # the M3 cap is reported only
    say('  B6(a): %s' % ('REACHABLE-ALL' if reach else 'FAILURE -> BROKEN (sec. 4 B6(a))'))
    choice('B6(b), (c): the nuisance scan is D1 central plus the ten one-at-a-time D1 3-sigma extremes of the T0 U '
           'list (NO) and the D1\' extremes of Dm21^2, Dm32^2 (IO); m_bb bands from the analytic min/max over the '
           'Majorana phases on a 2301-point m_lightest grid in [0, 0.023] eV')
    bands = {}
    for order, sets in (('NO', [('D1 central', C.osc('NO'))] + C.osc_3sigma_extremes()),
                        ('IO', [("D1' central", C.osc('IO'))] + io_extremes())):
        rows = {}
        for lab, P in sets:
            lo, hi = mbb_band(order, P)
            rows[lab] = dict(lo=lo, hi=hi)
        lo_f = min(r['lo'] for r in rows.values())
        c = rows[sets[0][0]]
        bands[order] = dict(rows=rows, lo_favourable=lo_f, central=c)
        say('  B6(b) %s: m_bb band over m_lightest in [0, 0.023] eV and all phases (central) [%.3f, %.3f] meV ; lowest '
            'lower end over the scan %.3f meV (EXCLUDED iff > %.0f meV for both orderings)'
            % (order, c['lo'] * 1e3, c['hi'] * 1e3, lo_f * 1e3, D['D6']['mbb_max'] * 1e3))
    b6b = 'EXCLUDED' if (bands['NO']['lo_favourable'] > D['D6']['mbb_max']
                         and bands['IO']['lo_favourable'] > D['D6']['mbb_max']) else 'NOT-EXCLUDED'
    say('  B6(b): %s (D6: most favourable limit 0.122 eV; the floor comparison uses 0.028 eV: IO floor %.2f meV, KL1 '
        '18.2 meV)' % (b6b, bands['IO']['central']['lo'] * 1e3))
    cos = {}
    for order, sets in (('NO', [('D1 central', C.osc('NO'))] + C.osc_3sigma_extremes()),
                        ('IO', [("D1' central", C.osc('IO'))] + io_extremes())):
        sig = {lab: C.sigma_nu(order, 0.0, P) for lab, P in sets}
        fav = min(sig, key=sig.get)
        cos[order] = dict(Sigma_min=sig, favourable=fav, Sigma_fav=sig[fav])
    viol = {}
    for reading in ('both', 'NO-only'):
        v_no = not (0.0 < D['D2p']['m_lightest_max'])
        v_io = (not (0.0 < D['D2p']['m_lightest_max'])) if reading == 'both' else False
        viol[reading] = dict(NO=v_no, IO=v_io, EXCLUDED=(v_no and v_io))
    b6c = 'EXCLUDED' if all(viol[r]['EXCLUDED'] for r in viol) else 'NOT-EXCLUDED'
    say('  B6(c): generic minimum m_lightest = 0: Sigma_min(NO) = %.5f eV (favourable %s: %.5f), Sigma_min(IO) = %.5f '
        'eV (favourable %s: %.5f); D2\' (m_lightest < 0.023 eV) satisfied by m_lightest = 0 under both ordering '
        'readings -> %s ; D3 (0.163 eV): NO %s, IO %s ; IO vs D2 (0.0642 eV, prior-mixed, generic): %.4f > 0.0642 '
        'recorded' % (cos['NO']['Sigma_min']['D1 central'], cos['NO']['favourable'], cos['NO']['Sigma_fav'],
                      cos['IO']['Sigma_min']["D1' central"], cos['IO']['favourable'], cos['IO']['Sigma_fav'], b6c,
                      cos['NO']['Sigma_fav'] < D['D3']['Sigma_max'], cos['IO']['Sigma_fav'] < D['D3']['Sigma_max'],
                      cos['IO']['Sigma_min']["D1' central"]))
    say('  B6 CLASS SEESAW-GENERIC throughout.')
    return dict(a=a, reachable_all=reach, b=bands, b_label=b6b, c=cos, c_violation=viol, c_label=b6c)


# ======================================================================================================================
# B10: card T2
# ======================================================================================================================
def t2_all(pts, b3):
    hdr('B10 -- card T2 (type-II dominance with P): ratio bands, heavy mixing, ceiling condition')
    choice('T2 U envelope: D1/D1\' central, the one-at-a-time 3-sigma extremes of Dm21^2 (both orderings) and of '
           'Dm31^2 / Dm32^2 (lo with the smaller |Dm32^2|, as edit_numbers (E)), eta(M_t), and every SM-side U point '
           '(its own eta(M_Z), f_max, w)')
    p = pts['primary']
    b = b3['primary']
    sets = [('central', dict(eta=p['eta_MZ'], fm=b['f_max'], w=b['w'], P_NO=None, P_IO=None))]
    for k in ('dm21',):
        for i, side in enumerate(('lo', 'hi')):
            v = C.OSC_NO_3S[k][i]
            sets.append(('%s %s' % (k, side), dict(eta=p['eta_MZ'], fm=b['f_max'], w=b['w'], P_NO=C.osc('NO', dm21=v),
                                                   P_IO=C.osc('IO', dm21=v))))
    for i, side in enumerate(('lo', 'hi')):
        sets.append(('dm3l %s' % side, dict(eta=p['eta_MZ'], fm=b['f_max'], w=b['w'],
                                            P_NO=C.osc('NO', dm31=C.OSC_NO_3S['dm31'][i]),
                                            P_IO=C.osc('IO', dm32=C.OSC_IO_3S['dm32'][1 - i]))))
    sets.append(('eta(M_t)', dict(eta=p['eta_Mt'], fm=b['f_max'], w=b['w'], P_NO=None, P_IO=None)))
    for lab in U_LABELS[1:]:
        sets.append(('U ' + lab, dict(eta=pts[lab]['eta_MZ'], fm=b3[lab]['f_max'], w=b3[lab]['w'], P_NO=None,
                                      P_IO=None)))
    rows = {}
    for lab, a in sets:
        r = C.t2_bands(a['eta'], a['fm'], a['w'], a['P_NO'], a['P_IO'])
        rows[lab] = r
        say('  %-20s NO %s | IO %s' % (lab, {k: '[%.4f, %.4f]' % v for k, v in r['NO']['bands'].items()},
                                       {k: '[%.4f, %.4f]' % v for k, v in r['IO']['bands'].items()}))
        for order in ('NO', 'IO'):
            for mk, cv in r[order]['ceiling'].items():
                say('  %-20s   %s %-16s m_heaviest(m_R) = %.5f eV ; v_L >= %.5f eV ; w/v_L <= %.4e ; M_N(heaviest) <= '
                    '%.4e GeV' % ('', order, mk, cv['m_heaviest_mR_eV'], cv['v_L_min_eV'], cv['w_over_vL_max'],
                                  cv['M_N_heaviest_max']))
    env = {}
    for order in ('NO', 'IO'):
        env[order] = {}
        for k in rows['central'][order]['bands']:
            env[order][k] = (min(r[order]['bands'][k][0] for r in rows.values()),
                             max(r[order]['bands'][k][1] for r in rows.values()))
        vl = [cv['v_L_min_eV'] for r in rows.values() for cv in r[order]['ceiling'].values()]
        wv = [cv['w_over_vL_max'] for r in rows.values() for cv in r[order]['ceiling'].values()]
        env[order]['v_L_min_eV'] = (min(vl), max(vl))
        env[order]['w_over_vL_max'] = (min(wv), max(wv))
    say('  T2 envelope over the U settings: NO %s ; IO %s' % (env['NO'], env['IO']))
    U = C.u_pmns('NO')
    say('  heavy mixing matrix = U_PMNS (D1 central, NO), |U| = %s (exact only for a Hermitian charged-lepton mass '
        'matrix; otherwise up to the L-R charged-lepton misalignment, NOT-ASSESSED, D11)'
        % np.array2string(np.abs(U), precision=4))
    say('  estimate v_L ~ (beta/rho) v^2/w = (beta/rho) x %.4f eV -> the ceiling needs beta/rho >~ %.3f'
        % (C.V_EW ** 2 / b['w'] * 1e9, rows['central']['NO']['ceiling']['m_lightest=0']['v_L_min_eV']
           / (C.V_EW ** 2 / b['w'] * 1e9)))
    say('  T2: CONDITIONAL, LR-GENERIC, POSITIVE, UNTESTABLE -> RECORDED / UNTESTABLE')
    cen = rows['central']
    return dict(rows={k: {o: dict(bands=v[o]['bands'], ceiling=v[o]['ceiling']) for o in ('NO', 'IO')}
                      for k, v in rows.items()},
                envelope=env, heavy_mixing_abs=np.abs(U), label='RECORDED / UNTESTABLE',
                central_bands={o: cen[o]['bands'] for o in ('NO', 'IO')})


# ======================================================================================================================
# B7: card T0 (sec. 5.1)
# ======================================================================================================================
D2P = D['D2p']['m_lightest_max']


def mval(rec):
    """m_lightest,min of a t0_mmin record for comparisons: 'empty' -> +inf, '<1e-6' -> 1e-6."""
    if rec is None or rec.get('status') == 'empty' or rec.get('m_min') is None:
        return math.inf
    return float(rec['m_min'])


def order_passes(order, rec, reading):
    """D2' for one ordering (sec. 0.5 ordering rule): NO: m_1 < 0.023 eV; IO under the both-orderings reading:
    m_3 < 0.023 eV; IO under the NO-only reading: compared only with D3 (never decisive), so no cosmological row can
    exclude it: passes iff its accepted set is non-empty."""
    if rec is None or rec.get('status') == 'empty' or rec.get('m_min') is None:
        return False
    if order == 'NO' or reading == 'both':
        return mval(rec) < D2P
    return True


def intervals(idx):
    out, s = [], None
    for k in idx:
        if s is None:
            s = p = k
        elif k == p + 1:
            p = k
        else:
            out.append((s, p)); s = p = k
    if s is not None:
        out.append((s, p))
    return out


class T0Builder:
    def __init__(self, pts, b3):
        self.P0 = pts['primary']
        self.base = dict(pt=self.P0, fmax=b3['primary']['f_max'], VL=C.ckm(), r_u=C.R_U, r_c=C.R_C,
                         eta=self.P0['eta_MZ'], carrier='M2', cap_factor=1.0)

    def build(self, label, order='NO', P=None, ngrid=90, npol=5, **over):
        a = dict(self.base)
        a.update(over)
        pt = a['pt']
        MD, mD = C.t0_dirac(pt, a['VL'], a['r_u'], a['r_c'])
        w = C.carrier_w(pt['mR'], pt['gR'], a['carrier'])
        cap = a['fmax'] * w * a['cap_factor']
        S = C.T0Setting(order, MD, a['eta'], cap, P=P, ngrid=ngrid, npol=npol, label=label)
        S.meta = dict(label=label, order=order, U_point=pt['label'], mR=pt['mR'], gR=pt['gR'], yt=pt['yt'], s=pt['s'],
                      eta=a['eta'], fmax=a['fmax'], carrier=a['carrier'], w=w, cap_factor=a['cap_factor'], cap=cap,
                      r_u=a['r_u'], r_c=a['r_c'], mD=mD, P=S.P, ngrid=ngrid, npol=npol,
                      VL_is_CKM=bool(np.allclose(a['VL'], C.ckm())), VL_abs=np.abs(a['VL']))
        say('  setting %-40s %s: U point %s, m_R %.5e, eta %.5f, f_max %.5f, carrier %s, w %.5e, cap %.5e GeV, '
            'M_D diag %s, osc %s, grid %dx%d/%d' % (label, order, pt['label'], pt['mR'], a['eta'], a['fmax'],
                                                  a['carrier'], w, cap, np.array2string(mD, precision=5),
                                                  {k: S.P[k] for k in S.P}, ngrid, ngrid, npol))
        return S


def slim(rec):
    """JSON copy of a t0_mmin record (the 6 + 6 monotonicity checks are kept)."""
    return dict(rec)


SM_GROUP = {'SM loops 1': 'SM loops', 'SM loops 3': 'SM loops', 'alpha_s +1 sigma': 'alpha_s',
            'alpha_s -1 sigma': 'alpha_s', 'M_t +1 sigma': 'M_t', 'M_t -1 sigma': 'M_t', 'V7': 'V7'}
OSC_GROUPS = ('s12', 's23', 'delta_deg', 'dm21', 'dm31', 'dm32')


def t0_nonosc_entries(pts, b3, P0):
    """Sec. 1.6 T0 U points other than the oscillation extremes: r_u x (1 +- 0.4), r_c x (1 +- 0.15), the SM-side
    points (SM loops 1 and 3, alpha_s +- 1 sigma, M_t +- 1 sigma, V7) and eta(m_R -> M_t)."""
    L = []
    for f in C.T0_U_FACTORS['r_u']:
        L.append(dict(label='r_u x %.2f' % f, group='r_u', kw=dict(r_u=C.R_U * f), factor=f))
    for f in C.T0_U_FACTORS['r_c']:
        L.append(dict(label='r_c x %.2f' % f, group='r_c', kw=dict(r_c=C.R_C * f), factor=f))
    for lab in U_LABELS[1:]:
        pt = pts[lab]
        L.append(dict(label=lab, group=SM_GROUP[lab], kw=dict(pt=pt, fmax=b3[lab]['f_max'], eta=pt['eta_MZ']),
                      sm=SM_KW[lab]))
    L.append(dict(label='eta(m_R -> M_t)', group='eta', kw=dict(eta=P0['eta_Mt'])))
    return L


def t0_U_scan(B, order, entries, prim_rec, P_base, b3):
    """One-at-a-time U settings (bisection only), then the favourable corner (every U parameter at the end that
    lowered m_lightest,min below the primary value), then the most favourable U point (minimum over the primary and
    all settings).  Returns ({label: record}, most-favourable record)."""
    out = {}
    for u in entries:
        S = B.build(u['label'], order, **u['kw'])
        u['rec'] = C.t0_mmin(S, log=say)
        out[u['label']] = dict(group=u['group'], setting=S.meta, mmin=slim(u['rec']))
    m0 = mval(prim_rec)
    groups = []
    for u in entries:
        if u['group'] not in groups:
            groups.append(u['group'])
    chosen = {}
    for g in groups:
        best = min((u for u in entries if u['group'] == g), key=lambda u: mval(u['rec']))
        if mval(best['rec']) < m0:
            chosen[g] = best
    say('  %s favourable ends: %s' % (order, {g: '%s (%s)' % (u['label'], e(mval(u['rec']), 5))
                                             for g, u in chosen.items()}))
    Pc = dict(P_base)
    for g in OSC_GROUPS:
        if g in chosen:
            Pc[g] = chosen[g]['osc'][g]
    kw = dict(P=Pc)
    if 'r_u' in chosen:
        kw['r_u'] = C.R_U * chosen['r_u']['factor']
    if 'r_c' in chosen:
        kw['r_c'] = C.R_C * chosen['r_c']['factor']
    smkw = {}
    for g in ('SM loops', 'alpha_s', 'M_t', 'V7'):
        if g in chosen:
            smkw.update(chosen[g]['sm'])
    if smkw:
        ptc = C.sm_point(label='favourable corner', **smkw)
        psc = C.ps_run(C.MENU_LR, ptc['mR'], ptc['g4'], ptc['gL'], ptc['gR'], ptc['yt'])
        fmc = C.f_max(psc, 8.5, C.F_CEIL)['f_max']
        say('  corner SM point %s: m_R %.5e, eta(M_Z) %.5f, eta(M_t) %.5f, f_max %.6f'
            % (smkw, ptc['mR'], ptc['eta_MZ'], ptc['eta_Mt'], fmc))
        kw.update(pt=ptc, fmax=fmc)
    else:
        ptc = B.P0
    kw['eta'] = ptc['eta_Mt'] if 'eta' in chosen else ptc['eta_MZ']
    lab = 'favourable corner' if order == 'NO' else 'IO favourable corner'
    S = B.build(lab, order, **kw)
    rec = C.t0_mmin(S, log=say)
    out[lab] = dict(group='corner', chosen={g: u['label'] for g, u in chosen.items()}, sm_kw=smkw, setting=S.meta,
                    mmin=slim(rec))
    allr = {'primary': prim_rec} | {k: v['mmin'] for k, v in out.items()}
    favk = min(allr, key=lambda k: mval(allr[k]))
    say('  %s over U: m_lightest,min in [%s, %s] eV ; most favourable U point: %s (m_lightest,min = %s eV) ; '
        'settings: %d' % (order, e(min(mval(r) for r in allr.values()), 5), e(max(mval(r) for r in allr.values()), 5),
                          favk, e(mval(allr[favk]), 5), len(out)))
    return out, dict(setting=favk, m_min=mval(allr[favk]))


def t0_all(ctx, pts, b3, n_haar=50):
    """Card T0.  n_haar = 50 is the frozen number of Haar draws (sec. 5.1); only unit tests pass fewer."""
    hdr('B7 -- card T0 (sec. 5.1): texture M_nuD = M_u, V_L = V_CKM, type I, F fixed by light data')
    B = T0Builder(pts, b3)
    P0 = B.P0
    t_start = time.time()
    out = dict(primary={}, U_NO={}, U_IO={}, C={}, haar={})
    # ---------------- primary settings: full 400-point grids and bisections
    say('-- primary settings (NO and IO): 400-point grid x (90 x 90 phases + 5 polishes), then the bracketed bisection')
    for order in ('NO', 'IO'):
        S = B.build('primary %s' % order, order=order)
        gr = C.t0_full_grid(S, collect=True, log=say)
        rec = C.t0_mmin(S, grid_result=gr, log=say)
        acc = gr['accepted_set']
        iv = [(float(C.T0_GRID[a]), float(C.T0_GRID[b])) for a, b in intervals(gr['accepted_idx'])]
        say('  primary %s: accepted m_lightest grid values: %d, intervals %s eV' % (order, len(gr['accepted_idx']),
                                                                                 [(e(a, 4), e(b, 4)) for a, b in iv]))
        say('  primary %s accepted set A: %d points ; M_N1 in [%s, %s], M_N2 in [%s, %s], M_N3 in [%s, %s] GeV ; '
            'fraction with M_N1 >= 1e9 GeV = %s ; m_bb on A with m_lightest < 0.023 eV: %s eV ; with Sigma < 0.0642 '
            'eV: %s eV' % (order, acc['n_points'], e(acc['M_N_min'][0], 3), e(acc['M_N_max'][0], 3),
                           e(acc['M_N_min'][1], 3), e(acc['M_N_max'][1], 3), e(acc['M_N_min'][2], 3),
                           e(acc['M_N_max'][2], 3), acc['frac_M_N1_ge_1e9'], acc['mbb_range_D2p'],
                           acc['mbb_range_D2']))
        out['primary'][order] = dict(setting=S.meta, mmin=slim(rec), grid_first_accepted=gr['first_accepted'],
                                     accepted_intervals=iv, accepted_set=acc, grid_seconds=gr['seconds'],
                                     g_grid=gr['g'])
    # ---------------- U points (NO only, bisection only)
    say('-- U points (NO only, bisection only): 10 D1 extremes, r_u +-, r_c +-, SM loops 1 and 3, alpha_s +-, M_t +-, '
        'V7, eta(M_t), favourable corner')
    choice('T0 SM-side U points (SM loops, alpha_s, M_t, V7) change every SM-derived T0 input consistently: m_R, gR, '
           'y_t(m_R), s, eta(M_Z), w and f_max (B3 at that point); the other U points change only their own input')
    choice('T0 favourable corner: for each U parameter (s12, s23, delta, Dm21, Dm31, r_u, r_c, SM loops, alpha_s, M_t, '
           'V7, eta) the end with the lowest m_lightest,min is taken iff it is below the primary value; the SM-side '
           'choices are combined in one SM point (its own B3 f_max is computed); the most favourable U point is the '
           'minimum over the primary and the 23 settings')
    osc_NO = [dict(label=lab, group=lab.split()[1], kw=dict(P=P), osc=P) for lab, P in C.osc_3sigma_extremes()]
    other = t0_nonosc_entries(pts, b3, P0)
    out['U_NO'], out['NO_most_favourable'] = t0_U_scan(B, 'NO', osc_NO + other, out['primary']['NO']['mmin'],
                                                        C.osc('NO'), b3)
    # ---------------- IO re-run over U only if IO fails D2' at the primary point
    io_prim = out['primary']['IO']['mmin']
    io_fails = not order_passes('IO', io_prim, 'both')
    out['IO_rerun'] = bool(io_fails)
    if io_fails:
        choice('T0 IO re-run over U: the IO 3-sigma extremes available in sec. 0.5 (s12 and Dm21 from D1, Dm32 from '
               'D1\'), every non-oscillation U point and the IO favourable corner; the s23 and delta 3-sigma extremes '
               'of IO are not in sec. 0.5 and are skipped')
        osc_IO = []
        for k, src in (('s12', C.OSC_NO_3S), ('dm21', C.OSC_NO_3S), ('dm32', C.OSC_IO_3S)):
            for i, side in enumerate(('lo', 'hi')):
                P = C.osc('IO', **{k: src[k][i]})
                osc_IO.append(dict(label="IO D1%s %s %s" % ("'" if k == 'dm32' else '', k, side), group=k,
                                   kw=dict(P=P), osc=P))
        other_IO = [dict(u, label='IO ' + u['label'], kw=dict(u['kw'], P=C.osc('IO'))) for u in other]
        out['U_IO'], out['IO_most_favourable'] = t0_U_scan(B, 'IO', osc_IO + other_IO, io_prim, C.osc('IO'), b3)
    else:
        say('  IO passes D2\' at the primary point (m_3,min = %s eV < 0.023 eV): not re-run over U' % e(mval(io_prim), 5))
    # ---------------- C variants (NO only, bisection only)
    say('-- C variants (NO only, bisection only)')
    choice('T0 V-mu moves the physical M_WR, hence w and the cap, by x3 and /3 (M_D, eta, s at m_R unchanged); the '
           'M3 variant uses w = 2 m_R/gR and the recorded B3 c_f = 4 f_max; "sqrt(4 pi) at m_R only" is f_max = '
           'sqrt(4 pi) without running; each C variant\'s T0 label is decided by its NO accepted set (variants are NO '
           'only, sec. 5.1)')
    bp = b3['primary']
    cvars = [('V_L = 1', dict(VL=np.eye(3))),
             ('f_max = 1.0', dict(fmax=1.0)),
             ('f_max = sqrt(2 pi) ceiling (B3, 1.4723)', dict(fmax=bp['f_max_2pi'])),
             ('f_max = sqrt(4 pi) at m_R only', dict(fmax=C.F_CEIL)),
             ('eta = 1', dict(eta=1.0)),
             ('carrier M3 (c_f = 4)', dict(carrier='M3', fmax=bp['f_max_cf4'])),
             ('V-mu x3', dict(cap_factor=3.0)),
             ('V-mu /3', dict(cap_factor=1.0 / 3.0))]
    for lab, kw_ in cvars:
        S = B.build(lab, 'NO', **kw_)
        rec = C.t0_mmin(S, log=say)
        out['C'][lab] = dict(setting=S.meta, mmin=slim(rec), label=('T0-ALLOWED' if order_passes('NO', rec, 'both')
                                                                    else 'T0-EXCLUDED'))
    say('-- Haar-random V_L: %d draws, 45 x 45 phase grid, 3 polishes, bisection only' % n_haar)
    rng = ctx.rng(seed=C.SEED_T0_HAAR)
    hm = []
    for k in range(n_haar):
        VL = C.haar_unitary(rng)
        S = B.build('Haar draw %02d' % k, 'NO', ngrid=45, npol=3, VL=VL)
        rec = C.t0_mmin(S, log=say)
        hm.append(mval(rec))
        out['haar'][k] = dict(VL_abs=np.abs(VL), VL=VL, mmin=slim(rec))
    hm = np.array(hm)
    fin = hm[np.isfinite(hm)]
    frac_exc = float(np.mean(~(hm < D2P)))
    union_min = float(hm.min())
    say('  Haar: m_1,min over the %d draws: min %s, median %s, max %s eV ; fraction individually T0-EXCLUDED %.3f ; '
        'union label %s' % (n_haar, e(union_min, 4), e(float(np.median(fin)), 4) if len(fin) else None,
                            e(float(fin.max()), 4) if len(fin) else None, frac_exc,
                            'T0-ALLOWED' if union_min < D2P else 'T0-EXCLUDED'))
    out['C']['Haar V_L (union of %d)' % n_haar] = dict(m_min=union_min, frac_individually_excluded=frac_exc,
                                                       label=('T0-ALLOWED' if union_min < D2P else 'T0-EXCLUDED'))
    out['seconds'] = time.time() - t_start
    return out


def t0_labels(T, reading):
    """Sec. 5.1 labels and flags under one ordering reading ('both' or 'NO-only')."""
    pNO = T['primary']['NO']['mmin']
    pIO = T['primary']['IO']['mmin']
    fav_NO = T['NO_most_favourable']['m_min']
    pass_NO = fav_NO < D2P
    io_recs = [pIO] + [v['mmin'] for v in T['U_IO'].values()]
    pass_IO = any(order_passes('IO', r, reading) for r in io_recs)
    A_empty = (T['primary']['NO']['accepted_set']['n_points'] == 0 and
               T['primary']['IO']['accepted_set']['n_points'] == 0)
    label = 'T0-EXCLUDED' if (A_empty or not (pass_NO or pass_IO)) else 'T0-ALLOWED'
    mNO = mval(pNO)
    sNO = pNO.get('Sigma_at_m_min')
    flags = []
    if D2P - mNO < 3e-3:
        flags.append('MARGINAL')
    if sNO is not None and sNO > D['D2']['Sigma_max'] - 0.003:
        flags.append('D2-TENSION')
    if not order_passes('IO', pIO, reading):
        flags.append('NO-ONLY')
    lep = []
    for o in ('NO', 'IO'):
        a = T['primary'][o]['accepted_set']
        if a['n_points'] > 0:
            lep.append(a['M_N_max'][0] is not None and a['M_N_max'][0] < D['D14']['M_N1_flag'])
    if lep and all(lep):
        flags.append('NO-N1-LEPTOGENESIS')
    return dict(label=label, flags=flags, pass_NO=pass_NO, pass_IO=pass_IO, fav_NO=fav_NO, A_empty=A_empty)


def t0_summary(T):
    hdr('B7 -- card T0 labels (sec. 5.1)')
    L = {r: t0_labels(T, r) for r in ('both', 'NO-only')}
    for r, v in L.items():
        say('  ordering reading %-8s: %s ; flags %s ; NO passes D2\' at the most favourable U point: %s (m_1,min %s eV) ; '
            'IO passes: %s' % (r, v['label'], v['flags'], v['pass_NO'], e(v['fav_NO'], 5), v['pass_IO']))
    diff = (L['both']['label'] != L['NO-only']['label']) or (set(L['both']['flags']) != set(L['NO-only']['flags']))
    choice('T0 ordering readings: the deciding reading is the one under which T0 is not excluded; if both allow it (or '
           'both exclude it), the both-orderings reading (D2\' applied to the lightest mass of either ordering, as the '
           'abstract states) decides; its flags are the reported ones, the flags of both readings are printed, and '
           'D2\'-ORDERING is raised iff a label or flag differs')
    if L['both']['label'] == 'T0-ALLOWED' or L['NO-only']['label'] != 'T0-ALLOWED':
        decider = 'both'
    else:
        decider = 'NO-only'
    label = L[decider]['label']
    flags = list(L[decider]['flags'])
    if diff:
        flags.append("D2'-ORDERING")
    say('  deciding ordering reading: %s' % decider)
    variant_labels = {k: v['label'] for k, v in T['C'].items()}
    fragile = [k for k, v in variant_labels.items() if v != label]
    if fragile:
        flags.append('FRAGILE')
    pNO, pIO = T['primary']['NO'], T['primary']['IO']
    say('  T0 variants: %s' % variant_labels)
    say('  T0 = %s [%s] ; FRAGILE from: %s' % (label, ', '.join(flags) if flags else '-', fragile if fragile else 'none'))
    say('  recorded predictions (kill list KL6): NO m_1,min = %s eV, Sigma_min = %s eV ; IO m_3,min = %s eV, Sigma_min '
        '= %s eV ; max m_bb on A (NO) with m_1 < 0.023 eV = %s eV, with Sigma < 0.0642 eV = %s eV ; IO: %s / %s eV ; '
        'M_N1 on A (NO) in [%s, %s] GeV'
        % (e(mval(pNO['mmin']), 4), e(pNO['mmin'].get('Sigma_at_m_min'), 4), e(mval(pIO['mmin']), 4),
           e(pIO['mmin'].get('Sigma_at_m_min'), 4), e(pNO['accepted_set']['mbb_range_D2p'][1], 3),
           e(pNO['accepted_set']['mbb_range_D2'][1], 3), e(pIO['accepted_set']['mbb_range_D2p'][1], 3),
           e(pIO['accepted_set']['mbb_range_D2'][1], 3), e(pNO['accepted_set']['M_N_min'][0], 3),
           e(pNO['accepted_set']['M_N_max'][0], 3)))
    say('  T0 CLASS PS-GENERIC, FORCED = CONDITIONAL; T0 never changes the overall label.')
    return dict(label=label, flags=flags, readings=L, decider=decider, variant_labels=variant_labels,
                fragile_from=fragile)


# ======================================================================================================================
# Items, cards, tuples, FRAGILE, overall labels (secs. 1.4, 7, 8)
# ======================================================================================================================
ITEM_TEXT = {
    'A1': 'one-step breaking PS -> SM at m_R by the D5 condensate', 'A2': 'three light Majorana neutrinos; 0nubb by '
    'light exchange only', 'A3': 'no gauge-mediated proton decay', 'A4p': 'exact baryon number, Delta B = 1 part (no '
    'proton decay in any channel)', 'A4n': 'exact baryon number, Delta B = 2 part (no n-nbar)', 'A5': 'heavy-vector '
    'content and ratios', 'A6': 'heavy-scalar sum rule of the M2 carrier', 'A7': 'fluctuation tie f_S = F, m_6 = m_10 '
    'at Lambda', 'A8': 'no heavy-Majorana relation in C0; ceiling M_Ni <= f_max w; one F with P', 'A9': 'defects',
    'A10': 'theta-bar = 0 at tree level, no QCD axion', 'A11': 'family structure of the J-real menu', 'A12': 'no Yukawa '
    'relation', 'A13': 'below m_R: SM + N_i + m_R-suppressed operators', 'B1': 'parity scale and heavy vectors',
    'B2': 'cutoff and perturbativity', 'B8': 'electroweak vacuum', 'T0': 'card T0', 'T2': 'card T2'}
ITEMS = ('A1', 'A2', 'A3', 'A4p', 'A4n', 'A5', 'A6', 'A7', 'A8', 'A9', 'A10', 'A11', 'A12', 'A13', 'B1', 'B2', 'B8',
         'T0', 'T2')
VARIANT_ITEMS = {
    'V-noP': ('A4p', 'A4n', 'A9', 'A10', 'B1', 'A13', 'T0', 'T2'),
    'V-K': ('B2', 'A4p', 'A4n'),
    'V-M1': ('A5', 'A6', 'A9', 'A2', 'A4p', 'A4n'),
    'V-M3': ('A4p', 'A4n', 'A5', 'A9', 'A8', 'T0'),
    'V-MIN': ('B2', 'A4p', 'A4n'),
    'V-mu x3': ('B1', 'A13', 'A4p', 'A4n', 'T0'),
    'V-mu /3': ('B1', 'A13', 'A4p', 'A4n', 'T0'),
    'V-GF': ('A9', 'A4p', 'A4n'),
    'V-FL': ('A7', 'A4p', 'A4n'),
}
TUPLE_KEYS = ('FORCED', 'CLASS', 'SUB', 'TYPE', 'DISC', 'label')


class Evaluator:
    """Item tuples (FORCED, CLASS with sub-flag, TYPE, DISCRIMINATING, label) per card and reading, the FRAGILE
    comparison of sec. 7 and the overall labels of sec. 8.3."""

    def __init__(self, S, X):
        self.S, self.X = S, X
        mR0, L0, w0 = X['mR0'], X['Lambda0'], X['w0']
        base = dict(parity=True, has_S=True, has_Delta=True, M_low=mR0, Lambda=L0, w=w0, carrier='M2', S2='C0',
                    B1='C0', B2='MENU-LR', A6='S5', A7_declared=False, T0='C0', walls=True, strings=X['strings_M2'])
        self.cards = {'C0': dict(base)}
        self.cards['V-noP'] = dict(base, parity=False, S2='noP', walls=False, B1='N/E', T0='N/E', T2='N/E')
        self.cards['V-K'] = dict(base, Lambda=C.MPL_RED, B2='N/E')
        self.cards['V-M1'] = dict(base, A6='only s')
        self.cards['V-M3'] = dict(base, carrier='M3', has_Delta=False, strings=False, T0='carrier M3 (c_f = 4)')
        self.cards['V-MIN'] = dict(base, B2='MIN-LR', Lambda=X['Lambda_MIN'])
        self.cards['V-mu x3'] = dict(base, M_low=3 * mR0, w=3 * w0, B1='V-mu x3', T0='V-mu x3')
        self.cards['V-mu /3'] = dict(base, M_low=mR0 / 3, w=w0 / 3, B1='V-mu /3', T0='V-mu /3')
        self.cards['V-GF'] = dict(base)
        self.cards['V-FL'] = dict(base, A7_declared=True)

    # ---- helpers
    def s2(self, card, part):
        """S2 label of `part` for `card`: dip_structure's per-variant label when recorded (it may differ from C0,
        e.g. A4n under V-M1 with I_MM on the D5-hard field space), otherwise C0's (V-noP: its own; V-M3 A4n: no Delta,
        so I_MM does not exist -> NO-CONTRAST, sec. 3.1 S2 last sentence)."""
        c = self.cards[card]
        by = self.S.get('S2_by_variant')
        if by and S2_VARIANT_KEY.get(card) in by:
            return by[S2_VARIANT_KEY[card]][part]
        if part == 'A4n' and not c['has_Delta']:
            return 'NO-CONTRAST'
        key = ('S2_noP_' if c['S2'] == 'noP' else 'S2_') + part
        return self.S[key]

    def disc(self, card, part, cls, factor):
        """Sec. 1.4 DISCRIMINATING rule for the NULL items A3, A4p, A4n."""
        c = self.cards[card]
        D7, D9 = D['D7']['tau_p_epi0_yr'], D['D9']['tau_nnbar_s']
        if cls in ('CONSTRUCTION-SPECIFIC', 'UNDECIDED'):
            ref = 'R-LR' if c['parity'] else 'R-PS'
        elif cls == 'PS-GENERIC':
            ref = 'R-SS'
        elif cls == 'LR-GENERIC':
            ref = 'R-PS'
        else:
            ref = 'R-SS'
        if part in ('A4p', 'A3'):
            thr = D7 / factor
            if ref == 'R-SS':
                t_eft = C.tau_p_years(1e-2 / c['M_low'] ** 2)
                return dict(ref=ref, DISC='NON-DISCRIMINATING', tau=None, thr=thr,
                            why='R-SS has no renormalisable coupling that mediates the process (reported: the '
                                'dimension-6 EFT lifetime at |c| = 1e-2, M = M_low would be %.3e yr)' % t_eft)
            if not c['has_S']:
                return dict(ref=ref, DISC='NON-DISCRIMINATING', tau=None, thr=thr, why='no (6,1,1) mediator')
            t1, t2 = tau_p_routes(1e-2, c['M_low'], c['Lambda'])
            t = min(t1, t2)
            return dict(ref=ref, DISC=('DISCRIMINATING' if t < thr else 'NON-DISCRIMINATING'), tau=t, thr=thr,
                        route1=t1, route2=t2, M_low=c['M_low'], Lambda=c['Lambda'],
                        why='min(route 1 %.3e, route 2 %.3e) yr vs D7/%g = %.2e yr (margin %.3g)'
                            % (t1, t2, factor, thr, thr / t))
        thr = D9 / factor
        if ref == 'R-SS' or not c['has_Delta']:
            return dict(ref=ref, DISC='NON-DISCRIMINATING', tau=None, thr=thr,
                        why='no renormalisable coupling that mediates n-nbar in the content')
        t = C.tau_nnbar_s(0.1, 0.1, c['w'], c['M_low'])
        return dict(ref=ref, DISC=('DISCRIMINATING' if t < thr else 'NON-DISCRIMINATING'), tau=t, thr=thr,
                    M_low=c['M_low'], w=c['w'], why='I_MM at lambda_MM = f = 0.1, M_6 = M_low: %.3e s vs D9/%g = '
                                                    '%.2e s' % (t, factor, thr))

    @staticmethod
    def T(FORCED, CLASS, TYPE, TESTABLE, DISC, label, SUB='', flags=(), why=''):
        return dict(FORCED=FORCED, CLASS=CLASS, SUB=SUB, TYPE=TYPE, TESTABLE=bool(TESTABLE), DISC=DISC, label=label,
                    flags=list(flags), why=why)

    def a4_forced(self, reading):
        if reading == 'G':
            return 'no'
        return {'HOLDS': 'yes', 'UNDECIDED': 'UNDECIDED', 'FAILS': 'no'}[self.S['S1']]

    def a10(self, card, reading):
        c, S = self.cards[card], self.S
        NA = self.T('no', 'NOT-A-PREDICTION', 'NULL', True, '-', 'NOT-A-PREDICTION')
        if not c['parity']:
            NA['why'] = 'no parity: theta_QCD and the Hermiticity of the Yukawas are not forced (sec. 2 D3)'
            return NA
        if reading == 'G':
            NA['why'] = 'reading G imposes no global symmetry (no PQ phase)'
            return NA
        pq = S['S1i_PQ_P']
        if S['S1'] == 'FAILS':
            NA['why'] = 'S1 FAILS: reading N imposes nothing beyond G_PS (x P) (sec. 1.2), so no PQ phase'
            return NA
        if reading == 'N':
            s3 = S['S3d_C0']
            if pq == 'PQ-OPEN' or s3 == 'FAILS':
                NA['why'] = 'S1(i) %s, S3(d) in C0 %s (sec. 2 D3, OD5)' % (pq, s3)
                return NA
            if pq == 'PQ-CLOSED' and s3 == 'HOLDS':
                return self.T('yes', 'CONSTRUCTION-SPECIFIC', 'NULL', True, 'DISCRIMINATING (LITERATURE)',
                              'NOT-EXCLUDED', SUB='FIBRE+NCG', flags=('LOOP-OPEN',),
                              why='S1(i) PQ-CLOSED and S3(d) HOLDS; B5: no nonzero d_n, no axion (D10, D11)')
            return self.T('UNDECIDED', 'UNDECIDED', 'NULL', True, '-', 'UNDECIDED',
                          why='S1(i) %s, S3(d) in C0 %s' % (pq, s3))
        s3 = S['S3d_VPQ']                           # reading PQ: U(1)_PQ imposed by declaration
        if s3 == 'FAILS':
            NA['why'] = 'S3(d) under V-PQ FAILS (O_1, O_2 are PQ-neutral)'
            return NA
        if s3 == 'UNDECIDED':
            return self.T('UNDECIDED', 'UNDECIDED', 'NULL', True, '-', 'UNDECIDED', why='S3(d) under V-PQ UNDECIDED')
        if pq == 'PQ-CLOSED':
            return self.T('yes', 'CONSTRUCTION-SPECIFIC', 'NULL', True, 'DISCRIMINATING (LITERATURE)', 'NOT-EXCLUDED',
                          SUB='FIBRE+NCG', flags=('LOOP-OPEN',), why='PQ-CLOSED and S3(d) under V-PQ HOLDS')
        return self.T('yes', 'NOT-A-PREDICTION', 'NULL', True, '-', 'NOT-A-PREDICTION',
                      why='theta-bar = 0 holds only because U(1)_PQ is imposed by declaration (S1(i) %s; rule 1)' % pq)

    def tup(self, item, card, reading, factor=10.0):
        c, S, X = self.cards[card], self.S, self.X
        T = self.T
        if item == 'A1':
            return T('yes', 'PS-GENERIC', 'STRUCTURAL', False, '-', 'RECORDED', why='minimal PS; not re-tested')
        if item == 'A2':
            b6 = X['B6']
            lab = 'EXCLUDED' if 'EXCLUDED' in (b6['b_label'], b6['c_label']) else 'NOT-EXCLUDED'
            return T('yes', 'SEESAW-GENERIC', 'POSITIVE', True, '-', lab,
                     why='B6(a) %s, B6(b) %s, B6(c) %s' % ('REACHABLE-ALL' if b6['reachable_all'] else 'FAILURE',
                                                          b6['b_label'], b6['c_label']))
        if item == 'A3':
            d = self.disc(card, 'A3', 'PS-GENERIC', factor)
            return T('yes', 'PS-GENERIC', 'NULL', True, d['DISC'], 'NOT-EXCLUDED', why='reference %s: %s; no nucleon '
                     'decay discovered (D7, D8)' % (d['ref'], d['why']))
        if item in ('A4p', 'A4n'):
            s2 = self.s2(card, item)
            F = self.a4_forced(reading)
            cls, sub = {'CONTRAST': ('CONSTRUCTION-SPECIFIC', 'NCG-SHARED'), 'NO-CONTRAST': ('PS-GENERIC', ''),
                        'UNDECIDED': ('UNDECIDED', '')}[s2]
            d = self.disc(card, item, cls, factor)
            return T(F, cls, 'NULL', True, d['DISC'], 'NOT-EXCLUDED', SUB=sub,
                     why='S1 %s (reading %s) ; S2 %s ; reference %s: %s ; no discovery (%s)'
                         % (S['S1'], reading, s2, d['ref'], d['why'], 'D7, D8' if item == 'A4p' else 'D9'))
        if item == 'A5':
            ok = str(S['S4']) in CERTIFIED
            return T('yes', 'PS-GENERIC', 'POSITIVE', False, '-', 'RECORDED / UNTESTABLE' if ok else 'NOT-CERTIFIED',
                     why='S4 %s ; carrier %s: M_Zp/M_WR = %.4f' % (S['S4'], c['carrier'],
                                                                   X['ratio_Zp_WR'][c['carrier']]))
        if item == 'A6':
            if c['A6'] == 'only s':
                return T('yes', 'PS-GENERIC', 'POSITIVE', False, '-', 'UNTESTABLE',
                         why='V-M1: only the radial mode s is physical (Segre-cone tangent 10, orbit 9: group theory)')
            s5 = S['S5']
            if s5 == 'SR-BROKEN':
                return T('no', 'N/A', 'POSITIVE', False, '-', 'RECORDED (no sum rule in C0)', why='S5 SR-BROKEN')
            cls, sub = ('PS-GENERIC', '') if s5 == 'SR-PS-GENERIC' else ('CONSTRUCTION-SPECIFIC', 'NCG-SHARED')
            return T('yes', cls, 'POSITIVE', False, '-', 'UNTESTABLE', SUB=sub, why='S5 %s' % s5)
        if item == 'A7':
            if c['A7_declared']:
                return T('yes', 'CONSTRUCTION-SPECIFIC', 'STRUCTURAL', False, '-', 'RECORDED', SUB='NCG-SHARED',
                         why='V-FL adopts the fluctuation reading; the tie follows from the fluctuation span (the form)')
            return T('no', 'CONSTRUCTION-SPECIFIC', 'STRUCTURAL', False, '-', 'RECORDED', SUB='NCG-SHARED',
                     flags=('OUTSIDE-BRIEF',), why='dropped by the brief (repo P2_qft.md l.181-182, 288)')
        if item == 'A8':
            ok = S['S7'] == 'NO-RELATION'
            fm = X['f_max_cf4'] if c['carrier'] == 'M3' else X['f_max']
            return T('yes', 'LR-GENERIC', 'STRUCTURAL', False, '-', 'RECORDED / UNTESTABLE' if ok else 'NOT-CERTIFIED',
                     flags=('OUTSIDE-BRIEF',),
                     why='S7 %s ; ceiling f_max = %.5f (carrier %s) ; S10 (OUTSIDE-BRIEF) %s'
                         % (S['S7'], fm, c['carrier'], S.get('S10')))
        if item == 'A9':
            parts = ['PS-GENERIC']
            if c['walls']:
                parts.append('LR-GENERIC')
            strings = bool(c['strings'] and c['carrier'] == 'M2')
            dfl = ['monopoles'] + (['Z2 strings'] if strings else []) + (['P domain walls'] if c['walls'] else [])
            b9 = X['B9']
            hd = strings and any(b9['violations_if_post_inflation'].values())   # audit defect 4
            return T('yes', ' / '.join(parts), 'CONSISTENCY', True, '-', 'CONSISTENT',
                     flags=('HISTORY-DEPENDENT',) if hd else (),
                     why='defects %s (S8 %s); pre-inflation PS breaking history consistent with D13 (G mu(M2) = %.3e)'
                         % (dfl, S['S8'], b9['rows']['primary']['Gmu_M2']))
        if item == 'A10':
            return self.a10(card, reading)
        if item == 'A11':
            ok = str(S['S6']) in CERTIFIED
            return T('yes', 'NOT-A-PREDICTION', 'STRUCTURAL', False, '-', 'RECORDED' if ok else 'NOT-CERTIFIED',
                     why='S6 %s' % S['S6'])
        if item == 'A12':
            return T('yes', 'NOT-A-PREDICTION', 'STRUCTURAL', False, '-', 'RECORDED',
                     why='repo NOTES/loopholes_checks_output.txt B2')
        if item in ('A13', 'B1'):
            if c['B1'] == 'N/E':
                return 'N/E'
            lab = X['B1'][c['B1']]['label']
            cls = 'LR-GENERIC' if item == 'A13' else 'NOT-A-PREDICTION'
            return T('yes', cls, 'CONSISTENCY', True, '-', lab, why='B1 [%s] most favourable U point %s'
                     % (c['B1'], X['B1'][c['B1']]['favourable']))
        if item == 'B2':
            if c['B2'] == 'N/E':
                return 'N/E'
            r = X['B2'][c['B2']]
            return T('yes', 'NOT-A-PREDICTION', 'CONSISTENCY', False, '-', r['label'],
                     why='content %s, most favourable U point %s' % (c['B2'], r['favourable']))
        if item == 'B8':
            return T('yes', 'SEESAW-GENERIC', 'CONSISTENCY', False, '-', 'RECORDED', why='metastable as the SM')
        if item == 'T0':
            if c['T0'] == 'N/E':
                return 'N/E'
            lab = X['T0']['label'] if c['T0'] == 'C0' else X['T0']['variant_labels'][c['T0']]
            return T('CONDITIONAL', 'PS-GENERIC', 'POSITIVE', True, '-', lab, why='T0 setting %s' % c['T0'])
        if item == 'T2':
            if c.get('T2') == 'N/E':
                return 'N/E'
            return T('CONDITIONAL', 'LR-GENERIC', 'POSITIVE', False, '-', 'RECORDED / UNTESTABLE')
        raise KeyError(item)

    def table(self, reading, factor=10.0):
        """C0 tuples of every item under `reading`, with FRAGILE from the C variants (same reading, same factor)."""
        items = {i: dict(self.tup(i, 'C0', reading, factor)) for i in ITEMS}
        var = {}
        for v, lst in VARIANT_ITEMS.items():
            for i in lst:
                t = self.tup(i, v, reading, factor)
                if t == 'N/E':
                    var[(v, i)] = 'N/E'
                    continue
                diff = [k for k in TUPLE_KEYS if t[k] != items[i][k]]
                var[(v, i)] = dict(tuple=t, diff=diff)
        for i in ITEMS:
            fr = [(v, var[(v, i)]['diff']) for v in VARIANT_ITEMS if (v, i) in var and var[(v, i)] != 'N/E'
                  and var[(v, i)]['diff']]
            if i == 'T0':
                # T0's FRAGILE is decided by all T0 variants of sec. 5.1 (V_L = 1, the three f_max values, eta = 1,
                # M3, V-mu x 2, the Haar union); the V-M3 and V-mu rows above are the same settings
                fr = [('T0 variant %s' % k, ['label']) for k in self.X['T0']['fragile_from']]
            items[i]['FRAGILE'] = bool(fr)
            items[i]['fragile_from'] = fr
            if fr:
                items[i]['flags'] = items[i]['flags'] + ['FRAGILE']
        return items, var


def qualifies(t, kind):
    """Sec. 8.3: PREDICTIVE (kind POSITIVE) / PREDICTIVE-NULL (kind NULL) properties; returns (bool, failures)."""
    fail = []
    if t['FORCED'] != 'yes':
        fail.append('FORCED = %s' % t['FORCED'])
    if t['CLASS'] != 'CONSTRUCTION-SPECIFIC':
        fail.append('CLASS = %s' % t['CLASS'])
    if t['TYPE'] != kind:
        fail.append('TYPE = %s' % t['TYPE'])
    if not t['TESTABLE']:
        fail.append('not TESTABLE-NOW')
    if kind == 'NULL' and t['DISC'] != 'DISCRIMINATING' and not str(t['DISC']).startswith('DISCRIMINATING'):
        fail.append(str(t['DISC']) if t['DISC'] != '-' else 'DISCRIMINATING not established')
    if t['label'] != 'NOT-EXCLUDED':
        fail.append('label %s' % t['label'])
    if 'LOOP-OPEN' in t['flags']:
        fail.append('LOOP-OPEN')
    if t.get('FRAGILE'):
        fail.append('FRAGILE (%s)' % '; '.join('%s: %s' % (v, d) for v, d in t['fragile_from']))
    return (not fail), fail


def overall_label(items, reading, S, broken):
    """Sec. 8.3, applied in order: BROKEN, INCONSISTENT, EXCLUDED, INCONCLUSIVE, PREDICTIVE, PREDICTIVE-NULL,
    ACCOMMODATING."""
    if broken:
        return dict(label='BROKEN', qualifying=[], sub='', reasons=broken)
    inc = [i for i in ('B1', 'B2', 'A13') if items[i]['FORCED'] == 'yes' and items[i]['label'] == 'INCONSISTENT']
    if inc:
        return dict(label='INCONSISTENT', qualifying=inc, sub='', reasons=['%s INCONSISTENT' % i for i in inc])
    exc = [i for i, t in items.items() if t['FORCED'] == 'yes' and t['label'] == 'EXCLUDED']
    if exc:
        return dict(label='EXCLUDED', qualifying=exc, sub='', reasons=['%s EXCLUDED' % i for i in exc])
    pos = [i for i, t in items.items() if qualifies(t, 'POSITIVE')[0]]
    nul = [i for i, t in items.items() if qualifies(t, 'NULL')[0]]
    und = (S['S1'] == 'UNDECIDED' or S['S2_A4p'] == 'UNDECIDED' or S['S2_A4n'] == 'UNDECIDED')
    if reading in ('N', 'PQ') and und and not pos and not nul:
        return dict(label='INCONCLUSIVE', qualifying=[], sub='',
                    reasons=['S1 %s, S2 A4p %s, S2 A4n %s' % (S['S1'], S['S2_A4p'], S['S2_A4n'])])
    if pos:
        return dict(label='PREDICTIVE', qualifying=pos, sub=', '.join(sorted({items[i]['SUB'] for i in pos} - {''})),
                    reasons=[])
    if nul:
        return dict(label='PREDICTIVE-NULL', qualifying=nul,
                    sub=', '.join(sorted({items[i]['SUB'] for i in nul} - {''})), reasons=[])
    reasons = []
    for i in ('A4p', 'A4n', 'A10'):
        ok, f = qualifies(items[i], 'NULL')
        reasons.append('%s: %s' % (i, '; '.join(f)))
    return dict(label='ACCOMMODATING', qualifying=[], sub='', reasons=reasons)


def print_items(items, reading):
    say('  %-4s %-11s %-34s %-11s %-5s %-30s %-28s %s' % ('item', 'FORCED', 'CLASS (sub-flag)', 'TYPE', 'TEST',
                                                           'DISCRIMINATING', 'label', 'flags'))
    for i in ITEMS:
        t = items[i]
        cls = t['CLASS'] + (' (%s)' % t['SUB'] if t['SUB'] else '')
        say('  %-4s %-11s %-34s %-11s %-5s %-30s %-28s %s' % (i, t['FORCED'], cls, t['TYPE'],
                                                               'yes' if t['TESTABLE'] else 'no', t['DISC'], t['label'],
                                                               ', '.join(t['flags']) if t['flags'] else '-'))
        say('       [%s] %s' % (ITEM_TEXT[i], t['why']))
        if t.get('fragile_from'):
            say('       FRAGILE from %s' % t['fragile_from'])


def verdict_line(res, T0s, T2):
    N, G, P = res['N'], res['G'], res['PQ']

    def bracket(r, name):
        if name == 'N':
            q = ', '.join(r['qualifying']) if r['qualifying'] else 'none'
            return '[reading N; %s%s]' % (q, ('; ' + r['sub']) if r['sub'] else '')
        return '[reading %s]' % name
    line = 'DIP: %s %s / %s %s / %s %s' % (N['label'], bracket(N, 'N'), G['label'], bracket(G, 'G'), P['label'],
                                            bracket(P, 'PQ'))
    if len({N['label'], G['label'], P['label']}) > 1:
        line += '; READING-DEPENDENT'
    line += '; T0: %s [%s]' % (T0s['label'], ', '.join(T0s['flags']) if T0s['flags'] else '-')
    b = T2['central_bands']
    line += ('; T2: RECORDED [NO M_N1/M_N3 in [%.3f, %.3f], M_N2/M_N3 in [%.3f, %.3f]; IO M_N3/M_N2 in [%.3f, %.3f], '
             'M_N1/M_N2 in [%.4f, %.4f]]' % (b['NO']['M_N1/M_N3'] + b['NO']['M_N2/M_N3'] + b['IO']['M_N3/M_N2']
                                              + b['IO']['M_N1/M_N2']))
    line += ('; ledger: DIP makes no M_t prediction; completions scored on M_t so far: A, C1, J.4, LR.3, finite-Higgs '
             'hybrid, Q n=1, M, T4, LD-R, LD-P (one PASS-SHARP: Test M, not robust)')
    acc = [(nm, r) for nm, r in (('N', N), ('G', G), ('PQ', P)) if r['label'] == 'ACCOMMODATING']
    if acc:
        line += '; ACCOMMODATING because: ' + ' | '.join('[reading %s] %s' % (nm, ' / '.join(r['reasons']))
                                                         for nm, r in acc)
    return line


def b5_report(items_N, items_PQ, S):
    hdr('B5 -- strong CP')
    t = items_N['A10']
    if t['FORCED'] == 'yes':
        say('  A10 FORCED (S1(i) %s, S3(d) C0 %s): theta-bar_tree = 0, d_n at the CKM level (~1e-32 e cm, from memory), no '
            'QCD axion -> NOT-EXCLUDED (D10, D11) ; DISCRIMINATING recorded as LITERATURE (D3) ; flag LOOP-OPEN'
            % (S['S1i_PQ_P'], S['S3d_C0']))
    else:
        say('  A10 %s (S1(i) (P) %s, S3(d) in C0 %s): B5 = NOT-A-PREDICTION (theta-bar declared) ; reported: S3(d) '
            'under V-PQ = %s -> reading-PQ A10: FORCED %s, CLASS %s, label %s'
            % ('UNDECIDED' if t['FORCED'] == 'UNDECIDED' else 'NOT FORCED', S['S1i_PQ_P'], S['S3d_C0'], S['S3d_VPQ'],
               items_PQ['A10']['FORCED'], items_PQ['A10']['CLASS'], items_PQ['A10']['label']))
    say('  S1(i) (noP) PQ record (V-noP): %s ; S3(c) %s' % (S['S1i_PQ_noP'], S['S3c']))
    xs = S.get('A10 FORCED in C0 (OD5)')
    if xs is not None:
        same = (str(xs) == t['FORCED'])
        say('  cross-check: dip_structure records A10 FORCED in C0 = %r ; dip_run: %r -> %s'
            % (xs, t['FORCED'], 'agree' if same else 'WARNING: DISAGREE (rule-10 bug check)'))
    return dict(A10_N=t, A10_PQ=items_PQ['A10'], structure_A10=xs)


def kill_list(X, T0s, T):
    hdr('Kill list (sec. 8.4; re-scorable on new data)')
    pNO, pIO = T['primary']['NO'], T['primary']['IO']
    say('  KL1 proof of Dirac neutrinos (e.g. IO established and m_bb below the IO floor %.2f meV at the most '
        'favourable NME) -> A2 (SEESAW-GENERIC)' % (X['B6']['b']['IO']['central']['lo'] * 1e3))
    say('  KL2 any nucleon-decay (A4p) or n-nbar (A4n) discovery -> A4 (C0, reading N; class as in the items table); '
        'future reach (never scored) Hyper-K %.0e yr, DUNE %.0e yr, ESS NNBAR %.0e-%.0e s' %
        ((C.FUTURE_REACH['HyperK_epi0_yr'], C.FUTURE_REACH['DUNE_nuK_yr']) + tuple(C.FUTURE_REACH['ESS_nnbar_s'])))
    say('  KL3 a QCD axion or d_n above the CKM level -> A10 only if FORCED')
    say('  KL4 any W_R, Z\' or X below ~1e13 GeV without light menu scalars shifting m_R -> B1/A13 (LR-GENERIC)')
    say('  KL5 a stable-string background at G mu ~ 1e-10 with no monopole problem -> A9 (G mu(M2) = %.3e)'
        % X['B9']['rows']['primary']['Gmu_M2'])
    say('  KL6 an admissible lightest-mass bound below m_1,min(T0) = %s eV (NO; m_3,min %s eV IO) or a NO 0nubb signal '
        'above max m_bb(T0) = %s eV (A with m_1 < 0.023 eV) -> T0 only' %
        (e(mval(pNO['mmin']), 4), e(mval(pIO['mmin']), 4), e(pNO['accepted_set']['mbb_range_D2p'][1], 4)))
    say('  KL7 an admissible cosmological bound excluding the NO floor (m_1 = 0, Sigma = %.4f eV) -> every '
        'three-neutrino model' % X['B6']['c']['NO']['Sigma_min']['D1 central'])


# ======================================================================================================================
def main(argv=None):
    ctx = C.startup('run', __file__, argv)
    S, srec = load_structure(ctx.run)
    R = ctx.record
    R['structure_labels'] = S
    t_all = time.time()
    timing = {}

    t0 = time.time()
    hdr('SM points over U (sec. 1.6): primary, SM loops 1 and 3, alpha_s +- 1 sigma, M_t +- 1 sigma, V7')
    pts = sm_points()
    B1 = b1_all(pts)
    B2, ps_menu, ps_m3 = b2_all(pts)
    B3 = b3_all(pts, ps_menu, ps_m3)
    B8 = b8_all(pts)
    B9 = b9_all(pts, B1, S)
    p = pts['primary']
    w0 = B3['primary']['w']
    Lam0 = B2['MENU-LR']['rows']['primary']['Lambda']
    B4 = b4_record(p['mR'], Lam0, w0)
    B6 = b6_all(pts, B3)
    T2 = t2_all(pts, B3)
    timing['B1-B6, B8-B10'] = time.time() - t0
    R.update(U_points={k: C.point_summary({kk: vv for kk, vv in v.items() if kk != 'lambda_profile'})
                       for k, v in pts.items()},
             B1=B1, B2=B2, B3=B3, B4=B4, B6=B6, B8=B8, B9=B9, T2=T2)

    t0 = time.time()
    T = t0_all(ctx, pts, B3)
    timing['T0'] = time.time() - t0
    T0s = t0_summary(T)
    R['T0'] = T
    R['T0_summary'] = T0s

    hdr('Items (sec. 3, 8.1), variants (sec. 7) and overall labels (sec. 8.3)')
    choice('FRAGILE is computed per reading: every model-choice variant of sec. 7 re-evaluates the items of its table '
           'row plus A4p and A4n under the same reading; T0\'s FRAGILE comes from the T0 variants (which include V-mu '
           'and the M3 carrier); reading variants never raise FRAGILE')
    choice('DISCRIMINATING reference models: CONSTRUCTION-SPECIFIC (or UNDECIDED) -> R-LR with parity, R-PS without; '
           'PS-GENERIC -> R-SS, which has no renormalisable coupling mediating a Delta B process (NON-DISCRIMINATING); '
           'V-noP uses the C0 m_R and Lambda; V-MIN the MIN-LR Lambda; V-K Lambda = Mbar_Pl; V-mu M_low and w x3, /3')
    choice('A9 CLASS follows the defect content: monopoles and Z2 strings PS-GENERIC, P domain walls LR-GENERIC '
           '(V-noP: no walls -> PS-GENERIC); A6 under V-M1 ("only s") is PS-GENERIC (Segre-cone count); A7 under V-FL '
           'is FORCED (the tie follows from the fluctuation span, the form) and keeps its class')
    X = dict(mR0=p['mR'], Lambda0=Lam0, w0=w0, Lambda_MIN=B2['MIN-LR']['rows']['primary']['Lambda'],
             strings_M2=B9['strings_M2'], B1={k: B1[k] for k in ('C0', 'V-mu x3', 'V-mu /3')},
             B2={k: B2[k] for k in ('MENU-LR', 'MIN-LR')}, B6=B6, T0=T0s, B9=B9,
             ratio_Zp_WR={'M2': B1['C0']['rows']['primary']['M2']['ratio_Zp_WR'],
                          'M3': B1['C0']['rows']['primary']['M3']['ratio_Zp_WR']},
             f_max=B3['primary']['f_max'], f_max_cf4=B3['primary']['f_max_cf4'])
    ev = Evaluator(S, X)
    broken = [] if B6['reachable_all'] else ['B6(a) reachability failure (a bug, sec. 4 B6(a))']
    res, tables = {}, {}
    for reading in ('N', 'G', 'PQ'):
        items, var = ev.table(reading)
        tables[reading] = dict(items=items, variants={'%s|%s' % k: v for k, v in var.items()})
        say('-- reading %s' % reading)
        print_items(items, reading)
        if reading == 'N':
            say('  variant tuples (reading N):')
            for (v, i), t in var.items():
                if t == 'N/E':
                    say('    %-8s %-4s N/E' % (v, i))
                else:
                    say('    %-8s %-4s %s | differs from C0 in %s' % (v, i, {k: t['tuple'][k] for k in TUPLE_KEYS},
                                                                    t['diff'] if t['diff'] else 'nothing'))
        res[reading] = overall_label(items, reading, S, broken)
        say('  overall label [reading %s]: %s ; qualifying %s ; sub-flag %s ; reasons %s'
            % (reading, res[reading]['label'], res[reading]['qualifying'], res[reading]['sub'] or '-',
               res[reading]['reasons'] or '-'))
    say('-- B4 DISCRIMINATING per card (sec. 1.4 rule, factor 10; reading N classes; RV-100 below)')
    b4c = {}
    for card in ev.cards:
        for part in ('A4p', 'A4n'):
            t = ev.tup(part, card, 'N')
            d = ev.disc(card, part, t['CLASS'], 10.0)
            b4c['%s|%s' % (card, part)] = dict(DISC=d['DISC'], ref=d['ref'], tau=d['tau'], thr=d['thr'], why=d['why'])
            say('  %-8s %-4s class %-22s reference %-4s -> %-18s %s' % (card, part, t['CLASS'], d['ref'], d['DISC'],
                                                                       d['why']))
    R['B4']['per_card'] = b4c
    R['items'] = tables
    R['overall'] = res
    B5 = b5_report(tables['N']['items'], tables['PQ']['items'], S)
    R['B5'] = B5

    hdr('Rule variant RV-100 (factor 100 in the DISCRIMINATING rule; reported, never decisive)')
    items100, var100 = ev.table('N', factor=100.0)
    for i in ('A4p', 'A4n'):
        say('  RV-100 %s: C0 DISC %s ; FRAGILE %s %s' % (i, items100[i]['DISC'], items100[i]['FRAGILE'],
                                                         items100[i]['fragile_from']))
    for i in ('A4p', 'A4n'):
        for v in VARIANT_ITEMS:
            t = var100.get((v, i))
            if t and t != 'N/E':
                say('  RV-100 %s under %-8s: %s (%s)' % (i, v, t['tuple']['DISC'], t['tuple']['why']))
    rv = {rd: overall_label(ev.table(rd, factor=100.0)[0], rd, S, broken) for rd in ('N', 'G', 'PQ')}
    say('  overall labels under RV-100 (reported only): %s [reading N] / %s [reading G] / %s [reading PQ] ; reading-N '
        'qualifying %s ; reading-N reasons %s' % (rv['N']['label'], rv['G']['label'], rv['PQ']['label'],
                                                 rv['N']['qualifying'], rv['N']['reasons'] or '-'))
    R['RV100'] = dict(items={i: items100[i] for i in ('A4p', 'A4n')},
                      variants={'%s|%s' % k: v for k, v in var100.items() if k[1] in ('A4p', 'A4n')},
                      overall_N=rv['N'], overall=rv)

    kill_list(X, T0s, T)
    hdr('Verdict (sec. 8.3)')
    line = verdict_line(res, T0s, T2)
    say(line)
    say('(RV-100, reported only, never decisive: %s [reading N] / %s [reading G] / %s [reading PQ])'
        % (rv['N']['label'], rv['G']['label'], rv['PQ']['label']))
    R['verdict_line'] = line
    R['implementation_choices'] = CHOICES
    timing['total'] = time.time() - t_all
    R['timing_s'] = timing
    say('timing: %s' % {k: '%.0f s' % v for k, v in timing.items()})
    ctx.save()
    return line


if __name__ == '__main__':
    main()
