"""bau_delta_controls.py -- controls C0-C3 of Test BAU-D (frozen protocol SR/RESULTS_2026-09-30_testBAU-D_delta_floor.md,
sec. 3).  Run first: python bau_delta_controls.py --run N."""
import math
import itertools
import multiprocessing

import bau_delta_common as D
from bau_delta_common import B, S, np, say, hdr

PROBE_CELLS = [(0, 0), (2, 4), (7, 6)]
TOL_X = 1e-12                # m_1, delta (deg), s23^2
TOL_R = 1e-9                 # R values, c_eff(Lambda)
EXPECTED_SEEDS = {('H1', 2, 5), ('H1', 2, 6), ('H1', 7, 1), ('H2', 2, 4), ('H2', 2, 5), ('H2', 2, 6), ('H2', 4, 3),
                  ('H2', 4, 5), ('H2', 5, 2), ('H2', 5, 3), ('H2', 5, 6)}


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


# ==================================================================================================================
# C1 plumbing
# ==================================================================================================================


def _cell_probe(args):
    """Inside a worker: the cell overrides reach Card.point (m_1, delta, s23^2) and the scan's decade bookkeeping; every
    override is in place during the job; the same worker is restored afterwards."""
    j, k, h, stage = args
    before = D.is_restored()
    D.set_cell(j, k, stage)
    try:
        card = D.make_card(h)
        iu = {c: i for i, c in enumerate(card.coords)}
        u = np.full((3, card.dim), 0.5)
        for c in ('log_m1', 'delta', 's23'):
            u[:, iu[c]] = [0.0, 0.5, 1.0]
        p = card.point(u, card.classes[0])
        during = dict(fast=B.fast_eval is S.wrapped_fast_eval, exact=B.exact_eval is S.wrapped_exact_eval,
                      rule=S._MODE['rule'] == 'pf', top=B._diverse_top is S._top_nocap,
                      osc=(tuple(B.OSC_NO_3S['delta_deg']) == D.DELTA_BINS[j]
                           and tuple(B.OSC_NO_3S['s23']) == D.S23_RANGE),
                      scan=B.S_SCAN == D.S_SCAN_D[stage], mlmin=B.ML_MIN == D.M1_BINS[k][0],
                      mlmax=B.ML_MAX['NO'] == D.M1_BINS[k][1])
        out = dict(ml=[float(x) for x in p['ml']], delta_deg=[math.degrees(float(x)) for x in p['delta']],
                   s23=[float(x) for x in p['s23']], lm=(math.log10(B.ML_MIN), math.log10(B.ML_MAX[card.order])),
                   n_classes=len(card.classes), coords=list(card.coords), during=during,
                   iu=(iu['log_m1'], iu['delta']))
    finally:
        D.restore()
    out.update(before=before, after=D.is_restored())
    return out


def c1(pool):
    tasks = [(j, k, h, stage) for (j, k) in PROBE_CELLS for h in D.HISTS for stage in (1, 2)]
    probes = pool.map(_cell_probe, tasks, chunksize=1)
    ok = True
    for (j, k, h, stage), pr in zip(tasks, probes):
        lo, hi = D.M1_BINS[k]
        d0, d1 = D.DELTA_BINS[j]
        dm = max(rel(a, b) for a, b in zip(pr['ml'], [lo, math.sqrt(lo * hi), hi]))
        dd = max(rel(a, b) for a, b in zip(pr['delta_deg'], [d0, 0.5 * (d0 + d1), d1]))
        ds = max(rel(pr['s23'][0], D.S23_RANGE[0]), rel(pr['s23'][2], D.S23_RANGE[1]))
        lm_ok = abs(pr['lm'][0] - math.log10(lo)) < 1e-12 and abs(pr['lm'][1] - math.log10(hi)) < 1e-12
        good = (dm < 1e-12 and dd < 1e-12 and ds < 1e-12 and lm_ok and pr['n_classes'] == 16
                and all(pr['during'].values()) and pr['before'] and pr['after'] and pr['iu'] == (D.I_LM, D.I_DELTA))
        ok &= good
        say('C1 cell (%d, %d) %s stage %d: m_1 dev %.1e, delta dev %.1e, s23^2 dev %.1e, decade bookkeeping %s, classes '
            '%d, overrides in place %s, restored before/after %s/%s -> %s'
            % (j, k, h, stage, dm, dd, ds, lm_ok, pr['n_classes'], all(pr['during'].values()), pr['before'],
               pr['after'], 'ok' if good else 'FAIL'))
    seeds = D.all_scan_seeds()
    distinct = len(set(seeds)) == len(seeds) == 7168
    disjoint = not (set(seeds) & D.other_scan_seeds())
    sizes = all(D.sizes_for(k, s)[0] == 15 + (k == 0) + (s == 2) for k in range(D.NK) for s in (1, 2))
    ok &= distinct and disjoint and sizes
    say('C1 scan seeds of both stages %d, distinct %s, disjoint from Test BAU, Test BAU-E and Test BAU-S %s ; sizes %s '
        '-> %s' % (len(seeds), distinct, disjoint, sizes, 'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), probes=probes, seeds_distinct=bool(distinct), seeds_disjoint=bool(disjoint))


# ==================================================================================================================
# C2 seeds and decisive known points
# ==================================================================================================================


def _eval(task):
    h, j, k, pt = task
    D.restore()
    D.set_cell(j, k, 1)
    try:
        card = D.make_card(h)
        e = D.eval_point(card, pt['u'], pt['cls'], pt['tag'])
    finally:
        D.restore()
    pf = e.get('pf') or {}
    return dict(ml=e.get('ml'), delta_deg=math.degrees(e['delta']) if e.get('delta') is not None else None,
                s23=e.get('s23'), accepted=bool(e.get('accepted')), R_lo=e.get('R_lo'), R_hi=e.get('R_hi'),
                R_core_lo=e.get('R_core_lo'), R_c=e.get('R_c'), strict=D.is_strict(e), verdict=pf.get('verdict'),
                c_eff_Lambda=pf.get('c_eff_Lambda'), error=e.get('eval_error'),
                cell=D.cell_of(e['ml'], math.degrees(e['delta'])) if e.get('ml') is not None else None)


def c2(pool):
    pts = D.recorded_points()
    seeds = D.load_seeds(pts)
    known = D.decisive_known(pts)
    other = {'H1': 'H2', 'H2': 'H1'}
    tasks = []
    for (h, j, k), s in sorted(seeds.items()):
        tasks += [('seed', h, j, k, s, h), ('seed', h, j, k, s, other[h])]
    for (h, j, k), q in sorted(known.items()):
        tasks += [('known', h, j, k, q, h), ('known', h, j, k, q, other[h])]
    res = pool.map(_eval, [(ev_h, j, k, q) for kind, h, j, k, q, ev_h in tasks], chunksize=1)
    ok = set(seeds) == EXPECTED_SEEDS
    worst = dict(x=0.0, R=0.0)
    n_other_strict = n_other_known = 0
    for (kind, h, j, k, q, ev_h), f in zip(tasks, res):
        r = q['rec']
        if f['error']:
            good, txt = False, 'ERROR %s' % f['error']
        elif ev_h != h:
            good, txt = f['accepted'], 'other history %s: accepted %s, strict %s' % (ev_h, f['accepted'], f['strict'])
            n_other_strict += int(kind == 'seed' and f['strict'])
            n_other_known += int(kind == 'known' and f['strict'])
        elif kind == 'seed':
            dx = max(rel(f['ml'], r['ml']), rel(f['delta_deg'], r['delta_deg']), rel(f['s23'], r['s23']))
            dR = max(rel(f[x], r[x]) for x in ('R_lo', 'R_hi', 'R_core_lo', 'R_c')) if f['accepted'] else math.inf
            dc = rel(f['c_eff_Lambda'], r['c_eff_Lambda']) if f['c_eff_Lambda'] is not None else math.inf
            good = (dx < TOL_X and dR < TOL_R and dc < TOL_R and f['strict'] and f['verdict'] == r['verdict']
                    and tuple(f['cell']) == (j, k))
            worst['x'], worst['R'] = max(worst['x'], dx), max(worst['R'], dR, dc)
            txt = 'point dev %.1e ; R dev %.1e ; c_eff dev %.1e ; strict %s ; P_F %s ; cell %s' % (
                dx, dR, dc, f['strict'], f['verdict'], tuple(f['cell']))
        else:
            dR = rel(f['R_hi'], r['R_hi']) if f['accepted'] else math.inf
            good = f['accepted'] and dR < TOL_R and tuple(f['cell']) == (j, k)
            worst['R'] = max(worst['R'], dR)
            txt = 'accepted %s ; R_hi dev %.1e ; cell %s' % (f['accepted'], dR, tuple(f['cell']))
        ok &= good
        say('C2 %-5s %s D%d M%d (%s) in %s: %s -> %s' % (kind, h, j, k, q['source'], ev_h, txt, 'ok' if good else 'FAIL'))
    say('C2: %d seeds (cells as listed in sec. 1.3: %s), %d decisive known points, each in both histories ; worst point '
        'dev %.1e, R dev %.1e ; strict in the other history (recorded): seeds %d, decisive known points %d -> %s'
        % (len(seeds), set(seeds) == EXPECTED_SEEDS, len(known), worst['x'], worst['R'], n_other_strict, n_other_known,
           'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), n_seeds=len(seeds), n_known=len(known), worst=worst, n_other_strict=n_other_strict,
                n_other_known=n_other_known)


# ==================================================================================================================
# C3 the certification and floor logic: golden values and an independent re-implementation
# ==================================================================================================================


def rec(R_lo=0.0, R_hi=0.0, ml=3e-3, strict=False, passing=None, stage=1, tag='cand-pass', acc=True, origin=None,
        u=None, delta=3.7):
    """A fake exact record for the logic tests: strict -> passes and strict; passing (default = strict) -> passes."""
    passing = strict if passing is None else passing
    return dict(accepted=acc, R_lo=(max(R_lo, 1.0) if passing else R_lo), R_hi=R_hi, R_core_lo=(1.0 if passing else 0.0),
                DL2=False, hierarchical=bool(strict), hierarchical_alt=bool(strict), Delta=1.0, ml=ml, stage=stage,
                tag=tag, sgn=1, avt=5e-11, M=[1e9, 1e11, 1e13], dominant=0, Sigma=0.06, mbb=0.001, delta=delta, s23=0.5,
                cls=10, u=(u if u is not None else [0.5] * 8), R_seq_lo=R_lo, R_core_seq_lo=1.0, R_seq_hi=R_hi,
                R_core_hi=R_hi, R_core_seq_hi=R_hi, origin=origin)


def evi(s1, s2, points=(), known=(), nonempty=None):
    pts = list(points)
    ne = any(e.get('accepted') for e in pts) if nonempty is None else nonempty
    return dict(s1=s1, s2=s2, points=pts, search_points=[e for e in pts if e.get('stage') in (1, 2)],
                known_same=list(known), nonempty=ne)


def status_cases():
    lo5 = D.M1_BINS[5][0]
    return [
        ('strict search pass', evi('PASS', None, [rec(2.0, 5.0, 3.2e-3, True)]), 3, 'PASS', False, False),
        ('FAIL confirmed', evi('FAIL', 'FAIL', [rec(-0.1, 0.05), rec(-0.1, 0.02, stage=2)]), 3, 'FAIL', True, False),
        ('EMPTY confirmed', evi('EMPTY', 'EMPTY', [], nonempty=False), 0, 'EMPTY', True, False),
        ('EMPTY, accepted elsewhere', evi('EMPTY', 'EMPTY', [], nonempty=True), 0, 'NOT-CERTIFIED', False, True),
        ('FAIL, stage 2 not run', evi('FAIL', None, [rec(-0.1, 0.05)]), 2, 'NOT-CERTIFIED', False, False),
        ('FAIL, known reaches R_thr/3', evi('FAIL', 'FAIL', [rec(-0.1, 0.05)], known=[0.5]), 2, 'NOT-CERTIFIED', False,
         True),
        ('FAIL, known diagnostic', evi('FAIL', 'FAIL', [rec(-0.1, 0.01)], known=[0.2]), 2, 'NOT-CERTIFIED', False, True),
        ('FAIL, known within 1.5x', evi('FAIL', 'FAIL', [rec(-0.1, 0.2), rec(-0.1, 0.2, stage=2)], known=[0.25]), 2,
         'FAIL', True, False),
        ('FAIL, stages agree', evi('FAIL', 'FAIL', [rec(-0.1, 0.2), rec(-0.1, 0.25, stage=2)]), 2, 'FAIL', True, False),
        ('FAIL, stages disagree', evi('FAIL', 'FAIL', [rec(-0.1, 0.01), rec(-0.1, 0.30, stage=2)]), 2, 'NOT-CERTIFIED',
         False, False),
        ('EMPTY, strict seed', evi('EMPTY', 'EMPTY', [rec(3.0, 6.0, 1.5e-3, True, stage=None, tag='seed H1')]), 1,
         'PASS', False, True),
        ('ulp pass clamped', evi('PASS', None, [rec(2.0, 5.0, lo5 * (1 - 1e-16), True)]), 5, 'PASS', False, False),
        ('passing, not strict', evi('FINE-TUNED-ONLY', None, [rec(2.0, 5.0, 3.1e-3, False, True)]), 3,
         'FINE-TUNED-ONLY', False, False),
        ('FAIL, stage 2 reaches', evi('FAIL', 'THEORY-LIMITED', [rec(-0.1, 0.05), rec(0.1, 0.6, stage=2)]), 2,
         'NOT-CERTIFIED', False, True),
        ('boundary point reaches', evi('FAIL', 'FAIL', [rec(-0.1, 0.05), rec(0.2, 0.4, stage=None, tag='boundary')]), 4,
         'NOT-CERTIFIED', False, True),
        ('both EMPTY, recorded point low', evi('EMPTY', 'EMPTY', [rec(-0.1, 0.05, stage=None, tag='seed H2')]), 2,
         'NOT-CERTIFIED', False, True),
        ('EMPTY in non-empty, then FAIL', evi('EMPTY', 'FAIL', [rec(-0.1, 0.05, stage=2)], nonempty=True), 2,
         'NOT-CERTIFIED', False, True),
        ('FAIL, then EMPTY', evi('FAIL', 'EMPTY', [rec(-0.1, 0.05)]), 2, 'NOT-CERTIFIED', False, False),
        ('diagnostic from a non-search point', evi('FAIL', 'FAIL', [rec(-0.1, 0.01),
                                                                    rec(-0.1, 0.2, stage=None, tag='known H2')]), 2,
         'NOT-CERTIFIED', False, True),
    ]


def S_(excluded, p=None, pr='same'):
    """A cell status for grid tests."""
    return dict(excluded=excluded, p=p, p_robust=(p if pr == 'same' else pr), label='x')


def col_of(spec, ps=None, prs=None):
    """spec: seven letters, X = excluded, P = strict pass (p from ps), o = neither."""
    ps, prs = ps or {}, prs or {}
    return [S_(a == 'X', ps.get(i), prs.get(i, 'same')) for i, a in enumerate(spec)]


def grid_cases():
    lo = [b[0] for b in D.M1_BINS]
    m5 = D.M1_BINS[5][0]
    return [
        ('FLAT k = 3', [col_of('XXXPPPP', {3: 3.5e-3}) for _ in range(8)], 'DELTA-FLAT', 'CCCCCCCC'),
        ('NO-FLOOR', [col_of('PPPPPPP', {0: 5e-4}) for _ in range(8)], 'NO-FLOOR', 'CCCCCCCC'),
        ('DEPENDENT', [col_of('XXXXXPP', {5: 4.6e-3})] + [col_of('oPPPPPP', {1: 1.5e-3}) for _ in range(7)],
         'DELTA-DEPENDENT', 'TCCCCCCC'),
        ('UNDECIDED', [col_of('XoPPPPP', {2: 2.5e-3}) for _ in range(8)], 'UNDECIDED', 'CCCCCCCC'),
        ('ulp boundary FLAT', [col_of('XXXXXPP', {5: m5}) for _ in range(8)], 'DELTA-FLAT', 'TTTTTTTT'),
        ('tie c = p', [col_of('XXXPPPP', {3: lo[3]})] + [col_of('XXPPPPP', {2: lo[3]}) for _ in range(7)], 'UNDECIDED',
         'CCCCCCCC'),
        ('all excluded column', [col_of('XXXXXXX')] + [col_of('XPPPPPP', {1: 1.2e-3}) for _ in range(7)],
         'DELTA-DEPENDENT', 'TCCCCCCC'),
        ('DESI U', [col_of('XXoXXPP', {5: 4.5e-3}) for _ in range(8)], 'UNDECIDED', 'UUUUUUUU'),
    ]


def _ref_label(grid):
    """Independent re-implementation of sec. 2 on statuses (excluded, p)."""
    edges, lows = [], []
    for col in grid:
        n = len(list(itertools.takewhile(lambda x: x['excluded'], col)))
        edges.append(D.M1_BINS[n][0] if n < D.NK else D.M1_BINS[-1][1])
        lows.append(min([x['p'] for x in col if x['p'] is not None], default=float('inf')))
    if all(col[0]['p'] is not None for col in grid):
        lab = 'NO-FLOOR'
    elif any(a > b for a in edges for b in lows):
        lab = 'DELTA-DEPENDENT'
    elif any(all(all(col[i]['excluded'] for i in range(kk)) and col[kk]['p'] is not None for col in grid)
             for kk in range(1, D.NK)):
        lab = 'DELTA-FLAT'
    else:
        lab = 'UNDECIDED'
    codes = ''.join('C' if any(col[i]['p'] is not None for i in range(D.N_BELOW)) else
                    ('T' if all(col[i]['excluded'] for i in range(D.N_BELOW)) else 'U') for col in grid)
    return lab, edges, lows, codes


def c3():
    ok = True
    for name, ev, k, lab, exc, contr in status_cases():
        s = D.cell_status(ev, k)
        good = s['label'] == lab and s['excluded'] == exc and D.contradicted(ev) == contr
        if name == 'ulp pass clamped':
            good &= s['p'] == D.M1_BINS[5][0]
        ok &= good
        say('C3 status %-28s -> %-15s excluded %-5s contradicted %-5s (expected %s, %s, %s) -> %s'
            % (name, s['label'], s['excluded'], D.contradicted(ev), lab, exc, contr, 'ok' if good else 'FAIL'))
    for name, grid, lab, codes in grid_cases():
        got, cols = D.floor_label(grid)
        gc = ''.join(D.desi_code(c) for c in grid)
        rl, re_, rp, rc = _ref_label(grid)
        good = (got == lab == rl and gc == codes == rc and [c for c, _, _ in cols] == re_ and
                [p for _, p, _ in cols] == rp)
        ok &= good
        say('C3 grid %-22s -> %-15s DESI %s (golden %s %s ; reference %s %s) -> %s'
            % (name, got, gc, lab, codes, rl, rc, 'ok' if good else 'FAIL'))
    # witnesses, tiers and ROBUST
    dep_major = [col_of('XXXXXPP', {5: 4.6e-3})] + [col_of('oPPPPPP', {1: 1.5e-3}) for _ in range(7)]
    dep_minor = [col_of('XXXXXPP', {5: 4.6e-3})] + [col_of('oPPPPPP', {1: 1.5e-3}, {1: None}) for _ in range(7)]
    dep_other = [col_of('oPPPPPP', {1: 1.5e-3}) for _ in range(7)] + [col_of('XXXXXPP', {5: 4.6e-3})]
    a1 = D.aggregate({'H1': dep_major, 'H2': dep_major})
    a2 = D.aggregate({'H1': dep_major, 'H2': dep_minor})
    a3 = D.aggregate({'H1': dep_major, 'H2': dep_other})
    a4 = D.aggregate({'H1': [col_of('XoPPPPP', {2: 2.5e-3}) for _ in range(8)],
                      'H2': [col_of('XoPPPPP', {2: 2.5e-3}) for _ in range(8)]})
    gap = D.sigma_of(4.249e-3) - D.sigma_of(1.5e-3)
    checks = [('MAJOR tier and gap', a1['per']['H1']['tier'] == 'MAJOR' and abs(a1['per']['H1']['wit']['gap'] - gap)
               < 1e-15 and a1['per']['H1']['wit']['j_hi'] == 0),
              ('ROBUST with common witnesses', a1['robust'] is True and a1['t_both'] == [0]),
              ('MINOR tier without a robust low pass', a2['per']['H2']['tier'] == 'MINOR' and a2['robust'] is False),
              ('not ROBUST with opposite witnesses', a3['robust'] is False),
              ('not ROBUST when UNDECIDED', a4['robust'] is False)]
    for name, good in checks:
        ok &= bool(good)
        say('C3 aggregate %-38s -> %s' % (name, 'ok' if good else 'FAIL'))

    # the MAJOR-3 counterexample of referee r2: opposite directions must not be ROBUST
    def opp(hi, lo):
        g = [col_of('oPPPPPP', {3: 3.5e-3}) for _ in range(8)]
        g[hi] = col_of('XXXXXPP', {5: 4.6e-3})
        g[3] = col_of('XXPPPPP', {2: 2.8e-3})
        g[5] = col_of('oPPPPPP', {2: 2.6e-3})
        g[lo] = col_of('oPPPPPP', {1: 1.2e-3})
        return g
    a5 = D.aggregate({'H1': opp(0, 7), 'H2': opp(6, 1)})
    a6 = D.aggregate({'H1': [col_of('XXXPPPP', {3: 3.5e-3}) for _ in range(8)],
                      'H2': [col_of('XXPPPPP', {2: 2.5e-3}) for _ in range(8)]})
    a7 = D.aggregate({'H1': [col_of('PPPPPPP', {0: 5e-4}) for _ in range(8)],
                      'H2': [col_of('PPPPPPP', {0: 6e-4}) for _ in range(8)]})
    gw = [col_of('XXXXXPP', {5: 4.6e-3}), col_of('oPPPPPP', {1: 1.2e-3}, {1: None}),
          col_of('oPPPPPP', {2: 2.0e-3})] + [col_of('oPPPPPP', {3: 3.5e-3}) for _ in range(5)]
    a8 = D.aggregate({'H1': gw})
    w8 = a8['per']['H1']['wit']
    checks = [('opposite directions not ROBUST', a5['per']['H1']['tier'] == a5['per']['H2']['tier'] == 'MAJOR'
               and a5['robust'] is False and a5['common_pairs'] == []),
              ('FLAT with different k not ROBUST', a6['per']['H1']['label'] == a6['per']['H2']['label'] == 'DELTA-FLAT'
               and a6['robust'] is False),
              ('NO-FLOOR in both ROBUST', a7['robust'] is True),
              ('robust witness differs from p witness', w8['j_lo'] == 1 and w8['j_lo_robust'] == 2 and
               abs(w8['gap_robust'] - (D.sigma_of(4.249e-3) - D.sigma_of(2.0e-3))) < 1e-15 and
               a8['per']['H1']['tier'] == 'MAJOR')]
    for name, good in checks:
        ok &= bool(good)
        say('C3 aggregate %-38s -> %s' % (name, 'ok' if good else 'FAIL'))
    # candidacy, overturned, tested
    flags = [('candidate: contradicted EMPTY', D.candidate(evi('EMPTY', None, [], nonempty=True)) is False),
             ('candidate: clean EMPTY', D.candidate(evi('EMPTY', None, [], nonempty=False)) is True),
             ('candidate: clean FAIL', D.candidate(evi('FAIL', None, [rec(-0.1, 0.05)])) is True),
             ('overturned: FAIL then EMPTY', D.overturned(evi('FAIL', 'EMPTY', [rec(-0.1, 0.05)])) is True),
             ('overturned: stages disagree', D.overturned(evi('FAIL', 'FAIL', [rec(-0.1, 0.01),
                                                                              rec(-0.1, 0.30, stage=2)])) is True),
             ('tested: an errored point is no check',
              D.tested(evi('FAIL', None, [rec(-0.1, 0.05), dict(accepted=False, stage=None, eval_error='x')])) is False),
             ('tested: FAIL with no other check', D.tested(evi('FAIL', None, [rec(-0.1, 0.05)])) is False),
             ('tested: EMPTY always', D.tested(evi('EMPTY', None, [], nonempty=False)) is True)]
    for name, good in flags:
        ok &= bool(good)
        say('C3 flags %-42s -> %s' % (name, 'ok' if good else 'FAIL'))
    ok &= c3_phases()
    say('C3 certification and floor logic: %s' % ('PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok))


def fake_ev():
    return {(h, j, k): evi('PASS', None, []) for h in D.HISTS for j, k in D.cells()}


def c3_phases():
    """The phase helpers on fake evidence: leading candidates, boundary and cross-history tasks, reliability."""
    ok = True
    ev = fake_ev()
    ev[('H1', 0, 0)] = evi('EMPTY', None, [], nonempty=False)
    ev[('H1', 0, 1)] = evi('FAIL', None, [rec(-0.1, 0.05)])
    ev[('H1', 0, 2)] = evi('THEORY-LIMITED', None, [rec(0.1, 0.5)])
    ev[('H1', 1, 0)] = evi('EMPTY', None, [], nonempty=True)
    lead, pre = D.leading_candidates(ev)
    good = lead == [('H1', 0, 0), ('H1', 0, 1)] and pre == {('H1', 0): [0, 1]}
    ok &= good
    say('C3 phases leading candidates %s -> %s' % (lead, 'ok' if good else 'FAIL'))
    # boundary: an H2 strict pass in cell (2, 0) on the upper delta edge -> cell (3, 0) in both histories
    ev = fake_ev()
    u = [0.5] * 8
    u[D.I_DELTA] = 1.0 - 1e-12
    e = rec(2.0, 5.0, 5e-4, True, origin='H2', u=u, delta=math.radians(214.0))
    ev[('H2', 2, 0)] = evi('PASS', None, [e])
    ev[('H1', 3, 0)] = evi('EMPTY', None, [], nonempty=False)
    ev[('H2', 3, 0)] = evi('FAIL', None, [rec(-0.1, 0.05)])
    done = set()
    bt = D.boundary_tasks(ev, done)
    tgt = sorted((t[3], t[1], t[2]) for t in bt)
    good = (tgt == [('H1', 3, 0), ('H2', 3, 0)] and all(abs(t[4][D.I_DELTA]) < 1e-9 for t in bt)
            and D.boundary_tasks(ev, done) == [])
    ok &= good
    say('C3 phases boundary tasks %s -> %s' % (tgt, 'ok' if good else 'FAIL'))
    # cross: an H1 FAIL cell (4, 3) gets H2's strict passes and top-R_hi points, not points of H1 origin
    ev = fake_ev()
    ev[('H1', 4, 3)] = evi('FAIL', None, [rec(-0.1, 0.05)])
    ua, ub, uc, ud = ([0.1 * i] + [0.5] * 7 for i in (1, 2, 3, 4))
    ev[('H2', 4, 3)] = evi('PASS', None, [rec(2.0, 5.0, 3.2e-3, True, origin='H2', u=ua),
                                          rec(2.0, 4.0, 3.5e-3, True, origin='H2', u=ub),
                                          rec(0.1, 9.0, 3.9e-3, False, origin='H2', u=uc),
                                          rec(0.1, 99.0, 3.1e-3, False, origin='H1', u=ud)])
    ct = D.cross_tasks(ev, set())
    got = sorted(round(t[4][0], 6) for t in ct)
    good = got == [0.1, 0.2, 0.3] and all(t[3] == 'H1' for t in ct)
    ok &= good
    say('C3 phases cross tasks %s -> %s' % (got, 'ok' if good else 'FAIL'))
    # reliability: two leading candidates, the last one overturned by a stage-2 point
    ev = fake_ev()
    ev[('H1', 0, 0)] = evi('EMPTY', 'EMPTY', [], nonempty=False)
    ev[('H1', 0, 1)] = evi('FAIL', 'FAIL', [rec(-0.1, 0.05), rec(0.1, 0.5, stage=2)])
    rel = D.reliability(ev, {('H1', 0): [0, 1]})
    good = (rel['H1']['r'] == 0.5 and rel['H1']['r_last'] == 1.0 and rel['H1']['gate'] is True
            and rel['H1']['tested'] == 2 and rel['H1']['misses'] == 1 and rel['H2']['gate'] is False)
    ok &= good
    say('C3 phases reliability r %.2f r_last %.2f gate %s -> %s' % (rel['H1']['r'], rel['H1']['r_last'],
                                                                   rel['H1']['gate'], 'ok' if good else 'FAIL'))
    return ok


def main():
    ctx = D.startup('controls')
    controls = {}
    hdr('C0 pins')
    controls['C0'] = dict(pass_=ctx['pins']['pass_'])
    mpc = multiprocessing.get_context('spawn')
    with mpc.Pool(D.NPROC, initializer=D.worker_init, initargs=(None,)) as pool:
        hdr('C1 plumbing')
        controls['C1'] = c1(pool)
        hdr('C2 seeds and decisive known points')
        controls['C2'] = c2(pool)
    hdr('C3 certification and floor logic')
    controls['C3'] = c3()
    allp = all(v['pass_'] for v in controls.values())
    hdr('controls: %s' % ('ALL PASS' if allp else 'FAILED: ' + ', '.join(k for k, v in controls.items()
                                                                          if not v['pass_'])))
    recs = {k: dict(pass_=v['pass_'], **{kk: vv for kk, vv in v.items() if kk != 'pass_'}) for k, v in controls.items()}
    for k in recs:
        recs[k]['pass'] = recs[k].pop('pass_')
    D.save(ctx, dict(all_pass=allp, controls=recs))


if __name__ == '__main__':
    main()
