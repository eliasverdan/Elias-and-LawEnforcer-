"""msig_run.py -- Test M-Sigma, the decisive and recorded jobs (protocol sections 1 and 3).

Usage (Codex CPython 3.12 runtime, PYTHONIOENCODING=utf-8, from SR/scripts; every job needs the controls record of
the same run number, made under the same prefix by the same msig_common.py, with every control passing):
  python msig_run.py curve central|m1e15|m3e15 [--run N]  C1 of a labelled member                        DECISIVE
  python msig_run.py curve m10|real [--run N]             C1 of a recorded member (no label)             RECORDED
  python msig_run.py census central|m1e15|m3e15 p1|p2|all [--run N] [--resume R]
                                                          the census (sec. 1.5) of a labelled member: part p1 = the
                                                          anchor and 18.25-17.00, p2 = 16.75-15.25     DECISIVE
  python msig_run.py census real all [--run N] [--resume R]
                                                          the real variant's two-point census          RECORDED
  python msig_run.py c4 [--run N]                         C4 at the central member's C4 point; its Delta'_t sets
                                                          the kill window (sec. 1.4)                    DECISIVE
  python msig_run.py collect [--run N]                    statuses, windows, root sets, labels, verdict
-> msig_<job>_runN_output.txt, msig_<job>.json, msig_<job>_runN.json (job = curve_<member>, census_<member>_<part>,
   c4, collect); a census also writes msig_census_<member>_<part>_runN_checkpoint.jsonl, append-only, one line per
   finished census point (round 2, finding 10).  --resume R (census only; a recorded deviation) takes the points
   finished in the checkpoint of run R (same member, part, plan, curve run, prefix and mode) and computes the rest.

Dry runs (pre-freeze) need MSIG_DRY=1 and MSIG_NO_SIGMA=1 (Sigma removed from every member: blindness), optionally
MSIG_GRID=a,b,... (a subset of the grid, for the curve and the census); they write to
SR/notes/test_msigma_2026-09-30/dry/ and compare with the map's records.
"""
import sys
import pathlib
import argparse
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import msig_common as S

JOBS = ('curve', 'census', 'c4', 'collect')
if len(sys.argv) < 2 or sys.argv[1] not in JOBS:
    raise SystemExit(__doc__)
JOB = sys.argv[1]
PART = None
if JOB in ('curve', 'census'):
    if len(sys.argv) < 3 or sys.argv[2] not in S.MEMBERS:
        raise SystemExit('%s needs a member: %s' % (JOB, ', '.join(S.MEMBERS)))
    MEMBER = sys.argv[2]
    if JOB == 'census':
        kind = S.MEMBERS[MEMBER]['census']
        if kind is None:
            raise SystemExit('member %s is recorded with its curve only: no census' % MEMBER)
        PART = sys.argv[3] if len(sys.argv) > 3 and not sys.argv[3].startswith('--') else None
        allowed = ('p1', 'p2', 'all') if kind == 'full' else ('all',)
        if PART not in allowed:
            raise SystemExit('census %s needs a part: %s' % (MEMBER, ', '.join(allowed)))
        NAME = 'census_%s_%s' % (MEMBER, PART)
    else:
        NAME = 'curve_%s' % MEMBER
else:
    MEMBER = None
    NAME = JOB
_ap = argparse.ArgumentParser(add_help=False)
_ap.add_argument('--resume', type=int, default=None)
RESUME = _ap.parse_known_args(sys.argv[1:])[0].resume
if RESUME is not None and JOB != 'census':
    raise SystemExit('--resume applies to the census only')
ctx = S.startup(NAME, __file__)
if S.DRY and not S.NO_SIGMA:
    S.abort('BLINDNESS: a dry run of msig_run.py needs MSIG_NO_SIGMA=1 (no Q solve with Sigma before the freeze)', 6)
import math
import json
import time
import traceback
import numpy as np

P, M, E, C, J = S.P, S.M, S.E, S.C, S.J
say, hdr = S.say, S.hdr
T0 = time.time()
CTRL = S.require_controls(ctx)


def line(r):
    """The map's point line plus the status, the wall time of the whole fit, the truncation indicators and M_Sigma."""
    s = '  ' + P.fmt(r) + '  [%s, %s s]' % (r.get('status'), r.get('wall_s'))
    if r.get('status') == 'fit' and 'clebsch' in r:
        c = r['clebsch']
        s += '  r = %+.4f, 45 r^2 = %.3f, Y15(45) = %s, M_s/m_R = %s' % (
            c['r_small'], c['r2x45'], ('%.3f' % c['Y15_45']) if c.get('Y15_45') is not None else '-',
            ('%.3f' % r['Ms_over_mR']) if r.get('Ms_over_mR') is not None else '-')
    if 'item2' in r:
        s += '  [item 2: rule root n = %.5f inconsistent, kept; scan roots %s]' % (
            r['item2']['rule_root']['n'], [(round(q['n'], 4), round(q['Mt'], 3), q['consistent'])
                                           for q in r['item2']['scan'].get('roots', [])])
    if r.get('status') == 'fit' and 'M_Sigma' in r:
        s += '  M_Sigma = %.3e GeV (%s, %s Lambda)' % (r['M_Sigma']['GeV'], r['M_Sigma']['defined_as'],
                                                     'above' if r['M_Sigma']['above_Lambda'] else 'below')
    if r.get('status', '').startswith('no fit'):
        s += '  max consistent M_h of the scan = %s' % r.get('max_consistent_Mh_scan')
    w = r.get('wrapper') or {}
    if w.get('down_runs'):
        s += '  [down-runs %d, with Lambda above M_Sigma %d]' % (w['down_runs'], w.get('lambda_above_msigma', 0))
    if r.get('failed_solves'):
        s += '  [failed solves %d; last integration error: %s]' % (len(r['failed_solves']),
                                                                   r['failed_solves'][-1].get('last_integration_error'))
    return s


def map_record():
    return json.loads((S.SR / 'results' / 'pbm_curve_LRT.json').read_text(encoding='utf-8'))


def dry_compare(pts, anchor):
    """Sigma-removed dry run only: each point against the map's record (status; n* and M_t where both are fits)."""
    ref = map_record()
    rows = []
    items = [('anchor', anchor, ref['anchor'])] + [(k, r, ref['points'].get(k)) for k, r in sorted(pts.items())]
    for k, r, q in items:
        sa, sb = S.status_of(r), S.status_of(q)
        row = dict(point=k, status=sa, status_map=sb, same_status=(sa == sb))
        if sa == 'fit' and sb == 'fit':
            row.update(dn=r['n'] - q['n'], dMt=r['Mt'] - q['Mt'], dMh=r['Mh'] - q['Mh'],
                       same_consistency=(r['consistent'] == q['consistent']))
            row['reproduced'] = bool(row['same_status'] and abs(row['dn']) < 1e-4 and abs(row['dMt']) < 1e-3 and
                                     row['same_consistency'])
        elif sa.startswith('no fit') and sb.startswith('no fit'):
            ma, mb = r['fit'].get('max_Mh_consistent_grid'), q['fit'].get('max_Mh_consistent_grid')
            row.update(max_Mh=ma, max_Mh_map=mb)
            row['reproduced'] = bool(abs(ma - mb) < 1e-2) if (ma == ma and mb == mb) else (ma != ma and mb != mb)
        else:
            row['reproduced'] = bool(row['same_status'])
        rows.append(row)
        say('  dry comparison %-7s status %-8s (map %-8s) %s -> %s'
            % (k, sa, sb, ('dn* %+.2e dM_t %+.2e dM_h %+.2e' % (row['dn'], row['dMt'], row['dMh'])) if 'dn' in row else
               (('max M_h %s (map %s)' % (row.get('max_Mh'), row.get('max_Mh_map'))) if 'max_Mh' in row else ''),
               'reproduced' if row['reproduced'] else 'DIFFERS'))
    return rows


def check_record(rec, name):
    if (rec.get('frozen_prefix_sha256') != ctx['prefix'] or bool(rec.get('dry_run')) != S.DRY
            or rec.get('expected_sha') != S.EXPECTED_SHA
            or bool(rec.get('dev_switches', {}).get('MSIG_NO_SIGMA')) != S.NO_SIGMA):
        S.abort('%s was made under another prefix or mode' % name, 4)


# ================================================================================================================
# C1 for one member (the map's job_curve, pbm_run.py lines 77-106, per member)
# ================================================================================================================
def job_curve(key):
    mem = S.member(key)
    grid = S.grid()
    hdr('C1: fitted curve, member %s -- %s' % (key, mem['desc']))
    say('  content %s ; threshold %s ; multiplet %s ; grid %s' % (mem['content'], mem['thr'], mem['sigma'], grid))
    g0, guess_note = S.start_guess(mem)
    anchor, sa, sweep, homotopy = S.anchor_fit(mem, g0, guess_note)      # sec. 1.1 (round 2, finding 3)
    anchor['start_from'] = dict(point=anchor.get('anchor_start_used') or 'starting guess', consistent=None, n0=1.50)
    S.annotate(mem, anchor)
    say('  anchor (Mbar_Pl):' + line(anchor)[1:])
    say('  anchor attempts: %s' % [(a['start'], a['status']) for a in anchor['anchor_attempts']])
    if homotopy is not None:
        say('  THE SIGMA-MULTIPLICITY HOMOTOPY WAS USED (recorded): multiplicity reached %s ; path %s'
            % (homotopy.get('mu_reached'), homotopy.get('path')))
    if sa is None:
        say('  anchor failed in every attempt; both sweeps start from %s (later points continue from successes)'
            % sweep['src']['point'])
    pts = {}
    for direction, ks in (('down', sorted([l for l in grid if l < S.LMPLR], reverse=True)),
                          ('up', sorted([l for l in grid if l > S.LMPLR]))):
        st, n0, src = sweep['state'], sweep['n0'], sweep['src']
        for lk in ks:
            r, s = S.fit_point(mem, 10.0 ** lk, st, g0, n0)
            r['logk'] = lk
            r['start_from'] = dict(src, n0=n0)          # the continuation source (record; sec. 1.1)
            S.annotate(mem, r)
            say(line(r))
            if s is not None:
                r['snap'] = s
                st, n0, src = s, r['n'], dict(point='%.2f' % lk, consistent=bool(r['consistent']))
            pts['%.2f' % lk] = r
    anchor['snap'] = sa if sa is not None else sweep['state']
    res = dict(member=key, member_spec=mem, grid=grid, starting_guess=g0, starting_guess_note=guess_note, anchor=anchor,
               points=pts, anchor_attempts=anchor['anchor_attempts'], anchor_start_used=anchor['anchor_start_used'],
               homotopy=homotopy, homotopy_used=homotopy is not None)
    res['started_from_inconsistent_fit'] = [k for k, r in sorted(pts.items())
                                            if r['start_from'].get('consistent') is False]
    cnt = {s: sum(1 for r in pts.values() if r['status'] == s) for s in ('fit', 'no fit', 'no fit (above range)',
                                                                          'unsolved', 'exception')}
    cnt['inconsistent'] = sum(1 for r in pts.values() if r['status'] == 'fit' and not r['consistent'])
    res['counts'] = cnt
    res['damped_solves'] = sum(len(r.get('damped_solves') or []) for r in list(pts.values()) + [anchor])
    say('curve %s: %d points: %s ; damped solves (R7) %d ; %.0f s' % (key, len(pts), cnt, res['damped_solves'],
                                                                     time.time() - T0))
    if S.DRY and S.NO_SIGMA:
        hdr('DRY RUN (Sigma removed): comparison with the map\'s C1 record (results/pbm_curve_LRT.json)')
        res['dry_comparison'] = dry_compare(pts, anchor)
    res['seconds'] = round(time.time() - T0, 1)
    S.save(ctx, NAME, res)


def say_coverage(cv):
    say('  coverage (round 2, finding 2): %d of %s scan points solved ; unsolved n-intervals %s ; unresolved brackets '
        '%s ; %s' % (cv['n_solved'], cv['n_grid'], [[round(a, 2), round(b, 2)] for a, b in cv['unsolved_intervals']],
                     cv['unresolved_brackets'] or 'none', 'EXPLORED' if cv['explored'] else
                     'UNEXPLORED (fewer than %d solved, or an unresolved bracket)' % S.COVERAGE_MIN))


# ================================================================================================================
# the census (protocol sec. 1.5): every genuine root at every census point of the member's part
# ================================================================================================================
def job_census(key, part):
    mem = S.member(key)
    cname = 'msig_curve_%s.json' % key
    cur = S.load_out(cname)
    check_record(cur, cname)
    g0 = cur.get('starting_guess') or S.start_guess(mem)[0]
    plan = S.census_plan(key, cur, part)
    hdr('census, member %s, part %s: %d points %s ; full scans over [%.2f, %.1f] (every scan point attempted)'
        % (key, part, len(plan), [round(lk, 4) for _, lk in plan], S.N_LO, S.N_HI))
    res = dict(member=key, part=part, member_spec=mem, curve_run=cur.get('run'), n_range=[S.N_LO, S.N_HI],
               plan=plan, points=[])
    done = {}
    if RESUME is not None:
        done, res['resumed'] = S.resume_census(ctx, NAME, RESUME, key, part, plan, cur.get('run'))
        say('RESUME -- %s: points %s ; checkpoint source differs from this code: %s%s'
            % (res['resumed']['note'], res['resumed']['points_from_checkpoint'], res['resumed']['source_differs'],
               (' ; ' + res['resumed']['torn_line']) if res['resumed']['torn_line'] else ''))
    if S.checkpoint_path(NAME, ctx['run']).exists():
        S.abort('%s exists: a checkpoint is never rewritten' % S.checkpoint_path(NAME, ctx['run']).name, 3)
    S.checkpoint_append(ctx, NAME, dict(header=True, member=key, part=part, plan=plan, curve_run=cur.get('run'),
                                        run=ctx['run'], frozen_prefix_sha256=ctx['prefix'], expected_sha=S.EXPECTED_SHA,
                                        dry_run=S.DRY, dev_switches=S.dev_switches(), source_sha256=ctx['source_sha256'],
                                        resumed_from=RESUME, started=time.strftime('%Y-%m-%d %H:%M:%S')))
    say('checkpoint (append-only, one line per finished census point): %s' % S.checkpoint_path(NAME, ctx['run']).name)
    for label, lk in plan:
        if round(lk, 4) in done:
            cp = dict(done[round(lk, 4)])
            cp.setdefault('resumed_from_run', RESUME)
            hdr('census, member %s, log10 k = %.4f (%s): TAKEN FROM THE CHECKPOINT OF RUN %d (resumed; a recorded '
                'deviation)' % (key, lk, label, cp['resumed_from_run']))
            if cp.get('scan'):
                say('  %d of %d scan points solved ; genuine roots %s'
                    % (cp['scan']['n_grid_solved'], cp['scan']['n_grid'],
                       [(round(q['n'], 5), round(q['Mt'], 3), q['consistent']) for q in cp['scan']['roots']]))
                say_coverage(S.coverage_of(cp['scan']))
            else:
                say('  (a code failure recorded in run %s: %s)' % (cp['resumed_from_run'], cp.get('exception')))
            res['points'].append(cp)
            S.checkpoint_append(ctx, NAME, cp)
            continue
        k = S.MPLR if label.startswith('anchor') else 10.0 ** lk        # round 2, finding 11: the anchor at S.MPLR
        start, n0, why = S.census_start(cur, lk, g0)
        entry = S.entry_of(cur, lk)
        est = S.status_of(entry)
        einfo = dict(status=est, n=(entry or {}).get('n') if est == 'fit' else None,
                     Mt=(entry or {}).get('Mt') if est == 'fit' else None,
                     consistent=(entry or {}).get('consistent') if est == 'fit' else None)
        hdr('census, member %s, log10 k = %.4f (%s) ; curve entry %s ; start: %s, n0 = %.6f'
            % (key, lk, label, einfo, why, n0))
        cp = dict(label=label, logk=lk, start=why, n0=n0, curve_entry=einfo)
        try:
            cs = S.census_scan(mem, k, start, g0, n0)
            cp['scan'] = cs
            in_w = bool(est == 'fit' and einfo['consistent'] and abs(einfo['Mt'] - S.MT_EXP) <= S.BOUND_EXP)
            good = [q for q in cs['roots'] if q['consistent'] and abs(q['Mt'] - S.MT_EXP) <= S.BOUND_EXP]
            cp['entry_in_W_exp'] = in_w
            cp['rule_fires'] = bool(good and not in_w)
            say('  %d of %d scan points solved ; genuine roots %s ; rejected brackets %d ; above range %s (top consistent '
                'scan point %s) ; census rule fires here %s ; failed solves %d ; damped solves (R7) %d ; %.0f s'
                % (cs['n_grid_solved'], cs['n_grid'], [(round(q['n'], 5), round(q['Mt'], 3), q['consistent'])
                                                      for q in cs['roots']], len(cs['rejected']), cs['above_range'],
                   cs['top_consistent'], cp['rule_fires'], len(cs['failed_solves']), len(cs['damped_solves']),
                   cs['wall_s']))
            say_coverage(cs['coverage'])
        except Exception as ex:
            cp['exception'] = str(ex)[:300]
            cp['traceback'] = traceback.format_exc()[-3000:]
            say('  CODE FAILURE in the census (a member INCONCLUSIVE unless repaired as a deviation): %s' % ex)
        res['points'].append(cp)
        S.checkpoint_append(ctx, NAME, cp)                               # round 2, finding 10
    res['seconds'] = round(time.time() - T0, 1)
    S.save(ctx, NAME, res)


# ================================================================================================================
# C4: Test M's variant list at the central member's C4 point (pbm_run.py job_extra, lines 343-376)
# ================================================================================================================
C4_CONTENT = {'LRT': 'LRT+S', 'LR0': 'LR0+S', 'LR': 'LR+S'}


def job_c4():
    cname = 'msig_curve_central.json'
    cur = S.load_out(cname)
    check_record(cur, cname)
    cm = S.member('central')
    g0 = cur.get('starting_guess') or S.start_guess(cm)[0]
    pts = [r for r in cur['points'].values() if r.get('status') == 'fit' and r['consistent']]
    res = dict(curve_run=cur.get('run'))
    if pts:
        pm = min(pts, key=lambda r: r['Mt'])
        res['C4_point'] = 'the consistent central grid point of least M_t'
    elif S.status_of(cur['anchor']) == 'fit' and cur['anchor'].get('snap') is not None:
        pm = dict(cur['anchor'])
        pm['logk'] = S.LMPLR
        res['C4_point'] = 'the anchor (fallback: no consistent central grid point)'
    else:
        say('C4: no consistent central grid point and no anchor fit -> not run')
        res['not_run'] = 'no consistent central grid point and no anchor fit'
        S.save(ctx, NAME, res)
        return
    hdr('C4: %s: log10 k = %.4f, n* = %.6f, M_t = %.4f' % (res['C4_point'], pm['logk'], pm['n'], pm['Mt']))
    kc4 = S.MPLR if abs(pm['logk'] - S.LMPLR) < 1e-12 else 10.0 ** pm['logk']     # round 2, finding 11
    c4 = {}
    for lab, content, extra in P.C4_VARS:
        vm = dict(cm, key='C4-' + lab, content=S.BASE_OF[C4_CONTENT[content]] if S.NO_SIGMA else C4_CONTENT[content])
        if content == 'LRT':
            start, fbk = pm['snap'], g0
        else:
            try:
                start = S.guess_for(vm)
            except Exception as ex:
                err = ('%s: %s' % (type(ex).__name__, ex))[:200]
                c4[lab] = dict(content=vm['content'], extra=extra, error='content_guess failed: %s' % err)
                say('  %-4s (%s): content_guess failed (%s): not run' % (lab, vm['content'], err))
                continue
            fbk = start
        rfix, sfix = S.solve_point(vm, kc4, pm['n'], start, fbk, extra=extra)
        st2 = sfix if sfix is not None else start
        rfit, _ = S.fit_point(vm, kc4, st2, fbk, pm['n'], extra=extra)
        S.annotate(vm, rfit)
        e = dict(content=vm['content'], extra=extra, fixed=rfix, refit=rfit)
        if 'error' not in rfix:
            e['dMh_fix'], e['dMt_fix'] = rfix['Mh'] - P.MH_T, rfix['Mt'] - pm['Mt']
        if 'error' not in rfit:
            e['dMt_refit'] = rfit['Mt'] - pm['Mt']
        c4[lab] = e
        say('  %-4s (%s) fixed: %s | refit: %s' % (
            lab, vm['content'], ('dM_h %+.4f dM_t %+.4f cons %s' % (e['dMh_fix'], e['dMt_fix'], rfix['consistent']))
            if 'error' not in rfix else rfix['error'],
            ('n* %.5f M_t %.4f dM_t %+.4f cons %s' % (rfit['n'], rfit['Mt'], e['dMt_refit'], rfit['consistent']))
            if 'error' not in rfit else rfit['error']))
    dt = [abs(e['dMt_refit']) for e in c4.values() if 'dMt_refit' in e and e['refit'].get('consistent')]
    dhf = [abs(e['dMh_fix']) for e in c4.values() if 'dMh_fix' in e and e['fixed'].get('consistent')]
    dtf = [abs(e['dMt_fix']) for e in c4.values() if 'dMt_fix' in e and e['fixed'].get('consistent')]
    res.update(logk=pm['logk'], n=pm['n'], Mt=pm['Mt'], C4=c4, Dprime_t_refit=max(dt) if dt else None,
               Dprime_h_fix=max(dhf) if dhf else None, Dprime_t_fix=max(dtf) if dtf else None,
               n_no_fit_or_inconsistent=sum(1 for e in c4.values() if 'dMt_refit' not in e or
                                            not e['refit'].get('consistent')))
    dk, dnote = S.dprime_kill_of(res)
    res['Dprime_kill'] = dk
    say('  Delta\'_t(refit) = %s ; Delta\'_h(fixed) = %s ; Delta\'_t(fixed) = %s ; variants without a consistent refit %d ; '
        'Delta\'_kill = %.4f (%s)'
        % tuple([('%.3f' % v) if v is not None else '-' for v in (res['Dprime_t_refit'], res['Dprime_h_fix'],
                                                                   res['Dprime_t_fix'])] + [res['n_no_fit_or_inconsistent'],
                                                                                            dk, dnote]))
    if S.DRY and S.NO_SIGMA:
        ex = json.loads((S.SR / 'results' / 'pbm_extra.json').read_text(encoding='utf-8'))['LRT_closest']
        hdr('DRY RUN (Sigma removed): comparison with the map\'s C4 record at its closest approach (pbm_extra.json)')
        rows = []
        if abs(ex['logk'] - pm['logk']) > 1e-9:
            say('  the dry C4 point (%.2f) is not the map\'s (%.2f): no comparison' % (pm['logk'], ex['logk']))
        else:
            for lab, e in c4.items():
                q = ex['C4'][lab]
                if 'fixed' not in e:
                    rows.append(dict(variant=lab, reproduced=False, note=e.get('error')))
                    continue
                fa, fb = e['fixed'], q['fixed']
                ra, rb = e['refit'], q['refit']
                row = dict(variant=lab)
                if 'error' not in fa and 'error' not in fb:
                    row.update(dMh_fix=fa['Mh'] - fb['Mh'], dMt_fix=fa['Mt'] - fb['Mt'])
                row['refit_both_fit'] = ('error' not in ra) == ('error' not in rb)
                if 'error' not in ra and 'error' not in rb:
                    row.update(dn=ra['n'] - rb['n'], dMt=ra['Mt'] - rb['Mt'])
                row['reproduced'] = bool(row['refit_both_fit'] and abs(row.get('dMh_fix', 0)) < 1e-3 and
                                         abs(row.get('dMt_fix', 0)) < 1e-3 and abs(row.get('dn', 0)) < 1e-4 and
                                         abs(row.get('dMt', 0)) < 1e-3)
                rows.append(row)
                say('  %-4s %s -> %s' % (lab, {k: v for k, v in row.items() if k not in ('variant', 'reproduced')},
                                         'reproduced' if row['reproduced'] else 'DIFFERS'))
        res['dry_comparison'] = rows
    res['seconds'] = round(time.time() - T0, 1)
    S.save(ctx, NAME, res)


# ================================================================================================================
# collect: statuses, windows, root sets, labels and the verdict
# ================================================================================================================
def census_records(key):
    """The census records of a member: parts p1 and p2 if both exist, else part 'all'."""
    kind = S.MEMBERS[key]['census']
    names = []
    if kind == 'full':
        if S.out_path('msig_census_%s_p1.json' % key).exists() and S.out_path('msig_census_%s_p2.json' % key).exists():
            names = ['msig_census_%s_p1.json' % key, 'msig_census_%s_p2.json' % key]
        elif S.out_path('msig_census_%s_all.json' % key).exists():
            names = ['msig_census_%s_all.json' % key]
    elif kind == 'two' and S.out_path('msig_census_%s_all.json' % key).exists():
        names = ['msig_census_%s_all.json' % key]
    return [(nm, S.load_out(nm)) for nm in names]


def fmt_iv(ivs):
    return [(round(iv['lo'], 3), round(iv['hi'], 3), iv['lo_reason'], iv['hi_reason']) for iv in ivs]


def job_collect():
    ctrl_ok = bool(CTRL['all_ok'])
    k13 = CTRL.get('controls', {}).get('K13', {})
    k13_status = k13.get('status') or ('PASS' if k13.get('ok') else 'FAIL')
    say('controls (run %d): all pass = %s ; K13 (the threshold members\' two limits with Sigma): %s'
        % (ctx['run'], ctrl_ok, k13_status))
    read = [('msig_controls_run%d.json' % ctx['run'], CTRL)]
    incomplete, deviations = [], []
    c4r = None
    if S.out_path('msig_c4.json').exists():
        c4r = S.load_out('msig_c4.json')
        check_record(c4r, 'msig_c4.json')
        read.append(('msig_c4.json', c4r))
    # round 2, finding 4: the C4 record (it sets Delta'_kill) must come from the central curve run that collect reads
    c4_check = None
    if c4r is not None:
        cen_run = S.load_out('msig_curve_central.json').get('run') if S.out_path('msig_curve_central.json').exists() \
            else None
        c4_check = dict(c4_curve_run=c4r.get('curve_run'), central_curve_run=cen_run)
        c4_check['same'] = bool(cen_run is not None and c4r.get('curve_run') == cen_run)
        say('C4 record made from central curve run %s ; the central curve read here is run %s -> %s'
            % (c4r.get('curve_run'), cen_run, 'same run' if c4_check['same'] else 'DIFFERENT RUNS'))
        if not c4_check['same']:
            incomplete.append('the C4 record comes from central curve run %s, the central curve read is run %s'
                              % (c4r.get('curve_run'), cen_run))
    dkill, dnote = S.dprime_kill_of(c4r)
    say('Delta\'_kill = %.4f GeV (%s) ; the kill window |M_t - 172.57| <= %.4f GeV' % (dkill, dnote, S.BOUND_EXP + dkill))
    c4_code = []                                         # round 3, point b: C4's solves are the central member's
    for lab, e in ((c4r or {}).get('C4') or {}).items():
        for part in ('fixed', 'refit'):
            q = e.get(part) or {}
            cf = S.code_failures(q.get('failed_solves'), q.get('wrapper'))
            if cf:
                c4_code.append(dict(logk=c4r.get('logk'), where='C4 %s (%s): a code-type exception in a failed solve'
                                    % (lab, part), errors=cf[:3]))
    if c4_code:
        say('CODE FAILURE in C4 (rule 0.2.6; it makes the central member INCONCLUSIVE): %s' % c4_code)
    summaries, runs = {}, {}
    for key in ('central', 'm1e15', 'm3e15', 'm10', 'real'):
        mem = S.MEMBERS[key]
        name = 'msig_curve_%s.json' % key
        if not S.out_path(name).exists():
            summaries[key] = None
            say('\n%s: no record' % name)
            if mem['labelled']:
                incomplete.append('curve of %s' % key)
            continue
        cur = S.load_out(name)
        check_record(cur, name)
        read.append((name, cur))
        runs[key] = cur.get('run')
        census = None
        crecs = census_records(key) if mem['census'] else []
        for nm, cr in crecs:
            check_record(cr, nm)
            if cr.get('curve_run') != cur.get('run'):
                S.abort('%s was made from another curve run (%s, the curve is run %s)' % (nm, cr.get('curve_run'),
                                                                                       cur.get('run')), 4)
            read.append((nm, cr))
            rs = cr.get('resumed')
            if rs:                                       # round 2, finding 10: a resumed census is a recorded deviation
                deviations.append('%s (run %s): %s -- points %s (checkpoint source differs from the record\'s: %s)'
                                  % (nm, cr.get('run'), rs['note'], rs['points_from_checkpoint'], rs['source_differs']))
                read.append(('%s: the checkpoint of run %s' % (nm, rs['from_run']),
                             dict(source_sha256=rs.get('checkpoint_source_sha256') or {})))
        if crecs:
            census = S.merge_census([cr for _, cr in crecs])
        if mem['census'] == 'full':
            need = {round(S.LMPLR, 4)} | {round(lk, 4) for lk in S.CAP_POINTS if lk in cur.get('grid', S.LOGK)}
            have = {round(float(cp['logk']), 4) for cp in (census or {}).get('points', [])}
            if need - have:
                incomplete.append('census of %s: missing %s' % (key, sorted(need - have)))
        elif mem['census'] == 'two' and not crecs:
            say('  (the real variant has no census record)')
        subset = cur.get('grid') != S.LOGK
        summ = S.member_summary(cur, ctrl_ok, cur.get('grid'), census, dkill,
                                c4_code if key == 'central' else None)
        summ.update(grid_subset=subset, run=cur.get('run'), source_sha256=cur.get('source_sha256'),
                    census_records=[nm for nm, _ in crecs], labelled=mem['labelled'],
                    starting_guess_note=cur.get('starting_guess_note'),
                    started_from_inconsistent_fit=cur.get('started_from_inconsistent_fit'),
                    anchor_start_used=cur.get('anchor_start_used'), homotopy_used=cur.get('homotopy_used'))
        summaries[key] = summ
        hdr('member %s (%s ; curve run %s ; census %s%s)' % (key, cur['member_spec']['desc'], cur.get('run'),
                                                            summ['census_records'] or 'none',
                                                            ' ; DRY GRID SUBSET' if subset else ''))
        for p in summ['curve']:
            r = S.entry_of(cur, p['logk'])
            cv = p.get('coverage')
            if p['census'] is None:
                cs = ''
            elif p['census'] == 'exception':
                cs = '  census: CODE FAILURE'
            else:
                cs = '  census: %d/%s solved, unsolved n %s, unresolved brackets %d, %s' % (
                    cv['n_solved'], cv['n_grid'], [[round(a, 2), round(b, 2)] for a, b in cv['unsolved_intervals']],
                    len(cv['unresolved_brackets']), 'explored' if cv['explored'] else 'UNEXPLORED')
            say('  ' + P.fmt(r) + '  [%s%s]' % (p['status'], ('' if p['grid_point'] else ', anchor')) + cs)
        c = summ['counts']
        say('  counts: %s ; unsolved points not counted toward the cap: %s' % (c, summ['unsolved_not_counted']))
        if summ['code_failures']:
            say('  CODE FAILURES (rule 0.2.6; round 3, point b: code-type exceptions in failed solves): %s'
                % summ['code_failures'])
        if summ['code_errors_recovered']:
            say('  code-type exceptions in solves that the fallback start of q_at then solved (recorded; not failed '
                'solves): %d'
                % summ['code_errors_recovered'])
        say('  unexplored points in 15.25-18.25 (they count toward the cap of %d): %s'
            % (S.UNSOLVED_CAP, [p['logk'] for p in summ['curve'] if p.get('unexplored')]))
        say('  W_exp (|M_t - 172.57| <= 0.58): %s' % fmt_iv(summ['W_exp']))
        say('  kill window (<= %.4f): %s' % (summ['bound_kill'], fmt_iv(summ['W_kill'])))
        say('  consistent genuine roots (curve, item 2, census): %d ; in W_exp %s ; in the kill window %s'
            % (summ['n_consistent_roots'], [(round(q['logk'], 2), round(q['n'], 4), round(q['Mt'], 3), q['source'])
                                            for q in summ['roots_in_W_exp']],
               [(round(q['logk'], 2), round(q['n'], 4), round(q['Mt'], 3), q['source']) for q in summ['roots_in_kill']]))
        say('  neighbour rule (an unexplored point within 0.25 of a consistent root with |M_t - 172.57| <= %.4f): %s'
            % (summ['bound_neighbour'], summ['neighbour_hits'] or 'none'))
        say('  parabola vertex of M_t,min in the kill window: %s' % summ['vertex_in_kill'])
        cl = summ['closest_root']
        say('  miss = min |M_t - 172.57| - 0.58 over consistent roots: %s%s'
            % (('%+.4f GeV' % summ['miss']) if summ['miss'] is not None else 'no consistent root',
               (' (log10 k = %.4f, n = %.4f, M_t = %.4f, %s)' % (cl['logk'], cl['n'], cl['Mt'], cl['source'])) if cl else ''))
        say('  genuine roots in the kill window, consistent or not (finding 5: failing conditions, f(k_tr), f(m_R), '
            'f only): %s' % [(round(q['logk'], 2), round(q['n'], 4), round(q['Mt'], 3), q['consistent'], q['failing'],
                              None if q['f_ktr'] is None else round(q['f_ktr'], 3),
                              None if q['f_mR'] is None else round(q['f_mR'], 3), q['f_only'])
                             for q in summ['stand_in']['roots_in_kill']])
        say('  M_t,min %s ; n* range (consistent fits) %s ; T-n %s ; anchor %s'
            % (summ['Mt_min'], summ['n_range_consistent'], summ['T_n'], summ['anchor']))
        say('  anchor start used: %s ; the Sigma-multiplicity homotopy used: %s'
            % (summ['anchor_start_used'], summ['homotopy_used']))
        say('  truncation indicators (F4): in W_exp %s ; at M_t,min %s ; census fires %s'
            % (summ['truncation']['in_W_exp'], summ['truncation']['at_Mt_min'], summ['truncation']['census_fires']))
        if summ['above_range_points']:
            say('  no-fit points above range (n* > 6 would be needed): %s' % summ['above_range_points'])
        say('  item 2 events: %s' % (summ['item2'] or 'none'))
        if summ['lambda_above_msigma']:
            say('  down-runs with Lambda above M_Sigma (F20): %s' % summ['lambda_above_msigma'])
        if summ['unsolved_vs_Lambda']:
            say('  unsolved points against the Lambda of the nearest solved point: %s' % summ['unsolved_vs_Lambda'])
        say('  starting guess: %s ; continuation from an inconsistent fit at: %s'
            % (summ['starting_guess_note'], summ['started_from_inconsistent_fit']))
        say('  LABEL (frozen rules)%s: %s  (%s)   [recorded: the map\'s rule on the curve alone: %s]'
            % ('' if mem['labelled'] else ' -- recorded member, no label in the verdict', summ['label'],
               summ['label_reason'], summ['label_map_rule']))
    labels = {k: summaries[k]['label'] for k in S.LABELLED if summaries.get(k)}
    if not S.DRY and c4r is None:
        incomplete.append('the C4 record (it sets Delta\'_kill)')
    # F16: source coherence of every record read (checkpoints of resumed censuses included)
    own_common = ctx['source_sha256'].get('msig_common.py')
    own_run = ctx['source_sha256'].get('msig_run.py')
    mix = []
    for nm, rec in read:
        src = rec.get('source_sha256', {})
        if src.get('msig_common.py') != own_common:
            mix.append('%s: msig_common.py %s' % (nm, str(src.get('msig_common.py'))[:12]))
        if 'msig_run.py' in src and src.get('msig_run.py') != own_run:
            mix.append('%s: msig_run.py %s' % (nm, str(src.get('msig_run.py'))[:12]))
    if mix:
        say('\nDEVIATION (F16): records made by other code than collect (msig_common %s, msig_run %s): %s'
            % (own_common[:12], own_run[:12], mix))
    for d in deviations:
        say('\n' + d)
    if incomplete and not S.DRY:
        verdict, why = None, 'INCOMPLETE: %s' % incomplete
    else:
        verdict, why = S.verdict_of(labels, ctrl_ok) if len(labels) == len(S.LABELLED) else (None, 'INCOMPLETE')
        if incomplete:
            why += ' [DRY: incomplete: %s]' % incomplete
    # round 2, finding 5: the stand-in qualification of CLOSED and CLOSED (MARGINAL)
    si = S.stand_in_limited(summaries)
    qualifier = 'stand-in-limited' if (verdict in ('CLOSED', 'CLOSED (MARGINAL)') and si['limited']) else None
    subset_any = any(s and s['grid_subset'] for s in summaries.values())
    c4 = None
    if c4r is not None:
        c4 = {k: c4r.get(k) for k in ('C4_point', 'logk', 'n', 'Mt', 'Dprime_t_refit', 'Dprime_h_fix', 'Dprime_t_fix',
                                      'n_no_fit_or_inconsistent', 'not_run', 'run', 'curve_run')}
        if 'C4' in c4r:
            c4['shifts_refit'] = {k: e.get('dMt_refit') for k, e in c4r['C4'].items()}
        say('\nC4 (central member): %s' % c4)
    hdr('VERDICT (frozen rules): %s%s -- %s%s' % (verdict, (' [%s]' % qualifier) if qualifier else '', why,
                                                  '  [DRY GRID SUBSET: labels and verdict not meaningful]'
                                                  if subset_any else ''))
    say('  K13 (the threshold members\' two limits with Sigma, round 2 finding 1): %s%s'
        % (k13_status, '' if k13_status in ('PASS', 'FAIL') else
           ' -- a solver outcome, not a machinery fault: the gate passes; K7, K8 and K12 vouch for the split'))
    if qualifier:
        say('  STAND-IN-LIMITED: every genuine root in the kill window (%d) fails only through f, the coupling of the '
            'singlet stand-in: the kill is a kill of the stand-in, and Stage b is the next test. Members whose '
            'kill-window roots are all f-only: %s ; members with no root in the kill window: %s'
            % (si['n_roots'], si['members_all_f_only'], si['members_no_root']))
    elif verdict in ('CLOSED', 'CLOSED (MARGINAL)'):
        say('  not stand-in-limited: %s ; members whose kill-window roots are all f-only: %s ; members with no root in '
            'the kill window: %s' % ('no genuine root in the kill window' if not si['n_roots'] else
                                     'roots in the kill window that do not fail only through f: %s' % si['not_f_only'],
                                     si['members_all_f_only'], si['members_no_root']))
    say('  Delta\'_kill = %.4f GeV (%s); kill window |M_t - 172.57| <= %.4f GeV; target side W_exp (0.58 GeV)'
        % (dkill, dnote, S.BOUND_EXP + dkill))
    for d in deviations:
        say('  ' + d)
    if mix:
        say('  DEVIATION (F16): records made by other code: %d (listed above)' % len(mix))
    for key in ('central', 'm1e15', 'm3e15', 'm10', 'real'):
        s = summaries.get(key)
        if not s:
            continue
        mt = s['Mt_min']
        say('  %-7s %-24s miss %s ; W_exp %s ; kill window %s ; M_t,min %s ; n* range %s ; M_t(Mbar_Pl) %s'
            % (key, s['label'] + ('' if s['labelled'] else ' (recorded)'),
               ('%+.3f' % s['miss']) if s['miss'] is not None else 'n/a', fmt_iv(s['W_exp']),
               [(round(iv['lo'], 3), round(iv['hi'], 3)) for iv in s['W_kill']],
               (None if mt is None else (round(mt['Mt'], 3), mt['logk'], mt['parabola'])),
               None if s['n_range_consistent'] is None else tuple(round(v, 4) for v in s['n_range_consistent']),
               None if s['anchor']['Mt'] is None else round(s['anchor']['Mt'], 3)))
        say('          unexplored %d ; neighbour hits %d ; vertex in the kill window %s ; roots in the kill window %d '
            '(f only %d) ; code failures %d' % (s['counts']['unexplored_for_cap'], len(s['neighbour_hits']),
                                               s['vertex_in_kill'], len(s['stand_in']['roots_in_kill']),
                                               sum(1 for q in s['stand_in']['roots_in_kill'] if q['f_only']),
                                               len(s['code_failures'])))
        ac = s.get('anchor_coverage')
        say('          anchor census (enters neither the cap nor the neighbour rule): %s'
            % ('none' if ac is None else '%d/%s solved, unsolved n %s, unresolved brackets %d, %s'
               % (ac['n_solved'], ac['n_grid'], [[round(a, 2), round(b, 2)] for a, b in ac['unsolved_intervals']],
                  len(ac['unresolved_brackets']), 'explored' if ac['explored'] else 'UNEXPLORED')))
        say('          truncation: 45 r^2 / Y15(45 deg) in W_exp %s, at M_t,min %s ; census fires %s'
            % ([(q['logk'], round(q['r2x45'], 3), q['Y15_45'] and round(q['Y15_45'], 3)) for q in s['truncation']['in_W_exp']],
               s['truncation']['at_Mt_min'], [(q['logk'], round(q['Mt'], 3), q['source'], q['Ms_over_mR'])
                                              for q in s['truncation']['census_fires']]))
        if s['above_range_points']:
            say('          above-range no-fit points %s: a NO TARGET resting on them means "only with n* > 6"'
                % s['above_range_points'])
    if verdict == 'SURVIVES-HEAVY-SIGMA-ONLY':
        say('  needed M_Sigma: %s' % {k: S.MEMBERS[k]['thr'] for k in S.HEAVY if labels.get(k) in S.TARGETS})
    if verdict in ('CLOSED', 'CLOSED (MARGINAL)'):
        say('  Stage b (the singlet-fermion completion) is not needed once CLOSED, unless the kill is stand-in-limited; '
            'then Stage b is the next test (sec. 5)')
    w2 = (c4 or {}).get('shifts_refit', {}).get('W2') if c4 else None
    say('  caveat C-2L (two-loop Sigma terms ~25 %% of g_L\'s running; one-loop PS Yukawa and quartic betas): C4\'s W2 '
        '(PS gauge running at one loop) moves the refitted M_t at the C4 point by %s GeV'
        % (('%+.3f' % w2) if w2 is not None else 'n/a (C4 not run or W2 without a fit)'))
    say('  caveat C-q: Sigma\'s own quartics run negative below k_tr (no Yukawa offsets the gauge boxes): the potential '
        'is unbounded along Sigma in the truncated model')
    say('  caveat C-r: the test isolates Sigma\'s gauge running; the dropped Sigma-Yukawa loops (~45 r^2 cot^2 theta of '
        'Phi\'s) and the Phi-Sigma mixing quartics are an unquantified systematic of either sign, larger for the heavy '
        'members; see the truncation indicators above')
    say('  scope: CLOSED means that the fit does not survive Sigma\'s gauge running for M_Sigma in [m_R, 3e15] GeV, '
        'within the truncation of sec. 0.3 (the interpolation between the three labelled members rests on Sigma\'s lift '
        'decreasing monotonically with M_Sigma, sec. 0.4); no consistent root at the census points, and none on the '
        'curve elsewhere')
    say('  context (question 5): the SM\'s own multiple point, mu* fitted to M_h = 125.20, gives M_t = %.1f GeV '
        '(S1 sec. A8, 170.83-170.94)' % S.SM_MPP_MT)
    res = dict(controls_ok=ctrl_ok, controls_run=CTRL.get('run'), K13_status=k13_status, members=summaries,
               labels=labels, verdict=verdict, verdict_qualifier=qualifier, verdict_reason=why, stand_in=si,
               incomplete=incomplete, deviations=deviations, curve_runs=runs, grid_subset=subset_any, C4=c4,
               C4_check=c4_check, C4_W2_shift=w2, Dprime_kill=dkill, Dprime_kill_note=dnote, source_mix=mix,
               question5_SM_multiple_point_Mt=S.SM_MPP_MT, seconds=round(time.time() - T0, 1))
    S.save(ctx, NAME, res)


if JOB == 'curve':
    job_curve(MEMBER)
elif JOB == 'census':
    job_census(MEMBER, PART)
elif JOB == 'c4':
    job_c4()
else:
    job_collect()
say('done in %.0f s' % (time.time() - T0))
