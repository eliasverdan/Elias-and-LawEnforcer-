"""msj_run.py -- Test M-J, the decisive and recorded jobs (protocol sections 1, 3 and 6): the map and its schedule.

Usage (Codex CPython 3.12 runtime, PYTHONIOENCODING=utf-8, from SR/scripts; every job needs the controls record of
the same run number, made under the same prefix by the same msj_common.py, with every control passing):
 STAGE 1 (twelve processes in parallel)
  python msj_run.py curve Z1|..|Z6|F1|..|F6 [--run N]   the map at s_min, target T_33: kappa_H in (0.1280, 1/3, 1, 3, 7.9,
                                                         15.8) for f_L = 0 (Z1-Z6) and f_L = f (F1-F6)      DECISIVE
 AFTER STAGE 1 (the schedule decides the path and B*; `plan` prints them)
  PASS path (some map cell has a target), stage 2 (eight processes):
  python msj_run.py curve G0|V050|VM3|Vmix|VMPP-light|L1|L2|L3 [--run N]                                     RECORDED
  FAIL path (no target, no code failure) and INCONCLUSIVE path (no target, a code failure; referee r3's m2), stage 2
  (seven processes) with stage 1b, the census of EVERY map cell (36 parts, queued on twelve processes in the plan's
  census_queue order: the closest cells first):
  python msj_run.py curve G0|V050|VM3|Vmix|VMPP-light|G1|G2 [--run N]                                        RECORDED
  python msj_run.py census <map cell> p1|p2|p3 [--run N] [--resume R]                                        DECISIVE
 ANY TIME
  python msj_run.py plan [--run N]          the schedule's state and the jobs it calls for (state['jobs'], in launch
                                            order; plan1, plan2, ... within a run)
 AT THE END (once per run number)
  python msj_run.py collect [--run N]       the label, the qualifiers Q1-Q7, the ladder, RV-c-light, the verdict line
-> msj_<job>_runN_output.txt, msj_<job>.json, msj_<job>_runN.json (job = curve_<key>, census_<cell>_<part>, plan<i>,
   collect); a census part keeps an append-only checkpoint msj_census_<cell>_<part>_runN_checkpoint.jsonl; --resume R
   (a recorded deviation) takes the finished points of run R.  A job the schedule does not call for is refused by a
   pre-check before the log is opened (m3), and again after start-up.  The curves at B* take B* from the schedule.
   The real run is driven by msj_drive.py (referee r3's m3): after `msj_controls.py --run N`, `msj_drive.py --run N`
   launches stage 1, plan1, the jobs plan1 lists, a final plan and collect.

Dry runs (pre-freeze) need MSJ_DRY=1 and MSJ_NO_SIGMA=1 (Sigma removed: blindness), optionally MSJ_GRID=a,b,... and
MSJ_FORCE_PATH=pass|fail; they write to SR/notes/test_mj_2026-10-01/dry/.
"""
import sys
import pathlib
import argparse
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import msj_common as MJ

S = MJ.S
JOBS = ('curve', 'census', 'plan', 'collect')
if len(sys.argv) < 2 or sys.argv[1] not in JOBS:
    raise SystemExit(__doc__)
JOB = sys.argv[1]
KEY = CELL = PART = None
if JOB == 'curve':
    keys = MJ.all_curve_keys()
    if len(sys.argv) < 3 or sys.argv[2] not in keys:
        raise SystemExit('curve needs a key: %s' % ', '.join(keys))
    KEY = sys.argv[2]
    NAME = 'curve_%s' % KEY
elif JOB == 'census':
    if len(sys.argv) < 4 or sys.argv[2] not in MJ.MAP_KEYS or sys.argv[3] not in ('p1', 'p2', 'p3', 'all'):
        raise SystemExit('census needs a map cell (%s) and a part (p1, p2, p3 or all)' % ', '.join(MJ.MAP_KEYS))
    CELL, PART = sys.argv[2], sys.argv[3]
    NAME = 'census_%s_%s' % (CELL, PART)
else:
    NAME = JOB
_ap0 = argparse.ArgumentParser(add_help=False)
_ap0.add_argument('--run', type=int, default=1)
_ap0.add_argument('--resume', type=int, default=None)
_args0 = _ap0.parse_known_args(sys.argv[1:])[0]
RESUME = _args0.resume
if RESUME is not None and JOB != 'census':
    raise SystemExit('--resume applies to the census only')
if JOB == 'plan':                                # plan1, plan2, ...: the plan job runs several times within a run
    _i = 1
    while (MJ.OUT / ('msj_plan%d_run%d_output.txt' % (_i, _args0.run))).exists():
        _i += 1
    NAME = 'plan%d' % _i
FORCE = MJ.FORCE_PATH if MJ.DRY else None


# ================================================================================================================
# the records and the schedule (used by the pre-check before start-up, leniently, and after start-up, strictly)
# ================================================================================================================
def _sw_ok(rec):
    """The record's mode and switches match this process.  MSJ_FORCE_PATH (dry only) acts on the schedule alone: no
    curve or census record depends on it, so a record made under one forced path may be read under another (each
    record keeps its own switches)."""
    sw = rec.get('dev_switches', {})
    return bool(bool(rec.get('dry_run')) == MJ.DRY and rec.get('expected_sha') == MJ.EXPECTED_SHA
                and bool(sw.get('MSJ_NO_SIGMA')) == MJ.NO_SIGMA and sw.get('MSJ_GRID') == MJ.GRID_ENV)


def load_rec(nm, strict, prefix=None):
    """A latest record by name, or None.  strict: the prefix, the mode, the k grid and the switches must match (else
    abort)."""
    p = MJ.OUT / nm
    if not p.exists():
        return None
    rec = MJ.json.loads(p.read_text(encoding='ascii'))
    if strict and (rec.get('frozen_prefix_sha256') != prefix or not _sw_ok(rec)):
        MJ.abort('%s was made under another prefix, mode, k grid or switch' % nm, 4)
    return rec


def spec_matches(cur, want):
    sp = cur.get('curve') or {}
    return bool(all(sp.get(k) == want[k] for k in ('s2', 'fl', 'kappa_H', 'match', 'mpp', 'target'))
                and sp.get('bstar') == want.get('bstar') and cur.get('grid') == MJ.grid())


def cell_of(key, cur, ctrl_ok=True):
    summ = S.member_summary(cur, ctrl_ok, cur.get('grid'), None, MJ.DPRIME_KILL)
    return MJ.cell_info(key, summ, MJ.curve_code_failure(cur)), summ


def census_records(cell, strict, prefix=None):
    parts = ['msj_census_%s_%s.json' % (cell, p) for p in ('p1', 'p2', 'p3')]
    names = parts if all((MJ.OUT / nm).exists() for nm in parts) else (
        ['msj_census_%s_all.json' % cell] if (MJ.OUT / ('msj_census_%s_all.json' % cell)).exists() else
        [nm for nm in parts if (MJ.OUT / nm).exists()])
    return [(nm, load_rec(nm, strict, prefix)) for nm in names]


def schedule_state(strict, prefix=None, ctrl_ok=True):
    """The schedule from the records: the map cells (stage 1), the path and B*, the stage-2 records declared at B*,
    (FAIL and INCONCLUSIVE paths) the census of every map cell, and the jobs the schedule calls for (state['jobs'],
    msj_common.plan_jobs: the driver launches only these).  Mismatches (a map record with another declaration, a census
    made from another run of its curve) are listed; strict jobs refuse them."""
    mism, maps, summs, cells = [], {}, {}, []
    for k in MJ.MAP_KEYS:
        cur = load_rec('msj_curve_%s.json' % k, strict, prefix)
        if cur is None:
            continue
        if not spec_matches(cur, MJ.curve_spec(k)):
            mism.append('map record %s has another declaration or k grid' % k)
            continue
        maps[k] = cur
        c, sm = cell_of(k, cur, ctrl_ok)
        summs[k] = sm
        cells.append(c)
    st0 = MJ.schedule(cells, set(), None, FORCE)
    st2, s2recs, s2mis = set(), {}, []
    if st0['stage1_complete']:
        for k in st0['stage2_keys']:
            cur = load_rec('msj_curve_%s.json' % k, strict, prefix)
            if cur is None:
                continue
            want = MJ.curve_spec(k, st0['bstar'] if k in MJ.BSTAR_KEYS else None)
            if spec_matches(cur, want):
                st2.add(k)
                s2recs[k] = cur
            else:
                s2mis.append(k)
    census, ccomp, parts = {}, {}, set()
    if st0['stage1_complete'] and st0['census_required']:
        for cell in st0['census_cells']:
            recs = census_records(cell, strict, prefix)
            merged = S.merge_census([r for _, r in recs]) if recs else None
            for nm, r in recs:
                if r.get('curve_run') != maps[cell].get('run') or r.get('cell') != cell:
                    mism.append('%s was made from %s run %s, the record read is run %s'
                                % (nm, cell, r.get('curve_run'), maps[cell].get('run')))
                elif r.get('part') in ('p1', 'p2', 'p3'):
                    parts.add((cell, r['part']))
            have = {round(float(cp['logk']), 4) for cp in (merged or {}).get('points', [])}
            ccomp[cell] = bool(merged is not None and not (MJ.census_points_needed() - have))
            census[cell] = dict(records=recs, merged=merged)
    st = MJ.schedule(cells, st2, ccomp, FORCE)
    st['jobs'] = MJ.plan_jobs(st, set(maps), st2, parts)
    return dict(state=st, maps=maps, summaries=summs, cells=cells, stage2=s2recs, stage2_other_bstar=s2mis,
                census=census, mismatch=mism)


def due(sc):
    """Whether this job is called for by the schedule (None if due, else the reason)."""
    st = sc['state']
    if JOB == 'curve':
        if KEY in MJ.MAP:
            return None
        if not st['stage1_complete']:
            return '%s runs after stage 1 (%s)' % (KEY, st['next_jobs'])
        if KEY not in st['stage2_keys']:
            return '%s is not on the %s path (stage 2 runs %s)' % (KEY, st['path'], st['stage2_keys'])
        return None
    if JOB == 'census':
        if not st['stage1_complete']:
            return 'the census runs after stage 1 (%s)' % st['next_jobs']
        if not st['census_required']:
            return 'the census runs on the FAIL and INCONCLUSIVE paths only (the path is %s)' % st['path']
        if CELL not in (st['census_cells'] or []):
            return 'the census runs at the map cells %s, not at %s' % (st['census_cells'], CELL)
        return None
    return None


# ---- m3: the pre-check before the log is opened ---------------------------------------------------------------
if JOB in ('curve', 'census') and not (JOB == 'curve' and KEY in MJ.MAP):
    try:
        _why = due(schedule_state(False))
    except SystemExit:
        raise
    except Exception as _ex:                     # a broken record: let the strict check after start-up report it
        _why = None
        print('pre-check: the schedule could not be evaluated (%s); the strict check follows' % _ex, flush=True)
    if _why is not None:
        print('NOT DUE (pre-check; no log opened, the run number stays free): %s' % _why, flush=True)
        sys.exit(4)

ctx = MJ.startup(NAME, __file__)
if MJ.DRY and not MJ.NO_SIGMA:
    MJ.abort('BLINDNESS: a dry run of msj_run.py needs MSJ_NO_SIGMA=1 (no Q solve with Sigma before the freeze)', 6)
if MJ.THETA0_SIGMA:
    MJ.abort('MSJ_THETA0_SIGMA is a switch of the dry controls only', 6)
import math
import json
import time
import traceback
import numpy as np

P, M, E, C, J = MJ.P, MJ.M, MJ.E, MJ.C, MJ.J
say, hdr = MJ.say, MJ.hdr
T0 = time.time()
CTRL = MJ.require_controls(ctx)
CTRL_OK = bool(CTRL['all_ok'])


def say_state(sc):
    st = sc['state']
    say('schedule: stage 1 complete %s (%d of %d map cells) ; path %s%s ; B* %s ; stage 2 %s (complete %s) ; census of '
        '%s (complete %s) ; census queue %s' % (st['stage1_complete'], len(sc['cells']), len(MJ.MAP_KEYS), st['path'],
                                                (' [FORCED by MSJ_FORCE_PATH, dry]' if st['forced'] else ''), st['bstar'],
                                                st['stage2_keys'], st['stage2_complete'], st['census_cells'],
                                                st['census_complete'], st['census_queue']))
    for c in sorted(sc['cells'], key=lambda c: c['order']):
        say('  map %-3s f_L %-4s kappa_H %-7.4g outcome %-5s miss %-9s W_exp width %.3f ; %s'
            % (c['key'], c['fl'], c['kappa_H'], c['outcome'], ('%+.4f' % c['miss']) if c['miss'] is not None else '-',
               c['width'], c['label_curve']))
    say('  next jobs: %s' % (st['next_jobs'] or 'none'))
    say('  the jobs the schedule calls for, in launch order (%d): %s'
        % (len(st.get('jobs') or []), ' ; '.join(' '.join(j) for j in st.get('jobs') or []) or 'none'))
    if sc['mismatch']:
        say('  MISMATCH: %s' % sc['mismatch'])
    if sc['stage2_other_bstar']:
        say('  stage-2 records declared at another B* (not used): %s' % sc['stage2_other_bstar'])


# ================================================================================================================
# a curve: the map (stage 1), G0 and the curves at B* (stage 2)
# ================================================================================================================
def job_curve(key):
    at_start, bstar = None, None
    if key not in MJ.MAP:
        sc = schedule_state(True, ctx['prefix'], CTRL_OK)
        say_state(sc)
        if sc['mismatch']:
            MJ.abort('the records do not follow the schedule: %s' % sc['mismatch'], 4)
        why = due(sc)
        if why is not None:
            MJ.abort(why, 4)
        st = sc['state']
        bstar = st['bstar'] if key in MJ.BSTAR_KEYS else None
        at_start = dict(path=st['path'], bstar=st['bstar'], stage2_keys=st['stage2_keys'], forced=st['forced'])
    spec = MJ.curve_spec(key, bstar)
    res = MJ.run_curve(spec, say, T0)
    if key == 'G0' and not MJ.NO_SIGMA:
        hdr('the theta = 0 curve against M-Sigma\'s run-1 central curve (recorded; the full-running matching)')
        try:                                     # m2: never lose the G0 record over a comparison
            rows = MJ.compare_curves(res, MJ.read_record('results/msig_curve_central_run1.json'))
            res['against_msigma'] = rows
            for r in rows:
                say('  theta = 0 against M-Sigma %-7s %-9s (M-Sigma %-9s) %s'
                    % (r['point'], r['status'], r['status_ref'], ('dn* %+.5f dM_t %+.4f GeV cons %s/%s'
                                                                  % (r['dn'], r['dMt'], r['consistent'],
                                                                     r['consistent_ref'])) if 'dn' in r else ''))
        except Exception as ex:
            res['against_msigma_error'] = '%s: %s' % (type(ex).__name__, str(ex)[:300])
            say('  the comparison with M-Sigma failed (recorded): %s' % res['against_msigma_error'])
    res['code_failures'] = MJ.curve_code_failure(res)
    res['schedule_at_start'] = at_start
    MJ.save(ctx, NAME, res)


# ================================================================================================================
# the census (stage 1b; FAIL and INCONCLUSIVE paths) of every map cell (round 2; referee r3's m2): M-Sigma's census
# with the cell's declaration
# ================================================================================================================
def say_coverage(cv):
    say('  coverage: %d of %s scan points solved ; unsolved n-intervals %s ; unresolved brackets %s ; %s'
        % (cv['n_solved'], cv['n_grid'], [[round(a, 2), round(b, 2)] for a, b in cv['unsolved_intervals']],
           cv['unresolved_brackets'] or 'none', 'EXPLORED' if cv['explored'] else
           'UNEXPLORED (fewer than %d solved, or an unresolved bracket)' % S.COVERAGE_MIN))


def job_census(cell, part):
    sc = schedule_state(True, ctx['prefix'], CTRL_OK)
    say_state(sc)
    if sc['mismatch']:
        MJ.abort('the records do not follow the schedule: %s' % sc['mismatch'], 4)
    why = due(sc)
    if why is not None:
        MJ.abort(why, 4)
    mem = MJ.member()
    cur = sc['maps'][cell]
    spec = cur['curve']
    g0 = cur['starting_guess']
    plan = MJ.census_plan(cur, part)
    hdr('census (stage 1b) at %s (f_L %s, kappa_H %.4g, target %.9f eV), part %s: %d points %s ; full scans over [%.2f, '
        '%.1f]' % (cell, spec['fl'], spec['kappa_H'], spec['target'], part, len(plan), [round(lk, 4) for _, lk in plan],
                   S.N_LO, S.N_HI))
    res = dict(cell=cell, part=part, curve=spec, member_spec=mem, curve_run=cur.get('run'), n_range=[S.N_LO, S.N_HI],
               plan=plan, points=[], census_queue=sc['state']['census_queue'])
    done = {}
    if RESUME is not None:
        hd, pts, note = MJ.checkpoint_load(NAME, RESUME)
        differs = MJ.resume_check(ctx, hd, dict(cell=cell, part=part, curve_run=cur.get('run')))
        norm = lambda pl: [[str(a), round(float(b), 6)] for a, b in pl]
        if norm(hd.get('plan', [])) != norm(plan):
            MJ.abort('the checkpoint plan differs', 4)
        done = {round(float(cp['logk']), 4): cp for cp in pts}
        res['resumed'] = dict(from_run=RESUME, points_from_checkpoint=sorted(done), source_differs=differs, torn_line=note,
                              checkpoint_source_sha256=hd.get('source_sha256'),
                              note='DEVIATION: census points taken from the checkpoint of run %d' % RESUME)
        say('RESUME -- %s' % res['resumed'])
    if MJ.checkpoint_path(NAME, ctx['run']).exists():
        MJ.abort('%s exists: a checkpoint is never rewritten' % MJ.checkpoint_path(NAME, ctx['run']).name, 3)
    MJ.checkpoint_append(ctx, NAME, dict(header=True, cell=cell, part=part, plan=plan, curve_run=cur.get('run'),
                                         run=ctx['run'], frozen_prefix_sha256=ctx['prefix'], expected_sha=MJ.EXPECTED_SHA,
                                         dry_run=MJ.DRY, dev_switches=MJ.dev_switches(),
                                         source_sha256=ctx['source_sha256'], resumed_from=RESUME,
                                         started=time.strftime('%Y-%m-%d %H:%M:%S')))
    for label, lk in plan:
        if round(lk, 4) in done:
            cp = dict(done[round(lk, 4)])
            cp.setdefault('resumed_from_run', RESUME)
            hdr('census log10 k = %.4f (%s): TAKEN FROM THE CHECKPOINT OF RUN %d (a recorded deviation)'
                % (lk, label, cp['resumed_from_run']))
            res['points'].append(cp)
            MJ.checkpoint_append(ctx, NAME, cp)
            continue
        k = MJ.MPLR if label.startswith('anchor') else 10.0 ** lk
        start, n0, whys = S.census_start(cur, lk, g0)
        entry = S.entry_of(cur, lk)
        est = S.status_of(entry)
        einfo = dict(status=est, n=(entry or {}).get('n') if est == 'fit' else None,
                     Mt=(entry or {}).get('Mt') if est == 'fit' else None,
                     consistent=(entry or {}).get('consistent') if est == 'fit' else None)
        hdr('census log10 k = %.4f (%s) ; curve entry %s ; start: %s, n0 = %.6f' % (lk, label, einfo, whys, n0))
        cp = dict(label=label, logk=lk, start=whys, n0=n0, curve_entry=einfo)
        try:
            with MJ.mj_ctx(spec['s2'], spec['fl'], spec['kappa_H'], spec['match'], spec['mpp'], spec['target']):
                cs = S.census_scan(mem, k, start, g0, n0)
            cp['roots_unannotated'] = MJ.annotate_roots(cs['roots'])     # Q4/Q7: phi_d and min c_Phi1 from R11's log
            cp['scan'] = cs
            in_w = bool(est == 'fit' and einfo['consistent'] and abs(einfo['Mt'] - MJ.MT_EXP) <= MJ.BOUND_EXP)
            good = [q for q in cs['roots'] if q['consistent'] and abs(q['Mt'] - MJ.MT_EXP) <= MJ.BOUND_EXP]
            cp['entry_in_W_exp'] = in_w
            cp['rule_fires'] = bool(good and not in_w)
            say('  %d of %d scan points solved ; genuine roots %s ; rejected brackets %d ; above range %s ; census rule '
                'fires here %s ; failed solves %d ; damped solves (R7) %d ; %.0f s'
                % (cs['n_grid_solved'], cs['n_grid'], [(round(q['n'], 5), round(q['Mt'], 3), q['consistent'])
                                                      for q in cs['roots']], len(cs['rejected']), cs['above_range'],
                   cp['rule_fires'], len(cs['failed_solves']), len(cs['damped_solves']), cs['wall_s']))
            say_coverage(cs['coverage'])
        except Exception as ex:
            cp['exception'] = str(ex)[:300]
            cp['traceback'] = traceback.format_exc()[-3000:]
            say('  CODE FAILURE in the census (INCONCLUSIVE unless repaired as a deviation): %s' % ex)
        res['points'].append(cp)
        MJ.checkpoint_append(ctx, NAME, cp)
    res['seconds'] = round(time.time() - T0, 1)
    MJ.save(ctx, NAME, res)


# ================================================================================================================
# plan: the schedule's state (a driver's aid; no label depends on it)
# ================================================================================================================
def job_plan():
    sc = schedule_state(True, ctx['prefix'], CTRL_OK)
    say_state(sc)
    MJ.save(ctx, NAME, dict(state=sc['state'], cells=sc['cells'], mismatch=sc['mismatch'],
                            stage2_other_bstar=sc['stage2_other_bstar'], seconds=round(time.time() - T0, 1)))


# ================================================================================================================
# collect: the label, the qualifiers, the ladder, RV-c-light, the verdict line
# ================================================================================================================
def fmt_iv(ivs):
    return [(round(iv['lo'], 3), round(iv['hi'], 3), iv['lo_reason'], iv['hi_reason']) for iv in ivs]


def fmt_roots(roots):
    return [(round(q['logk'], 3), q['source'], round(q['n'], 4), round(q['Mt'], 3), q['consistent'], q.get('failing'))
            for q in roots]


def fmt_strain(rows):
    """Q7's rows: (log10 k, source, n, M_t, consistent, failing, f(k_tr), f(k_tr)/sqrt(4 pi), min c_Phi1)."""
    return [(round(q['logk'], 3), q['source'], round(q['n'], 4), round(q['Mt'], 3), q['consistent'], q.get('failing'),
             round(q['f_ktr'], 3) if q['f_ktr'] is not None else None,
             round(q['f_over_sqrt4pi'], 3) if q['f_over_sqrt4pi'] is not None else None,
             ('%.2e' % q['c_Phi1_min']) if q['c_Phi1_min'] is not None else None) for q in rows]


def light_records(cur):
    """The light-direction records along a curve: the minimum of the light-direction tree quartic, the X_L directions'
    own minimum and their ratio (m6), Q4's phi_d mass^2."""
    rows = []
    for r in [cur['anchor']] + list(cur['points'].values()):
        mj = r.get('mj') if S.status_of(r) == 'fit' else None
        if mj and mj.get('PS_min_lam_light_tree') is not None:
            rows.append(dict(logk=r.get('logk'), light_min=mj['PS_min_lam_light_tree'],
                             light_min_log10mu=mj.get('PS_min_lam_light_tree_log10mu'), XL_min=mj.get('PS_min_XL'),
                             ratio=mj.get('light_dip_over_XL_min'), phid=mj.get('phid_m2_over_mR2'),
                             kappa_pos=mj.get('kappa_H_phid_positive')))
    return rows


def summarise(key, cur, census=None):
    summ = S.member_summary(cur, CTRL_OK, cur.get('grid'), census, MJ.DPRIME_KILL)
    out = dict(key=key, spec=cur['curve'], run=cur.get('run'), label=summ['label'], label_reason=summ['label_reason'],
               target=MJ.has_target_summary(summ), W_exp=summ['W_exp'], W_kill=summ['W_kill'], miss=summ['miss'],
               Mt_min=summ['Mt_min'], n_range=summ['n_range_consistent'], anchor=summ['anchor'],
               counts=summ['counts'], kill_roots=MJ.kill_roots_of(summ), tp_only=MJ.trans_planckian_only(summ),
               code_failures=MJ.curve_code_failure(cur), light=light_records(cur),
               item2_light_unmatched=cur.get('item2_light_unmatched'), source_sha256=cur.get('source_sha256'))
    hdr('%s: %s ; curve run %s%s' % (key, cur['curve']['role'], cur.get('run'), ' -- with its census' if census else ''))
    for p in summ['curve']:
        r = S.entry_of(cur, p['logk'])
        cv = p.get('coverage')
        cs_txt = '' if p['census'] is None else ('  census: CODE FAILURE' if p['census'] == 'exception' else
                                                 '  census: %d/%s solved, %s' % (cv['n_solved'], cv['n_grid'],
                                                                                'explored' if cv['explored'] else
                                                                                'UNEXPLORED'))
        say('  ' + P.fmt(r) + '  [%s%s]' % (p['status'], '' if p['grid_point'] else ', anchor') + cs_txt)
    say('  target %s ; W_exp %s ; kill window %s ; miss %s ; M_t,min %s ; label %s (%s)'
        % (out['target'], fmt_iv(summ['W_exp']), fmt_iv(summ['W_kill']),
           ('%+.4f' % summ['miss']) if summ['miss'] is not None else 'n/a', summ['Mt_min'], summ['label'],
           summ['label_reason']))
    say('  kill-window roots with their failing conditions: %s' % (fmt_roots(out['kill_roots']) or 'none'))
    return out, summ


def job_collect():
    k12 = CTRL.get('controls', {}).get('K12', {})
    say('controls (run %d): all pass = %s ; K12 (the theta = 0 baseline with Sigma): %s'
        % (ctx['run'], CTRL_OK, k12.get('status')))
    read = [('msj_controls_run%d.json' % ctx['run'], CTRL)]
    incomplete, deviations = [], []
    sc = schedule_state(True, ctx['prefix'], CTRL_OK)
    say_state(sc)
    st = sc['state']
    if sc['mismatch']:
        incomplete.append('records not following the schedule: %s' % sc['mismatch'])
    if not st['stage1_complete']:
        incomplete.append('stage 1: %s' % st['next_jobs'])
    maps = {}
    for k in MJ.MAP_KEYS:
        if k in sc['maps']:
            read.append(('msj_curve_%s.json' % k, sc['maps'][k]))
            maps[k] = summarise(k, sc['maps'][k])[0]
    cells = sc['cells']
    s2 = {}
    for k, cur in sc['stage2'].items():
        read.append(('msj_curve_%s.json' % k, cur))
        s2[k] = summarise(k, cur)[0]
    if st['stage2_keys'] is not None and not st['stage2_complete']:
        incomplete.append('stage-2 curves %s' % [k for k in st['stage2_keys'] if k not in sc['stage2']])
    census_labels, census_kill, census_out, census_summ = None, [], {}, {}
    if st['census_required']:                     # FAIL and INCONCLUSIVE paths (referee r3's m2)
        labs = {}
        for cell in st['census_cells'] or []:
            cinfo = sc['census'].get(cell) or dict(records=[], merged=None)
            for nm, r in cinfo['records']:
                read.append((nm, r))
                if r.get('resumed'):
                    deviations.append('%s (run %s): %s' % (nm, r.get('run'), r['resumed']['note']))
            if not st['census_complete'].get(cell):
                incomplete.append('stage 1b: the census of %s' % cell)
                continue
            out, summ = summarise('%s with its census' % cell, sc['maps'][cell], cinfo['merged'])
            labs[cell] = summ['label']
            census_kill += out['kill_roots']
            census_out[cell] = out
            census_summ[cell] = summ
        if st['census_cells'] and len(labs) == len(st['census_cells']):
            census_labels = labs
    # round 2's C1: every cell's outcome from its curve, or with its census where one exists (the map counts, Q1, Q2, Q6);
    # referee r3's m1: a code failure in the curve or in any census point voids the cell's outcome (rule 0.2.6)
    cells_final = []
    for c in cells:
        k = c['key']
        if k in census_summ:
            cells_final.append(MJ.census_cell_info(k, sc['maps'][k], census_summ[k]))
        else:
            cells_final.append(c)
    bstar = st['bstar']
    reading = [k for k in MJ.READING_VARIANTS if k in s2 and s2[k]['target']]            # round 2's M3
    g0 = s2.get('G0')
    lab = MJ.joint_label(cells_final, census_labels, census_kill, (g0['target'] if g0 else None), CTRL_OK, reading) \
        if st['stage1_complete'] else dict(label=None, reason='INCOMPLETE: stage 1', qualifiers={}, via=None,
                                           stand_in_limited=None, baseline=None, reading_conditional=None)
    label, why = lab['label'], lab['reason']
    if incomplete and not MJ.DRY:
        label, why = None, 'INCOMPLETE: %s' % incomplete
    # the qualifiers
    q = dict(lab['qualifiers'])
    q['Q3'] = {k: (s2[k]['target'] if k in s2 else None) for k in MJ.READING_VARIANTS}
    q4 = dict(cells={})                       # round 2's m1: Q4 at every target cell (curve or census), and at B*
    for c in cells_final:
        if c['outcome'] is not True:
            continue
        k = c['key']
        if c.get('target_source') == 'census':
            croots = [dict(r, logk=cp['logk']) for cp in (sc['census'][k]['merged'] or {}).get('points', [])
                      if not cp.get('exception') for r in ((cp.get('scan') or {}).get('roots') or [])]
            q4['cells'][k] = dict(MJ.q4_census(croots), source='census')
        else:
            q4['cells'][k] = dict(MJ.q4_phid(sc['maps'][k], sc['summaries'][k], 'pass'), source='curve')
    if bstar in sc['maps']:
        q4['bstar'] = MJ.q4_phid(sc['maps'][bstar], sc['summaries'][bstar], st['path'])
    q['Q4'] = q4
    q['Q5'] = lab.get('stand_in_limited')
    # Q7 (recorded; no label effect): the stand-in strain -- f(k_tr), f(k_tr)/sqrt(4 pi) and min c_Phi1 -- at every map
    # cell's closest root, at B*'s window fits or closest roots (PASS path), at every censused cell's kill-window roots
    # (FAIL and INCONCLUSIVE paths)
    q7 = dict(cells={k: MJ.q7_closest(MJ.strain_roots(sc['maps'][k])) for k in MJ.MAP_KEYS if k in sc['maps']})
    if st['path'] == 'pass' and bstar in sc['maps']:
        q7['bstar'] = MJ.q7_window(sc['summaries'][bstar], MJ.strain_roots(sc['maps'][bstar]))
    if st['census_required']:
        q7['census'] = {cell: MJ.q7_kill(MJ.strain_roots(sc['maps'][cell], cinfo['merged']))
                        for cell, cinfo in sc['census'].items() if (st['census_complete'] or {}).get(cell)}
    q['Q7'] = q7
    ladder = None
    if st['path'] == 'pass' and bstar in maps:
        ladder = MJ.ladder_coverage(dict([('s_min', maps[bstar]['target'])] +
                                         [(k, s2[k]['target'] if k in s2 else None) for k, _, _, _ in MJ.LADDER]))
        ladder['T_M3_record'] = dict(MJ.LADDER_TM3)
    failpath = {k: s2[k]['target'] for k in ('G1', 'G2') if k in s2} if st['path'] != 'pass' else None
    # RV-c-light: only for the f_L = f map cells and VMPP-light (m6)
    rv = {}
    for k in [c for c in MJ.MAP_KEYS if MJ.MAP[c]['fl'] == 'f' and c in sc['maps']] + \
            (['VMPP-light'] if 'VMPP-light' in sc['stage2'] else []):
        cur = sc['maps'].get(k) or sc['stage2'][k]
        rc, unknown = MJ.rv_light_curve(cur)
        sm = S.member_summary(rc, CTRL_OK, rc.get('grid'), None, MJ.DPRIME_KILL)
        rv[k] = dict(target=MJ.has_target_summary(sm), label=sm['label'], records_without_flag=unknown)
    dips = {k: [(round(r['logk'], 3) if r['logk'] is not None else None, r['light_min'], r['XL_min'], r['ratio'])
                for r in maps[k]['light']] for k in maps if MJ.MAP[k]['fl'] == 'zero'}
    # G0 against M-Sigma (M2's verdict line)
    g0line = None
    if g0:
        msc = MJ.read_record('results/msig_curve_central_run1.json')
        with MJ.msigma_cap():
            ms = S.member_summary(msc, True, msc.get('grid'), None, MJ.DPRIME_KILL)
        g0rec = sc['stage2']['G0']
        g0line = dict(G0_target=g0['target'], G0_W_exp=fmt_iv(g0['W_exp']), G0_Mt_min=g0['Mt_min'],
                      msigma_W_exp=fmt_iv(ms['W_exp']), msigma_Mt_min=ms['Mt_min'],
                      per_point=(MJ.compare_summary(g0rec['against_msigma']) if g0rec.get('against_msigma') else
                                 g0rec.get('against_msigma_error', 'not computed (dry: Sigma removed)')))
    own = ctx['source_sha256'].get('msj_common.py')
    own_run = ctx['source_sha256'].get('msj_run.py')
    mix = []
    for nm, rec in read:
        src = rec.get('source_sha256', {})
        if src.get('msj_common.py') != own:
            mix.append('%s: msj_common.py %s' % (nm, str(src.get('msj_common.py'))[:12]))
        if 'msj_run.py' in src and src.get('msj_run.py') != own_run:
            mix.append('%s: msj_run.py %s' % (nm, str(src.get('msj_run.py'))[:12]))
    if mix:
        deviations.append('records made by other code than collect: %s' % mix)
    runs = sorted({rec.get('run') for nm, rec in read[1:]}, key=lambda x: (x is None, x))
    if len(runs) > 1:                             # rule 0.2.6, referee r3's m3: jobs rerun under a new run number
        deviations.append('the job records come from the runs %s (jobs rerun or resumed under a new run number, rule '
                          '0.2.6): %s' % (runs, {nm: rec.get('run') for nm, rec in read[1:]}))
    qual = []
    if label and label.startswith('JOINT-PASS') and q.get('Q6', {}).get('all_targets_trans_planckian'):
        qual.append('trans-Planckian')
    if label and label.startswith('JOINT-FAIL') and q.get('Q5'):
        qual.append('stand-in-limited')
    if label and label.startswith('JOINT-FAIL') and lab.get('reading_conditional'):
        qual.append('reading-conditional: %s' % ', '.join(lab['reading_conditional']))
    shown = label + ''.join(' (%s)' % x for x in qual) if label else None
    hdr('VERDICT (frozen rules): %s -- %s%s%s' % (shown, why, (' [%s]' % lab['via']) if lab.get('via') else '',
                                                   ('  [DRY%s: incomplete: %s]' % (
                                                       ', path forced to %s' % st['forced'] if st['forced'] else '',
                                                       incomplete)) if MJ.DRY else ''))
    say('  the map counts and Q1 from each cell\'s curve-or-census outcome (round 2\'s C1; a lower bound where a cell '
        'has no census): targets at %s' % ['%s (%s)' % (c['key'], c['target_source']) for c in cells_final
                                          if c['outcome'] is True])
    say('  Q1 map robustness (kappa_H with a target / by a census / without / code failure / lower bound, per f_L '
        'reading): %s' % q.get('Q1'))
    say('  Q2 truncation: %s' % q.get('Q2'))
    say('  Q3 at B* = %s: %s' % (bstar, ', '.join('%s %s' % (k, q['Q3'][k]) for k in MJ.READING_VARIANTS)))
    say('  Q4 the phi_d diagonal mass^2 at every target cell (round 2\'s m1): %s ; at B* (%s): %s'
        % ({k: (v['source'], v['sign'], v['kappa_H_positive_range']) for k, v in q4['cells'].items()},
           'its window' if st['path'] == 'pass' else 'its closest roots', q4.get('bstar')))
    say('  Q5 stand-in-limited: %s ; the kill-window roots of the censused cells: %s'
        % (q.get('Q5'), fmt_roots(census_kill) or 'none'))
    say('  reading-conditional (round 2\'s M3; V050, VM3, Vmix, VMPP-light with a curve target at B*): %s'
        % (reading or 'none'))
    say('  Q6 trans-Planckian targets: %s' % q.get('Q6'))
    say('  Q7 stand-in strain (recorded, no label effect; rows: log10 k, source, n, M_t, consistent, failing, f(k_tr), '
        'f(k_tr)/sqrt(4 pi), min c_Phi1): every map cell\'s closest root %s'
        % {k: fmt_strain(v) for k, v in q7['cells'].items()})
    if 'bstar' in q7:
        say('    at B* = %s (its window fits, or its closest roots): %s' % (bstar, fmt_strain(q7['bstar'])))
    if 'census' in q7:
        say('    at the censused cells (their kill-window roots): %s'
            % {k: fmt_strain(v) for k, v in q7['census'].items()})
    say('  per map cell, the kill-window roots and their failing conditions: %s'
        % {k: fmt_roots(v['kill_roots']) for k, v in maps.items()})
    say('  the theta = 0 baseline G0 (M2): %s' % g0line)
    if ladder:
        say('  the ladder at B* (a ladder, not a bisection): the rungs\' outcomes %s ; the largest rung with a target %s '
            '(sin^2 %s) ; option 1\'s strict passes at or below it: H1 %s, H2 %s -- an extrapolation to untested passes, '
            'which have their own textures and targets, and conditional on the (3,3) reading (each rung\'s T_M3, record '
            'only: %s)'
            % (ladder['rungs'], ladder['largest_with_target'], ladder['largest_s2'], ladder['counts']['H1'],
               ladder['counts']['H2'], ladder['T_M3_record']))
    if failpath is not None:
        say('  FAIL path at B*: G1 (0.05, target %.6f eV) %s ; G2 (0.10, target %.6f eV) %s'
            % (MJ.target_interp(0.05), failpath.get('G1'), MJ.target_interp(0.10), failpath.get('G2')))
    say('  RV-c-light (f_L = f cells and VMPP-light only): %s' % rv)
    say('  f_L = 0 cells, the light-direction dip against the X_L directions\' own minimum (logk, light min, X_L min, '
        'ratio): %s' % dips)
    for d in deviations:
        say('  DEVIATION: %s' % d)
    say('  declared inputs (sec. 0.4): the one-sided vacuum (D-parity soft splitting keeping chi heavy; M_H free, set by '
        'the splitting: the map), the doublet ordering (phi_u light), the inert triplet sector, and theta as a free '
        'parameter (mu_Phi): the vacuum structure is not supplied by the multiple-point boundary (T2)')
    say('  caveats (sec. 0.3): C-r, C-q, C-2L (M-Sigma\'s); C-qL (the X_L directions and the light direction unbounded '
        'below in the truncated model with f_L = 0); C-k (with option 1\'s kappa_T mixing k up to 3: the kappa_H values '
        'triple, a concern of V6-L\'s own points: the tested passes come from kappa_T = 0 cards); C-thr (the '
        'single-threshold matching at m_R omits the running between m_R and M_H); C-II (the target is T_33, the '
        'third-family type-I share; V050 and VM3, the heaviest-RH-neutrino reading, are recorded); C-T0 (T0\'s n = 1 against '
        'n* ~ 1.3-1.7, a separate open question; T_33(n) recorded); '
        'C-MPP (Q stays on Phi\'s quartic; VMPP-light recorded)')
    res = dict(controls_ok=CTRL_OK, controls_run=CTRL.get('run'), K12_status=k12.get('status'), schedule=st,
               cells=cells, cells_final=cells_final, maps=maps, stage2=s2, census=census_out, census_labels=census_labels,
               label=label, label_shown=shown, reason=why, via=lab.get('via'), baseline=lab.get('baseline'),
               reading_conditional=lab.get('reading_conditional'), qualifiers=q,
               ladder=ladder, fail_path=failpath, rv_c_light=rv, light_dips_fL0=dips, G0_line=g0line,
               incomplete=incomplete, deviations=deviations, source_mix=mix, seconds=round(time.time() - T0, 1))
    MJ.save(ctx, NAME, res)


if JOB == 'curve':
    job_curve(KEY)
elif JOB == 'census':
    job_census(CELL, PART)
elif JOB == 'plan':
    job_plan()
else:
    job_collect()
say('done in %.0f s' % (time.time() - T0))
