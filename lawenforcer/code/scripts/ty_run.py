"""ty_run.py -- the runs of Test Y (protocol sections 3-4; RESULTS_2026-10-11_testY_declared_yukawa.md).

Order: K-0/K-1/K-2 re-run and the controls record read (K-3); the primary searches (V2, NO and IO, seed sets A and B,
and C where 3.2 asks for it); V1 likewise; the profiles of every allowed ordering, their verification and the decision
of section 4; the variants. Writes ty_run_runN_output.txt, ty_run_runN.json and a per-job checkpoint
ty_run_runN_checkpoint.jsonl.

Dry-run switches (only with TY_DRY=1, and a dry run requires TY_DEV_SYN=1; protocol sec. 0.4): TY_DEV_SYN=1 replaces
every job's data values by the observables of a planted V2 point (seed 777 for NO, 778 for IO; the job's own relative
errors), so the pipeline runs without touching the real data; TY_DEV_FAST=1 shrinks the budgets and grids for plumbing.
"""
import os
import sys
import json
import math
import time
import argparse
import pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ty_common as T  # noqa: E402
import ty_controls as C  # noqa: E402
import numpy as np  # noqa: E402

BASE = dict(form='V2', nufit='SK', floors='primary', mu=T.MR, two_loop=True, model={})
PRIMARY_SEEDS = {('V2', 'NO'): (1101, 2101, 7101), ('V2', 'IO'): (1201, 2201, 7201),
                 ('V1', 'NO'): (3101, 4101, 7301), ('V1', 'IO'): (3201, 4201, 7401)}
SF_SEEDS = {'NO': (5901, 5902), 'IO': (6001, 6002)}
VARIANTS = [
    # sec. 4.4: reported, cannot change the verdict (variant budget, one seed set)
    dict(id='N-noSK-NO', ordering='NO', nufit='noSK', seed=5101),
    dict(id='N-noSK-IO', ordering='IO', nufit='noSK', seed=5201),
    dict(id='F1-NO', ordering='NO', floors='tight', seed=5301),
    dict(id='F1-IO', ordering='IO', floors='tight', seed=5401),
    dict(id='TI-NO', ordering='NO', model=dict(typeII=False), seed=5501),
    dict(id='TI-IO', ordering='IO', model=dict(typeII=False), seed=5601),
    dict(id='TW-NO', ordering='NO', model=dict(vt_band=T.VT_WIDE), seed=5701),
    dict(id='SW-NO', ordering='NO', model=dict(sumrule=False, vmax_factor=3.0), seed=5801),
    dict(id='R-NO', ordering='NO', model=dict(real_vev=True, sII=-1.0), seed=6101),
    dict(id='Rp-NO', ordering='NO', model=dict(real_vev=True, sII=1.0), seed=6201),
    dict(id='MS3-NO', ordering='NO', mu=3.0 * T.MR, seed=6301),
    dict(id='MSd3-NO', ordering='NO', mu=T.MR / 3.0, seed=6401),
    dict(id='L1-NO', ordering='NO', two_loop=False, seed=6501),
    # K-4 literature anchor (reported): the Ohlsson-Pernow minimal model's setting, V1, free scales, type I only
    dict(id='K4-V1-SF-TI-NO', role='anchor', form='V1', ordering='NO', model=dict(scales='free', typeII=False),
         seed=6601),
]
GRIDS = dict(delta=np.arange(0.0, 360.0, 10.0), logml=np.arange(-4.0, -0.49, 0.25), logmbb=np.arange(-4.0, -0.49, 0.25))
DCHI2 = 4.0
SPREAD_C = 4.0
# NuFIT 6.0 Table 1 (arXiv:2410.05380): chi2 offset of each ordering, and the 3-sigma delta_CP ranges (degrees)
OSC_OFFSET = {('SK', 'NO'): 0.0, ('SK', 'IO'): 6.1, ('noSK', 'NO'): 0.6, ('noSK', 'IO'): 0.0}
DELTA_3SIGMA = {('SK', 'NO'): (124.0, 364.0), ('SK', 'IO'): (201.0, 335.0),
                ('noSK', 'NO'): (96.0, 422.0), ('noSK', 'IO'): (201.0, 348.0)}
ML_MAX = {'NO': 0.023, 'IO': 0.024}   # eV: the cosmological bound of Test BAU-S (bau_common ML_MAX; 2503.14744)
DEV_SYN = os.environ.get('TY_DEV_SYN', '') == '1'
DEV_FAST = os.environ.get('TY_DEV_FAST', '') == '1'
if (DEV_SYN or DEV_FAST) and not T.DRY:
    raise SystemExit('ABORT: TY_DEV_SYN / TY_DEV_FAST are dry-run switches (TY_DRY=1 required)')
if T.DRY and not DEV_SYN:
    raise SystemExit('ABORT: a dry run of ty_run.py must use synthetic data (TY_DEV_SYN=1); rule 0.2.5')
if DEV_FAST:
    T.BUDGET_PRIMARY = dict(T.BUDGET_PRIMARY, n_starts=44, rounds2=1, k2=6, p2=4, k3=4, nfev3=1000)
    T.BUDGET_VARIANT = dict(T.BUDGET_VARIANT, n_starts=22, rounds2=1, k2=4, p2=4, k3=3, nfev3=1000)
    T.PROFILE_BUDGET = dict(T.PROFILE_BUDGET, n_seeds=4, n_fresh=2)
    GRIDS = dict(delta=np.arange(0.0, 360.0, 60.0), logml=np.arange(-4.0, -0.49, 1.0),
                 logmbb=np.arange(-4.0, -0.49, 1.0))


def full(job):
    j = dict(BASE)
    j['role'] = 'variant'
    j.update(job)
    return j


def job_data(j):
    fl = T.FLOORS if j['floors'] == 'primary' else T.FLOORS_TIGHT
    data = T.data_at(j['mu'], j['ordering'], j['nufit'], floors=fl, two_loop_yukawa=j['two_loop'])
    if DEV_SYN:
        xp, syn = C.planted(T.Model('V2'), data, 777 if j['ordering'] == 'NO' else 778, j['ordering'])
        data = dict(syn, dev_synthetic=True)
    return data


def job_model(j):
    return T.Model(j['form'], **j['model'])


def run_job(pool, j, ckpt):
    T.hdr('job %s (%s): form %s, ordering %s, NuFIT %s, floors %s, mu %.6e, two-loop %s, model %s, seed %d'
          % (j['id'], j['role'], j['form'], j['ordering'], j['nufit'], j['floors'], j['mu'], j['two_loop'],
             j['model'], j['seed']))
    data = job_data(j)
    model = job_model(j)
    budget = T.BUDGET_PRIMARY if j['role'] in ('primary', 'v1', 'sf') else T.BUDGET_VARIANT
    gs = T.global_search(pool, model, data, budget, seed=j['seed'])
    b = gs['best_admissible']
    rec = dict(job={k: v for k, v in j.items()}, elapsed_s=gs['elapsed_s'], s1_quantiles=gs['s1_quantiles'],
               n_failed_fits=gs['n_failed'], top_total=[(r['chi2'], r['viol']) for r in gs['top'][:10]],
               s2_history=gs['s2_history'], s2_capped=gs['s2_capped'])
    if gs['s2_capped']:
        T.say('  S2-CAPPED: the search reached its maximum number of rounds while still improving (sec. 3.2)')
    if b is None:
        rec.update(label='POOR', admissible=False, chi2=math.inf, max_pull=math.inf, top=[])
        T.say('  no admissible fit -> POOR')
    else:
        s = T.summary(model, b['x'], data)
        rec.update(label=T.fit_label(s['chi2'], s['max_pull']), admissible=True, chi2=s['chi2'],
                   max_pull=s['max_pull'], best=s,
                   top=[dict(chi2=r['chi2'], viol=r['viol'], x=r['x'].tolist()) for r in gs['top_admissible']])
        T.say('  job result (best admissible): chi2 %.4f, max pull %.3f (%s), viol %.2e -> %s'
              % (s['chi2'], s['max_pull'], max(s['pulls'], key=lambda k: abs(s['pulls'][k])), s['viol'], rec['label']))
        T.say('  pulls: ' + ', '.join('%s %+.2f' % (k, v) for k, v in s['pulls'].items()))
        T.say('  at the job result: delta_PMNS %.1f deg, m_lightest %.3e eV, Sigma %.4f eV, m_bb %.3e eV, '
              'M_i %s GeV, threshold estimate %.4f, v126 %.4e GeV in [%.4e, %.4e], v_t %.3e GeV, type-II share %.3f, '
              'Takagi %.1e, basis stability %.1e'
              % (s['delta_pmns_deg'], s['m_lightest_low_eV'], s['sum_mnu_low_eV'], s['mbb_low_eV'],
                 ' '.join('%.3e' % v for v in s['heavy_masses_GeV']), s['threshold_estimate'], s['v126'],
                 s['vwindow'][0], s['vwindow'][1], s['vt'], s['typeII_share'], s['takagi_res'], s['basis_stability']))
    with open(ckpt, 'a', encoding='utf-8', newline='\n') as fh:
        fh.write(json.dumps(T._jsonable(dict(kind='job', **rec))) + '\n')
    return rec


def primary_job(form, ordering, k):
    pre = 'P' if form == 'V2' else 'V1'
    return full(dict(id='%s-%s-%s' % (pre, ordering, 'ABC'[k]), role='primary' if form == 'V2' else 'v1', form=form,
                     ordering=ordering, seed=PRIMARY_SEEDS[(form, ordering)][k]))


def combine(recs):
    """Sec. 3.2: the lowest chi2 over the seed sets counts. Labels that differ flag SEARCH-UNSTABLE (reported). An
    ordering that is POOR and needed seed set C is 'resolved' when its two lowest chi2 lie within 4 of each other."""
    good = [r for r in recs if r['admissible']]
    best = min(good, key=lambda r: r['chi2']) if good else recs[0]
    chis = sorted(r['chi2'] for r in recs)
    resolved = True
    if len(recs) == 3 and best['label'] == 'POOR':
        resolved = bool(chis[1] - chis[0] <= SPREAD_C)
    return dict(best=best, label=best['label'], chi2=best['chi2'], labels_differ=len(set(r['label'] for r in recs)) > 1,
                resolved=resolved, labels={r['job']['id']: r['label'] for r in recs},
                chi2s={r['job']['id']: r['chi2'] for r in recs})


def run_profiles(pool, j, seeds, ckpt):
    data = job_data(j)
    model = job_model(j)
    out = {}
    for name in ('delta', 'logml', 'logmbb'):
        t0 = time.time()
        pr = T.profile(pool, model, data, name, GRIDS[name], seeds, T.PROFILE_BUDGET['n_fresh'], seed=j['seed'] * 100,
                       max_nfev=T.PROFILE_BUDGET['nfev'])
        out[name] = pr
        T.say('  profile %-6s (%s %s): %s  [%.0f s]'
              % (name, j['form'], j['ordering'], ' '.join('%g:%s' % (p['q'], ('%.2f' % p['chi2']) if p['has_adm'] else '-')
                                                         for p in pr), time.time() - t0))
        with open(ckpt, 'a', encoding='utf-8', newline='\n') as fh:
            fh.write(json.dumps(T._jsonable(dict(kind='profile', form=j['form'], ordering=j['ordering'], name=name,
                                                 points=pr))) + '\n')
    return out


def in_delta_range(d, rng):
    lo, hi = rng
    return any(lo <= d + 360.0 * k <= hi for k in (-1, 0, 1))


def decide_form(pool, form, comb, nufit, k3_ok, recs_by_ord, ckpt, out):
    """Section 4.2 for one form. Returns the decision record."""
    off = {o: OSC_OFFSET[(nufit, o)] for o in ('NO', 'IO')}
    passing = [o for o in ('NO', 'IO') if comb[o]['label'] != 'POOR']
    dec = dict(form=form, passing=passing, offsets=off,
               resolved={o: comb[o]['resolved'] for o in ('NO', 'IO')})
    if not passing:
        unresolved = [o for o in ('NO', 'IO') if not comb[o]['resolved']]
        dec['label'] = 'SEARCH-UNSTABLE' if unresolved else ('FAIL' if k3_ok else 'SEARCH-LIMITED')
        dec['unresolved'] = unresolved
        return dec
    tot = {o: comb[o]['chi2'] + off[o] for o in passing}
    ref = min(tot.values())
    profs = {}
    for o in passing:
        if tot[o] > ref + DCHI2:
            continue
        T.hdr('profiles: %s %s (chi2 %.4f, offset %.1f, reference %.4f)' % (form, o, comb[o]['chi2'], off[o], ref))
        cand = [t for r in recs_by_ord[o] if r['admissible'] for t in r['top'] if t['viol'] <= T.VIOL_MAX]
        cand.sort(key=lambda t: t['chi2'])
        seeds = [np.array(t['x']) for t in cand[:T.PROFILE_BUDGET['n_seeds']]]
        profs[o] = run_profiles(pool, primary_job(form, o, 0), seeds, ckpt)
        pmin = min([p['chi2'] for name in profs[o] for p in profs[o][name] if p['has_adm']] or [math.inf])
        comb[o]['chi2_min'] = min(comb[o]['chi2'], pmin)
    for o in passing:
        comb[o].setdefault('chi2_min', comb[o]['chi2'])
    tot = {o: comb[o]['chi2_min'] + off[o] for o in passing}
    ref = min(tot.values())
    allowed = [o for o in passing if tot[o] <= ref + DCHI2 and o in profs]
    dec.update(chi2_ref=ref, chi2_tot=tot, allowed_orderings=allowed,
               ordering=('BOTH' if len(allowed) == 2 else ('NO-ONLY' if allowed == ['NO'] else 'IO-ONLY')))
    out.setdefault('profiles', {})[form] = profs
    cut = {o: ref + DCHI2 - off[o] for o in allowed}
    sets = {o: {name: T.allowed_set(profs[o][name], cut[o]) for name in GRIDS} for o in allowed}

    def union(name):
        return sorted(set(q for o in allowed for q in sets[o][name]))

    def osc_set():
        return sorted(set(q for o in allowed for q in T.mbb_osc_set(o, nufit, sets[o]['logml'], GRIDS['logmbb'])))

    def crit(name):
        u = union(name)
        if not u:
            return False
        if name == 'delta':
            return len(u) <= 12
        inside = min(u) > GRIDS[name][0] + 1e-9 and max(u) < GRIDS[name][-1] - 1e-9
        if name == 'logml':
            return inside and (max(u) - min(u) <= 0.5 + 1e-9)
        return inside and len(u) <= 0.5 * len(osc_set())

    base_seeds = {o: [np.array(t['x']) for r in recs_by_ord[o] if r['admissible'] for t in r['top'][:20]]
                  for o in allowed}
    verified = {}
    for name in ('delta', 'logml', 'logmbb'):
        need = crit(name) or (name == 'logml' and crit('logmbb'))
        if not need:
            continue
        T.hdr('verification (sec. 3.3) of the %s sets of %s, orderings %s' % (name, form, allowed))
        for o in allowed:
            j = primary_job(form, o, 0)
            vals, passes = T.verify_set(pool, job_model(j), job_data(j), name, GRIDS[name], profs[o][name], cut[o],
                                        base_seeds[o], seed=j['seed'] * 100)
            sets[o][name] = vals
            verified.setdefault(name, {})[o] = passes
    sharp = {name: crit(name) for name in ('delta', 'logml', 'logmbb')}
    dec.update(sets_by_ordering=sets, sets={name: union(name) for name in GRIDS}, mbb_osc_set=osc_set(),
               sharp=sharp, verification=verified,
               profile_limited=[name for name in GRIDS if not union(name)])
    lab = 'PASS-SHARP' if any(sharp.values()) else 'PASS-BROAD'
    # external reading (sec. 4.2): a prediction already excluded by data outside the fit
    ext = {}
    mls = {o: (sets[o]['logml'] or [math.log10(comb[o]['best']['best']['m_lightest_low_eV'])]) for o in allowed}
    ext['cosmology_all_excluded'] = all(10 ** q > ML_MAX[o] for o in allowed for q in mls[o])
    dls = {o: (sets[o]['delta'] or [round(comb[o]['best']['best']['delta_pmns_deg'])]) for o in allowed}
    ext['delta_all_outside_3sigma'] = all(not in_delta_range(d, DELTA_3SIGMA[(nufit, o)]) for o in allowed
                                          for d in dls[o])
    ext['frac_ml_below_bound'] = {o: sum(10 ** q <= ML_MAX[o] for q in mls[o]) / len(mls[o]) for o in allowed}
    ext['frac_delta_inside_3sigma'] = {o: sum(in_delta_range(d, DELTA_3SIGMA[(nufit, o)]) for d in dls[o]) / len(dls[o])
                                       for o in allowed}
    if ext['cosmology_all_excluded'] or ext['delta_all_outside_3sigma']:
        lab = 'FAIL-EXTERNAL'
    dec.update(label=lab, external=ext,
               sigma_eV_by_ordering={o: [C_sigma(10 ** q, o) for q in sets[o]['logml']] for o in allowed})
    return dec


def C_sigma(ml, ordering):
    nf = T.NUFIT[(ordering, 'SK')]
    if ordering == 'NO':
        m = [ml, math.sqrt(ml ** 2 + nf['dm21'][0]), math.sqrt(ml ** 2 + nf['dm3l'][0])]
    else:
        m2 = math.sqrt(ml ** 2 - nf['dm3l'][0])
        m = [math.sqrt(m2 ** 2 - nf['dm21'][0]), m2, ml]
    return sum(m)


if __name__ == '__main__':
    ctx = T.startup('run', __file__)
    T.say('dry-run switches: TY_DEV_SYN %s, TY_DEV_FAST %s' % (DEV_SYN, DEV_FAST))
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument('--controls-run', type=int, default=1)
    args, _ = ap.parse_known_args(sys.argv[1:])
    cp = T.out_path('ty_controls_run%d.json' % args.controls_run)
    if not cp.exists():
        T.abort('the controls record %s is missing (run ty_controls.py first)' % cp, 4)
    crec = json.loads(cp.read_text(encoding='utf-8'))
    if not crec.get('ok'):
        T.abort('the controls record did not pass', 4)
    same_prefix = crec.get('frozen_prefix_sha256') == ctx['prefix']
    same_code = crec.get('source_sha256', {}).get('ty_common.py') == ctx['source_sha256'].get('ty_common.py')
    if not (same_prefix and same_code):
        if not T.DRY:
            T.abort('the controls record is not under this prefix and this ty_common.py (K-0, K-3)', 4)
        T.say('DRY RUN: the controls record was written under another prefix or ty_common.py; continuing')
    k3_ok = bool(crec.get('k3_ok'))
    T.say('controls record %s: ok %s, K-3 %s (%s of %s constructed)' % (cp.name, crec['ok'], k3_ok, crec['k3']['n_ok'],
                                                                         crec['k3'].get('n_built', '?')))
    rerun = dict(k0=C.k0_records(), k1=C.k1_running(), k2=C.k2_extraction())
    if not all(v['ok'] for v in rerun.values()):
        T.abort('a re-run control fails', 4)
    ckpt = T.out_path('ty_run_run%d_checkpoint.jsonl' % ctx['run'])
    pool = T.make_pool(T.N_WORKERS)
    out = dict(controls_record=cp.name, k3_ok=k3_ok, rerun_controls={k: v['ok'] for k, v in rerun.items()}, jobs={})
    try:
        recs = {}
        for form in ('V2', 'V1'):
            for o in ('NO', 'IO'):
                recs[(form, o)] = []
                for k in (0, 1):
                    j = primary_job(form, o, k)
                    out['jobs'][j['id']] = r = run_job(pool, j, ckpt)
                    recs[(form, o)].append(r)
                a, b = recs[(form, o)]
                if a['label'] == 'POOR' and b['label'] == 'POOR' and abs(a['chi2'] - b['chi2']) > SPREAD_C:
                    j = primary_job(form, o, 2)
                    T.say('  seed sets A and B are both POOR and differ by %.2f > %.0f: seed set C'
                          % (abs(a['chi2'] - b['chi2']), SPREAD_C))
                    out['jobs'][j['id']] = r = run_job(pool, j, ckpt)
                    recs[(form, o)].append(r)
        comb = {form: {o: combine(recs[(form, o)]) for o in ('NO', 'IO')} for form in ('V2', 'V1')}
        decisions = {}
        for form in ('V2', 'V1'):
            decisions[form] = decide_form(pool, form, comb[form], 'SK', k3_ok, {o: recs[(form, o)] for o in ('NO', 'IO')},
                                          ckpt, out)
            T.hdr('decision %s: %s' % (form, json.dumps(T._jsonable({k: v for k, v in decisions[form].items()
                                                                       if k != 'verification'}))))
        out['decisions'] = decisions
        out['combined'] = {f: {o: {k: v for k, v in c.items() if k != 'best'} for o, c in d.items()}
                           for f, d in comb.items()}
        for o in ('NO', 'IO'):
            for k, sd in enumerate(SF_SEEDS[o]):
                j = full(dict(id='SF-%s-%s' % (o, 'AB'[k]), role='sf', ordering=o, model=dict(scales='free'), seed=sd))
                out['jobs'][j['id']] = run_job(pool, j, ckpt)
        for job in VARIANTS:
            j = full(job)
            out['jobs'][j['id']] = run_job(pool, j, ckpt)
        out['pool'] = dict(restarts=pool.restarts, failed_tasks=pool.failed_tasks)
    finally:
        if pool is not None:
            pool.shutdown()
    v2 = out['decisions']['V2']
    lab = v2['label'] + ((' (%s)' % v2['ordering']) if v2.get('ordering') else '')
    out['verdict'] = lab
    v1 = out['decisions']['V1']
    T.hdr('TEST Y VERDICT (primary: V2 at the programme scales): %s ; V1: %s%s'
          % (lab, v1['label'], (' (%s)' % v1['ordering']) if v1.get('ordering') else ''))
    for f in ('V2', 'V1'):
        for o in ('NO', 'IO'):
            c = out['combined'][f][o]
            T.say('  %s %s: label %s, chi2 %.4f, seed sets %s%s%s' % (f, o, c['label'], c['chi2'], c['chi2s'],
                                                                      ' LABELS-DIFFER' if c['labels_differ'] else '',
                                                                      '' if c['resolved'] else ' UNRESOLVED'))
    T.say('  variants: ' + '; '.join('%s %s (chi2 %.3f)' % (k, r['label'], r['chi2']) for k, r in out['jobs'].items()
                                     if r['job']['role'] in ('variant', 'anchor', 'sf')))
    T.say('  S2-CAPPED jobs: %s' % ([k for k, r in out['jobs'].items() if r.get('s2_capped')] or 'none'))
    T.say('  worker pool: %d restarts, %d failed tasks' % (out['pool']['restarts'], out['pool']['failed_tasks']))
    T.save(ctx, out)
