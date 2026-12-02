"""typr_run.py -- the runs of Test Y-PR (protocol sections 3-4; RESULTS_2026-11-29_testYPR_parity_yukawa.md).

An edited copy of Test Y's ty_run.py. The model is ModelPR (P-Y-R; typr_common). Order: K-0/K-1/K-2 re-run and the
controls record read (K-3, K-PR); the primary searches (V2-PR, NO and IO, seed sets A and B, and C where 3.2 asks for
it); the profiles of every allowed ordering, their verification and the decision of section 4; the SF jobs; the
variants; the power controls (section 4.6). V1 is not run (protocol sec. 1.4: no CP source, POOR analytically).
Writes ty_pr_run_runN_output.txt, ty_pr_run_runN.json and ty_pr_run_runN_checkpoint.jsonl.

Dry-run switches (only with TY_DRY=1, which requires TY_DEV_SYN=1): TY_DEV_SYN=1 replaces every job's data values by
the observables of a planted P-Y-R point (seed 777 for NO, 778 for IO; the job's own relative errors); TY_DEV_FAST=1
shrinks the budgets and grids for plumbing.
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
import typr_common as P  # noqa: E402
import typr_controls as C  # noqa: E402
import numpy as np  # noqa: E402

BASE = dict(form='V2', nufit='SK', floors='primary', mu=T.MR, two_loop=True, model={})
BRANCHES = {'m': -1.0, 'p': 1.0}      # s_II: the type-II sign, physical with real VEV ratios (protocol sec. 1.1, 4.2)
CELLS = [('NO', 'm'), ('IO', 'm'), ('NO', 'p'), ('IO', 'p')]
PRIMARY_SEEDS = {('NO', 'm'): (8101, 8201, 8301), ('IO', 'm'): (8102, 8202, 8302),
                 ('NO', 'p'): (8111, 8211, 8311), ('IO', 'p'): (8112, 8212, 8312)}
SF_SEEDS = {'NO': (8401, 8402), 'IO': (8501, 8502)}
VARIANTS = [
    # sec. 4.4: reported, cannot change the verdict (variant budget, one seed set); run in the s_II branch of the best
    # primary cell (sec. 4.4), or s_II = -1 if no cell passes
    dict(id='N-noSK-NO', ordering='NO', nufit='noSK', seed=8601),
    dict(id='N-noSK-IO', ordering='IO', nufit='noSK', seed=8602),
    dict(id='F1-NO', ordering='NO', floors='tight', seed=8603),
    dict(id='F1-IO', ordering='IO', floors='tight', seed=8604),
    dict(id='TI-NO', ordering='NO', model=dict(typeII=False), seed=8605),
    dict(id='TI-IO', ordering='IO', model=dict(typeII=False), seed=8606),
    dict(id='TW-NO', ordering='NO', model=dict(vt_band=T.VT_WIDE), seed=8607),
    dict(id='SW-NO', ordering='NO', model=dict(sumrule=False, vmax_factor=3.0), seed=8608),
    dict(id='MS3-NO', ordering='NO', mu=3.0 * T.MR, seed=8611),
    dict(id='MSd3-NO', ordering='NO', mu=T.MR / 3.0, seed=8612),
    dict(id='L1-NO', ordering='NO', two_loop=False, seed=8613),
]
# sec. 4.6: power controls -- charged-fermion data made wrong on purpose; run in the best primary cell (ordering and
# branch), primary budget, seed sets A and B; a control counts as POOR only if both seed sets are POOR
POWER = [
    dict(id='PW-ms05', data_mod={'s': ('scale', 0.5)}, seeds=(8701, 8711)),
    dict(id='PW-ms2', data_mod={'s': ('scale', 2.0)}, seeds=(8702, 8712)),
    dict(id='PW-mmu15', data_mod={'mu': ('scale', 1.5)}, seeds=(8703, 8713)),
    dict(id='PW-me2', data_mod={'e': ('scale', 2.0)}, seeds=(8704, 8714)),
    dict(id='PW-s13x2', data_mod={'ckm_s13': ('scale', 2.0)}, seeds=(8705, 8715)),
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
    if j.get('data_mod'):
        data = dict(data, vals=data['vals'].copy(), sig=data['sig'].copy(), data_mod=j['data_mod'])
        for k, (how, v) in j['data_mod'].items():
            i = T.OBS_NAMES.index(k)
            if how == 'scale':          # masses: value and sigma scaled together (same relative error)
                data['vals'][i] *= v
                data['sig'][i] *= v
            else:                       # 'set': the value replaced, sigma kept
                data['vals'][i] = v
    return data


def job_model(j):
    return T.Model(j['form'], **j['model'])


def run_job(pool, j, ckpt):
    T.hdr('job %s (%s): form %s, ordering %s, NuFIT %s, floors %s, mu %.6e, two-loop %s, model %s, seed %d'
          % (j['id'], j['role'], j['form'], j['ordering'], j['nufit'], j['floors'], j['mu'], j['two_loop'],
             j['model'], j['seed']))
    data = job_data(j)
    model = job_model(j)
    budget = T.BUDGET_PRIMARY if j['role'] in ('primary', 'v1', 'sf', 'power') else T.BUDGET_VARIANT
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


def primary_job(cell, k):
    o, b = cell
    return full(dict(id='P-%s-%s-%s' % (o, b, 'ABC'[k]), role='primary', form='V2', ordering=o,
                     model=dict(sII=BRANCHES[b]), seed=PRIMARY_SEEDS[cell][k]))


def cell_name(cell):
    return '%s/sII%+d' % (cell[0], int(BRANCHES[cell[1]]))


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


def decide(pool, comb, nufit, k3_ok, recs, ckpt, out):
    """Section 4.2 over the four primary cells (ordering x s_II). Orderings carry NuFIT's offsets; the predicted sets are
    unions over every allowed cell, so a prediction must hold in both s_II branches where both are allowed."""
    off = {c: OSC_OFFSET[(nufit, c[0])] for c in CELLS}
    passing = [c for c in CELLS if comb[c]['label'] != 'POOR']
    dec = dict(passing=[cell_name(c) for c in passing], resolved={cell_name(c): comb[c]['resolved'] for c in CELLS})
    if not passing:
        unresolved = [cell_name(c) for c in CELLS if not comb[c]['resolved']]
        dec['label'] = 'SEARCH-UNSTABLE' if unresolved else ('FAIL' if k3_ok else 'SEARCH-LIMITED')
        dec['unresolved'] = unresolved
        return dec
    tot = {c: comb[c]['chi2'] + off[c] for c in passing}
    ref = min(tot.values())
    profs = {}
    for c in passing:
        if tot[c] > ref + DCHI2:
            continue
        T.hdr('profiles: %s (chi2 %.4f, offset %.1f, reference %.4f)' % (cell_name(c), comb[c]['chi2'], off[c], ref))
        cand = [t for r in recs[c] if r['admissible'] for t in r['top'] if t['viol'] <= T.VIOL_MAX]
        cand.sort(key=lambda t: t['chi2'])
        seeds = [np.array(t['x']) for t in cand[:T.PROFILE_BUDGET['n_seeds']]]
        profs[c] = run_profiles(pool, primary_job(c, 0), seeds, ckpt)
        pmin = min([p['chi2'] for name in profs[c] for p in profs[c][name] if p['has_adm']] or [math.inf])
        comb[c]['chi2_min'] = min(comb[c]['chi2'], pmin)
    for c in passing:
        comb[c].setdefault('chi2_min', comb[c]['chi2'])
    tot = {c: comb[c]['chi2_min'] + off[c] for c in passing}
    ref = min(tot.values())
    allowed = [c for c in passing if tot[c] <= ref + DCHI2 and c in profs]
    ords = sorted(set(c[0] for c in allowed))
    dec.update(chi2_ref=ref, chi2_tot={cell_name(c): v for c, v in tot.items()},
               allowed_cells=[cell_name(c) for c in allowed],
               ordering=('BOTH' if len(ords) == 2 else ('NO-ONLY' if ords == ['NO'] else 'IO-ONLY')),
               branches=sorted(set(int(BRANCHES[c[1]]) for c in allowed)),
               best_cell=list(min(allowed, key=lambda c: tot[c])))
    out['profiles'] = {cell_name(c): v for c, v in profs.items()}
    cut_ = {c: ref + DCHI2 - off[c] for c in allowed}
    sets = {c: {name: T.allowed_set(profs[c][name], cut_[c]) for name in GRIDS} for c in allowed}

    def union(name):
        return sorted(set(q for c in allowed for q in sets[c][name]))

    def osc_set():
        return sorted(set(q for c in allowed for q in T.mbb_osc_set(c[0], nufit, sets[c]['logml'], GRIDS['logmbb'])))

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

    base_seeds = {c: [np.array(t['x']) for r in recs[c] if r['admissible'] for t in r['top'][:20]] for c in allowed}
    verified = {}
    for name in ('delta', 'logml', 'logmbb'):
        need = crit(name) or (name == 'logml' and crit('logmbb'))
        if not need:
            continue
        T.hdr('verification (sec. 3.3) of the %s sets, cells %s' % (name, [cell_name(c) for c in allowed]))
        for c in allowed:
            j = primary_job(c, 0)
            vals, passes = T.verify_set(pool, job_model(j), job_data(j), name, GRIDS[name], profs[c][name], cut_[c],
                                        base_seeds[c], seed=j['seed'] * 100)
            sets[c][name] = vals
            verified.setdefault(name, {})[cell_name(c)] = passes
    sharp = {name: crit(name) for name in ('delta', 'logml', 'logmbb')}
    dec.update(sets_by_cell={cell_name(c): v for c, v in sets.items()}, sets={name: union(name) for name in GRIDS},
               mbb_osc_set=osc_set(), sharp=sharp, verification=verified,
               profile_limited=[name for name in GRIDS if not union(name)])
    lab = 'PASS-SHARP' if any(sharp.values()) else 'PASS-BROAD'
    ext = {}
    mls = {c: (sets[c]['logml'] or [math.log10(comb[c]['best']['best']['m_lightest_low_eV'])]) for c in allowed}
    ext['cosmology_all_excluded'] = all(10 ** q > ML_MAX[c[0]] for c in allowed for q in mls[c])
    dls = {c: (sets[c]['delta'] or [round(comb[c]['best']['best']['delta_pmns_deg'])]) for c in allowed}
    ext['delta_all_outside_3sigma'] = all(not in_delta_range(d, DELTA_3SIGMA[(nufit, c[0])]) for c in allowed
                                          for d in dls[c])
    ext['frac_ml_below_bound'] = {cell_name(c): sum(10 ** q <= ML_MAX[c[0]] for q in mls[c]) / len(mls[c])
                                  for c in allowed}
    ext['frac_delta_inside_3sigma'] = {cell_name(c): sum(in_delta_range(d, DELTA_3SIGMA[(nufit, c[0])])
                                                         for d in dls[c]) / len(dls[c]) for c in allowed}
    if ext['cosmology_all_excluded'] or ext['delta_all_outside_3sigma']:
        lab = 'FAIL-EXTERNAL'
    dec.update(label=lab, external=ext,
               sigma_eV_by_cell={cell_name(c): [C_sigma(10 ** q, c[0]) for q in sets[c]['logml']] for c in allowed})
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
    ctx = T.startup('pr_run', __file__)
    T.say('dry-run switches: TY_DEV_SYN %s, TY_DEV_FAST %s' % (DEV_SYN, DEV_FAST))
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument('--controls-run', type=int, default=1)
    args, _ = ap.parse_known_args(sys.argv[1:])
    cp = T.out_path('ty_pr_controls_run%d.json' % args.controls_run)
    if not cp.exists():
        T.abort('the controls record %s is missing (run typr_controls.py first)' % cp, 4)
    crec = json.loads(cp.read_text(encoding='utf-8'))
    if not crec.get('ok'):
        T.abort('the controls record did not pass', 4)
    same_prefix = crec.get('frozen_prefix_sha256') == ctx['prefix']
    same_code = all(crec.get('source_sha256', {}).get(f) == ctx['source_sha256'].get(f)
                    for f in ('ty_common.py', 'typr_common.py', 'typr_controls.py'))
    if not (same_prefix and same_code):
        if not T.DRY:
            T.abort('the controls record is not under this prefix and this ty_common.py/typr_common.py (K-0, K-3)', 4)
        T.say('DRY RUN: the controls record was written under another prefix or ty_common.py; continuing')
    k3_ok = bool(crec.get('k3_ok'))
    T.say('controls record %s: ok %s, K-3 %s (%s of %s constructed)' % (cp.name, crec['ok'], k3_ok, crec['k3']['n_ok'],
                                                                         crec['k3'].get('n_built', '?')))
    rerun = dict(k0=C.k0_records(), k1=C.k1_running(), k2=C.k2_extraction())
    if not all(v['ok'] for v in rerun.values()):
        T.abort('a re-run control fails', 4)
    ckpt = T.out_path('ty_pr_run_run%d_checkpoint.jsonl' % ctx['run'])
    pool = T.make_pool(T.N_WORKERS)
    out = dict(controls_record=cp.name, k3_ok=k3_ok, rerun_controls={k: v['ok'] for k, v in rerun.items()}, jobs={})
    try:
        recs = {}
        for c in CELLS:
            recs[c] = []
            for k in (0, 1):
                j = primary_job(c, k)
                out['jobs'][j['id']] = r = run_job(pool, j, ckpt)
                recs[c].append(r)
            a, b = recs[c]
            if a['label'] == 'POOR' and b['label'] == 'POOR' and abs(a['chi2'] - b['chi2']) > SPREAD_C:
                j = primary_job(c, 2)
                T.say('  seed sets A and B are both POOR and differ by %.2f > %.0f: seed set C'
                      % (abs(a['chi2'] - b['chi2']), SPREAD_C))
                out['jobs'][j['id']] = r = run_job(pool, j, ckpt)
                recs[c].append(r)
        comb = {c: combine(recs[c]) for c in CELLS}
        dec = decide(pool, comb, 'SK', k3_ok, recs, ckpt, out)
        T.hdr('decision: %s' % json.dumps(T._jsonable({k: v for k, v in dec.items() if k != 'verification'})))
        out['decision'] = dec
        out['combined'] = {cell_name(c): {k: v for k, v in comb[c].items() if k != 'best'} for c in CELLS}
        best = tuple(dec['best_cell']) if dec.get('best_cell') else None
        sII_v = BRANCHES[best[1]] if best else -1.0
        for o in ('NO', 'IO'):
            for k, sd in enumerate(SF_SEEDS[o]):
                j = full(dict(id='SF-%s-%s' % (o, 'AB'[k]), role='sf', ordering=o,
                              model=dict(scales='free', sII=sII_v), seed=sd))
                out['jobs'][j['id']] = run_job(pool, j, ckpt)
        for job in VARIANTS:
            j = full(job)
            j['model'] = dict(job.get('model', {}), sII=sII_v)
            out['jobs'][j['id']] = run_job(pool, j, ckpt)
        power = {}
        if best is not None:
            for pj in POWER:
                rs = []
                for k, sd in enumerate(pj['seeds']):
                    j = full(dict(id='%s-%s-%s' % (pj['id'], cell_name(best).replace('/', '-'), 'AB'[k]), role='power',
                                  ordering=best[0], model=dict(sII=BRANCHES[best[1]]), data_mod=pj['data_mod'],
                                  seed=sd))
                    out['jobs'][j['id']] = r = run_job(pool, j, ckpt)
                    rs.append(r)
                lab_pw = 'POOR' if all(r['label'] == 'POOR' for r in rs) else min(
                    (r for r in rs if r['label'] != 'POOR'), key=lambda r: r['chi2'])['label']
                power[pj['id']] = dict(label=lab_pw, chi2s=[r['chi2'] for r in rs])
        out['pool'] = dict(restarts=pool.restarts, failed_tasks=pool.failed_tasks)
    finally:
        if pool is not None:
            pool.shutdown()
    lab = dec['label'] + ((' (%s; s_II %s)' % (dec['ordering'], dec['branches'])) if dec.get('ordering') else '')
    n_fit = sum(1 for v in power.values() if v['label'] != 'POOR')
    low_power = bool(power) and n_fit == len(power)
    out['power'] = dict(controls=power, n_fit=n_fit, n=len(power), low_power=low_power)
    if low_power:
        lab += ' [LOW-POWER]'
    out['verdict'] = lab
    T.hdr('TEST Y-PR VERDICT (primary: V2 P-Y-R at the programme scales, both s_II branches): %s' % lab)
    T.say('  power controls (sec. 4.6): %d of %d wrong-data controls fit (non-POOR): %s'
          % (n_fit, len(power), {k: v['label'] for k, v in power.items()}))
    for c in CELLS:
        cc = out['combined'][cell_name(c)]
        T.say('  %s: label %s, chi2 %.4f, seed sets %s%s%s' % (cell_name(c), cc['label'], cc['chi2'], cc['chi2s'],
                                                              ' LABELS-DIFFER' if cc['labels_differ'] else '',
                                                              '' if cc['resolved'] else ' UNRESOLVED'))
    T.say('  variants (s_II %+d): ' % int(sII_v) + '; '.join('%s %s (chi2 %.3f)' % (k, r['label'], r['chi2'])
                                                            for k, r in out['jobs'].items()
                                                            if r['job']['role'] in ('variant', 'sf')))
    T.say('  S2-CAPPED jobs: %s' % ([k for k, r in out['jobs'].items() if r.get('s2_capped')] or 'none'))
    T.say('  worker pool: %d restarts, %d failed tasks' % (out['pool']['restarts'], out['pool']['failed_tasks']))
    T.save(ctx, out)
