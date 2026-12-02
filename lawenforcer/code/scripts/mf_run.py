"""mf_run.py -- the runs of Test MF4 (protocol sec. 3-4). Primary: form W4 without Phi~/Sigma~ couplings, four cells
(NO/IO x s_II = -1/+1), seed sets A/B(/C); profiles of the allowed cells; verification of candidate SHARP sets;
decision (Test Y's rules on union sets); power controls in the best cell; variants. Writes results/mf_run_runN_*.
--dry: synthetic data from a planted MF point (seeds 777 NO / 778 IO); --fast: small budgets and grids (dry only)."""
import sys
import json
import math
import pathlib
import argparse
import multiprocessing as mp
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ty_common as T  # noqa: E402
import mf_common as M  # noqa: E402
import mf_frozen as F  # noqa: E402
import mf_controls as C  # noqa: E402
import numpy as np  # noqa: E402

BR = {'m': -1.0, 'p': 1.0}
CELLS = [('NO', 'm'), ('IO', 'm'), ('NO', 'p'), ('IO', 'p')]
SEEDS = {('NO', 'm'): (5101, 5201, 5301), ('IO', 'm'): (5102, 5202, 5302),
         ('NO', 'p'): (5111, 5211, 5311), ('IO', 'p'): (5112, 5212, 5312)}
GRIDS = dict(delta=list(np.arange(0.0, 360.0, 10.0)), logml=list(np.arange(-4.0, -0.49, 0.25)),
             logmbb=list(np.arange(-4.0, -0.49, 0.25)))
OFFSET = {'NO': 0.0, 'IO': 6.1}
DELTA_3S = {'NO': (124.0, 364.0), 'IO': (201.0, 335.0)}
ML_MAX = {'NO': 0.023, 'IO': 0.024}
DCHI2, SPREAD = 4.0, 4.0
POWER = [('PW-ms05', {'s': ('scale', 0.5)}, (5701, 5711)), ('PW-ms2', {'s': ('scale', 2.0)}, (5702, 5712)),
         ('PW-mmu15', {'mu': ('scale', 1.5)}, (5703, 5713)), ('PW-me2', {'e': ('scale', 2.0)}, (5704, 5714)),
         ('PW-s13x2', {'ckm_s13': ('scale', 2.0)}, (5705, 5715))]
PRIMARY = dict(form='W4', tilde=False)
VARIANTS = [('W4T-NO', 'NO', dict(form='W4', tilde=True), None, 5601),
            ('W4T-IO', 'IO', dict(form='W4', tilde=True), None, 5602),
            ('TI-NO', 'NO', dict(PRIMARY, typeII=False), None, 5603),
            ('TI-IO', 'IO', dict(PRIMARY, typeII=False), None, 5604),
            ('N-noSK-NO', 'NO', dict(PRIMARY), 'noSK', 5607),
            ('THF-NO', 'NO', dict(PRIMARY, thbar0=False), None, 5608),
            ('THF-IO', 'IO', dict(PRIMARY, thbar0=False), None, 5609)]


def get_data(ordering, nufit, dry, mods=None):
    d = T.data_at(T.MR, ordering, nufit)
    if dry:
        p = C.plant(M.ModelMF(**PRIMARY), d, 777 if ordering == 'NO' else 778, ordering)
        d = dict(p[1], dev_synthetic=True)
    if mods:
        d = dict(d, vals=d['vals'].copy(), sig=d['sig'].copy(), data_mod=mods)
        for k, (how, v) in mods.items():
            i = T.OBS_NAMES.index(k)
            d['vals'][i] *= v
            d['sig'][i] *= v
    return d


def job(pool, say, jid, cfg, data, seed, budget):
    say('job %s: cfg %s, ordering %s, seed %d' % (jid, cfg, data['ordering'], seed))
    model = M.ModelMF(**cfg)
    gs = M.search(pool, model, data, seed, budget, log=say)
    b = gs['best_admissible']
    if b is None:
        say('  -> no admissible fit: POOR')
        return dict(id=jid, cfg=cfg, label='POOR', chi2=math.inf, top=[], capped=gs['capped'])
    obs, ext, mm = model.observables(b['x'], data['ordering'])
    R = (obs - data['vals']) / data['sig']
    rk = data['run']['R_kappa']
    info = dict(tau=[float(mm['tau'].real), float(mm['tau'].imag)],
                delta_pmns_deg=float(np.degrees(ext['dpmns'][0])), m_light_eV=(ext['mnu'][0] / rk * 1e9).tolist(),
                mbb_eV=float(ext['mbb'][0] / rk * 1e9), pulls=dict(zip(T.OBS_NAMES, R.tolist())))
    say('  -> chi2 %.4f (%s), max pull %.2f, tau %.4f%+.4fi, delta %.1f deg, m_light %s eV, m_bb %.3e eV%s'
        % (b['chi2'], M.label(b['chi2']), b['max_pull'], info['tau'][0], info['tau'][1], info['delta_pmns_deg'],
           np.array2string(np.array(info['m_light_eV']), precision=3), info['mbb_eV'],
           ' S2-CAPPED' if gs['capped'] else ''))
    return dict(id=jid, cfg=cfg, label=M.label(b['chi2']), chi2=b['chi2'], best=info, capped=gs['capped'],
                top=[dict(chi2=r['chi2'], x=r['x'].tolist()) for r in gs['top']])


def decide(pool, say, comb, recs, data_of, grids, pb, out):
    passing = [c for c in CELLS if comb[c]['label'] != 'POOR']
    dec = dict(passing=['%s/%s' % c for c in passing])
    if not passing:
        unres = [c for c in CELLS if not comb[c]['resolved']]
        dec['label'] = 'SEARCH-UNSTABLE' if unres else ('FAIL' if out['k3_ok'] else 'SEARCH-LIMITED')
        return dec
    tot = {c: comb[c]['chi2'] + OFFSET[c[0]] for c in passing}
    ref = min(tot.values())
    profs = {}
    for c in passing:
        if tot[c] > ref + DCHI2:
            continue
        say('profiles: %s/%s (chi2 %.4f, offset %.1f, ref %.4f)' % (c[0], c[1], comb[c]['chi2'], OFFSET[c[0]], ref))
        model = M.ModelMF(sII=BR[c[1]], **PRIMARY)
        # referee M3: pool the seed sets and take the lowest-chi2 points
        pooled = sorted((t for r in recs[c] for t in r['top']), key=lambda t: t['chi2'])
        seeds = [np.array(t['x']) for t in pooled[:pb['n_seeds']]]
        profs[c] = {}
        for name in ('delta', 'logml', 'logmbb'):
            pr = M.profile(pool, model, data_of(c[0]), name, grids[name], seeds, SEEDS[c][0] * 100,
                           n_fresh=pb['n_fresh'], nfev=pb['nfev'], log=say)
            profs[c][name] = pr
            say('  profile %-6s: %s' % (name, ' '.join('%g:%s' % (p['q'], ('%.2f' % p['chi2']) if p['has_adm'] else '-')
                                                     for p in pr)))
        pmin = min([p['chi2'] for n in profs[c] for p in profs[c][n] if p['has_adm']] or [math.inf])
        comb[c]['chi2_min'] = min(comb[c]['chi2'], pmin)
    for c in passing:
        comb[c].setdefault('chi2_min', comb[c]['chi2'])
    tot = {c: comb[c]['chi2_min'] + OFFSET[c[0]] for c in passing}
    ref = min(tot.values())
    allowed = [c for c in passing if tot[c] <= ref + DCHI2 and c in profs]
    ords = sorted(set(c[0] for c in allowed))
    cut = {c: ref + DCHI2 - OFFSET[c[0]] for c in allowed}
    sets = {c: {n: [p['q'] for p in profs[c][n] if p['has_adm'] and p['chi2'] <= cut[c]] for n in grids}
            for c in allowed}

    def verify(name):
        # Test Y sec. 3.3 (simplified): re-fit every grid value adjacent to the candidate set from all allowed points
        # of all allowed cells and two perturbations each (scales 0.05, 0.3), nfev 1500; repeat until nothing is added
        rng = np.random.default_rng(4242)
        added_x = []
        for c in allowed:
            model = M.ModelMF(sII=BR[c[1]], **PRIMARY)
            while True:
                vals = sets[c][name]
                g = grids[name]
                idx = [g.index(q) for q in vals]
                nb = set()
                for i in idx:
                    for j in (i - 1, i + 1):
                        if name == 'delta':
                            j %= len(g)
                        if 0 <= j < len(g) and g[j] not in vals:
                            nb.add(g[j])
                if not nb:
                    break
                # referee M4: the 40 lowest-chi2 allowed points over all profiles of all allowed cells, plus every
                # point added by verification so far
                cand = sorted(((p['chi2'], p['x']) for cc in allowed for n in grids for p in profs[cc][n]
                               if p['has_adm'] and p['x'] is not None), key=lambda t: t[0])
                # referee (MF4) S3: also every allowed point of the profile being verified (incl. its edges)
                own = [np.array(p['x']) for cc in allowed for p in profs[cc][name] if p['has_adm'] and p['x'] is not None
                       and p['chi2'] <= cut[cc]]
                base = [np.array(xx) for _, xx in cand[:40]] + own + [np.array(xx) for xx in added_x]
                x0s = base + [M.perturb(model, b, rng, s) for b in base for s in (0.05, 0.3)]
                added = False
                for q in sorted(nb):
                    scale = 0.5 if name == 'delta' else 0.005
                    rs = pool.map(M.fit_one, [(model.cfg, data_of(c[0]), x, (name, q, scale), 1500) for x in x0s],
                                  chunksize=4)
                    tol = 2.0 if name == 'delta' else 0.02
                    okr = [r for r in rs if M.admissible(r) and abs((((r['achieved'] - q + 180) % 360) - 180)
                                                                    if name == 'delta' else r['achieved'] - q) <= tol]
                    if okr and min(r['chi2'] for r in okr) <= cut[c]:
                        sets[c][name] = sorted(sets[c][name] + [q])
                        added_x.append(min(okr, key=lambda r: r['chi2'])['x'])
                        added = True
                say('  verification %s %s/%s: neighbours %s, set now %d values' % (name, c[0], c[1], sorted(nb),
                                                                                   len(sets[c][name])))
                if not added:
                    break

    def union(n):
        return sorted(set(q for c in allowed for q in sets[c][n]))

    def osc():
        return sorted(set(q for c in allowed for q in T.mbb_osc_set(c[0], 'SK', sets[c]['logml'], grids['logmbb'])))

    def crit(n):
        u = union(n)
        if not u:
            return False
        if n == 'delta':
            return len(u) <= 12
        inside = min(u) > grids[n][0] + 1e-9 and max(u) < grids[n][-1] - 1e-9
        if n == 'logml':
            return inside and max(u) - min(u) <= 0.5 + 1e-9
        return inside and len(u) <= 0.5 * len(osc())

    for n in ('delta', 'logml', 'logmbb'):
        if crit(n) or (n == 'logml' and crit('logmbb')):
            verify(n)
    sharp = {n: crit(n) for n in grids}
    lab = 'PASS-SHARP' if any(sharp.values()) else 'PASS-BROAD'
    # external reading (Test Y sec. 4.2): an empty set falls back to the cell's best-fit value
    dpairs = [(c, d) for c in allowed for d in (sets[c]['delta'] or [round(comb[c]['best'])])]
    mls = [q for c in allowed for q in sets[c]['logml']]
    ext = dict(cosmo_all_excluded=bool(mls) and all(10 ** q > ML_MAX[c[0]] for c in allowed for q in sets[c]['logml']),
               delta_all_outside=bool(dpairs) and all(
                   not any(DELTA_3S[c[0]][0] <= d + 360 * k <= DELTA_3S[c[0]][1] for k in (-1, 0, 1))
                   for c, d in dpairs))
    if ext['cosmo_all_excluded'] or ext['delta_all_outside']:
        lab = 'FAIL-EXTERNAL'
    dec.update(label=lab, chi2_ref=ref, chi2_tot={'%s/%s' % c: v for c, v in tot.items()},
               allowed=['%s/%s' % c for c in allowed], ordering='BOTH' if len(ords) == 2 else ords[0] + '-ONLY',
               branches=sorted(set(int(BR[c[1]]) for c in allowed)), best_cell=list(min(allowed, key=lambda c: tot[c])),
               sets={n: union(n) for n in grids}, sets_by_cell={'%s/%s' % c: s for c, s in sets.items()},
               osc_set=osc(), sharp=sharp, external=ext)
    out['profiles'] = {'%s/%s' % c: v for c, v in profs.items()}
    return dec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--run', type=int, default=1)
    ap.add_argument('--controls-run', type=int, default=1)
    ap.add_argument('--dry', action='store_true')
    ap.add_argument('--fast', action='store_true')
    args = ap.parse_args()
    if args.fast and not args.dry:
        raise SystemExit('ABORT: --fast is dry-only')
    ctx = F.startup('mf_run', args.run, __file__, dry=args.dry)
    say = ctx['say']
    cp = ctx['out'] / ('mf_controls_run%d.json' % args.controls_run)
    if not cp.exists():
        raise SystemExit('ABORT: controls record %s missing' % cp)
    crec = json.loads(cp.read_text(encoding='utf-8'))
    if not crec.get('ok'):
        raise SystemExit('ABORT: controls did not pass')
    if not args.dry and (crec.get('dry') or crec.get('prefix') != ctx['prefix']
                         or crec.get('source_sha256') != ctx['shas']):
        raise SystemExit('ABORT: controls record not under this prefix and these scripts')
    budget = dict(M.BUDGET, n_starts=150, rounds_max=2, rounds_min=1) if args.fast else M.BUDGET
    vbudget = dict(budget, n_starts=budget['n_starts'] // 2)
    pb = dict(n_seeds=4, n_fresh=2, nfev=300) if args.fast else dict(n_seeds=10, n_fresh=6, nfev=800)
    grids = {k: v[::4] for k, v in GRIDS.items()} if args.fast else GRIDS
    out = dict(k3_ok=bool(crec.get('k3_ok')), controls=cp.name, jobs={})
    datas = {}

    def data_of(o, nufit='SK'):
        if (o, nufit) not in datas:
            datas[(o, nufit)] = get_data(o, nufit, args.dry)
        return datas[(o, nufit)]

    with mp.Pool(F.N_WORKERS) as pool:
        recs = {}
        for c in CELLS:
            recs[c] = []
            for k in (0, 1):
                jid = 'P-%s-%s-%s' % (c[0], c[1], 'AB'[k])
                r = job(pool, say, jid, dict(PRIMARY, sII=BR[c[1]]), data_of(c[0]), SEEDS[c][k], budget)
                out['jobs'][jid] = r
                recs[c].append(r)
            a, b = recs[c]
            if a['label'] == 'POOR' and b['label'] == 'POOR' and abs(a['chi2'] - b['chi2']) > SPREAD:
                jid = 'P-%s-%s-C' % c
                r = job(pool, say, jid, dict(PRIMARY, sII=BR[c[1]]), data_of(c[0]), SEEDS[c][2], budget)
                out['jobs'][jid] = r
                recs[c].append(r)
        comb = {}
        for c in CELLS:
            rs = recs[c]
            best = min(rs, key=lambda r: r['chi2'])
            ch = sorted(r['chi2'] for r in rs)
            comb[c] = dict(label=best['label'], chi2=best['chi2'], chi2s={r['id']: r['chi2'] for r in rs},
                           resolved=not (len(rs) == 3 and best['label'] == 'POOR' and ch[1] - ch[0] > SPREAD),
                           best=(best.get('best') or {}).get('delta_pmns_deg', 0.0))
        dec = decide(pool, say, comb, recs, data_of, grids, pb, out)
        say('decision: %s' % json.dumps(T._jsonable({k: v for k, v in dec.items()})))
        out['decision'] = dec
        out['combined'] = {'%s/%s' % c: {k: v for k, v in comb[c].items()} for c in CELLS}
        bc = tuple(dec['best_cell']) if dec.get('best_cell') else None
        sII_v = BR[bc[1]] if bc else -1.0
        for vid, o, cfgx, nufit, seed in VARIANTS:
            cfg = dict(cfgx, sII=sII_v)
            out['jobs'][vid] = job(pool, say, vid, cfg, data_of(o, nufit or 'SK'), seed, vbudget)
        power = {}
        if bc is not None:
            for pid, mods, seeds in POWER:
                rs = []
                for k, sd in enumerate(seeds):
                    d = get_data(bc[0], 'SK', args.dry, mods)
                    jid = '%s-%s-%s-%s' % (pid, bc[0], bc[1], 'AB'[k])
                    r = job(pool, say, jid, dict(PRIMARY, sII=sII_v), d, sd, budget)
                    out['jobs'][jid] = r
                    rs.append(r)
                lab = 'POOR' if all(r['label'] == 'POOR' for r in rs) else min(
                    (r for r in rs if r['label'] != 'POOR'), key=lambda r: r['chi2'])['label']
                power[pid] = dict(label=lab, chi2s=[r['chi2'] for r in rs])
    n_fit = sum(1 for v in power.values() if v['label'] != 'POOR')
    low = bool(power) and n_fit == len(power)
    lab = dec['label'] + ((' (%s; s_II %s)' % (dec['ordering'], dec['branches'])) if dec.get('ordering') else '')
    if low:
        lab += ' [LOW-POWER]'
    out.update(power=dict(controls=power, n_fit=n_fit, low_power=low), verdict=lab)
    say('TEST MF4 VERDICT (primary W4 without Phi~/Sigma~, both s_II): %s' % lab)
    say('  power controls: %d of %d fit: %s' % (n_fit, len(power), {k: v['label'] for k, v in power.items()}))
    for c in CELLS:
        cc = out['combined']['%s/%s' % c]
        say('  %s/%s: %s chi2 %.4f seed sets %s' % (c[0], c[1], cc['label'], cc['chi2'], cc['chi2s']))
    say('  variants (s_II %+d): %s' % (int(sII_v), '; '.join('%s %s (%.3f)' % (v[0], out['jobs'][v[0]]['label'],
                                                                               out['jobs'][v[0]]['chi2'])
                                                             for v in VARIANTS)))
    F.save(ctx, out)


if __name__ == '__main__':
    main()
