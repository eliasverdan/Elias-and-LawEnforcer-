"""bau_run.py -- the cards and variants of Test BAU (frozen protocol SR/RESULTS_2026-09-29_testBAU_baryogenesis.md,
sec. 2-3).  Run after bau_controls.py: python bau_run.py --run N.

The card-variant-history jobs are independent (each has its own named seeds), so they run in a pool of worker
processes; a worker returns its log lines and results, which the main process prints as jobs finish and saves in job
order."""
import math
import time
import traceback
import multiprocessing

import bau_common as B
from bau_common import np, say, hdr

NPROC = 8
# sec. 2.4 sizes: (log2 samples per class and seed, polish starts per class and seed (half per objective), exact
# candidates per class and seed (half per objective), exact overall per seed (half per objective), calibration
# points per class and seed, seeds)
SIZES = dict(primary=(16, 32, 8, 32, 4, ('A', 'B')),
             variant=(15, 16, 4, 16, 2, ('A', 'B')),
             haar=(12, 4, 2, 4, 1, ('A', 'B')))
HAAR_SEED = B.S_CTRL + 5000
_TABS = None


def card_specs():
    """(name, kind, card index, variant index, draw index, card keywords, size key) in the order of sec. 2."""
    ck = B.ckm()
    s = [('T0-P(real)', 'R', 0, 0, 0, dict(), 'primary'),
         ('T0-I', 'I', 1, 0, 0, dict(), 'primary'),
         ('V0 DIP slice T0-P', 'R', 0, 1, 0, dict(phiL=False), 'variant'),
         ('V0 DIP slice T0-I', 'I', 1, 1, 0, dict(phiL=False), 'variant'),
         ('V1 V_L=1 T0-P', 'R', 0, 2, 0, dict(VLbase=np.eye(3), phiL=False), 'variant'),
         ('V1 V_L=1 T0-I', 'I', 1, 2, 0, dict(VLbase=np.eye(3), phiL=False), 'variant'),
         ('V2 DIP-literal T0-P', 'R', 0, 3, 0, dict(VLbase=ck.conj()), 'variant'),
         ('V2 DIP-literal T0-I', 'I', 1, 3, 0, dict(VLbase=ck.conj()), 'variant'),
         ('V3 delta,s23 free T0-P', 'R', 0, 4, 0, dict(free_osc=True), 'variant'),
         ('V3 delta,s23 free T0-I', 'I', 1, 4, 0, dict(free_osc=True), 'variant'),
         ('V4 IO T0-P', 'R', 0, 5, 0, dict(order='IO'), 'variant'),
         ('V4 IO T0-I', 'I', 1, 5, 0, dict(order='IO'), 'variant')]
    for k in range(10):
        VL = B.haar_unitary(np.random.default_rng(HAAR_SEED + k))
        s.append(('V5 Haar %02d T0-P' % k, 'R', 0, 6, k, dict(VLbase=VL, phiL=False), 'haar'))
        s.append(('V5 Haar %02d T0-I' % k, 'I', 1, 6, k, dict(VLbase=VL, phiL=False), 'haar'))
    s.append(('V6 CPV T0-P', 'C', 0, 7, 0, dict(), 'variant'))
    return s


def job_list(specs):
    jobs = []
    for name, kind, ci, vi, di, kw, size in specs:
        for hist in ('H1', 'H2'):
            jobs.append((len(jobs), name, kind, ci, vi, di, kw, size, hist))
    return jobs


def sizes_of(size):
    return SIZES[size] if isinstance(size, str) else size


def cost(job):
    _, name, kind, ci, vi, di, kw, size, hist = job
    m, npol, nex, nover, ncal, seeds = sizes_of(size)
    ncls = {'R': 16, 'C': 8, 'I': 1}[kind]
    per = npol * 1.3 + (nex + ncal) * (5.0 if hist == 'H1' else 2.5) + 2 ** m * 3e-5
    return len(seeds) * (ncls * per + nover * 3.0) * (2 if kw.get('free_osc') else 1)


def _init(tabs):
    global _TABS
    _TABS = tabs


def summarise(name, res, log=say):
    ex = res['exact']
    acc = [e for e in ex if e.get('accepted')]
    lab, dg = B.label_of(res)
    lab_h10, _ = B.label_of(res, hier_key='hierarchical_alt')
    lab_t100, _ = B.label_of(res, tune=B.TUNE_ALT)
    lab_seq, _ = B.label_of(res, seq=True)
    passing = [e for e in acc if B.passes(e)[0]]
    strict = [e for e in passing if B.passes(e)[1]]
    info = dict(label=lab, label_RV_HIER10=lab_h10, label_RV_TUNE100=lab_t100, label_RV_SEQ=lab_seq,
                diagnostics=dg, n_exact=len(ex),
                n_accepted=len(acc), n_passing=len(passing), n_passing_strict=len(strict),
                n_not_accepted_in_mpmath=sum(1 for e in ex if e.get('exists') and not e.get('accepted')),
                n_not_existing_in_mpmath=sum(1 for e in ex if not e.get('exists')))
    info['marginal'] = bool(lab == 'PASS' and max(e['R_lo'] for e in strict) < 3 * B.R_THR)
    info['theory_limited_reasons'] = B.theory_limited_reasons(res) if lab == 'THEORY-LIMITED' else []
    best = max(acc, key=lambda e: e['R_hi'], default=None)
    bestc = max(acc, key=lambda e: min(e['R_lo'], 2 * e['R_core_lo']), default=None)
    keys = ('ml', 'Sigma', 'mbb', 'avt', 'thvt', 'window', 'delta', 's23', 'rhoL', 'sigmaL', 'Delta', 'R_lo', 'R_hi',
            'R_core_lo', 'dominant_M_over_w', 'dominant_K', 'flavour_cancellation')
    if passing:
        info['passing_ranges'] = {k: (min(e[k] for e in passing if e.get(k) is not None),
                                      max(e[k] for e in passing if e.get(k) is not None))
                                  for k in keys if any(e.get(k) is not None for e in passing)}
        info['passing_classes'] = sorted({int(e['cls']) for e in passing})
        info['passing_dominant'] = sorted({int(e['dominant']) for e in passing if e.get('dominant') is not None})
        info['passing_late_decay'] = sum(1 for e in passing if e.get('late_decay'))
        info['passing_eft_limited'] = sum(1 for e in passing if (e.get('dominant_M_over_w') or 0) > 0.1)
    st = res['stats']
    info['n_samples'] = sum(s['n'] for s in st)
    info['n_accepted_samples'] = sum(s['n_accepted'] for s in st)
    info['n_out_domain'] = sum(s['n_out_domain'] for s in st)
    info['frac_Jfail_ge_1_max'] = max((s['frac_Jfail_ge_1'] for s in st), default=0.0)
    info['Jfail_max'] = max((s['Jfail_max_all'] for s in st), default=-np.inf)
    info['Jpass_max'] = max((s['Jpass_max_all'] for s in st), default=-np.inf)
    info['best'] = best
    info['best_core'] = bestc
    info['DL2_flagged'] = sum(1 for e in acc if e.get('DL2'))
    info['eps_cancel_points'] = sum(1 for e in acc if e.get('eps_cancel_count', 0) > 0)
    info['env_fallback'] = sum(int(e.get('env_fallback', 0)) for e in acc)
    info['env_check_max'] = max((float(e.get('env_check', 0.0)) for e in acc), default=0.0)
    info['heavy_overlap_points'] = sum(1 for e in acc if e.get('heavy_overlap', 0))
    if best is not None:
        log('  %-28s %s | %-15s (RV-HIER10 %s, RV-TUNE100 %s, RV-SEQ %s)%s | exact %d acc %d pass %d | best R_lo %.3e '
            'R_hi %.3e (sequential %.3e) R_core_lo %.3e cls %d M %s staged %s dom %s Delta %.2e | m1 %.2e Sigma %.4f '
            'mbb %.2e |vt| %.2e | best-core R_lo %.3e R_core_lo %.3e | Jfail max %.3e | envelope fallback %d, check '
            '%.1e, heavier-rule points %d%s'
            % (name, '', lab + ('(%s)' % ','.join(info['theory_limited_reasons']) if info['theory_limited_reasons']
                                else ''), lab_h10, lab_t100, lab_seq, ' MARGINAL' if info['marginal'] else '', len(ex),
               len(acc), len(passing), best['R_lo'], best['R_hi'], best['R_seq_hi'], best['R_core_lo'], best['cls'],
               np.array2string(np.array(best['M']), precision=2), best['staged'], best['dominant'], best['Delta'],
               best['ml'], best['Sigma'], best['mbb'], best['avt'], bestc['R_lo'], bestc['R_core_lo'],
               info['Jfail_max'], info['env_fallback'], info['env_check_max'], info['heavy_overlap_points'],
               ('' if not dg else ' | diagnostics a %s b %s c %s (c_prox %.2f, width %.2f)'
                                   % (dg['a_seed_agreement'], dg['b_prefix'], dg['c_calibration'], dg['c_prox'],
                                      dg['bracket_width']))))
    else:
        log('  %-28s | %-15s | no accepted exact point (accepted samples %d)' % (name, lab, info['n_accepted_samples']))
    return info


def run_job(job):
    idx, name, kind, ci, vi, di, kw, size, hist = job
    t0 = time.time()
    lines = []
    try:
        card = B.Card(name, kind, history=hist, **kw)
        res = B.run_card(card, _TABS, ci, vi, di, sizes_of(size), log=lines.append)
        summary = summarise('%s %s' % (name, hist), res, log=lines.append)
    except Exception:
        lines.append('JOB FAILED: ' + ' | '.join(traceback.format_exc().strip().splitlines()))
        return idx, None, None, lines, time.time() - t0
    return idx, res, summary, lines, time.time() - t0


def verdict_of(names, jobs, results):
    verdict = {}
    for name in names:
        i1 = [j[0] for j in jobs if j[1] == name and j[8] == 'H1'][0]
        i2 = [j[0] for j in jobs if j[1] == name and j[8] == 'H2'][0]
        s1, s2 = results[i1]['summary'], results[i2]['summary']
        v = {}
        for key in ('label', 'label_RV_HIER10', 'label_RV_TUNE100', 'label_RV_SEQ'):
            l1, l2 = s1[key], s2[key]
            v[key] = dict(primary=l1 if B.RANK[l1] >= B.RANK[l2] else l2, H1=l1, H2=l2)
        v['marginal'] = bool((s1['label'] == 'PASS' and s1['marginal']) or (s2['label'] == 'PASS' and s2['marginal'])) \
            and not ((s1['label'] == 'PASS' and not s1['marginal']) or (s2['label'] == 'PASS' and not s2['marginal']))
        verdict[name] = v
    return verdict


def verdict_line(verdict, names):
    def lab(n, key='label'):
        v = verdict[n][key]
        return '%s%s' % (v['primary'], ' (MARGINAL)' if key == 'label' and verdict[n]['marginal'] else '')

    def hh(n):
        v = verdict[n]['label']
        return '[H1 %s, H2 %s]' % (v['H1'], v['H2'])
    var = '; '.join('%s %s' % (n, lab(n)) for n in names
                    if n not in ('T0-P(real)', 'T0-I') and not n.startswith('V5') and not n.startswith('V3'))
    hp = [verdict[n]['label']['primary'] for n in names if n.startswith('V5') and n.endswith('T0-P')]
    hi = [verdict[n]['label']['primary'] for n in names if n.startswith('V5') and n.endswith('T0-I')]
    return ('Test BAU: T0-P(real) %s %s (V3 %s); T0-I %s %s (V3 %s); variants: %s; V5 Haar T0-P %s, T0-I %s; '
            'rule variants: RV-HIER10 T0-P(real) %s, RV-TUNE100 T0-P(real) %s, RV-SEQ T0-P(real) %s'
            % (lab('T0-P(real)'), hh('T0-P(real)'), lab('V3 delta,s23 free T0-P'), lab('T0-I'), hh('T0-I'),
               lab('V3 delta,s23 free T0-I'), var, {l: hp.count(l) for l in sorted(set(hp))},
               {l: hi.count(l) for l in sorted(set(hi))}, lab('T0-P(real)', 'label_RV_HIER10'),
               lab('T0-P(real)', 'label_RV_TUNE100'), lab('T0-P(real)', 'label_RV_SEQ')))


def main():
    ctx = B.startup('run')
    specs = card_specs()
    names = [s[0] for s in specs]
    jobs = job_list(specs)
    hdr('kappa tables (worker pool of %d)' % NPROC)
    mpc = multiprocessing.get_context('spawn')
    with mpc.Pool(NPROC) as pool:
        tabs = B.build_tables(pool)
    order = sorted(jobs, key=lambda j: -cost(j))
    say('%d jobs (card x variant x history) in a pool of %d worker processes, longest first' % (len(jobs), NPROC))
    results, failed = {}, []
    t_all = time.time()
    ckpt = B.RESULTS / ('bau_run_run%d_checkpoint.jsonl' % ctx.run)
    say('per-job checkpoint: %s' % ckpt.name)
    with mpc.Pool(NPROC, initializer=_init, initargs=(tabs,)) as pool:
        for idx, res, summary, lines, secs in pool.imap_unordered(run_job, order):
            job = jobs[idx]
            if res is None:
                failed.append(idx)
            else:
                results[idx] = dict(res=res, summary=summary)
            hdr('%s -- %s  [job %d, %.0f s ; %d of %d done ; wall %.0f s]'
                % (job[1], job[8], idx, secs, len(results) + len(failed), len(jobs), time.time() - t_all))
            for ln in (lines[-1:] if job[7] == 'haar' else lines):
                say(ln)
            with open(ckpt, 'a', encoding='utf-8', newline='\n') as fh:
                fh.write(B.json.dumps(B._jsonable(dict(idx=idx, name=job[1], history=job[8], seconds=secs,
                                                       failed=res is None, lines=lines, summary=summary,
                                                       res=res))) + '\n')
    if failed:
        line = 'Test BAU: INCOMPLETE (%d job(s) failed: %s)' % (len(failed), ', '.join(
            '%s %s' % (jobs[i][1], jobs[i][8]) for i in sorted(failed)))
        hdr(line)
        ctx.save(dict(verdict_line=line, failed_jobs=sorted(failed), n_proc=NPROC, sizes=SIZES,
                      cards={'%s|%s' % (jobs[i][1], jobs[i][8]): dict(summary=v['summary'], stats=v['res']['stats'],
                                                                     exact=v['res']['exact'])
                             for i, v in sorted(results.items())}))
        B.abort(line, code=4)
    hdr('labels (sec. 3)')
    verdict = verdict_of(names, jobs, results)
    for n in names:
        v = verdict[n]
        say('  %-28s %-16s [H1 %s, H2 %s] | RV-HIER10 %s | RV-TUNE100 %s | RV-SEQ %s%s'
            % (n, v['label']['primary'], v['label']['H1'], v['label']['H2'], v['label_RV_HIER10']['primary'],
               v['label_RV_TUNE100']['primary'], v['label_RV_SEQ']['primary'], ' | MARGINAL' if v['marginal'] else ''))
    line = verdict_line(verdict, names)
    hdr(line)
    out = dict(verdict=verdict, verdict_line=line, n_proc=NPROC, sizes=SIZES,
               cards={'%s|%s' % (jobs[i][1], jobs[i][8]): dict(summary=v['summary'], stats=v['res']['stats'],
                                                              exact=v['res']['exact'])
                      for i, v in sorted(results.items())})
    ctx.save(out)


if __name__ == '__main__':
    main()
