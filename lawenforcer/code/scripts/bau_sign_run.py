"""bau_sign_run.py -- the cards of Test BAU-S (frozen protocol SR/RESULTS_2026-09-30_testBAU-S_typeII_sign.md, sec. 2-3).
Run after bau_sign_controls.py: python bau_sign_run.py --run N.

Jobs: S (P_F: sign and size; primary sizes), S-sign (sign only), V3-S and V4-S (P_F; variant sizes) and the S profile
(ten m_1 bins, P_F; profile sizes), each in H1 and H2, all 16 classes, in one pool, longest first; card F in the main
process."""
import os
import sys
import json
import math
import time
import multiprocessing

import bau_sign_common as S
from bau_sign_common import B, R, np, say, hdr

SYNTH = os.environ.get('BAU_S_SYNTH') == '1'          # pre-freeze development only: synthetic texture, tiny sizes


def card_kw_synth():
    return dict(VLbase=B.haar_unitary(np.random.default_rng(5)), D=np.array([2e-3, 1.0, 60.0]))


def cost(task):
    idx, name, vi, di, kw, sizes, rule, binr, hist = task
    m, npol, nex, nover, ncal, seeds = sizes
    per = npol * 1.3 + (nex + ncal) * (5.0 if hist == 'H1' else 2.5) + 2 ** m * 3e-5
    return len(seeds) * (16 * per + nover * 3.0) * (2 if kw.get('free_osc') else 1)


def fmt_range(r, scale=1.0, f='%.3g'):
    if not r:
        return '-'
    return ('[' + f + ', ' + f + ']') % (r[0] * scale, r[1] * scale)


def history_label(results_by_name, names):
    """Sec. 3: PASS if some strict pass among the named jobs (card S and the profile bins), FINE-TUNED-ONLY if some pass;
    with no pass: FAIL only if every component is FAIL or EMPTY with at least one FAIL, EMPTY only if all are EMPTY,
    otherwise THEORY-LIMITED if any component is THEORY-LIMITED, else SEARCH-LIMITED.  Returns (label, strict,
    passing, component labels)."""
    strict, passing = [], []
    comps = {nm: results_by_name[nm]['summary']['label'] for nm in names}
    for nm in names:
        for e in results_by_name[nm]['res']['exact']:
            if e.get('accepted'):
                p, g = B.passes(e)
                if p:
                    passing.append(e)
                    if g:
                        strict.append(e)
    if strict:
        lab = 'PASS'
    elif passing:
        lab = 'FINE-TUNED-ONLY'
    else:
        vals = set(comps.values())
        if vals <= {'FAIL', 'EMPTY'} and 'FAIL' in vals:
            lab = 'FAIL'
        elif vals == {'EMPTY'}:
            lab = 'EMPTY'
        elif 'THEORY-LIMITED' in vals:
            lab = 'THEORY-LIMITED'
        else:
            lab = 'SEARCH-LIMITED'
    return lab, strict, passing, comps


def ranges(strict, T_c):
    d = dict(n_strict=len(strict))
    if not strict:
        return d
    for k in ('ml', 'Sigma', 'mbb', 'delta', 's23'):
        d[k] = (min(e[k] for e in strict), max(e[k] for e in strict))
    vts = [e['sgn'] * e['avt'] for e in strict]
    d['vt'] = (min(vts), max(vts))
    d['n_vt_neg'] = sum(1 for v in vts if v < 0)
    md = [e['M'][e['dominant']] for e in strict if e.get('dominant') is not None]
    d['M_dom'] = (min(md), max(md)) if md else None
    d['z_dom'] = (min(m / T_c for m in md), max(m / T_c for m in md)) if md else None
    d['classes'] = sorted({int(e['cls']) for e in strict})
    cs = [e['pf']['c_at_mR'] for e in strict if e.get('pf') and e['pf'].get('c_at_mR') is not None]
    d['c_at_mR'] = (min(cs), max(cs)) if cs else None
    d['Sigma_min'] = d['Sigma'][0]
    return d


def main():
    if S.DRY != SYNTH:
        print('ABORT: BAU_S_DRY and BAU_S_SYNTH must be set together (development) or both unset (the run)', flush=True)
        sys.exit(6)
    ctx = S.startup('run')
    S.require_controls(ctx['run'])
    tiny = (8, 2, 2, 2, 1, ('A', 'B'))
    tasks = []
    for name, vi, di, kw, sizes, rule, binr in S.job_specs():
        kw2 = dict(kw)
        if SYNTH:
            kw2.update(card_kw_synth())
        for hist in ('H1', 'H2'):
            tasks.append((len(tasks), name, vi, di, kw2, tiny if SYNTH else sizes, rule, binr, hist))
    say('%d jobs in a pool of %d worker processes, longest first%s' % (len(tasks), S.NPROC,
                                                                     ' -- SYNTHETIC development run' if SYNTH else ''))
    mpc = multiprocessing.get_context('spawn')
    hdr('kappa tables (worker pool of %d)' % S.NPROC)
    with mpc.Pool(S.NPROC) as pool:
        tabs = B.build_tables(pool)
    ckpt = S.OUT / ('bau_sign_run_run%d_checkpoint.jsonl' % ctx['run'])
    say('per-job checkpoint: %s' % ckpt.name)
    results, failed = {}, []
    t_all = time.time()
    order = sorted(tasks, key=lambda t: -cost(t))
    with mpc.Pool(S.NPROC, initializer=S.worker_init, initargs=(tabs,)) as pool:
        for idx, res, summary, extra, lines, secs in pool.imap_unordered(S.run_s_job, order):
            t = tasks[idx]
            hdr('%s -- %s  [job %d, %.0f s ; %d of %d done ; wall %.0f s]'
                % (t[1], t[8], idx, secs, len(results) + len(failed) + 1, len(tasks), time.time() - t_all))
            for ln in lines:
                say(ln)
            if res is None:
                failed.append(idx)
            else:
                results[idx] = dict(res=res, summary=summary, extra=extra)
                say('  report: %s' % json.dumps(B._jsonable(extra))[:3000])
            with open(ckpt, 'a', encoding='utf-8', newline='\n') as fh:
                fh.write(json.dumps(B._jsonable(dict(idx=idx, name=t[1], history=t[8], seconds=secs,
                                                     failed=res is None, lines=lines, summary=summary,
                                                     extra=extra, res=res))) + '\n')
    if failed:
        line = 'Test BAU-S: INCOMPLETE (%d job(s) failed: %s)' % (len(failed), ', '.join(
            '%s %s' % (tasks[i][1], tasks[i][8]) for i in sorted(failed)))
        hdr(line)
        S.save(ctx, dict(verdict_line=line, failed=sorted(failed)))
        B.abort(line, code=4)

    byname = {h: {t[1]: results[t[0]] for t in tasks if t[8] == h} for h in ('H1', 'H2')}
    names_pf = ['S'] + ['S-profile bin %d' % k for k in range(len(S.BINS))]
    # ---- labels (sec. 3) -----------------------------------------------------------------------------------------
    lab, sharp, bins = {}, {}, {}
    for h in ('H1', 'H2'):
        T_c = B.HISTORIES[h]['T_c']
        l, strict, passing, comps = history_label(byname[h], names_pf)
        lab[h] = l
        say('  P_F label %s %s from components %s' % (h, l, comps))
        sharp[h] = ranges(strict, T_c)
        sharp[h]['n_passing'] = len(passing)
        bins[h] = []
        for k in range(len(S.BINS)):
            r = byname[h]['S-profile bin %d' % k]
            x = r['extra']
            bins[h].append(dict(bin=S.BINS[k], label=r['summary']['label'], n_accepted=x['n_accepted'],
                                n_passing=x['n_passing'], n_strict=x['n_strict'],
                                best_strict_R_lo=(x['best_strict']['R_lo'] if x.get('best_strict') else None),
                                n_rule_rejected=x['n_rule_rejected']))
    pf_primary = max((lab['H1'], lab['H2']), key=lambda q: B.RANK[q])
    pass_h = [h for h in ('H1', 'H2') if lab[h] == 'PASS']
    if not pass_h:
        desi = 'N/A'
    elif any(sharp[h]['Sigma_min'] <= S.SIGMA_D2 for h in pass_h):
        desi = 'DESI-COMPATIBLE'
    elif all(all(b['label'] in ('FAIL', 'EMPTY') for b in bins[h][:S.N_BELOW]) for h in pass_h):
        desi = 'DESI-TENSION'
    else:
        desi = 'DESI-UNDECIDED'
    lab_sign = {h: byname[h]['S-sign']['summary']['label'] for h in ('H1', 'H2')}
    sign_rng = {h: ranges([e for e in byname[h]['S-sign']['res']['exact'] if e.get('accepted')
                           and all(B.passes(e))], B.HISTORIES[h]['T_c']) for h in ('H1', 'H2')}
    lab_io = {h: byname[h]['V4-S']['summary']['label'] for h in ('H1', 'H2')}
    io_none = all(lab_io[h] in ('FAIL', 'EMPTY') for h in ('H1', 'H2'))
    lab_v3 = {h: byname[h]['V3-S']['summary']['label'] for h in ('H1', 'H2')}
    v3 = {h: dict(delta_deg=(tuple(math.degrees(x) for x in byname[h]['V3-S']['extra']['delta_range'])
                             if byname[h]['V3-S']['extra'].get('delta_range') else None),
                  s23=byname[h]['V3-S']['extra'].get('s23_range')) for h in ('H1', 'H2')}
    # ---- card F --------------------------------------------------------------------------------------------------
    hdr('card F: P_F verdicts of the recorded strict passes (Test BAU run 1, Test BAU-E E1)')
    F, repro, f_status = {}, None, 'ok'
    try:
        # the synthetic development run exercises the code path with a synthetic Dirac block and V_L at the recorded
        # chart coordinates (no T0 quantity); the real run uses the T0 card
        F, repro = S.card_F(card_kw_synth() if SYNTH else None)
        for k, v in F.items():
            say('  %-24s strict %2d (vt > 0: %2d) ; verdicts %s' % (k, v['n_strict'], v['n_vt_pos'], v['verdicts']))
        say('  reproduction of the recorded chart points (heavy masses, m_1, vt): max rel dev %.2e (tolerance %.0e)%s'
            % (repro, S.REPRO_TOL, ' -- SYNTHETIC card: verdicts and reproduction are not T0 quantities' if SYNTH else ''))
    except Exception:
        f_status = 'FAILED: ' + ' | '.join(__import__('traceback').format_exc().strip().splitlines()[-3:])
        say('  card F: %s' % f_status)
    # ---- report --------------------------------------------------------------------------------------------------
    hdr('P_F card S with its profile: strict ranges and per-bin labels')
    for h in ('H1', 'H2'):
        d = sharp[h]
        say('  %s: %s ; passing %d, strict %d (vt < 0: %s) ; m1 %s meV ; Sigma %s meV ; mbb %s meV ; vt %s GeV ; M_dom %s '
            'GeV ; z_dom %s ; classes %s ; c(m_R) %s'
            % (h, lab[h], d['n_passing'], d['n_strict'], d.get('n_vt_neg'), fmt_range(d.get('ml'), 1e3),
               fmt_range(d.get('Sigma'), 1e3), fmt_range(d.get('mbb'), 1e3), fmt_range(d.get('vt')),
               fmt_range(d.get('M_dom')), fmt_range(d.get('z_dom')), d.get('classes'), fmt_range(d.get('c_at_mR'))))
        for b in bins[h]:
            say('     bin [%.4g, %.4g] eV: %-16s accepted %d passing %d strict %d best strict R_lo %s ; rule-rejected %d'
                % (b['bin'][0], b['bin'][1], b['label'], b['n_accepted'], b['n_passing'], b['n_strict'],
                   '%.3g' % b['best_strict_R_lo'] if b['best_strict_R_lo'] is not None else '-', b['n_rule_rejected']))
        say('  %s S-sign (sign only): %s ; strict %d ; m1 %s meV ; Sigma %s meV ; mbb %s meV'
            % (h, lab_sign[h], sign_rng[h]['n_strict'], fmt_range(sign_rng[h].get('ml'), 1e3),
               fmt_range(sign_rng[h].get('Sigma'), 1e3), fmt_range(sign_rng[h].get('mbb'), 1e3)))
    fcount = {h: F.get('run1 ' + h, {}).get('verdicts', {}) for h in ('H1', 'H2')}
    line = ('Test BAU-S: P_F (sign and size) T0-P(real) %s [H1 %s, H2 %s]; strict ranges H1 m1 %s meV Sigma %s meV mbb %s '
            'meV, H2 m1 %s meV Sigma %s meV mbb %s meV -> %s; S-sign %s [H1 %s, H2 %s]; V4-S (IO) %s [H1 %s, H2 %s]%s; '
            'V3-S [H1 %s, H2 %s] (delta H1 %s H2 %s deg, s23^2 H1 %s H2 %s); F: run-1 strict passes H1 %s, H2 %s'
            % (pf_primary, lab['H1'], lab['H2'], fmt_range(sharp['H1'].get('ml'), 1e3),
               fmt_range(sharp['H1'].get('Sigma'), 1e3), fmt_range(sharp['H1'].get('mbb'), 1e3),
               fmt_range(sharp['H2'].get('ml'), 1e3), fmt_range(sharp['H2'].get('Sigma'), 1e3),
               fmt_range(sharp['H2'].get('mbb'), 1e3), desi,
               max(lab_sign.values(), key=lambda q: B.RANK[q]), lab_sign['H1'], lab_sign['H2'],
               max(lab_io.values(), key=lambda q: B.RANK[q]), lab_io['H1'], lab_io['H2'],
               ' -> no IO pass under P_F' if io_none else '', lab_v3['H1'], lab_v3['H2'],
               fmt_range(v3['H1']['delta_deg'], 1, '%.0f'), fmt_range(v3['H2']['delta_deg'], 1, '%.0f'),
               fmt_range(v3['H1']['s23']), fmt_range(v3['H2']['s23']), fcount['H1'], fcount['H2']))
    if f_status != 'ok':
        line += '; card F FAILED'
    prec = sum(r['extra'].get('n_precision_fallback', 0) for r in results.values())
    if prec:
        line += '; precision fallback at %d exact point(s)' % prec
    hdr(line)
    S.save(ctx, dict(verdict_line=line, labels=dict(pf=lab, pf_primary=pf_primary, sign=lab_sign, io=lab_io, v3=lab_v3),
                     sharpened=sharp, sign_ranges=sign_rng, bins=bins, desi=desi, io_none=io_none, v3=v3,
                     card_F=F, card_F_repro=repro, card_F_status=f_status, synthetic=SYNTH,
                     jobs={'%s|%s' % (tasks[i][1], tasks[i][8]): dict(summary=v['summary'], extra=v['extra'],
                                                                     stats=v['res']['stats'], exact=v['res']['exact'])
                           for i, v in sorted(results.items())}))


if __name__ == '__main__':
    main()
