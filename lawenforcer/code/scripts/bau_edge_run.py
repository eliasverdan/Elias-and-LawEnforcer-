"""bau_edge_run.py -- E1 and E2 of Test BAU-E (frozen protocol SR/RESULTS_2026-09-29_testBAU-E_edge_followup.md,
sec. 1).  Run after bau_edge_controls.py: python bau_edge_run.py --run N.

E1: the full Test BAU scan of T0-P(real) in H1 and H2 with the tail threshold z_tail = 2 (primary) and 1 (variant).
E2: the run-1 strict passes of T0-P(real) re-evaluated with the starting temperatures scaled by the factors of sec. 1.2
and the tail classification held.  All tasks run in one pool, the four E1 jobs first."""
import os
import json
import time
import multiprocessing

import bau_edge_common as E
from bau_edge_common import B, R, np, say, hdr

SYNTH = os.environ.get('BAU_E_SYNTH') == '1'          # pre-freeze development only: synthetic texture, tiny sizes


def dispatch(task):
    if task[0] == 'E1':
        return ('E1',) + E.e1_job(task[1:])
    return ('E2',) + E.e2_point(task[1:])


def card_kw():
    if not SYNTH:
        return {}
    return dict(VLbase=B.haar_unitary(np.random.default_rng(5)), D=np.array([2e-3, 1.0, 60.0]))


def main():
    ctx = E.startup('run')
    E.require_controls(ctx['run'])
    run1 = json.loads(E.RUN1_JSON.read_text(encoding='utf-8'))
    kw = card_kw()
    sizes = (8, 2, 2, 2, 1, ('A', 'B')) if SYNTH else R.SIZES['primary']
    e1_specs = [(0, 'H1'), (0, 'H2'), (1, 'H1'), (1, 'H2')]
    tasks = [('E1', i, hist, variant, kw, sizes) for i, (variant, hist) in enumerate(e1_specs)]
    npts = {}
    for hist in ('H1', 'H2'):
        pts = E.strict_points(run1['cards']['T0-P(real)|' + hist])
        if SYNTH:
            pts = pts[:3]
        npts[hist] = len(pts)
        for k, e in enumerate(pts):
            tasks.append(('E2', ('E2', hist, k), hist, e['u'], int(e['cls']), E.FACTORS, kw))
    say('%d tasks: 4 E1 jobs (z_tail 2 and 1; H1, H2; sizes %s) and %d E2 points (H1 %d, H2 %d) at factors %s%s'
        % (len(tasks), sizes, len(tasks) - 4, npts['H1'], npts['H2'], ['%.4f' % f for f in E.FACTORS],
           ' -- SYNTHETIC development run' if SYNTH else ''))
    mpc = multiprocessing.get_context('spawn')
    hdr('kappa tables (worker pool of %d)' % E.NPROC)
    with mpc.Pool(E.NPROC) as pool:
        tabs = B.build_tables(pool)
    ckpt = E.OUT / ('bau_edge_run_run%d_checkpoint.jsonl' % ctx['run'])
    say('per-task checkpoint: %s' % ckpt.name)
    e1, e2, failed = {}, {'H1': {}, 'H2': {}}, []
    t_all = time.time()
    with mpc.Pool(E.NPROC, initializer=E.worker_init, initargs=(tabs,)) as pool:
        for out in pool.imap_unordered(dispatch, tasks):
            if out[0] == 'E1':
                _, idx, res, summary, extra, lines, secs = out
                variant, hist = e1_specs[idx]
                hdr('E1 z_tail %g T0-P(real) -- %s  [%.0f s ; wall %.0f s]' % (E.Z_TAILS[variant], hist, secs,
                                                                           time.time() - t_all))
                for ln in lines:
                    say(ln)
                if res is None:
                    failed.append('E1 z_tail %g %s' % (E.Z_TAILS[variant], hist))
                else:
                    e1[(variant, hist)] = dict(summary=summary, extra=extra, res=res)
                    say('  E1 report: %s' % json.dumps(B._jsonable(extra)))
                rec = dict(kind='E1', variant=variant, history=hist, seconds=secs, lines=lines, summary=summary,
                           extra=extra, res=res)
            else:
                _, key, rows = out
                hist, k = key[1], key[2]
                if isinstance(rows, dict):
                    failed.append('E2 %s point %d' % (hist, k))
                    say('E2 %s point %d FAILED: %s' % (hist, k, rows['error'][:400]))
                else:
                    e2[hist][k] = rows
                    say('E2 %s point %2d: %s' % (hist, k, ' | '.join(
                        'x%.3g R_lo %.3g%s' % (r['factor'], r['R_lo'], '*' if r['strict'] else
                                               ('+' if r['passes'] else '')) if r.get('accepted') else
                        'x%.3g not accepted' % r['factor'] for r in rows)))
                rec = dict(kind='E2', history=hist, point=k, rows=rows)
            with open(ckpt, 'a', encoding='utf-8', newline='\n') as fh:
                fh.write(json.dumps(B._jsonable(rec)) + '\n')
    if failed:
        line = 'Test BAU-E: INCOMPLETE (%d task(s) failed: %s)' % (len(failed), ', '.join(failed))
        hdr(line)
        E.save(ctx, dict(verdict_line=line, failed=failed))
        B.abort(line, code=4)
    # ---- verdict (sec. 1, 3) -------------------------------------------------------------------------------------
    lab = {v: {h: e1[(v, h)]['summary']['label'] for h in ('H1', 'H2')} for v in (0, 1)}
    prim = {v: max(lab[v].values(), key=lambda l: B.RANK[l]) for v in (0, 1)}
    edge = 'EDGE-ROBUST' if prim[0] == 'PASS' else 'EDGE-DEPENDENT'
    e2v = {}
    for hist in ('H1', 'H2'):
        pts = e2[hist]
        strict_at = {k: {round(r['factor'], 9): bool(r.get('strict')) for r in rows} for k, rows in pts.items()}
        rob = [k for k, s in strict_at.items() if all(s[round(f, 9)] for f in E.PRIMARY_FACTORS)]
        all5 = [k for k, s in strict_at.items() if all(s[round(f, 9)] for f in E.FACTORS)]
        e2v[hist] = dict(label='TEMPERATURE-ROBUST' if rob else 'TEMPERATURE-FRAGILE', n=len(pts),
                         n_robust=len(rob), n_all5=len(all5), robust_points=rob, all5_points=all5)
    line = ('Test BAU-E: E1 z_tail 2 T0-P(real) %s [H1 %s, H2 %s] -> %s; z_tail 1 %s [H1 %s, H2 %s]; E2 H1 %s '
            '(strict at x/1.4: %d/%d, at x/2: %d/%d), H2 %s (%d/%d, %d/%d)'
            % (prim[0], lab[0]['H1'], lab[0]['H2'], edge, prim[1], lab[1]['H1'], lab[1]['H2'],
               e2v['H1']['label'], e2v['H1']['n_robust'], e2v['H1']['n'], e2v['H1']['n_all5'], e2v['H1']['n'],
               e2v['H2']['label'], e2v['H2']['n_robust'], e2v['H2']['n'], e2v['H2']['n_all5'], e2v['H2']['n']))
    hdr('E1 summary')
    for v in (0, 1):
        for h in ('H1', 'H2'):
            x = e1[(v, h)]['extra']
            b = x.get('best_strict')
            say('  z_tail %g %s: %s ; accepted %d passing %d strict %d (interior %s) ; best strict %s'
                % (E.Z_TAILS[v], h, lab[v][h], x['n_accepted'], x['n_passing'], x['n_strict'],
                   x.get('n_strict_interior'),
                   ('R_lo %.3g R_hi %.3g z_dom %.3f cls %s vt %+.2e m1 %.2e Sigma %.4f mbb %.2e M %s'
                    % (b['R_lo'], b['R_hi'], b['z_dom'], b['cls'], b['vt'], b['ml'], b['Sigma'], b['mbb'],
                       ' '.join('%.2e' % m for m in b['M'])) if b else '-')))
    hdr('E2 summary')
    for h in ('H1', 'H2'):
        say('  %s: %s ; strict at every factor in x/1.4: %d of %d ; at all five: %d' % (
            h, e2v[h]['label'], e2v[h]['n_robust'], e2v[h]['n'], e2v[h]['n_all5']))
    hdr(line)
    E.save(ctx, dict(verdict_line=line, edge=edge, e1_labels=lab, e1_primary=prim, e2=e2v,
                     e1={'%s|%s' % (E.Z_TAILS[v], h): dict(summary=d['summary'], extra=d['extra'],
                                                          stats=d['res']['stats'], exact=d['res']['exact'])
                         for (v, h), d in e1.items()},
                     e2_rows={h: {str(k): rows for k, rows in e2[h].items()} for h in ('H1', 'H2')},
                     synthetic=SYNTH))


if __name__ == '__main__':
    main()
