"""baul_run.py -- the cards of Test BAU-L (protocol SR/RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md, sec. 2-3).
Run after baul_controls.py: python baul_run.py --run N.

Jobs (each in H1 and H2, one pool, longest first; the record keys are '<card>|<history>'): L-II (X-parity P, vt < 0) and
L-II+ (X-parity P o Z2^L, vt > 0), co-decisive, primary sizes; V-capG and V6-L (option 1's complex vt), primary sizes;
V3-L, V4-L and the sub-scans L-II-U (untuned edge) and L-II-Y (ceiling at the RV-YT1 threshold), variant sizes.  L-II's
label is taken over the union L-II + L-II-U + L-II-Y; V3-L and V-capG are pooled with that union, V6-L with it and
L-II+.  Card F-L in the main process.

Development (pre-freeze only): BAUL_DRY=1 BAUL_SYNTH=1 runs every card on a synthetic texture (Haar V_L, D = (2e-3, 1, 60)
GeV) at tiny sizes and card F-L with a synthetic texture and synthetic u_vt; output only in
SR/notes/test_bau_l_2026-09-30/dry/.  The script refuses BAUL_DRY without BAUL_SYNTH and BAUL_SYNTH without BAUL_DRY."""
import sys
import json
import time
import traceback
import multiprocessing

import baul_common as L
from baul_common import B, R, np, say, hdr


def print_card(name, v):
    say('  %-14s %-16s [H1 %s, H2 %s]%s | RV-YT1 %s [H1 %s, H2 %s] | RV-HIER10 %s | RV-TUNE100 %s | RV-SEQ %s | reasons '
        '%s%s' % (name, v['label']['primary'], v['label']['H1'], v['label']['H2'], L._flags(v),
                  v['label_RV_YT1']['primary'], v['label_RV_YT1']['H1'], v['label_RV_YT1']['H2'],
                  v['label_RV_HIER10']['primary'], v['label_RV_TUNE100']['primary'], v['label_RV_SEQ']['primary'],
                  v['reasons'], (' | components (own labels) %s' % v['components']) if v.get('components') else ''))
    for h in ('H1', 'H2'):
        d = v['strict'][h]
        if d.get('n_strict'):
            cards = sorted({r['card'] for r in v['strict_records'][h]})
            say('     %s strict %d (from %s): m1 %s meV Sigma %s meV mbb %s meV |vt| %s GeV%s sin2 %s tan %s mu/(kL wd) %s '
                'w_L %s GeV y_t %s (bins %s) Delta %s (<= 5: %d, > 9: %d) classes %s M_dom %s z_dom %s (EW-dominated %d, '
                'ceiling points %d)'
                % (h, d['n_strict'], ', '.join(cards), L.fmt_range(d['ml'], 1e3), L.fmt_range(d['Sigma'], 1e3),
                   L.fmt_range(d['mbb'], 1e3), L.fmt_range(d['avt'], f='%.6g'),
                   (' arg vt %s' % L.fmt_range(d['thvt'], f='%.4g')) if d.get('thvt') else '',
                   L.fmt_range(d['sin2'], f='%.8g'), L.fmt_range(d['tan_theta'], f='%.4g'),
                   L.fmt_range(d['mu_over_kLwd'], f='%.4g'), L.fmt_range(d['w_L'], f='%.6g'),
                   L.fmt_range(d['y_t_PS'], f='%.4g'), d['n_yt_bins'], L.fmt_range(d['Delta'], f='%.9g'),
                   d['n_delta_le_5'], d['n_tune_edge'], d['classes'], L.fmt_range(d['M_dom']), L.fmt_range(d['z_dom']),
                   d['n_ew_dominated'], d['n_ceiling_points']))


def main():
    if L.DRY != L.SYNTH:
        print('ABORT: BAUL_DRY and BAUL_SYNTH must be set together (development) or both unset (the run)', flush=True)
        sys.exit(6)
    ctx = L.startup('run')
    L.require_controls(ctx['run'])
    tasks = []
    for name, vi, kind, kw, sizes, sgn, cap, chart in L.job_specs():
        kw2 = dict(kw)
        if L.SYNTH:
            kw2.update(L.synth_kw())
        for hist in ('H1', 'H2'):
            tasks.append((len(tasks), name, vi, kind, kw2, L.SIZES_TINY if L.SYNTH else sizes, sgn, cap, chart, hist))
    say('%d jobs in a pool of %d worker processes, longest first%s' % (len(tasks), L.NPROC,
                                                                     ' -- SYNTHETIC development run' if L.SYNTH else ''))
    for t in tasks:
        say('  job %2d %-7s %s kind %s chart %s sizes %s sign %+d cap %.6e seeds %s..%s'
            % (t[0], t[1], t[9], t[3], t[8], t[5][:5], t[6], t[7], min(L.expected_seeds(t[2], t[6], t[9])),
               max(L.expected_seeds(t[2], t[6], t[9]))))
    say('vt_ceil %.10e GeV (y_t^PS <= sqrt(4 pi), sin^2 <= %.10f) ; L-II-Y ceiling %.10e GeV ; vt_EW %.10e GeV'
        % (L.VT_CEIL, L.SIN2_PERT, L.VT_YT1, L.VT_EW))
    mpc = multiprocessing.get_context('spawn')
    hdr('kappa tables (worker pool of %d)' % L.NPROC)
    with mpc.Pool(L.NPROC) as pool:
        tabs = B.build_tables(pool)
    ckpt = L.OUT / ('baul_run_run%d_checkpoint.jsonl' % ctx['run'])
    if ckpt.exists():
        B.abort('%s exists: failed runs are kept; rerun with a new --run N' % ckpt)
    say('per-job checkpoint: %s' % ckpt)
    results, failed = {}, []
    t_all = time.time()
    order = sorted(tasks, key=lambda t: -L.job_cost(t))
    with mpc.Pool(L.NPROC, initializer=R._init, initargs=(tabs,)) as pool:
        for idx, res, summary, extra, lines, secs in pool.imap_unordered(L.run_l_job, order):
            t = tasks[idx]
            hdr('%s -- %s  [job %d, %.0f s ; %d of %d done ; wall %.0f s]'
                % (t[1], t[9], idx, secs, len(results) + len(failed) + 1, len(tasks), time.time() - t_all))
            for ln in lines:
                say(ln)
            if res is None:
                failed.append(idx)
            else:
                results[idx] = dict(res=res, summary=summary, extra=extra)
            with open(ckpt, 'a', encoding='utf-8', newline='\n') as fh:
                fh.write(json.dumps(B._jsonable(dict(idx=idx, name=t[1], history=t[9], seconds=secs,
                                                     failed=res is None, lines=lines, summary=summary,
                                                     extra=extra, res=res))) + '\n')
    if failed:
        line = 'Test BAU-L: INCOMPLETE (%d job(s) failed: %s)' % (len(failed), ', '.join(
            '%s %s' % (tasks[i][1], tasks[i][9]) for i in sorted(failed)))
        hdr(line)
        L.save(ctx, dict(verdict_line=line, failed=sorted(failed)))
        B.abort(line, code=4)
    # ---- labels (sec. 3) -----------------------------------------------------------------------------------------
    hdr('labels (sec. 3)')
    V = L.assemble(tasks, results)
    dc = V['doublet content']
    say('  doublet content (cone): %s%s under %s  [L-II union %s ; L-II+ %s]' % (dc['label'], L._flags(dc), dc['parity'],
                                                                               dc['L_II'], dc['L_II_plus']))
    say('  labels as printed in the verdict line (the L-II union, L-II+, the pooled labels, V4-L):')
    for name in ('L-II union', 'L-II+', 'V3-L pooled', 'V4-L', 'V-capG pooled', 'V6-L pooled'):
        print_card(name, V[name])
    say('  own labels of every card (recorded; the components of the unions):')
    for name in [s[0] for s in L.job_specs()]:
        print_card(name, V[name])
    say('  best R_pass = min(R_lo, 2 R_core_lo) over the accepted, non-DL2, hierarchical, untuned points of the L-II union '
        '(a strict pass iff >= R_thr = %.6f): H1 %s, H2 %s ; of those with y_t^PS <= 1: H1 %s, H2 %s'
        % (B.R_THR, L.fmt_num(V['bests']['H1']['untuned_hierarchical']),
           L.fmt_num(V['bests']['H2']['untuned_hierarchical']), L.fmt_num(V['bests']['H1']['yt_le_1']),
           L.fmt_num(V['bests']['H2']['yt_le_1'])))
    say('  RV-YT1 (the y_t^PS <= 1 points of the L-II union): %s [H1 %s, H2 %s] reasons %s'
        % (V['L-II union']['label_RV_YT1']['primary'], V['L-II union']['label_RV_YT1']['H1'],
           V['L-II union']['label_RV_YT1']['H2'], V['L-II union']['RV_YT1_reasons']))
    # ---- card F-L ------------------------------------------------------------------------------------------------
    hdr('card F-L: the recorded run-1 strict passes with vt < 0 under the doublet rules%s'
        % (' -- SYNTHETIC texture and u_vt (not a T0 quantity)' if L.SYNTH else ''))
    FL, fl_status = {}, 'ok'
    try:
        FL = L.card_FL(synth=L.SYNTH)
        say('  F-L counts: %s' % FL['counts'])
    except Exception:
        fl_status = 'FAILED: ' + ' | '.join(traceback.format_exc().strip().splitlines()[-3:])
        say('  card F-L: %s' % fl_status)
    line = L.verdict_line(V, FL, fl_status)
    hdr(line)
    L.save(ctx, dict(verdict_line=line, verdict=V, card_FL=FL, card_FL_status=fl_status, n_proc=L.NPROC,
                     constants=dict(vt_EW=L.VT_EW, vt_ceil=L.VT_CEIL, VT_HI_L=L.VT_HI_L, sin2_pert=L.SIN2_PERT,
                                    vt_yt1=L.VT_YT1, untuned_k=L.UNTUNED_K, w_d=L.W_D, sin2_yt1=L.SIN2_YT1,
                                    cap=L.CAP, cap_G=L.CAP_G, S_SCAN=L.S_SCAN_L, tune_edge=L.TUNE_EDGE,
                                    delta_good=L.DELTA_GOOD, yt_flag=L.YT_FLAG, ceil_frac=L.CEIL_FRAC),
                     job_keys=['%s|%s' % (tasks[i][1], tasks[i][9]) for i in sorted(results)],
                     jobs={'%s|%s' % (tasks[i][1], tasks[i][9]): dict(summary=v['summary'], extra=v['extra'],
                                                                     stats=v['res']['stats'], exact=v['res']['exact'])
                           for i, v in sorted(results.items())}))


if __name__ == '__main__':
    main()
