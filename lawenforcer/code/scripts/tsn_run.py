"""tsn_run.py -- Test S-nu, the run (protocol secs. 2-3 and 7).  Run after tsn_controls.py: python tsn_run.py --run N.

Stages, in one pool of worker processes (the kappa tables built first, once):
  R0     grid point 0 (M_WR = m_R) alone: Test BAU-L's four cone cards (L-II, L-II-U, L-II-Y under the X-parity P;
         L-II+ under P o Z2^L) in H1 and H2 through the M_WR rebinding, compared with Test BAU-L run 1's cone jobs (every
         exact point, the scan statistics and the strict counts; tolerance 1e-12 relative, expected 0).  A failure gives
         "Test S-nu: INCONCLUSIVE (controls: R0 ...)" and nothing else runs.
  grid   grid points 1-7: the same eight jobs at M_WR,k = m_R 1.25^-k with every M_WR-dependent input re-derived.
         A failed job gives "Test S-nu: INCOMPLETE (...)".  Queued with them, the recorded variant H2-FIXED: the four
         cone cards in H2 with T_RH = 1e12 GeV at grid points 1-4 (a failed variant job is recorded only).
  S      the decisive stage in the main process: the strict passes of every grid point (deduplicated by spectrum, tagged
         with card, history and X-parity), the link classification (cell of sqrt(sum M^2/8)), sigma at the leptogenesis
         W_R mass M_k with Test S's frozen evaluate_entry (MS-bar chain, two loops, t_K, chat4 = 1/2), the labels (the
         L1-consistent set decides; the branch-admissible set, the X-parity subsets, the grid points and the variants are
         recorded); then the fixed-point search (every strict pass with its link mass in [1e10 GeV, the grid's top edge)
         followed to M = m_L1(p(M)) by exact re-evaluation in the pool); the decisive label on the cell-consistent
         entries and the converged strict fixed points together (decision D12), the grid-short rule on the passes below
         the grid that the search did not resolve, the P_U mapping; the verdict line and the record.  A crash of the
         search, or a search worker that does not restore its state, gives "Test S-nu: INCOMPLETE (...)".

Development (pre-freeze only): TSN_DRY=1 TSN_SYNTH=1 [TSN_SYNTH_EMPTY=1] [TSN_SYNTH_GRID=k,...]
[TSN_SYNTH_CAP_MODE=...] [TSN_SYNTH_R0_FAIL=1] [TSN_SYNTH_JOB_FAIL=j] -- synthetic texture, tiny sizes, R0 against Test
BAU-L's synthetic dry record, Test S's synthetic pins with its chain; a coverage pass of the decisive stage with a
relaxed predicate (accepted, R_hi > 0) is added and recorded; outputs only in SR/notes/test_s_nu_2026-10-13/dry/.
tsn_run.py refuses TSN_DRY without TSN_SYNTH."""
import sys
import json
import math
import time
import pathlib
import traceback
import multiprocessing

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import tsn_common as N  # noqa: E402

B, L, T, R, np = N.B, N.L, N.T, N.R, N.np
say, hdr = N.say, N.hdr
TAG = ' (SYNTHETIC DRY RUN, NOT PHYSICS)' if N.SYNTH else ''


def run_stage(pool, tasks, results, failed, ckpt, label, t_all):
    by_id = {t[0]: t for t in tasks}
    order = sorted(tasks, key=lambda t: -N.job_cost(t))
    t0 = time.time()
    n = 0
    for jid, k, res, summary, extra, lines, secs, restored in pool.imap_unordered(N.tsn_job, order):
        n += 1
        t = by_id[jid]
        _, name, hist = N.result_key(t)
        hdr('%s: k%d (M_WR %.4e GeV) %s -- %s  [job %d, %.0f s ; %d of %d ; stage %.0f s ; wall %.0f s]'
            % (label, k, t[2]['M'], name, hist, jid, secs, n, len(tasks), time.time() - t0, time.time() - t_all))
        for ln in lines:
            say(ln)
        good = (res is not None) and restored['mwr'] and restored['baul']
        if not good:
            why = 'job failed' if res is None else 'state not restored (%s)' % restored
            failed.append(dict(jid=jid, k=k, card=name, history=hist, why=why))
            say('  JOB NOT USABLE: %s' % why)
        else:
            results[(k, name, hist)] = dict(res=res, summary=summary, extra=extra, seconds=secs, jid=jid)
        with open(ckpt, 'a', encoding='ascii', errors='replace', newline='\n') as fh:
            fh.write(json.dumps(N._jsonable(dict(jid=jid, k=k, M_WR=t[2]['M'], card=name, history=hist, seconds=secs,
                                                  failed=not good, restored=restored, lines=lines, summary=summary,
                                                  extra=extra, res=res))) + '\n')
    return time.time() - t0


def job_record(results):
    """The run record's job entries (the exact points stay in the checkpoint file)."""
    out = {}
    for (k, name, hist), v in sorted(results.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2])):
        out['k%d|%s|%s' % (k, name, hist)] = dict(summary=v['summary'], extra=v['extra'], stats=v['res']['stats'],
                                                  n_exact=len(v['res']['exact']), seconds=v['seconds'], jid=v['jid'])
    return out


def decisive_stage(results, ks, G, pins, chains, E, pred, empty, s1_pass, card_holds, tag):
    """Entries, classification, sigma, labels (protocol secs. 2.3-3)."""
    chain, corner = chains['primary']
    per_k, entries_all = {}, []
    for k in ks:
        g = G[k]
        ents, ndup, counts = N.entries_at(k, g, results, pred)
        if empty:                                # TSN_SYNTH_EMPTY (synthetic runs only): the EMPTY branch
            ents, ndup, counts = [], 0, {kk: 0 for kk in counts}
        mu_k, flag_k, _ = chain.mu_star(g['M'], corner)
        lc = N.linkcap_row(k, chain, corner, pins)
        capk = N.sigma_row([0.0, 0.0, g['cap']], g['M'], chain, corner, pins)
        for e in ents:
            e['link'] = N.classify(e, k, E, pins['K'])
            e['row_L1'] = N.sigma_row_L1(e['M'], chain, corner, pins)
            _, s2, meff = T.spec_stats(e['M'])
            e['meff'], e['s2'] = meff, s2
            if e['link']['consistent'] or e['link']['branch']:
                e['row'] = N.sigma_row(e['M'], g['M'], chain, corner, pins)
                e['row_tree'] = N.sigma_row(e['M'], g['M'], chains['tree'][0], chains['tree'][1], pins)
                e['row_oneloop'] = N.sigma_row(e['M'], g['M'], chains['oneloop'][0], chains['oneloop'][1], pins)
                e['sigma_tk_scalar'] = T.sigma_of(e['row']['mu'], e['row']['meff'], pins['tk_scalar'], pins['chat4'])
        cons = [e for e in ents if e['link']['consistent']]
        summ = dict(k=k, M=g['M'], mu=mu_k, flag=flag_k, x=(mu_k / g['M'] if mu_k else None), counts=counts,
                    n_strict=sum(counts.values()),
                    by_card={c: counts['%s|H1' % c] + counts['%s|H2' % c] for c, _ in N.CONE},
                    n_unique=len(ents), n_dup=ndup, n_consistent=len(cons),
                    n_branch=sum(1 for e in ents if e['link']['branch']),
                    n_lighter=sum(1 for e in ents if e['link']['lighter']),
                    n_below=sum(1 for e in ents if e['link']['below_grid']),
                    n_above=sum(1 for e in ents if e['link']['above_grid']),
                    best_sigma=max((e['row']['sigma'] for e in cons), default=None),
                    linkcap_sigma=lc['sigma'], cap_sigma=capk['sigma'],
                    M3_min=min((e['M'][2] for e in ents), default=None),
                    Meff_min=min((e['meff'] for e in ents), default=None),
                    r_range=((min(e['link']['r'] for e in ents), max(e['link']['r'] for e in ents)) if ents else None),
                    cells={str(c): sum(1 for e in ents if e['link']['cell'] == c) for c in
                           sorted({e['link']['cell'] for e in ents}, key=str)})
        per_k[k] = dict(summary=summ, entries=ents, linkcap=lc, capk=capk)
        entries_all += ents
        say('  k%d M_WR %.4e GeV: x = mu_*/M_WR %s ; strict %d %s ; unique %d (duplicates %d) ; consistent %d, branch %d, '
            'lighter %d (below grid %d), above grid %d ; best consistent sigma %s ; link-cap sigma %.4g ; cap (0,0,cap) '
            'sigma %.4g ; M_3 min %s ; r %s'
            % (k, g['M'], N.fmt(summ['x'], '%.4f'), summ['n_strict'], summ['by_card'], summ['n_unique'], ndup,
               summ['n_consistent'], summ['n_branch'], summ['n_lighter'], summ['n_below'], summ['n_above'],
               N.fmt(summ['best_sigma']), lc['sigma'], capk['sigma'], N.fmt(summ['M3_min'], '%.4e'),
               ('[%.4f, %.4f]' % summ['r_range']) if summ['r_range'] else '-'))
        for e in ents:
            if e['link']['consistent'] or e['link']['branch']:
                say('     %-10s %-6s %s %s M (%.4e, %.4e, %.4e) m_L1 %.4e r %.4f cell %s %s sigma(M_k) %.5g [%s] '
                    'sigma(L1) %.5g y_t^PS %.4f Delta %.3f R_lo %.3f'
                    % ('CONSISTENT' if e['link']['consistent'] else 'branch', '/'.join(e['parities']),
                       ','.join(e['sources']), 'cls %d' % e['cls'], e['M'][0], e['M'][1], e['M'][2], e['link']['m_L1'],
                       e['link']['r'], e['link']['cell'], '(branch)' if e['link']['branch'] else '', e['row']['sigma'],
                       e['row']['flag'], e['row_L1']['sigma'], e['y_t_PS'], e['Delta'], e['R_lo']))
    rows_c = {k: [e['row'] for e in per_k[k]['entries'] if e['link']['consistent']] for k in ks}
    caps_c = {k: per_k[k]['linkcap'] for k in ks}
    lab = dict(decisive=N.label_over(rows_c, caps_c, s1_pass))
    rows_b = {k: [e['row'] for e in per_k[k]['entries'] if e['link']['branch']] for k in ks}
    lab['branch'] = N.label_over(rows_b, {k: per_k[k]['capk'] for k in ks}, s1_pass)
    lab['parity'] = {}
    rows_par = {}
    for p in ('P', 'PZ'):
        rp = {k: [e['row'] for e in per_k[k]['entries'] if e['link']['consistent'] and p in e['parities']] for k in ks}
        rows_par[p] = rp
        lab['parity'][p] = N.label_over(rp, caps_c, s1_pass)
    lab['per_k'] = {k: N.label_over({k: rows_c[k]}, {k: caps_c[k]}, s1_pass) for k in ks}
    var = {'sigma at own L1': {k: [e['row_L1'] for e in per_k[k]['entries'] if e['link']['consistent']] for k in ks},
           'tree matching': {k: [e['row_tree'] for e in per_k[k]['entries'] if e['link']['consistent']] for k in ks},
           'one-loop running': {k: [e['row_oneloop'] for e in per_k[k]['entries'] if e['link']['consistent']] for k in ks},
           't_K scalar towers': {k: [dict(e['row'], sigma=e['sigma_tk_scalar']) for e in per_k[k]['entries']
                                     if e['link']['consistent']] for k in ks}}
    lab['variants'] = {v: N.label_over(rows, {}, s1_pass) for v, rows in var.items()}
    n_below = sum(1 for e in entries_all if e['link']['below_grid'])
    grid_short = n_below > 0
    head = N.verdict_head(lab['decisive']['label'], grid_short)
    D = lab['decisive']
    say('  %s labels: L1-consistent %s (n %d, sigma min %s median %s max %s, link-cap sigma %s, capped %d, excluded %d) ; '
        'X-parity P %s (n %d) ; P o Z2^L %s (n %d) ; branch-admissible %s (n %d) ; per grid point %s ; variants %s ; grid '
        'short %s (%d below %.4e GeV) -> head %s'
        % (tag, D['label'], D['n'], N.fmt(D['sigma_min']), N.fmt(D['sigma_median']), N.fmt(D['sigma_max']),
           N.fmt(D['cap_sigma']), D['n_capped'], D['n_excluded'], lab['parity']['P']['label'], lab['parity']['P']['n'],
           lab['parity']['PZ']['label'], lab['parity']['PZ']['n'], lab['branch']['label'], lab['branch']['n'],
           {k: v['label'] for k, v in lab['per_k'].items()}, {v: x['label'] for v, x in lab['variants'].items()},
           grid_short, n_below, E[-1], head))
    return dict(per_k=per_k, labels=lab, head=head, grid_short=grid_short, n_below=n_below,
                pu=N.pu_of(head, card_holds), rows_c=rows_c, caps_c=caps_c, rows_par=rows_par,
                consistent_ks={k: per_k[k]['summary']['n_consistent'] for k in ks if per_k[k]['summary']['n_consistent']})


def variant_stage(results, kv, G2, pins, chains, E, s1_pass, failed_var):
    """The recorded variant H2-FIXED (protocol sec. 2.7; referee S1): the strict passes of the four cone cards in H2 with
    T_RH = 1e12 GeV at grid points kv, classified by the cells only (no fixed-point search: the fixed T_RH stays below
    the H1 band only down to M_WR = 1.82e13 GeV); Test S's rule on the cell-consistent ones, sigma at M_k.  Not computed
    if a variant job failed."""
    if failed_var:
        say('  NOT COMPUTED: %d variant job(s) not usable: %s' % (len(failed_var), failed_var))
        return dict(label=None, failed=failed_var, ks=kv)
    chain, corner = chains['primary']
    rows_by_k, caps_by_k, per_k = {}, {}, {}
    for k in kv:
        ents, ndup, counts = N.entries_at(k, G2[k], results, N.strict_pred, hists=('H2F',))
        cons = []
        for e in ents:
            e['link'] = N.classify(e, k, E, pins['K'])
            if e['link']['consistent']:
                e['row'] = N.sigma_row(e['M'], G2[k]['M'], chain, corner, pins)
                cons.append(e)
        rows_by_k[k] = [e['row'] for e in cons]
        caps_by_k[k] = N.linkcap_row(k, chain, corner, pins)
        per_k[k] = dict(counts=counts, n_unique=len(ents), n_dup=ndup, n_consistent=len(cons),
                        best_sigma=max((e['row']['sigma'] for e in cons), default=None),
                        r_range=((min(e['link']['r'] for e in ents), max(e['link']['r'] for e in ents)) if ents else None),
                        consistent=[dict(M=e['M'], sources=e['sources'], parities=e['parities'], m_L1=e['link']['m_L1'],
                                         sigma=e['row']['sigma'], flag=e['row']['flag']) for e in cons])
        say('  k%d M_WR %.4e GeV, H2 T_RH %.3e GeV: strict %s ; unique %d ; consistent %d ; best sigma %s ; r %s'
            % (k, G2[k]['M'], G2[k]['T_RH'], counts, len(ents), len(cons), N.fmt(per_k[k]['best_sigma']),
               ('[%.4f, %.4f]' % per_k[k]['r_range']) if per_k[k]['r_range'] else '-'))
    lab = N.label_over(rows_by_k, caps_by_k, s1_pass)
    say('  H2-FIXED (cells, grid points %s): %s (n %d, sigma max %s)' % (kv, lab['label'], lab['n'],
                                                                        N.fmt(lab['sigma_max'])))
    return dict(label=lab, per_k=per_k, ks=kv)


def fixed_point_iteration(pool, dec, pins, chains, synth, s1_pass):
    """Decisive with the cells (protocol secs. 2.6, 3.1-3.2; decision D12): every strict pass of every grid point starts a
    search for M = m_L1(p(M)) at its map point m_L1 or its mirror point M_k^2/m_L1 (tsn_common.fp_start; the same chart
    point evaluated exactly with the inputs at M; the pass at its grid point is the first known point; the map step, the
    secant and Illinois false position of tsn_common.fp_next), at most FP_ITERS evaluations; a converged point is
    L1-consistent at M* = M to FP_TOL; its sigma is Test S's at M*; its link-cap row (0, 0, sqrt(K) M*) at M* enters the
    FULL condition (referee S7).  Returns the fixed-point label, the label of cells and fixed points together, the
    flags of tsn_common.fp_flags, the unresolved passes of tsn_common.unresolved_passes and the search errors."""
    chain, corner = chains['primary']
    E = N.cell_edges()
    cands, seen, n_same, n_unsearched = [], {}, 0, 0
    for k in sorted(dec['per_k']):
        for e in dec['per_k'][k]['entries']:
            start, alt, kind = N.fp_start(e['link']['m_L1'], N.GRID_M[e['k']], top=E[0])
            if start is None:
                n_unsearched += 1
                continue
            key = N.chart_key(e)                 # the same chart point found at several grid points is searched once
            if key in seen:
                seen[key]['also_at'].append(e['k'])
                n_same += 1
                continue
            e2 = dict(e, also_at=[], fp_start=dict(start=start, alt=alt, kind=kind))
            seen[key] = e2
            cands.append(e2)
    n_all = len(cands)
    if synth:
        cands = cands[:N.FP_SYNTH_MAX]
    states = {i: N.fp_new_state(e['fp_start']['start'], N.GRID_M[e['k']], e['link']['r'], alt=e['fp_start']['alt'],
                                kind=e['fp_start']['kind']) for i, e in enumerate(cands)}
    restored = True
    for rnd in range(N.FP_ITERS):
        act = [i for i, s in states.items() if s['status'] == 'active']
        if not act:
            break
        t0 = time.time()
        tasks = [N.fp_task(i, states[i]['M'], cands[i], synth) for i in act]
        for fid, r, secs in pool.imap_unordered(N.tsn_fp_job, tasks):
            restored &= bool(r.get('restored'))
            N.fp_update(states[fid], r, pins['K'])
        say('  fixed-point round %d: %d evaluated (%.0f s) ; status %s' % (
            rnd + 1, len(act), time.time() - t0,
            {s: sum(1 for x in states.values() if x['status'] == s) for s in sorted({x['status'] for x in states.values()})}))
    rows, out, caps_fp = [], [], []
    rows_par = {p: [] for p in ('P', 'PZ')}
    caps_par = {p: [] for p in ('P', 'PZ')}
    for i, e in enumerate(cands):
        st = states[i]
        rec = dict(k=e['k'], also_at=e['also_at'], sources=e['sources'], parities=e['parities'], M=e['M'],
                   m_L1=e['link']['m_L1'], cell=e['link']['cell'], consistent=e['link']['consistent'],
                   sigma_grid=(e['row']['sigma'] if 'row' in e else None), status=st['status'], steps=st['steps'],
                   start=e['fp_start'], exit=st.get('exit'), M_next=st.get('M_next'),
                   M_line=(math.exp(st['x_line']) if st.get('x_line') is not None and st['x_line'] < 700 else None))
        if st['status'] == 'converged':
            fin = st['final']
            row = N.sigma_row(fin['M_p'], st['M_star'], chain, corner, pins)
            rec.update(M_star=st['M_star'], strict_star=fin['strict'], M_p=fin['M_p'], sigma_star=row['sigma'],
                       flag_star=row['flag'], r_star=fin['r'])
            if fin['strict']:
                cap = N.sigma_row([0.0, 0.0, math.sqrt(pins['K']) * st['M_star']], st['M_star'], chain, corner, pins)
                rec['linkcap_sigma_star'] = cap['sigma']
                rows.append(row)
                caps_fp.append(cap)
                for p in e['parities']:
                    rows_par[p].append(row)
                    caps_par[p].append(cap)
        out.append(rec)
        say('  fixed point of k%d %s (%s) m_L1 %.4e (start %s %.4e): %s after %d evaluation(s)%s' % (
            e['k'], ','.join(e['sources']), '/'.join(e['parities']), e['link']['m_L1'], e['fp_start']['kind'],
            e['fp_start']['start'], st['status'], st['it'],
            (' at M* %.4e GeV: strict %s, M (%.3e, %.3e, %.3e), sigma(M*) %.4g [%s]'
             % (rec['M_star'], rec['strict_star'], rec['M_p'][0], rec['M_p'][1], rec['M_p'][2], rec['sigma_star'],
                rec['flag_star'])) if st['status'] == 'converged' else
            (' at the %s (next M %.3e GeV, line root %s GeV)' % (rec['exit'], rec['M_next'], N.fmt(rec['M_line'], '%.3e'))
             if st['status'] == 'left the range' else
             (' (%s)' % st['steps'][-1].get('error')) if st['status'] == 'error' else '')))

    def with_fp(rows_by_k, caps_by_k, fp_rows, fp_caps):
        rb, cb = dict(rows_by_k), dict(caps_by_k)
        rb['fixed points'] = fp_rows
        if fp_caps:
            cb['fixed points'] = min(fp_caps, key=lambda c: c['sigma'])
        return rb, cb

    lab = N.label_over(*with_fp({}, {}, rows, caps_fp), s1_pass=s1_pass)
    lab_union = N.label_over(*with_fp(dec['rows_c'], dec['caps_c'], rows, caps_fp), s1_pass=s1_pass)
    par_union = {p: N.label_over(*with_fp(dec['rows_par'][p], dec['caps_c'], rows_par[p], caps_par[p]),
                                 s1_pass=s1_pass) for p in ('P', 'PZ')}
    n_conv = sum(1 for x in out if x['status'] == 'converged')
    errors = [dict(k=x['k'], sources=x['sources'], error=(x['steps'][-1].get('error') if x['steps'] else None))
              for x in out if x['status'] == 'error']
    fragile, cands_flag = N.fp_flags(dec['labels']['decisive']['label'], lab['label'])
    state_of_key = {N.chart_key(e): states[i] for i, e in enumerate(cands)}
    n_below, unres = N.unresolved_passes({k: dec['per_k'][k]['entries'] for k in dec['per_k']}, state_of_key)
    say('  grid short (sec. 3.2): %d strict passes below the grid ; unresolved %d (%d below the grid, %d bottom exits '
        'with the line root above %.0e GeV) %s ; search errors %d %s'
        % (n_below, len(unres), sum(1 for u in unres if u['below_grid']), sum(1 for u in unres if not u['below_grid']),
           N.FP_LINE_FLOOR, unres[:12], len(errors), errors[:6]))
    text = ('%s (%d converged strict fixed points, sigma max %s ; %d converged of %d searched%s, %d repeated chart points '
            'merged, %d passes with no start in range ; statuses %s)'
            % (lab['label'], len(rows), N.fmt(lab['sigma_max']), n_conv, len(out),
               (' of %d in range' % n_all) if synth and n_all > len(out) else '', n_same, n_unsearched,
               {s: sum(1 for x in out if x['status'] == s) for s in sorted({x['status'] for x in out})}))
    return dict(rows=out, label=lab, label_union=lab_union, parity_union=par_union, n_converged=n_conv, n=len(out),
                n_in_range=n_all, n_unsearched=n_unsearched,
                n_same_chart_point=n_same, fragile=fragile, candidates=cands_flag, text=text, restored=restored,
                n_below=n_below, unresolved=unres, errors=errors)


def body(ctx, REC):
    hdr('pins (C0 re-run at start-up)')
    pins_ok = N.check_pins(say)
    REC['pins_ok'] = pins_ok
    if not pins_ok and not N.DRY:
        N.abort('a pin differs at start-up: Test S-nu: INCONCLUSIVE (controls: pins)')
    ctrl = N.require_controls(ctx.run)
    REC['control_gate'] = bool(ctrl.get('all_pass'))
    tc = json.loads((N.SR / N.TSS_CTRL1).read_text(encoding='ascii'))
    tr = json.loads((N.SR / N.TSS_RUN1).read_text(encoding='ascii'))
    s1_pass = bool(tc.get('s1_structural_pass'))
    card_holds = bool(tr.get('pu_card', {}).get('holds'))
    REC.update(s1_structural_pass=s1_pass, pu_card_holds=card_holds)
    ks = list(N.GRID_K)
    if N.SYNTH and N.SYNTH_GRID:
        ks = sorted(set([0] + [int(x) for x in N.SYNTH_GRID.split(',') if x.strip()]))
    G = {k: N.grid_inputs(k) for k in ks}
    REC['grid'] = dict(ks=ks, inputs=G, edges=N.cell_edges(), cap_mode=N.CAP_MODE, Q=N.Q, T_RH_H2=N.T_RH_H2,
                       T_RH_FIXED=N.T_RH_FIXED, H2F_KS=list(N.H2F_KS))
    hdr('grid (protocol secs. 1.2-1.3)%s' % (' -- SYNTHETIC texture, tiny sizes' if N.SYNTH else ''))
    say('  cap mode %s ; H2 T_RH = %.3e x M_k/m_R ; grid points %s' % (N.CAP_MODE, N.T_RH_H2, ks))
    for k in ks:
        g = G[k]
        say('  k%d M_WR %.10e GeV: w %.6e g_R %.6f m_D (%.6e, %.6e, %.6f) eta %.8f cap %.6e T_g %.6e H1 %s H2 T_RH %.6e '
            'TAIL_M %.6e vt_ceil %.6e vt_yt1 %.6e' % (k, g['M'], g['w'], g['g_R'], g['MD'][0], g['MD'][1], g['MD'][2],
                                                      g['eta'], g['cap'], g['T_G'], ['%.4e' % t for t in g['H1_T_starts']],
                                                      g['T_RH'], g['TAIL_M'], g['vt_ceil'], g['vt_yt1']))
    t_all = time.time()
    mpc = multiprocessing.get_context('spawn')
    hdr('kappa tables (pool of %d)' % N.NPROC)
    with mpc.Pool(N.NPROC) as pool:
        tabs = B.build_tables(pool, log=say)
    ckpt = N.guard_out_path(N.OUT / ('tsn_run_run%d_checkpoint.jsonl' % ctx.run))
    if ckpt.exists():
        N.abort('%s exists: failed runs are kept; rerun with a new --run N' % ckpt)
    REC['checkpoint'] = str(ckpt)
    results, failed = {}, []
    timing = {}
    with mpc.Pool(N.NPROC, initializer=R._init, initargs=(tabs,)) as pool:
        # ---- stage R0 ------------------------------------------------------------------------------------------------
        hdr('stage R0: grid point 0 (M_WR = m_R) against %s' % ('Test BAU-L dry run 5 (synthetic)' if N.SYNTH
                                                                else 'Test BAU-L run 1'))
        tasks0 = N.tasks_for(0, G[0], N.SYNTH, 0)
        timing['R0'] = run_stage(pool, tasks0, results, failed, ckpt, 'stage R0', t_all)
        if failed:
            why = '(%d job(s) not usable: %s)' % (len(failed), ', '.join('%s %s: %s' % (f['card'], f['history'], f['why'])
                                                                       for f in failed))
            REC.update(failed=failed, r0=dict(pass_=False, reason=why))
            line = N.verdict_line(dict(tag=TAG, r0_failed=why))
            return finish(ctx, REC, results, line, ckpt, code=4)
        ref, info = N.r0_reference(N.SYNTH)
        if N.SYNTH and N.SYNTH_R0_FAIL:          # development only: perturb the reference in memory (R0-failure branch)
            e0 = next(e for e in ref['jobs']['L-II-U|H2']['exact'] if e.get('accepted'))
            e0['M'] = [float(x) * (1 + 1e-9) for x in e0['M']]
            info['perturbed'] = 'TSN_SYNTH_R0_FAIL: the first accepted exact point of L-II-U|H2 scaled by 1 + 1e-9'
            say('  TSN_SYNTH_R0_FAIL (development): %s' % info['perturbed'])
        rep = N.r0_compare({'%s|%s' % (c, h): results[(0, c, h)] for c, _ in N.CONE for h in N.HISTS}, ref)
        rep.update(reference=info)
        REC['r0'] = rep
        say('  R0: %s ; %d exact points compared ; max relative deviation %.3e ; per job %s'
            % ('PASS' if rep['pass'] else 'FAIL', rep['n_points'], rep['max_dev'],
               {kk: (v['n'], v['n_strict'], v['n_strict_ref']) for kk, v in rep['jobs'].items()}))
        for m in rep['mismatches']:
            say('    mismatch: %s' % m)
        if not rep['pass']:
            line = N.verdict_line(dict(tag=TAG, r0_failed='(%d mismatches; max dev %.3e)' % (len(rep['mismatches']),
                                                                                              rep['max_dev'])))
            return finish(ctx, REC, results, line, ckpt, code=4)
        # ---- stage grid (with the recorded variant H2-FIXED queued in the same pool) -----------------------------------
        kv = [k for k in N.H2F_KS if k in ks]
        G2 = {k: N.h2fixed_inputs(k) for k in kv}
        hdr('stage grid: grid points %s ; recorded variant H2-FIXED (H2 with T_RH = %.0e GeV) at grid points %s'
            % (ks[1:], N.T_RH_FIXED, kv))
        tasks, jid = [], len(tasks0)
        for k in ks[1:]:
            tt = N.tasks_for(k, G[k], N.SYNTH, jid)
            jid += len(tt)
            tasks += tt
        for k in kv:
            tt = N.tasks_h2fixed(k, G2[k], N.SYNTH, jid)
            jid += len(tt)
            tasks += tt
        timing['grid'] = run_stage(pool, tasks, results, failed, ckpt, 'stage grid', t_all)
        failed_var = [f for f in failed if f['history'] == 'H2F']
        failed = [f for f in failed if f['history'] != 'H2F']
        REC['failed_variant'] = failed_var
        if failed:
            why = '%d job(s) not usable: %s' % (len(failed), ', '.join('%s %s at k%d (%s)' % (f['card'], f['history'], f['k'],
                                                                                             f['why']) for f in failed))
            REC['failed'] = failed
            return finish(ctx, REC, results, N.verdict_line(dict(tag=TAG, incomplete=why)), ckpt, code=4)
        # ---- the decisive stage ----------------------------------------------------------------------------------------
        hdr('decisive stage S (protocol secs. 2.3-3)%s' % (' -- SYNTHETIC pins (Test S\'s chain)' if N.SYNTH else ''))
        t0 = time.time()
        pins = N.decisive_pins(N.SYNTH)
        chains = N.make_chains(pins)
        E = N.cell_edges()
        REC['decisive_pins'] = pins
        REC['corners'] = {k: v[1] for k, v in chains.items()}
        say('  pins %s ; corners %s ; cell edges %s' % (pins, {k: '%.6e' % v[1] for k, v in chains.items()},
                                                       ['%.6e' % e for e in E]))
        DEC = {}
        sets = [('decisive', N.strict_pred, N.SYNTH_EMPTY)]
        if N.SYNTH:
            sets.append(('coverage', N.coverage_pred, False))
        for set_name, pred, empty in sets:
            hdr('entries: %s (%s)' % (set_name, 'strict passes' if set_name == 'decisive' else
                                      'SYNTHETIC coverage predicate: accepted, R_hi > 0'))
            DEC[set_name] = decisive_stage(results, ks, G, pins, chains, E, pred, empty, s1_pass, card_holds,
                                           '[%s]' % set_name)
        hdr('recorded variant H2-FIXED (protocol sec. 2.7): cells only, grid points %s' % kv)
        try:
            H2F = variant_stage(results, kv, G2, pins, chains, E, s1_pass, failed_var)
        except Exception:                            # a recorded extra: its crash is reported, the run goes on
            traceback.print_exc(file=sys.stdout)
            H2F = dict(label=None, crashed=True, ks=kv)
        timing['decisive'] = time.time() - t0
        hdr('fixed-point search (every strict pass with its link mass in range: M = m_L1(p(M)); decisive with the cells)')
        t0 = time.time()
        FP = {}
        for set_name in DEC:
            try:
                FP[set_name] = fixed_point_iteration(pool, DEC[set_name], pins, chains, N.SYNTH, s1_pass)
            except Exception:
                traceback.print_exc(file=sys.stdout)
                FP[set_name] = dict(rows=[], label=dict(label='NOT COMPUTED'), n_converged=0, n=0, fragile=False,
                                    candidates=False, text='CRASHED', restored=True)
        timing['fixed_point'] = time.time() - t0
    dec = DEC['decisive']
    fp = FP['decisive']
    # decision D12 (adopted at the freeze): the decisive label is Test S's rule on the cell-consistent entries and the
    # converged strict fixed points together; the search is therefore part of the decisive stage, and its crash or a
    # worker that does not restore its state makes the run INCOMPLETE (rule 4).  The cells alone are recorded.
    if fp.get('text') == 'CRASHED' or not fp.get('restored', False):
        why = ('the fixed-point search %s (part of the decisive label, decision D12)'
               % ('crashed' if fp.get('text') == 'CRASHED' else 'had a worker that did not restore its state'))
        REC['decisive'] = {s: dict(labels=d['labels'], head=d['head']) for s, d in DEC.items()}
        REC['fixed_point'] = FP
        REC['h2_fixed'] = H2F
        REC['timing'] = timing
        return finish(ctx, REC, results, N.verdict_line(dict(tag=TAG, incomplete=why)), ckpt, code=4)
    union = fp['label_union']
    unres = fp['unresolved']
    n_unres_below = sum(1 for u in unres if u['below_grid'])
    head = N.decide_head(union['label'], len(unres), len(fp['errors']))    # rule 4 and sec. 3.2 (D11 refined, M1, M3)
    n_fp_strict = sum(1 for x in fp['rows'] if x.get('status') == 'converged' and x.get('strict_star'))
    cks = dict(dec['consistent_ks'])
    if n_fp_strict:
        cks['fixed points'] = n_fp_strict
    h2f_label = H2F['label']['label'] if H2F.get('label') else None
    V = dict(tag=TAG, head=head, decisive=union, consistent_ks=cks, cells=dec['labels']['decisive'],
             parity=fp['parity_union'], grid=[dec['per_k'][k]['summary'] for k in ks],
             r0_points=REC['r0']['n_points'], r0_max_dev=REC['r0']['max_dev'], grid_short=bool(unres),
             n_below=fp['n_below'], n_unres_below=n_unres_below, n_unres_bottom=len(unres) - n_unres_below,
             n_errors=len(fp['errors']), E_bottom=N.cell_edges()[-1], fp_text=fp['text'], fp_fragile=fp['fragile'],
             fp_candidates=fp['candidates'], branch=dec['labels']['branch'],
             h2f=(dict(label=h2f_label, n=H2F['label']['n']) if h2f_label else None),
             d2_sensitive=(N.d2_flag(union['label'], h2f_label) if h2f_label else False),
             variants={v: x['label'] for v, x in dec['labels']['variants'].items()}, pu=N.pu_of(head, card_holds))
    REC['head'] = head
    REC['pu'] = V['pu']
    REC['grid_short'] = dict(short=bool(unres), n_below=fp['n_below'], unresolved=unres, n_unres_below=n_unres_below)
    REC['search_errors'] = fp['errors']
    REC['h2_fixed'] = H2F
    REC['d2_sensitive'] = V['d2_sensitive']
    line = N.verdict_line(V)
    REC['decisive'] = {s: dict(labels=d['labels'], head=d['head'], grid_short=d['grid_short'], n_below=d['n_below'],
                               pu=d['pu'], consistent_ks=d['consistent_ks'],
                               per_k={k: dict(summary=v['summary'], entries=v['entries'], linkcap=v['linkcap'],
                                              capk=v['capk']) for k, v in d['per_k'].items()})
                       for s, d in DEC.items()}
    REC['fixed_point'] = FP
    if N.SYNTH and 'coverage' in DEC:
        cv = DEC['coverage']
        say('  coverage pass (synthetic): head %s ; labels %s ; fixed point %s'
            % (cv['head'], {k: v['label'] for k, v in cv['labels'].items() if isinstance(v, dict) and 'label' in v},
               FP['coverage']['text']))
    REC['timing'] = timing
    return finish(ctx, REC, results, line, ckpt, code=0)


def finish(ctx, REC, results, line, ckpt, code=0):
    REC['jobs'] = job_record(results)
    REC['verdict_line'] = line
    if pathlib.Path(ckpt).exists():
        REC['checkpoint_sha256'] = N.sha256_file(ckpt)
    hdr('VERDICT')
    say(line)
    N.write_json(ctx, REC)
    if code:
        sys.exit(code)
    return code


def main():
    ctx = N.startup('run', __file__)
    REC = dict(baul_reference=(N.BAUL_DRY5 if N.SYNTH else N.BAUL_RUN1))
    try:
        body(ctx, REC)
    except SystemExit:
        raise
    except Exception:
        traceback.print_exc(file=sys.stdout)
        last = traceback.format_exc().strip().splitlines()[-1]
        line = 'Test S-nu%s: INVALID (crash: %s)' % (TAG, last)
        hdr(line)
        REC['verdict_line'] = line
        try:
            N.write_json(ctx, REC)
        except Exception:
            traceback.print_exc(file=sys.stdout)
        sys.exit(9)


if __name__ == '__main__':
    main()
