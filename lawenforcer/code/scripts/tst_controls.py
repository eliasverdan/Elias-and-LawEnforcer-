"""tst_controls.py -- Test S-nu-T, the controls of the protocol (sec. 4) that run before tst_run.py:

  C0   pins: the imported and recorded frozen scripts, the records read (Test S-nu run 1, its checkpoint and controls,
       Test S's records, Test S-nu's synthetic dry run 14 and its checkpoint), the prefixes of Test BAU, Test BAU-L,
       Test S and Test S-nu (recomputed), this protocol's prefix (enforced in a real run), the runtime, Test BAU's K0, the
       provenance flags of the records read, and no switch of another test set in the environment;
  T1   the tail rebinding: (a) install and restore by identity; (b) its composition with Test S-nu's M_WR rebinding and
       Test BAU-L's install for the charts L, U and Y (every name carries its value inside, everything restored after);
       (c) inside spawned workers, for every tail threshold of the test and both histories, the frozen exact evaluator's
       tail set equals {i : M_i/T_c > z or M_i > M_WR/3} on 30 synthetic type-I spectra at grid point 3 (at least 5 with
       a state at 1 < z_start <= 3), and TAIL_Z is restored; (d) a forced failure of the job wrapper restores every name;
  T2   the static audit: every line of the pinned files that mentions TAIL_Z (bau_common lines 386, 1564, 1623 only),
       no by-value import of a rebound name, and Test S-nu's own audit of its M_WR-rebound names (33 pairs);
  T3   the reproduction at the unvaried rule: Test S-nu run 1's 42 carriers (17 cell entries with the full exact point of
       its checkpoint; 25 fixed points with their converged step) re-evaluated at z = 3 through the evaluation path of
       design A, and the fixed points also through the search path (tst_fp_job) and through Test S-nu's frozen
       tsn_fp_job: every recorded number to 1e-12 relative (expected 0), every flag equal; the carriers' sigma recomputed
       with Test S-nu's sigma_row equals the recorded sigma (1e-12; referee N6); the same for the synthetic carriers of
       Test S-nu's synthetic dry run 14.  This uses only results that Test S-nu has already published;
  T4   the temperature bookkeeping of design A2: inside spawned workers, at every factor x and in both histories, the
       scaled histories carry x times the temperatures, and with TAIL_Z = 3/x the exact evaluator's tail set equals the
       unscaled classification and its staged set {i : M_i/T_c,scaled <= 30} on 30 synthetic spectra;
  T5   the fixed-point loop: on Test S-nu's synthetic dry run 14, the decisive stage rebuilt from its checkpoint
       (tsn_run.decisive_stage, synthetic pins) equals the record's entries, and the search loop of this test at z = 3
       (tst_fp_job) gives exactly the rows, statuses, steps and labels of Test S-nu's frozen loop (tsn_run with
       tsn_fp_job) and of the record; the extra detail evaluations agree with the converged steps;
  S2T  the decisive-stage logic on hand-built cases: the head, the union of cells, fixed points and carriers (a FULL
       reported as OVERLAP, referee S2), design A's summary (reproduction, the deduction check, strict counts, the
       evaluation errors per column, referee S1), the TEMPERATURE labels (classification held, per history, referee N5),
       the interior count, the qualifier of protocol sec. 3.3 for every head (referee M1, N11), the CELL-ONLY flag
       (referee S4), the producer z_start profile (referee S5), the verdict line, the R0 comparison on Test S-nu's
       synthetic checkpoint (itself: pass; four broken copies: fail), the carrier comparison (two broken copies: fail) and
       the carriers' sigma check (a broken copy: fail).

Nothing here evaluates a T0 spectrum under a varied tail rule: T1 and T4 use synthetic spectra, T3 re-evaluates the
recorded carriers at the frozen rule (z = 3, x = 1) only, T5 uses Test S-nu's synthetic texture at z = 3.

Usage (Codex CPython 3.12.14, PYTHONIOENCODING=utf-8):
  python tst_controls.py --run N              (real run: only after the freeze)
  TST_DRY=1 python tst_controls.py --run N    (development: writes to SR/notes/test_s_nu_tail_2026-10-14/dry/)
"""
import sys
import json
import math
import copy
import time
import pathlib
import traceback
import multiprocessing

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import tst_common as S  # noqa: E402

B, L, T, N, NR, R, np = S.B, S.L, S.T, S.N, S.NR, S.R, S.np
say, hdr = S.say, S.hdr
CTRL = {}
N_SYN = 30
S_CTRL_T = 20261014000                    # synthetic spectra of T1 and T4: numpy default_rng(S_CTRL_T + 10 k)


def check(tag, cond, detail=''):
    say(('  [PASS] ' if cond else '  [FAIL] ') + tag + (('   ' + detail) if detail else ''))
    return bool(cond)


def guarded(name):
    def deco(fn):
        def run(*a, **k):
            hdr(name)
            t0 = time.time()
            try:
                res = fn(*a, **k)
                if not isinstance(res, dict):
                    res = dict(pass_=bool(res))
            except Exception:
                traceback.print_exc(file=sys.stdout)
                res = dict(pass_=False, crashed=True)
            res['seconds'] = time.time() - t0
            res['pass'] = bool(res.get('pass_'))
            CTRL[name.split()[0]] = res
            say('-> %s: %s (%.1f s)' % (name.split()[0], 'PASS' if res['pass'] else
                                        ('CRASH' if res.get('crashed') else 'FAIL'), res['seconds']))
            return res
        return run
    return deco


# ======================================================================================================================
@guarded('C0 pins, prefixes, runtime, Test BAU K0, provenance of the records read')
def c0():
    ok = check('imported and recorded frozen scripts, records read, prefixes of Test BAU, Test BAU-L, Test S and Test S-nu',
               S.check_pins(say))
    rv = N.runtime_versions()
    ok &= check('runtime %s (expected %s)' % (rv['versions'], S.RUNTIME), rv['ok'])
    src = S.prefix_source()
    h, n = S.prefix_hash(src)
    if S.DRY:
        ok &= check('this protocol (%s): exactly one marker line (dry run: prefix %s reported, not enforced)'
                    % (src.name, h), n == 1)
    else:
        ok &= check('this protocol prefix = EXPECTED_SHA', n == 1 and h == S.EXPECTED_SHA, h)
    k0 = B.k0_check(say)
    ok &= check("Test BAU's K0 (runtime, dip_run.json and the typed inputs, Test BAU prefix)", k0['pass'])
    d = S.load_json(S.TSN_RUN1)
    ok &= check('Test S-nu run 1: run 1, not dry, not synthetic, prefix e49ee447..., written by tsn_common d927dc4a... and '
                'tsn_run 5777977d..., head OVERLAP, checkpoint sha256 as pinned',
                S._provenance_ok(d, False) and d.get('head') == 'OVERLAP'
                and d.get('checkpoint_sha256') == S.RECORDS[S.TSN_CKPT1])
    tc = S.load_json(S.TSN_CTRL1)
    ok &= check('Test S-nu controls run 1: run 1, not dry, every control passes, prefix e49ee447...',
                tc.get('run') == 1 and tc.get('dry') is False and tc.get('all_pass') is True
                and tc.get('frozen_prefix_sha256') == S.PREFIXES['Test S-nu'][1])
    d14 = S.load_json(S.TSN_DRY14)
    ok &= check("Test S-nu synthetic dry run 14: dry and synthetic, written by tsn_common a7e92ee1... (the frozen file with "
                "EXPECTED_SHA = 'TO_BE_FROZEN') and tsn_run 5777977d..., every grid point, checkpoint sha256 as pinned",
                S._provenance_ok(d14, True) and d14.get('grid', {}).get('ks') == list(N.GRID_K)
                and d14.get('checkpoint_sha256') == S.RECORDS[S.TSN_DRY14_CKPT])
    tsc = S.load_json(N.TSS_CTRL1)
    tsr = S.load_json(N.TSS_RUN1)
    ok &= check('Test S records: S1 structural PASS (controls run 1), the P_U card holds (run 1)',
                tsc.get('s1_structural_pass') is True and tsr.get('pu_card', {}).get('holds') is True)
    ok &= check('no switch of another test in the environment (TSN_*, BAUL_*, TSS_*, BAU_E_*)', not S.foreign_env())
    return dict(pass_=bool(ok), prefix=h, prefix_source=src.name, markers=n, runtime=rv)


# ======================================================================================================================
def synth_spectrum(rng, hist):
    """A synthetic type-I texture (Test BAU-E C2's construction): Dirac masses log-uniform in [1, 100] GeV (H1) or
    [0.3, 10] GeV (H2), Haar V and U, light masses log-uniform in [10^-12.5, 10^-10.5] GeV."""
    lo, hi = (0.0, 2.0) if hist == 'H1' else (-0.5, 1.0)
    D = np.sort(10 ** rng.uniform(lo, hi, 3))
    V = B.haar_unitary(rng)
    U = B.haar_unitary(rng)
    m = np.sort(10 ** rng.uniform(-12.5, -10.5, 3))
    return U @ np.diag(m) @ U.T, V, D


def t1_task(task):
    """In a worker: tail threshold z and the M_WR rebinding of grid point 3; the frozen exact evaluator's tail set on
    synthetic spectra against {i : M_i/T_c > z or M_i > M_WR/3}."""
    z, hist = task
    g = N.grid_inputs(S.K_R0)
    rng = np.random.default_rng(S_CTRL_T + 10 * 1 + (0 if hist == 'H1' else 1))
    bad = cover = disc = 0
    seen = None
    try:
        S.install_tail(z)
        N.install_mwr(g)
        try:
            seen = B.TAIL_Z
            T_c = B.HISTORIES[hist]['T_c']
            for _ in range(N_SYN):
                mh, V, D = synth_spectrum(rng, hist)
                o = B.exact_from_mhat(mh, V, D, ('I',), (0, 0, 0), hist, False, apply_cap=False, bands=False,
                                      options=False)
                M = o['M']
                bad += int(sorted(o['tail']) != S.tail_set(M, T_c, g['M'], z))
                cover += int(any(1.0 < M[i] / T_c <= 3.0 for i in range(3)))
                disc += int(sorted(o['tail']) != S.tail_set(M, T_c, g['M'], S.Z_FROZEN))
        finally:
            N.restore_mwr()
    finally:
        S.restore_tail()
    restored = bool(N.is_restored_mwr() and L.is_restored() and S.is_restored_tail())
    return z, hist, seen, bad, cover, restored, disc


def t4_task(task):
    """In a worker: design A2's scaled histories at grid point 3 with TAIL_Z = 3/x; tail set = the unscaled
    classification, staged set = {i : M_i/T_c,scaled <= 30}, the histories carry x times the temperatures."""
    x, hist = task
    g0 = N.grid_inputs(S.K_R0)
    g = S.scaled_inputs(g0, x)
    rng = np.random.default_rng(S_CTRL_T + 10 * 4 + (0 if hist == 'H1' else 1))
    bad_t = bad_s = 0
    scale_err = None
    try:
        S.install_tail(S.Z_FROZEN / x)
        N.install_mwr(g)
        try:
            T0 = g0['T_G'] if hist == 'H1' else g0['T_RH']
            Ts = B.HISTORIES[hist]['T_c']
            starts0 = g0['H1_T_starts'] if hist == 'H1' else (g0['T_RH'],)
            scale_err = max([abs(Ts / T0 - x)] + [abs(a / b - x) for a, b in zip(B.HISTORIES[hist]['T_starts'], starts0)])
            for _ in range(N_SYN):
                mh, V, D = synth_spectrum(rng, hist)
                o = B.exact_from_mhat(mh, V, D, ('I',), (0, 0, 0), hist, False, apply_cap=False, bands=False,
                                      options=False)
                M = o['M']
                bad_t += int(sorted(o['tail']) != S.tail_set(M, T0, g0['M'], S.Z_FROZEN))
                bad_s += int(list(o['staged']) != [i for i in (2, 1, 0) if M[i] / Ts <= B.ZMAX_STAGE])
        finally:
            N.restore_mwr()
    finally:
        S.restore_tail()
    restored = bool(N.is_restored_mwr() and L.is_restored() and S.is_restored_tail())
    return x, hist, scale_err, bad_t, bad_s, restored


def t1d_task(_):
    """In a worker: a forced failure of the job wrapper (no scan runs) restores every name."""
    g = N.grid_inputs(S.K_R0)
    tasks = N.tasks_for(S.K_R0, g, True, 0)
    jid, k, gg, ltask = tasks[0]
    out = S.tst_job((jid, k, gg, ltask, 2.0, True))
    return out[2] is None, out[7], bool(N.is_restored_mwr() and L.is_restored() and S.is_restored_tail())


@guarded('T1 the tail rebinding: install and restore, composition, the exact tail set in spawned workers, failure path')
def t1(pool):
    ok = True
    z0 = B.TAIL_Z
    S.install_tail(2.0)
    a = (B.TAIL_Z == 2.0 and B.TAIL_Z is not z0)
    S.restore_tail()
    a &= (B.TAIL_Z is z0 and S.is_restored_tail() and z0 == 3.0)
    ok &= check('(a) install_tail sets TAIL_Z; restore_tail restores the import-time object (3.0) by identity', a)
    good_b, txt = True, []
    g = N.grid_inputs(S.K_R0)
    for z in sorted(set(S.Z_A) | {S.Z_DECISIVE} | set(S.Z_B_RECORDED)):
        for chart in ('L', 'U', 'Y'):
            S.install_tail(z)
            N.install_mwr(g)
            L.install(chart, 'f1', g['cap'])
            try:
                good_b &= (B.TAIL_Z == z and B.TAIL_M == g['TAIL_M'] and N.state_mwr() == N.expected_state(g)
                           and B.IN['cap'] == g['cap'] and tuple(B.M_DELTA) == (g['M'],)
                           and B.VT_HI == (g['VT_HI_Y'] if chart == 'Y' else g['VT_HI_L']))
            finally:
                L.restore()
                N.restore_mwr()
                S.restore_tail()
            good_b &= bool(N.is_restored_mwr() and L.is_restored() and S.is_restored_tail())
        txt.append('%.6g' % z)
    ok &= check('(b) with Test S-nu\'s M_WR rebinding of grid point %d and Test BAU-L\'s install (charts L, U, Y) at '
                'z_tail %s: every name carries its value inside, everything restored after' % (S.K_R0, ', '.join(txt)),
                good_b)
    zs = sorted(set(S.Z_A) | {S.Z_DECISIVE} | set(S.Z_B_RECORDED), reverse=True)
    rows = pool.map(t1_task, [(z, h) for z in zs for h in N.HISTS])
    good_c = all(seen == z and bad == 0 and cover >= 5 and rest and (disc >= 1 or z not in (2.0, 1.0))
                 for z, h, seen, bad, cover, rest, disc in rows)
    for z, h, seen, bad, cover, rest, disc in rows:
        say('    z_tail %.6g %s: TAIL_Z in the worker %s ; tail-set mismatches %d/%d ; spectra with a state at 1 < '
            'z_start <= 3: %d ; tail set different from the one at z_tail 3: %d ; restored %s'
            % (z, h, seen, bad, N_SYN, cover, disc, rest))
    ok &= check('(c) inside spawned workers, at every tail threshold and in both histories: the exact evaluator\'s tail '
                'set = {i : M_i/T_c > z or M_i > M_WR/3} on %d synthetic spectra each (grid point %d inputs; at least 5 '
                'with a state at 1 < z_start <= 3; at z_tail 2 and 1 at least one whose tail set differs from the one '
                'at 3)' % (N_SYN, S.K_R0), good_c)
    rd = pool.map(t1d_task, [0])[0]
    ok &= check('(d) a forced failure inside the job wrapper (no scan) gives no result and restores the M_WR rebinding, '
                'Test BAU-L\'s overrides and TAIL_Z (%s)' % (rd,), rd[0] and all(rd[1].values()) and rd[2])
    ok &= check('the main process is restored', N.is_restored_mwr() and L.is_restored() and S.is_restored_tail())
    return dict(pass_=bool(ok), rows=rows)


# ======================================================================================================================
@guarded('T2 the static audit: TAIL_Z readers, by-value imports, Test S-nu\'s own audit')
def t2():
    ok = True
    ga, arep = S.static_audit_tail()
    for key, v in arep.items():
        say('    %-34s lines %s %s' % (key, v['lines'], '' if v['ok'] else '<- MISMATCH'))
    ok &= check('(a)-(b) TAIL_Z is mentioned only on bau_common lines 386 (definition), 1564 (fast objective) and 1623 '
                '(exact evaluator), and the only by-value import is bau_run line 13 (np, say, hdr; no rebound name)', ga)
    gn, nrep = N.static_audit()
    ok &= check('(c) Test S-nu\'s audit of its M_WR-rebound names (%d file-name pairs) holds unchanged (design A2 '
                'rebinds HISTORIES and T_G only through tsn_common.install_mwr)' % len(nrep), gn)
    return dict(pass_=bool(ok), audit=arep, tsn_audit_ok=gn)


# ======================================================================================================================
@guarded('T3 reproduction of the carriers at the unvaried rule (z = 3, x = 1): Test S-nu run 1 and its synthetic dry run 14')
def t3(pool):
    ok = True
    out = {}
    for synth in (False, True):
        tag = 'synthetic (dry run 14)' if synth else 'real (run 1)'
        car, info = S.load_carriers(synth)
        ci = S.attach_checkpoint_points(car, synth)
        say('  %s: %d carriers (%d cell entries, %d fixed points, %d chart points) from %s ; checkpoint points matched %d'
            % (tag, info['n'], info['n_cell'], info['n_fp'], info['n_chart_points'], info['path'], ci['n_matched']))
        tasks = [S.eval_task(c, S.Z_FROZEN, 1.0, synth, full=True, eid=c['i']) for c in car]
        res = {}
        for eid, r, secs in pool.imap_unordered(S.tst_eval, tasks):
            res[eid] = r
        worst, bad, rest = 0.0, [], True
        for c in car:
            r = res[c['i']]
            rest &= bool(r.get('restored'))
            good, dev, why = S.repro_check(c, r)
            worst = max(worst, dev)
            if not good:
                bad.append((c['i'], c['kind'], why[:4]))
        ok &= check('%s: design A\'s evaluation path at z = 3 reproduces every carrier (cells: entry and full exact point of '
                    'the checkpoint; fixed points: the converged step): max relative deviation %.1e, mismatches %d, '
                    'workers restored %s' % (tag, worst, len(bad), rest), not bad and worst <= S.REPRO_TOL and rest,
                    str(bad[:3]) if bad else '')
        # the fixed points also through the search path (tst_fp_job at z = 3) and Test S-nu's frozen tsn_fp_job
        fps = [c for c in car if c['kind'] == 'fp']
        t_s = [N.fp_task(c['i'], c['M_eval'], dict(card=c['card'], sgn=c['sgn'], history=c['hist'], u=c['u'],
                                                   cls=c['cls']), synth) + (S.Z_FROZEN, False) for c in fps]
        t_f = [x[:9] for x in t_s]
        rs = {fid: r for fid, r, _ in pool.imap_unordered(S.tst_fp_job, t_s)}
        rf = {fid: r for fid, r, _ in pool.imap_unordered(N.tsn_fp_job, t_f)}
        worst2, bad2 = 0.0, []
        for c in fps:
            a, b = rs[c['i']], rf[c['i']]
            same = (S.norm({kk: v for kk, v in a.items() if kk != 'z_tail'}) == S.norm(b))
            exp = c['expected']
            dv, why = S.compare_fields(dict(M_sorted=sorted(abs(float(x)) for x in (a.get('M') or [])), R_lo=a.get('R_lo'),
                                            R_core_lo=a.get('R_core_lo'), Delta=a.get('Delta'), y_t_PS=a.get('y_t_PS'),
                                            strict=a.get('strict'), accepted=a.get('accepted'), exists=a.get('exists')),
                                       exp, num=('R_lo', 'R_core_lo', 'Delta', 'y_t_PS'), vec=('M_sorted',),
                                       exact=('strict', 'accepted', 'exists'))
            worst2 = max(worst2, dv)
            if not same or why or a.get('z_tail') != S.Z_FROZEN or not a.get('restored'):
                bad2.append((c['i'], same, why[:3], a.get('z_tail')))
        ok &= check('%s: the %d fixed points through the search path (tst_fp_job, z = 3) equal Test S-nu\'s frozen '
                    'tsn_fp_job field for field and the converged steps (max relative deviation %.1e)'
                    % (tag, len(fps), worst2), not bad2 and worst2 <= S.REPRO_TOL, str(bad2[:3]) if bad2 else '')
        # the carriers' sigma recomputed (referee N6): Test S-nu's sigma_row at the recorded spectrum and W_R mass
        pins = N.decisive_pins(synth)
        chains = N.make_chains(pins)
        sg_ok, sg_dev, sg_bad, _ = S.check_carrier_sigma(car, pins, *chains['primary'])
        ok &= check('%s: every carrier\'s sigma recomputed with Test S-nu\'s sigma_row (%s pins, Test S\'s primary chain) '
                    'equals the recorded sigma and flag (max relative deviation %.1e)'
                    % (tag, 'synthetic' if synth else 'Test S\'s', sg_dev), sg_ok, str(sg_bad[:3]) if sg_bad else '')
        # the published producer positions (no new rule: z_start of the dominant state at the carrier's own W_R mass)
        zd = [(c['kind'], res[c['i']].get('z_dom'), c['sigma']) for c in car]
        zc = [z for k_, z, s in zd if k_ == 'cell' and z is not None]
        zf = [z for k_, z, s in zd if k_ == 'fp' and z is not None]
        say('  %s: producer z_start = M_dom/T_c at the carrier\'s own W_R mass (frozen rule): cells %s, fixed points %s'
            % (tag, ('[%.6f, %.6f]' % (min(zc), max(zc))) if zc else '-', ('[%.6f, %.6f]' % (min(zf), max(zf))) if zf
               else '-'))
        out['synthetic' if synth else 'real'] = dict(n=info['n'], n_cell=info['n_cell'], n_fp=info['n_fp'],
                                                     max_dev=worst, max_dev_fp=worst2, mismatches=bad[:10],
                                                     z_cells=(min(zc), max(zc)) if zc else None,
                                                     z_fp=(min(zf), max(zf)) if zf else None)
    if out.get('real'):
        ok &= check('real carriers: 17 cell entries and 25 fixed points (Test S-nu run 1, sigma >= sigma_hi)',
                    out['real']['n_cell'] == 17 and out['real']['n_fp'] == 25)
    return dict(pass_=bool(ok), **out)


# ======================================================================================================================
@guarded('T4 the temperature bookkeeping of design A2 (scaled histories, classification held) in spawned workers')
def t4(pool):
    rows = pool.map(t4_task, [(x, h) for x in S.X_A2 for h in N.HISTS])
    good = all(err is not None and err < 1e-12 and bt == 0 and bs == 0 and rest for x, h, err, bt, bs, rest in rows)
    for x, h, err, bt, bs, rest in rows:
        say('    x %.6g %s: temperature scale error %.1e ; tail mismatches %d/%d ; staged mismatches %d/%d ; restored %s'
            % (x, h, err if err is not None else float('nan'), bt, N_SYN, bs, N_SYN, rest))
    ok = check('at every factor and in both histories: the histories carry x times the temperatures, the tail set is '
               'the unscaled classification (TAIL_Z = 3/x) and the staged set follows the scaled temperature', good)
    ok &= check('the main process is restored', N.is_restored_mwr() and L.is_restored() and S.is_restored_tail())
    return dict(pass_=bool(ok), rows=rows)


# ======================================================================================================================
FP_FROZEN_KEYS = ('k', 'also_at', 'sources', 'parities', 'M', 'm_L1', 'cell', 'consistent', 'sigma_grid', 'status',
                  'steps', 'start', 'exit', 'M_next', 'M_line', 'M_star', 'strict_star', 'M_p', 'sigma_star', 'flag_star',
                  'r_star', 'linkcap_sigma_star')


@guarded('T5 the fixed-point loop at z = 3 equals Test S-nu\'s frozen loop and its synthetic record (dry run 14)')
def t5(pool):
    ok = True
    d14 = S.load_json(S.TSN_DRY14)
    jobs, info = S.checkpoint_jobs(True, tuple(N.GRID_K))
    results = {}
    for (k, key), v in jobs.items():
        card, hist = key.split('|')
        results[(k, card, hist)] = dict(res=v['res'], summary=v['summary'], extra=v['extra'], seconds=v['seconds'],
                                        jid=v['jid'])
    ok &= check('the synthetic checkpoint holds the 64 cone jobs of grid points 0-7 (H1, H2)', len(results) == 64)
    G = {k: N.grid_inputs(k) for k in N.GRID_K}
    pins = N.decisive_pins(True)
    chains = N.make_chains(pins)
    E = N.cell_edges()
    tsc = S.load_json(N.TSS_CTRL1)
    tsr = S.load_json(N.TSS_RUN1)
    s1_pass = bool(tsc.get('s1_structural_pass'))
    card_holds = bool(tsr.get('pu_card', {}).get('holds'))
    dec = NR.decisive_stage(results, list(N.GRID_K), G, pins, chains, E, N.strict_pred, False, s1_pass, card_holds,
                            '[T5 rebuild]')
    rec_pk = d14['decisive']['decisive']['per_k']
    same_ent = True
    for k in N.GRID_K:
        a = S.norm(dec['per_k'][k]['entries'])
        b = rec_pk[str(k)]['entries']
        same_ent &= (a == b)
    ok &= check('the decisive stage rebuilt from the checkpoint (tsn_run.decisive_stage, synthetic pins) equals the '
                'record\'s entries at every grid point (spectra, links, sigma rows)', same_ent)
    fp_frozen = NR.fixed_point_iteration(pool, dec, pins, chains, True, s1_pass)
    fp_mine = S.fixed_point_iteration(pool, dec, pins, chains, True, s1_pass, S.Z_FROZEN)
    ra = [S.norm({kk: r.get(kk) for kk in FP_FROZEN_KEYS}) for r in fp_frozen['rows']]
    rb = [S.norm({kk: r.get(kk) for kk in FP_FROZEN_KEYS}) for r in fp_mine['rows']]
    rr = [{kk: r.get(kk) for kk in FP_FROZEN_KEYS} for r in d14['fixed_point']['decisive']['rows']]
    same_rows = (ra == rb)
    same_rec = (rb == rr)
    labs = (S.norm(fp_frozen['label']) == S.norm(fp_mine['label'])
            and S.norm(fp_frozen['label_union']) == S.norm(fp_mine['label_union'])
            and S.norm(fp_frozen['parity_union']) == S.norm(fp_mine['parity_union'])
            and fp_frozen['unresolved'] == fp_mine['unresolved'] and fp_frozen['errors'] == fp_mine['errors']
            and fp_frozen['text'] == fp_mine['text'])
    ok &= check('the search loop of this test at z = 3 gives the frozen loop\'s rows field for field (%d chart points, '
                'statuses %s), labels, unresolved passes and errors' % (len(rb), sorted({r['status'] for r in rb})),
                same_rows and labs)
    ok &= check('both equal the rows recorded in the synthetic dry run 14', same_rec and len(rr) == len(rb))
    nd = sum(1 for r in fp_mine['rows'] if r.get('status') == 'converged' and r.get('strict_star'))
    ok &= check('the detail evaluation at M* of the %d converged strict fixed points agrees with the converged step; '
                'every worker restored' % nd, fp_mine['n_detail_bad'] == 0 and fp_mine['restored'] and fp_frozen['restored'])
    return dict(pass_=bool(ok), n_rows=len(rb), n_detail=nd, text=fp_mine['text'])


# ======================================================================================================================
def _ev(strict, tail, R_lo=2.0, M=(1.0, 2.0, 3.0), z_dom=2.5, ok=True, **kw):
    d = dict(ok=ok, strict=strict, tail=tail, R_lo=R_lo, R_hi=3.0, R_core_lo=R_lo, R_core_hi=3.0, M=list(M), DL2=False,
             z_dom=z_dom, DL2_max=0.1)
    d.update(kw)
    return d


@guarded('S2T the decisive-stage logic on hand-built cases; R0 and carrier comparisons on recorded copies')
def s2t():
    ok = True
    # (a) the head
    cases = [(('OVERLAP', 0, 0), 'EDGE-ROBUST'), (('FULL', 1, 1), 'EDGE-ROBUST'), (('MARGINAL', 0, 0), 'EDGE-DEPENDENT'),
             (('FAIL', 0, 0), 'EDGE-DEPENDENT'), (('EMPTY', 0, 0), 'EDGE-DEPENDENT'),
             (('EMPTY', 1, 0), 'INCONCLUSIVE (grid short)'), (('MARGINAL', 0, 2), 'INCONCLUSIVE (search errors)'),
             (('FAIL', 1, 1), 'INCONCLUSIVE (grid short; search errors)'),
             (('MARGINAL (S1 STRUCTURAL FAIL)', 0, 0), 'INCONCLUSIVE (S1)')]
    got = [S.edge_head(*a) for a, _ in cases]
    oka = got == [w for _, w in cases] and all(h in S.READINGS for h in got)
    ok &= check('(a) the head: OVERLAP, FULL -> EDGE-ROBUST (unresolved passes and errors do not matter); MARGINAL, FAIL, '
                'EMPTY -> EDGE-DEPENDENT, or INCONCLUSIVE with an unresolved pass or a search error; S1 failure -> '
                'INCONCLUSIVE (S1): %s' % got, oka)
    # (b) the union of cells, fixed points and carriers (Test S's rule, the FULL condition with the smallest link cap)
    hi_, lo_ = T.SIGMA_HI, T.SIGMA_LO

    def rows(sigs):
        return [dict(sigma=s, flag='OK') for s in sigs]
    cap_hi, cap_lo = dict(sigma=3.0, flag='OK'), dict(sigma=1.0, flag='OK')

    def dec_of(rc, cc, rp=None):
        return dict(rows_c=rc, caps_c=cc, rows_par=rp or {'P': rc, 'PZ': {}})

    def fp_of(fr, fc, fpp=None, fcp=None):
        return dict(fp_rows=fr, fp_caps=fc, fp_rows_par=fpp or {'P': fr, 'PZ': []}, fp_caps_par=fcp or {'P': fc, 'PZ': []})

    def car_of(cr, cc, crp=None, ccp=None):
        return (cr, cc, crp or {'P': cr, 'PZ': []}, ccp or {'P': cc, 'PZ': []})
    ul = [S.union_labels(dec_of({3: rows([1.0])}, {3: cap_lo}), fp_of([], []), car_of([], []), True)[0],
          S.union_labels(dec_of({3: rows([1.0])}, {3: cap_lo}), fp_of(rows([2.5]), [cap_lo]), car_of([], []), True)[0],
          S.union_labels(dec_of({}, {}), fp_of([], []), car_of(rows([5.0]), [cap_lo]), True)[0],
          S.union_labels(dec_of({4: rows([3.0])}, {4: cap_hi}), fp_of(rows([2.5]), [cap_hi]), car_of(rows([5.0]), [cap_hi]),
                         True)[0],
          S.union_labels(dec_of({4: rows([3.0])}, {4: cap_hi}), fp_of(rows([2.5]), [cap_hi]), car_of(rows([5.0]), [cap_lo]),
                         True)[0],
          S.union_labels(dec_of({}, {}), fp_of([], []), car_of([], []), True)[0],
          S.union_labels(dec_of({3: rows([0.2])}, {3: cap_lo}), fp_of(rows([0.3]), [cap_lo]), car_of([], []), True)[0],
          S.union_labels(dec_of({4: rows([hi_ * (1 - 1e-12)])}, {4: cap_lo}), fp_of([], []), car_of([], []), True)[0]]
    ub = [x['label'] for x in ul]
    par = S.union_labels(dec_of({3: rows([1.0])}, {3: cap_lo}, {'P': {3: rows([1.0])}, 'PZ': {}}),
                         fp_of(rows([2.5]), [cap_lo], {'P': [], 'PZ': rows([2.5])}, {'P': [], 'PZ': [cap_lo]}),
                         car_of([], []), True)[1]
    par_full = S.union_labels(dec_of({4: rows([3.0])}, {4: cap_hi}, {'P': {4: rows([3.0])}, 'PZ': {}}),
                              fp_of(rows([2.5]), [cap_hi], {'P': rows([2.5]), 'PZ': []}, {'P': [cap_hi], 'PZ': []}),
                              car_of([], []), True)[1]
    okb = (ub == ['MARGINAL', 'OVERLAP', 'OVERLAP', 'OVERLAP', 'OVERLAP', 'EMPTY', 'FAIL', 'MARGINAL']
           and [x['full_condition'] for x in ul] == [False, False, False, True, False, False, False, False]
           and S.shown(ul[3]) == 'OVERLAP (FULL condition met)' and S.shown(ul[4]) == 'OVERLAP'
           and par['P']['label'] == 'MARGINAL' and par['PZ']['label'] == 'OVERLAP'
           and par_full['P']['label'] == 'OVERLAP' and par_full['P']['full_condition'] is True
           and par_full['PZ']['label'] == 'EMPTY' and par_full['PZ']['full_condition'] is False)
    ok &= check('(b) Test S\'s rule on the union of cells, fixed points and carriers (a carrier or a fixed point alone '
                'can carry OVERLAP; the FULL condition (every row and every link-cap row >= sigma_hi) is reported as '
                'OVERLAP with full_condition recorded, referee S2; EMPTY; thresholds inclusive) and per X-parity (a FULL '
                'there demoted too): %s ; P %s, P o Z2^L %s' % (ub, par['P']['label'], par['PZ']['label']), okb)
    # (c) design A's summary on hand-built evaluations
    car = [dict(i=0, kind='cell', k=3, M_eval=2.3e13, hist='H1', card='L-II-U', sigma=2.5, parities=['P'],
                expected=dict(M_sorted=[1.0, 2.0, 3.0], R_lo=2.0, R_core_lo=2.0, Delta=1.0, y_t_PS=0.5, sin2=0.3, avt=1e-10,
                              strict=True, accepted=True, exists=True),
                expected_exact=None),
           dict(i=1, kind='fp', k=5, M_eval=1.8e13, hist='H1', card='L-II-U', sigma=6.0, parities=['P'],
                expected=dict(M_sorted=[1.0, 2.0, 3.0], R_lo=2.0, R_core_lo=2.0, Delta=1.0, y_t_PS=0.5, strict=True,
                              accepted=True, exists=True))]
    base3 = dict(_ev(True, [2], R_lo=2.0), M_sorted=[1.0, 2.0, 3.0], Delta=1.0, y_t_PS=0.5, accepted=True, exists=True)
    exact0 = {f: 1.0 for f in S.EVAL_NUM}
    exact0.update({f: [1.0, 2.0, 3.0] for f in S.EVAL_VEC})
    exact0.update({f: 0 for f in S.EVAL_EXACT})
    exact0['doublet'] = {f: 0.5 for f in N.R0_DOUBLET}
    car[0]['expected_exact'] = copy.deepcopy(exact0)
    ares = {}
    for c in car:
        b = dict(base3)
        if c['kind'] == 'cell':
            b.update(sin2=0.3, avt=1e-10, exact=copy.deepcopy(exact0))
        ares[(c['i'], 'z', 3.0)] = b
        for z in S.Z_A[1:]:
            if c['kind'] == 'fp' and z >= 2.1:              # tail set unchanged: identical numbers (the deduction)
                ares[(c['i'], 'z', z)] = dict(base3)
            else:                                           # producer now tail: not strict
                ares[(c['i'], 'z', z)] = dict(base3, strict=False, tail=[1, 2], R_core_lo=0.01)
        for x in S.X_A2:
            ares[(c['i'], 'x', x)] = dict(base3, strict=(c['kind'] == 'fp' and x in S.X_PRIMARY), tail=[2])
    A = S.summarise_design_a(car, ares)
    okc = (A['repro']['ok'] and A['repro']['max_dev'] == 0.0
           and [A['z']['%.6g' % z]['n_strict'] for z in S.Z_A] == [2, 1, 1, 0, 0]
           and [A['z']['%.6g' % z]['n_unchanged'] for z in S.Z_A] == [2, 1, 1, 0, 0]
           and all(A['z']['%.6g' % z]['deduction_bad'] == 0 for z in S.Z_A)
           and A['temperature']['label'] == 'TEMPERATURE-ROBUST' and A['temperature']['n_primary'] == 1
           and A['temperature']['by_history']['H1']['n_primary'] == 1 and A['temperature']['by_history']['H2']['n'] == 0
           and A['temperature']['by_history']['H2']['label'] == 'NO CARRIER'
           and A['temperature']['n_all'] == 0 and all(A['x']['%.6g' % x]['classification_moved'] == 0 for x in S.X_A2))
    a2 = copy.deepcopy(ares)
    a2[(1, 'z', 2.9)]['R_lo'] = 2.0000001                   # unchanged tail set but different numbers: deduction fails
    a2[(0, 'z', 3.0)]['M_sorted'] = [1.0, 2.0, 3.0000001]   # the reproduction fails
    a2[(1, 'x', 1.0 / 1.4)]['strict'] = False               # no carrier strict at all three primary factors
    a2[(0, 'x', 2.0)]['tail'] = [1, 2]                      # the classification moved
    A2 = S.summarise_design_a(car, a2)
    okc &= (not A2['repro']['ok'] and A2['z']['2.9']['deduction_bad'] == 1
            and A2['temperature']['label'] == 'TEMPERATURE-FRAGILE' and A2['x']['2']['classification_moved'] == 1)
    okc &= (A['n_errors_z'] == {k_: 0 for k_ in A['z']} and A['n_errors_x'] == 0 and A['n_moved_x'] == 0)
    a3 = copy.deepcopy(ares)
    a3[(1, 'z', 2.0)] = dict(ok=False, error='forced')     # an error at a threshold column (referee S1)
    a3[(0, 'x', 0.5)] = dict(ok=False, error='forced')     # an error at a temperature column
    a3[(1, 'x', 1.4)]['tail'] = [1, 2]                     # strict, but the classification moved: not counted (N5)
    A3 = S.summarise_design_a(car, a3)
    okc &= (A3['n_errors_z']['2'] == 1 and sum(A3['n_errors_z'].values()) == 1 and A3['n_errors_x'] == 1
            and A3['n_moved_x'] == 1 and A3['x']['1.4']['n_strict'] == 0 and A3['x']['0.5']['n_errors'] == 1
            and not S.strict_held(a3, 1, 1.4) and S.strict_held(a3, 1, 1.0 / 1.4)
            and A3['temperature']['label'] == 'TEMPERATURE-FRAGILE' and len(A3['errors']) == 2)
    ok &= check('(c) design A\'s summary: the reproduction, strict counts and unchanged tail sets per threshold, the '
                'deduction check, the TEMPERATURE labels (Test BAU-E\'s rule), the classification check and the evaluation '
                'errors per column (a threshold-column error and a temperature-column error counted; a moved '
                'classification counts as not strict, referee S1, N5); a broken copy of each is detected', okc)
    # (d) the interior count
    dec = dict(per_k={3: [dict(link=dict(consistent=True), z_dom=1.5, row=dict(sigma=3.0)),
                          dict(link=dict(consistent=True), z_dom=1.95, row=dict(sigma=1.0)),
                          dict(link=dict(consistent=False), z_dom=1.0, row=dict(sigma=9.0))]})
    dec['per_k'] = {k: dict(entries=v) for k, v in dec['per_k'].items()}
    fp = dict(rows=[dict(status='converged', strict_star=True, z_dom_star=1.2, sigma_star=5.0),
                    dict(status='converged', strict_star=False, z_dom_star=1.0, sigma_star=5.0),
                    dict(status='left the range')])
    ic = S.interior_counts(dec, fp, car, {(0, 'z', 2.0): dict(ok=True, strict=True, z_dom=1.95)}, 2.0)
    okd = (ic['n'] == 4 and ic['n_interior'] == 2 and ic['n_hi'] == 3 and ic['n_interior_hi'] == 2
           and ic['z_range'] == (1.2, 1.95))
    ok &= check('(d) the interior count (producer z_start < z_tail - 0.1; cells, strict fixed points and strict '
                'carriers): %s' % ic, okd)
    # (e) the verdict line on hand-built results
    E = N.cell_edges()
    zord = ['%.6g' % z for z in S.Z_A]
    Ah = dict(n=42, n_hi=42, z_order=zord, repro=dict(ok=True, max_dev=0.0), source='Test S-nu run 1',
              z={k: dict(n_strict=n, n_unchanged=u, deduction_bad=0) for k, n, u in zip(zord, (42, 21, 7, 0, 0),
                                                                                         (42, 21, 7, 0, 0))},
              n_errors_z={k: 0 for k in zord}, n_errors_x=0, n_moved_x=0,
              temperature=dict(label='TEMPERATURE-ROBUST', n=42, n_primary=30, n_all=20,
                               by_history=dict(H1=dict(label='TEMPERATURE-ROBUST', n=38, n_primary=28, n_all=18),
                                               H2=dict(label='TEMPERATURE-ROBUST', n=4, n_primary=2, n_all=2))))
    D = dict(label='OVERLAP', n=12, sigma_min=1.9, sigma_median=3.0, sigma_max=40.0, cap_sigma=1.1, n_capped=0,
             n_excluded=0, full_condition=False)
    zp = dict(z=2.0, n=5, min=0.5, median=1.99, max=1.9999999, n_edge=4, n_above=0)
    V = dict(tag=' (SYNTHETIC)', head='EDGE-ROBUST', z=2.0, decisive=D, ks_text='k2-k7', ks=[2, 3, 4, 5, 6, 7],
             consistent_ks={3: 2, 'fixed points': 10},
             parity=dict(P=dict(label='OVERLAP', n=11), PZ=dict(label='MARGINAL', n=1)), cells=dict(label='OVERLAP', n=2),
             fp_text='OVERLAP (10 converged strict fixed points)', interior=dict(n_interior=8, n_known=12, n_interior_hi=7,
                                                                                    n_hi=10),
             grid=[dict(k=3, M=N.GRID_M[3], n_strict=5, by_card={c: 1 for c, _ in N.CONE}, n_unique=5, n_consistent=2,
                        n_branch=2, n_lighter=1, n_below=0, n_above=0, best_sigma=3.0)],
             recorded=[dict(z=1.0, label='MARGINAL', n=3, sigma_max=1.5, n_cells=1, n_fp=2, n_car=0, grid_short=False,
                            n_errors=0, n_aerr=0, zprof=dict(zp, z=1.0, max=0.9999999, n_edge=3))],
             A=Ah, r0_points=1100, r0_max_dev=0.0, grid_short=False, n_below=0, E_bottom=E[-1], n_errors=0, n_aerr=0,
             zprof=zp, z1_label='MARGINAL', sigma_dev=0.0)
    l1 = S.verdict_line(V)
    V1b = copy.deepcopy(V)                      # FULL demoted, z_tail 1 OVERLAP, CELL-ONLY and FIXED-POINT-FRAGILE set
    V1b['decisive'].update(full_condition=True)
    V1b.update(z1_label='OVERLAP', cell_only=True, fp_fragile=True)
    V1b['A']['n_errors_z']['2'] = 1
    V1b['A']['n_errors_z']['2.9'] = 2
    V1b['A'].update(n_errors_x=3, n_moved_x=1)
    l1b = S.verdict_line(V1b)
    V2 = copy.deepcopy(V)
    V2.update(head='EDGE-DEPENDENT', recorded=[dict(z=1.0, failed='2 jobs not usable')], z1_label=None)
    V2['decisive']['label'] = 'MARGINAL'
    l2 = S.verdict_line(V2)
    V3 = copy.deepcopy(V2)
    V3.update(head='INCONCLUSIVE (grid short)', grid_short=True, n_below=2, n_unres_below=1)
    l3 = S.verdict_line(V3)
    l4 = S.verdict_line(dict(tag='', r0_failed='(3 mismatches)'))
    l5 = S.verdict_line(dict(tag='', repro_failed='(1 carrier)'))
    l6 = S.verdict_line(dict(tag='', incomplete='1 job not usable: L-II H1 at k4 z_tail 2'))
    l7 = S.verdict_line(dict(tag='', deduction_failed='(per threshold: {2.9: 1})'))
    l8 = S.verdict_line(dict(tag='', stage_a_failed='(a worker did not restore its state)'))
    l9 = S.verdict_line(dict(tag='', sigma_failed='(1 carrier(s))'))
    qi = '; qualifier: robust down to z_tail = 3/1.4 (record, sec. 1.4); z_tail = 2 undecided (Test S-nu-T INCONCLUSIVE)'
    oke = (l1.startswith('Test S-nu-T (SYNTHETIC): EDGE-ROBUST (z_tail 2: ') and 'the OVERLAP survives' in l1
           and 'z_tail 1 (recorded): MARGINAL (n 3' in l1 and 'strict at z_tail 3 / 2.9 / 2.14286 / 2 / 1: 42 / 21 / 7 / 0 / 0'
           in l1 and 'deduction check PASS' in l1 and 'carriers (Test S-nu run 1: 42, 42 with sigma >= sigma_hi)' in l1
           and 'temperatures (classification held): H1 TEMPERATURE-ROBUST (28 of 38), H2 TEMPERATURE-ROBUST (2 of 4) ; '
           'overall (some carrier in either history) TEMPERATURE-ROBUST (strict at x/1.4..x1.4: 30 of 42' in l1
           and 'stage-A errors at z_tail 2: 0 ; at the other threshold columns: 0 ;' in l1
           and 'producer z_start of the strict passes of stage B: 5 strict passes, max 1.9999999, 4 within 0.02 below '
           'z_tail, 0 above z_tail ;' in l1 and 'producer z_start: 5 strict passes, max 0.9999999, 3 within' in l1
           and 're-search at k2-k7' in l1 and l1.endswith('qualifier: edge-robust at z_tail = 2 (z_tail = 1: MARGINAL)')
           and 'labels computed' not in l1 and 'CELL-ONLY' not in l1
           and 'carriers that stay strict: OVERLAP (FULL condition met) [' in l1b
           and 'qualifier: edge-robust at z_tail = 2 and 1 ; CELL-ONLY ; FIXED-POINT-FRAGILE' in l1b
           and 'stage-A errors at z_tail 2: 1 ; at the other threshold columns: 2 ;' in l1b
           and 'classification moved 1 ; evaluation errors 3)' in l1b
           and l2.startswith('Test S-nu-T (SYNTHETIC): EDGE-DEPENDENT')
           and 'z_tail 1 (recorded): NOT COMPUTED (2 jobs not usable)' in l2
           and l2.endswith('qualifier: robust down to z_tail = 3/1.4 (record, sec. 1.4); edge-dependent at z_tail = 2 '
                           'within a re-search of grid points 2-7')
           and 'the re-search at grid points 2-7 finds' in l2
           and l3.startswith('Test S-nu-T (SYNTHETIC): INCONCLUSIVE (grid short)')
           and l3.endswith('z_tail = 2 undecided (Test S-nu-T INCONCLUSIVE) ; labels computed (not a verdict): MARGINAL')
           and 'grid short: yes (2 strict passes' in l3
           and l4 == 'Test S-nu-T: INCONCLUSIVE (controls: R0 (3 mismatches)) ' + qi
           and l5 == 'Test S-nu-T: INCONCLUSIVE (controls: reproduction (1 carrier)) ' + qi
           and l6 == ('Test S-nu-T: INCOMPLETE (1 job not usable: L-II H1 at k4 z_tail 2) ; qualifier: robust down to '
                      'z_tail = 3/1.4 (record, sec. 1.4); z_tail = 2 undecided (Test S-nu-T INCOMPLETE)')
           and l7 == 'Test S-nu-T: INCONCLUSIVE (controls: deduction (per threshold: {2.9: 1})) ' + qi
           and l8 == 'Test S-nu-T: INCONCLUSIVE (controls: stage A (a worker did not restore its state)) ' + qi
           and l9 == 'Test S-nu-T: INCONCLUSIVE (controls: sigma (1 carrier(s))) ' + qi)
    for ln in (l1, l1b, l2, l3, l4, l5, l6, l7, l8, l9):
        say('    ' + ln[:260] + (' ...' if len(ln) > 260 else ''))
    ok &= check('(e) the verdict line on ten hand-built results (EDGE-ROBUST with a recorded threshold; EDGE-ROBUST with a '
                'FULL condition, z_tail 1 OVERLAP, CELL-ONLY, FIXED-POINT-FRAGILE and stage-A errors; EDGE-DEPENDENT with a '
                'recorded threshold not computed; grid short; R0, reproduction, deduction, stage-A and sigma failures; '
                'INCOMPLETE), every one with the qualifier of protocol sec. 3.3', oke)
    # (h) the qualifier of protocol sec. 3.3 (referee M1, graded per N11), and the INVALID line's
    qs = [S.qualifier('EDGE-ROBUST', 'OVERLAP'), S.qualifier('EDGE-ROBUST', 'FULL'), S.qualifier('EDGE-ROBUST', 'MARGINAL'),
          S.qualifier('EDGE-ROBUST', None), S.qualifier('EDGE-DEPENDENT', 'EMPTY', [2, 3, 4, 5, 6, 7]),
          S.qualifier('EDGE-DEPENDENT', None, [3]), S.qualifier('INCONCLUSIVE (search errors)', 'OVERLAP'),
          S.qualifier('INVALID'), S.qualifier('INCOMPLETE (2 jobs)')]
    und = 'robust down to z_tail = 3/1.4 (record, sec. 1.4); z_tail = 2 undecided (Test S-nu-T %s)'
    okh = qs == ['edge-robust at z_tail = 2 and 1', 'edge-robust at z_tail = 2 and 1',
                 'edge-robust at z_tail = 2 (z_tail = 1: MARGINAL)', 'edge-robust at z_tail = 2 (z_tail = 1: NOT COMPUTED)',
                 'robust down to z_tail = 3/1.4 (record, sec. 1.4); edge-dependent at z_tail = 2 within a re-search of grid '
                 'points 2-7',
                 'robust down to z_tail = 3/1.4 (record, sec. 1.4); edge-dependent at z_tail = 2 within a re-search of grid '
                 'point 3', und % 'INCONCLUSIVE', und % 'INVALID', und % 'INCOMPLETE']
    ok &= check('(h) the qualifier for every head (EDGE-ROBUST graded by the recorded z_tail = 1 label; EDGE-DEPENDENT with '
                'the re-searched grid points; INCONCLUSIVE, INCOMPLETE, INVALID): %s' % qs, okh)
    # (i) CELL-ONLY (referee S4)
    r_hi, r_hi_x, r_lo = dict(sigma=2.5, flag='OK'), dict(sigma=9.0, flag='ABOVE-PLANCK'), dict(sigma=1.0, flag='OK')
    co = [S.cell_only('OVERLAP', [], []), S.cell_only('OVERLAP', [r_hi], []), S.cell_only('OVERLAP', [r_lo], [r_hi]),
          S.cell_only('OVERLAP', [r_lo], [r_hi_x]), S.cell_only('FULL', [r_lo], []), S.cell_only('MARGINAL', [], []),
          S.cell_only('OVERLAP', [dict(sigma=hi_, flag='SINGLE-SCALE-CAPPED')], [])]
    ok &= check('(i) CELL-ONLY: set iff the union is OVERLAP or FULL and no converged strict fixed point and no carrier '
                'reaches sigma_hi among the rows Test S labels (excluded flags ignored): %s' % co,
                co == [True, False, False, True, True, False, False])
    # (j) the producer z_start profile of the strict passes of stage B (referee S5)
    g3 = N.grid_inputs(3)

    def pt(zv, hist='H1', strict=True, dom=1):
        T_c = g3['T_G'] if hist == 'H1' else g3['T_RH']
        M = [1e5, 1e11, 1e14]
        M[dom] = zv * T_c
        return dict(accepted=True, R_lo=(2.0 if strict else 0.5), R_core_lo=2.0, DL2=False, hierarchical=True,
                    Delta=1.0, M=sorted(M) if dom == 1 else M, dominant=dom)
    res = {(3, 'L-II', 'H1'): dict(res=dict(exact=[pt(1.9999), pt(1.985), pt(1.5), pt(2.3), pt(1.99, strict=False)])),
           (3, 'L-II-U', 'H2'): dict(res=dict(exact=[pt(1.995, 'H2', dom=0)]))}
    prof = S.strict_z_profile(res, [3], {3: g3}, 2.0)
    okj = (prof['n'] == 5 and abs(prof['max'] - 2.3) < 1e-12 and prof['n_edge'] == 3 and prof['n_above'] == 1
           and abs(prof['min'] - 1.5) < 1e-12 and S.strict_z_profile({}, [3], {3: g3}, 2.0)['n'] == 0
           and S.zprof_text(S.strict_z_profile({}, [3], {3: g3}, 2.0)) == 'no strict pass')
    ok &= check('(j) the producer z_start profile of the strict passes of stage B (count, max, the count within 0.02 below '
                'z_tail, the count above it; non-strict points ignored): %s' % prof, okj)
    # (f) the R0 comparison on Test S-nu's synthetic checkpoint (grid point 3)
    ref, info = S.r0_reference(True)
    keys = ['%s|%s' % (c, h) for c, _ in N.CONE for h in N.HISTS]

    def as_results(d):
        return {kk: dict(res=dict(exact=copy.deepcopy(d['jobs'][kk]['exact']), stats=copy.deepcopy(d['jobs'][kk]['stats'])),
                         summary=copy.deepcopy(d['jobs'][kk]['summary'])) for kk in keys}
    rep0 = N.r0_compare(as_results(ref), ref)
    bad = []
    r1_ = as_results(ref)
    e0 = next(e for e in r1_['L-II-U|H2']['res']['exact'] if e.get('accepted'))
    e0['M'] = [float(x) * (1 + 1e-9) for x in e0['M']]
    bad.append(N.r0_compare(r1_, ref)['pass'])
    r2_ = as_results(ref)
    r2_['L-II|H1']['res']['exact'].pop(3)
    bad.append(N.r0_compare(r2_, ref)['pass'])
    r3_ = as_results(ref)
    r3_['L-II+|H2']['summary']['n_passing_strict'] = int(r3_['L-II+|H2']['summary']['n_passing_strict']) + 1
    bad.append(N.r0_compare(r3_, ref)['pass'])
    r4_ = as_results(ref)
    del r4_['L-II-Y|H1']
    bad.append(N.r0_compare(r4_, ref)['pass'])
    okf = rep0['pass'] and rep0['max_dev'] == 0.0 and not any(bad) and info['n_jobs'] == 8
    ok &= check('(f) R0 comparison on %s, grid point %d (%d jobs, %d exact points): the record against itself passes (max '
                'dev %.1e); a spectrum changed by 1e-9, a dropped exact point, a strict-count change and a missing job '
                'are refused (%s)' % (info['path'], S.K_R0, info['n_jobs'], rep0['n_points'], rep0['max_dev'], bad), okf)
    # (g) the carrier comparison refuses broken copies (built from the synthetic carriers' recorded values)
    carS, _ = S.load_carriers(True)
    S.attach_checkpoint_points(carS, True)
    okg = True
    for c in carS[:4]:
        fake = dict(ok=True, M_sorted=list(c['expected']['M_sorted']), **{f: c['expected'][f] for f in c['expected']
                                                                          if f != 'M_sorted'})
        if c['kind'] == 'cell':
            fake['exact'] = copy.deepcopy(c['expected_exact'])
        g1, d1, _ = S.repro_check(c, fake)
        f2 = copy.deepcopy(fake)
        f2['M_sorted'][-1] *= 1 + 1e-9
        g2, _, _ = S.repro_check(c, f2)
        f3 = copy.deepcopy(fake)
        f3['strict'] = not f3['strict']
        g3, _, _ = S.repro_check(c, f3)
        okg &= g1 and d1 == 0.0 and not g2 and not g3
    ok &= check('(g) the carrier comparison: a record copy passes, a spectrum changed by 1e-9 and a flipped strict flag are '
                'refused (4 synthetic carriers, cells and fixed points)', okg and len(carS) >= 4)
    # (k) the carriers' sigma check (referee N6) on the synthetic carriers: the record passes, a broken copy is refused
    spins = N.decisive_pins(True)
    sch = N.make_chains(spins)
    k_ok, k_dev, k_bad, _ = S.check_carrier_sigma(carS, spins, *sch['primary'])
    carB = copy.deepcopy(carS)
    carB[1]['sigma'] *= 1 + 1e-9
    kb_ok, _, kb_bad, _ = S.check_carrier_sigma(carB, spins, *sch['primary'])
    ok &= check('(k) the carriers\' sigma check: the %d synthetic carriers\' recomputed sigma equals the recorded (max '
                'relative deviation %.1e); a copy with one sigma changed by 1e-9 is refused (%d mismatch)'
                % (len(carS), k_dev, len(kb_bad)), k_ok and k_dev <= S.REPRO_TOL and not kb_ok and len(kb_bad) == 1)
    return dict(pass_=bool(ok))


# ======================================================================================================================
def main():
    ctx = S.startup('controls', __file__)
    c0()
    t2()
    s2t()
    mpc = multiprocessing.get_context('spawn')
    with mpc.Pool(S.NPROC) as pool:
        t1(pool)
        t4(pool)
        t3(pool)
        t5(pool)
    hdr('SUMMARY')
    all_pass = all(CTRL.get(k, {}).get('pass') is True for k in S.CONTROL_NAMES)
    for k in S.CONTROL_NAMES:
        say('  control %-4s %s' % (k, 'PASS' if CTRL.get(k, {}).get('pass') else 'FAIL/MISSING'))
    say('\n  all controls pass: %s' % all_pass)
    S.write_json(ctx, dict(controls=CTRL, all_pass=bool(all_pass)))


if __name__ == '__main__':
    main()
