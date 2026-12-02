"""tsn_controls.py -- Test S-nu, the controls of the protocol (sec. 4) that run before tsn_run.py:

  C0   pins: the imported and recorded frozen scripts, the records read, the prefixes of Test BAU, Test BAU-L and Test S
       (recomputed), this protocol's prefix (enforced in a real run), the runtime, Test BAU's K0, and the provenance flags
       of the records read (Test BAU-L run 1 and its dry run 5, Test S run 1 and its controls run 1);
  R1   the M_WR rebinding: (a) at grid point 0 every rebound name equals its import-time value bit for bit; (b) at every
       grid point every name carries the grid value during a job and the import-time object afterwards; (c) it
       composes with Test BAU-L's install/restore (charts, vertex, cap, ceilings); (d) it reaches the frozen code paths
       (Card histories, Dirac masses, eta and chart ceiling; the gauge dilution); (e) the static audit of the pinned
       files (every line that mentions a rebound name); (f) the kappa tables do not depend on M_WR; (g) (a)-(d) again
       inside spawned worker processes;
  R2   Test S's sigma through the tss_common import path: Test S run 1's 49 set-(a) rows at their L1 m_WR and its 28
       label-B rows at m_WR = m_R reproduced (sigma, mu_*, m_WR, r, flag; 1e-12 relative);
  R3   the grid inputs: the typed table against DIP's running (dip_common, 1e-12; row 0 = Test BAU's IN bit for bit),
       the derived inputs (cap, T_g, H1 band, H2 T_RH, TAIL_M, ceilings) against their definitions, independent
       cross-checks (g_2 from Test S's chain to 1e-4, the running of m_t against the chain's one-loop y_t to 5e-3), and
       fact (v): x_k = mu_*(M_k)/M_k on Test S's primary chain against the typed values (1e-9), with the band printed;
  S2N  the decisive-stage arithmetic on synthetic inputs and hand-built cases: cells and their edges, the link
       classification, sigma at the fixed W_R mass, the band on synthetic spectra, the label rule (Test S's 13 cases,
       EMPTY, the link-cap FULL row), the grid-short rule, the P_U mapping, deduplication with X-parity merging, the
       verdict line, and the R0 comparison on Test BAU-L's synthetic dry record (itself: pass; four broken copies: fail).

Nothing here runs a leptogenesis scan, uses a spectrum of a scan at a new W_R mass, or computes sigma for one.

Usage (Codex CPython 3.12.14, PYTHONIOENCODING=utf-8):
  python tsn_controls.py --run N              (real run: only after the freeze)
  TSN_DRY=1 python tsn_controls.py --run N    (development: writes to SR/notes/test_s_nu_2026-10-13/dry/)
"""
import sys
import json
import math
import copy
import pathlib
import traceback
import multiprocessing

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import tsn_common as N  # noqa: E402

B, L, T, R, np = N.B, N.L, N.T, N.R, N.np
say, hdr = N.say, N.hdr
CTRL = {}


def check(tag, cond, detail=''):
    say(('  [PASS] ' if cond else '  [FAIL] ') + tag + (('   ' + detail) if detail else ''))
    return bool(cond)


def rel(a, b):
    return abs(float(a) - float(b)) / max(abs(float(b)), 1e-300)


def guarded(name):
    def deco(fn):
        def run(*a, **k):
            hdr(name)
            t0 = N.time.time()
            try:
                res = fn(*a, **k)
                if not isinstance(res, dict):
                    res = dict(pass_=bool(res))
            except Exception:
                traceback.print_exc(file=sys.stdout)
                res = dict(pass_=False, crashed=True)
            res['seconds'] = N.time.time() - t0
            res['pass'] = bool(res.get('pass_'))
            CTRL[name.split()[0]] = res
            say('-> %s: %s (%.1f s)' % (name.split()[0], 'PASS' if res['pass'] else
                                        ('CRASH' if res.get('crashed') else 'FAIL'), res['seconds']))
            return res
        return run
    return deco


def _load(rel_path):
    return json.loads((N.SR / rel_path).read_text(encoding='utf-8'))


# ======================================================================================================================
@guarded('C0 pins, prefixes, runtime, Test BAU K0, provenance of the records read')
def c0():
    ok = check('imported and recorded frozen scripts, records read, prefixes of Test BAU, Test BAU-L and Test S',
               N.check_pins(say))
    rv = N.runtime_versions()
    ok &= check('runtime %s (expected %s)' % (rv['versions'], N.RUNTIME), rv['ok'])
    src = N.prefix_source()
    h, n = N.prefix_hash(src)
    if N.DRY:
        ok &= check('this protocol (%s): exactly one marker line (dry run: prefix %s reported, not enforced)'
                    % (src.name, h), n == 1)
    else:
        ok &= check('this protocol prefix = EXPECTED_SHA', n == 1 and h == N.EXPECTED_SHA, h)
    k0 = B.k0_check(say)
    ok &= check("Test BAU's K0 (runtime, dip_run.json and the typed inputs, Test BAU prefix)", k0['pass'])
    d = _load(N.BAUL_RUN1)
    ok &= check('Test BAU-L run 1: run 1, not dry, not synthetic, prefix 9d02702f..., writer baul_common 096c531e..., '
                'every cone job present', d.get('run') == 1 and d.get('dry_run') is False and d.get('synthetic') is False
                and d.get('frozen_prefix_sha256') == N.PREFIXES['Test BAU-L'][1]
                and d.get('source_sha256', {}).get('baul_common.py') == N.FROZEN_IMPORTED['scripts/baul_common.py']
                and all('%s|%s' % (c, hh) in d.get('jobs', {}) for c, _ in N.CONE for hh in N.HISTS))
    d5 = _load(N.BAUL_DRY5)
    ok &= check("Test BAU-L dry run 5: dry and synthetic, written by baul_run 506ed950... and baul_common 2f233369... "
                "(the frozen file with EXPECTED_L_SHA = 'TO_BE_FROZEN'), every cone job present",
                d5.get('dry_run') is True and d5.get('synthetic') is True
                and d5.get('source_sha256', {}).get('baul_common.py') == N.BAUL_DRY5_SOURCE
                and d5.get('source_sha256', {}).get('baul_run.py') == N.FROZEN_RECORDED['scripts/baul_run.py']
                and all('%s|%s' % (c, hh) in d5.get('jobs', {}) for c, _ in N.CONE for hh in N.HISTS))
    tc = _load(N.TSS_CTRL1)
    ok &= check('Test S controls run 1: run 1, not dry, all controls pass, S1 structural PASS, prefix 837e4481...',
                tc.get('run') == 1 and tc.get('dry') is False and tc.get('all_pass') is True
                and tc.get('s1_structural_pass') is True and tc.get('frozen_prefix_sha256') == N.PREFIXES['Test S'][1])
    tr = _load(N.TSS_RUN1)
    ok &= check('Test S run 1: run 1, not dry, not synthetic, prefix 837e4481..., the P_U card holds',
                tr.get('run') == 1 and tr.get('dry') is False and tr.get('synthetic') is False
                and tr.get('frozen_prefix_sha256') == N.PREFIXES['Test S'][1] and tr.get('pu_card', {}).get('holds') is True)
    return dict(pass_=bool(ok), prefix=h, prefix_source=src.name, markers=n, runtime=rv)


# ======================================================================================================================
@guarded('R1 the M_WR rebinding: install, composition with Test BAU-L, frozen code paths, restore; static audit; tables')
def r1():
    ok = True
    good, rep = N.r1_rebinding_check(ks=N.GRID_K)
    for k, r in rep.items():
        say('  k %d: %s' % (k, r))
    ok &= check('(a)-(d) in the main process at every grid point (grid point 0: bit for bit the import-time values)',
                good and rep[0].get('noop_at_mR') is True)
    ga, arep = N.static_audit()
    for key, v in arep.items():
        if not v['ok']:
            say('  audit mismatch %s: lines %s' % (key, v['lines']))
    ok &= check('(e) static audit: %d (file, name) pairs, every line that mentions a rebound name as listed' % len(arep),
                ga)
    t0 = N.time.time()
    row_ref = B.table_row(('zero', 30))
    N.install_mwr(N.grid_inputs(7))
    try:
        row_in = B.table_row(('zero', 30))
    finally:
        N.restore_mwr()
    same = all(np.array_equal(a, b) for a, b in zip(row_ref[2:], row_in[2:]))
    ok &= check('(f) a kappa table row (zero, log10 K index 30) is identical with the rebinding of grid point 7 installed '
                '(%.0f s)' % (N.time.time() - t0), same and N.is_restored_mwr())
    mpc = multiprocessing.get_context('spawn')
    with mpc.Pool(2) as pool:
        wres = pool.map(N.r1_rebinding_check, [(0, 3), (5, 7)])
    wgood = all(w[0] for w in wres) and wres[0][1][0].get('noop_at_mR') is True
    ok &= check('(g) (a)-(d) inside spawned worker processes (grid points 0, 3 and 5, 7)', wgood)
    ok &= check('the main process is restored', N.is_restored_mwr() and L.is_restored())
    return dict(pass_=bool(ok), main=rep, audit=arep, workers=[w[1] for w in wres])


# ======================================================================================================================
@guarded("R2 Test S's sigma through the tss_common import path (Test S run 1's recorded set-(a) and label-B rows)")
def r2():
    d = _load(N.TSS_RUN1)
    chain = T.Chain(T.PRIMARY_MATCHING, loops=2)
    corner = chain.corner()
    ok = check('primary corner %.10e GeV = recorded %.10e GeV' % (corner, d['corners']['primary']),
               rel(corner, d['corners']['primary']) <= 1e-12)
    dev, n = 0.0, 0
    for tag, rows, kw in (('set (a), L1', d['evaluations']['a']['primary']['rows'], {}),
                          ('label B, m_WR = m_R', d['evaluations_B']['a']['rows'], dict(m_fixed=T.M_R_GEN))):
        dv = 0.0
        flags_ok = True
        for r in rows:
            x = T.evaluate_entry(dict(M=r['M']), chain, corner, **kw)
            for f in ('sigma', 'mu', 'mWR', 'r', 'meff', 's2', 'Meff_star', 'gR_mWR', 'g4'):
                dv = max(dv, rel(x[f], r[f]))
            flags_ok &= (x['flag'] == r['flag'])
            n += 1
        dev = max(dev, dv)
        ok &= check('%s: %d rows reproduced (sigma, mu_*, m_WR, r, M_eff, sum M^2, M_eff*, g_R, g4: max rel dev %.1e; '
                    'flags equal)' % (tag, len(rows), dv), dv <= 1e-12 and flags_ok)
    return dict(pass_=bool(ok), n_rows=n, max_dev=dev)


# ======================================================================================================================
@guarded('R3 the grid inputs (DIP running at M_k), their derived quantities, independent cross-checks, fact (v)')
def r3():
    ok = True
    rows = []
    chain = T.Chain(T.PRIMARY_MATCHING, loops=2)
    corner = chain.corner()
    g0 = N.grid_inputs(0)
    mt0_chain = float(chain.run_sm(N.M_R)[3])
    for k in N.GRID_K:
        g = N.grid_inputs(k)
        d, ex = N.derive_inputs(g['M'])
        dv = max([rel(g['w'], d['w']), rel(g['eta'], d['eta'])] + [rel(a, b) for a, b in zip(g['MD'], d['MD'])])
        ok &= check('k %d: M_k = m_R 1.25^-%d = %.10e GeV ; typed w, m_D, eta = DIP running (max rel dev %.1e)'
                    % (k, k, g['M'], dv), g['M'] == N.M_R * N.Q ** (-k) and dv <= 1e-12)
        g2c = chain.g2_at(g['M'])
        ytc = float(chain.run_sm(g['M'])[3])
        mt_ratio, mt_ratio_c = g['m_t'] / g0['m_t'], ytc / mt0_chain
        ok &= check('k %d: g_R = g_2^SM(M_k) %.10f (Test S chain %.10f, rel %.1e) ; m_t(M_k)/m_t(m_R) %.6f (chain one-loop '
                    'y_t ratio %.6f, rel %.1e)' % (k, ex['g2'], g2c, rel(g2c, ex['g2']), mt_ratio, mt_ratio_c,
                                                   rel(mt_ratio_c, mt_ratio)),
                    rel(g2c, ex['g2']) <= 1e-4 and rel(mt_ratio_c, mt_ratio) <= 5e-3
                    and rel(math.sqrt(2.0) * g['M'] / g['w'], ex['g2']) <= 1e-12)
        cap_def = (B.IN['fmax'] * g['w'] if N.CAP_MODE == 'fmax_w' else N.cap_of(g['M'], g['w']))
        defs = (g['cap'] == cap_def and g['T_G'] == g['M'] / 13.0 and g['TAIL_M'] == g['M'] / 3.0
                and rel(g['T_RH'] / g['T_G'], N.T_RH_H2 / g0['T_G']) <= 1e-12 and g['T_RH'] < g['T_G'] / B.T_G_BAND
                and g['vt_ceil'] < g['vt_EW'] * (1 - B.U_EPS)
                and abs(g['m_t'] / (L.V174 * math.sqrt(1 - g['vt_ceil'] / g['vt_EW'])) / L.YT_PERT - 1) < 1e-12
                and abs(g['m_t'] / (L.V174 * math.sqrt(1 - g['vt_yt1'] / g['vt_EW'])) - 1) < 1e-12
                and (g['cap'] >= math.sqrt(T.K_A7 * N.Q) * g['M'] * (1 - 1e-15) if (N.CAP_MODE != 'link' or k == 0)
                     else rel(g['cap'], math.sqrt(T.K_A7) * g['M']) <= 1e-15))
        ok &= check('k %d: cap (%s) %.6e (cap/M_k %.4f >= sqrt(8 x 1.25) = 3.1623, so no L1-consistent spectrum is cut; the '
                    'link cap sqrt(8) M_k instead cuts the cell\'s upper half) ; '
                    'T_g %.6e ; H2 T_RH %.6e (T_RH/T_g = %.6f, below the H1 band) ; TAIL_M %.6e ; vt_EW %.6e ; vt_ceil '
                    '%.6e (y_t^PS = sqrt(4 pi)) ; vt_yt1 %.6e (y_t^PS = 1) ; eta %.10f ; m_t %.8f GeV'
                    % (k, N.CAP_MODE, g['cap'], g['cap'] / g['M'], g['T_G'], g['T_RH'], g['T_RH'] / g['T_G'],
                       g['TAIL_M'], g['vt_EW'], g['vt_ceil'], g['vt_yt1'], g['eta'], g['m_t']), defs)
        mu, flag, _ = chain.mu_star(g['M'], corner)
        x = mu / g['M']
        tk2 = T.T_K ** 2
        smin, smax_h, smax_g = x * x / (20.0 * tk2), x * x / (5.76 * tk2), x * x / (4.0 * 3.2 / 3.0 * tk2)
        ok &= check('k %d: fact (v): x_k = mu_*(M_k)/M_k = %.12f (typed %.12f) ; sigma of an L1-consistent entry in (%.4f, '
                    '%.4f] for strict passes, (%.4f, %.4f] in general' % (k, x, N.TYPED_X[k], smin, smax_h, smin, smax_g),
                    rel(x, N.TYPED_X[k]) <= 1e-9 and flag == 'OK')
        rows.append(dict(k=k, inputs=g, derived=d, extras=ex, x=x, mu=mu, sigma_min=smin, sigma_max_strict=smax_h,
                         sigma_max_any=smax_g))
    etas = [N.grid_inputs(k)['eta'] for k in N.GRID_K]
    ok &= check('eta(M_k) rises as M_k falls (%s)' % ', '.join('%.6f' % e for e in etas),
                all(etas[i] < etas[i + 1] for i in range(len(etas) - 1)))
    ok &= check('grid point 0 = bau_common IN bit for bit (w, m_D, eta, cap)',
                g0['w'] == N.ORIG_IN['w'] and g0['MD'] == [float(x) for x in N.ORIG_IN['MD']]
                and g0['eta'] == N.ORIG_IN['eta'] and g0['cap'] == N.ORIG_IN['cap'] and g0['T_RH'] == N.T_RH_H2)
    # the recorded variant H2-FIXED (protocol sec. 2.7): the grid point's inputs with T_RH = 1e12 GeV, below the H1 band
    okv, txt = True, []
    for k in N.H2F_KS:
        g, g2 = N.grid_inputs(k), N.h2fixed_inputs(k)
        okv &= (all(g2[kk] == g[kk] for kk in g if kk != 'T_RH') and g2['T_RH'] == N.T_RH_FIXED
                and g2.get('variant') == 'H2F' and N.T_RH_FIXED <= g2['T_G'] / B.T_G_BAND)
        N.install_mwr(g2)
        try:
            okv &= (B.HISTORIES['H2']['T_c'] == N.T_RH_FIXED and tuple(B.HISTORIES['H2']['T_starts']) == (N.T_RH_FIXED,)
                    and B.HISTORIES['H1']['T_c'] == g['T_G'])
        finally:
            N.restore_mwr()
        okv &= N.is_restored_mwr()
        txt.append('k%d T_g/1.4 %.4e' % (k, g2['T_G'] / B.T_G_BAND))
    g5 = N.grid_inputs(5)
    okv &= N.T_RH_FIXED > g5['T_G'] / B.T_G_BAND
    ok &= check('the variant H2-FIXED: at grid points %s every input equals the grid point\'s except H2\'s T_RH = %.0e GeV '
                '<= T_g/1.4 (%s), installed as H2 (T_c, T_starts) and restored; at grid point 5 T_g/1.4 = %.4e GeV < '
                '1e12 GeV (why the variant stops at 4)' % (list(N.H2F_KS), N.T_RH_FIXED, ', '.join(txt),
                                                            g5['T_G'] / B.T_G_BAND), okv)
    # the fixed-point form of fact (v) (protocol sec. 1.6): the threshold W_R masses on Test S's primary chain
    okt, txt = True, []
    tk2 = T.T_K ** 2
    for name, cst, which, Mt, xt in N.FP_THRESHOLDS:
        mu, flag, _ = chain.mu_star(Mt, corner)
        x = mu / Mt
        sig = T.SIGMA_HI if which == 'hi' else T.SIGMA_LO
        okt &= rel(x, xt) <= 1e-9 and flag == 'OK' and rel(x * x / (cst * tk2), sig) <= 1e-9
        txt.append('%s %.6e GeV (x %.9f; x^2/(%.1f t_K^2) = %.10f = sigma_%s)' % (name, Mt, x, cst, x * x / (cst * tk2),
                                                                                 which))
    xs = [chain.mu_star(10 ** (10 + 3.752 * i / 40.0), corner)[0] / 10 ** (10 + 3.752 * i / 40.0) for i in range(41)]
    okt &= all(xs[i + 1] < xs[i] for i in range(40))
    ok &= check('the fixed-point thresholds of sec. 1.6 on Test S\'s primary chain (x = mu_*/M decreasing on [1e10, '
                '5.65e13] GeV, 41 points): %s' % '; '.join(txt), okt)
    return dict(pass_=bool(ok), rows=rows)


# ======================================================================================================================
@guarded("S2N the decisive-stage arithmetic (synthetic pins with Test S's chain, hand-built cases, the R0 comparison)")
def s2n():
    ok = True
    E = N.cell_edges()
    n = len(N.GRID_M)
    # (a) cells
    oka = (len(E) == n + 1 and all(E[i] > E[i + 1] for i in range(n)) and E[0] == N.GRID_M[0] * math.sqrt(N.Q)
           and E[-1] == N.GRID_M[-1] / math.sqrt(N.Q))
    for k in range(n):
        oka &= (N.cell_of(N.GRID_M[k], E) == k and N.cell_of(E[k + 1], E) == k
                and N.cell_of(E[k] * (1 - 1e-12), E) == k and N.cell_of(E[k], E) == (k - 1 if k else 'ABOVE'))
        oka &= rel(E[k + 1], N.GRID_M[k] / math.sqrt(N.Q)) < 1e-12 and rel(E[k], N.GRID_M[k] * math.sqrt(N.Q)) < 1e-12
    oka &= N.cell_of(E[-1] * (1 - 1e-12), E) == 'BELOW'
    ok &= check('(a) cells: %d contiguous half-open cells [M_k/sqrt(1.25), M_k sqrt(1.25)), lower edges inclusive; '
                'ABOVE at and above %.6e GeV, BELOW under %.6e GeV' % (n, E[0], E[-1]), oka)
    # (b) the link classification of hand-built spectra found at grid point 3
    pins = N.decisive_pins(False)
    K = pins['K']

    def spec(m):
        return dict(M=[0.0, 0.0, math.sqrt(K) * m])
    k = 3
    cases = [(N.GRID_M[3], dict(consistent=True, branch=True, lighter=False, cell=3)),
             (E[4] * (1 + 1e-12), dict(consistent=True, branch=False, lighter=False, cell=3)),
             (E[4] * (1 - 1e-9), dict(consistent=False, branch=False, lighter=True, cell=4)),
             (E[3] * (1 - 1e-9), dict(consistent=True, branch=True, lighter=False, cell=3)),
             (E[3] * (1 + 1e-12), dict(consistent=False, branch=True, lighter=False, cell=2)),
             (N.GRID_M[0], dict(consistent=False, branch=True, lighter=False, cell=0)),
             (E[0] * 1.01, dict(consistent=False, branch=True, above_grid=True, cell='ABOVE')),
             (E[-1] * 0.99, dict(consistent=False, lighter=True, below_grid=True, cell='BELOW')),
             (N.GRID_M[5], dict(consistent=False, branch=False, lighter=True, cell=5))]
    okb = True
    for m, want in cases:
        c = N.classify(spec(m), k, E, K)
        good = all(c[f] == v for f, v in want.items()) and rel(c['m_L1'], m) < 1e-12 and rel(c['r'], m / N.GRID_M[3]) < 1e-12
        okb &= good
        if not good:
            say('    classification case m = %.6e: got %s, want %s' % (m, c, want))
    ok &= check('(b) the link classification of %d hand-built spectra at grid point 3 (consistent, branch, lighter, above '
                'and below the grid; edges inclusive below, exclusive above)' % len(cases), okb)
    # (c) sigma at the fixed W_R mass (synthetic pins, Test S's chain)
    sp = N.decisive_pins(True)
    ch = N.make_chains(sp)
    chain, corner = ch['primary']
    okc = True
    for kk in (0, 3, 7):
        Mk = N.GRID_M[kk]
        e = dict(M=[1e6, 3e11, 2.2 * Mk])
        r = N.sigma_row(e['M'], Mk, chain, corner, sp)
        mu, flag, _ = chain.mu_star(Mk, corner)
        Ms, s2, meff = T.spec_stats(e['M'])
        okc &= (r['mu'] == mu and r['mWR'] == Mk and r['flag'] == flag
                and abs(r['sigma'] / (mu ** 2 / (4 * sp['chat4'] * sp['tk'] ** 2 * meff ** 2)) - 1) < 1e-14
                and abs(r['r'] - math.sqrt(s2 / sp['K']) / Mk) < 1e-14 * r['r'])
        okc &= rel(N.linkcap_row(kk, chain, corner, sp)['meff'], math.sqrt(sp['K'] * N.Q) * Mk) < 1e-14
    okc &= all(chain.mu_star(N.GRID_M[kk], corner)[1] == 'OK' for kk in range(n)) and corner > N.GRID_M[0]
    mc = 1.3 * corner
    Mc = [1e6, 3e11, 2.2 * mc]
    rcap = N.sigma_row(Mc, mc, chain, corner, sp)
    _, _, meffc = T.spec_stats(Mc)
    okc &= (rcap['flag'] == 'SINGLE-SCALE-CAPPED' and rcap['mu'] == corner and rcap['mWR_eff'] == corner
            and abs(rcap['sigma'] / (corner ** 2 / (4 * sp['chat4'] * sp['tk'] ** 2 * meffc ** 2)) - 1) < 1e-14)
    ok &= check('(c) sigma at m_WR = M_k: Test S\'s evaluate_entry with m_fixed = m_gen = M_k gives mu_*(M_k)^2/(4 chat4 '
                't_K^2 M_eff^2) and r = m_L1/M_k (synthetic pins, Test S\'s chain: every grid point uncapped, corner '
                '%.6e GeV); a W_R mass above the corner is single-scale capped; the link-cap spectrum has M_eff = '
                'sqrt(K Q) M_k' % corner, okc)
    # (d) the band on random hierarchical spectra inside each cell (synthetic pins, Test S's chain)
    rng = np.random.default_rng(20261013101)
    okd, nd = True, 0
    for kk in range(n):
        Mk = N.GRID_M[kk]
        mu, flag, _ = chain.mu_star(Mk, corner)
        x = mu / Mk
        lo = x * x / (4 * sp['chat4'] * sp['tk'] ** 2 * sp['K'] * N.Q)
        hi = x * x * N.Q / (4 * sp['chat4'] * sp['tk'] ** 2 * 0.45 * sp['K'])
        for _ in range(40):
            mL1 = math.exp(rng.uniform(math.log(E[kk + 1]), math.log(E[kk])))
            a, b = 10 ** rng.uniform(-6, math.log10(1 / 3)), 10 ** rng.uniform(-3, math.log10(1 / 3))
            shape = np.array([a * b, b, 1.0])
            M = shape * math.sqrt(sp['K']) * mL1 / math.sqrt(float(np.sum(shape ** 2)))
            c = N.classify(dict(M=list(M)), kk, E, sp['K'])
            r = N.sigma_row(list(M), Mk, chain, corner, sp)
            okd &= c['consistent'] and lo < r['sigma'] <= hi
            nd += 1
    ok &= check('(d) %d synthetic hierarchical spectra, L1-consistent in their cells: sigma inside the band of fact (v) '
                '(synthetic pins)' % nd, okd)
    # (e) labels on hand-built rows
    hi_, lo_ = T.SIGMA_HI, T.SIGMA_LO

    def rows(sigs, flag='OK'):
        return [dict(sigma=s, flag=flag) for s in sigs]
    cap_hi, cap_lo = dict(sigma=3.0, flag='OK'), dict(sigma=1.0, flag='OK')
    cases = [({3: rows([3.0, 5.0])}, {3: cap_lo}, True, 'OVERLAP'), ({3: rows([3.0, 5.0])}, {3: cap_hi}, True, 'FULL'),
             ({3: rows([3.0]), 5: rows([4.0])}, {3: cap_hi, 5: cap_lo}, True, 'OVERLAP'),
             ({3: rows([3.0]), 5: rows([4.0])}, {3: cap_hi, 5: cap_hi}, True, 'FULL'),
             ({1: rows([1.0, 0.1])}, {1: cap_lo}, True, 'MARGINAL'), ({0: rows([0.1, 0.5])}, {0: cap_lo}, True, 'FAIL'),
             ({0: rows([hi_, 0.1])}, {0: cap_lo}, True, 'OVERLAP'), ({0: rows([lo_, lo_])}, {0: cap_lo}, True, 'FAIL'),
             ({4: rows([hi_, hi_])}, {4: dict(sigma=hi_, flag='OK')}, True, 'FULL'),
             ({2: rows([hi_ * (1 - 1e-12), 1.0])}, {2: cap_lo}, True, 'MARGINAL'),
             ({1: rows([lo_ * (1 + 1e-12), 0.1])}, {1: cap_lo}, True, 'MARGINAL'),
             ({4: rows([3.0, 5.0])}, {4: cap_hi}, False, 'MARGINAL (S1 STRUCTURAL FAIL)'),
             ({4: rows([3.0, 0.1])}, {4: cap_lo}, False, 'MARGINAL (S1 STRUCTURAL FAIL)'),
             ({}, {}, True, 'EMPTY'), ({2: []}, {2: cap_hi}, True, 'EMPTY'),
             ({3: rows([3.0, 5.0]), 6: []}, {3: cap_hi, 6: cap_lo}, True, 'FULL'),
             ({5: rows([9.0], 'NO-CROSSING') + rows([0.2])}, {5: cap_lo}, True, 'FAIL'),
             ({0: rows([0.2]), 'fixed points': rows([2.5])}, {0: cap_lo}, True, 'OVERLAP'),
             ({0: rows([0.2]), 'fixed points': []}, {0: cap_lo}, True, 'FAIL')]
    oke = True
    for rb, cb, s1, want in cases:
        got = N.label_over(rb, cb, s1)['label']
        oke &= (got == want)
        if got != want:
            say('    label case %s caps %s s1 %s: got %s, want %s' % (rb, cb, s1, got, want))
    ok &= check('(e) %d label cases over grid points (thresholds inclusive; the FULL condition with the smallest link-cap '
                'sigma of the grid points that carry rows; EMPTY; S1; excluded flags)' % len(cases), oke)
    # (f) grid short and (g) P_U
    gs = [N.verdict_head(l, s) for l, s in (('FAIL', True), ('EMPTY', True), ('MARGINAL', True), ('OVERLAP', True),
                                           ('FULL', True), ('FAIL', False), ('EMPTY', False), ('MARGINAL', False))]
    okf = gs == ['INCONCLUSIVE (grid short)'] * 3 + ['OVERLAP', 'FULL', 'FAIL', 'EMPTY', 'MARGINAL']
    pu = [N.pu_of(h, c) for h, c in (('OVERLAP', True), ('FULL', True), ('OVERLAP', False), ('FAIL', True), ('EMPTY', True),
                                     ('MARGINAL', True), ('INCONCLUSIVE (grid short)', True))]
    okf &= pu == ['P_U SUPERSELECTED', 'P_U SUPERSELECTED', 'P_U INCONCLUSIVE', 'P_U REFORMULATION', 'P_U REFORMULATION',
                  'P_U INCONCLUSIVE', 'P_U INCONCLUSIVE']
    dh = [N.decide_head(l, u, e) for l, u, e in (('FAIL', 0, 0), ('FAIL', 1, 0), ('MARGINAL', 0, 2), ('EMPTY', 3, 1),
                                                   ('OVERLAP', 2, 2), ('FULL', 1, 0), ('MARGINAL (S1 STRUCTURAL FAIL)', 1, 0))]
    okf &= dh == ['FAIL', 'INCONCLUSIVE (grid short)', 'INCONCLUSIVE (search errors)',
                  'INCONCLUSIVE (grid short; search errors)', 'OVERLAP', 'FULL', 'INCONCLUSIVE (grid short)']
    okf &= all(N.pu_of(h, True) == 'P_U INCONCLUSIVE' for h in dh[1:4]) and all(h in N.READINGS for h in dh)
    d2 = [N.d2_flag(a, b) for a, b in (('FAIL', 'OVERLAP'), ('FAIL', 'MARGINAL'), ('MARGINAL', 'MARGINAL'),
                                       ('OVERLAP', 'OVERLAP'), ('EMPTY', 'FAIL'), ('MARGINAL', 'FULL'), ('EMPTY', 'EMPTY'))]
    okf &= d2 == [True, True, False, False, False, True, False]
    ok &= check('(f) the grid-short rule (FAIL, EMPTY, MARGINAL -> INCONCLUSIVE (grid short); OVERLAP, FULL stand), the '
                'head with unresolved passes and search errors (%s), the D2-SENSITIVE flag (%s) and (g) the P_U mapping: '
                '%s ; %s' % (dh, d2, gs, pu), okf)
    # (h) deduplication with X-parity merging
    e1 = dict(M=[1e5, 3e12, 8e13], parities=['P'], sources=['L-II|H2'])
    e2 = dict(M=[1e5, 3e12, 8e13], parities=['PZ'], sources=['L-II+|H2'])
    e3 = dict(M=[1e5, 3e12, 8.0000001e13], parities=['P'], sources=['L-II-U|H2'])
    e4 = dict(M=[1e5, 3e12, 8e13], parities=['P'], sources=['L-II-Y|H2'])
    dd, ndup = N.dedup([e1, e2, e3, e4])
    okh = (len(dd) == 2 and ndup == 2 and dd[0]['parities'] == ['P', 'PZ']
           and dd[0]['sources'] == ['L-II|H2', 'L-II+|H2', 'L-II-Y|H2'] and dd[1]['parities'] == ['P'])
    ok &= check('(h) deduplication by spectrum within a grid point (X-parities and sources merged; 10 significant digits)',
                okh)
    # (i) the verdict line on hand-built results
    base = dict(tag=' (SYNTHETIC)', head='FAIL', decisive=dict(label='FAIL', n=3, sigma_min=0.1, sigma_median=0.2,
                                                                     sigma_max=0.3, cap_sigma=0.15, n_capped=0,
                                                                     n_excluded=0),
                consistent_ks={0: 3}, parity=dict(P=dict(label='FAIL', n=2), PZ=dict(label='FAIL', n=1)),
                grid=[dict(k=0, M=N.GRID_M[0], n_strict=5, by_card={c: 1 for c, _ in N.CONE}, n_unique=5, n_consistent=3,
                           n_branch=2, n_lighter=2, n_below=0, n_above=0, best_sigma=0.3)],
                r0_points=100, r0_max_dev=0.0, grid_short=False, n_below=0, E_bottom=E[-1], fp_text='3 of 3',
                branch=dict(label='FAIL', n=2), variants={'sigma at own L1': 'FAIL', 'tree matching': 'FAIL',
                                                          'one-loop running': 'FAIL', 't_K scalar towers': 'FAIL'},
                pu='P_U REFORMULATION')
    l1 = N.verdict_line(base)
    v2 = copy.deepcopy(base)
    v2.update(head='INCONCLUSIVE (grid short)', grid_short=True, n_below=2, pu='P_U INCONCLUSIVE')
    l2 = N.verdict_line(v2)
    v3 = copy.deepcopy(base)
    v3.update(head='OVERLAP', pu='P_U SUPERSELECTED', fp_fragile=True)
    v3['decisive']['label'] = 'OVERLAP'
    l3 = N.verdict_line(v3)
    l4 = N.verdict_line(dict(tag='', r0_failed='(2 mismatches)'))
    l5 = N.verdict_line(dict(tag='', incomplete='1 job failed: L-II H1 at k3'))
    v6 = copy.deepcopy(base)
    v6.update(fp_candidates=True)
    l6 = N.verdict_line(v6)
    v7 = copy.deepcopy(base)
    v7.update(n_below=2, cells=dict(label='FAIL', n=3), h2f=dict(label='FAIL', n=4))
    l7 = N.verdict_line(v7)
    v2.update(n_unres_below=1, n_unres_bottom=2)
    l2 = N.verdict_line(v2)
    v8 = copy.deepcopy(base)
    v8.update(head='INCONCLUSIVE (search errors)', n_errors=1, pu='P_U INCONCLUSIVE', h2f=dict(label='OVERLAP', n=2),
              d2_sensitive=True)
    l8 = N.verdict_line(v8)
    oki = (l1.startswith('Test S-nu (SYNTHETIC): FAIL (L1-consistent set: cells and fixed points)')
           and 'Test S -> FAIL under the link' in l1
           and 'P_U REFORMULATION' in l1 and 'labels computed' not in l1 and '; fixed points: 3 of 3 ;' in l1
           and 'grid short: no (0 strict passes below' in l1 and 'cells alone (recorded): - ;' in l1
           and '; search errors: 0 ;' in l1 and 'H2-FIXED (cells, k1-4) NOT COMPUTED' in l1
           and l2.startswith('Test S-nu (SYNTHETIC): INCONCLUSIVE (grid short)') and 'labels computed (not a verdict): '
           'L1-consistent FAIL' in l2 and 'grid short: yes (2 strict passes below' in l2
           and 'unresolved: 1 below the grid, 2 bottom exits with the line root above 1e+08 GeV' in l2
           and 'grid short: no (2 strict passes below' in l7 and 'unresolved: 0 below the grid, 0 bottom exits' in l7
           and 'cells alone (recorded): FAIL (n 3)' in l7 and 'H2-FIXED (cells, k1-4) FAIL (n 4)' in l7
           and not l7.endswith('D2-SENSITIVE')
           and l8.startswith('Test S-nu (SYNTHETIC): INCONCLUSIVE (search errors)') and '; search errors: 1 ;' in l8
           and 'H2-FIXED (cells, k1-4) OVERLAP (n 2)' in l8 and l8.endswith('D2-SENSITIVE')
           and 'some evaluation of the fixed-point search raised' in l8
           and l3.startswith('Test S-nu (SYNTHETIC): OVERLAP') and l3.endswith('FIXED-POINT-FRAGILE')
           and l4 == 'Test S-nu: INCONCLUSIVE (controls: R0 (2 mismatches))'
           and l5 == 'Test S-nu: INCOMPLETE (1 job failed: L-II H1 at k3)' and l6.endswith('FIXED-POINT-CANDIDATES'))
    for ln in (l1, l2, l3, l4, l5, l6, l7, l8):
        say('    ' + ln[:300] + (' ...' if len(ln) > 300 else ''))
    flags = [N.fp_flags(h, f) for h, f in (('OVERLAP', 'FAIL'), ('OVERLAP', 'OVERLAP'), ('FAIL', 'OVERLAP'),
                                          ('MARGINAL', 'FULL'), ('EMPTY', 'EMPTY'), ('FULL', 'MARGINAL'))]
    oki &= flags == [(True, False), (False, False), (False, True), (False, True), (False, False), (True, False)]
    ok &= check('(i) the verdict line on eight hand-built results (FAIL; grid short with unresolved passes below the grid '
                'and at the bottom; OVERLAP with FIXED-POINT-FRAGILE; R0 failure; a failed job; FIXED-POINT-CANDIDATES; '
                'passes below the grid all resolved with the variant H2-FIXED; search errors with D2-SENSITIVE) and the '
                'two fixed-point flags (%s)' % flags, oki)
    # (k) the fixed-point update on hand-built worker results
    K8 = 8.0

    def res_at(M, f, strict=True, exists=True):
        return dict(ok=True, exists=exists, accepted=exists, strict=strict,
                    M=[1e5, 1e-3 * M, math.sqrt(K8) * f * M] if exists else None)
    s1_ = N.fp_new_state(2.0e13)
    N.fp_update(s1_, res_at(2.0e13, 1.0 + 1e-4), K8)
    s2_ = N.fp_new_state(2.0e13)
    N.fp_update(s2_, res_at(2.0e13, 1.1), K8)
    N.fp_update(s2_, res_at(s2_['M'], 1.0), K8)
    s3_ = N.fp_new_state(2.0e13)
    while s3_['status'] == 'active':
        N.fp_update(s3_, res_at(s3_['M'], 0.63), K8, lo=1e13)
    s4_ = N.fp_new_state(2.0e13)
    N.fp_update(s4_, res_at(2.0e13, 1.0, exists=False), K8)
    s5_ = N.fp_new_state(2.0e13)
    fac = [1.2, 0.8]
    while s5_['status'] == 'active':
        N.fp_update(s5_, res_at(s5_['M'], fac[s5_['it'] % 2]), K8)
    # a continuous map with f'(M*) = -1 (the plain map cycles): the grid point and the first step bracket the root
    s6_ = N.fp_new_state(2.0e13 * 0.64, 2.0e13, 0.64)
    while s6_['status'] == 'active':
        N.fp_update(s6_, res_at(s6_['M'], (1.6e13 / s6_['M']) ** 2), K8)
    # a repelling root (heavy masses ~ M^2: f'(M*) = 2): the map step moves away, the secant returns to the root
    s7_ = N.fp_new_state(2.0e13 * 1.25, 2.0e13, 1.25)
    while s7_['status'] == 'active':
        N.fp_update(s7_, res_at(s7_['M'], s7_['M'] / 1.6e13), K8)
    # a constant-r descent below the grid (r = 0.8 from 8e12 GeV): flat in M, so factor-4 steps (then the map fallback);
    # leaves the range at the bottom after 6 evaluations with a flat line (no root)
    s8_ = N.fp_new_state(8.0e12 * 0.8, 8.0e12, 0.8)
    while s8_['status'] == 'active':
        N.fp_update(s8_, res_at(s8_['M'], 0.8), K8)

    def res_r(M, r, exists=True):                      # all of sum M^2 in M_3; accepted iff M_3 <= 3.95 M (the cap)
        if not exists:
            return dict(ok=True, exists=False, accepted=False, strict=False, M=None)
        return dict(ok=True, exists=True, accepted=bool(math.sqrt(K8) * r <= 3.95), strict=True,
                    M=[0.0, 0.0, math.sqrt(K8) * r * M])

    def run_toy(rfun, Mk, exist=lambda M: True):
        a0, b0, c0 = N.fp_start(rfun(Mk) * Mk, Mk)
        st = N.fp_new_state(a0, Mk, rfun(Mk), alt=b0, kind=c0)
        while st['status'] == 'active':
            st_M = st['M']
            N.fp_update(st, res_r(st_M, rfun(st_M), exist(st_M)), K8)
        return st
    # (a) the map point lies above the cap (known, not a fixed point) and brackets the root with the grid point
    s10 = run_toy(lambda M: (2e13 / M) ** 3, 2.5e13)
    # (b) near-linear maps (d log r/d log M = +-0.02, root 1e12 GeV): the secant, not a crawl
    s11 = run_toy(lambda M: (M / 1e12) ** 0.02, 2e13)
    s12 = run_toy(lambda M: (M / 1e12) ** -0.02, 2e13)
    # (c) a U-shaped g (type-I floor + type-II growing as M^1.5) from grid point 1: the secant walks up and exits at the
    # top; the map fallback and the downward sweep reach the lower root
    Fu, cu = 3.0e11, 4.0e-8
    rU = lambda M: (Fu / M + cu * math.sqrt(M)) / math.sqrt(K8)
    s13 = run_toy(rU, N.GRID_M[1])
    xa, xb = math.log(1e10), math.log(1e12)
    for _ in range(200):
        xm_ = 0.5 * (xa + xb)
        if rU(math.exp(xm_)) > 1:
            xa = xm_
        else:
            xb = xm_
    rootU = math.exp(0.5 * (xa + xb))
    # (d) the chart point exists only on [8e12, 3e13] GeV: the map point does not exist, the backtrack reaches the root
    s14 = run_toy(lambda M: (1e13 / M) ** 1.5, 2.5e13, exist=lambda M: 8e12 <= M <= 3e13)
    # (e) a worker exception and non-finite heavy masses: status 'error'
    s15 = N.fp_new_state(2e13)
    N.fp_update(s15, dict(ok=False, error='forced'), K8)
    s16 = N.fp_new_state(2e13)
    N.fp_update(s16, dict(ok=True, exists=True, accepted=True, strict=True, M=[1e5, float('nan'), 5e13]), K8)
    # a cap-pinned pass whose heavy masses grow as M^2 (r = 1.46 at 2e13 GeV): the map point loses it (above the cap), the
    # mirror point M_k/r is its root
    st0, alt0, kind0 = N.fp_start(1.46 * 2.0e13, 2.0e13, top=5.0e13)
    s9_ = N.fp_new_state(st0, 2.0e13, 1.46, alt=alt0, kind=kind0)
    while s9_['status'] == 'active':
        Mx = s9_['M']
        N.fp_update(s9_, res_at(Mx, 1.46 * Mx / 2.0e13, exists=(Mx <= 2.0e13 * (1 + 1e-12))), K8)
    fs = [N.fp_start(6e13, 2e13, top=5e13), N.fp_start(5e9, 2e13, top=5e13), N.fp_start(3e13, 4.5e13, top=5e13)]
    ea = dict(card='L-II-U', history='H2', cls=3, u=[0.1, 0.2, 0.3, 0.4, 0.5, 0.6])
    eb = dict(ea, u=[0.1, 0.2, 0.3, 0.4, 0.5, 0.6 + 1e-14])
    ec = dict(ea, u=[0.1, 0.2, 0.3, 0.4, 0.5, 0.6 + 1e-9])
    ed = dict(ea, history='H1')
    okk = N.chart_key(ea) == N.chart_key(eb) and N.chart_key(ea) != N.chart_key(ec) and N.chart_key(ea) != N.chart_key(ed)
    okk &= (s1_['status'] == 'converged' and s1_['M_star'] == 2.0e13 and s1_['it'] == 1 and s1_['final']['strict']
           and s2_['status'] == 'converged' and s2_['it'] == 2 and abs(s2_['M_star'] / (2.2e13 * math.sqrt(1 + 1e-6 / 8.8))
                                                                      - 1) < 1e-6
           and s3_['status'] == 'left the range' and s3_['it'] == 2 and s4_['status'] == 'lost'
           and s5_['status'] == 'not converged' and s5_['it'] == N.FP_ITERS
           and s6_['status'] == 'converged' and abs(s6_['M_star'] / 1.6e13 - 1) < 2e-3 and s6_['it'] <= 6
           and s6_['steps'][1]['mode'] == 'bracket'
           and s7_['status'] == 'converged' and abs(s7_['M_star'] / 1.6e13 - 1) < 2e-3 and s7_['it'] <= 4
           and s7_['steps'][1]['mode'] == 'secant'
           and s8_['status'] == 'left the range' and s8_['it'] == 6 and s8_['exit'] == 'bottom'
           and [s['mode'] for s in s8_['steps']] == ['map', 'flat', 'flat', 'flat', 'flat', 'map fallback']
           and s10['status'] == 'converged' and s10['steps'][0]['accepted'] is False and s10['steps'][1]['mode'] == 'bracket'
           and abs(s10['M_star'] / 2e13 - 1) < 2e-3 and s10['it'] == 2
           and s11['status'] == 'converged' and abs(s11['M_star'] / 1e12 - 1) < 2e-3 and s11['it'] <= 6
           and s12['status'] == 'converged' and abs(s12['M_star'] / 1e12 - 1) < 2e-3 and s12['it'] <= 6
           and s13['status'] == 'converged' and abs(s13['M_star'] / rootU - 1) < 2e-3
           and 'map fallback' in [s['mode'] for s in s13['steps']] and 'descent' in [s['mode'] for s in s13['steps']]
           and s14['status'] == 'converged' and abs(s14['M_star'] / 1e13 - 1) < 2e-3 and s14['steps'][1]['mode'] == 'backtrack'
           and s15['status'] == 'error' and s16['status'] == 'error'
           and kind0 == 'map' and abs(alt0 / (2.0e13 / 1.46) - 1) < 1e-12
           and s9_['status'] == 'converged' and s9_['it'] == 2 and s9_['steps'][0]['accepted'] is False
           and s9_['steps'][1]['mode'] == 'mirror' and abs(s9_['M_star'] / (2.0e13 / 1.46) - 1) < 2e-3
           and fs[0][2] == 'mirror' and abs(fs[0][0] / (4e26 / 6e13) - 1) < 1e-12 and fs[0][1] is None
           and fs[1] == (None, None, 'not searched') and fs[2][2] == 'map' and fs[2][1] is None)
    # the grid-short count (sec. 3.2): passes resolved or not by their chart point's search
    def stt(status, **kw):
        return dict(status=status, **kw)
    lg = math.log
    eA = dict(ea, link=dict(below_grid=True, m_L1=5e12))                  # below the grid, left at the bottom, root far
    eB = dict(ec, link=dict(below_grid=True, m_L1=6e12))                  # below the grid, not converged
    eC = dict(ed, link=dict(below_grid=False, m_L1=2e13))                 # in the grid, converged
    eD = dict(ea, cls=4, link=dict(below_grid=True, m_L1=5e9))            # below the grid, not searched
    eE = dict(ea, cls=5, link=dict(below_grid=False, m_L1=3e13))          # in the grid, bottom exit, line root 5e9 GeV
    eF = dict(ea, cls=6, link=dict(below_grid=False, m_L1=3e13))          # in the grid, bottom exit, line root 1e6 GeV
    eG = dict(ea, cls=7, link=dict(below_grid=False, m_L1=3e13))          # in the grid, bottom exit, line root behind
    eH = dict(ea, cls=8, link=dict(below_grid=True, m_L1=7e12))           # below the grid, lost
    eI = dict(ea, cls=9, link=dict(below_grid=True, m_L1=7e12))           # below the grid, top exit
    sk = {N.chart_key(eA): stt('left the range', exit='bottom', x_line=lg(1e6), M_low=2e10),
          N.chart_key(eB): stt('not converged'), N.chart_key(eC): stt('converged'),
          N.chart_key(eE): stt('left the range', exit='bottom', x_line=lg(5e9), M_low=2e10),
          N.chart_key(eF): stt('left the range', exit='bottom', x_line=lg(1e6), M_low=2e10),
          N.chart_key(eG): stt('left the range', exit='bottom', x_line=lg(3e10), M_low=2e10),
          N.chart_key(eH): stt('lost'), N.chart_key(eI): stt('left the range', exit='top', x_line=lg(1e14), M_low=5e12)}
    nb, un = N.unresolved_passes({7: [eA, eB, eC, eE, eF, eG, eH, eI], 6: [eD]}, sk)
    okk &= (nb == 5 and [(u['k'], u['status'], u['below_grid']) for u in un]
            == [(6, 'not searched', True), (7, 'not converged', True), (7, 'left the range', False), (7, 'lost', True)])
    ok &= check('(k) the chart-point key (one point found at several grid points is merged), the fixed-point search on '
                'hand-built results (converged in one step and in two; a geometric runaway leaving the range; a lost '
                'point; a discontinuous oscillation not converged in %d evaluations; a cycling map bracketed and '
                'converged; a repelling root reached by the secant; a flat descent leaving the range after 6 evaluations; '
                'a cap-pinned pass lost at its map point and converged at its mirror point; a map point above the cap '
                'bracketing the root; near-linear maps converged by the secant; a U-shaped g reached by the map fallback '
                'and the downward sweep; a backtrack inside an existence window; worker errors and non-finite masses), '
                'the start rule (map point, mirror point, not searched) and the grid-short count (statuses %s ; '
                'evaluations %s ; unresolved %s)'
                % (N.FP_ITERS, [s['status'] for s in (s1_, s2_, s3_, s4_, s5_, s6_, s7_, s8_, s9_, s10, s11, s12, s13, s14,
                                                       s15, s16)],
                   [s['it'] for s in (s6_, s7_, s8_, s9_, s10, s11, s12, s13, s14)],
                   [(u['k'], u['status']) for u in un]), okk)
    # (j) the R0 comparison on Test BAU-L's synthetic dry record
    ref, info = N.r0_reference(True)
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
    okj = rep0['pass'] and rep0['max_dev'] == 0.0 and not any(bad)
    ok &= check('(j) R0 comparison on %s (%d exact points): the record against itself passes (max dev %.1e); a spectrum '
                'changed by 1e-9, a dropped exact point, a strict-count change and a missing job are refused (%s)'
                % (info['path'], rep0['n_points'], rep0['max_dev'], bad), okj)
    return dict(pass_=bool(ok))


# ======================================================================================================================
def main():
    ctx = N.startup('controls', __file__)
    for part in (c0, r1, r2, r3, s2n):
        part()
    hdr('SUMMARY')
    all_pass = all(CTRL.get(k, {}).get('pass') is True for k in N.CONTROL_NAMES)
    for k in N.CONTROL_NAMES:
        say('  control %-4s %s' % (k, 'PASS' if CTRL.get(k, {}).get('pass') else 'FAIL/MISSING'))
    say('\n  all controls pass: %s' % all_pass)
    N.write_json(ctx, dict(controls=CTRL, all_pass=bool(all_pass)))


if __name__ == '__main__':
    main()
