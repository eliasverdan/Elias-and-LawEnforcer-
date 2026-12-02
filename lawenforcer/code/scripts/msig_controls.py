"""msig_controls.py -- Test M-Sigma, controls K1-K14 (protocol section 2).

Usage (Codex CPython 3.12 runtime, PYTHONIOENCODING=utf-8, from SR/scripts):
  python msig_controls.py [--run N]                  real run (only after the freeze)
  MSIG_DRY=1 python msig_controls.py [--run N]       dry run (pre-freeze; output in SR/notes/test_msigma_2026-09-30/dry)
-> msig_controls_runN_output.txt, msig_controls.json, msig_controls_runN.json

K1  prefix hash (real runs), pinned modules and input records, own sha256 (in startup)
K2  Test M's central fit at M-bar_Pl through the new code path, Sigma removed (the wrapper with M_Sigma = 1e30 GeV)
K3  W1a and W1b likewise
K4  T4.C at M_Pl likewise
K5  Test M's S1 scan at M-bar_Pl likewise                          (K2-K5: the map's job_controls, pbm_run.py 23-74)
K6  b and bab of LRT+Sigma (complex and real), and the Sigma shift of LR0 and LR, against hand values (exact fractions)
K7  gauge running only, at fixed x: the wrapper with M_Sigma below the matching scale equals the plain content swap,
    with M_Sigma above k_tr equals LRT; at interior thresholds equals an independent hand split; at one loop equals
    the analytic running.  No M_t, M_h, n* or Q solve with Sigma present.
K8  the split machinery through full Q solves with a null multiplet (no Sigma): fixed point and fit at M-bar_Pl
K9  the collect code on the map's own C1 record reproduces the map's windows (W_exp; W_th = the kill window at
    Delta'_kill = 0.381), T-n and label; the label rules (kill window, root set, precedence, cap, code failures,
    above-range status; round 2: census coverage, the cap over unexplored points, the neighbour rule, the referee's
    demonstration, the parabola vertex; round 3: a bracket rejected as not valid, code-type exceptions in failed
    solves) on synthetic records; the stand-in records and qualification; K13's pass logic (round 3: code failures);
    the verdict truth table
K10 the copied fit rule (msig_common sec. 3b) with n_hi = 4.0 and item 2 off reproduces pbm_common's functions exactly
    (apart from the added record fields), at the map's LRT anchor and at the scan point 10^16.00 (no Sigma)
K11 item 2 exercised without Sigma: the production fit at 10^15.25 from the map's inconsistent root n = 3.2025
K11b item 2 at a forced inconsistent anchor (no Sigma): the curve keeps the rule's root, the scan's two consistent
    roots are recorded, the continuation state is the rule root's
K12 a non-null split (a real bidoublet, no Sigma) through full Q solves at (M-bar_Pl, n = 1.50): the two limits
K13 the same two limits with Sigma at M-bar_Pl and 10^16.50 (n = 1.50) -- AFTER THE FREEZE ONLY (the real controls
    run); a pair that did not converge is "not evaluable (solver)" and K13 fails only on an evaluable pair that
    disagrees (round 2, finding 1), or on a pair whose solves recorded a code-type exception in a failed solve (a code
    failure; round 3, point b); in a dry run the same code path runs with the null multiplet in place of Sigma
K14 R7 (round 2, finding 3): with Test M's solve_Q forced to fail on its first call at the LRT anchor (n = 1.50) the
    damped branch reproduces the undamped solution to 1e-6 GeV; the Sigma-multiplicity homotopy path, run with the
    real bidoublet X (no Sigma), reproduces the direct solves (plain swap and threshold wrapper) to 1e-5 GeV
"""
import sys
import pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import msig_common as S
ctx = S.startup('controls', __file__)
import math
import json
import time
import contextlib
from fractions import Fraction as Fr
import numpy as np

P, M, E, C, J = S.P, S.M, S.E, S.C, S.J
say, hdr = S.say, S.hdr
T0 = time.time()
out = {}


def fmt_ok(b):
    return 'PASS' if b else 'FAIL'


# ================================================================================================================
# K1 (start-up checks, recorded)
# ================================================================================================================
hdr('K1: prefix, pinned modules and input records, own sha256')
k1_ok = bool(ctx['pins_ok'] and (ctx['prefix_ok'] or S.DRY))
say('  prefix %s (%s) ; pins and inputs %s ; source %s' % (ctx['prefix'], 'PASS' if ctx['prefix_ok'] else
                                                           ('not frozen: dry run' if S.DRY else 'FAIL'),
                                                           fmt_ok(ctx['pins_ok']), ctx['source_sha256']))
say('  K1 %s' % fmt_ok(k1_ok))
out['K1'] = dict(ok=k1_ok, prefix=ctx['prefix'], prefix_ok=ctx['prefix_ok'], pins=ctx['pins'], inputs=ctx['inputs'],
                 source_sha256=ctx['source_sha256'], rebindings=ctx['rebindings'])

# ================================================================================================================
# K2-K5: the map's controls through the new code path, Sigma removed (pbm_run.py job_controls, lines 23-74)
# ================================================================================================================
mem = S.member('K-pass')
hdr('K2: Test M central fit at k_tr = Mbar_Pl (start n0 = 1.50 from content_guess), member %s' % mem['key'])
say('  %s' % mem['desc'])
g0 = S.guess_for(mem)
r2, s2 = S.fit_point(mem, P.MPLR, g0, g0, 1.50)
say('  ' + P.fmt(r2))
ok2 = ('error' not in r2 and abs(r2['n'] - P.TM['n']) < 1e-5 and abs(r2['Mt'] - P.TM['Mt']) < 1e-3)
say('  K2 %s: n* %.7f vs %.7f (tol 1e-5), M_t %.6f vs %.6f (tol 1e-3) ; wrapper %s'
    % (fmt_ok(ok2), r2.get('n', float('nan')), P.TM['n'], r2.get('Mt', float('nan')), P.TM['Mt'], r2['wrapper']))
out['K2'] = dict(ok=ok2, rec=r2)
if s2 is None:
    s2 = g0
    r2 = dict(r2, n=P.TM['n'])
hdr('K3: W1a (Mbar_Pl/10) and W1b (10 Mbar_Pl)')
ok3 = True
out['K3'] = {}
for lab, k in (('W1a', P.MPLR / 10), ('W1b', P.MPLR * 10)):
    r, _ = S.fit_point(mem, k, s2, g0, r2['n'])
    say('  ' + P.fmt(r))
    tn, tm = P.TM[lab]
    ok = 'error' not in r and abs(r['n'] - tn) < 1e-3 and abs(r['Mt'] - tm) < 1e-2
    say('  K3 %s %s: n* %.5f vs %.4f (tol 1e-3), M_t %.4f vs %.3f (tol 1e-2)'
        % (lab, fmt_ok(ok), r.get('n', float('nan')), tn, r.get('Mt', float('nan')), tm))
    out['K3'][lab] = dict(rec=r, ok=ok)
    ok3 = ok3 and ok
out['K3']['ok'] = ok3
hdr('K4: T4.C at k_tr = M_Pl')
r4, _ = S.fit_point(mem, P.MPL, s2, g0, r2['n'])
say('  ' + P.fmt(r4))
tn, tm = P.TM['T4C']
ok4 = 'error' not in r4 and abs(r4['n'] - tn) < 1e-3 and abs(r4['Mt'] - tm) < 1e-2
say('  K4 %s: n* %.6f vs %.6f (tol 1e-3), M_t %.4f vs %.4f (tol 1e-2)'
    % (fmt_ok(ok4), r4.get('n', float('nan')), tn, r4.get('Mt', float('nan')), tm))
out['K4'] = dict(rec=r4, ok=ok4)
hdr('K5: Test M S1 scan at Mbar_Pl')
ok5 = True
rows = []
st = s2
for n, mh in sorted(P.TM['S1'].items()):
    r, s = S.solve_point(mem, P.MPLR, n, st, g0)
    if s is not None:
        st = s
    ok = 'error' not in r and abs(r['Mh'] - mh) < 1e-2
    say('  n = %.2f  M_h = %s vs %.3f  M_t = %s  %s'
        % (n, ('%.4f' % r['Mh']) if 'Mh' in r else r.get('error'), mh,
           ('%.4f' % r['Mt']) if 'Mt' in r else '-', fmt_ok(ok)))
    rows.append(dict(n=n, rec=r, ok=ok))
    ok5 = ok5 and ok
out['K5'] = dict(rows=rows, ok=ok5)
say('  K2-K5 wall time %.0f s' % (time.time() - T0))

# ================================================================================================================
# K6: gauge coefficients against hand values
# ================================================================================================================
hdr('K6: b and bab of LRT+Sigma (complex, real) and the Sigma shift of LR0 and LR, against hand values')
t6 = time.time()
B_LRT = [Fr(-10), Fr(-2), Fr(-2)]
BAB_LRT = [[Fr(-117, 2), Fr(15, 2), Fr(15, 2)], [Fr(75, 2), Fr(26), Fr(3)], [Fr(75, 2), Fr(3), Fr(26)]]
DB_S = [Fr(16, 3), Fr(5), Fr(5)]                                        # complex (15,2,2): S2 = (16, 15, 15), b = S2/3
DBAB_S = [[Fr(896, 3), Fr(48), Fr(48)], [Fr(240), Fr(65), Fr(45)], [Fr(240), Fr(45), Fr(65)]]


def add(A, B, c=Fr(1)):
    if isinstance(A[0], list):
        return [[a + c * b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]
    return [a + c * b for a, b in zip(A, B)]


hand = {'LRT': (B_LRT, BAB_LRT), 'LRT+S': (add(B_LRT, DB_S), add(BAB_LRT, DBAB_S)),
        'LRT+Sr': (add(B_LRT, DB_S, Fr(1, 2)), add(BAB_LRT, DBAB_S, Fr(1, 2)))}
k6 = {}
ok6 = True
for key, (bh, babh) in hand.items():
    be, babe = E.ps_gauge_coeffs(E.FERMIONS_PS, S.REGISTERED.get(key, M.CONTENTS[key]))
    db = max(abs(float(x) - y) for x, y in zip(bh, be))
    dbab = max(abs(float(babh[i][j]) - babe[i][j]) for i in range(3) for j in range(3))
    par = bool(be[1] == be[2] and babe[1][1] == babe[2][2] and babe[1][0] == babe[2][0] and babe[0][1] == babe[0][2]
               and babe[1][2] == babe[2][1])
    ok = db < 1e-12 and dbab < 1e-12 and par
    say('  %-7s b = %s (hand %s) ; bab = %s ; max |diff| b %.1e bab %.1e ; L-R symmetric %s -> %s'
        % (key, np.round(be, 12).tolist(), [str(v) for v in bh], np.round(babe, 10).tolist(), db, dbab, par, fmt_ok(ok)))
    k6[key] = dict(b=be.tolist(), bab=babe.tolist(), b_hand=[str(v) for v in bh],
                   bab_hand=[[str(v) for v in r] for r in babh], max_diff_b=db, max_diff_bab=dbab, LR_symmetric=par, ok=ok)
    ok6 = ok6 and ok
for base, key in (('LR0', 'LR0+S'), ('LR', 'LR+S')):
    b0, bab0 = E.ps_gauge_coeffs(E.FERMIONS_PS, M.CONTENTS[base])
    b1, bab1 = E.ps_gauge_coeffs(E.FERMIONS_PS, M.CONTENTS[key])
    db = max(abs((b1[i] - b0[i]) - float(DB_S[i])) for i in range(3))
    dbab = max(abs((bab1[i][j] - bab0[i][j]) - float(DBAB_S[i][j])) for i in range(3) for j in range(3))
    ok = db < 1e-12 and dbab < 1e-12
    say('  %-7s minus %-4s: b shift %s, bab shift max |diff from hand| %.1e -> %s'
        % (key, base, np.round(b1 - b0, 12).tolist(), dbab, fmt_ok(ok)))
    k6[key + '_shift'] = dict(b_shift=(b1 - b0).tolist(), max_diff_b=db, max_diff_bab=dbab, ok=ok)
    ok6 = ok6 and ok
# the swap itself builds the same coefficients (and the engine contents are untouched afterwards)
with J.swap_content(M.CONTENTS['LRT+S']) as cS:
    bsw, babsw = np.array(cS['b']), np.array(cS['bab'])
same = bool(np.array_equal(bsw, E.ps_gauge_coeffs(E.FERMIONS_PS, M.CONTENTS['LRT+S'])[0]) and
            np.array_equal(babsw, E.ps_gauge_coeffs(E.FERMIONS_PS, M.CONTENTS['LRT+S'])[1]) and
            E.CONTENTS['composite']['scalars'] == J.SC_COMPOSITE)
say('  swap_content(LRT+S) carries the same (b, bab), restored afterwards: %s' % fmt_ok(same))
ok6 = ok6 and same
k6['swap_same'] = same
say('  K6 %s (%.1f s)' % (fmt_ok(ok6), time.time() - t6))
out['K6'] = dict(k6, ok=ok6)

# ================================================================================================================
# K7: gauge running only, at fixed x (the map's anchor solution at Mbar_Pl); only g4, gL, gR are compared
# ================================================================================================================
hdr('K7: the threshold wrapper against the plain swap, LRT, a hand split and one-loop analytic running (gauge only)')
t7 = time.time()
cur = json.loads((S.SR / 'results' / 'pbm_curve_LRT.json').read_text(encoding='utf-8'))
U = cur['anchor']['snap']['u']
X = np.array(U[:3], float)
YUK = tuple(float(v) for v in U[3:6])
say('  fixed x = (ln m_R, ln(Lambda/m_R), 1/alpha_U) = %s (m_R = %.4e, Lambda = %.4e) and Yukawas at Lambda %s, from '
    'the map\'s anchor record (Test M\'s solution at Mbar_Pl)' % (X.tolist(), math.exp(X[0]), math.exp(X[0] + X[1]),
                                                                  list(YUK)))
TOL7 = 1e-9


def gauge_path(k_tr, swap, spec=None, gl=2):
    """The production code path for the gauge couplings: pl_upper_start (upward run Lambda -> k_tr, quartics frozen)
    and the downward PS run k_tr -> matching scale through pt_engine.integrate (so through the wrapper), here with the
    quartics frozen too.  Returns the couplings at k_tr and the dense downward solution."""
    cfg = C.cfg_pl(n_target=1.5, k_tr=float(k_tr), ps_gl=gl)
    cfg['pl_yuk_L'] = YUK
    S.reset_stats()
    cm = S.member_ctx(spec) if spec is not None else contextlib.nullcontext()
    with J.swap_content(swap), cm:
        with S.threshold_at(X) as ts:
            tk, yk, up = C.pl_upper_start(X, 0.0, cfg)
            P0 = E.ps_params(cfg, True, True)
            P0['freeze_quartics'] = True
            tm = float(X[0]) + math.log(cfg['match_c'])
            seg = E.integrate(E.ps_rhs, tk, tm, list(yk), args=(P0,), dense=True)
    return dict(ts=ts, tk=tk, tm=tm, up_end=np.array(yk[:3], float), seg=seg, stats=S.stats_snapshot())


def hand_split(k_tr, t_sig, gl=2):
    """An independent split (not the wrapper): pt_engine's original integrate on ps_rhs with explicitly built parameter
    dicts, LRT below t_sig and LRT+Sigma above, upward then downward."""
    with J.swap_content(M.SC_LRT) as c_lo:
        pass
    with J.swap_content(M.SC_LRT + [S.SIGMA_C]) as c_hi:
        pass
    base = dict(gl=gl, has_s=True, has_N=True, yuk2_f=False, scalar_loops='reduced', freeze_quartics=True)
    Plo, Phi = dict(base, content=c_lo), dict(base, content=c_hi)
    INT = S._ORIG_INTEGRATE
    tR, u, aU = [float(v) for v in X]
    tL, tk, tm = tR + u, math.log(k_tr), tR
    g = math.sqrt(4 * math.pi / aU)
    y0 = [g, g, g, YUK[0], YUK[1], YUK[2], 0.0, 0.0, 0.0]
    if tL < t_sig < tk:
        a = INT(E.ps_rhs, tL, t_sig, y0, args=(Plo,))
        yk = list(INT(E.ps_rhs, t_sig, tk, list(a.y[:, -1]), args=(Phi,)).y[:, -1])
    else:
        yk = list(INT(E.ps_rhs, tL, tk, y0, args=(Phi if t_sig <= tL else Plo,)).y[:, -1])
    yk[6] = yk[7] = yk[8] = 0.0
    if tm < t_sig < tk:
        a = INT(E.ps_rhs, tk, t_sig, yk, args=(Phi,), dense=True)
        b = INT(E.ps_rhs, t_sig, tm, list(a.y[:, -1]), args=(Plo,), dense=True)
        g_at = lambda t: (a.sol(t) if t >= t_sig else b.sol(t))[:3]
    else:
        s = INT(E.ps_rhs, tk, tm, yk, args=(Phi if t_sig <= tm else Plo,), dense=True)
        g_at = lambda t: s.sol(t)[:3]
    return np.array(yk[:3], float), g_at


def analytic_g(t, t_sig, b_lo, b_hi):
    """One-loop running from g_U at Lambda: 1/g^2(t) = 1/g_U^2 - 2 K1 int_{t_L}^{t} b(t') dt', b = b_hi above t_sig."""
    tR, u, aU = [float(v) for v in X]
    tL = tR + u

    def integral(a, b):                                   # int_a^b of the step b(t), a < b
        if t_sig is None:
            return b_lo * (b - a)
        lo_len = max(0.0, min(b, t_sig) - a)
        hi_len = max(0.0, b - max(a, t_sig))
        return b_lo * lo_len + b_hi * hi_len
    I = integral(tL, t) if t >= tL else -integral(t, tL)
    inv = aU / (4 * math.pi) - 2 * E.K1 * I
    return 1.0 / np.sqrt(inv)


def scales(r):
    tR, u = float(X[0]), float(X[1])
    cand = [r['tk'], math.log(1e18), math.log(1e17), math.log(1e16), math.log(2e15), math.log(1e15) + 1e-6,
            math.log(1e15) - 1e-6, tR + u, math.log(5e14), tR + math.log(10) + 1e-6, tR + math.log(10) - 1e-6,
            math.log(1e14), r['tm']]
    return [t for t in cand if r['tm'] - 1e-12 <= t <= r['tk'] + 1e-12]


def cmp(ra, g_at_b, up_b):
    """max |g_a - g_b| over the scales and the couplings (g4, gL, gR), including the couplings at k_tr."""
    d = float(np.max(np.abs(ra['up_end'] - up_b)))
    for t in scales(ra):
        d = max(d, float(np.max(np.abs(ra['seg'].sol(t)[:3] - g_at_b(t)))))
    return d


b_lo, bab_lo = E.ps_gauge_coeffs(E.FERMIONS_PS, M.SC_LRT)
b_hi, bab_hi = E.ps_gauge_coeffs(E.FERMIONS_PS, M.SC_LRT + [S.SIGMA_C])
k7 = dict(cases=[])
ok7 = True
for k_tr, klab in ((P.MPLR, 'Mbar_Pl'), (10.0 ** 16.25, '10^16.25')):
    say('\n  k_tr = %s (%.4e GeV)' % (klab, k_tr))
    ref_swap = gauge_path(k_tr, M.SC_LRT + [S.SIGMA_C])
    ref_lrt = gauge_path(k_tr, M.SC_LRT)
    for t in scales(ref_swap)[:: max(1, len(scales(ref_swap)) // 5)]:
        say('    reference at mu = %.3e GeV: plain swap LRT+Sigma g = %s ; LRT g = %s'
            % (math.exp(t), np.round(ref_swap['seg'].sol(t)[:3], 9).tolist(), np.round(ref_lrt['seg'].sol(t)[:3], 9).tolist()))
    cases = [('(a) below matching', dict(key='K7a1', content='LRT', thr=('rel', 0.5), sigma=S.SIGMA_C), 'swap'),
             ('(a) below matching', dict(key='K7a2', content='LRT', thr=('abs', 1.0e10), sigma=S.SIGMA_C), 'swap'),
             ('(b) above k_tr', dict(key='K7b1', content='LRT', thr=('rel', 1.0e8), sigma=S.SIGMA_C), 'lrt'),
             ('(b) above k_tr', dict(key='K7b2', content='LRT', thr=('abs', 1.0e30), sigma=S.SIGMA_C), 'lrt'),
             ('(c) interior', dict(key='K7c1', content='LRT', thr=('rel', 10.0), sigma=S.SIGMA_C), 'hand'),
             ('(c) interior', dict(key='K7c2', content='LRT', thr=('abs', 1.0e15), sigma=S.SIGMA_C), 'hand')]
    for lab, spec, ref in cases:
        r = gauge_path(k_tr, M.SC_LRT, spec)
        if ref == 'swap':
            d = cmp(r, lambda t: ref_swap['seg'].sol(t)[:3], ref_swap['up_end'])
        elif ref == 'lrt':
            d = cmp(r, lambda t: ref_lrt['seg'].sol(t)[:3], ref_lrt['up_end'])
        else:
            up_h, g_h = hand_split(k_tr, r['ts'])
            d = cmp(r, g_h, up_h)
        # one-loop analytic check of the same configuration
        r1 = gauge_path(k_tr, M.SC_LRT, spec, gl=1)
        d1 = float(np.max(np.abs(r1['up_end'] - analytic_g(r1['tk'], r1['ts'], b_lo, b_hi))))
        for t in scales(r1):
            d1 = max(d1, float(np.max(np.abs(r1['seg'].sol(t)[:3] - analytic_g(t, r1['ts'], b_lo, b_hi)))))
        ok = d <= TOL7 and d1 <= TOL7
        ok7 = ok7 and ok
        say('    %-20s thr %-16s M_Sigma = %.4e GeV: max |dg| vs %-5s %.2e ; one loop vs analytic %.2e ; splits %d '
            '(up and down) -> %s' % (lab, spec['thr'], math.exp(r['ts']), ref, d, d1, r['stats']['splits'], fmt_ok(ok)))
        k7['cases'].append(dict(k_tr=k_tr, case=lab, thr=spec['thr'], M_Sigma=math.exp(r['ts']), ref=ref,
                                max_abs_dg=d, max_abs_dg_one_loop_vs_analytic=d1, splits=r['stats']['splits'], ok=ok))
    # the plain references themselves at one loop against the analytic running
    for lab, swap, bb in (('plain swap LRT+Sigma', M.SC_LRT + [S.SIGMA_C], b_hi), ('plain LRT', M.SC_LRT, b_lo)):
        r1 = gauge_path(k_tr, swap, None, gl=1)
        d1 = float(np.max(np.abs(r1['up_end'] - analytic_g(r1['tk'], None, bb, bb))))
        for t in scales(r1):
            d1 = max(d1, float(np.max(np.abs(r1['seg'].sol(t)[:3] - analytic_g(t, None, bb, bb)))))
        ok = d1 <= TOL7
        ok7 = ok7 and ok
        say('    %-20s one loop vs analytic %.2e -> %s' % (lab, d1, fmt_ok(ok)))
        k7['cases'].append(dict(k_tr=k_tr, case='one-loop reference', ref=lab, max_abs_dg_one_loop_vs_analytic=d1, ok=ok))
# the threshold scale of a down-run and the JoinedSolution's continuity
spec = dict(key='K7t', content='LRT', thr=('rel', 10.0), sigma=S.SIGMA_C)
with S.member_ctx(spec):
    ts_rel = S.threshold_t(X)
r = gauge_path(P.MPLR, M.SC_LRT, spec)
seg = r['seg']
cont = float(np.max(np.abs(seg.pieces[0].sol(seg.t_sigma) - seg.pieces[1].sol(seg.t_sigma))))
okt = bool(abs(ts_rel - (X[0] + math.log(10.0))) < 1e-14 and isinstance(seg, S.JoinedSolution) and cont == 0.0)
say('\n  t_Sigma(rel 10) - ln m_R - ln 10 = %.1e ; downward solution joined %s ; jump at t_Sigma %.1e -> %s'
    % (ts_rel - X[0] - math.log(10.0), isinstance(seg, S.JoinedSolution), cont, fmt_ok(okt)))
ok7 = ok7 and okt
k7['threshold_and_continuity'] = dict(dt=ts_rel - X[0] - math.log(10.0), joined=isinstance(seg, S.JoinedSolution),
                                      jump=cont, ok=okt)
say('  K7 %s (%.1f s)' % (fmt_ok(ok7), time.time() - t7))
out['K7'] = dict(k7, ok=ok7, tol=TOL7, x=X.tolist(), yukawas_at_Lambda=list(YUK))

# ================================================================================================================
# K8: the split machinery through full Q solves, null multiplet (no Sigma)
# ================================================================================================================
hdr('K8: split at 10 m_R and at 1e15 GeV with a null multiplet, through full Q solves and fits (no Sigma)')
t8 = time.time()
k8 = dict(fixed={}, fits={})
ok8 = True
ref, _ = S.solve_point(mem, P.MPLR, 1.50, s2, g0)
say('  reference (%s) at (Mbar_Pl, n = 1.50): M_h = %.7f  M_t = %.7f  splits %d'
    % (mem['key'], ref['Mh'], ref['Mt'], ref['wrapper']['splits']))
k8['fixed']['K-pass'] = ref
for key in ('K-null10', 'K-null1e15'):
    mk = S.member(key)
    r, s = S.solve_point(mk, P.MPLR, 1.50, s2, g0)
    w = r['wrapper']
    if 'error' in r:
        ok = False
        say('  %s: %s -> FAIL' % (key, r['error']))
    else:
        dmh, dmt = abs(r['Mh'] - ref['Mh']), abs(r['Mt'] - ref['Mt'])
        if mk['thr'][0] == 'rel':
            tchk = abs((w['last_t_sigma'] - w['last_x0']) - math.log(mk['thr'][1]))
        else:
            tchk = abs(w['last_t_sigma'] - math.log(mk['thr'][1]))
        xchk = abs(w['last_x0'] - s['u'][0])
        ok = bool(dmh < 1e-6 and dmt < 1e-6 and w['splits'] > 0 and tchk < 1e-12 and xchk < 1e-12)
        say('  %-10s M_h = %.7f  M_t = %.7f  |dM_h| %.1e |dM_t| %.1e (tol 1e-6) ; splits %d ; t_Sigma check %.1e ; '
            'last x0 = solution x0 %.1e -> %s' % (key, r['Mh'], r['Mt'], dmh, dmt, w['splits'], tchk, xchk, fmt_ok(ok)))
    k8['fixed'][key] = dict(rec=r, ok=ok)
    ok8 = ok8 and ok
for key in ('K-null10', 'K-null1e15'):
    mk = S.member(key)
    gk = S.guess_for(mk)
    r, _ = S.fit_point(mk, P.MPLR, gk, gk, 1.50)
    say('  ' + P.fmt(r))
    ok = bool('error' not in r and abs(r['n'] - P.TM['n']) < 1e-5 and abs(r['Mt'] - P.TM['Mt']) < 1e-3
              and r['wrapper']['splits'] > 0)
    say('  %-10s fit: n* %.7f vs %.7f (tol 1e-5), M_t %.6f vs %.6f (tol 1e-3), splits %d -> %s'
        % (key, r.get('n', float('nan')), P.TM['n'], r.get('Mt', float('nan')), P.TM['Mt'], r['wrapper']['splits'],
           fmt_ok(ok)))
    k8['fits'][key] = dict(rec=r, ok=ok)
    ok8 = ok8 and ok
say('  K8 %s (%.0f s)' % (fmt_ok(ok8), time.time() - t8))
out['K8'] = dict(k8, ok=ok8)

# ================================================================================================================
# K9: the collect code on the map's own record; the label rules on synthetic records; the verdict truth table
# ================================================================================================================
hdr('K9: the collect code on the map\'s recorded C1 curve; the label rules on synthetic records; the verdict table')
t9 = time.time()
import copy
mapc = json.loads((S.SR / 'results' / 'pbm_collect.json').read_text(encoding='utf-8'))
summ = S.member_summary(cur, True)
st_exp = {15.0: 'unsolved', 15.25: 'fit', 15.5: 'no fit', 15.75: 'no fit', 16.0: 'no fit'}
st_got = {p['logk']: p['status'] for p in summ['curve'] if p['grid_point']}
ok_st = all(st_got[k] == (st_exp.get(k, 'fit')) for k in st_got) and len(st_got) == 19
cn = summ['counts']
ok_cnt = bool(cn['fit'] == 15 and cn['no fit'] == 3 and cn['unsolved'] == 1 and cn['fit_consistent'] == 14 and
              cn['fit_inconsistent'] == 1 and cn['unexplored_for_cap'] == 0 and
              summ['unsolved_not_counted']['outside_cap_range'] == [15.0])


def same_windows(a, b):
    return (len(a) == len(b) and all(abs(x['lo'] - y['lo']) < 1e-12 and abs(x['hi'] - y['hi']) < 1e-12 and
                                     x['lo_reason'] == y['lo_reason'] and x['hi_reason'] == y['hi_reason']
                                     for x, y in zip(a, b)))


ok_w = same_windows(summ['W_exp'], mapc['W_exp']) and same_windows(summ['W_kill'], mapc['W_th'])
ok_tn = all(abs(x['lo'] - y['lo']) < 1e-12 and abs(x['hi'] - y['hi']) < 1e-12 for x, y in zip(summ['T_n'], mapc['T_n']))
ok_lab = summ['label'] == mapc['label'] == 'TARGET (edge-limited)' and summ['label_map_rule'] == mapc['label']
pm = summ['Mt_min']
ok_min = bool(pm and abs(pm['logk'] - 16.5) < 1e-12 and pm['parabola'] and abs(pm['parabola']['logk'] - 16.57) < 0.01
              and abs(pm['parabola']['Mt'] - 172.66) < 0.005)
say('  statuses %s -> %s' % ({('%.2f' % k): v for k, v in sorted(st_got.items())}, fmt_ok(ok_st)))
say('  counts %s ; not counted %s -> %s' % (cn, summ['unsolved_not_counted'], fmt_ok(ok_cnt)))
say('  W_exp %s\n  kill window at Delta\'_kill = 0.381 %s\n  (map: W_exp %s ; W_th %s) -> %s'
    % (summ['W_exp'], summ['W_kill'], mapc['W_exp'], mapc['W_th'], fmt_ok(ok_w)))
say('  T-n %s (map %s) -> %s' % (summ['T_n'], mapc['T_n'], fmt_ok(ok_tn)))
say('  label %s (map %s ; the map\'s rule %s) -> %s' % (summ['label'], mapc['label'], summ['label_map_rule'],
                                                     fmt_ok(ok_lab)))
say('  M_t,min %s (map text: 172.664 at 10^16.50 on the grid; parabola 172.66 near 10^16.57) -> %s' % (pm, fmt_ok(ok_min)))


def lifted(delta, base=None):
    c = copy.deepcopy(cur if base is None else base)
    for rr in list(c['points'].values()) + [c['anchor']]:
        if 'Mt' in rr:
            rr['Mt'] = rr['Mt'] + delta
    return c


def with_status(c, lks, kind):
    c = copy.deepcopy(c)
    for lk in lks:
        if kind == 'unsolved':
            c['points']['%.2f' % lk] = dict(logk=lk, error='no genuine root (synthetic)',
                                            fit=dict(method='scan', n_grid_solved=0, max_Mh_consistent_grid=float('nan'),
                                                     grid=[]))
        else:
            c['points']['%.2f' % lk] = dict(logk=lk, error='exception: synthetic', fit=dict(method='exception',
                                                                                           n_grid_solved=0))
    return c


def census_of(pts):
    """A partial synthetic census (only the listed points; the missing census points count as unexplored)."""
    return dict(points=[dict(label='synthetic', logk=lk, scan=dict(roots=roots, n_grid_solved=ns, above_range=False))
                        for lk, roots, ns in pts])


def root(n, Mt, cons=True):
    return dict(n=n, Mh=125.2, Mt=Mt, consistent=cons)


NGRID = [round(0.25 + 0.05 * i, 4) for i in range(116)]         # the census scan grid 0.25, 0.30, ..., 6.00


def scan_of(solved=None, mh=None, lam=0.1, roots=(), rejected=(), above=False):
    """A synthetic census scan on the 116-point grid: solved at the n in `solved` (every point if None), with
    M_h = mh(n) (default 124.0 GeV: below the target, no bracket) and lambda_s = lam at every solved point."""
    rows = []
    for n in NGRID:
        if solved is None or n in solved:
            rows.append((n, 124.0 if mh is None else mh(n), 173.0, lam, True, None))
        else:
            rows.append((n, None, None, None, None, 'synthetic failure'))
    return dict(roots=list(roots), rejected=list(rejected), n_grid=116, above_range=above, grid=rows,
                n_grid_solved=sum(1 for r in rows if r[5] is None))


def census_full(over=None):
    """A synthetic census at the anchor and the 13 points 15.25-18.25: every point explored (116 of 116 solved, no
    root) unless over[log10 k] gives its scan (or 'exception')."""
    over = over or {}
    pts = []
    for lk in [S.LMPLR] + list(S.CAP_POINTS):
        sc = over.get(round(lk, 2))
        if isinstance(sc, str) and sc == 'exception':
            pts.append(dict(label='synthetic', logk=lk, exception='synthetic'))
        else:
            pts.append(dict(label='synthetic', logk=lk, scan=sc if sc is not None else scan_of()))
    return dict(points=pts)


def fails_through(c, conds, f_ktr=4.2, pert=None):
    """Every fit of curve c made inconsistent through the conditions conds (a subset of a-d), with f(k_tr) = f_ktr and
    the per-coupling maxima pert (round 2, finding 5)."""
    c = copy.deepcopy(c)
    for rr in list(c['points'].values()) + [c['anchor']]:
        if 'error' in rr:
            continue
        cons = dict(rr.get('consistency') or {})
        for x in ('a', 'b', 'c', 'd'):
            cons[x] = x not in conds
        cons.update(consistent=not conds, f_ktr=f_ktr)
        rr['consistency'] = cons
        rr['consistent'] = not conds
        rr['pert'] = pert
    return c


def ms(c, census=None, dk=S.DPRIME, ctrl=True, extra=None):
    return S.member_summary(c, ctrl, None, census, dk, extra)


def with_failed(c, lk, failed=None, wrapper=None):
    """Curve c with the failed-solve records (and wrapper counters) of the point at log10 k = lk (the anchor if lk is
    None) replaced (round 3, point b)."""
    c = copy.deepcopy(c)
    r = c['anchor'] if lk is None else c['points']['%.2f' % lk]
    if failed is not None:
        r['failed_solves'] = failed
    if wrapper is not None:
        r['wrapper'] = dict(r.get('wrapper') or {}, **wrapper)
    return c


FS_CODE = [dict(n=1.4, k_tr=1e17, error='no Q solution at n = 1.400000 (synthetic)', error_type='RuntimeError',
                last_integration_error='TypeError: synthetic', code_error='TypeError: synthetic')]
FS_OLD = [dict(n=1.4, k_tr=1e17, error='no Q solution at n = 1.400000 (synthetic)',
               last_integration_error='KeyError: synthetic')]
FS_VAL = [dict(n=4.15, k_tr=10.0 ** 15.25, error='no Q solution at n = 4.150000 (synthetic)', error_type='RuntimeError',
               last_integration_error='ValueError: t = 35.1171 outside the PS region', code_error=None)]
FS_RAISED = [dict(n=1.4, k_tr=1e17, error="'NoneType' object is not subscriptable", error_type='TypeError',
                  last_integration_error=None, code_error="TypeError: 'NoneType' object is not subscriptable")]
FS_ATTR = [dict(n=2.0, k_tr=10.0 ** 16.25, error='no Q solution at n = 2.000000 (synthetic)', error_type='RuntimeError',
                last_integration_error='AttributeError: synthetic', code_error='AttributeError: synthetic')]


FIVE = (15.25, 15.5, 15.75, 16.0, 16.25)
c10, c07, c08 = lifted(1.0), lifted(0.7), lifted(0.8)
c10i2 = copy.deepcopy(c10)
r18 = c10i2['points']['18.50']
r18['consistent'] = False
r18['item2'] = dict(kept='rule root (inconsistent)', rule_root=dict(n=r18['n'], Mt=r18['Mt']),
                    scan=dict(roots=[root(1.5, 172.70)]))
c10u = with_status(c10, FIVE, 'unsolved')
thin = scan_of({5.9, 5.95, 6.0}, mh=lambda n: 122.0)          # the referee's thin census: 3 of 116 solved, M_h < 125.20
HIDDEN = (16.25, 16.5, 16.75, 17.0)
cB = copy.deepcopy(c08)
for lk in HIDDEN:
    cB['points']['%.2f' % lk] = dict(logk=lk, error='no genuine root (synthetic)', fit=dict(
        method='scan', n_grid_solved=3, max_Mh_consistent_grid=121.8,
        grid=[(5.9, -3.0, 0.1, True, None), (5.95, -3.2, 0.1, True, None), (6.0, -3.4, 0.1, True, None)]))
census_B_as_built = dict(points=[dict(label='synthetic', logk=lk, scan=dict(roots=[], n_grid_solved=3, above_range=False))
                                 for lk in HIDDEN])
mt1650 = cur['points']['16.50']['Mt']
gap = pm['Mt'] - pm['parabola']['Mt']                           # grid minimum minus the parabola vertex (map: ~0.005)
d_in = S.MT_EXP + S.BOUND_EXP + S.DPRIME - mt1650 + gap / 2     # grid minimum just outside the kill window, vertex in
c_vin, c_vout = lifted(d_in), lifted(d_in + gap)
PERT_OK = dict(PS_max_yt=1.0, PS_max_ynu=0.5, PS_max_f=4.3, PS_max_abs_lambda=1.0, SM_max_abs_lambda=0.5, SM_max_yt=1.0)
c_fa = fails_through(c07, ('a',))                                # every root inconsistent through f only (a)
c_fb = fails_through(c07, ('b',), 4.2, PERT_OK)                  # ... through (b) with f(k_tr) >= sqrt(4 pi)
c_fc = fails_through(c07, ('c',))                                # ... through (c): not f
c_far = fails_through(lifted(3.0), ('a',))                       # no root within the kill window
NOT_VALID = 'not valid (|M_h - 125.20| or continuity)'          # census_scan's reason for such a rejection
c10real = copy.deepcopy(c10)
c10real['member'] = 'real'                                       # the real variant: a two-point census by design
census_two = dict(points=[dict(label='synthetic', logk=S.LMPLR, scan=scan_of()),
                          dict(label='synthetic', logk=16.5, scan=scan_of())])
cases = [
    ('map curve', ms(cur), 'TARGET (edge-limited)'),
    ('lifted +1.0 (miss 0.514 > 0.381)', ms(c10), 'NO TARGET (robust)'),
    ('lifted +0.7 (miss 0.214 <= 0.381)', ms(c07), 'NO TARGET (marginal)'),
    ('lifted +1.0, Delta\'_kill = 0.6', ms(c10, None, 0.6), 'NO TARGET (marginal)'),
    ('lifted +1.0, partial census, a root in W_exp at 17.00', ms(c10, census_of([(17.0, [root(1.4, 172.80)], 50)])),
     'TARGET (census)'),
    ('lifted +1.0, full census, a root in the kill window at 17.00', ms(c10, census_full(
        {17.0: scan_of(roots=[root(1.4, 173.30)])})), 'NO TARGET (marginal)'),
    ('lifted +1.0, full census, an inconsistent root in W_exp', ms(c10, census_full(
        {17.0: scan_of(roots=[root(1.4, 172.80, False)])})), 'NO TARGET (robust)'),
    ('lifted +1.0, item-2 root in W_exp at 18.50', ms(c10i2), 'TARGET (census)'),
    ('map curve, 5 unsolved in 15.25-18.25', ms(with_status(cur, (15.25, 15.5, 15.75, 16.0, 18.25), 'unsolved')),
     'TARGET (edge-limited)'),
    ('lifted +1.0, 5 unsolved, a census root in W_exp', ms(c10u, census_of([(17.0, [root(1.4, 172.8)], 50)])),
     'TARGET (census)'),
    ('lifted +1.0, 5 unsolved, no census', ms(c10u), 'INCONCLUSIVE'),
    ('lifted +1.0, 5 unsolved; census at 16.25 solved 10 (was robust in v3)', ms(c10u, census_full(
        {15.25: scan_of(set()), 15.5: scan_of(set()), 15.75: scan_of(set()), 16.0: scan_of(set()),
         16.25: scan_of(set(NGRID[-10:]))})), 'INCONCLUSIVE'),
    ('lifted +1.0, 5 unsolved; census at 16.25 solved 58', ms(c10u, census_full(
        {15.25: scan_of(set()), 15.5: scan_of(set()), 15.75: scan_of(set()), 16.0: scan_of(set()),
         16.25: scan_of(set(NGRID[-58:]))})), 'NO TARGET (robust)'),
    ('lifted +1.0, 6 unsolved outside 15.25-18.25', ms(with_status(c10, (15.0, 18.5, 18.75, 19.0, 19.25, 19.5),
                                                                   'unsolved')), 'NO TARGET (robust)'),
    ('lifted +1.0, an exception at 17.00 (code failure)', ms(with_status(c10, (17.0,), 'exception')), 'INCONCLUSIVE'),
    ('lifted +1.0, a census exception at 17.00', ms(c10, census_full({17.0: 'exception'})), 'INCONCLUSIVE'),
    ('controls failed', ms(cur, None, S.DPRIME, False), 'INCONCLUSIVE'),
    # round 2 (finding 2): coverage, the cap over unexplored points, the neighbour rule
    ('lifted +1.0, full census explored everywhere', ms(c10, census_full()), 'NO TARGET (robust)'),
    ('referee demo A: lifted +0.8, no census', ms(c08), 'NO TARGET (marginal)'),
    ('referee demo B as built (census at the 4 thin points)', ms(cB, census_B_as_built), 'INCONCLUSIVE'),
    ('referee demo B, the other census points explored', ms(cB, census_full({lk: thin for lk in HIDDEN})),
     'NO TARGET (marginal)'),
    ('lifted +1.0, 16.25 solved 57 of 116 (next to the closest root)', ms(c10, census_full(
        {16.25: scan_of(set(NGRID[59:]))})), 'NO TARGET (marginal)'),
    ('lifted +1.0, 16.25 solved 58 of 116', ms(c10, census_full({16.25: scan_of(set(NGRID[58:]))})),
     'NO TARGET (robust)'),
    ('lifted +1.0, 15.25 solved 57 of 116 (far from the window)', ms(c10, census_full(
        {15.25: scan_of(set(NGRID[59:]))})), 'NO TARGET (robust)'),
    ('lifted +1.0, an unsolved stretch across M_h = 125.20 at 16.75', ms(c10, census_full(
        {16.75: scan_of(set(NGRID) - set(NGRID[20:26]), mh=lambda n: 125.2 + (n - 1.5))})), 'NO TARGET (marginal)'),
    ('lifted +1.0, a bracket whose brentq failed at 16.75', ms(c10, census_full(
        {16.75: scan_of(rejected=[dict(bracket=[1.45, 1.5], reason='brentq failed: synthetic')])})),
     'NO TARGET (marginal)'),
    ('lifted +1.0, 5 unexplored fits (census solved 10 at 16.75-17.75)', ms(c10, census_full(
        {lk: scan_of(set(NGRID[-10:])) for lk in (16.75, 17.0, 17.25, 17.5, 17.75)})), 'INCONCLUSIVE'),
    # round 2 (finding 9): the parabola vertex
    ('grid minimum outside the kill window, parabola vertex inside', ms(c_vin), 'NO TARGET (marginal)'),
    ('grid minimum and parabola vertex outside the kill window', ms(c_vout), 'NO TARGET (robust)'),
    # round 2 (finding 5): curves whose roots all fail consistency (labels; the stand-in records below)
    ('lifted +0.7, every root inconsistent through f (a)', ms(c_fa), 'NO TARGET (robust)'),
    # the real variant's two-point census: outside it the curve decides (a labelled member would be unexplored there)
    ('real variant, lifted +1.0, census at the anchor and 16.50', ms(c10real, census_two), 'NO TARGET (robust)'),
    ('the same two-point census on a labelled member', ms(c10, census_two), 'INCONCLUSIVE'),
    # round 3 (point a): a bracket rejected as not valid leaves a point unexplored
    ('lifted +1.0, a bracket rejected as not valid at 16.75', ms(c10, census_full(
        {16.75: scan_of(rejected=[dict(bracket=[1.45, 1.5], n=1.47, reason=NOT_VALID)])})), 'NO TARGET (marginal)'),
    # round 3 (point b): code-type exceptions in failed solves are code failures
    ('lifted +1.0, a TypeError in a failed solve at 17.00', ms(with_failed(c10, 17.0, FS_CODE)), 'INCONCLUSIVE'),
    ('lifted +1.0, a KeyError in an old-style failed-solve record at the anchor', ms(with_failed(c10, None, FS_OLD)),
     'INCONCLUSIVE'),
    ('lifted +1.0, a TypeError raised by the solve itself at 17.00', ms(with_failed(c10, 17.0, FS_RAISED)),
     'INCONCLUSIVE'),
    ('lifted +1.0, a ValueError (the engine\'s domain error) in a failed solve', ms(with_failed(c10, 17.0, FS_VAL)),
     'NO TARGET (robust)'),
    ('lifted +1.0, a code-type failed solve beyond the capped list', ms(with_failed(c10, 17.0, [],
                                                                            dict(code_failed_solves=1))),
     'INCONCLUSIVE'),
    ('lifted +1.0, an AttributeError in the census at 16.25', ms(c10, census_full(
        {16.25: dict(scan_of(), failed_solves=FS_ATTR)})), 'INCONCLUSIVE'),
    ('lifted +1.0, a code failure in C4 (passed by collect)', ms(c10, None, S.DPRIME, True, [
        dict(logk=16.5, where='C4 W5 (refit): a code-type exception in a failed solve (synthetic)')]), 'INCONCLUSIVE'),
    ('map curve (a target), a code failure at 17.00', ms(with_failed(cur, 17.0, FS_CODE)), 'INCONCLUSIVE'),
]
ok_cases = True
for lab, sm, exp in cases:
    ok_cases = ok_cases and sm['label'] == exp
    say('  label rule: %-66s -> %-22s (expected %s) ; miss %s ; unexplored %d'
        % (lab, sm['label'], exp, ('%+.4f' % sm['miss']) if sm['miss'] is not None else '-',
           sm['counts']['unexplored_for_cap']))
say('  label cases -> %s' % fmt_ok(ok_cases))
lab_of = {lab: sm for lab, sm, _ in cases}
miss10 = lab_of['lifted +1.0 (miss 0.514 > 0.381)']['miss']
miss07 = lab_of['lifted +0.7 (miss 0.214 <= 0.381)']['miss']
ok_miss = bool(abs(miss10 - (mt1650 + 1.0 - S.MT_EXP - S.BOUND_EXP)) < 1e-9 and
               abs(miss07 - (mt1650 + 0.7 - S.MT_EXP - S.BOUND_EXP)) < 1e-9)
say('  miss of the lifted curves %.6f and %.6f (closest root at 10^16.50) -> %s' % (miss10, miss07, fmt_ok(ok_miss)))
sB = lab_of['referee demo B, the other census points explored']
sv = lab_of['grid minimum outside the kill window, parabola vertex inside']
ok_why = bool(sB['neighbour_hits'] and sB['label_reason'].startswith('an unexplored point') and sv['vertex_in_kill']
              and sv['label_reason'].startswith('the parabola vertex')
              and abs(lab_of['referee demo A: lifted +0.8, no census']['miss'] - 0.3142) < 1e-3
              and abs(sB['miss'] - 0.5266) < 1e-3)
say('  demo B: neighbour hits %s, miss %+.4f (referee: +0.5266) ; vertex case: %s -> %s'
    % (sB['neighbour_hits'], sB['miss'], sv['label_reason'], fmt_ok(ok_why)))
# coverage records of one thin, one 57-point and one bracket census point
cv_thin, cv57 = S.coverage_of(thin), S.coverage_of(scan_of(set(NGRID[59:])))
cv_br = S.coverage_of(scan_of(set(NGRID) - set(NGRID[20:26]), mh=lambda n: 125.2 + (n - 1.5)))
cv_nv = S.coverage_of(scan_of(rejected=[dict(bracket=[1.45, 1.5], n=1.47, reason=NOT_VALID)]))
cf_checks = [(len(S.code_failures(FS_CODE)), 1), (len(S.code_failures(FS_OLD)), 1), (len(S.code_failures(FS_RAISED)), 1),
             (len(S.code_failures(FS_VAL)), 0), (len(S.code_failures([], dict(code_failed_solves=2))), 1),
             (len(S.code_failures(FS_CODE, dict(code_failed_solves=1))), 1), (len(S.code_failures(None)), 0)]
ok_cf = all(a == b for a, b in cf_checks)
say('  round 3: a not-valid rejection %s ; code_failures counts %s (expected %s) -> %s'
    % (cv_nv['unresolved_brackets'], [a for a, _ in cf_checks], [b for _, b in cf_checks],
       fmt_ok(ok_cf and cv_nv['unresolved_brackets'] == [dict(kind='bracket not valid', n=[1.45, 1.5])]
              and not cv_nv['explored'])))
ok_cov = bool(cv_nv['unresolved_brackets'] == [dict(kind='bracket not valid', n=[1.45, 1.5])] and not cv_nv['explored']
              and ok_cf and
              cv_thin['n_solved'] == 3 and cv_thin['unsolved_intervals'] == [[0.25, 5.85]] and not cv_thin['explored']
              and cv57['n_solved'] == 57 and not cv57['explored'] and S.coverage_of(scan_of(set(NGRID[58:])))['explored']
              and cv_br['n_solved'] == 110 and len(cv_br['unresolved_brackets']) == 1 and not cv_br['explored']
              and S.coverage_of(scan_of())['explored'])
say('  coverage: thin %s ; 57 solved %s ; bracket %s -> %s' % (cv_thin, {k: cv57[k] for k in ('n_solved', 'explored')},
                                                              cv_br['unresolved_brackets'], fmt_ok(ok_cov)))
# above range (F12 as revised in round 2, finding 12)
g_above = [(5.9, 2.0, 0.1, True, None), (5.95, 1.5, 0.1, True, None), (6.0, 1.0, 0.1, True, None)]
g_in = [(3.9, 2.0, 0.1, True, None), (4.0, 1.0, 0.1, True, None)]
F5 = (None, None, None, 'synthetic failure')
g_a1 = [(5.75, 1.2, 0.1, True, None), (5.8, 1.0, 0.1, True, None), (5.85, 0.5, 0.1, True, None), (5.9,) + F5,
        (5.95,) + F5, (6.0,) + F5]
g_a2 = g_a1[:4] + [(5.95, 0.2, 0.1, False, None), (6.0,) + F5]
g_a3 = g_a1[:2] + [(5.85,) + F5, (5.9,) + F5, (5.95,) + F5, (6.0,) + F5]
g_a4 = g_a1[:2] + [(5.85, -0.3, 0.1, True, None)] + g_a1[3:]


def nofit(g):
    return dict(logk=16.0, error='no genuine root', fit=dict(method='scan', n_grid_solved=sum(1 for x in g if x[4] is None),
                                                             grid=g, max_Mh_consistent_grid=127.2))


rec_above = nofit(g_above)
c_above = copy.deepcopy(c10)
c_above['points']['16.00'] = rec_above
s_above = S.member_summary(c_above, True)
rng = [(S.status_of(nofit(g)), exp) for g, exp in ((g_above, 'no fit (above range)'), (g_in, 'no fit'),
                                                     (g_a1, 'no fit (above range)'), (g_a2, 'no fit'), (g_a3, 'no fit'),
                                                     (g_a4, 'no fit'))]
ok_range = bool(all(a == b for a, b in rng) and 16.0 in s_above['above_range_points'] and
                s_above['label'] == 'NO TARGET (robust)')
say('  above-range statuses (top consistent n = 6.00 / 4.00 / 5.85 with failures above / a solved point above / 5.80 / '
    'M_h below): %s ; listed %s -> %s' % ([a for a, _ in rng], s_above['above_range_points'], fmt_ok(ok_range)))
# the stand-in qualification (round 2, finding 5)
fo = [(dict(failing=['a'], f_ktr=4.2, pert=None), True), (dict(failing=['b'], f_ktr=4.2, pert=PERT_OK), True),
      (dict(failing=['a', 'b'], f_ktr=4.2, pert=PERT_OK), True), (dict(failing=['b'], f_ktr=3.0, pert=PERT_OK), False),
      (dict(failing=['b'], f_ktr=4.2, pert=dict(PERT_OK, PS_max_yt=3.6)), False),
      (dict(failing=['b'], f_ktr=4.2, pert=None), False), (dict(failing=['a', 'c'], f_ktr=4.2), False),
      (dict(failing=[], f_ktr=1.0), False)]
ok_fo = all(S.f_only_of(q) == exp for q, exp in fo)
s_fa, s_fb, s_fc, s_far = ms(c_fa), ms(c_fb), ms(c_fc), ms(c_far)
s07 = lab_of['lifted +0.7 (miss 0.214 <= 0.381)']
lim = [(S.stand_in_limited(dict(central=s_fa, m1e15=s_fa, m3e15=s_fb)), True),
       (S.stand_in_limited(dict(central=s_fa, m1e15=s07, m3e15=s_fa)), False),
       (S.stand_in_limited(dict(central=s_fc, m1e15=s_fc, m3e15=s_fc)), False),
       (S.stand_in_limited(dict(central=s_far, m1e15=s_far, m3e15=s_far)), False),
       (S.stand_in_limited(dict(central=s_fa, m1e15=s_far, m3e15=s_far)), True)]
ok_si = bool(ok_fo and all(r['limited'] == exp for r, exp in lim) and s_fa['stand_in']['roots_in_kill'] and
             lim[4][0]['members_all_f_only'] == ['central'] and lim[4][0]['members_no_root'] == ['m1e15', 'm3e15'] and
             lim[1][0]['members_not_f_only'] == ['m1e15'] and
             all(q['failing'] == ['a'] and abs(q['f_ktr'] - 4.2) < 1e-12 for q in s_fa['stand_in']['roots_in_kill']))
say('  f only: %s ; stand-in-limited (f via (a) x2 + (b); one member with consistent roots in the kill window; all via '
    '(c); no root in the kill window; (a) + two members without such roots): %s ; roots in the kill window of the (a) '
    'curve %d -> %s' % ([S.f_only_of(q) for q, _ in fo], [(r['limited'], r['n_roots']) for r, _ in lim],
                         len(s_fa['stand_in']['roots_in_kill']), fmt_ok(ok_si)))
# K13's pass logic (round 2, finding 1)


def rec13(mh, mt, cons=True, splits=1):
    return dict(Mh=mh, Mt=mt, consistent=cons, wrapper=dict(splits=splits))


ERR = dict(error='no Q solution (synthetic)')
R0 = rec13(125.0, 173.0)
k13c = [('both pairs agree', [dict(name='p1', ref=R0, lim=rec13(125.0 + 1e-7, 173.0)),
                              dict(name='p2', ref=R0, lim=rec13(125.0, 173.0 - 1e-7))], 'PASS'),
        ('a pair differs by 1e-4 GeV', [dict(name='p1', ref=R0, lim=rec13(125.0 + 1e-4, 173.0)),
                                        dict(name='p2', ref=R0, lim=R0)], 'FAIL'),
        ('a limit without a split', [dict(name='p1', ref=R0, lim=rec13(125.0, 173.0, splits=0))], 'FAIL'),
        ('the consistency differs', [dict(name='p1', ref=R0, lim=rec13(125.0, 173.0, cons=False))], 'FAIL'),
        ('one reference did not converge', [dict(name='p1', ref=ERR, lim=R0), dict(name='p2', ref=R0, lim=R0)],
         "PASS (not evaluable: ['p1'])"),
        ('no pair converged on both sides', [dict(name='p1', ref=ERR, lim=ERR), dict(name='p2', ref=R0, lim=ERR)],
         'NOT EVALUABLE (solver)'),
        ('one not evaluable, one disagrees', [dict(name='p1', ref=ERR, lim=R0),
                                              dict(name='p2', ref=R0, lim=rec13(125.0, 173.1))], 'FAIL'),
        ('a non-converged limit with an IndexError', [dict(name='p1', ref=R0, lim=dict(ERR, failed_solves=[
            dict(n=1.5, error='no Q solution (synthetic)', error_type='RuntimeError',
                 last_integration_error='IndexError: synthetic', code_error='IndexError: synthetic')]))], 'FAIL'),
        ('a converged pair with a NameError entry', [dict(name='p1', ref=dict(R0, failed_solves=[
            dict(n=1.5, error='synthetic', error_type='NameError', code_error='NameError: synthetic')]),
            lim=rec13(125.0, 173.0))], 'FAIL'),
        ('a non-converged solve with a ValueError only', [dict(name='p1', ref=dict(ERR, failed_solves=FS_VAL), lim=R0),
                                                          dict(name='p2', ref=R0, lim=R0)], "PASS (not evaluable: ['p1'])"),
        ('code-type failed solves beyond the capped list', [dict(name='p1', ref=R0, lim=dict(
            rec13(125.0, 173.0), wrapper=dict(splits=1, code_failed_solves=2)))], 'FAIL')]
ok_k13l = True
for lab, prs, exp in k13c:
    a13 = S.k13_assess(prs)
    ok_k13l = ok_k13l and a13['status'] == exp and a13['ok'] == (exp != 'FAIL')
    say('  K13 logic: %-36s -> %-32s ok %s (expected %s)' % (lab, a13['status'], a13['ok'], exp))
say('  K13 pass logic -> %s' % fmt_ok(ok_k13l))
TT, TE, TC = 'TARGET', 'TARGET (edge-limited)', 'TARGET (census)'
NR, NM, IN = 'NO TARGET (robust)', 'NO TARGET (marginal)', 'INCONCLUSIVE'
truth = [((TT, NR, NR), True, 'SURVIVES'), ((TC, IN, IN), True, 'SURVIVES'), ((IN, TT, TT), True, 'INCONCLUSIVE'),
         ((NR, NR, NR), True, 'CLOSED'), ((NR, NM, NR), True, 'CLOSED (MARGINAL)'),
         ((NM, NM, NM), True, 'CLOSED (MARGINAL)'), ((NR, TE, NR), True, 'SURVIVES-HEAVY-SIGMA-ONLY'),
         ((NM, NR, TC), True, 'SURVIVES-HEAVY-SIGMA-ONLY'), ((NR, IN, TT), True, 'SURVIVES-HEAVY-SIGMA-ONLY'),
         ((NR, IN, NR), True, 'INCONCLUSIVE'), ((NM, NR, IN), True, 'INCONCLUSIVE'), ((TT, TT, TT), False, 'INCONCLUSIVE')]
ok_tt = True
for labs, cok, exp in truth:
    v, why = S.verdict_of(dict(zip(S.LABELLED, labs)), cok)
    ok_tt = ok_tt and v == exp
    say('  verdict(%s = %s, controls %s) = %s (%s) ; expected %s' % (S.LABELLED, labs, cok, v, why, exp))
say('  verdict truth table -> %s' % fmt_ok(ok_tt))
ok9 = bool(ok_st and ok_cnt and ok_w and ok_tn and ok_lab and ok_min and ok_cases and ok_miss and ok_why and ok_cov and
           ok_range and ok_si and ok_k13l and ok_tt)
say('  K9 %s (%.1f s)' % (fmt_ok(ok9), time.time() - t9))
out['K9'] = dict(ok=ok9, statuses=st_got, counts=cn, W_exp=summ['W_exp'], W_kill=summ['W_kill'], T_n=summ['T_n'],
                 label=summ['label'], label_map_rule=summ['label_map_rule'], Mt_min=pm, truth_table_ok=ok_tt,
                 label_cases=[(lab, sm['label'], exp) for lab, sm, exp in cases], miss_ok=ok_miss, reasons_ok=ok_why,
                 coverage_ok=ok_cov, range_ok=ok_range, stand_in_ok=ok_si, k13_logic_ok=ok_k13l,
                 k13_logic_cases=[(lab, exp) for lab, _, exp in k13c])


# ================================================================================================================
# K10: the copied fit rule reproduces pbm_common with the map's range and item 2 off (no Sigma)
# ================================================================================================================
hdr('K10: the copied fit rule (n_hi = 4.0, item 2 off) against pbm_common.fit_nstar, content LRT, no Sigma')
t10 = time.time()
IGN = ('seconds', 'wall_s', 'y_t_mR', 'Ms_over_mR', 'pert')  # timing, and the record fields the copies add


def diff(a, b, path=''):
    """Exact recursive comparison (floats bit for bit; NaN equals NaN), ignoring IGN; list of differences."""
    out_ = []
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b), key=str):
            if k in IGN:
                continue
            if k not in a or k not in b:
                out_.append('%s/%s missing on one side' % (path, k))
                continue
            out_ += diff(a[k], b[k], '%s/%s' % (path, k))
    elif isinstance(a, (list, tuple, np.ndarray)) and isinstance(b, (list, tuple, np.ndarray)):
        if len(a) != len(b):
            out_.append('%s: length %d vs %d' % (path, len(a), len(b)))
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                out_ += diff(x, y, '%s[%d]' % (path, i))
    elif isinstance(a, float) and isinstance(b, float) and a != a and b != b:
        pass
    elif a != b:
        out_.append('%s: %r vs %r' % (path, a, b))
    return out_


ra_p, sa_p = P.fit_nstar('LRT', P.MPLR, g0, g0, 1.50)
ra_c, sa_c = S.fit_nstar('LRT', P.MPLR, g0, g0, 1.50, n_hi=S.N_HI_MAP, prefer_consistent=False)
da = diff(ra_p, ra_c) + diff(sa_p, sa_c)
say('  anchor (Mbar_Pl, n0 = 1.50): pbm n* %.10f M_t %.8f ; copy n* %.10f M_t %.8f ; differences %d %s ; added fields '
    'y_t(m_R) %s, M_s/m_R %s' % (ra_p['n'], ra_p['Mt'], ra_c['n'], ra_c['Mt'], len(da), da[:3], ra_c.get('y_t_mR'),
                                 ra_c.get('Ms_over_mR')))
p1625 = cur['points']['16.25']
m1600 = cur['points']['16.00']
r16_p, s16_p = P.fit_nstar('LRT', 10.0 ** 16.0, p1625['snap'], g0, p1625['n'])
r16_c, s16_c = S.fit_nstar('LRT', 10.0 ** 16.0, p1625['snap'], g0, p1625['n'], n_hi=S.N_HI_MAP, prefer_consistent=False)
d16 = diff(r16_p, r16_c) + diff(s16_p, s16_c)
mx_p = (r16_p.get('fit') or {}).get('max_Mh_consistent_grid')
mx_map = m1600['fit']['max_Mh_consistent_grid']
same_map = bool('error' in r16_p and mx_p is not None and abs(mx_p - mx_map) < 1e-6
                and r16_p['fit']['n_grid_solved'] == m1600['fit']['n_grid_solved'])
say('  scan point 10^16.00 (start: the map\'s 16.25 solution, n0 = %.6f): pbm %s (max consistent M_h %.6f, %d scan '
    'points solved; the map\'s record %.6f, %d) ; copy %s ; differences %d %s'
    % (p1625['n'], 'no fit' if 'error' in r16_p else 'fit', mx_p if mx_p is not None else float('nan'),
       (r16_p.get('fit') or {}).get('n_grid_solved', -1), mx_map, m1600['fit']['n_grid_solved'],
       'no fit' if 'error' in r16_c else 'fit', len(d16), d16[:3]))
ok10 = bool(not da and not d16 and same_map and ra_c.get('y_t_mR') is not None)
say('  K10 %s (%.0f s)' % (fmt_ok(ok10), time.time() - t10))
out['K10'] = dict(ok=ok10, anchor=dict(pbm=ra_p, copy=ra_c, differences=da), scan_point_16_00=dict(
    pbm=r16_p, copy=r16_c, differences=d16, reproduces_map_record=same_map))

# ================================================================================================================
# K11: item 2 (option (a)) exercised without Sigma (production fit rule: n range [0.25, 6.0], item 2 on)
# ================================================================================================================
hdr('K11: item 2 without Sigma: the production fit at 10^15.25 from the map\'s inconsistent root (member %s)' % mem['key'])
t11 = time.time()
p1525 = cur['points']['15.25']
r11, s11 = S.fit_point(mem, 10.0 ** 15.25, p1525['snap'], g0, p1525['n'])
say('  ' + P.fmt(r11))
it2 = r11.get('item2')
if it2 is None:
    ok11 = False
    say('  item 2 did not trigger -> FAIL')
else:
    ok11 = bool(it2['kept'] == 'rule root (inconsistent)' and abs(it2['rule_root']['n'] - p1525['n']) < 1e-4 and
                r11['n'] == it2['rule_root']['n'] and not r11['consistent'] and 'roots' in it2['scan'] and
                s11 is not None and abs(s11['Mt'] - r11['Mt']) < 1e-9)
    say('  rule root n = %.7f (the map\'s %.7f), validated and inconsistent ; kept: %s ; curve n* %.6f consistent %s ; '
        'recorded scan roots over [0.25, %.1f]: %s ; the continuation state is the rule root\'s %s -> %s'
        % (it2['rule_root']['n'], p1525['n'], it2['kept'], r11['n'], r11['consistent'], S.N_HI,
           [(round(q['n'], 5), round(q['Mt'], 3), q['consistent']) for q in it2['scan'].get('roots', [])],
           bool(s11 is not None and abs(s11['Mt'] - r11['Mt']) < 1e-9), fmt_ok(ok11)))
say('  K11 %s (%.0f s)' % (fmt_ok(ok11), time.time() - t11))
out['K11'] = dict(ok=ok11, rec=r11)

# ================================================================================================================
# K11b: item 2 at a forced inconsistent anchor (no Sigma; the rule's record is marked inconsistent for this control)
# ================================================================================================================
hdr('K11b: item 2 at the LRT anchor with the rule\'s root forced inconsistent (no Sigma; scan range [0.25, 2.0])')
t11b = time.time()
_orig_rule = S._fit_nstar_rule
_captured = []


def _forced_rule(*a, **kw):
    rec, sn = _orig_rule(*a, **kw)
    if 'error' not in rec:
        rec = dict(rec)
        rec['consistent'] = False
        rec['consistency'] = dict(rec['consistency'], consistent=False, forced_inconsistent_by_K11b=True)
    _captured.append(sn)
    return rec, sn


S._fit_nstar_rule = _forced_rule                     # this control only; restored below
try:
    with S.member_ctx(mem), S.q_guard():
        r11b, s11b = S.fit_nstar('LRT', P.MPLR, g0, g0, 1.50, n_hi=2.0)
finally:
    S._fit_nstar_rule = _orig_rule
it2b = r11b.get('item2') or {}
roots_b = (it2b.get('scan') or {}).get('roots', [])
cons_b = sorted(q['n'] for q in roots_b if q['consistent'])
ok11b = bool(it2b.get('kept') == 'rule root (inconsistent)' and abs(r11b['n'] - P.TM['n']) < 1e-6 and
             len(cons_b) == 2 and abs(cons_b[0] - 0.7028) < 1e-3 and abs(cons_b[1] - P.TM['n']) < 1e-4 and
             _captured and s11b == _captured[-1] and S._fit_nstar_rule is _orig_rule)
say('  kept: %s ; curve n* %.7f (Test M %.7f) ; recorded consistent scan roots %s (expected 0.7028 and 1.5583) ; the '
    'continuation state is the rule root\'s %s ; rule restored %s -> %s'
    % (it2b.get('kept'), r11b.get('n', float('nan')), P.TM['n'], [round(v, 5) for v in cons_b],
       bool(_captured and s11b == _captured[-1]), S._fit_nstar_rule is _orig_rule, fmt_ok(ok11b)))
say('  K11b %s (%.0f s)' % (fmt_ok(ok11b), time.time() - t11b))
out['K11b'] = dict(ok=ok11b, rec=r11b)

# ================================================================================================================
# K12: a non-null split (the real bidoublet X, no Sigma) through full Q solves
# ================================================================================================================
hdr('K12: a non-null split (X = %s, no Sigma) through full Q solves at (Mbar_Pl, n = 1.50): the two limits' % (S.SIGMA_X,))
t12 = time.time()
TOL12 = 1e-5
rX, sX = S.solve_point(dict(key='K12-plain', content='LRT+X', thr=None, sigma=None), P.MPLR, 1.50, s2, g0)
r12r, _ = S.solve_point(dict(key='K12-rel', content='LRT', thr=('rel', 1 + 1e-6), sigma=S.SIGMA_X), P.MPLR, 1.50,
                        sX or s2, g0)
r12a, _ = S.solve_point(dict(key='K12-abs', content='LRT', thr=('abs', P.MPLR * (1 - 1e-6)), sigma=S.SIGMA_X), P.MPLR,
                        1.50, s2, g0)
k12 = dict(plain_X=rX, rel=r12r, abs=r12a, lrt_reference=ref)
if any('error' in q for q in (rX, r12r, r12a)):
    ok12 = False
    say('  a solve failed: %s -> FAIL' % [q.get('error') for q in (rX, r12r, r12a)])
else:
    d_r = max(abs(r12r['Mh'] - rX['Mh']), abs(r12r['Mt'] - rX['Mt']))
    d_a = max(abs(r12a['Mh'] - ref['Mh']), abs(r12a['Mt'] - ref['Mt']))
    ok12 = bool(d_r < TOL12 and d_a < TOL12 and r12r['wrapper']['splits'] > 0 and r12a['wrapper']['splits'] > 0 and
                r12r['consistent'] == rX['consistent'] and r12a['consistent'] == ref['consistent'])
    say('  X\'s own effect (plain swap LRT+X against LRT): dM_h %+.4f dM_t %+.4f GeV' % (rX['Mh'] - ref['Mh'],
                                                                                    rX['Mt'] - ref['Mt']))
    say('  (rel, 1 + 1e-6) against the plain swap LRT+X: max |dM| %.2e GeV (tol %.0e), splits %d ; (abs, Mbar_Pl (1 - 1e-6)) '
        'against LRT: max |dM| %.2e GeV, splits %d -> %s' % (d_r, TOL12, r12r['wrapper']['splits'], d_a,
                                                            r12a['wrapper']['splits'], fmt_ok(ok12)))
    k12.update(max_dM_rel=d_r, max_dM_abs=d_a)
say('  K12 %s (%.0f s)' % (fmt_ok(ok12), time.time() - t12))
out['K12'] = dict(k12, ok=ok12, tol=TOL12)

# ================================================================================================================
# K13: the two limits with Sigma at Mbar_Pl and 10^16.50 (after the freeze); a dry run: the same path, null multiplet
# ================================================================================================================
hdr('K13: the threshold members\' two limits at Mbar_Pl and 10^16.50 (n = 1.50) -- %s'
    % ('DRY RUN: the null multiplet in place of Sigma (the code path only)' if S.DRY else 'WITH SIGMA (after the freeze)'))
t13 = time.time()
sig13 = None if S.DRY else S.SIGMA_C
m13p = dict(key='K13-plain', content='LRT' if S.DRY else 'LRT+S', thr=None, sigma=sig13)
g13, g13_note = S.start_guess(m13p)                  # round 2, finding 1 (a): with the declared LRT fallback
say('  plain start: %s' % g13_note)
map1650 = S.map_solution_at(10.0 ** 16.5)
k13 = dict(multiplet=sig13, start_guess_note=g13_note, points={})
pairs13 = []
for lab, k in (('Mbar_Pl', P.MPLR), ('10^16.50', 10.0 ** 16.5)):     # (c): two points
    lrt_start = s2 if lab == 'Mbar_Pl' else (map1650['snap'] if map1650 else g0)
    r_p, s_p = S.solve_point(m13p, k, 1.50, g13, lrt_start)
    r_r, _ = S.solve_point(dict(key='K13-rel', content='LRT', thr=('rel', 1 + 1e-6), sigma=sig13), k, 1.50, s_p or g13,
                           g13)
    if lab == 'Mbar_Pl':
        r_l = ref                                    # K8's reference: K-pass (content LRT) at (Mbar_Pl, 1.50) from K2
    else:
        r_l, _ = S.solve_point(mem, k, 1.50, lrt_start, g0)
    r_a, _ = S.solve_point(dict(key='K13-abs', content='LRT', thr=('abs', k * (1 - 1e-6)), sigma=sig13), k, 1.50,
                           lrt_start, g0)
    pairs13 += [dict(name='%s (rel, 1 + 1e-6) vs the plain swap %s' % (lab, m13p['content']), ref=r_p, lim=r_r),
                dict(name='%s (abs, k (1 - 1e-6)) vs LRT' % lab, ref=r_l, lim=r_a)]
    k13['points'][lab] = dict(plain=r_p, rel=r_r, lrt_reference=r_l, abs=r_a)
    for nm, q in (('plain %s' % m13p['content'], r_p), ('rel limit', r_r), ('LRT reference', r_l), ('abs limit', r_a)):
        say('  %-8s %-16s %s' % (lab, nm, ('M_h = %.7f  M_t = %.7f  consistent %s  splits %s  damped %s'
                                            % (q['Mh'], q['Mt'], q['consistent'], (q.get('wrapper') or {}).get('splits'),
                                               (q.get('wrapper') or {}).get('damped_runs')))
                                           if 'error' not in q else 'NOT CONVERGED: %s' % q['error'][:160]))
a13 = S.k13_assess(pairs13, TOL12)                   # (b): fails only on an evaluable pair that disagrees
ok13 = a13['ok']
for q in a13['pairs']:
    say('  %-52s %s' % (q['name'], q['result'] + ('' if 'max_dM' not in q else
                                                  ' (max |dM| %.2e GeV, split %s, same consistency %s)'
                                                  % (q['max_dM'], q['split'], q['same_consistency'])) +
                        (' %s' % q['code_errors'] if q.get('code_errors') else '')))
say('  K13 %s -- status %s (%.0f s)%s' % (fmt_ok(ok13), a13['status'], time.time() - t13,
                                          ' [dry run: the code path with the null multiplet]' if S.DRY else ''))
out['K13'] = dict(k13, ok=ok13, status=a13['status'], pairs=a13['pairs'], tol=TOL12, dry_null_multiplet=S.DRY)

# ================================================================================================================
# K14: the damped solve R7 (round 2, finding 3) and the Sigma-multiplicity homotopy path (no Sigma)
# ================================================================================================================
hdr('K14: R7 with the first solve_Q attempt forced to fail at the LRT anchor (n = 1.50); the homotopy path with X')
t14 = time.time()
TOL14 = 1e-6
_real_sq = S.ORIG['solveQ']
_n14 = dict(calls=0)


def _fail_first(cfg, guess, tol_Mt=1e-6, itmax=30, point_fn=None):
    """This control only: the first call of Test M's solve_Q fails; later calls are the real one."""
    _n14['calls'] += 1
    if _n14['calls'] == 1:
        return dict(ok=False, message='forced first-attempt failure (K14)', Mt_iterations=0)
    return _real_sq(cfg, guess, tol_Mt=tol_Mt, itmax=itmax, point_fn=point_fn)


S.ORIG['solveQ'] = _fail_first
try:
    r14, s14 = S.solve_point(mem, P.MPLR, 1.50, s2, g0)
finally:
    S.ORIG['solveQ'] = _real_sq
restored14 = bool(S.ORIG['solveQ'] is S._ORIG_SOLVE_Q and C.solve_Q is S.solve_Q_R7)
w14 = r14.get('wrapper') or {}
k14 = dict(forced=dict(rec=r14, calls=_n14['calls'], restored=restored14, reference=ref))
if 'error' in r14:
    ok14a = False
    say('  the damped branch did not converge: %s -> FAIL' % r14['error'])
else:
    d14 = max(abs(r14['Mh'] - ref['Mh']), abs(r14['Mt'] - ref['Mt']))
    ok14a = bool(d14 <= TOL14 and w14.get('damped_runs', 0) >= 1 and w14.get('damped_ok', 0) >= 1 and
                 _n14['calls'] == 1 and restored14 and r14['consistent'] == ref['consistent'])
    k14['forced'].update(max_dM=d14)
    say('  forced failure, damped branch: M_h = %.9f  M_t = %.9f ; undamped (K8\'s reference) M_h = %.9f  M_t = %.9f ; '
        'max |dM| %.2e GeV (tol %.0e) ; damped runs %s, converged %s, iterations %s ; wall %s s (undamped %s s) ; '
        'solve_Q restored %s -> %s' % (r14['Mh'], r14['Mt'], ref['Mh'], ref['Mt'], d14, TOL14, w14.get('damped_runs'),
                                       w14.get('damped_ok'), [q.get('iterations') for q in r14.get('damped_solves', [])],
                                       r14.get('wall_s'), ref.get('wall_s'), restored14, fmt_ok(ok14a)))
mXp = dict(key='K14-X-plain', content='LRT+X', thr=None, sigma=S.SIGMA_X)
mXt = dict(key='K14-X-1e15', content='LRT', thr=('abs', 1.0e15), sigma=S.SIGMA_X)
hXp = S.sigma_homotopy_start(mXp, P.MPLR, 1.50)
hXt = S.sigma_homotopy_start(mXt, P.MPLR, 1.50)
rXt, _ = S.solve_point(mXt, P.MPLR, 1.50, s2, g0)
okh = []
k14['homotopy'] = {}
for lab, h, rr in (('X throughout (plain swap LRT+X; K12\'s direct solve)', hXp, rX),
                   ('X above 1e15 GeV (threshold wrapper; direct solve from K2)', hXt, rXt)):
    if h['state'] is None or 'error' in rr:
        okh.append(False)
        say('  homotopy, %s: multiplicity reached %s ; direct %s -> FAIL' % (lab, h.get('mu_reached'),
                                                                           rr.get('error', 'solved')))
        k14['homotopy'][lab] = dict(homotopy=h, direct=rr, ok=False)
        continue
    d = max(abs(h['Mh'] - rr['Mh']), abs(h['Mt'] - rr['Mt']))
    ok = bool(h['mu_reached'] == 1.0 and d <= TOL12)
    okh.append(ok)
    k14['homotopy'][lab] = dict(homotopy=h, direct=rr, max_dM=d, ok=ok)
    say('  homotopy, %s: path %s ; at multiplicity 1 M_h = %.7f M_t = %.7f ; direct M_h = %.7f M_t = %.7f ; max |dM| '
        '%.2e GeV (tol %.0e) -> %s' % (lab, [(q['mu'], round(q.get('Mt', float('nan')), 4)) for q in h['path']], h['Mh'],
                                       h['Mt'], rr['Mh'], rr['Mt'], d, TOL12, fmt_ok(ok)))
ok14 = bool(ok14a and all(okh))
say('  K14 %s (%.0f s)' % (fmt_ok(ok14), time.time() - t14))
out['K14'] = dict(k14, ok=ok14, tol_damped=TOL14, tol_homotopy=TOL12)

# ================================================================================================================
KS = S.CONTROL_KEYS
all_ok = bool(all(out[k]['ok'] for k in KS))
hdr('CONTROLS: ' + ', '.join('%s %s' % (k, fmt_ok(out[k]['ok'])) for k in KS) + ' -> all %s' % fmt_ok(all_ok))
S.save(ctx, 'controls', dict(controls=out, all_ok=all_ok, seconds=round(time.time() - T0, 1)))
say('done in %.0f s' % (time.time() - T0))
