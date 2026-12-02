"""Test MP-SC: Test MP made self-consistent in the thresholds. Protocol ../PROTOCOL_MPSC.txt (frozen
2026-11-21T00:27:28Z, witness FREEZE_WITNESS_MPSC.txt). Imports GL-W's library read-only, as Test MP did.

EXPECTED OUTCOME (written before this script's first run; the protocol's hand predictions Z1-Z6):
  - the fixed points Lambda* = mu'(Lambda*) converge within 6 steps at all 24 points;
  - the thresholds move the meeting point by at most ~28 % (|ln Lambda*/mu_meet(MP)| <= 0.25), more likely up;
  - rho' at the fixed points 0.70-0.95, outside u (0.01-0.03) at every point: no SC-CONSISTENT point;
  - D5 first (up to doublets) at all 24 rematched points;
  - overall MP-SC-UNDECIDED (some point within ln 1.25), less likely FAILS, least likely HOLDS;
  - alpha_s^SC in [0.120, 0.126] for the three F:0.5 cases.

Usage (from this folder):
  py -3.11 mpsc_run.py controls          > mpsc_controls_run1_output.txt
  py -3.11 mpsc_run.py points <k> <n>    > mpsc_points_w<k>_run1_output.txt    (combos i with i % n == k)
  py -3.11 mpsc_run.py alphas <k> <n>    > mpsc_alphas_w<k>_run1_output.txt    (R3 x F:0.5, cases i with i % n == k)
Records are appended to mpsc_points_w<k>.jsonl / mpsc_alphas_w<k>.jsonl (resume: keys already written are skipped).
"""
import sys, math, json, time, pathlib, hashlib, glob
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
GLW_DIR = NOTES / 'gl_mechanisms_2026-11-06' / 'glw'
MP_DIR = NOTES / 'meeting_point_run_2026-11-16' / 'working'
sys.path.insert(0, str(GLW_DIR))
import numpy as np
from scipy.optimize import brentq
import glw_lib as L

LN125 = math.log(1.25)
LTOP0 = 3e16
LN_N = 1e4
R3 = [(0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')]
FITS = ['F:0.5', 'F:0.7', 'F:0.8', "F':0.5"]
COMBOS = [(c, f) for c in R3 for f in FITS]

# ------------------------------------------------------------------------------------------- C1: freeze
proto = (HERE.parent / 'PROTOCOL_MPSC.txt').read_bytes()
MARK = b'----- marker: everything above this line is frozen -----'
PH = hashlib.sha256(proto[:proto.index(MARK)]).hexdigest()
assert PH in (HERE / 'FREEZE_WITNESS_MPSC.txt').read_text(encoding='utf-8'), 'C1: protocol prefix changed'
print('MP-SC protocol prefix sha256', PH, flush=True)
print('GL-W frozen prefix', L.assert_frozen(L.FROZEN), flush=True)
print('C1 PASS', flush=True)


def ckey(case):
    return (round(float(case[0]), 10), str(case[1]))


# ------------------------------------------------------------------------------------------- record inputs
MP = {}
for l in open(MP_DIR / 'mp_points.jsonl', encoding='utf-8'):
    q = json.loads(l)
    MP[(ckey(q['case']), q['fit'], q['which'])] = q['Lb']
LSC = {}
for fn in sorted(glob.glob(str(GLW_DIR / 'glw_thr_out' / 'worker*.json'))):
    d = json.load(open(fn, encoding='utf-8'))
    for crec in d.get('combos', []):
        sc = crec.get('sc') or {}
        if sc.get('Lb'):
            LSC[(ckey(crec['case']), crec['fit'])] = sc['Lb']
print(f'MP starts read: {len(MP)}; GL-W Lambda_b^sc read: {len(LSC)}', flush=True)

T0 = time.time()
W = L.GLW('sigma')
G2 = L.Gauge2L(W)
TS = L.Thresholds(W)
SM_CENTRAL = TS.sm
ALPHAS0 = L.GT.E.INPUTS['alphas']
print(f'engine built in {time.time() - T0:.0f} s; central alpha_s {ALPHAS0}', flush=True)


# ------------------------------------------------------------------------------------------- pieces
def meet(sol, mlow, mtop):
    """the scale in (mlow, mtop) where g_4 = g_L; the state vector starts (g_4, g_L, g_R, ...). Same rule as MP's."""
    if getattr(sol, 'sol', None) is not None:
        f = lambda t: sol.sol(t)[0] - sol.sol(t)[1]
    else:
        tt = np.asarray(sol.t); dd = np.asarray(sol.y[0]) - np.asarray(sol.y[1])
        f = lambda t: float(np.interp(t, tt, dd))
    ts = np.linspace(math.log(mlow), math.log(mtop), 400)
    v = [f(t) for t in ts]
    for a, b, va, vb in zip(ts[:-1], ts[1:], v[:-1], v[1:]):
        if va * vb < 0:
            return math.exp(brentq(f, a, b, xtol=1e-12))
    return None


def rematched_run(fm, pat, flab, rec, Lam, which):
    """the rematched up-run exactly as Thresholds.evaluate builds it (1L), or its two-loop-gauge twin (2L)."""
    mu_m = rec['mR_own']                       # ln_kappa = 0: mu_m = M_WR(own)
    fit_m = L.fit_by_label(flab, yt=rec['yt_match'])
    g0 = {'4': rec['g4_match'], 'L': rec['gL_match'], 'R': rec['gL_match']}
    Ltop = max(Lam * 1.5, 5e16)
    if which == '1L':
        s, _ = W.up(fm, pat, fit_m, Ltop, g0=g0, mR=mu_m)
    else:
        s = L.run_up_2L(W, G2, fm, pat, fit_m, Ltop, g0=g0, mR=mu_m)
    return s, mu_m, Ltop


def mu_prime(fm, pat, flab, su, Lam, which):
    rec, _ = TS.evaluate(fm, pat, flab, Lam, su, lN=LN_N, full=False)
    s, mu_m, Ltop = rematched_run(fm, pat, flab, rec, Lam, which)
    return meet(s, mu_m, Ltop), rec


def fixed_point(fm, pat, flab, su, which, L0):
    hist = []
    Lam = L0
    for j in range(12):
        m, rec = mu_prime(fm, pat, flab, su, Lam, which)
        hist.append([Lam, m, rec['mR_own']])
        if m is None:
            break
        if abs(math.log(m / Lam)) < 1e-5:
            return m, hist, 'iteration'
        Lam = m

    def g(x):
        m_, _ = mu_prime(fm, pat, flab, su, math.exp(x), which)
        if m_ is None:
            raise ValueError('no meeting point')
        return math.log(m_) - x
    try:
        x = brentq(g, math.log(0.5 * L0), math.log(3.0 * L0), xtol=1e-6)
        return math.exp(x), hist, 'brentq'
    except ValueError as e:
        hist.append(['brentq failed', repr(e)])
        return None, hist, 'none'


def classify(rec):
    if rec.get('Lstar') is None:
        return 'SC-NO-FIXED-POINT'
    if not rec['K_ok']:
        return 'SC-CHECK-FAIL'
    a = abs(math.log(rec['rho_re']))
    if a <= rec['u']:
        return 'SC-CONSISTENT'
    if a <= LN125:
        return 'SC-WITHIN-HO'
    return 'SC-OUTSIDE'


def final_eval(fm, pat, flab, su, Lstar):
    rec, gwp = TS.evaluate(fm, pat, flab, Lstar, su, lN=LN_N, full=True, need_u=True)
    gw2 = rec.pop('_gw2')
    out = {k: rec[k] for k in ('crossing', 'MWR', 'B', 'mR_own', 'mR_own_ratio', 'rho', 'g4_match', 'gL_match',
                               'yt_match', 'u_spec', 'u_match', 'u', 'admissible_re', 'MWR_re', 'crossing_re',
                               'rho_re', 'B_re', 'mustar_re', 'mu_m', 'mR_own_2', 'iter_change', 'light') if k in rec}
    out['fit_re'] = rec.get('fit_re')
    smin, smin_nd = W.sph_mins(gw2['c'])
    ff = L.flat_first(W, gw2['c'])
    out.update(sph_min=smin, sph_min_nondoublet=smin_nd,
               ff_flat_first=bool(ff['flat_first']), ff_D5_up_to_doublets=bool(ff.get('D5_up_to_doublets', False)),
               ff_isD5_strict=bool(ff.get('isD5_strict', False)), ff_minV=ff['minV'], ff_second=ff.get('second'))
    out['K'] = dict(B_pos=bool(rec['B_re'] is not None and rec['B_re'] > 0), hess_ok=bool(smin >= -1e-9),
                    D5_first=out['ff_D5_up_to_doublets'])
    out['K_ok'] = bool(all(out['K'].values()))
    return out


# ------------------------------------------------------------------------------------------- modes
mode = sys.argv[1]

if mode == 'controls':
    (fm, pat), flab = (0.5681, 'D'), 'F:0.5'
    fit = L.fit_by_label(flab)
    su, info = W.up(fm, pat, fit, LTOP0)
    # C2
    m1 = meet(su, L.MR, LTOP0)
    s2 = L.run_up_2L(W, G2, fm, pat, fit, LTOP0)
    m2 = meet(s2, L.MR, LTOP0)
    r1 = MP[(ckey((fm, pat)), flab, 'meet_1L')]; r2 = MP[(ckey((fm, pat)), flab, 'meet_2L')]
    d1, d2 = abs(m1 / r1 - 1), abs(m2 / r2 - 1)
    print(f'C2: mu_meet 1L {m1:.10e} vs MP {r1:.10e} (rel {d1:.2e}); 2L {m2:.10e} vs MP {r2:.10e} (rel {d2:.2e})', flush=True)
    assert d1 < 1e-9 and d2 < 1e-9, 'C2 FAIL'
    print('C2 PASS', flush=True)
    # C3
    rec, gwp = TS.evaluate(fm, pat, flab, r1, su, lN=LN_N, full=True, need_u=False)
    gw2 = rec.pop('_gw2')
    s, mu_m, Ltop = rematched_run(fm, pat, flab, rec, r1, '1L')
    gw = W.point(s, r1, LN_N, mmatch=mu_m)
    d3 = abs(gw['MWR'] / rec['MWR_re'] - 1)
    print(f"C3: rebuilt M_WR' {gw['MWR']:.10e} vs evaluate's {rec['MWR_re']:.10e} (rel {d3:.2e}); mu_m {mu_m:.6e} "
          f"(= {rec['mu_m']:.6e})", flush=True)
    assert d3 < 1e-9 and abs(mu_m / rec['mu_m'] - 1) < 1e-12, 'C3 FAIL'
    print('C3 PASS', flush=True)
    # C4
    Lsc = LSC[(ckey((fm, pat)), flab)]
    rec4, _ = TS.evaluate(fm, pat, flab, Lsc, su, lN=LN_N, full=True, need_u=False)
    rec4.pop('_gw2', None)
    d4 = abs(math.log(rec4['rho_re']))
    print(f"C4: at GL-W's Lambda_b^sc {Lsc:.6e}: rho' {rec4['rho_re']:.8f}, |ln rho'| {d4:.2e}", flush=True)
    assert d4 < 2e-4, 'C4 FAIL'
    print('C4 PASS', flush=True)
    # information only (not a control): mu'(Lambda) at MP's start, i.e. the first step of the fixed point
    for which, L0 in (('1L', r1), ('2L', r2)):
        m, rr = mu_prime(fm, pat, flab, su, L0, which)
        print(f"  info: first step {which}: mu'(mu_meet) = {m:.6e} ({m / L0:.5f} of MP's start); m_R(own) "
              f"{rr['mR_own']:.6e} = {rr['mR_own_ratio']:.5f} m_R; g4 {rr['g4_match']:.6f} (W1 {L.G0['4']:.6f}), "
              f"gL {rr['gL_match']:.6f} (W1 {L.G0['L']:.6f})", flush=True)
    print(f'controls done in {time.time() - T0:.0f} s', flush=True)

elif mode == 'points':
    k, n = int(sys.argv[2]), int(sys.argv[3])
    fout = HERE / f'mpsc_points_w{k}.jsonl'
    done = set()
    if fout.exists():
        for l in open(fout, encoding='utf-8'):
            q = json.loads(l); done.add((ckey(q['case']), q['fit'], q['which']))
    for i, ((fm, pat), flab) in enumerate(COMBOS):
        if i % n != k:
            continue
        fit = L.fit_by_label(flab)
        su, info = W.up(fm, pat, fit, LTOP0)
        for which, mpkey in (('1L', 'meet_1L'), ('2L', 'meet_2L')):
            if (ckey((fm, pat)), flab, which) in done:
                continue
            t1 = time.time()
            L0 = MP[(ckey((fm, pat)), flab, mpkey)]
            Lstar, hist, how = fixed_point(fm, pat, flab, su, which, L0)
            rec = dict(case=[fm, pat], fit=flab, which=which, protocol_sha256=PH, L0_MP=L0, Lstar=Lstar,
                       fp_method=how, fp_steps=len(hist), fp_hist=hist,
                       Lsc_GLW=LSC.get((ckey((fm, pat)), flab)))
            if Lstar is not None:
                rec['Lstar_over_MP'] = Lstar / L0
                rec['Lstar_over_Lsc'] = (Lstar / rec['Lsc_GLW']) if rec['Lsc_GLW'] else None
                rec['admissible'] = bool(W.admissible(info, Lstar))
                rec.update(final_eval(fm, pat, flab, su, Lstar))
                rec['ln_rho_re'] = math.log(rec['rho_re'])
                rec['MWR_re_over_mR'] = rec['MWR_re'] / L.MR
            rec['word'] = classify(rec)
            rec['sec'] = round(time.time() - t1, 1)
            with open(fout, 'a', encoding='utf-8') as fh:
                fh.write(json.dumps(L.jclean(rec)) + '\n')
            if Lstar is None:
                print(f'({fm:g}, {pat}) {flab} {which}: no fixed point ({how}); {rec["sec"]} s', flush=True)
            else:
                print(f"({fm:g}, {pat}) {flab} {which}: Lambda* {Lstar:.5e} ({rec['Lstar_over_MP']:.4f} of MP, "
                      f"{rec['Lstar_over_Lsc']:.4f} of Lsc) [{how}, {len(hist)} steps]; m_R(own) {rec['mR_own_ratio']:.4f} m_R; "
                      f"M_WR' {rec['MWR_re_over_mR']:.4f} m_R; rho' {rec['rho_re']:.4f} (ln {rec['ln_rho_re']:+.4f}); "
                      f"u {rec['u']:.4f}; B' {rec['B_re']:.4e}; sph min {rec['sph_min']:+.3e}; D5 first "
                      f"{rec['ff_D5_up_to_doublets']} -> {rec['word']} ({rec['sec']} s)", flush=True)

elif mode == 'alphas':
    k, n = int(sys.argv[2]), int(sys.argv[3])
    fout = HERE / f'mpsc_alphas_w{k}.jsonl'
    done = set()
    if fout.exists():
        for l in open(fout, encoding='utf-8'):
            q = json.loads(l); done.add(ckey(q['case']))
    flab = 'F:0.5'
    for i, (fm, pat) in enumerate(R3):
        if i % n != k or ckey((fm, pat)) in done:
            continue
        t1 = time.time()
        fit = L.fit_by_label(flab)
        su, info = W.up(fm, pat, fit, LTOP0)
        cache = {'L': MP[(ckey((fm, pat)), flab, 'meet_2L')]}
        evals = []

        def lnrho(a):
            TS.sm = L.GT.sm_solution({'alphas': a})
            Lstar, hist, how = fixed_point(fm, pat, flab, su, '2L', cache['L'])
            if Lstar is None:
                raise ValueError(f'no fixed point at alpha_s {a}')
            cache['L'] = Lstar
            rec, _ = TS.evaluate(fm, pat, flab, Lstar, su, lN=LN_N, full=True, need_u=False)
            rec.pop('_gw2', None)
            x = math.log(rec['rho_re'])
            evals.append(dict(alphas=a, Lstar=Lstar, steps=len(hist), how=how, mR_own=rec['mR_own'],
                              MWR_re=rec['MWR_re'], rho_re=rec['rho_re'], ln_rho_re=x))
            print(f"  ({fm:g}, {pat}) alpha_s {a:.5f}: Lambda* {Lstar:.5e} [{how}, {len(hist)}]; m_R(own) "
                  f"{rec['mR_own']:.5e}; M_WR' {rec['MWR_re']:.5e}; rho' {rec['rho_re']:.5f}", flush=True)
            return x
        out = dict(case=[fm, pat], fit=flab, protocol_sha256=PH)
        try:
            f0 = lnrho(ALPHAS0); f1 = lnrho(ALPHAS0 + 0.001)
            slope = (f1 - f0) / 0.001
            out.update(ln_rho_central=f0, slope=slope, width_HO=(LN125 / abs(slope)) if slope else None)
            fa, fb = lnrho(0.112), lnrho(0.130)
            out.update(ln_rho_lo=fa, ln_rho_hi=fb)
            if fa * fb < 0:
                a_sc = brentq(lnrho, 0.112, 0.130, xtol=1e-5)
                out.update(alphas_SC=a_sc, pull=(a_sc - 0.1180) / 0.0009)
            else:
                out.update(alphas_SC=None, note='no root in [0.112, 0.130]')
        except Exception as e:                      # recorded, not hidden
            out['error'] = repr(e)
        TS.sm = SM_CENTRAL
        out['evals'] = evals
        out['sec'] = round(time.time() - t1, 1)
        with open(fout, 'a', encoding='utf-8') as fh:
            fh.write(json.dumps(L.jclean(out)) + '\n')
        print(f"({fm:g}, {pat}) {flab}: alpha_s^SC {out.get('alphas_SC')}, pull {out.get('pull')}, slope "
              f"{out.get('slope')}, HO width {out.get('width_HO')} ({out['sec']} s)", flush=True)
else:
    raise SystemExit('mode: controls | points k n | alphas k n')
print(f'done in {time.time() - T0:.0f} s', flush=True)
