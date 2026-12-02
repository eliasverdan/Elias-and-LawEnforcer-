"""bau_delta_common.py -- Test BAU-D (frozen protocol SR/RESULTS_2026-09-30_testBAU-D_delta_floor.md): pins, start-up
and guards, the (delta, m_1) grid, the cell overrides, the jobs (a cell search of stage 1 or 2 with its seeds; a single
point in a cell), the recorded, cross-history and boundary points, the certification rules, the phase helpers, the
reliability gate, the floor and DESI logic, and the compact record.  The Test BAU and Test BAU-S scripts are imported
unchanged (their sha256 is pinned).  As Test BAU-S did, module-level names of bau_common are set at run time inside the
worker process for one job and restored afterwards; in addition OSC_NO_3S, the delta range of the free-oscillation
chart, is set to the cell's delta bin."""
import os
import sys
import json
import math
import time
import argparse
import platform
import pathlib
import traceback

import bau_sign_common as S          # imports bau_common (environment pins, power-throttling opt-out) and bau_run
B, R = S.B, S.R
np = B.np
say, hdr = B.say, B.hdr

SR = S.SR
PROTO_D = SR / 'RESULTS_2026-09-30_testBAU-D_delta_floor.md'
MARKER = S.MARKER
EXPECTED_D_SHA = '816d43280ac306a5d5226005b08d7271a7bf78680315861ea1e4f53c38e0fb2c'  # frozen 2026-09-30 14:47:05
PINS_S = {'bau_sign_common.py': '988ab7575efd0fc81e24f9a4be4bdc47a52e1a045eca213372859d15d5ab2af6',
          'bau_sign_controls.py': 'bce0ae904b90dc12a45a566b0b0112778217a0545ad3ee563e9fe9764655788f',
          'bau_sign_run.py': 'b8fbfe202998167f0f8acd9e10255caf1c19e0cad0f4d3238f98845b177e0353'}
SIGN_JSON = SR / 'results' / 'bau_sign_run_run1.json'
SIGN_SHA = 'f7aa7064ab284dde56ff42a79890525230159e7379b0c320c1bd22d57f4a3636'

# ---- the grid (protocol sec. 1.1) ------------------------------------------------------------------------------------
DELTA_BINS = tuple((124.0 + 30.0 * j, 154.0 + 30.0 * j) for j in range(8))      # deg
M1_BINS = tuple(tuple(b) for b in S.BINS[:7])                                   # eV
NJ, NK = len(DELTA_BINS), len(M1_BINS)
N_BELOW = 5                                # M_0-M_4 lie below m_1*
M1_STAR = S.M1_STAR
SIGMA_D2 = S.SIGMA_D2
S23_RANGE = (0.435, 0.585)
HISTS = ('H1', 'H2')
R3 = B.R_THR / 3.0
R10 = B.R_THR / 10.0
EDGE_TOL = 1e-9                            # a chart coordinate this close to 0 or 1 sits on a clipped edge
GAP_MAJOR = 1e-3                           # eV of Sigma m_nu: the gap of a MAJOR delta dependence (sec. 2)
GATE = 0.2                                 # the reliability gate (sec. 2)
N_CROSS = 3                                # cross-history points per cell: 3 lowest-m_1 strict passes, 3 highest R_hi
EXCLUDED = ('FAIL', 'EMPTY')
S_SCAN_D = {1: dict(A=20260930200000, B=20260930700000), 2: dict(A=20260930300000, B=20260930800000)}
TINY = (8, 2, 2, 2, 1, ('A', 'B'))         # synthetic development runs only
NPROC = 8
SEED_SOURCES = ('S', 'S-sign', 'V3-S') + tuple('S-profile bin %d' % k for k in range(len(S.BINS)))
I_LM, I_DELTA = 0, 6                       # chart indices of log_m1 and u_delta in the free-oscillation card

OUT = pathlib.Path(os.environ.get('BAU_D_OUT', str(B.RESULTS)))
DRY = os.environ.get('BAU_D_DRY') == '1'
SYNTH = os.environ.get('BAU_D_SYNTH') == '1'

_ORIG_OSC3S = B.OSC_NO_3S

# exact-record keys kept in the run JSON (protocol sec. 1.6); the full records are in the checkpoint file
KEEP = ('accepted', 'accepted_frozen', 'exists', 'cls', 'sgn', 'bits', 'u', 'ml', 'Sigma', 'mbb', 'delta', 's23', 'avt',
        'thvt', 'rho', 'sigma', 'rhoL', 'sigmaL', 'M', 'dominant', 'dominant_K', 'dominant_M_over_w', 'staged', 'tail',
        'Delta', 'hierarchical', 'hierarchical_alt', 'DL2', 'DL2_max', 'late_decay', 'heavy_overlap', 'R_lo', 'R_hi',
        'R_core_lo', 'R_core_hi', 'R_seq_lo', 'R_seq_hi', 'R_core_seq_lo', 'R_core_seq_hi', 'R_c', 'R_c_ph',
        'J_start', 'J_fast', 'J_fast_pass', 'R_fast_central', 'tag', 'seed_key', 'stage', 'origin', 'source',
        'eval_error')
KEEP_PF = ('T_b', 'c_eff_Lambda', 'c_eff_MPl', 'min_share', 'c_eff_Lambda_lt_2d', 'sign_consistent', 'pf_consistent',
           'window_abs_vt', 'c_at_mR', 'verdict', 'precision_fallback', 'L_s_dev', 'resp_check')

IMPLEMENTATION_CHOICES = [
    'the Test BAU and Test BAU-S scripts are imported unchanged; S_SCAN, ML_MIN, ML_MAX, _diverse_top, fast_eval, '
    'exact_eval and OSC_NO_3S are module names of bau_common set at run time inside the worker process for one job and '
    'restored afterwards',
    'fast_eval and exact_eval are Test BAU-S\'s wrappers with the rule pf (sign and size)',
    'seeds and known points are read in the main process from bau_sign_run_run1.json; seeds, known, cross-history and '
    'boundary points are evaluated with the frozen exact evaluator wrapped by the P_F rule, with the cell\'s overrides '
    'in place; they never enter the search statistics or diagnostics',
    'the run JSON is compact and keeps the exact-record keys of KEEP and KEEP_PF; the checkpoint keeps full records',
    'jobs run in a pool of worker processes, larger m_1 bins first; results do not depend on the pool size or order',
]


def other(h):
    return 'H2' if h == 'H1' else 'H1'


# ==================================================================================================================
# grid helpers
# ==================================================================================================================


def cell_index(j, k):
    return NK * j + k


def cells():
    return [(j, k) for j in range(NJ) for k in range(NK)]


def cell_of(ml, delta_deg):
    """(j, k) of the cell holding m_1 (eV) and delta (deg); a point on a bin edge belongs to the lower bin."""
    ks = [k for k, (lo, hi) in enumerate(M1_BINS) if lo <= ml <= hi]
    js = [j for j, (lo, hi) in enumerate(DELTA_BINS) if lo <= delta_deg <= hi]
    return (js[0] if js else None), (ks[0] if ks else None)


def clamp_m1(ml, k):
    lo, hi = M1_BINS[k]
    return min(max(ml, lo), hi)


def sigma_of(ml):
    """Sigma m_nu (eV) at the NuFIT best-fit splittings (normal ordering)."""
    if ml is None or not math.isfinite(ml):
        return math.inf
    return float(np.sum(B.light_masses('NO', np.array([ml]), B.OSC['NO'])))


def sizes_for(k, stage):
    """Protocol sec. 1.2: Test BAU's variant sizes; M_0 one step more; stage 2 one step more again."""
    m = 15 + (1 if k == 0 else 0) + (1 if stage == 2 else 0)
    return (m, 16, 4, 16, 2, ('A', 'B'))


def expected_scan_seeds(stage, j, k, hist):
    h = 0 if hist == 'H1' else 1
    return {S_SCAN_D[stage][sk] + 1000 * cell_index(j, k) + 10 * cls + h for sk in ('A', 'B') for cls in range(16)}


def all_scan_seeds():
    """The 7168 scan seeds of both stages (Test BAU's formula with card 0, variant 0, draw = cell index)."""
    out = []
    for stage in (1, 2):
        for j, k in cells():
            for hist in HISTS:
                out.extend(sorted(expected_scan_seeds(stage, j, k, hist)))
    return out


def other_scan_seeds():
    """Every scan seed Test BAU, Test BAU-E and Test BAU-S can have used (a superset: all index combinations)."""
    out = set()
    tb = dict(A=20260929000000, B=20260929500000)
    te = dict(A=20260929200000, B=20260929700000)
    for base, cards, variants, draws in ((tb, (0, 1), range(8), range(10)), (te, (0,), range(2), (0,)),
                                         (S.S_SCAN_S, (0,), range(5), range(10))):
        for sk in ('A', 'B'):
            for c in cards:
                for v in variants:
                    for d in draws:
                        for cls in range(16):
                            for h in (0, 1):
                                out.add(base[sk] + 100000 * c + 10000 * v + 1000 * d + 10 * cls + h)
    return out


# ==================================================================================================================
# pins, start-up, records
# ==================================================================================================================


def d_prefix_hash():
    data = PROTO_D.read_bytes()
    n = data.count(MARKER)
    if n != 1:
        return None, n
    return B.hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest(), n


def pins_check(log=say):
    """C0: this protocol's prefix; Test BAU-S's C0 (its prefix, Test BAU's prefix and scripts, the two Test BAU JSON
    records, K0); the Test BAU-S scripts; the Test BAU-S run-1 JSON record."""
    h, n = d_prefix_hash()
    ok_d = (n == 1 and EXPECTED_D_SHA is not None and h == EXPECTED_D_SHA)
    log('C0 Test BAU-D prefix: marker occurrences %d ; sha256 %s ; expected %s -> %s'
        % (n, h, EXPECTED_D_SHA, 'MATCH' if ok_d else 'MISMATCH'))
    ps = S.pins_check(log)
    ok_s = True
    for f, sha in PINS_S.items():
        got = B.sha256_file(SR / 'scripts' / f)
        ok_s &= (got == sha)
        log('C0 %-22s sha256 %s -> %s' % (f, got, 'MATCH' if got == sha else 'MISMATCH'))
    got = B.sha256_file(SIGN_JSON) if SIGN_JSON.exists() else None
    ok_j = (got == SIGN_SHA)
    log('C0 %-22s sha256 %s -> %s' % (SIGN_JSON.name, got, 'MATCH' if ok_j else 'MISMATCH'))
    ok = ok_d and ps['pass_'] and ok_s and ok_j
    log('C0 (Test BAU-D): %s' % ('PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), d_prefix=h, s_pins=ps, scripts_ok=bool(ok_s), json_ok=bool(ok_j))


def guard_out():
    """Rule 7: a dry run must not write into SR/results, and a real run must."""
    if DRY and OUT.resolve() == B.RESULTS.resolve():
        print('ABORT: BAU_D_DRY=1 needs BAU_D_OUT outside SR/results', flush=True)
        sys.exit(5)
    if not DRY and OUT.resolve() != B.RESULTS.resolve():
        print('ABORT: a real run writes into SR/results only (unset BAU_D_OUT)', flush=True)
        sys.exit(5)


def startup(name):
    guard_out()
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument('--run', type=int, default=1)
    args, _ = ap.parse_known_args(sys.argv[1:])
    run = args.run
    OUT.mkdir(exist_ok=True)
    log_path = OUT / ('bau_delta_%s_run%d_output.txt' % (name, run))
    if log_path.exists():
        print('ABORT: %s exists; failed runs are kept: rerun with a new --run N' % log_path, flush=True)
        sys.exit(3)
    fh = open(log_path, 'w', encoding='utf-8', newline='\n', buffering=1)
    sys.stdout = B._Tee(sys.stdout, fh)
    sys.stderr = B._Tee(sys.stderr, fh)
    hdr('Test BAU-D -- bau_delta_%s.py -- run %d -- started %s%s' % (name, run, time.strftime('%Y-%m-%d %H:%M:%S'),
                                                                    ' -- DRY RUN (pre-freeze)' if DRY else ''))
    say('log: %s' % log_path)
    say('python %s (%s) ; power throttling of this process off: %s' % (platform.python_version(), sys.executable,
                                                                        B.POWER_THROTTLING_OFF))
    pins = pins_check(say)
    shas = {}
    for f in (pathlib.Path(sys.argv[0]).resolve(), pathlib.Path(__file__).resolve()):
        shas[f.name] = B.sha256_file(f)
        say('source_sha256 %s = %s (recorded)' % (f.name, shas[f.name]))
    say('IMPLEMENTATION CHOICES: ' + ' | '.join(IMPLEMENTATION_CHOICES))
    if not pins['pass_'] and not DRY:
        B.abort('C0 fails at start-up: Test BAU-D: BROKEN')
    return dict(name=name, run=run, log_path=str(log_path), pins=pins, source_sha256=shas, t0=time.time())


def save(ctx, obj, compact=False):
    rec = dict(obj)
    rec.update(run=ctx['run'], frozen_prefix_sha256=EXPECTED_D_SHA, testbau_s_prefix_sha256=S.EXPECTED_S_SHA,
               testbau_prefix_sha256=S.TESTBAU_PREFIX, source_sha256=ctx['source_sha256'], pins=ctx['pins'],
               elapsed_s=time.time() - ctx['t0'], written=time.strftime('%Y-%m-%d %H:%M:%S'), dry_run=DRY)
    txt = json.dumps(B._jsonable(rec), separators=(',', ':')) if compact else json.dumps(B._jsonable(rec), indent=1)
    paths = [OUT / ('bau_delta_%s.json' % ctx['name']), OUT / ('bau_delta_%s_run%d.json' % (ctx['name'], ctx['run']))]
    for p in paths:
        p.write_text(txt, encoding='utf-8')
    say('JSON written: %s' % ', '.join(p.name for p in paths))


def require_controls(ctx):
    """Rule 3: the controls JSON of the same run and prefix records every control passing, and was produced by the same
    bau_delta_common.py."""
    run = ctx['run']
    p = OUT / 'bau_delta_controls.json'
    if not p.exists():
        B.abort('bau_delta_controls.json not found: run bau_delta_controls.py --run %d first' % run)
    rec = json.loads(p.read_text(encoding='utf-8'))
    same_src = (rec.get('source_sha256', {}).get('bau_delta_common.py')
                == ctx['source_sha256'].get('bau_delta_common.py'))
    ok = (rec.get('run') == run and rec.get('frozen_prefix_sha256') == EXPECTED_D_SHA and rec.get('all_pass') is True
          and all(rec.get('controls', {}).get(k, {}).get('pass') is True for k in ('C0', 'C1', 'C2', 'C3'))
          and same_src)
    say('control gate (run %d): all_pass = %s ; same bau_delta_common.py = %s' % (run, rec.get('all_pass'), same_src))
    if not ok and not DRY:
        B.abort('a control failed or is missing, or another run/prefix/source: Test BAU-D: BROKEN')
    return rec


# ==================================================================================================================
# the cell overrides and the jobs
# ==================================================================================================================


def restore():
    """Restore every overridden name; S_SCAN is left at this test's stage-1 seeds."""
    S._restore()
    B.OSC_NO_3S = _ORIG_OSC3S
    B.S_SCAN = dict(S_SCAN_D[1])


def is_restored():
    return bool(B.fast_eval is S._ORIG_FAST and B.exact_eval is S._ORIG_EXACT and B._diverse_top is S._ORIG_TOP and
                B.ML_MIN == S._ORIG_MLMIN and B.ML_MAX == S._ORIG_MLMAX and S._MODE['rule'] is None and
                B.OSC_NO_3S is _ORIG_OSC3S and B.S_SCAN == S_SCAN_D[1])


def worker_init(tabs=None):
    R._init(tabs)
    restore()


def set_cell(j, k, stage=1):
    d0, d1 = DELTA_BINS[j]
    lo, hi = M1_BINS[k]
    B.S_SCAN = dict(S_SCAN_D[stage])
    B.fast_eval = S.wrapped_fast_eval
    B.exact_eval = S.wrapped_exact_eval
    S._MODE['rule'] = 'pf'
    B.ML_MIN = lo
    B.ML_MAX = dict(S._ORIG_MLMAX, NO=hi)
    B._diverse_top = S._top_nocap
    B.OSC_NO_3S = dict(s23=S23_RANGE, delta_deg=(d0, d1))


def card_kw_synth():
    return dict(VLbase=B.haar_unitary(np.random.default_rng(5)), D=np.array([2e-3, 1.0, 60.0]))


def make_card(hist, synth=False):
    kw = dict(free_osc=True)
    if synth:
        kw.update(card_kw_synth())
    return B.Card('T0-P(real)', 'R', history=hist, **kw)


def eval_point(card, u, cls_id, tag, origin=None):
    """Exact evaluation of one point with the job's evaluators; u in the cell chart.  No fast evaluation: these points
    never enter the search statistics or diagnostics.  An exception is recorded, not raised."""
    try:
        cls = [c for c in card.classes if c[0] == int(cls_id)][0]
        e = B.exact_eval(card, np.asarray(u, float), cls)
    except Exception:
        return dict(accepted=False, exists=False, tag=tag, seed_key=tag, origin=origin, u=[float(x) for x in u],
                    cls=int(cls_id), eval_error=' | '.join(traceback.format_exc().strip().splitlines()[-3:]))
    e.update(tag=tag, seed_key=tag, origin=origin, J_start=float('nan'), J_fast=float('nan'),
             J_fast_pass=float('nan'), R_fast_central=float('nan'))
    return e


def is_strict(e, **kw):
    if not (e and e.get('accepted')):
        return False
    p, g = B.passes(e, **kw)
    return bool(p and g)


def is_passing(e):
    return bool(e and e.get('accepted') and B.passes(e)[0])


def z_dom(e, T_c):
    return e['M'][e['dominant']] / T_c if e.get('dominant') is not None else None


def run_search_job(task):
    """One cell, history and stage (protocol sec. 1.2-1.3) inside a worker: the search, then the points to evaluate
    (in stage 1, the seeds of both histories that lie in the cell)."""
    idx, stage, j, k, hist, sizes, synth, points = task
    t0 = time.time()
    lines = []
    try:
        set_cell(j, k, stage)
        card = make_card(hist, synth)
        res = B.run_card(card, R._TABS, 0, 0, cell_index(j, k), sizes, log=lines.append)
        got = {int(st['seed']) for st in res['stats']}
        if got != expected_scan_seeds(stage, j, k, hist):
            raise RuntimeError('scan seeds of the job differ from the protocol (rule 4)')
        summary = R.summarise('stage %d D%d M%d %s' % (stage, j, k, hist), res, log=lines.append)
        extra = S.strict_extra(res, card.T_c)
        evals = []
        for pt in points:
            e = eval_point(card, pt['u'], pt['cls'], pt['tag'], pt.get('origin'))
            e['source'] = pt.get('source')
            evals.append(e)
            lines.append('  %s (%s): accepted %s, strict %s, R_lo %s, R_hi %s, P_F %s%s'
                         % (pt['tag'], pt.get('source'), e.get('accepted'), is_strict(e), e.get('R_lo'), e.get('R_hi'),
                            (e.get('pf') or {}).get('verdict'), ' ; ERROR ' + e['eval_error'] if e.get('eval_error')
                            else ''))
    except Exception:
        lines.append('JOB FAILED: ' + ' | '.join(traceback.format_exc().strip().splitlines()))
        return idx, None, None, None, None, lines, time.time() - t0
    finally:
        restore()
    return idx, res, summary, extra, evals, lines, time.time() - t0


def run_point_job(task):
    """One point evaluated in a cell's chart and history (known, cross-history and boundary points, sec. 1.3)."""
    idx, j, k, hist, u, cls_id, tag, synth, origin = task
    try:
        set_cell(j, k, 1)
        card = make_card(hist, synth)
        e = eval_point(card, u, cls_id, tag, origin)
    finally:
        restore()
    return idx, e


# ==================================================================================================================
# recorded points: seeds and known points (protocol sec. 1.3)
# ==================================================================================================================


def to_chart(ml, delta_deg, rest, j, k):
    """Cell-chart coordinates (log_m1, rho, sigma, rhoL, sigmaL, u_vt, delta, s23) of a physical point; rest holds
    (rho, sigma, rhoL, sigmaL, u_vt, u_s23) in chart units.  Coordinates are clipped to [0, 1 - 1e-12] as the polish
    clips them."""
    lo, hi = M1_BINS[k]
    d0, d1 = DELTA_BINS[j]
    lm = (math.log10(ml) - math.log10(lo)) / (math.log10(hi) - math.log10(lo))
    ud = (delta_deg - d0) / (d1 - d0)
    clip = lambda x: min(max(x, 0.0), 1.0 - 1e-12)
    return [clip(lm)] + [float(x) for x in rest[:5]] + [clip(ud), float(rest[5])]


def map_to_cell(e, source, j, k):
    """Cell-chart coordinates of a recorded Test BAU-S point (V3-S: the full free-oscillation chart; the other cards:
    the pinned angles delta = 212 deg, s23^2 = 0.47)."""
    u = [float(x) for x in e['u']]
    if source == 'V3-S':
        ddeg = 124.0 + 240.0 * u[6]
        us = u[7]
    else:
        ddeg = B.OSC['NO']['delta_deg']
        us = (B.OSC['NO']['s23'] - S23_RANGE[0]) / (S23_RANGE[1] - S23_RANGE[0])
    lo, hi = M1_BINS[k]
    d0, d1 = DELTA_BINS[j]
    lm = (math.log10(e['ml']) - math.log10(lo)) / (math.log10(hi) - math.log10(lo))
    ud = (ddeg - d0) / (d1 - d0)
    return [lm] + u[1:6] + [ud, us]


def recorded_points(path=None):
    """Every P_F-accepted exact point of Test BAU-S run 1 (cards S, S-sign, V3-S, the profile) inside the grid:
    [(hist, j, k, source, record)]."""
    rec = json.loads((path or SIGN_JSON).read_text(encoding='utf-8'))
    out = []
    for key, job in rec['jobs'].items():
        name, h = key.split('|')
        if name not in SEED_SOURCES:
            continue
        for e in job['exact']:
            e = S._numeric(e)
            if not e.get('accepted') or not (e.get('pf') or {}).get('pf_consistent'):
                continue
            j, k = cell_of(e['ml'], math.degrees(e['delta']))
            if j is None or k is None:
                continue
            out.append((h, j, k, name, e))
    return out


def load_seeds(points=None):
    """For each (history, cell): the recorded strict pass of that history with the lowest m_1 in the cell.
    Returns {(h, j, k): seed}."""
    points = recorded_points() if points is None else points
    best = {}
    for h, j, k, name, e in points:
        if not is_strict(e):
            continue
        if (h, j, k) not in best or e['ml'] < best[(h, j, k)][1]['ml']:
            best[(h, j, k)] = (name, e)
    out = {}
    for (h, j, k), (name, e) in sorted(best.items()):
        out[(h, j, k)] = dict(source=name, cls=int(e['cls']), u=map_to_cell(e, name, j, k), tag='seed ' + h, origin=h,
                              rec=dict(ml=e['ml'], delta_deg=math.degrees(e['delta']), s23=e['s23'], R_lo=e['R_lo'],
                                       R_hi=e['R_hi'], R_core_lo=e['R_core_lo'], R_c=e['R_c'], strict=True,
                                       verdict=e['pf']['verdict'], c_eff_Lambda=e['pf']['c_eff_Lambda'],
                                       vt=e['sgn'] * e['avt']))
    return out


def seed_points(seeds):
    """Sec. 1.3: per cell, the seeds of both histories, which every stage-1 job of the cell evaluates."""
    out = {}
    for (h, j, k), s in sorted(seeds.items()):
        out.setdefault((j, k), []).append(s)
    return out


def load_known(points=None):
    """Known points (sec. 1.3): per cell, the recorded R_hi of each history's points and the total count."""
    points = recorded_points() if points is None else points
    out = {}
    for h, j, k, name, e in points:
        d = out.setdefault((j, k), dict(H1=[], H2=[], n=0))
        d[h].append(float(e['R_hi']))
        d['n'] += 1
    return out


def known_cross_points(points=None):
    """Sec. 1.3: every known point, to be evaluated in the OTHER history: [(target h, j, k, point)]."""
    points = recorded_points() if points is None else points
    out = []
    for h, j, k, name, e in points:
        out.append((other(h), j, k, dict(source=name, cls=int(e['cls']), u=map_to_cell(e, name, j, k),
                                         tag='known ' + h, origin=h, rec=dict(R_hi=e['R_hi'], ml=e['ml']))))
    return out


def decisive_known(points=None):
    """C2: for each cell and history with known points, the known point with the highest recorded R_hi."""
    points = recorded_points() if points is None else points
    best = {}
    for h, j, k, name, e in points:
        if (h, j, k) not in best or e['R_hi'] > best[(h, j, k)][1]['R_hi']:
            best[(h, j, k)] = (name, e)
    return {key: dict(source=name, cls=int(e['cls']), u=map_to_cell(e, name, key[1], key[2]), tag='known', origin=key[0],
                      rec=dict(R_hi=e['R_hi'], accepted=True, ml=e['ml']))
            for key, (name, e) in sorted(best.items())}


# ==================================================================================================================
# cross-history and boundary points; the evidence helpers (protocol sec. 1.3-1.4)
# ==================================================================================================================


def point_key(h, j, k, u, cls):
    return (h, j, k, tuple(float(x) for x in np.round(np.asarray(u, float), 12)), int(cls))


def boundary_targets(e, j, k):
    """The cells across the clipped chart edges on which the point e of cell (j, k) sits (sec. 1.3)."""
    u = e.get('u')
    if u is None:
        return []
    dj = [0] + ([-1] if u[I_DELTA] <= EDGE_TOL else []) + ([1] if u[I_DELTA] >= 1.0 - EDGE_TOL else [])
    dk = [0] + ([-1] if u[I_LM] <= EDGE_TOL else []) + ([1] if u[I_LM] >= 1.0 - EDGE_TOL else [])
    out = []
    for a in dj:
        for b in dk:
            if (a, b) != (0, 0) and 0 <= j + a < NJ and 0 <= k + b < NK:
                out.append((j + a, k + b))
    return out


def boundary_point(e, j2, k2):
    """The chart coordinates of the point e in the neighbouring cell (j2, k2)."""
    u = e['u']
    return to_chart(e['ml'], math.degrees(e['delta']), [u[1], u[2], u[3], u[4], u[5], u[7]], j2, k2)


def reaching(e):
    return bool(e.get('accepted') and (is_strict(e) or e['R_hi'] >= R3))


def update_nonempty(ev, known):
    for j, k in cells():
        ne = known.get((j, k), {}).get('n', 0) > 0 or any(e.get('accepted') for h in HISTS for e in ev[(h, j, k)]['points'])
        for h in HISTS:
            ev[(h, j, k)]['nonempty'] = bool(ne)


def boundary_tasks(ev, done, synth=False):
    """Boundary points (sec. 1.3): every accepted point that is a strict pass or reaches R_thr/3 and sits on a clipped
    edge of its cell's chart (boundary points themselves excepted) is evaluated in each neighbouring cell across that
    edge, in each history whose stage-1 label there is FAIL or EMPTY.  done: the point keys already evaluated."""
    tasks = []
    for (hs, j, k), e_v in sorted(ev.items()):
        for e in e_v['points']:
            if str(e.get('tag', '')).startswith('boundary') or not reaching(e):
                continue
            for j2, k2 in boundary_targets(e, j, k):
                u2 = boundary_point(e, j2, k2)
                for ht in HISTS:
                    if ev[(ht, j2, k2)]['s1'] not in EXCLUDED:
                        continue
                    key = point_key(ht, j2, k2, u2, e['cls'])
                    if key in done:
                        continue
                    done.add(key)
                    tasks.append((len(tasks), j2, k2, ht, u2, int(e['cls']), 'boundary from %s' % hs, synth,
                                  e.get('origin', hs)))
    return tasks


def cross_tasks(ev, done, synth=False):
    """Cross-history points (sec. 1.3): in every cell and history ht, the other history's points found there (not taken
    from ht): its N_CROSS lowest-m_1 strict passes, and, where the stage-1 label of ht is FAIL or EMPTY, also its N_CROSS
    accepted points of highest R_hi; evaluated in ht with the same chart coordinates."""
    tasks = []
    for (ht, j, k), e_v in sorted(ev.items()):
        hs = other(ht)
        src = [e for e in ev[(hs, j, k)]['points'] if e.get('accepted') and e.get('origin', hs) != ht
               and e.get('u') is not None]
        strict = sorted([e for e in src if is_strict(e)], key=lambda e: e['ml'])[:N_CROSS]
        top = sorted(src, key=lambda e: -e['R_hi'])[:N_CROSS] if e_v['s1'] in EXCLUDED else []
        for e in strict + top:
            key = point_key(ht, j, k, e['u'], e['cls'])
            if key in done:
                continue
            done.add(key)
            tasks.append((len(tasks), j, k, ht, list(e['u']), int(e['cls']), 'cross from %s' % hs, synth,
                          e.get('origin', hs)))
    return tasks


def non_search(ev):
    return [e for e in ev['points'] if e.get('accepted') and e.get('stage') is None]


def reaches(ev):
    pts = [e for e in ev['points'] if e.get('accepted')]
    return any(e['R_hi'] >= R3 for e in pts) or any(r >= R3 for r in ev['known_same'])


def known_diag_fails(ev):
    """Sec. 1.4: the best non-search evidence of the history (recorded R_hi of its known points and every evaluated
    non-search point) beats the searches' best by more than 1.5x, and reaches R_thr/10."""
    kn = max(ev['known_same'] + [e['R_hi'] for e in non_search(ev)], default=-math.inf)
    if kn < R10:
        return False
    srch = max([e['R_hi'] for e in ev['search_points'] if e.get('accepted')], default=-math.inf)
    return not (srch > 0 and kn <= 1.5 * srch)


def best_stage(ev, stage):
    return max([e['R_hi'] for e in ev['search_points'] if e.get('accepted') and e.get('stage') == stage],
               default=-math.inf)


def stages_disagree(ev):
    """Sec. 1.4: both stages FAIL, but their best R_hi differ by more than a factor 1.5 (unless both are below
    R_thr/10)."""
    if not (ev['s1'] == 'FAIL' and ev['s2'] == 'FAIL'):
        return False
    a, b = best_stage(ev, 1), best_stage(ev, 2)
    if max(a, b) < R10:
        return False
    return not (min(a, b) > 0 and max(a, b) <= 1.5 * min(a, b))


def candidate(ev):
    """A stage-1 exclusion not yet contradicted (sec. 1.4)."""
    if ev['s1'] not in EXCLUDED:
        return False
    if ev['s1'] == 'EMPTY' and ev['nonempty']:
        return False
    if any(is_strict(e) for e in ev['points'] if e.get('accepted')):
        return False
    return not reaches(ev) and not known_diag_fails(ev)


def leading_candidates(ev):
    """Sec. 1.4: per history and delta bin, the longest prefix M_0 ... M_{k-1} of candidates.  Returns (the list of
    (h, j, k), {(h, j): [k ...]})."""
    lead, prefixes = [], {}
    for h in HISTS:
        for j in range(NJ):
            ks = []
            for k in range(NK):
                if not candidate(ev[(h, j, k)]):
                    break
                ks.append(k)
            if ks:
                prefixes[(h, j)] = ks
                lead += [(h, j, k) for k in ks]
    return lead, prefixes


def cell_status(ev, k):
    """The final status of a cell in one history (sec. 1.4).  ev: s1, s2 (stage labels; s2 None if stage 2 did not
    run), points (the history's evaluated records), search_points (the searches' records), known_same (recorded R_hi of
    the history's known points), nonempty.  Returns label, excluded, p (clamped lowest strict m_1 or None), p_robust,
    marginal, reason."""
    pts = [e for e in ev['points'] if e.get('accepted')]
    strict = [e for e in pts if is_strict(e)]
    robust = [e for e in strict if e['R_lo'] >= 3 * B.R_THR]
    out = dict(p=(min(clamp_m1(e['ml'], k) for e in strict) if strict else None),
               p_robust=(min(clamp_m1(e['ml'], k) for e in robust) if robust else None),
               marginal=bool(strict and max(e['R_lo'] for e in strict) < 3 * B.R_THR))
    if strict:
        out.update(label='PASS', excluded=False, reason='strict pass')
        return out
    reasons = []
    s1, s2 = ev['s1'], ev['s2']
    if s1 not in EXCLUDED:
        reasons.append('stage 1 %s' % s1)
    elif s2 is None:
        reasons.append('stage 2 not run')
    elif s2 != s1:
        reasons.append('stage 2 %s after stage 1 %s' % (s2, s1))
    if s1 == 'EMPTY' and ev['nonempty']:
        reasons.append('a stage missed the accepted region')
    if stages_disagree(ev):
        reasons.append('the two stages disagree (best R_hi %.3g and %.3g)' % (best_stage(ev, 1), best_stage(ev, 2)))
    if reaches(ev):
        reasons.append('a point reaches R_thr/3')
    if known_diag_fails(ev):
        reasons.append('known-point diagnostic')
    if not reasons:
        out.update(label=s1, excluded=True, reason='certified')
        return out
    out.update(label=('FINE-TUNED-ONLY' if any(is_passing(e) for e in pts) else 'NOT-CERTIFIED'), excluded=False,
               reason='; '.join(reasons))
    return out


def contradicted(ev):
    """Sec. 1.4: a stage-1 exclusion contradicted by a point from another source."""
    if ev['s1'] not in EXCLUDED:
        return False
    other_pts = [e for e in ev['points'] if e.get('accepted') and e.get('stage') != 1]
    if any(is_strict(e) or e['R_hi'] >= R3 for e in other_pts):
        return True
    if any(r >= R3 for r in ev['known_same']) or known_diag_fails(ev):
        return True
    return ev['s1'] == 'EMPTY' and ev['nonempty']


def overturned(ev):
    """Sec. 1.4: a stage-1 exclusion that is contradicted, whose two stage labels are FAIL and EMPTY, or whose two FAIL
    stages disagree."""
    return (contradicted(ev) or (ev['s1'] in EXCLUDED and ev['s2'] in EXCLUDED and ev['s1'] != ev['s2'])
            or stages_disagree(ev))


def tested(ev):
    """Sec. 2: a stage-1 exclusion with at least one independent check."""
    if ev['s1'] not in EXCLUDED:
        return False
    return (ev['s2'] is not None or bool(ev['known_same']) or ev['s1'] == 'EMPTY'
            or any(e.get('stage') is None and e.get('accepted') for e in ev['points']))


def reliability(ev, prefixes):
    """Sec. 2: per history, r (overturned leading candidates), r_last (overturned last cells of the prefixes), the
    misses over the tested stage-1 exclusions, and the gate."""
    out = {}
    for h in HISTS:
        lead = [(h, j, k) for (hh, j), ks in prefixes.items() if hh == h for k in ks]
        last = [(h, j, ks[-1]) for (hh, j), ks in prefixes.items() if hh == h]
        n_ov = sum(1 for key in lead if overturned(ev[key]))
        n_ol = sum(1 for key in last if overturned(ev[key]))
        r = n_ov / len(lead) if lead else 0.0
        rl = n_ol / len(last) if last else 0.0
        tst = [key for key in ev if key[0] == h and tested(ev[key])]
        miss = sum(1 for key in tst if overturned(ev[key]))
        out[h] = dict(n_lead=len(lead), n_overturned=n_ov, r=r, n_last=len(last), n_last_overturned=n_ol, r_last=rl,
                      tested=len(tst), misses=miss, gate=bool(max(r, rl) > GATE))
    return out


def voided(grid):
    return [[dict(x, excluded=False) for x in col] for col in grid]


# ==================================================================================================================
# the floor and DESI logic (protocol sec. 2)
# ==================================================================================================================


def column(col):
    """col: the seven cell statuses of one delta bin ('excluded', 'p').  Returns (c, p, kstar); raises AssertionError
    if c > p."""
    kstar = 0
    while kstar < len(col) and col[kstar]['excluded']:
        kstar += 1
    c = M1_BINS[kstar][0] if kstar < len(col) else M1_BINS[-1][1]
    ps = [x['p'] for x in col if x['p'] is not None]
    p = min(ps) if ps else math.inf
    if c > p:
        raise AssertionError('c > p in a column (clamping failed)')
    return c, p, kstar


def floor_label(grid):
    """grid: the delta bins' columns of one history.  Returns (label, [(c, p, kstar) per column])."""
    cols = [column(col) for col in grid]
    if all(col[0]['p'] is not None for col in grid):
        return 'NO-FLOOR', cols
    if max(c for c, _, _ in cols) > min(p for _, p, _ in cols):
        return 'DELTA-DEPENDENT', cols
    for kk in range(1, NK):
        if all(ks == kk for _, _, ks in cols) and all(col[kk]['p'] is not None for col in grid):
            return 'DELTA-FLAT', cols
    return 'UNDECIDED', cols


def witnesses(grid, cols):
    """Sec. 2: the witness columns and gaps, and the MAJOR pairs (a, b) with Sigma(c_a) - Sigma(p_rob_b) >= 1 meV."""
    cs = [c for c, _, _ in cols]
    ps = [p for _, p, _ in cols]
    prob = [min([x['p_robust'] for x in col if x['p_robust'] is not None], default=math.inf) for col in grid]
    j_hi = max(range(len(cs)), key=lambda j: cs[j])
    j_lo = min(range(len(ps)), key=lambda j: ps[j])
    j_lr = min(range(len(prob)), key=lambda j: prob[j])
    s_hi = sigma_of(cs[j_hi])
    gap = s_hi - sigma_of(ps[j_lo]) if math.isfinite(ps[j_lo]) else -math.inf
    gap_r = s_hi - sigma_of(prob[j_lr]) if math.isfinite(prob[j_lr]) else -math.inf
    pairs = [(a, b) for a in range(len(cs)) for b in range(len(prob))
             if math.isfinite(prob[b]) and sigma_of(cs[a]) - sigma_of(prob[b]) >= GAP_MAJOR]
    return dict(j_hi=j_hi, j_lo=j_lo, gap=gap, j_lo_robust=j_lr, gap_robust=gap_r, pairs=pairs)


def tier(label, wit):
    if label != 'DELTA-DEPENDENT':
        return None
    return 'MAJOR' if wit['gap_robust'] >= GAP_MAJOR else 'MINOR'


def desi_code(col):
    """Cell-based (sec. 2): C if a cell among M_0-M_4 holds a strict pass; T if M_0-M_4 are all excluded; U otherwise."""
    below = col[:N_BELOW]
    if any(x['p'] is not None for x in below):
        return 'C'
    if all(x['excluded'] for x in below):
        return 'T'
    return 'U'


def aggregate(grids):
    """grids: {h: columns of cell statuses}.  The per-history labels, columns, witnesses, tiers, DESI codes, the global
    edge, ROBUST and the common MAJOR pairs (sec. 2)."""
    out = {}
    for h, grid in grids.items():
        lab, cols = floor_label(grid)
        wit = witnesses(grid, cols)
        out[h] = dict(label=lab, cols=cols, wit=wit, tier=tier(lab, wit), desi=''.join(desi_code(c) for c in grid),
                      edge=(min(c for c, _, _ in cols), min(p for _, p, _ in cols)))
    hs = list(grids)
    robust, common = False, []
    if len(hs) == 2:
        a, b = out[hs[0]], out[hs[1]]
        if a['label'] == b['label'] == 'DELTA-DEPENDENT':
            common = sorted(set(a['wit']['pairs']) & set(b['wit']['pairs']))
            robust = a['tier'] == b['tier'] == 'MAJOR' and bool(common)
        elif a['label'] == b['label'] == 'DELTA-FLAT':
            robust = a['cols'][0][2] == b['cols'][0][2]
        elif a['label'] == b['label'] == 'NO-FLOOR':
            robust = True
    t_both = [j for j in range(NJ) if all(out[h]['desi'][j] == 'T' for h in hs)] if len(hs) == 2 else []
    c_both = [j for j in range(NJ) if all(out[h]['desi'][j] == 'C' for h in hs)] if len(hs) == 2 else []
    return dict(per=out, robust=robust, common_pairs=common, t_both=t_both, c_both=c_both)


def compact(e):
    if e is None:
        return None
    out = {k: e[k] for k in KEEP if k in e}
    if e.get('pf'):
        out['pf'] = {k: e['pf'][k] for k in KEEP_PF if k in e['pf']}
    return out
