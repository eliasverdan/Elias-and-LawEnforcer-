"""bau_edge_common.py -- Test BAU-E (frozen protocol SR/RESULTS_2026-09-29_testBAU-E_edge_followup.md): pins, start-up,
run-time overrides of the frozen Test BAU module constants (TAIL_Z, S_SCAN, added history entries) and the E1/E2
evaluators.  The Test BAU scripts bau_common.py and bau_run.py are imported unchanged (their sha256 is pinned)."""
import os
import sys
import json
import math
import time
import argparse
import platform
import pathlib
import traceback

import bau_common as B          # sets the environment pins and the power-throttling opt-out before numpy
import bau_run as R

np = B.np
say, hdr = B.say, B.hdr

SR = pathlib.Path(__file__).resolve().parent.parent
PROTO_E = SR / 'RESULTS_2026-09-29_testBAU-E_edge_followup.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_E_SHA = 'b5afd4be7321093d8daa10f5e7d9c2de33ac3777fe01fce9e89a61384bf18520'
TESTBAU_PREFIX = '2b5fc90aca1f992b857e4c1970a43af24628e2d380ae4958330473521b582e63'
PINS = {'bau_common.py': '06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da',
        'bau_controls.py': 'ea33a0eaf0dc0d581376a7ebaabbbec90e0251c08901f1418124d5e28e93b66d',
        'bau_run.py': 'ce055d4ab746a1c615e378dad5b8bf79baf051fec5ea78c45992e30827a91621'}
RUN1_JSON = SR / 'results' / 'bau_run_run1.json'
RUN1_SHA = 'bac736816bc79ae52d68735c11b1d58250c82f95a0a2cf911837d21cd82df886'
S_SCAN_E = dict(A=20260929200000, B=20260929700000)
Z_TAILS = {0: 2.0, 1: 1.0}                          # variant index -> z_tail (E1-2 primary, E1-1 variant)
FACTORS = (0.5, 1 / 1.4, 1.0, 1.4, 2.0)             # E2 scale factors of the starting temperatures
PRIMARY_FACTORS = (1 / 1.4, 1.0, 1.4)
S_CTRL_E = 20260929900
NPROC = 8
OUT = pathlib.Path(os.environ.get('BAU_E_OUT', str(B.RESULTS)))
DRY = os.environ.get('BAU_E_DRY') == '1'

IMPLEMENTATION_CHOICES = [
    'the Test BAU scripts are imported unchanged; TAIL_Z, S_SCAN and the added history entries are module constants of '
    'bau_common set at run time inside the process that evaluates (pool initializer and the start of every task)',
    'E2 histories are added to bau_common.HISTORIES under the names H1x<factor> and H2x<factor>; the tail '
    'classification is held by TAIL_Z = 3/factor with the scaled central temperature',
    'E2 evaluates each point with bau_common.exact_eval (the frozen exact evaluator, full bracket)',
    'jobs run in a pool of worker processes, longest first; results do not depend on the pool size or the order',
]


def ftag(f):
    return '%.6g' % f


def hname(hist, f):
    return hist if f == 1.0 else '%sx%s' % (hist, ftag(f))


def add_histories():
    """E2 histories: H1(x) T_starts scaled, central x T_g, thermal; H2(y) T_RH = y 1e12, zero initial."""
    for f in FACTORS:
        if f == 1.0:
            continue
        B.HISTORIES[hname('H1', f)] = dict(T_starts=tuple(f * t for t in B.HISTORIES['H1']['T_starts']),
                                           T_c=f * B.HISTORIES['H1']['T_c'], init='thermal')
        B.HISTORIES[hname('H2', f)] = dict(T_starts=(f * 1e12,), T_c=f * 1e12, init='zero')


def worker_init(tabs=None):
    """Pool initializer: tables (E1), the added histories, the E1 scan seeds; the tail threshold at its frozen value."""
    R._init(tabs)
    add_histories()
    B.S_SCAN = dict(S_SCAN_E)
    B.TAIL_Z = 3.0


def e_prefix_hash():
    data = PROTO_E.read_bytes()
    n = data.count(MARKER)
    if n != 1:
        return None, n
    return B.hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest(), n


def pins_check(log=say):
    """C0: this protocol's prefix, the Test BAU prefix, the Test BAU scripts and run-1 JSON, and Test BAU's K0."""
    h, n = e_prefix_hash()
    ok_e = (n == 1 and h == EXPECTED_E_SHA)
    log('C0 Test BAU-E prefix: marker occurrences %d ; sha256 %s ; expected %s -> %s'
        % (n, h, EXPECTED_E_SHA, 'MATCH' if ok_e else 'MISMATCH'))
    hb, nb = B.protocol_prefix_hash()
    ok_b = (nb == 1 and hb == TESTBAU_PREFIX == B.EXPECTED_PREFIX_SHA)
    log('C0 Test BAU prefix: %s -> %s' % (hb, 'MATCH' if ok_b else 'MISMATCH'))
    ok_s = True
    for f, sha in PINS.items():
        got = B.sha256_file(SR / 'scripts' / f)
        ok_s &= (got == sha)
        log('C0 %-16s sha256 %s -> %s' % (f, got, 'MATCH' if got == sha else 'MISMATCH'))
    got = B.sha256_file(RUN1_JSON) if RUN1_JSON.exists() else None
    ok_j = (got == RUN1_SHA)
    log('C0 bau_run_run1.json sha256 %s -> %s' % (got, 'MATCH' if ok_j else 'MISMATCH'))
    k0 = B.k0_check(log)
    ok = ok_e and ok_b and ok_s and ok_j and k0['pass']
    log('C0: %s' % ('PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), e_prefix=h, testbau_prefix=hb, scripts_ok=bool(ok_s), run1_json=got,
                k0_pass=bool(k0['pass']))


def startup(name):
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument('--run', type=int, default=1)
    args, _ = ap.parse_known_args(sys.argv[1:])
    run = args.run
    OUT.mkdir(exist_ok=True)
    log_path = OUT / ('bau_edge_%s_run%d_output.txt' % (name, run))
    if log_path.exists():
        print('ABORT: %s exists; failed runs are kept: rerun with a new --run N' % log_path, flush=True)
        sys.exit(3)
    fh = open(log_path, 'w', encoding='utf-8', newline='\n', buffering=1)
    sys.stdout = B._Tee(sys.stdout, fh)
    sys.stderr = B._Tee(sys.stderr, fh)
    hdr('Test BAU-E -- bau_edge_%s.py -- run %d -- started %s%s' % (name, run, time.strftime('%Y-%m-%d %H:%M:%S'),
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
        B.abort('C0 fails at start-up: Test BAU-E: BROKEN')
    return dict(name=name, run=run, log_path=str(log_path), pins=pins, source_sha256=shas, t0=time.time())


def save(ctx, obj):
    rec = dict(obj)
    rec.update(run=ctx['run'], frozen_prefix_sha256=EXPECTED_E_SHA, testbau_prefix_sha256=TESTBAU_PREFIX,
               source_sha256=ctx['source_sha256'], pins=ctx['pins'], elapsed_s=time.time() - ctx['t0'],
               written=time.strftime('%Y-%m-%d %H:%M:%S'), dry_run=DRY)
    txt = json.dumps(B._jsonable(rec), indent=1)
    paths = [OUT / ('bau_edge_%s.json' % ctx['name']), OUT / ('bau_edge_%s_run%d.json' % (ctx['name'], ctx['run']))]
    for p in paths:
        p.write_text(txt, encoding='utf-8')
    say('JSON written: %s' % ', '.join(p.name for p in paths))


def require_controls(run):
    p = OUT / 'bau_edge_controls.json'
    if not p.exists():
        B.abort('bau_edge_controls.json not found: run bau_edge_controls.py --run %d first' % run)
    rec = json.loads(p.read_text(encoding='utf-8'))
    ok = (rec.get('run') == run and rec.get('frozen_prefix_sha256') == EXPECTED_E_SHA and rec.get('all_pass') is True
          and all(rec.get('controls', {}).get(k, {}).get('pass') is True for k in ('C0', 'C1', 'C2', 'C3')))
    say('control gate (run %d): all_pass = %s' % (run, rec.get('all_pass')))
    if not ok and not DRY:
        B.abort('a control failed or is missing, or another run/prefix: Test BAU-E: BROKEN')
    return rec


def strict_points(card_rec):
    """The strict passing points (Test BAU pass rule, HIERARCHICAL, not TUNED) of a recorded card."""
    out = []
    for e in card_rec['exact']:
        if not e.get('accepted'):
            continue
        p, g = B.passes(_numeric(e))
        if p and g:
            out.append(e)
    return out


def _numeric(e):
    e = dict(e)
    for k, v in list(e.items()):
        if isinstance(v, str) and v in ('inf', '-inf', 'nan'):
            e[k] = float(v)
    return e


def point_row(e, T_c):
    """The record of one exact evaluation that the E reports use."""
    e = _numeric(e)
    if not e.get('accepted'):
        return dict(accepted=False)
    p, g = B.passes(e)
    d = e.get('dominant')
    return dict(accepted=True, R_lo=e['R_lo'], R_hi=e['R_hi'], R_core_lo=e['R_core_lo'], R_c=e['R_c'],
                R_seq_lo=e['R_seq_lo'], R_seq_hi=e['R_seq_hi'], passes=bool(p), strict=bool(p and g),
                hierarchical=bool(e['hierarchical']), Delta=e['Delta'], DL2=bool(e['DL2']), DL2_max=e['DL2_max'],
                M=e['M'], tail=e['tail'], staged=e['staged'], dominant=d,
                z_dom=(e['M'][d] / T_c if d is not None else None), heavy_overlap=e.get('heavy_overlap', 0),
                cls=e.get('cls'), sgn=e.get('sgn'), vt=(e.get('sgn', 0) or 1) * e.get('avt', 0.0), ml=e.get('ml'),
                Sigma=e.get('Sigma'), mbb=e.get('mbb'))


def e2_point(task):
    """E2 (or C1 with factors (1,)): one run-1 strict point at the scale factors; returns (key, rows)."""
    key, hist, u, cls_id, factors, card_kw = task
    rows = []
    try:
        for f in factors:
            B.TAIL_Z = 3.0 / f
            card = B.Card('T0-P(real)', 'R', history=hname(hist, f), **card_kw)
            cls = [c for c in card.classes if c[0] == cls_id][0]
            e = B.exact_eval(card, u, cls)
            rows.append(dict(factor=f, **point_row(e, card.T_c)))
    except Exception:
        return key, dict(error=' | '.join(traceback.format_exc().strip().splitlines()))
    finally:
        B.TAIL_Z = 3.0
    return key, rows


def e1_extra(res, T_c, z_tail):
    """E1 report: counts, the best strict point and the strict ranges."""
    ex = [_numeric(e) for e in res['exact'] if e.get('accepted')]
    passing = [e for e in ex if B.passes(e)[0]]
    strict = [e for e in passing if B.passes(e)[1]]
    out = dict(n_accepted=len(ex), n_passing=len(passing), n_strict=len(strict))
    if strict:
        b = max(strict, key=lambda e: e['R_lo'])
        out['best_strict'] = point_row(b, T_c)
        zs = [e['M'][e['dominant']] / T_c for e in strict]
        out['n_strict_interior'] = int(sum(z < z_tail - 0.1 for z in zs))
        out['z_dom_range'] = (min(zs), max(zs))
        for k in ('ml', 'Sigma', 'mbb'):
            out[k + '_range'] = (min(e[k] for e in strict), max(e[k] for e in strict))
        vts = [e['sgn'] * e['avt'] for e in strict]
        out['vt_range'] = (min(vts), max(vts))
        out['classes'] = sorted({int(e['cls']) for e in strict})
    return out


def e1_job(task):
    """E1: the full Test BAU scan of one card and history with the tail threshold z_tail (variant index)."""
    idx, hist, variant, card_kw, sizes = task
    z = Z_TAILS[variant]
    t0 = time.time()
    lines = []
    try:
        B.TAIL_Z = z
        B.S_SCAN = dict(S_SCAN_E)
        card = B.Card('T0-P(real)', 'R', history=hist, **card_kw)
        res = B.run_card(card, R._TABS, 0, variant, 0, sizes, log=lines.append)
        summary = R.summarise('E1 z_tail %g T0-P(real) %s' % (z, hist), res, log=lines.append)
        extra = e1_extra(res, card.T_c, z)
    except Exception:
        lines.append('JOB FAILED: ' + ' | '.join(traceback.format_exc().strip().splitlines()))
        return idx, None, None, None, lines, time.time() - t0
    finally:
        B.TAIL_Z = 3.0
    return idx, res, summary, extra, lines, time.time() - t0
