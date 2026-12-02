"""pq_common.py -- shared code for Tests P' and Q-Lambda.

Protocol: SR/RESULTS_2026-10-09_testsPprime_QLambda.md. EXPECTED_SHA below is 'TO_BE_FROZEN' until the author freezes
the protocol; real runs refuse to start until then (dry runs: environment PQ_DRY=1, writing only to
SR/notes/tests_pq_2026-10-09/dry/).

IMPORTED CODE (unchanged; sha256 pinned in PINS and checked at start-up; none of their startup() is called)
- pt_engine.py, pl_common.py, jl_common.py, mp_common.py (through ld_run), ld_run.py; dt4_match.py and dt2_quartics.py
  only for P's secondary S-delta (imported there, lazily).
RUN-TIME REBINDINGS (all declared in protocol rule 2)
- pl_common's E.upper_start = pl_upper_start (in force since pl_common's import, as in P, Test M and LD).
- R5 (record only): pl_common.run_point -> run_point_rec, which records an exception and re-raises it.
- Inside Q-Lambda solves only: ld_run.ld_mode('P', eps, scalars=MENU_LR) (legs, carrier, damped M_t solve, diag).
- Inside P's secondary S-delta only (the last step of that run): dt4_match.install() (E.down_run -> down_run_t4).
"""
import os, sys, pathlib, hashlib, math, json, time, platform, argparse, ast, contextlib
HERE = pathlib.Path(__file__).resolve().parent
_DEPS = str(HERE / '_deps')
if _DEPS not in sys.path:
    sys.path.insert(0, _DEPS)
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import ld_run as L                               # imports mp_common (M), jl_common (J), pt_engine (E), pl_common (C)
M, E, C, J = L.M, L.E, L.C, L.J
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, fsolve

# ----------------------------------------------------------------------------------------------------------------
# 0. paths, pins, switches
# ----------------------------------------------------------------------------------------------------------------
SR = HERE.parent
RESULTS = SR / 'results'
NOTES = SR / "studies/tests_pq_2026-10-09"
DRYDIR = NOTES / 'dry'
PROTO = SR / 'RESULTS_2026-10-09_testsPprime_QLambda.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = 'cdcaa6a4db8f748f6c56134bc7e33bdea64c99d307404ed7bd47a794977cdf04'   # the freeze (sha256 of the prefix)
PINS = {
    'pt_engine.py': '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777',
    'pl_common.py': 'd3e794ce46bf3b920f6d3d2dbb8b891ccca57f5fdb1ef1b2c3b527a592e27c3e',
    'jl_common.py': '125ebbf0065c57283b935c1b1613e6a5cdab6dbb6f788fd99631cb7404654a69',
    'mp_common.py': '9b357228fe8521b7fd066431e2d898de19f60b84f6a6e32d402fcdead0acc5f0',
    'ld_run.py': '1a2813444a137cd4f5130f3cd85a2d5a66979a31dad9a700c0c7936df82026ed',
    'dt4_match.py': '3dcbb0068e441c9b13d66e59c9401d7298a4acb0b7b0224f3dd0e14b9c153596',
    'dt2_quartics.py': 'fcc2e27f7d6a9fe832da39db59dd86e5e369eac7e1767be6025f0d2be9f1b859',
    'dip_common.py': 'b14b37baaaad80f80e40e84634212b9e0b5f73d5b236625d4d46ba33240cdc43',   # read as text (K-Q1)
}
INPUT_PINS = {
    'results/pl_P_run.json': 'df9dbffba6df22ab21405b980d3847c22bf14f2c78ed142a56dec60726d6931e',
    'results/pbm_curve_LRT.json': '835588f39b1798a922c7418e7bc9192a5382f1c642f1f1a8a49c9a92c4b34990',
    'results/mp_run.json': '057586de1be43d50175088250b166cc6a07283cc9ac82d6dc015781d90d8991d',
    'results/pbm_plane_12_19.json': '52134e75e4b2cc33e60c994a7177132e8e4ef89a8298164fea7bb617f9185925',
    'results/dt4_job_T4C_central.json': 'fb2b17edb5e1211f3769154d6f484042913c2402cb590d8c21f1fc91e61bce95',
    'results/pl_Q_run.json': '5f1a9738e531ed16a2eec46741c393e1cfffdc5736a0e9c981b0aedae1246154',
    'results/bau_sign_run_run1.json': 'f7aa7064ab284dde56ff42a79890525230159e7379b0c320c1bd22d57f4a3636',
    'results/dip_run.json': '78a64d1a6f8032e622e37e7a761008012063d4d6755d7c74e74a76639d9c1da4',
    'results/ld_run_run3.json': 'b3b7beb0bbb787b2b4cc813e79f95b5ae320b3fcc27e57a25c82f203c9a955e1',
}
DRY = os.environ.get('PQ_DRY') == '1'
OUT = DRYDIR if DRY else RESULTS
# development switches, honoured in dry runs only (protocol rule 5: blind plumbing before the freeze):
#   PQ_DEV_P=1  -> P' pipeline on the composite content at Mbar_Pl-scaled k_tr (P's known setting)
#   PQ_DEV_QL=1 -> Q-Lambda pipeline on LD's content (ld_run.SC_LD) instead of MENU-LR
DEV_P = os.environ.get('PQ_DEV_P') == '1'
DEV_QL = os.environ.get('PQ_DEV_QL') == '1'

# ----------------------------------------------------------------------------------------------------------------
# 1. declared numbers (protocol sections 0.3, 1 and 2)
# ----------------------------------------------------------------------------------------------------------------
PI = math.pi
RT4PI = math.sqrt(4 * PI)
MPL = 1.2209e19
KTR_C, KTR_A, KTR_B = MPL, math.sqrt(0.3) * MPL, math.sqrt(1.5) * MPL
MT_IN, SMT = 172.57, 0.29
MH_T, SMH = 125.20, 0.11
MNU = 0.050
LAMBDA_MENU = 1.352709035781532e15
BAU_MR, BAU_W, FMAX = 4.517989547496192e13, 1.1815567500730402e14, 1.588199082971082
MENU_LR = [('1', '2', '2', 1), ('15', '2', '2', 1), ('6', '1', '1', 2), ('10', '1', '3', 1), ('10', '3', '1', 1)]
P_GAUGE_G1 = (31.42222405840378, 3.0929214230050412, 43.88187584822378)
P_YUK_CEN = (0.4246601227306459, 0.42663096604331774, 0.6292214946283816)
P_YUK_G0 = [(0.43, 0.43, 0.62), (0.42, 0.42, 0.50), (0.44, 0.45, 0.75), (0.45, 0.46, 1.00)]
CAP_P, CAP_Q = 4, 3
F_REF = 1.2
F_LAMBDA_TRY = (1.4, 1.2, 1.6, 2.0)
QL_HALVINGS = 6

# ----------------------------------------------------------------------------------------------------------------
# 2. logging, hashes, start-up, records
# ----------------------------------------------------------------------------------------------------------------
def say(*a):
    print(' '.join(str(x) for x in a), flush=True)


def hdr(s):
    say('=' * 118)
    say(s)


class _Tee:
    def __init__(self, stream, fh):
        self._stream, self._fh = stream, fh

    def write(self, s):
        self._stream.write(s)
        self._fh.write(s)
        return len(s)

    def flush(self):
        self._stream.flush()
        self._fh.flush()

    def isatty(self):
        return False

    def __getattr__(self, k):
        return getattr(self._stream, k)


def abort(msg, code=2):
    say('ABORT: ' + msg)
    sys.exit(code)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def prefix_hash():
    """(sha256 of the raw bytes up to and including the marker, number of marker occurrences); (None, n) if the
    protocol file is missing (n = -1) or the marker is not unique."""
    if not PROTO.exists():
        return None, -1
    data = PROTO.read_bytes()
    n = data.count(MARKER)
    if n != 1:
        return None, n
    return hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest(), n


def guard_mode():
    if DRY:
        if OUT.resolve() == RESULTS.resolve():
            abort('PQ_DRY=1 must not write into SR/results', 5)
        return
    if DEV_P or DEV_QL:
        abort('a real run refuses the development switches PQ_DEV_P / PQ_DEV_QL', 5)
    if EXPECTED_SHA == 'TO_BE_FROZEN':
        abort('EXPECTED_SHA is TO_BE_FROZEN: the protocol is not frozen; only dry runs (PQ_DRY=1) are allowed', 5)


def out_path(name):
    p = (OUT / name).resolve()
    if p.parent != OUT.resolve():
        abort('refusing to write outside %s: %s' % (OUT, p), 5)
    if DRY and p.parent == RESULTS.resolve():
        abort('a dry run must not write into SR/results', 5)
    return p


def startup(name, script_file):
    guard_mode()
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument('--run', type=int, default=1)
    args, _ = ap.parse_known_args(sys.argv[1:])
    run = int(args.run)
    OUT.mkdir(parents=True, exist_ok=True)
    log_path = out_path('pq_%s_run%d_output.txt' % (name, run))
    if log_path.exists():
        abort('%s exists; failed runs are kept: rerun with a new --run N' % log_path, 3)
    fh = open(log_path, 'w', encoding='ascii', errors='backslashreplace', newline='\n', buffering=1)
    sys.stdout = _Tee(sys.stdout, fh)
    sys.stderr = _Tee(sys.stderr, fh)
    hdr("Tests P' / Q-Lambda -- pq_%s -- run %d -- started %s%s" % (name, run, time.strftime('%Y-%m-%d %H:%M:%S'),
                                                                   ' -- DRY RUN (pre-freeze)' if DRY else ''))
    say('log: %s' % log_path)
    say('python %s (%s) numpy %s scipy %s ; platform %s' % (platform.python_version(), sys.executable, np.__version__,
                                                           scipy.__version__, platform.platform()))
    say('development switches (dry runs only): PQ_DEV_P %s, PQ_DEV_QL %s' % (DEV_P, DEV_QL))
    h, nmark = prefix_hash()
    say('protocol %s: %s' % (PROTO.name, 'missing' if nmark == -1 else 'marker occurrences %d' % nmark))
    say('frozen_prefix_sha256 = %s ; EXPECTED_SHA = %s' % (h, EXPECTED_SHA))
    prefix_ok = bool(h is not None and EXPECTED_SHA != 'TO_BE_FROZEN' and h == EXPECTED_SHA)
    say('frozen_prefix_check = %s' % ('PASS' if prefix_ok else ('NOT FROZEN (dry run)' if DRY else 'FAIL')))
    if not prefix_ok and not DRY:
        abort('frozen prefix hash differs from EXPECTED_SHA (K-0)', 2)
    pins, ok_pins = {}, True
    for f, exp in PINS.items():
        got = sha_file(HERE / f)
        pins[f] = dict(sha256=got, expected=exp, ok=bool(got == exp))
        ok_pins &= (got == exp)
        say('%-16s sha256 = %s -> %s' % (f, got, 'PASS' if got == exp else 'FAIL'))
    inputs = {}
    for f, exp in INPUT_PINS.items():
        p = SR / f
        got = sha_file(p) if p.exists() else None
        inputs[f] = dict(sha256=got, expected=exp, ok=bool(got == exp))
        ok_pins &= (got == exp)
        say('%-34s sha256 = %s -> %s' % (f, got, 'PASS' if got == exp else 'FAIL'))
    if not ok_pins:
        abort('a pinned module or input record differs (K-0)', 3)
    shas = {}
    for f in (pathlib.Path(script_file).resolve(), pathlib.Path(__file__).resolve()):
        shas[f.name] = sha_file(f)
        say('source_sha256 %s = %s' % (f.name, shas[f.name]))
    rb = dict(upper_start_is_pl_upper_start=bool(E.upper_start is C.pl_upper_start),
              run_point_is_record_only=bool(C.run_point is run_point_rec), ld_restored=bool(L.restored_ok()))
    say('rebindings: %s' % rb)
    if not all(rb.values()):
        abort('rebinding state is not as declared', 3)
    return dict(name=name, run=run, log_path=str(log_path), prefix=h, prefix_ok=prefix_ok, pins=pins, inputs=inputs,
                pins_ok=bool(ok_pins), source_sha256=shas, rebindings=rb, t0=time.time())


def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return _jsonable(o.tolist())
    if isinstance(o, (bool, np.bool_)):
        return bool(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, E.Trajectory):
        return 'trajectory'
    return o


def save(ctx, name, obj):
    rec = dict(obj)
    rec.update(run=ctx['run'], frozen_prefix_sha256=ctx['prefix'], expected_sha=EXPECTED_SHA, dry_run=DRY,
               pins=ctx['pins'], inputs=ctx['inputs'], source_sha256=ctx['source_sha256'],
               elapsed_s=round(time.time() - ctx['t0'], 1), written=time.strftime('%Y-%m-%d %H:%M:%S'))
    txt = json.dumps(_jsonable(rec), indent=1, default=E.json_default)
    p_run = out_path('pq_%s_run%d.json' % (name, ctx['run']))
    if p_run.exists():
        abort('%s exists; records of a run number are never overwritten' % p_run, 3)
    p_run.write_bytes(txt.encode('ascii', 'backslashreplace'))
    out_path('pq_%s.json' % name).write_bytes(txt.encode('ascii', 'backslashreplace'))
    say('JSON written: %s, %s' % (p_run.name, 'pq_%s.json' % name))


def load_json(rel):
    return json.loads((SR / rel).read_text(encoding='utf-8'))


# ----------------------------------------------------------------------------------------------------------------
# 3. R5: the record-only run_point wrapper
# ----------------------------------------------------------------------------------------------------------------
_ORIG_RUN_POINT = C.run_point
LAST_ERR = dict(msg=None, count=0)


def run_point_rec(u, cfg):
    try:
        return _ORIG_RUN_POINT(u, cfg)
    except Exception as ex:
        LAST_ERR['msg'] = ('%s: %s' % (type(ex).__name__, ex))[:240]
        LAST_ERR['count'] += 1
        raise


C.run_point = run_point_rec


# ----------------------------------------------------------------------------------------------------------------
# 4. shared point records
# ----------------------------------------------------------------------------------------------------------------
def cons_abd(cons):
    return bool(cons['a'] and cons['b'] and cons['d'])


def point_record(s, extra=None):
    """A JSON-able record of a solved point (P- or Q-mode)."""
    pt = s['point']; d = pt['diag']; tr = pt['tr']
    cons = M.consistency(s, {})
    yk, yR = pt['y_ktr'], pt['y_mR']
    yps = list(tr.yps_m)
    lam_s, lam_hs = float(yps[8]), float(yps[7])
    gR_m = float(yR[2])
    rec = dict(ok=bool(s['ok']), u=[float(v) for v in s['u']], max_res=float(np.nanmax(np.abs(s['res']))),
               Mh=float(pt['Mh']), Mt=float(pt['Mt']), Mt_in=float(pt['cfg']['Mt_in']), mR=float(pt['mR']),
               Lambda=float(pt['Lambda']), g=float(pt['g']), k_tr=float(pt['cfg']['k_tr']),
               y_ktr=[float(v) for v in yk], y_mR=[float(v) for v in yR], yps_m=[float(v) for v in yps],
               lam_match=float(tr.lam_match), lam_Mt=float(pt['lam_Mt']), yt_Mt=float(pt['yt_Mt']),
               betacond=float(pt['betacond']), n_cond=float(pt['n_cond']), n_scale=pt['n_scale'],
               mnu=float(pt['mnu']), M_N=float(d['neutrino']['M_N']),
               schur_ratio=(lam_hs * lam_hs / lam_s / abs(tr.lam_match)) if (lam_s != 0 and tr.lam_match != 0) else None,
               consistency=dict((k, v) for k, v in cons.items()), abd=cons_abd(cons),
               PS_min_lam_h=float(d['PS_min_lam_h']), PS_bounded=bool(d['PS_bounded']),
               SM_zero_crossings_GeV=d['SM_lambda_zero_crossings_GeV'], nfev=s.get('nfev'),
               Mt_iterations=s.get('Mt_iterations'))
    if extra:
        rec.update(extra)
    return rec


# ----------------------------------------------------------------------------------------------------------------
# 5. Test P' (protocol section 1)
# ----------------------------------------------------------------------------------------------------------------
P_VARIANTS = [
    ('W1a', 'LRT', dict(k_tr=KTR_A)), ('W1b', 'LRT', dict(k_tr=KTR_B)),
    ('W2', 'LRT', dict(ps_gl=1)), ('W3a', 'LRT', dict(match_c=1.0 / 3.0)), ('W3b', 'LRT', dict(match_c=3.0)),
    ('W4', 'LRT', dict(v3=True)), ('W5', 'LRT', dict(sm_loops=3)),
    ('W6a', 'LRT', dict(alphas=0.1171)), ('W6b', 'LRT', dict(alphas=0.1189)),
    ('W7a', 'LRT', dict(dlam=+0.00030, dyt=+0.00050)), ('W7b', 'LRT', dict(dlam=-0.00030, dyt=-0.00050)),
    ('W8', 'LRT', dict(mnu_target=0.058)),
    ('W9a', 'LRT', dict(pl_q_ktr=(0.003, 0.003, 0.003))), ('W9b', 'LRT', dict(pl_q_ktr=(-0.003, -0.003, -0.003))),
    ('W10', 'LR0', {}), ('W11', 'LR', {}),
    ('W13a', 'LRT', dict(Mt_in=MT_IN + 0.29)), ('W13b', 'LRT', dict(Mt_in=MT_IN - 0.29)),
]
_GAUGE_CACHE = {}


def p_content(content):
    """The content actually used (dry-run development switch PQ_DEV_P maps every content to 'composite')."""
    return 'composite' if (DRY and DEV_P) else content


def p_ktr(k):
    """The k_tr actually used (PQ_DEV_P scales the M_Pl-based scales down to Mbar_Pl, P's setting)."""
    return k * (E.MPL_RED / MPL) if (DRY and DEV_P) else k


def content_gauge(content):
    if content not in _GAUGE_CACHE:
        u, _ = M.content_guess(content, log=lambda *a: None)
        _GAUGE_CACHE[content] = tuple(float(v) for v in u[:3])
    return _GAUGE_CACHE[content]


def p_guesses(content):
    """Protocol 1.2: G1 (anchor gauge + P's central Yukawas), G2-G5 (anchor gauge + P's four triples), G6 (the content's
    own gauge guess + P's central Yukawas)."""
    out = [np.array(list(P_GAUGE_G1) + list(P_YUK_CEN), float)]
    out += [np.array(list(P_GAUGE_G1) + list(y), float) for y in P_YUK_G0]
    out.append(np.array(list(content_gauge(content)) + list(P_YUK_CEN), float))
    return out


def p_cfg(k_tr=KTR_C, n_target=1.0, Mt_in=MT_IN, **kw):
    c = C.cfg_pl(k_tr=k_tr, n_target=float(n_target), **kw)
    c['Mt_in'] = float(Mt_in)
    return c


def p_solve(content, cfg, guesses):
    """Every guess is tried; distinct solved roots are recorded; the selected root is the first consistent one ((a),
    (b) and (d)), else the first solved one (protocol 1.2)."""
    roots, fails = [], []
    with J.swap_content(M.CONTENTS[content]):
        for i, g in enumerate(guesses):
            LAST_ERR['msg'] = None
            s = C.solve(cfg, 'P', g)
            if s['ok']:
                if any(np.max(np.abs(np.array(s['u']) - np.array(r['s']['u']))) <= 1e-6 for r in roots):
                    continue
                cons = M.consistency(s, {})
                roots.append(dict(guess=i, s=s, cons=cons))
            else:
                fails.append(dict(guess=i, message=s['message'], max_res=float(np.nanmax(np.abs(s['res'])))
                                  if s['res'] is not None else None, last_error=LAST_ERR['msg']))
    sel = next((r for r in roots if cons_abd(r['cons'])), roots[0] if roots else None)
    return dict(selected=sel, roots=roots, fails=fails)


def p_continuity(content, cfg, s):
    """(e): re-solves at the neutrino target x (1 -+ 1e-3) from the central u."""
    lam0 = float(s['point']['tr'].yps_m[8])
    probes = []
    with J.swap_content(M.CONTENTS[content]):
        for fac in (1 - 1e-3, 1 + 1e-3):
            c = dict(cfg); c['mnu_target'] = cfg['mnu_target'] * fac
            s2 = C.solve(c, 'P', s['u'])
            if not s2['ok']:
                probes.append(dict(fac=fac, ok=False, message=s2['message']))
                continue
            lam2 = float(s2['point']['tr'].yps_m[8])
            probes.append(dict(fac=fac, ok=True, dMh=float(s2['point']['Mh'] - s['point']['Mh']), lam_s=lam2,
                               same_sign=bool(np.sign(lam2) == np.sign(lam0))))
    e = all(p['ok'] and abs(p['dMh']) <= 0.1 and p['same_sign'] for p in probes)
    return dict(e=bool(e), probes=probes, lam_s_central=lam0)


def p_decide(central, cen_e, ambiguous, variants):
    """Protocol 1.5. central: point record or None; variants: {label: record or None}."""
    if central is None:
        return 'FAIL', 'no guess solves the central', {}
    cc = central['consistency']
    if not (cc['a'] and cc['b']):
        return 'FAIL', 'the central fails (a) or (b)', {}
    excluded = [k for k, v in variants.items() if v is None or not v['abd']]
    shifts = {k: v['Mh'] - central['Mh'] for k, v in variants.items() if k not in excluded}
    dth = max((abs(x) for x in shifts.values()), default=float('nan'))
    info = dict(excluded=excluded, shifts=shifts, Delta_th=dth)
    reasons = []
    if not cc['d']:
        reasons.append('the central fails (d)')
    if not cen_e:
        reasons.append('the central fails (e)')
    if ambiguous:
        reasons.append('root ambiguity')
    if len(excluded) > CAP_P:
        reasons.append('cap exceeded (%d of %d excluded)' % (len(excluded), len(variants)))
    if reasons:
        return 'INCONCLUSIVE', '; '.join(reasons), info
    dev = abs(central['Mh'] - MH_T)
    bound = 2 * SMH + dth
    info.update(deviation=dev, bound=bound)
    if not np.isfinite(dth):
        return 'INCONCLUSIVE', 'Delta_th not finite', info
    if dev > bound:
        return 'FAIL', 'deviation %.3f > bound %.3f' % (dev, bound), info
    if dth > 5.0:
        return 'INCONCLUSIVE', 'deviation %.3f <= bound %.3f but Delta_th = %.3f > 5 GeV' % (dev, bound, dth), info
    return 'PASS-' + ('SHARP' if dth <= 1.0 else 'WEAK'), 'deviation %.3f <= bound %.3f' % (dev, bound), info


def sm_lambda_zero(k, Mt=MT_IN, loops=2):
    """S-SM (P'): M_h with lambda(k) = 0 in the SM at M_t (P's S2 with k)."""
    return brentq(lambda Mh: C.sm_couplings_at(Mt, Mh, E.INPUTS['alphas'], E.INPUTS['MW'], k, loops=loops)[4],
                  110.0, 160.0, xtol=1e-9)


# ----------------------------------------------------------------------------------------------------------------
# 6. Test Q-Lambda (protocol section 2)
# ----------------------------------------------------------------------------------------------------------------
def menu_lr_from_dip():
    """K-Q1: the MENU_LR line of dip_common.py, read as text (dip_common is not imported)."""
    for line in (HERE / 'dip_common.py').read_text(encoding='utf-8').splitlines():
        if line.startswith('MENU_LR = '):
            return ast.literal_eval(line.split('=', 1)[1].strip())
    return None


QL_SCALARS = list(L.SC_LD) if (DRY and DEV_QL) else MENU_LR


@contextlib.contextmanager
def ql_mode(eps=1.0, scalars=None):
    sc = QL_SCALARS if scalars is None else scalars
    with L.ld_mode('P', eps=eps, scalars=sc) as new:
        if E.CONTENTS['composite']['scalars'] != sc:
            raise RuntimeError('ld_mode did not install the declared content')
        yield new


def ql_point(u, cfg):
    """The Q-Lambda point function: k_tr = Lambda (or a declared variant), and f(m_R) reported in the m_nu slot."""
    c = dict(cfg)
    mode = c.get('ql_ktr', 'Lambda')
    if mode == 'Lambda':
        c['k_tr'] = math.exp(u[0] + u[1])
    elif mode == 'Lambda_x':
        c['k_tr'] = math.exp(u[0] + u[1]) * float(c['ql_ktr_factor'])
    elif mode != 'fixed':
        raise ValueError('ql_ktr must be Lambda, Lambda_x or fixed')
    r = C.run_point(u, c)
    tr = r['tr']
    f_def = float(tr.v3['f_used']) if tr.v3 is not None else float(r['y_mR'][5])
    r['mnu_engine'] = r['mnu']
    r['f_def'] = f_def
    r['mnu'] = f_def
    r['k_tr_used'] = c['k_tr']
    return r


def ql_cfg(f3, ktr='Lambda', ktr_factor=None, k_tr=None, **kw):
    c = C.cfg_pl(n_target=1.0, mnu_target=float(f3), **kw)
    c['ql_ktr'] = ktr
    if ktr_factor is not None:
        c['ql_ktr_factor'] = float(ktr_factor)
    if k_tr is not None:
        c['k_tr'] = float(k_tr)
    return c


def ql_solve(f3, u0, Mt0, ktr='Lambda', ktr_factor=None, k_tr=None, **kw):
    """Inside ql_mode: C.solve_Q (= ld_run.ld_solve_Q, with the damped fallback) with the point function."""
    c = ql_cfg(f3, ktr=ktr, ktr_factor=ktr_factor, k_tr=k_tr, **kw)
    c['Mt_in'] = float(Mt0)
    LAST_ERR['msg'] = None
    s = C.solve_Q(c, np.asarray(u0, float), point_fn=ql_point)
    s['last_error'] = LAST_ERR['msg']
    return s


def ql_checks(s, f3):
    """K-Q7 per solved point."""
    pt = s['point']; yk = pt['y_ktr']; tr = pt['tr']
    g = yk[0]
    out = dict(beta_identity=abs(6 * yk[3] ** 4 + 2 * yk[4] ** 4 - 3 * g ** 4) / (3 * g ** 4),
               gLgR_ktr=abs(yk[1] - yk[2]), gLgR_match=abs(tr.yps_m[1] - tr.yps_m[2]),
               n_Lambda=abs(yk[4] ** 2 / yk[3] ** 2 - 1.0), f_ratio=abs(pt['f_def'] / f3 - 1.0),
               ktr_Lambda=abs(pt['k_tr_used'] / pt['Lambda'] - 1.0))
    out['ok'] = bool(out['beta_identity'] < 1e-8 and out['gLgR_ktr'] < 1e-12 and out['gLgR_match'] < 1e-12
                     and out['n_Lambda'] < 1e-8 and out['f_ratio'] < 1e-8 and out['ktr_Lambda'] < 1e-12)
    return out


def ql_point_record(s, f3, checks=True):
    pt = s['point']
    extra = dict(f3=float(f3), f_def=float(pt['f_def']), f_Lambda=float(pt['y_ktr'][5]), mnu_engine=float(pt['mnu_engine']),
                 yt_mR=float(pt['y_mR'][3]), yt_over_g_Lambda=float(pt['y_ktr'][3] / pt['y_ktr'][0]),
                 k_tr_used=float(pt['k_tr_used']))
    if checks:
        extra['K_Q7'] = ql_checks(s, f3)
    return point_record(s, extra)


def load_passes():
    """Protocol 2.3: BAU-S run 1 strict passes; the one not P_F-consistent at Lambda_beta = Lambda is excluded."""
    d = load_json('results/bau_sign_run_run1.json')
    R_THR = 6.00 / 6.12
    rows, counts, worst = [], dict(SP_H1=0, SP_H2=0, Ssign=0, V3S=0, V4S=0), 0.0
    for k, j in d['jobs'].items():
        for i, e in enumerate(j['exact']):
            strict = (bool(e.get('accepted')) and e['R_lo'] >= R_THR and e['R_core_lo'] >= R_THR / 2 and not e['DL2']
                      and bool(e.get('hierarchical')) and e['Delta'] <= 10.0)
            if not strict:
                continue
            name, hist = k.split('|')
            if name == 'S' or name.startswith('S-profile'):
                counts['SP_' + hist] += 1
            elif name == 'S-sign':
                counts['Ssign'] += 1
            elif name == 'V3-S':
                counts['V3S'] += 1
            elif name == 'V4-S':
                counts['V4S'] += 1
            worst = max(worst, abs(e['f_top'] - e['M'][2] / BAU_W))
            rows.append(dict(job=k, idx=i, f3=float(e['f_top']), f2=float(e['M'][1] / BAU_W), M=[float(x) for x in e['M']]))
    excl = [r for r in rows if r['job'] == 'V3-S|H2' and r['idx'] == 100]
    kept = [r for r in rows if not (r['job'] == 'V3-S|H2' and r['idx'] == 100)]
    return dict(all=rows, kept=kept, excluded=excl, counts=counts, f_top_vs_M3w=worst)


def distinct_f3(kept):
    vals = sorted(set(round(r['f3'], 6) for r in kept))
    return vals


def ql_initial_guess(scalars=None):
    """Protocol 2.4: gauge from E.gauge_fit(1.5, default) inside ld_mode('P', eps = 0, MENU-LR); y_t = y_nu = (3/8)^(1/4) g.
    Never call inside another ld_mode context (ld_mode does not nest)."""
    with ql_mode(0.0, scalars=scalars):
        x, _ = E.gauge_fit(1.5, E.default_cfg())
    g = math.sqrt(4 * PI / x[2])
    y = (3.0 / 8.0) ** 0.25 * g
    return np.array([x[0], x[1], x[2], y, y, F_LAMBDA_TRY[0]], float)


def ql_advance(f_from, f_to, u, Mt, depth=0, stats=None):
    """Protocol 2.4: solve at f_to from the solution at f_from; on a failure insert the midpoint, halving the gap up to
    QL_HALVINGS times. Returns the solve at f_to or None."""
    if stats is not None:
        stats['solves'] = stats.get('solves', 0) + 1
    s = ql_solve(f_to, u, Mt)
    if s['ok']:
        return s
    if stats is not None:
        stats['failed'] = stats.get('failed', 0) + 1
    if depth >= QL_HALVINGS:
        return None
    f_mid = 0.5 * (f_from + f_to)
    s_mid = ql_advance(f_from, f_mid, u, Mt, depth + 1, stats)
    if s_mid is None:
        return None
    return ql_advance(f_mid, f_to, s_mid['u'], s_mid['point']['Mt'], depth + 1, stats)


def ql_branch(s0, f0, targets, log=say):
    """Natural continuation from the solved point (s0, f0) through the targets (already ordered away from f0).
    Returns (records {f3: rec}, end label or None, the unreached targets, the branch history)."""
    recs, hist = {}, [ql_point_record(s0, f0)]
    u, Mt, fc = s0['u'], s0['point']['Mt'], f0
    for i, ft in enumerate(targets):
        stats = {}
        s = ql_advance(fc, ft, u, Mt, 0, stats)
        if s is None:
            end = ql_end_class(hist)
            log('    branch ends before f_3 = %.6f: %s (last solved f_3 = %.6f); %s' % (ft, end, fc, stats))
            return recs, end, list(targets[i:]), hist
        r = ql_point_record(s, ft)
        recs[ft] = r
        hist.append(r)
        u, Mt, fc = s['u'], s['point']['Mt'], ft
        log('    f_3 = %.6f  M_t = %8.3f  M_h = %9.3f  lam_s = %+.5f  f(Lambda) = %.4f  abd %s  K-Q7 %s  (%d solves)'
            % (ft, r['Mt'], r['Mh'], r['yps_m'][8], r['f_Lambda'], r['abd'], r['K_Q7']['ok'], stats.get('solves', 0)))
    return recs, None, [], hist


def ql_end_class(hist):
    """End classification of a branch from its last solved points (records, newest last)."""
    if not hist:
        return 'NUMERICAL'
    last = hist[-1]
    ls = [h['yps_m'][8] for h in hist[-3:]]
    if abs(ls[-1]) < 1e-3 and len(ls) == 3 and abs(ls[2]) < abs(ls[1]) < abs(ls[0]):
        return 'POLE'
    if last['f_Lambda'] >= RT4PI:
        return 'NONPERT'
    return 'NUMERICAL'


# ----------------------------------------------------------------------------------------------------------------
# 7. controls (protocol section 3)
# ----------------------------------------------------------------------------------------------------------------
def _ctrl(rec, name, ok, detail):
    rec[name] = dict(ok=bool(ok), detail=detail)
    say('  %-6s %s  %s' % (name, 'PASS' if ok else 'FAIL', detail))
    return bool(ok)


def p_controls():
    """K-P1 .. K-P5."""
    hdr("P' controls (K-P1 .. K-P5)")
    rec = {}
    pj = load_json('results/pl_P_run.json')
    # K-P1: P's central (composite, Mbar_Pl) by the new solve path, from P's recorded u and from G2
    cfg = p_cfg(k_tr=E.MPL_RED)
    g2 = np.array(list(P_GAUGE_G1) + list(P_YUK_G0[0]), float)
    r_u = p_solve('composite', cfg, [np.array(pj['central']['u'], float)])
    r_g = p_solve('composite', cfg, [g2])
    mh_u = r_u['selected']['s']['point']['Mh'] if r_u['selected'] else float('nan')
    mh_g = r_g['selected']['s']['point']['Mh'] if r_g['selected'] else float('nan')
    cw8 = p_cfg(k_tr=E.MPL_RED, mnu_target=0.058)
    r_w8 = p_solve('composite', cw8, [np.array(pj['variants']['W8']['u'], float)])
    d_w8 = r_w8['selected']['cons']['d'] if r_w8['selected'] else None
    ok1 = (abs(mh_u - 123.9344) <= 0.01 and abs(mh_g - 123.9344) <= 0.01 and d_w8 is False)
    _ctrl(rec, 'K-P1', ok1, 'M_h from P u %.6f, from G2 %.6f (123.9344 +- 0.01); P W8 re-solved: M_h %s, (d) = %s'
          % (mh_u, mh_g, ('%.4f' % r_w8['selected']['s']['point']['Mh']) if r_w8['selected'] else 'no solve', d_w8))
    # K-P2: P-Q duality in LRT
    an = load_json('results/pbm_curve_LRT.json')
    pts = an['points']
    t4c = load_json('results/dt4_job_T4C_central.json')
    s1 = load_json('results/mp_run.json')['S1'][0]
    pl = load_json('results/pbm_plane_12_19.json')['rows']['19.00']['1.00']
    snap_a = np.array(an['anchor']['snap']['u'], float)
    snap_19 = np.array(pts['19.00']['snap']['u'], float)
    cases = [('i', E.MPL_RED, an['anchor']['n'], an['anchor']['Mt'], an['anchor']['Mh'], [snap_a, snap_19]),
             ('ii', 1.2209e19, t4c['n'], t4c['Mt'], t4c['Mh'], [snap_19, snap_a]),
             ('iii', E.MPL_RED, 1.0, s1['Mt'], s1['Mh'], [snap_a, snap_19]),
             ('iv', 10 ** 19.00, 1.0, pl['Mt'], pl['Mh'], [snap_19, snap_a])]
    ok2, sol_ii = True, None
    for (lab, k, n, Mt, Mh, gs) in cases:
        c = p_cfg(k_tr=k, n_target=n, Mt_in=Mt)
        r = p_solve('LRT', c, gs)
        if r['selected'] is None:
            ok2 = False
            say('    K-P2 (%s): no solve (%s)' % (lab, r['fails'][:1]))
            continue
        pt = r['selected']['s']['point']
        good = abs(pt['Mh'] - Mh) <= 1e-3 and abs(pt['betacond']) < 1e-6
        ok2 &= good
        say('    K-P2 (%s): k_tr %.4e n %.6f Mt_in %.6f -> M_h %.6f (recorded %.6f), betacond %.1e  %s'
            % (lab, k, n, Mt, pt['Mh'], Mh, pt['betacond'], 'ok' if good else 'MISMATCH'))
        if lab == 'ii':
            sol_ii = r['selected']['s']
    _ctrl(rec, 'K-P2', ok2, 'four duality points within 1e-3 GeV and |betacond| < 1e-6')
    # K-P3: parity
    b, bab = E.ps_gauge_coeffs(E.FERMIONS_PS, M.CONTENTS['LRT'])
    dgl = (abs(sol_ii['point']['tr'].yps_m[1] - sol_ii['point']['tr'].yps_m[2]),
           abs(sol_ii['point']['y_ktr'][1] - sol_ii['point']['y_ktr'][2])) if sol_ii is not None else (1.0, 1.0)
    ok3 = bool(np.allclose(b, [-10.0, -2.0, -2.0], atol=1e-12) and max(dgl) < 1e-12)
    _ctrl(rec, 'K-P3', ok3, 'b(LRT) = %s ; |gL - gR| at mu_m %.1e, at k_tr %.1e' % (np.round(b, 12).tolist(), dgl[0], dgl[1]))
    # K-P4: SM reference lambda(1.22e19) = 0
    mh_sm = sm_lambda_zero(E.MPL)
    _ctrl(rec, 'K-P4', abs(mh_sm - 128.7705) <= 0.01, 'SM lambda(1.22e19) = 0: M_h = %.6f (128.7705 +- 0.01)' % mh_sm)
    # K-P5: root census at K-P1
    allg = [np.array(pj['central']['u'], float)] + p_guesses('composite')
    r5 = p_solve('composite', cfg, allg)
    _ctrl(rec, 'K-P5', len(r5['roots']) == 1, '%d distinct root(s) from %d guesses (%d unsolved)'
          % (len(r5['roots']), len(allg), len(r5['fails'])))
    rec['ok'] = all(v['ok'] for k, v in rec.items() if k.startswith('K-'))
    return rec


def sm_run(Mt, Mh, mu_end, loops):
    """Port of the S1 scratch s1_checks.run_sm (Buttazzo couplings at M_t, SM RGEs to mu_end; DOP853)."""
    c = E.buttazzo_couplings(Mt, Mh, E.INPUTS['alphas'], E.INPUTS['MW'])
    y0 = [c['g1'], c['g2'], c['g3'], c['yt'], c['lam']]
    sol = solve_ivp(lambda t, y: E.sm_rhs(t, y, loops=loops), (math.log(Mt), math.log(mu_end)), y0,
                    rtol=1e-10, atol=1e-12, method='DOP853')
    y = sol.y[:, -1]
    return y, E.sm_rhs(math.log(mu_end), y, loops=loops)[4]


def sm_mpp(mu, loops=2):
    """lambda = beta_lambda = 0 at mu in the SM: (M_t, M_h, fsolve flag) (port of s1_checks section D)."""
    def lb(v):
        yv, dv = sm_run(v[0], v[1], mu, loops)
        return [yv[4], dv]
    sol, info, ier, msg = fsolve(lb, [171.0, 127.0], full_output=True, xtol=1e-12)
    return float(sol[0]), float(sol[1]), int(ier)


def q_controls():
    """K-Q1 .. K-Q6 (K-Q7 is checked per point in the run)."""
    hdr('Q-Lambda controls (K-Q1 .. K-Q6)')
    rec = {}
    # K-Q1: content and carrier inside ld_mode('P', MENU-LR)
    dipm = menu_lr_from_dip()
    with ql_mode(1.0, scalars=MENU_LR) as new:
        b, bab = new['b'], new['bab']
        car = all(new[k] == E.CONTENTS['general'][k] for k in ('cW', 'c4s', 'cRs', 'a44', 'a4R', 'aRR', 'hRR', 's_rep'))
        lr = bool(abs(bab[1][1] - bab[2][2]) < 1e-12 and abs(bab[1][0] - bab[2][0]) < 1e-12
                  and abs(bab[0][1] - bab[0][2]) < 1e-12 and abs(bab[1][2] - bab[2][1]) < 1e-12)
        inst = E.CONTENTS['composite']['scalars'] == MENU_LR
    rest = L.restored_ok()
    ok1 = bool(np.allclose(b, [4.0 / 3.0, 26.0 / 3.0, 26.0 / 3.0], atol=1e-12) and lr and car and inst
               and dipm == MENU_LR and rest)
    _ctrl(rec, 'K-Q1', ok1, 'b = %s ; bab L-R symmetric %s ; carrier = general %s ; MENU_LR == dip_common %s ; '
          'installed %s ; restored %s' % (np.round(b, 10).tolist(), lr, car, dipm == MENU_LR, inst, rest))
    # K-Q2: the legs
    y = [0.58, 0.56, 0.56, 0.47, 0.47, 1.1, 0.01, 0.02, 0.03]
    with ql_mode(1.0, scalars=MENU_LR):
        P = E.ps_params(E.default_cfg(), True, True)
        out, base = L.ld_rhs(0.0, y, P), L.ORIG['ps_rhs'](0.0, y, P)
        K, F = E.K1, y[5] ** 2
        inc = ((out[3] - base[3]) / (K * y[3] * F), (out[4] - base[4]) / (K * y[4] * F), (out[5] - base[5]) / (K * y[5] * F))
        dln = abs(out[3] / y[3] - out[4] / y[4]) / abs(out[3] / y[3])
    with ql_mode(0.0, scalars=MENU_LR):
        P0 = E.ps_params(E.default_cfg(), True, True)
        d0 = max(abs(a - b_) for a, b_ in zip(L.ld_rhs(0.0, y, P0), L.ORIG['ps_rhs'](0.0, y, P0)))
    ok2 = bool(np.allclose(inc, (7.5, 7.0, 4.5), atol=1e-9) and dln < 1e-12 and d0 == 0.0)
    _ctrl(rec, 'K-Q2', ok2, 'increments %s (7.5, 7.0, 4.5) ; |dln y_t - dln y_nu| rel %.1e at y_t = y_nu ; eps = 0 '
          'max diff %.1e' % (np.round(inc, 12).tolist(), dln, d0))
    # K-Q3: plumbing at LD's recorded legs-off S1 point
    s1 = load_json('results/ld_run_run3.json')['records']['S1-legs-off']
    u = np.array(s1['u'], float)
    with L.ld_mode('P', eps=0.0):
        cfg = C.cfg_pl(n_target=float(s1['n']))
        cfg['Mt_in'] = float(s1['Mt'])
        r = C.run_point(u, cfg)
        res_m, _ = C.residual(u, cfg, 'Q')
        f3 = float(r['tr'].v3['f_used']) if r['tr'].v3 is not None else float(r['y_mR'][5])
        cf = dict(cfg); cf['mnu_target'] = f3; cf['ql_ktr'] = 'fixed'
        res_f, rf = C.residual(u, cf, 'Q', point_fn=ql_point)
    ok3 = bool(abs(r['Mt'] - 178.8429) <= 1e-3 and abs(res_f[5]) < 1e-12 and np.max(np.abs(res_f[:5] - res_m[:5])) < 1e-12)
    _ctrl(rec, 'K-Q3', ok3, 'M_t %.6f (178.8429 +- 1e-3) ; f-mode residual[5] %.1e ; max |res_f[:5] - res_m[:5]| %.1e'
          % (r['Mt'], res_f[5], np.max(np.abs(res_f[:5] - res_m[:5]))))
    # K-Q4: the zero-length upward run (start state only); ld_mode contexts are never nested
    x = ql_initial_guess(scalars=MENU_LR)
    with ql_mode(1.0, scalars=MENU_LR):
        c = C.cfg_pl(k_tr=math.exp(x[0] + x[1]))
        c['pl_yuk_L'] = (x[3], x[4], x[5])
        tk, yk, up = C.pl_upper_start(np.array(x[:3]), None, c)
        g = math.sqrt(4 * PI / x[2])
        dz = max(abs(yk[0] - g), abs(yk[1] - g), abs(yk[2] - g), abs(yk[3] - x[3]), abs(yk[4] - x[4]), abs(yk[5] - x[5]))
        q0 = max(abs(v) for v in yk[6:9])
    ok4 = bool(abs(tk - (x[0] + x[1])) < 1e-12 and dz < 1e-14 and q0 == 0.0)
    _ctrl(rec, 'K-Q4', ok4, 't_k - t_Lambda %.1e ; max |y(k_tr) - y(Lambda)| %.1e ; quartics %.1e' % (tk - x[0] - x[1], dz, q0))
    # K-Q5: SM calibration
    mt, mh, ier = sm_mpp(1.3527e15, 2)
    _ctrl(rec, 'K-Q5', abs(mt - 164.21) <= 0.02 and abs(mh - 112.75) <= 0.02 and ier == 1,
          'SM lambda = beta = 0 at 1.3527e15 (2 loops): (%.4f, %.4f) ; (164.21, 112.75) +- 0.02' % (mt, mh))
    # K-Q6: pass extraction
    ps = load_passes()
    cnt = ps['counts']
    ok6 = bool(cnt == dict(SP_H1=30, SP_H2=106, Ssign=15, V3S=14, V4S=0) and ps['f_top_vs_M3w'] <= 1e-12
               and len(ps['excluded']) == 1 and abs(ps['excluded'][0]['f3'] - 0.43389) < 1e-4 and len(ps['kept']) == 164)
    _ctrl(rec, 'K-Q6', ok6, 'counts %s ; max |f_top - M3/w| %.1e ; excluded %s ; kept %d ; distinct f_3 %d in [%.5f, %.5f]'
          % (cnt, ps['f_top_vs_M3w'], [(e['job'], e['idx'], round(e['f3'], 5)) for e in ps['excluded']], len(ps['kept']),
             len(distinct_f3(ps['kept'])), min(r['f3'] for r in ps['kept']), max(r['f3'] for r in ps['kept'])))
    rec['ok'] = all(v['ok'] for k, v in rec.items() if k.startswith('K-'))
    return rec
