"""bau_common.py -- shared module of Test BAU (frozen protocol SR/RESULTS_2026-09-29_testBAU_baryogenesis.md).

Nothing runs at import time except the sys.path set-up (vendored numpy/scipy/mpmath first) and the environment pins
(single-threaded BLAS, no bytecode).  bau_controls.py and bau_run.py call startup() first.  Protocol sections in brackets.

  0  paths, frozen hash, runtime, logging, JSON, K0                               [0.5]
  1  frozen inputs and declared constants                                          [0.4, 1.6-1.8, 3]
  2  matrices: PDG / CKM, Takagi (double batch, mpmath), mpmath unitaries          [1.1, 1.2, 1.9]
  3  light-neutrino matrices                                                        [1.1, 2]
  4  P-type reconstruction, charts of vt, cancellation measure (double, mpmath)    [1.3, 1.4, 2.4]
  5  heavy basis, washout parameters, CP asymmetries                               [1.5, 1.6]
  6  stage solver, washout integral, kappa tables                                  [1.8, 2.4]
  7  decoherent sequential scheme (exact and fast)                                 [1.8]
  8  cards, evaluators (fast and exact), polish, scan, labels, diagnostics         [2, 3]
"""
import sys
import os
import pathlib

_SCRIPTS = pathlib.Path(__file__).resolve().parent
_DEPS = _SCRIPTS / '_deps'
if str(_DEPS) not in sys.path:
    sys.path.insert(0, str(_DEPS))
if 'numpy' in sys.modules:
    _npf = os.path.normcase(os.path.abspath(str(getattr(sys.modules['numpy'], '__file__', ''))))
    if not _npf.startswith(os.path.normcase(str(_DEPS))):
        raise ImportError('bau_common: numpy imported before the _deps path was set (%s)' % _npf)
ENV_PINS = dict(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
for _k, _v in ENV_PINS.items():
    os.environ[_k] = _v
sys.dont_write_bytecode = True


def _no_power_throttling():
    """Opt this process (only) out of Windows execution-speed power throttling; False if not available."""
    try:
        import ctypes

        class _PPTS(ctypes.Structure):
            _fields_ = [('Version', ctypes.c_ulong), ('ControlMask', ctypes.c_ulong), ('StateMask', ctypes.c_ulong)]
        k = ctypes.windll.kernel32
        k.GetCurrentProcess.restype = ctypes.c_void_p
        k.SetProcessInformation.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, ctypes.c_ulong]
        k.SetProcessInformation.restype = ctypes.c_int
        st = _PPTS(1, 0x1, 0x0)
        return bool(k.SetProcessInformation(k.GetCurrentProcess(), 4, ctypes.byref(st), ctypes.sizeof(st)))
    except Exception:
        return False


POWER_THROTTLING_OFF = _no_power_throttling()

import hashlib  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402
import argparse  # noqa: E402
import itertools  # noqa: E402
import platform  # noqa: E402
import numpy as np  # noqa: E402
import scipy  # noqa: E402
from scipy.integrate import solve_ivp, quad  # noqa: E402
from scipy.special import kv, kve  # noqa: E402
from scipy.optimize import minimize, brentq  # noqa: E402
from scipy.linalg import expm  # noqa: E402
from scipy.interpolate import CubicSpline  # noqa: E402
from scipy.stats import qmc  # noqa: E402
import mpmath as mp  # noqa: E402

PI = math.pi

# ==================================================================================================================
# 0. paths, frozen hash, runtime, logging
# ==================================================================================================================
SCRIPTS = _SCRIPTS
SR = SCRIPTS.parent
REPO = SR.parent
RESULTS = SR / 'results'
PROTO = SR / 'RESULTS_2026-09-29_testBAU_baryogenesis.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_PREFIX_SHA = '2b5fc90aca1f992b857e4c1970a43af24628e2d380ae4958330473521b582e63'
EXPECTED_EXE = __import__("sys").executable
EXPECTED_VERSIONS = dict(python='3.12.14', numpy='2.5.3', scipy='1.18.1', mpmath='1.3.0')
DIP_RUN_JSON = SR / 'results' / 'dip_run.json'
DIP_RUN_SHA = '78a64d1a6f8032e622e37e7a761008012063d4d6755d7c74e74a76639d9c1da4'


def sha256_file(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def protocol_prefix_hash(path=None):
    """sha256 of the raw bytes up to and including the marker (no newline); None if the marker is not unique."""
    data = pathlib.Path(PROTO if path is None else path).read_bytes()
    n = data.count(MARKER)
    if n != 1:
        return None, n
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest(), n


def _under_deps(modfile):
    f = os.path.normcase(os.path.abspath(str(modfile)))
    return f.startswith(os.path.normcase(str(_DEPS)) + os.sep)


def runtime_versions():
    out = {}
    py = platform.python_version()
    exe = os.path.normcase(os.path.normpath(sys.executable))
    out['python'] = dict(version=py, expected=EXPECTED_VERSIONS['python'], ok=(py == EXPECTED_VERSIONS['python']),
                         executable=sys.executable,
                         executable_matches=(exe == os.path.normcase(os.path.normpath(EXPECTED_EXE))))
    for name in ('numpy', 'scipy', 'mpmath'):
        m = sys.modules[name]
        ok = (m.__version__ == EXPECTED_VERSIONS[name]) and _under_deps(m.__file__)
        out[name] = dict(version=m.__version__, expected=EXPECTED_VERSIONS[name], file=m.__file__,
                         from_deps=_under_deps(m.__file__), ok=ok)
    env_ok = all(os.environ.get(k) == v for k, v in ENV_PINS.items())
    out['env'] = dict(version=' '.join('%s=%s' % (k, os.environ.get(k)) for k in ENV_PINS), expected='all 1',
                      ok=env_ok, file='environment')
    out['pass'] = all(v['ok'] for v in out.values() if isinstance(v, dict))
    return out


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


def say(*a):
    print(*a, flush=True)


def hdr(title):
    say('\n' + '=' * 118 + '\n' + title + '\n' + '=' * 118)


def abort(msg, code=2):
    say('ABORT: ' + msg)
    sys.stdout.flush()
    sys.exit(code)


def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, set, frozenset)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        if np.iscomplexobj(o):
            return {'re': _jsonable(o.real.tolist()), 'im': _jsonable(o.imag.tolist())}
        return _jsonable(o.tolist())
    if isinstance(o, (complex, np.complexfloating)):
        return {'re': _jsonable(float(o.real)), 'im': _jsonable(float(o.imag))}
    if isinstance(o, np.floating):
        return _jsonable(float(o))
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, float) and not math.isfinite(o):
        return str(o)
    if isinstance(o, (bool, int, float, str)) or o is None:
        return o
    return str(o)


def write_json(name, run, obj):
    rec = dict(obj)
    rec['run'] = int(run)
    rec['frozen_prefix_sha256'] = EXPECTED_PREFIX_SHA
    rec['written'] = time.strftime('%Y-%m-%d %H:%M:%S')
    txt = json.dumps(_jsonable(rec), indent=1)
    paths = [RESULTS / ('bau_%s.json' % name), RESULTS / ('bau_%s_run%d.json' % (name, run))]
    for p in paths:
        p.write_text(txt, encoding='utf-8')
    say('JSON written: %s' % ', '.join(p.name for p in paths))
    return paths


def dip_run():
    return json.loads(DIP_RUN_JSON.read_text(encoding='utf-8'))


def k0_check(log=say):
    """K0: prefix hash and marker; runtime and environment pins; dip_run.json sha256; typed inputs equal to its values."""
    h, n = protocol_prefix_hash()
    pref_ok = (n == 1 and h == EXPECTED_PREFIX_SHA)
    log('K0 prefix: marker occurrences %d ; sha256 %s ; expected %s -> %s' % (n, h, EXPECTED_PREFIX_SHA,
                                                                           'MATCH' if pref_ok else 'MISMATCH'))
    ver = runtime_versions()
    for k, v in ver.items():
        if isinstance(v, dict):
            log('K0 runtime %-7s %s (expected %s) ok=%s %s' % (k, v['version'], v['expected'], v['ok'],
                                                               v.get('file', v.get('executable'))))
    got = sha256_file(DIP_RUN_JSON) if DIP_RUN_JSON.exists() else None
    dip_ok = (got == DIP_RUN_SHA)
    log('K0 dip_run.json sha256 %s -> %s' % (got, 'MATCH' if dip_ok else 'MISMATCH'))
    typed_ok, rows = False, []
    if dip_ok:
        d = dip_run()
        p = d['U_points']['primary']
        b3 = d['B3']['primary']
        st = d['T0']['primary']['NO']['setting']
        pairs = [('U_points.primary.mR', IN['mR'], p['mR']), ('U_points.primary.eta_MZ', IN['eta'], p['eta_MZ']),
                 ('B3.primary.w', IN['w'], b3['w']), ('B3.primary.f_max', IN['fmax'], b3['f_max']),
                 ('B3.primary.cap', IN['cap'], b3['cap']),
                 ('T0.primary.NO.setting.mD[0]', IN['MD'][0], st['mD'][0]),
                 ('T0.primary.NO.setting.mD[1]', IN['MD'][1], st['mD'][1]),
                 ('T0.primary.NO.setting.mD[2]', IN['MD'][2], st['mD'][2]),
                 ('T0.primary.NO.mmin.m_min', K6_TARGET, d['T0']['primary']['NO']['mmin']['m_min'])]
        typed_ok = True
        for name, a, b in pairs:
            rel = abs(a - b) / abs(b)
            ok = rel <= 1e-12
            typed_ok &= ok
            rows.append((name, a, b, rel, ok))
            log('K0 typed %-30s %.16e  dip_run %.16e  rel %.1e %s' % (name, a, b, rel, 'ok' if ok else 'MISMATCH'))
        dv = float(np.max(np.abs(np.abs(ckm()) - np.array(st['VL_abs'], float))))
        typed_ok &= dv <= 1e-12
        log('K0 |V_CKM| from the typed angles vs T0.primary.NO.setting.VL_abs: max |difference| %.1e %s'
            % (dv, 'ok' if dv <= 1e-12 else 'MISMATCH'))
        for order in ('NO', 'IO'):
            osc = d['T0']['primary'][order]['setting']['P']
            keys = [k for k in OSC[order] if k in osc]
            ok_osc = len(keys) == len(OSC[order]) and all(OSC[order][k] == osc[k] for k in keys)
            typed_ok &= ok_osc
            log('K0 NuFIT %s row equal to T0.primary.%s.setting.P: %s' % (order, order, ok_osc))
    ok = pref_ok and ver['pass'] and dip_ok and typed_ok
    log('K0: %s' % ('PASS' if ok else 'FAIL'))
    return {'pass': ok, 'prefix': dict(sha256=h, markers=n, ok=pref_ok), 'versions': ver, 'dip_run_sha': got,
            'typed': rows}


class RunContext:
    def __init__(self, name, run, log_path, k0):
        self.name, self.run, self.log_path, self.k0 = name, run, log_path, k0
        self.t0 = time.time()
        self.record = dict(name=name, run=run, K0=k0)

    def elapsed(self):
        return time.time() - self.t0

    def save(self, extra=None):
        if extra:
            self.record.update(extra)
        self.record['elapsed_s'] = self.elapsed()
        return write_json(self.name, self.run, self.record)


CONTROL_NAMES = ['K%d' % i for i in range(18)]


def require_controls(run):
    p = RESULTS / 'bau_controls.json'
    if not p.exists():
        abort('results/bau_controls.json not found: run bau_controls.py --run %d first' % run)
    rec = json.loads(p.read_text(encoding='utf-8'))
    if rec.get('run') != run:
        abort('bau_controls.json records run %s, not %d' % (rec.get('run'), run))
    if rec.get('frozen_prefix_sha256') != EXPECTED_PREFIX_SHA:
        abort('bau_controls.json was written under another frozen prefix (%s)' % rec.get('frozen_prefix_sha256'))
    ctrl = rec.get('controls', {})
    failed = [k for k in CONTROL_NAMES if ctrl.get(k, {}).get('pass') is not True]
    say('control gate (run %d): all_pass = %s ; failed/missing = %s' % (run, rec.get('all_pass'), failed))
    if rec.get('all_pass') is not True or failed:
        abort('a control failed or is missing: Test BAU: BROKEN')
    return rec


def startup(name, argv=None, gate_controls=None):
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument('--run', type=int, default=1)
    args, _ = ap.parse_known_args(sys.argv[1:] if argv is None else argv)
    run = args.run
    RESULTS.mkdir(exist_ok=True)
    log_path = RESULTS / ('bau_%s_run%d_output.txt' % (name, run))
    if log_path.exists():
        print('ABORT: %s exists; failed runs are kept: rerun with a new --run N' % log_path, flush=True)
        sys.exit(3)
    fh = open(log_path, 'w', encoding='utf-8', newline='\n', buffering=1)
    sys.stdout = _Tee(sys.stdout, fh)
    sys.stderr = _Tee(sys.stderr, fh)
    hdr('Test BAU -- bau_%s.py -- run %d -- started %s' % (name, run, time.strftime('%Y-%m-%d %H:%M:%S')))
    say('log: %s' % log_path)
    say('python %s (%s) ; power throttling of this process off: %s' % (platform.python_version(), sys.executable,
                                                                        POWER_THROTTLING_OFF))
    h, n = protocol_prefix_hash()
    say('frozen_prefix_sha256 = %s (marker occurrences %d)' % (h, n))
    if n != 1 or h != EXPECTED_PREFIX_SHA:
        abort('frozen prefix hash mismatch or marker not unique: expected %s' % EXPECTED_PREFIX_SHA)
    k0 = k0_check(say)
    srcs = [pathlib.Path(sys.argv[0]).resolve(), pathlib.Path(__file__).resolve()]
    shas = {}
    for f in srcs:
        shas[f.name] = sha256_file(f)
        say('source_sha256 %s = %s (recorded)' % (f.name, shas[f.name]))
    say('IMPLEMENTATION CHOICES: ' + ' | '.join(IMPLEMENTATION_CHOICES))
    ctx = RunContext(name, run, log_path, k0)
    ctx.record['source_sha256'] = shas
    if gate_controls is None:
        gate_controls = (name != 'controls')
    if gate_controls:
        if not k0['pass']:
            abort('K0 fails in bau_%s: Test BAU: BROKEN' % name)
        ctx.record['control_gate'] = require_controls(run).get('all_pass')
    return ctx


IMPLEMENTATION_CHOICES = [
    'Takagi via the real 6x6 embedding (numpy eigh in double; mpmath eigsy at dps 40 for exact evaluations)',
    'stage ODEs in the variable Delta = N_N - N_eq with unit sources and an analytic Jacobian (Radau, rtol 1e-8, '
    'atol 1e-16); washout factors from omega(z0, z_end) = int z^3 K1(z)/4 by adaptive quadrature',
    'kappa tables built at start-up (worker pool), stored as asinh(kappa/1e-10): the (K, z0) table interpolated by a '
    'cubic spline in z0 on each log10 K row and linearly in log10 K, the (K, P0) table bilinearly in (log10 K, '
    'log10 P0); not cached across runs',
    'overlap envelope: extremes over the partner washout fractions on a grid (one partner: 401 uniform and 401 '
    'logarithmic points in t down to 1e-9; two partners: 65 + 65 per axis down to 1e-7), refined twice on 33 points '
    'per axis spanning the neighbouring cells; expm(t G) of a coupled washout by eigen-decomposition, checked against '
    'scipy expm at three nodes (1e-10), else scipy expm at every node',
    'a stage ODE that does not report success raises; bau_run.py records the job as failed (sec. 7)',
    'in H1 a stage whose z0 is below 0.01 at every T_start of the band is solved once, at the central z0',
    'Nelder-Mead polish in the unit-cube chart coordinates (Majorana and lepton-quark phases wrapped, others clipped)',
    'bau_run.py runs the card-variant-history jobs in a pool of worker processes; results do not depend on the pool '
    'size or on the completion order',
    'every process opts itself out of Windows execution-speed power throttling (SetProcessInformation, '
    'ProcessPowerThrottling); this changes scheduling only',
]

# ==================================================================================================================
# 1. frozen inputs (sec. 0.4) and declared constants (sec. 1.6-1.8, 3)
# ==================================================================================================================
IN = dict(
    mR=45179895474961.92,
    w=118155675007304.02,
    fmax=1.588199082971082,
    cap=187654734694429.4,
    eta=0.7674424660487358,
    MD=np.array([0.000534035622776648, 0.26028980354231895, 79.82319316226037]),
)
K6_TARGET = 0.0028638883007668712             # eV, dip_run.json T0.primary.NO.mmin.m_min
CKM_PARAMS = dict(s12=0.2250, s23=0.0418, s13=0.00369, delta=1.14)
OSC = dict(
    NO=dict(s12=0.308, s13=0.02215, s23=0.47, delta_deg=212.0, dm21=7.49e-5, dm31=2.513e-3),
    IO=dict(s12=0.308, s13=0.02231, s23=0.55, delta_deg=274.0, dm21=7.49e-5, dm32=-2.484e-3),
)
OSC_NO_3S = dict(s23=(0.435, 0.585), delta_deg=(124.0, 364.0))
ML_MAX = dict(NO=0.023, IO=0.024)          # eV (D2', 2503.14744)
ML_MIN = 1e-7                              # eV
ETA_OBS = 6.12e-10
ETA_FLOOR = 6.00e-10
R_THR = ETA_FLOOR / ETA_OBS                # 0.980392...
CONV = 0.96e-2
V_EW = 174.0
M_STAR = 1.08e-12                          # GeV
T_SPH = 131.7                              # GeV
REG_U, REG_2F = 5e11, 5e8
BAND = 3.0
VT_LO, VT_HI = -14.0, math.log10(5e-10)    # log10 |vt| / GeV
U_EPS = 1e-9
M_WR = IN['mR']                            # W_R mass (DIP carrier M2: M_WR = g_R w/sqrt2 = m_R)
G_R = math.sqrt(2.0) * M_WR / IN['w']
T_G = M_WR / 13.0                          # gauge decoupling of N (on-shell W_R inverse decays)
M_DELTA = (IN['mR'] / 3.0, IN['mR'], 3.0 * IN['mR'])
T_G_BAND = 1.4                             # x/1.4 band on T_g (a factor 2 in the rate moves T_g by < 10 %)
HISTORIES = dict(H1=dict(T_starts=(T_G / T_G_BAND, T_G, T_G * T_G_BAND), T_c=T_G, init='thermal'),
                 H2=dict(T_starts=(1e12,), T_c=1e12, init='zero'),
                 CTRL_ZERO=dict(T_starts=(1e16,), T_c=1e16, init='zero'))      # controls only (K5)
ZMAX_STAGE = 30.0
TAIL_Z, TAIL_M = 3.0, IN['mR'] / 3.0
HIER, HIER_ALT = 3.0, 10.0
HIER_HEAVY = 10.0                          # HIERARCHICAL: ratio to every heavier staged state (referee_protocol_r3 X-2)
OVERLAP_RATIO = 10.0
OVERLAP_C = 30.0                           # ... or M_i/M_j < 30/sqrt(K_ia) (referee_protocol_r2 B-2)
K_OVL = 3.0                                # an entry with own washout K_ia < K_OVL overlaps every lighter staged state
ENV_GRID1 = np.unique(np.concatenate([np.linspace(0.0, 1.0, 401), np.logspace(-9.0, 0.0, 401)]))
ENV_GRID2 = np.unique(np.concatenate([np.linspace(0.0, 1.0, 65), np.logspace(-7.0, 0.0, 65)]))
ENV_REFINE = 33                            # points per axis of each of the two refinement rounds
ENV_OGRID1 = np.unique(np.concatenate([np.linspace(0.0, 1.0, 2001), np.logspace(-9.0, 0.0, 2001)]))
ENV_OGRID2 = np.unique(np.concatenate([np.linspace(0.0, 1.0, 257), np.logspace(-7.0, 0.0, 257)]))
ENV_CHECK_MAX = 1e-6                       # assembled ends vs the sequential and no-washout runs
TUNE, TUNE_ALT = 10.0, 100.0
REL_FRAC = 0.1
DL2_MAX = 1.0
LATE_K = 1e-2
C3 = np.array([[188 / 179, 32 / 179, 32 / 179], [49 / 358, 500 / 537, 142 / 537], [49 / 358, 142 / 537, 500 / 537]])
C2 = np.array([[581 / 589, 104 / 589], [194 / 589, 614 / 589]])          # basis (tau-perp, tau)
S_SCAN = dict(A=20260929000000, B=20260929500000)
S_CTRL = 20260929000

# ==================================================================================================================
# 2. matrices
# ==================================================================================================================


def pdg(t12, t13, t23, delta):
    """Standard (PDG) parametrisation with e^{-i delta} in the (1,3) entry; scalars or numpy arrays (batch)."""
    t12, t13, t23, delta = [np.asarray(a, float) for a in (t12, t13, t23, delta)]
    s12, c12, s13, c13, s23, c23 = np.sin(t12), np.cos(t12), np.sin(t13), np.cos(t13), np.sin(t23), np.cos(t23)
    e = np.exp(-1j * delta)
    ei = np.exp(1j * delta)
    U = np.empty(np.broadcast(t12, t13, t23, delta).shape + (3, 3), complex)
    U[..., 0, 0] = c12 * c13
    U[..., 0, 1] = s12 * c13
    U[..., 0, 2] = s13 * e
    U[..., 1, 0] = -s12 * c23 - c12 * s23 * s13 * ei
    U[..., 1, 1] = c12 * c23 - s12 * s23 * s13 * ei
    U[..., 1, 2] = s23 * c13
    U[..., 2, 0] = s12 * s23 - c12 * c23 * s13 * ei
    U[..., 2, 1] = -c12 * s23 - s12 * c23 * s13 * ei
    U[..., 2, 2] = c23 * c13
    return U


def ckm():
    p = CKM_PARAMS
    return pdg(math.asin(p['s12']), math.asin(p['s13']), math.asin(p['s23']), p['delta'])


def haar_unitary(rng):
    """Haar-random 3x3 unitary (QR of a complex Gaussian with the Mezzadri phase fix)."""
    Z = (rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))) / math.sqrt(2)
    Q, R = np.linalg.qr(Z)
    d = np.diag(R)
    return Q * (d / np.abs(d))[None, :]


def takagi(M):
    """Complex symmetric (..., 3, 3) -> (sigma ascending (..., 3), U (..., 3, 3)), M = U diag(sigma) U^T."""
    X, Y = M.real, M.imag
    H = np.concatenate([np.concatenate([X, Y], axis=-1), np.concatenate([Y, -X], axis=-1)], axis=-2)
    lam, W = np.linalg.eigh(H)
    Wp = W[..., :, 3:]
    return lam[..., 3:], Wp[..., :3, :] + 1j * Wp[..., 3:, :]


def mp_mat(A):
    return mp.matrix([[mp.mpc(complex(A[i][j])) for j in range(len(A[0]))] for i in range(len(A))])


def takagi_mp(Mm):
    """mpmath Takagi of a 3x3 complex symmetric mp.matrix: (list of mpf ascending, mp.matrix U), M = U S U^T."""
    H = mp.zeros(6, 6)
    for i in range(3):
        for j in range(3):
            x, y = mp.re(Mm[i, j]), mp.im(Mm[i, j])
            H[i, j] = x
            H[i, j + 3] = y
            H[i + 3, j] = y
            H[i + 3, j + 3] = -x
    E, Q = mp.eigsy(H)
    idx = sorted(range(6), key=lambda k: E[k])[3:]
    U = mp.matrix(3, 3)
    for c, k in enumerate(idx):
        for r in range(3):
            U[r, c] = mp.mpc(Q[r, k], Q[r + 3, k])
    return [E[k] for k in idx], U


def unitary_mp(V):
    """A unitary built in double, re-orthonormalised at the working precision (modified Gram-Schmidt on the columns)."""
    Q = mp_mat(V)
    n, m = Q.rows, Q.cols
    for j in range(m):
        for k in range(j):
            r = mp.fsum(mp.conj(Q[i, k]) * Q[i, j] for i in range(n))
            for i in range(n):
                Q[i, j] -= r * Q[i, k]
        nrm = mp.sqrt(mp.fsum(abs(Q[i, j]) ** 2 for i in range(n)))
        for i in range(n):
            Q[i, j] /= nrm
    return Q


def dirac_mp(V, D):
    """m_D = V^dag diag(D) V at the working precision, with V re-orthonormalised."""
    Vm = unitary_mp(V)
    return Vm.H * mp.diag([mp.mpf(float(d)) for d in D]) * Vm


def phase_diag(rhoL, sigmaL):
    """diag(e^{i rho_L}, 1, e^{i sigma_L}) for arrays of phases: (..., 3, 3)."""
    rhoL, sigmaL = np.asarray(rhoL, float), np.asarray(sigmaL, float)
    P = np.zeros(np.broadcast(rhoL, sigmaL).shape + (3, 3), complex)
    P[..., 0, 0] = np.exp(1j * rhoL)
    P[..., 1, 1] = 1.0
    P[..., 2, 2] = np.exp(1j * sigmaL)
    return P


# ==================================================================================================================
# 3. light-neutrino matrices
# ==================================================================================================================


def light_masses(order, ml, P):
    """Low-energy masses (..., 3) in eV (NO: m1 lightest; IO: m3 lightest, DIP's construction)."""
    ml = np.asarray(ml, float)
    if order == 'NO':
        return np.stack([ml, np.sqrt(ml ** 2 + P['dm21']), np.sqrt(ml ** 2 + P['dm31'])], axis=-1)
    m2 = np.sqrt(ml ** 2 - P['dm32'])
    return np.stack([np.sqrt(m2 ** 2 - P['dm21']), m2, ml], axis=-1)


def pmns_batch(s23sq, delta, rho, sigma, P):
    U = pdg(np.arcsin(math.sqrt(P['s12'])), np.arcsin(math.sqrt(P['s13'])), np.arcsin(np.sqrt(s23sq)), delta)
    return U @ phase_diag(rho, sigma)


def mhat_batch(order, ml, rho, sigma, s23sq, delta, P, eta):
    """mhat at m_R (GeV) = U diag(m/eta) U^T, U = U_PDG diag(e^{i rho}, 1, e^{i sigma}); also U and masses (eV)."""
    m = light_masses(order, ml, P)
    U = pmns_batch(s23sq, delta, rho, sigma, P)
    mh = np.einsum('...ij,...j,...kj->...ik', U, m * 1e-9 / eta, U)
    return mh, U, m


# ==================================================================================================================
# 4. P-type reconstruction, charts of vt, cancellation measure
# ==================================================================================================================


def roots_batch(sig, vt, w, bits):
    """y (..., 3), existence mask and the cancellation measures c_k = (|vt| r_k + 1/(w r_k))/sigma_k (sec. 1.4)."""
    vt = np.asarray(vt, complex)
    avt = np.abs(vt)
    th = np.angle(vt)
    y = np.zeros(sig.shape, complex)
    cm = np.ones(sig.shape)
    ok = np.ones(sig.shape[:-1], bool)
    for k in range(3):
        s = sig[..., k]
        typeI_only = (avt == 0)
        a = avt ** 2
        b = 2 * avt * np.cos(th) / w - s * s
        c = 1.0 / w ** 2
        disc = b * b - 4 * a * c
        exists = (disc >= 0) & (-b > 0) & ~typeI_only
        with np.errstate(all='ignore'):
            big = (-b + np.sqrt(np.where(exists, disc, 0.0))) / (2 * np.where(a > 0, a, 1.0))
            small = c / (np.where(a > 0, a, 1.0) * np.where(big > 0, big, 1.0))
            r2 = small if bits[k] == 0 else big
            r = np.sqrt(np.where(r2 > 0, r2, 1.0))
            ph = (vt * r + 1.0 / (w * r)) / s
            yk = r * ph / np.abs(ph)
            ck = (avt * r + 1.0 / (w * r)) / s
        yI = 1.0 / (w * s) + 0j
        if bits[k] == 0:
            y[..., k] = np.where(typeI_only, yI, yk)
            cm[..., k] = np.where(typeI_only, 1.0, ck)
            ok &= np.where(typeI_only, True, exists)
        else:
            y[..., k] = yk
            cm[..., k] = ck
            ok &= exists
    return y, ok, cm


def z_takagi_batch(mh, V, D):
    """Z = D^{-1/2} V mhat V^T D^{-1/2} (V may be batched) and its Takagi factorisation (sigma ascending, U_Z)."""
    Dh = np.sqrt(D)
    Z = np.einsum('...ij,...jk,...lk->...il', V, mh, V) / np.outer(Dh, Dh)
    return takagi(Z)


def g_from_takagi(sig, UZ, V, D, vt, w, bits):
    """G (..., 3, 3) = V^T D^1/2 Y D^1/2 V for branch bits; existence mask; cancellation measures."""
    y, ok, cm = roots_batch(sig, vt, w, bits)
    Dh = np.sqrt(D)
    Y = np.einsum('...ij,...j,...kj->...ik', UZ.conj(), y, UZ.conj())
    G = np.einsum('...ji,...jk,...kl->...il', V, np.outer(Dh, Dh) * Y, V)
    return G, ok, cm


def theta_min(sig1, avt, w):
    """Existence window of arg vt: every branch exists iff cos(theta) <= c = w sigma_1^2/(2|vt|) - 1, i.e. theta in
    [theta_min, 2 pi - theta_min] with theta_min = arccos(min(c, 1))."""
    sig1 = np.asarray(sig1, float)
    avt = np.asarray(avt, float)
    with np.errstate(divide='ignore', invalid='ignore'):
        c = np.where(avt > 0, w * sig1 ** 2 / (2 * np.where(avt > 0, avt, 1.0)) - 1.0, 1.0)
    return np.arccos(np.clip(c, -1.0, 1.0))


def vt_chart(kind, sgn, uvt, uth, sig1, w):
    """Charts of vt (sec. 2.4), double precision: (vt, exists, window fraction, |vt| upper limit)."""
    n = len(sig1)
    if kind == 'I':
        return np.zeros(n, complex), np.ones(n, bool), np.ones(n), np.zeros(n)
    if kind == 'R':
        hi = np.full(n, VT_HI)
        if sgn > 0:
            with np.errstate(divide='ignore'):
                hi = np.minimum(hi, np.log10(w * np.asarray(sig1) ** 2 / 4.0 * (1.0 - U_EPS)))
        ex = hi > VT_LO
        uu = np.clip(uvt, 0.0, 1.0 - U_EPS)
        avt = np.where(ex, 10 ** (VT_LO + uu * (np.where(ex, hi, VT_LO + 1) - VT_LO)), 0.0)
        return sgn * avt + 0j, ex, np.ones(n), 10 ** hi
    avt = 10 ** (VT_LO + np.asarray(uvt) * (VT_HI - VT_LO))
    tmin = theta_min(sig1, avt, w)
    uu = np.clip(np.asarray(uth, float), U_EPS, 1 - U_EPS)
    th = tmin + uu * (2 * PI - 2 * tmin)
    return avt * np.exp(1j * th), np.ones(n, bool), 1 - tmin / PI, np.full(n, 10 ** VT_HI)


def _vt_mp(spec, sig1, wm):
    """The charts in mpmath (spec: ('fixed', vt) | ('I',) | ('R', sgn, uvt) | ('C', uvt, uth)); None if absent."""
    kind = spec[0]
    if kind == 'fixed':
        return mp.mpc(complex(spec[1]))
    if kind == 'I':
        return mp.mpc(0)
    if kind == 'R':
        sgn, uvt = spec[1], min(max(float(spec[2]), 0.0), 1 - U_EPS)
        hi = mp.mpf(VT_HI)
        if sgn > 0:
            hi = min(hi, mp.log10(wm * sig1 ** 2 / 4 * (1 - mp.mpf(U_EPS))))
        if hi <= VT_LO:
            return None
        return sgn * mp.power(10, VT_LO + mp.mpf(uvt) * (hi - VT_LO))
    uvt, uth = float(spec[1]), min(max(float(spec[2]), U_EPS), 1 - U_EPS)
    avt = mp.power(10, VT_LO + mp.mpf(uvt) * (VT_HI - VT_LO))
    c = wm * sig1 ** 2 / (2 * avt) - 1
    tmin = mp.acos(c) if c < 1 else mp.mpf(0)
    return avt * mp.expj(tmin + mp.mpf(uth) * (2 * mp.pi - 2 * tmin))


def reconstruct_mp(mh, V, D, spec, w, bits, dps=40):
    """mpmath reconstruction of one point: (G mp.matrix or None, exists, vt used (complex), c_k list)."""
    with mp.workdps(dps):
        Dh = [mp.sqrt(mp.mpf(float(d))) for d in D]
        Vm = unitary_mp(V)
        Mm = mh if isinstance(mh, mp.matrix) else mp_mat(mh)
        Z = Vm * Mm * Vm.T
        for i in range(3):
            for j in range(3):
                Z[i, j] = Z[i, j] / (Dh[i] * Dh[j])
        sig, UZ = takagi_mp(Z)
        wm = mp.mpf(float(w))
        vtm = _vt_mp(spec, sig[0], wm)
        if vtm is None:
            return None, False, 0j, [1.0, 1.0, 1.0]
        vt_used = complex(vtm)
        avt = abs(vtm)
        ys, cs = [], []
        for k in range(3):
            s = sig[k]
            if avt == 0:
                if bits[k] != 0:
                    return None, False, vt_used, [1.0] * 3
                ys.append(1 / (wm * s))
                cs.append(1.0)
                continue
            th = mp.arg(vtm)
            a = avt ** 2
            b = 2 * avt * mp.cos(th) / wm - s * s
            c = 1 / wm ** 2
            disc = b * b - 4 * a * c
            if disc < 0 or -b <= 0:
                return None, False, vt_used, [1.0] * 3
            big = (-b + mp.sqrt(disc)) / (2 * a)
            r2 = c / (a * big) if bits[k] == 0 else big
            r = mp.sqrt(r2)
            ph = (vtm * r + 1 / (wm * r)) / s
            ys.append(r * ph / abs(ph))
            cs.append(float((avt * r + 1 / (wm * r)) / s))
        Y = UZ.conjugate() * mp.diag(ys) * UZ.transpose_conj()
        Gt = mp.matrix(3, 3)
        for i in range(3):
            for j in range(3):
                Gt[i, j] = Dh[i] * Y[i, j] * Dh[j]
        G = Vm.T * Gt * Vm
        return G, True, vt_used, cs


# ==================================================================================================================
# 5. heavy basis, washout parameters, CP asymmetries
# ==================================================================================================================


def heavy_basis_batch(G, mD, w):
    """M (ascending), m_D' = m_D U_M^*, with M_R = w G = U_M diag(M) U_M^T (mD may be batched)."""
    M, UM = takagi(w * G)
    mDp = np.einsum('...ij,...jk->...ik', mD, UM.conj())
    return M, mDp, UM


def heavy_basis_mp(G, V, D, w, dps=40):
    """mpmath heavy basis: (M ascending, m_D' = m_D U_M^* in GeV, G) converted to double; m_D from dirac_mp."""
    with mp.workdps(dps):
        MR = G * mp.mpf(float(w))
        S, UM = takagi_mp(MR)
        mDp = dirac_mp(V, D) * UM.conjugate()
        M = np.array([float(s) for s in S])
        mDp_d = np.array([[complex(mDp[i, j]) for j in range(3)] for i in range(3)])
        Gd = np.array([[complex(G[i, j]) for j in range(3)] for i in range(3)])
        return M, mDp_d, Gd


def xi_reg(x, a):
    """xi(x) with the regulated self-energy factor (sec. 1.6); series for x > 1e4."""
    x = np.asarray(x, float)
    out = np.empty_like(x)
    big = x > 1e4
    xb = x[big]
    out[big] = 1.0 + 5.0 / (9 * xb) + 13.0 / (18 * xb * xb)
    xs = x[~big]
    ar = np.broadcast_to(a, x.shape)[~big]
    rreg1 = (1 - xs) / ((1 - xs) ** 2 + ar ** 2)
    out[~big] = (2.0 / 3.0) * xs * ((1 + xs) * np.log1p(1.0 / xs) - 1.0 - rreg1)
    return out


def eps_parts(h, M, mII=None):
    """(eps^I, eps^II_EFT) [..., i, alpha] in Di Bari's sign: CRV type I over j != i with regulators; the type-II
    vertex in the EFT form (to be multiplied by the Antusch-King factor f(M_Delta^2/M_i^2))."""
    hh = np.einsum('...ai,...aj->...ij', h.conj(), h)
    hii = np.real(np.einsum('...ii->...i', hh))
    e1 = np.zeros(h.shape[:-2] + (3, 3))
    e2 = np.zeros(h.shape[:-2] + (3, 3))
    for i in range(3):
        acc = np.zeros(h.shape[:-2] + (3,))
        for j in range(3):
            if j == i:
                continue
            x = (M[..., j] / M[..., i]) ** 2
            a = hii[..., j] * M[..., j] / (8 * PI * M[..., i])
            xr = xi_reg(x, a)
            rreg = (x - 1) / ((x - 1) ** 2 + a ** 2)
            t1 = np.imag(h[..., :, i].conj() * h[..., :, j] * hh[..., i, j][..., None]) * (xr / np.sqrt(x))[..., None]
            t2 = np.imag(h[..., :, i].conj() * h[..., :, j] * hh[..., j, i][..., None]) * ((2.0 / 3.0) * rreg)[..., None]
            acc = acc + t1 + t2
        e1[..., i, :] = 3.0 / (16 * PI * hii[..., i])[..., None] * acc
        if mII is not None:
            v = np.einsum('...ab,...b->...a', mII, h[..., :, i].conj())
            e2[..., i, :] = (3 * M[..., i] / (16 * PI * V_EW ** 2 * hii[..., i]))[..., None] * \
                np.imag(h[..., :, i].conj() * v)
    return e1, e2


def f_ak(y):
    """Antusch-King type-II vertex factor 2y(1 - y ln(1 + 1/y)) -> 1 for y -> infinity (series for y > 1e4)."""
    y = np.asarray(y, float)
    out = np.empty_like(y)
    big = y > 1e4
    yb = y[big]
    out[big] = 1.0 - 2.0 / (3 * yb) + 1.0 / (2 * yb * yb) - 2.0 / (5 * yb ** 3)
    ys = y[~big]
    out[~big] = 2 * ys * (1 - ys * np.log1p(1.0 / ys))
    return out


def gauge_dilution(h, M):
    """Gamma_Y/(Gamma_Y + Gamma_g) for M_i > M_WR (two-body N -> l W_R, both charges), else 1."""
    hii = np.real(np.einsum('...ai,...ai->...i', h.conj(), h))
    out = np.ones(np.shape(M))
    above = M > M_WR
    if np.any(above):
        r = (M_WR / np.where(above, M, 2 * M_WR)) ** 2
        gy = hii * M / (8 * PI)
        gg = G_R ** 2 * M * (1 - r) ** 2 * (1 + 2 * r) / (32 * PI * r)
        out = np.where(above, gy / (gy + gg), 1.0)
    return out


def eps_total(e1, e2, M, dil, MDelta):
    fac = f_ak((MDelta / M) ** 2) if MDelta is not None else np.ones(np.shape(M))
    return dil[..., :, None] * (e1 + fac[..., :, None] * e2)


def K_batch(mDp, M):
    """K[..., i, alpha] = |m'_D alpha i|^2 / (M_i m_*)."""
    return np.swapaxes(np.abs(mDp) ** 2, -1, -2) / (M[..., :, None] * M_STAR)


# ==================================================================================================================
# 6. stage solver, washout integral, kappa tables
# ==================================================================================================================


def _coef(z, Ki):
    D = Ki * z * kve(1, z) / kve(2, z)
    k1 = kv(1, z)
    return D, 0.25 * Ki * z ** 3 * k1, 0.5 * z * z * k1


def omega(z0, zend=np.inf):
    """int_{z0}^{zend} z^3 K1(z)/4 dz (omega(0, inf) = 3 pi/8)."""
    b = min(zend, 800.0)
    if z0 >= b:
        return 0.0
    pts = [z0] + [p for p in (0.5, 2.0, 5.0, 12.0, 30.0, 80.0) if z0 < p < b] + [b]
    return float(sum(quad(lambda z: 0.25 * z ** 3 * kv(1, z), a, c, epsabs=0.0, epsrel=1e-13, limit=400)[0]
                     for a, c in zip(pts[:-1], pts[1:])))


def z_end_of(Ki, M_i=None):
    """End of a stage (sec. 1.8): max(100, 20/sqrt(K_i)), not beyond sphaleron freeze-out z = M_i/T_sph."""
    ze = max(100.0, 20.0 / math.sqrt(Ki)) if Ki > 0 else 100.0
    if M_i is not None:
        ze = min(ze, M_i / T_SPH)
    return ze


def stage_multi(Ki, z0, init, zend, P0u=(), blocks=()):
    """One stage with unit sources (sec. 1.8): kappa for each uncoupled P0 and the response matrix for each coupled
    block (P0 vector, C), each split into the parts produced while N_N > N_eq (source positive, '_p') and while
    N_N < N_eq (source negative, '_n'), with the stage's own washout; kappa = kappa_p + kappa_n.  Also
    Kw = K_i omega(z0, z_end) (washout factor of P0: exp(-P0 Kw))."""
    P0u = np.asarray(P0u, float)
    nu = len(P0u)
    blk = [(np.asarray(p, float), np.asarray(C, float)) for p, C in blocks]
    Ms = [np.diag(p) @ C for p, C in blk]
    ns = [len(p) for p, _ in blk]
    nb = sum(n * n for n in ns)
    ntot = 1 + 2 * nu + 2 * nb
    Kw = Ki * omega(z0, zend)
    if z0 >= zend or Ki <= 0:
        z = np.zeros(nu)
        zc = [np.zeros((n, n)) for n in ns]
        return dict(kap=z, kap_p=z.copy(), kap_n=z.copy(), Kc=zc, Kc_p=[m.copy() for m in zc],
                    Kc_n=[m.copy() for m in zc], Kw=Kw)
    eyes = [np.eye(n).ravel() for n in ns]
    krons = [np.kron(Mb, np.eye(n)) for Mb, n in zip(Ms, ns)]
    iu_p, iu_n = slice(1, 1 + nu), slice(1 + nu, 1 + 2 * nu)

    def rhs(z, y):
        D, W, src = _coef(z, Ki)
        out = np.empty_like(y)
        out[0] = -D * y[0] + src
        dd = D * y[0]
        dp, dn = max(dd, 0.0), min(dd, 0.0)
        out[iu_p] = dp - P0u * W * y[iu_p]
        out[iu_n] = dn - P0u * W * y[iu_n]
        k = 1 + 2 * nu
        for n, kr, e in zip(ns, krons, eyes):
            out[k:k + n * n] = dp * e - W * (kr @ y[k:k + n * n])
            out[k + n * n:k + 2 * n * n] = dn * e - W * (kr @ y[k + n * n:k + 2 * n * n])
            k += 2 * n * n
        return out

    def jac(z, y):
        D, W, _ = _coef(z, Ki)
        J = np.zeros((ntot, ntot))
        J[0, 0] = -D
        pos = y[0] >= 0
        J[iu_p, 0] = D if pos else 0.0
        J[iu_n, 0] = 0.0 if pos else D
        J[np.arange(1, 1 + 2 * nu), np.arange(1, 1 + 2 * nu)] = -np.concatenate([P0u, P0u]) * W
        k = 1 + 2 * nu
        for n, kr, e in zip(ns, krons, eyes):
            J[k:k + n * n, 0] = D * e if pos else 0.0
            J[k + n * n:k + 2 * n * n, 0] = 0.0 if pos else D * e
            J[k:k + n * n, k:k + n * n] = -W * kr
            J[k + n * n:k + 2 * n * n, k + n * n:k + 2 * n * n] = -W * kr
            k += 2 * n * n
        return J

    y0 = np.zeros(ntot)
    y0[0] = 0.0 if init == 'thermal' else -0.5 * z0 * z0 * kv(2, z0)
    sol = solve_ivp(rhs, (z0, zend), y0, method='Radau', jac=jac, rtol=1e-8, atol=1e-16)
    if not sol.success:
        raise RuntimeError('stage ODE failed (K_i %.6e, z0 %.6e, init %s): %s' % (Ki, z0, init, sol.message))
    yf = sol.y[:, -1]
    kp, kn = yf[iu_p], yf[iu_n]
    k = 1 + 2 * nu
    Kc, Kcp, Kcn = [], [], []
    for n in ns:
        a = yf[k:k + n * n].reshape(n, n)
        b = yf[k + n * n:k + 2 * n * n].reshape(n, n)
        Kcp.append(a)
        Kcn.append(b)
        Kc.append(a + b)
        k += 2 * n * n
    return dict(kap=kp + kn, kap_p=kp, kap_n=kn, Kc=Kc, Kc_p=Kcp, Kc_n=Kcn, Kw=Kw)


def stage_ode(Ki, P0s, eps_list, z0, init, zend=None):
    """Convenience form: (produced N_a = eps_a kappa_a, washout factors exp(-P0_a K omega))."""
    ze = z_end_of(Ki) if zend is None else zend
    s = stage_multi(Ki, z0, init, ze, P0u=P0s)
    P0s = np.asarray(P0s, float)
    return np.asarray(eps_list, float) * s['kap'], np.exp(-P0s * s['Kw'])


TAB_LOGK = np.arange(-6.0, 6.0 + 1e-9, 1.0 / 6.0)
TAB_LOGP = np.arange(-10.0, 0.0 + 1e-9, 0.2)
TAB_Z0 = np.concatenate([[1e-4, 0.03, 0.1, 0.25, 0.5, 0.75], np.arange(1.0, 30.01, 1.0)])
TAB_OMEGA_LZ = np.linspace(-4.0, math.log10(30.0), 401)
KAPPA0 = 1e-10


def table_row(args):
    """One table row: (init, index of log10 K) -> (asinh row over P0 at z0 = 1e-4, asinh row over z0 at P0 = 1)."""
    init, a = args
    K = 10 ** TAB_LOGK[a]
    ze = z_end_of(K)
    s = stage_multi(K, 1e-4, init, ze, P0u=10 ** TAB_LOGP)
    rowP = np.arcsinh(s['kap'] / KAPPA0)
    rowU = np.array([np.arcsinh(stage_multi(K, z0, init, ze, P0u=[1.0])['kap'][0] / KAPPA0) for z0 in TAB_Z0])
    return init, a, rowP, rowU


def omega_table():
    return np.array([math.log(omega(10 ** lz)) for lz in TAB_OMEGA_LZ])


def assemble_tables(rows, om):
    """Tables and their interpolants: (K, P0) arrays; for the unflavoured table a cubic spline in z0 (per log K row);
    for omega a cubic spline of log omega in log10 z0."""
    tabs = {'omega': om, 'omega_cs': CubicSpline(TAB_OMEGA_LZ, om)}
    for init in ('thermal', 'zero'):
        tabs[init] = np.zeros((len(TAB_LOGK), len(TAB_LOGP)))
        tabs[init + '_U'] = np.zeros((len(TAB_LOGK), len(TAB_Z0)))
    for init, a, rowP, rowU in rows:
        tabs[init][a] = rowP
        tabs[init + '_U'][a] = rowU
    for init in ('thermal', 'zero'):
        tabs[init + '_Ucs'] = CubicSpline(TAB_Z0, tabs[init + '_U'].T, axis=0)
    return tabs


def build_tables(pool=None, log=say):
    t0 = time.time()
    tasks = [(init, a) for init in ('thermal', 'zero') for a in range(len(TAB_LOGK))]
    rows = list(pool.map(table_row, tasks)) if pool is not None else [table_row(t) for t in tasks]
    tabs = assemble_tables(rows, omega_table())
    log('kappa tables built ((%d x %d) and (%d x %d) per initial condition; omega on %d nodes) in %.0f s'
        % (len(TAB_LOGK), len(TAB_LOGP), len(TAB_LOGK), len(TAB_Z0), len(TAB_OMEGA_LZ), time.time() - t0))
    return tabs


def _logk_index(K):
    lk = np.clip(np.log10(np.maximum(K, 1e-300)), TAB_LOGK[0], TAB_LOGK[-1])
    fk = (lk - TAB_LOGK[0]) / (TAB_LOGK[1] - TAB_LOGK[0])
    ik = np.clip(np.floor(fk).astype(int), 0, len(TAB_LOGK) - 2)
    return ik, fk - ik


def kappa_interp(T, K, P0):
    """Bilinear interpolation in (log10 K, log10 P0) of asinh(kappa/1e-10), clamped (z0 = 1e-4 table)."""
    ik, tk = _logk_index(K)
    lp = np.clip(np.log10(np.maximum(P0, 1e-300)), TAB_LOGP[0], TAB_LOGP[-1])
    fp = (lp - TAB_LOGP[0]) / (TAB_LOGP[1] - TAB_LOGP[0])
    ip = np.clip(np.floor(fp).astype(int), 0, len(TAB_LOGP) - 2)
    tp = fp - ip
    s = ((1 - tk) * (1 - tp) * T[ik, ip] + tk * (1 - tp) * T[ik + 1, ip]
         + (1 - tk) * tp * T[ik, ip + 1] + tk * tp * T[ik + 1, ip + 1])
    return KAPPA0 * np.sinh(s)


def kappa_interp_U(Ucs, K, z0):
    """Unflavoured table: cubic spline in z0 (clamped to [1e-4, 30]) on each log10 K row, linear in log10 K."""
    K = np.atleast_1d(np.asarray(K, float))
    ik, tk = _logk_index(K)
    S = np.atleast_2d(Ucs(np.clip(np.atleast_1d(np.asarray(z0, float)), TAB_Z0[0], TAB_Z0[-1])))
    r = np.arange(len(K))
    s = (1 - tk) * S[r, ik] + tk * S[r, ik + 1]
    return KAPPA0 * np.sinh(s)


def omega_interp(omega_cs, z0):
    lz = np.clip(np.log10(np.maximum(np.asarray(z0, float), 1e-4)), TAB_OMEGA_LZ[0], TAB_OMEGA_LZ[-1])
    return np.exp(omega_cs(lz))


def table_domain_ok(K, P0):
    return (K >= 10 ** TAB_LOGK[0]) & (K <= 10 ** TAB_LOGK[-1]) & (P0 >= 10 ** TAB_LOGP[0])


# ==================================================================================================================
# 7. decoherent sequential scheme
# ==================================================================================================================


def staged_of(M, T_start):
    """Staged heavy neutrinos by decreasing mass (sec. 1.7): M_i/T_start <= 30."""
    return [i for i in (2, 1, 0) if M[i] / T_start <= ZMAX_STAGE]


def regime_of(M):
    return 'U' if M > REG_U else ('2F' if M > REG_2F else '3F')


def regime_options(M, Ki):
    """Regimes of a stage inside a boundary band [boundary/max(3, K_i/10), 3 boundary] (both adjacent ones)."""
    opts = {regime_of(M)}
    lo = max(BAND, Ki / 10.0)
    if REG_U / lo <= M <= REG_U * BAND:
        opts |= {'U', '2F'}
    if REG_2F / lo <= M <= REG_2F * BAND:
        opts |= {'2F', '3F'}
    return sorted(opts, key=lambda r: {'U': 0, '2F': 1, '3F': 2}[r])


def _decohere(A, reg):
    A = A.copy()
    if reg in ('2F', '3F'):
        A[0:2, 2] = 0
        A[2, 0:2] = 0
    if reg == '3F':
        A = np.diag(np.diag(A))
    return A


def stage_solutions(K, i, r, z0, init, zend):
    """Unit-source solutions of stage i in regime r (uncoupled kappas incl. phantom, coupled responses, washouts)."""
    Ka = K[i]
    Ki = float(Ka.sum())
    if Ki <= 0:
        return None
    if r == 'U':
        s = stage_multi(Ki, z0, init, zend, P0u=[1.0, 0.5])
        out = dict(wU=math.exp(-s['Kw']))
        for suf, key in (('', 'kap'), ('_p', 'kap_p'), ('_n', 'kap_n')):
            out['kU' + suf], out['kUph' + suf] = float(s[key][0]), float(s[key][1])
        return out
    if r == '2F':
        Kt, Kp = float(Ka[2]), float(Ka[0] + Ka[1])
        s = stage_multi(Ki, z0, init, zend, P0u=[Kt / Ki, Kp / Ki, 0.5 * Kp / Ki],
                        blocks=[(np.array([Kp / Ki, Kt / Ki]), C2)])
        om = s['Kw'] / Ki
        G2 = -om * np.diag([Kp, Kt]) @ C2
        out = dict(w2=(math.exp(-Kt * om), math.exp(-Kp * om)), W2c=expm(G2), G2c=G2)
        for suf, key, kc in (('', 'kap', 'Kc'), ('_p', 'kap_p', 'Kc_p'), ('_n', 'kap_n', 'Kc_n')):
            out['k2' + suf] = (float(s[key][0]), float(s[key][1]))
            out['k2ph' + suf] = float(s[key][2])
            out['K2c' + suf] = s[kc][0]
        return out
    s = stage_multi(Ki, z0, init, zend, P0u=Ka / Ki, blocks=[(Ka / Ki, C3)])
    om = s['Kw'] / Ki
    G3 = -om * np.diag(Ka) @ C3
    out = dict(w3=np.exp(-Ka * om), W3c=expm(G3), G3c=G3)
    for suf, key, kc in (('', 'kap', 'Kc'), ('_p', 'kap_p', 'Kc_p'), ('_n', 'kap_n', 'Kc_n')):
        out['k3' + suf] = np.array(s[key])
        out['K3c' + suf] = s[kc][0]
    return out


KAPPA_FIELDS = ('kU', 'kUph', 'k2', 'k2ph', 'k3', 'K2c', 'K3c')


def kappa_entries(r, phantom, coupled):
    """The kappa entries through which a stage in regime r produces, for the configuration (sec. 3 envelope)."""
    if r == 'U':
        e = [('kU', None)]
        return e + ([('kUph', None)] if phantom else [])
    if r == '2F':
        e = [('K2c', (a, b)) for a in range(2) for b in range(2)] if coupled else [('k2', 0), ('k2', 1)]
        return e + ([('k2ph', None)] if phantom else [])
    return [('K3c', (a, b)) for a in range(3) for b in range(3)] if coupled else [('k3', a) for a in range(3)]


def _entry(s, field, idx, suf=''):
    v = s[field + suf]
    return float(v) if idx is None else float(v[idx])


def unit_solution(s, field, idx):
    """Copy of a stage solution with every kappa entry zero except (field, idx) = 1 (washouts unchanged)."""
    u = dict(s)
    for f in KAPPA_FIELDS:
        if f in u:
            u[f] = np.zeros_like(np.asarray(u[f], float)) if np.ndim(u[f]) else 0.0
    if idx is None:
        u[field] = 1.0
    else:
        a = np.array(u[field], float)
        a[idx] = 1.0
        u[field] = tuple(a) if field == 'k2' else a
    return u


def _wpow(w, a):
    """w**a for a washout factor, with the scheme's own arithmetic at a = 0, 1/2, 1."""
    if a == 0.0:
        return 1.0
    if a == 0.5:
        return math.sqrt(w)
    if a == 1.0:
        return w
    return w ** a


def _expm_grid(G, T):
    """expm(t G) for every t in T: eigen-decomposition, checked against scipy expm at three nodes (1e-10 relative);
    otherwise scipy expm at every node."""
    T = np.asarray(T, float)
    G = np.asarray(G, float)
    ok = False
    try:
        lam, V = np.linalg.eig(G)
        Vi = np.linalg.inv(V)
        E = np.real(np.einsum('ik,tk,kj->tij', V, np.exp(np.outer(T, lam)), Vi))
        ok = bool(np.all(np.isfinite(E)))
        for j in sorted({0, len(T) // 2, len(T) - 1}):
            R = expm(T[j] * G)
            ok = ok and float(np.max(np.abs(E[j] - R))) <= 1e-10 * max(1.0, float(np.max(np.abs(R))))
    except np.linalg.LinAlgError:
        ok = False
    if not ok:
        E = np.array([expm(t * G) for t in T])
    return E


def wash_components(s, r, coupled, T):
    """Coefficients g_k(t), shape (len(T), n_k), of the component maps of a stage's washout of the pre-existing
    asymmetry (scheme_run comp): at the fraction t that washout is sum_k g_k(t) (component k).  U: P A P, the P-Q
    coherences, Q A Q (w^t, w^(t/2), 1); 2F uncoupled: P_t B P_t, coherences, Q_t B Q_t, tau (w_p^t, w_p^(t/2), 1,
    w_tau^t); 2F coupled: the four matrix units of the coupled (P_t, tau) washout (expm(t G2c)), coherences, Q_t B Q_t;
    3F uncoupled: the flavours (w_alpha^t); 3F coupled: the nine matrix units (expm(t G3c))."""
    T = np.asarray(T, float)
    one = np.ones_like(T)
    if r == 'U':
        w = s['wU']
        return np.stack([w ** T, w ** (0.5 * T), one], -1)
    if r == '2F':
        wt, wp = s['w2']
        if coupled:
            return np.concatenate([_expm_grid(s['G2c'], T).reshape(len(T), 4),
                                   np.stack([wp ** (0.5 * T), one], -1)], -1)
        return np.stack([wp ** T, wp ** (0.5 * T), one, wt ** T], -1)
    if coupled:
        return _expm_grid(s['G3c'], T).reshape(len(T), 9)
    return np.asarray(s['w3'], float)[None, :] ** T[:, None]


def envelope_components(h, K, eps, staged, regs, sols, phantom, coupled, i, parts):
    """Stage i's production (as given in sols, e.g. a unit entry) after the partners' washouts, split into the
    partners' component maps: F_k of shape (n_1, ..., n_p), and the partners' coefficient functions."""
    gfs = [(lambda T, sj=sols[(j, regs[j])], rj=regs[j]: wash_components(sj, rj, coupled, T)) for j in parts]
    ncomp = tuple(g(np.zeros(1)).shape[1] for g in gfs)
    Fk = np.zeros(ncomp)
    for kk in itertools.product(*[range(n) for n in ncomp]):
        Fk[kk] = scheme_run(h, K, eps, staged, regs, sols, phantom, coupled, prod_on={i}, comp=dict(zip(parts, kk)))
    return Fk, gfs


def envelope_value(gfs, Fk, t):
    """F at the partners' fractions t and its component scale sum |g| |F_k|."""
    val, scale = Fk, np.abs(Fk)
    for g, tj in zip(gfs, t):
        gv = g(np.array([float(tj)]))[0]
        val = np.tensordot(gv, val, axes=(0, 0))
        scale = np.tensordot(np.abs(gv), scale, axes=(0, 0))
    return float(val), float(scale)


def _box_eval(gfs, Fk, Ts):
    g = [gf(T) for gf, T in zip(gfs, Ts)]
    return g[0] @ Fk if len(g) == 1 else g[0] @ Fk @ g[1].T


def _box_extremes(gfs, Fk):
    """Minimum and maximum of F over t in [0, 1]^n (n = 1, 2 partners): grid (ENV_GRID1, or ENV_GRID2 per axis), then
    two refinement rounds of ENV_REFINE points per axis spanning the neighbouring cells of the extreme."""
    n = len(gfs)
    T = ENV_GRID1 if n == 1 else ENV_GRID2
    f = _box_eval(gfs, Fk, [T] * n)
    out = []
    for sgn in (1.0, -1.0):
        best = float(np.min(sgn * f))
        j = np.unravel_index(int(np.argmin(sgn * f)), f.shape)
        axes = [(T[max(a - 1, 0)], T[min(a + 1, len(T) - 1)]) for a in j]
        for _ in range(2):
            Tr = [np.linspace(lo, hi, ENV_REFINE) for lo, hi in axes]
            fr = _box_eval(gfs, Fk, Tr)
            best = min(best, float(np.min(sgn * fr)))
            jr = np.unravel_index(int(np.argmin(sgn * fr)), fr.shape)
            axes = [(x[max(a - 1, 0)], x[min(a + 1, len(x) - 1)]) for x, a in zip(Tr, jr)]
        out.append(sgn * best)
    return out[0], out[1]


def entry_washout(K, i, r, field, idx):
    """Own washout K_i P0 of the flavour component in which a kappa entry of stage i sits (sec. 3 overlap rule).
    U: K_i (phantom entry K_i/2); 2F: k2 = (tau, perp) -> K_tau, K_perp, phantom K_perp/2, a coupled entry (a, b) in
    the basis (perp, tau) its row a times min(1, C2_aa); 3F: K_alpha, a coupled entry (a, b) K_a min(1, C3_aa)."""
    Ka = K[i]
    if r == 'U':
        return float(Ka.sum()) * (0.5 if field == 'kUph' else 1.0)
    if r == '2F':
        Kpt = (float(Ka[0] + Ka[1]), float(Ka[2]))
        if field == 'k2':
            return (Kpt[1], Kpt[0])[idx]
        if field == 'k2ph':
            return 0.5 * Kpt[0]
        return Kpt[idx[0]] * min(1.0, float(C2[idx[0], idx[0]]))
    if field == 'k3':
        return float(Ka[idx])
    return float(Ka[idx[0]]) * min(1.0, float(C3[idx[0], idx[0]]))


def overlap_partners(M, lighter, i, Ke):
    """The lighter staged states that overlap an entry of stage i with own washout Ke (sec. 3): all of them when
    Ke < K_OVL, else those with M_i/M_j < max(OVERLAP_RATIO, OVERLAP_C/sqrt(Ke))."""
    if Ke < K_OVL:
        return list(lighter)
    lim = max(OVERLAP_RATIO, OVERLAP_C / math.sqrt(Ke))
    return [j for j in lighter if M[i] / M[j] < lim]


def _cum(a, fn, rev):
    """Cumulative fn (np.minimum or np.maximum) over the box [0, k] (rev=False) or [k, end] (rev=True) on every axis."""
    for ax in range(a.ndim):
        a = np.flip(fn.accumulate(np.flip(a, ax), axis=ax), ax) if rev else fn.accumulate(a, axis=ax)
    return a


def ordered_extremes(gfs, Fk, vp, vn):
    """Range of vp F(t_p) + vn F(t_n) over the ordered fractions (sec. 3): for some t* in [0, 1]^n the positive-source
    part has t_p in [0, t*] and the negative-source part t_n in [t*, 1] componentwise (it is produced earlier, so more
    of each partner's washout is still to come); each part is a mixture over its production instants, so it ranges
    over [min, max] of F on its box.  Grid ENV_OGRID1 (one partner) or ENV_OGRID2 per axis (two)."""
    n = len(gfs)
    T = ENV_OGRID1 if n == 1 else ENV_OGRID2
    f = _box_eval(gfs, Fk, [T] * n)
    fp, fn = vp * f, vn * f
    lo = float(np.min(_cum(fp, np.minimum, False) + _cum(fn, np.minimum, True)))
    hi = float(np.max(_cum(fp, np.maximum, False) + _cum(fn, np.maximum, True)))
    return lo, hi


def stage_envelope(h, K, eps, staged, regs, sols, phantom, coupled, i, M, zero_init=False):
    """Range of stage i's contribution (sec. 3).  Each kappa entry has its own overlapping lighter staged states
    (overlap_partners, by the entry's own washout); each of them washes that entry's asymmetry with a fraction t_j in
    [0, 1] of its washout (t_j = 1 the sequential scheme, 0 none), with the negative-source part (produced first)
    carrying at least the positive-source part's fractions (ordered_extremes; one-signed entries: the extremes of F
    over the box, _box_extremes).  F(t) is the scheme's response to the unit entry, assembled exactly from the
    component maps of the partners' washouts (coherences and flavour coupling included); an entry without partners
    contributes its sequential value.  With zero initial abundance (zero_init), an entry with own washout
    0 < K_ia < K_OVL that has a heavier staged state within max(OVERLAP_RATIO, OVERLAP_C/sqrt(K_ia)) is widened by
    letting the heavier state's washout multiply each of its two parts by any factor in [0, 1] (it can raise such an
    entry by orders of magnitude by washing the early negative part; sec. 3): each part ranges over v times
    [min(0, F_min), max(0, F_max)], with [F_min, F_max] the range of F on the entry's box.  Returns (lo, hi,
    n_fallback, dev, n_heavy): dev is the largest deviation of the assembled ends from the sequential and no-washout
    runs relative to the component scale; an entry with dev > ENV_CHECK_MAX keeps the unordered two-end envelope and
    is counted in n_fallback; n_heavy counts the entries widened by the heavier-state rule."""
    s = sols.get((i, regs[i]))
    if s is None:
        return 0.0, 0.0, 0, 0.0, 0
    lighter = [j for j in staged if M[j] < M[i] and sols.get((j, regs[j])) is not None]
    heavier = [j for j in staged if M[j] > M[i]] if zero_init else []
    lo = hi = dev = 0.0
    nfb = nheavy = 0
    for field, idx in kappa_entries(regs[i], phantom, coupled):
        Ke = entry_washout(K, i, regs[i], field, idx)
        parts = overlap_partners(M, lighter, i, Ke)
        heavy = [j for j in heavier if 0.0 < Ke < K_OVL and M[j] / M[i] < max(OVERLAP_RATIO, OVERLAP_C / math.sqrt(Ke))]
        su = dict(sols)
        su[(i, regs[i])] = unit_solution(s, field, idx)
        Ls = scheme_run(h, K, eps, staged, regs, su, phantom, coupled, prod_on={i})
        vp, vn = _entry(s, field, idx, '_p'), _entry(s, field, idx, '_n')
        ends = [Ls * (vp + vn)]
        frange = [Ls]
        if parts:
            Ln = scheme_run(h, K, eps, staged, regs, su, phantom, coupled, prod_on={i}, nowash=set(parts))
            ends.append(Ln * (vp + vn))
            frange.append(Ln)
            Fk, gfs = envelope_components(h, K, eps, staged, regs, su, phantom, coupled, i, parts)
            d_e = 0.0
            for tv, ref in ((1.0, Ls), (0.0, Ln)):
                val, scale = envelope_value(gfs, Fk, [tv] * len(parts))
                d_e = max(d_e, abs(val - ref) / max(scale, abs(ref), 1e-300))
            dev = max(dev, d_e)
            if d_e > ENV_CHECK_MAX:
                nfb += 1
                lo_e, hi_e = min(Ls * vp, Ln * vp) + min(Ls * vn, Ln * vn), max(Ls * vp, Ln * vp) + max(Ls * vn, Ln * vn)
            elif vn == 0.0 or vp == 0.0:
                a, b = _box_extremes(gfs, Fk)
                v = vp + vn
                lo_e, hi_e = min(a * v, b * v), max(a * v, b * v)
            else:
                lo_e, hi_e = ordered_extremes(gfs, Fk, vp, vn)
            ends += [lo_e, hi_e]
            if heavy and d_e <= ENV_CHECK_MAX:
                frange += list(_box_extremes(gfs, Fk))
        if heavy:
            nheavy += 1
            fa, fb = min(0.0, min(frange)), max(0.0, max(frange))
            ends += [min(vp * fa, vp * fb) + min(vn * fa, vn * fb), max(vp * fa, vp * fb) + max(vn * fa, vn * fb)]
        lo += min(ends)
        hi += max(ends)
    return lo, hi, nfb, dev, nheavy


def scheme_run(h, K, eps, staged, regs, sols, phantom=False, coupled=False, prod_on=None, nowash=(), A0=None,
               return_A=False, frac=None, comp=None):
    """One configuration of the decoherent sequential scheme (sec. 1.8); returns N_{B-L} (and A if asked).
    prod_on: stages whose production is kept (None = all); nowash: stages whose washout of the pre-existing
    asymmetry is switched off (overlap envelope, relevance); frac: {stage: t}, that washout acts with the fraction
    t in [0, 1] (t = 1 the scheme, t = 0 as nowash); comp: {stage: k}, that washout is replaced by its k-th component
    map (wash_components), only at stages without production."""
    A = np.zeros((3, 3), complex) if A0 is None else np.array(A0, complex)
    I3, I2 = np.eye(3), np.eye(2)
    for i in staged:
        r = regs[i]
        s = sols.get((i, r))
        A = _decohere(A, r)
        if s is None:
            continue
        e = eps[i] if (prod_on is None or i in prod_on) else np.zeros(3)
        f = 0.0 if i in nowash else (1.0 if frac is None else float(frac.get(i, 1.0)))
        k = None if comp is None else comp.get(i)
        if k is not None and np.any(e != 0):
            raise ValueError('component maps only at stages without production')
        if r == 'U':
            hi = h[:, i]
            l = hi / np.linalg.norm(hi)
            P = np.outer(l, l.conj())
            Q = I3 - P
            if k is None:
                X = _wpow(s['wU'], 0.5 * f) * P + Q
                A = X @ A @ X
            else:
                A = (P @ A @ P, P @ A @ Q + Q @ A @ P, Q @ A @ Q)[k]
            A = A + (e.sum() * s['kU']) * P
            if phantom:
                A = A + np.diag((e - np.abs(l) ** 2 * e.sum()) * s['kUph'])
        elif r == '2F':
            Kp = K[i, 0] + K[i, 1]
            ep = e[0] + e[1]
            t = h[0:2, i]
            nt = np.linalg.norm(t)
            if nt > 0:
                t = t / nt
                Pt = np.outer(t, t.conj())
            else:
                Pt = np.zeros((2, 2), complex)
            Qt = I2 - Pt
            B = A[0:2, 0:2].copy()
            wt, wp = s['w2']
            wt, wp = _wpow(wt, f), _wpow(wp, f)
            if coupled:
                a0 = np.array([np.real(t.conj() @ B @ t) if nt > 0 else 0.0, np.real(A[2, 2])])
                if k is None:
                    W = s['W2c'] if f == 1.0 else (I2 if f == 0.0 else expm(f * s['G2c']))
                    a1 = W @ a0 + s['K2c'] @ np.array([ep, e[2]])
                    B = Qt @ B @ Qt + math.sqrt(wp) * (Pt @ B @ Qt + Qt @ B @ Pt) + a1[0] * Pt
                else:
                    a1 = np.zeros(2)
                    if k < 4:
                        a1[k // 2] = a0[k % 2]
                        B = a1[0] * Pt
                    else:
                        B = (Pt @ B @ Qt + Qt @ B @ Pt) if k == 4 else Qt @ B @ Qt
                A[2, 2] = a1[1]
            else:
                if k is None:
                    A[2, 2] = A[2, 2] * wt + e[2] * s['k2'][0]
                    X = math.sqrt(wp) * Pt + Qt
                    B = X @ B @ X + ep * s['k2'][1] * Pt
                else:
                    A[2, 2] = A[2, 2] if k == 3 else 0.0
                    B = (Pt @ B @ Pt, Pt @ B @ Qt + Qt @ B @ Pt, Qt @ B @ Qt, np.zeros((2, 2), complex))[k]
            if phantom and Kp > 0:
                B = B + np.diag([e[0] - K[i, 0] / Kp * ep, e[1] - K[i, 1] / Kp * ep]) * s['k2ph']
            A[0:2, 0:2] = B
        else:
            d = np.real(np.diag(A))
            if k is None:
                if coupled:
                    W = s['W3c'] if f == 1.0 else (I3 if f == 0.0 else expm(f * s['G3c']))
                    d = W @ d + s['K3c'] @ e
                else:
                    d = d * (s['w3'] if f == 1.0 else (1.0 if f == 0.0 else s['w3'] ** f)) + e * s['k3']
            else:
                dn = np.zeros(3)
                if coupled:
                    dn[k // 3] = d[k % 3]
                else:
                    dn[k] = d[k]
                d = dn
            A = np.diag(d).astype(complex)
    N = float(np.real(np.trace(A)))
    return (N, A) if return_A else N


def scheme_fast(h, M, K, eps, T_start, init, tabs, prod_mask, phantom=False):
    """Batch version (sec. 2.4): points (n,), the staging of sec. 1.7, regimes by M, central options; production of
    stage i kept where prod_mask[:, i]; unflavoured stages use the (K, z0) table, flavoured stages the (K, P0) table at
    z0 = 1e-4; washout factors exp(-P0 K omega(z0))."""
    n = M.shape[0]
    A = np.zeros((n, 3, 3), complex)
    T, Ucs, om = tabs[init], tabs[init + '_Ucs'], tabs['omega_cs']
    ar3 = np.arange(3)
    for i in (2, 1, 0):
        act = M[:, i] / T_start <= ZMAX_STAGE
        if not act.any():
            continue
        Mi = M[:, i]
        isU = act & (Mi > REG_U)
        is2 = act & (Mi > REG_2F) & (Mi <= REG_U)
        is3 = act & (Mi <= REG_2F)
        m2 = is2 | is3
        A[m2, 0:2, 2] = 0
        A[m2, 2, 0:2] = 0
        if is3.any():
            idx3 = np.nonzero(is3)[0]
            dg = np.einsum('nii->ni', A[idx3]).copy()
            A[idx3] = 0
            A[idx3[:, None], ar3[None, :], ar3[None, :]] = dg
        Ki = K[:, i, :].sum(-1)
        z0 = np.maximum(1e-4, Mi / T_start)
        omz = omega_interp(om, z0)
        e_all = eps[:, i, :] * prod_mask[:, i][:, None]
        if isU.any():
            hi = h[isU, :, i]
            l = hi / np.linalg.norm(hi, axis=-1, keepdims=True)
            P = np.einsum('na,nb->nab', l, l.conj())
            Q = np.eye(3)[None] - P
            sw = np.exp(-0.5 * Ki[isU] * omz[isU])
            X = sw[:, None, None] * P + Q
            kap = kappa_interp_U(Ucs, Ki[isU], z0[isU])
            A[isU] = np.einsum('nab,nbc,ncd->nad', X, A[isU], X) + ((e_all[isU].sum(-1) * kap)[:, None, None]) * P
            if phantom:
                kph = kappa_interp(T, Ki[isU], np.full(int(isU.sum()), 0.5))
                ph = (e_all[isU] - np.abs(l) ** 2 * e_all[isU].sum(-1)[:, None]) * kph[:, None]
                idxU = np.nonzero(isU)[0]
                A[idxU[:, None], ar3[None, :], ar3[None, :]] += ph
        if is2.any():
            Kt, Kp = K[is2, i, 2], K[is2, i, 0] + K[is2, i, 1]
            e2 = e_all[is2]
            Ai = A[is2]
            Ai[:, 2, 2] = Ai[:, 2, 2] * np.exp(-Kt * omz[is2]) + e2[:, 2] * kappa_interp(T, Ki[is2], Kt / Ki[is2])
            t = h[is2, 0:2, i]
            nt = np.linalg.norm(t, axis=-1, keepdims=True)
            t = t / np.where(nt > 0, nt, 1.0)
            P = np.einsum('na,nb->nab', t, t.conj())
            Q = np.eye(2)[None] - P
            X = np.exp(-0.5 * Kp * omz[is2])[:, None, None] * P + Q
            B = Ai[:, 0:2, 0:2]
            add = (e2[:, 0] + e2[:, 1]) * kappa_interp(T, Ki[is2], Kp / Ki[is2])
            Ai[:, 0:2, 0:2] = np.einsum('nab,nbc,ncd->nad', X, B, X) + add[:, None, None] * P
            if phantom:
                kph = kappa_interp(T, Ki[is2], 0.5 * Kp / Ki[is2])
                epp = e2[:, 0] + e2[:, 1]
                with np.errstate(all='ignore'):
                    fe = np.where(Kp > 0, K[is2, i, 0] / Kp, 0.0)
                    fm = np.where(Kp > 0, K[is2, i, 1] / Kp, 0.0)
                Ai[:, 0, 0] += (e2[:, 0] - fe * epp) * kph
                Ai[:, 1, 1] += (e2[:, 1] - fm * epp) * kph
            A[is2] = Ai
        if is3.any():
            Ai = A[is3]
            d = np.real(np.einsum('nii->ni', Ai))
            Kk = K[is3, i, :]
            wash = np.exp(-Kk * omz[is3][:, None])
            kap = kappa_interp(T, np.repeat(Ki[is3][:, None], 3, 1), Kk / Ki[is3][:, None])
            d = d * wash + e_all[is3] * kap
            idx3 = np.nonzero(is3)[0]
            A[idx3] = 0
            A[idx3[:, None], ar3[None, :], ar3[None, :]] = d
    return np.real(np.einsum('nii->n', A))


# ==================================================================================================================
# 8. cards, evaluators, polish, scan, labels, diagnostics
# ==================================================================================================================


class Card:
    """A card-variant-history configuration (sec. 2). kind: 'I' (vt = 0), 'R' (real vt), 'C' (complex vt)."""
    def __init__(self, name, kind, order='NO', VLbase=None, phiL=True, free_osc=False, history='H1', D=None):
        self.name, self.kind, self.order, self.phiL, self.free_osc, self.history = \
            name, kind, order, phiL, free_osc, history
        self.VLbase = ckm() if VLbase is None else np.asarray(VLbase, complex)
        self.P = OSC[order]
        hist = HISTORIES[history]
        self.T_starts, self.T_c, self.init = hist['T_starts'], hist['T_c'], hist['init']
        self.D = IN['MD'] if D is None else np.asarray(D, float)      # D is replaced only by controls/dev tests
        self.typeII = kind in ('R', 'C')
        names = ['log_m1', 'rho', 'sigma'] + (['rhoL', 'sigmaL'] if phiL else []) + \
            (['u_vt'] if self.typeII else []) + (['u_theta'] if kind == 'C' else []) + \
            (['delta', 's23'] if free_osc else [])
        self.coords = names
        self.dim = len(names)
        self.periodic = [c in ('rho', 'sigma', 'rhoL', 'sigmaL') for c in names]
        bits = list(itertools.product((0, 1), repeat=3))
        if kind == 'I':
            self.classes = [(0, 0, (0, 0, 0))]
        elif kind == 'R':
            self.classes = [(4 * b[0] + 2 * b[1] + b[2] + (8 if s > 0 else 0), s, b) for s in (-1, 1) for b in bits]
        else:
            self.classes = [(4 * b[0] + 2 * b[1] + b[2], 0, b) for b in bits]

    def point(self, u, cls):
        """Parameters and derived arrays for unit-cube points u (n, dim) in class cls."""
        u = np.atleast_2d(np.asarray(u, float))
        n = len(u)
        col = {c: u[:, k] for k, c in enumerate(self.coords)}
        lo, hi = math.log10(ML_MIN), math.log10(ML_MAX[self.order])
        p = dict(ml=10 ** (lo + (hi - lo) * col['log_m1']), rho=PI * col['rho'], sigma=PI * col['sigma'])
        p['rhoL'] = 2 * PI * col['rhoL'] if self.phiL else np.zeros(n)
        p['sigmaL'] = 2 * PI * col['sigmaL'] if self.phiL else np.zeros(n)
        if self.free_osc:
            d0, d1 = [math.radians(x) for x in OSC_NO_3S['delta_deg']]
            s0, s1 = OSC_NO_3S['s23']
            p['delta'] = d0 + (d1 - d0) * col['delta']
            p['s23'] = s0 + (s1 - s0) * col['s23']
        else:
            p['delta'] = np.full(n, math.radians(self.P['delta_deg']))
            p['s23'] = np.full(n, self.P['s23'])
        p['uvt'] = col.get('u_vt', np.zeros(n))
        p['uth'] = col.get('u_theta', np.zeros(n))
        mh, U, m = mhat_batch(self.order, p['ml'], p['rho'], p['sigma'], p['s23'], p['delta'], self.P, IN['eta'])
        V = self.VLbase @ phase_diag(p['rhoL'], p['sigmaL']) if self.phiL else np.broadcast_to(self.VLbase, (n, 3, 3))
        sig, UZ = z_takagi_batch(mh, V, self.D)
        vt, ex, win, vtmax = vt_chart(self.kind, cls[1], p['uvt'], p['uth'], sig[:, 0], IN['w'])
        p.update(mh=mh, U=U, m=m, V=np.array(V), sig=sig, UZ=UZ, vt=vt, exists=ex, window=win, vtmax=vtmax)
        return p

    def spec(self, p, k, cls):
        if self.kind == 'I':
            return ('I',)
        if self.kind == 'R':
            return ('R', cls[1], float(p['uvt'][k]))
        return ('C', float(p['uvt'][k]), float(p['uth'][k]))


def fast_eval(card, u, cls, tabs):
    """Fast objectives (sec. 2.4): J_fail = R_fast (central configuration, all stages), J_pass = min(R_fast,
    2 R_fast,core); -inf where the class does not exist or the point is not ACCEPTED.  Also the existence and
    table-domain counts."""
    p = card.point(u, cls)
    n = len(p['ml'])
    G, ok, cm = g_from_takagi(p['sig'], p['UZ'], p['V'], card.D, p['vt'], IN['w'], cls[2])
    ok &= p['exists']
    Jp, Jf = np.full(n, -np.inf), np.full(n, -np.inf)
    info = dict(n=n, n_exist=int(ok.sum()), n_acc=0, n_out_domain=0, window=p['window'])
    if not ok.any():
        return Jp, Jf, info
    mD = np.einsum('nji,j,njk->nik', p['V'].conj(), card.D, p['V'])
    with np.errstate(all='ignore'):
        M, mDp, UM = heavy_basis_batch(np.where(ok[:, None, None], G, np.eye(3)[None]), mD, IN['w'])
    acc = ok & np.isfinite(M).all(-1) & (M[:, 2] <= IN['cap']) & (M[:, 0] > 0)
    info['n_acc'] = int(acc.sum())
    if not acc.any():
        return Jp, Jf, info
    h = mDp[acc] / V_EW
    Ma = M[acc]
    mII = (p['vt'][acc][:, None, None] * G[acc].conj()) if card.typeII else None
    with np.errstate(all='ignore'):
        e1, e2 = eps_parts(h, Ma, mII)
        eps = eps_total(e1, e2, Ma, gauge_dilution(h, Ma), IN['mR'] if card.typeII else None)
        K = K_batch(mDp[acc], Ma)
        staged = Ma / card.T_c <= ZMAX_STAGE
        tail = (Ma / card.T_c > TAIL_Z) | (Ma > TAIL_M)
        Ki = K.sum(-1)
        P0 = K / Ki[:, :, None]
        dom = table_domain_ok(np.repeat(Ki[:, :, None], 3, 2), P0) | ~staged[:, :, None]
        info['n_out_domain'] = int((~dom.all(axis=(1, 2))).sum())
        allm = np.ones_like(staged)
        R_all = CONV * scheme_fast(h, Ma, K, eps, card.T_c, card.init, tabs, allm) / ETA_OBS
        R_core = CONV * scheme_fast(h, Ma, K, eps, card.T_c, card.init, tabs, ~tail) / ETA_OBS
        R_allp = CONV * scheme_fast(h, Ma, K, eps, card.T_c, card.init, tabs, allm, phantom=True) / ETA_OBS
        R_corep = CONV * scheme_fast(h, Ma, K, eps, card.T_c, card.init, tabs, ~tail, phantom=True) / ETA_OBS
    fin = np.isfinite(R_all) & np.isfinite(R_core) & np.isfinite(R_allp) & np.isfinite(R_corep)
    Jf_a = np.where(fin, np.maximum(R_all, R_allp), -np.inf)
    Jp_a = np.where(fin, np.minimum(np.minimum(R_all, R_allp), 2 * np.minimum(R_core, R_corep)), -np.inf)
    Jp[acc], Jf[acc] = Jp_a, Jf_a
    info['R_central'] = np.full(n, np.nan)
    info['R_central'][acc] = np.where(np.isfinite(R_all), R_all, np.nan)
    return Jp, Jf, info


def assignments(M, K, staged, bands=True):
    opts = [regime_options(M[i], K[i].sum()) if bands else [regime_of(M[i])] for i in staged]
    order = {'U': 0, '2F': 1, '3F': 2}
    out = []
    for combo in itertools.product(*opts):
        if any(order[combo[k]] > order[combo[k + 1]] for k in range(len(combo) - 1)):
            continue
        out.append(dict(zip(staged, combo)))
    return out


def exact_from_mhat(mh, V, D, spec, bits, history, typeII, apply_cap=True, bands=True, stage_only=None,
                    options=True):
    """Exact evaluation (sec. 1.9, 3): mpmath reconstruction and heavy basis, then the stage solutions and the scheme
    over every configuration (T_start band, regime assignment, M_Delta, phantom ON/OFF, flavour coupling ON/OFF).
    stage_only (controls): restricts the staged set; options=False: central configuration only."""
    hist = HISTORIES[history]
    G, ok, vt, cm = reconstruct_mp(mh, V, D, spec, IN['w'], bits)
    out = dict(bits=list(bits), exists=bool(ok), vt=vt, c_k=list(cm), Delta=float(max(cm)))
    if not ok:
        out.update(accepted=False)
        return out
    M, mDp, Gd = heavy_basis_mp(G, V, D, IN['w'])
    accepted = bool(M[2] <= IN['cap']) if apply_cap else True
    out.update(accepted=accepted, M=M.tolist(), f_top=float(M[2] / IN['w']))
    if not accepted:
        return out
    h = mDp / V_EW
    K = K_batch(mDp[None], M[None])[0]
    mII = vt * Gd.conj() if typeII else None
    e1, e2 = eps_parts(h[None], M[None], None if mII is None else mII[None])
    e1, e2 = e1[0], e2[0]
    dil = gauge_dilution(h[None], M[None])[0]
    MDs = M_DELTA if typeII else (None,)
    eps_by = {MD: eps_total(e1[None], e2[None], M[None], dil[None], MD)[0] for MD in MDs}
    MDc = IN['mR'] if typeII else None
    tot = eps_by[MDc]
    eI_c = dil[:, None] * e1
    out['eps_cancel_count'] = int(np.sum(np.abs(eI_c) + np.abs(tot - eI_c) > 1e6 * np.abs(tot) + 1e-300))
    T_c = hist['T_c']
    tail = {i for i in range(3) if M[i] / T_c > TAIL_Z or M[i] > TAIL_M}
    T_list = hist['T_starts'] if options else (T_c,)
    sol_cache = {}

    def sols_for(T, staged):
        sols = {}
        for i in staged:
            z0 = max(1e-4, M[i] / T)
            ze = z_end_of(float(K[i].sum()), M[i])
            for r in (regime_options(M[i], K[i].sum()) if bands else [regime_of(M[i])]):
                key = (i, r, 'c') if all(M[i] / Tx < 0.01 for Tx in hist['T_starts']) else (i, r, T)
                if key not in sol_cache:
                    zz = max(1e-4, M[i] / T_c) if key[2] == 'c' else z0
                    sol_cache[key] = stage_solutions(K, i, r, zz, hist['init'], ze)
                sols[(i, r)] = sol_cache[key]
        return sols

    Rs, Rcs, Rbound, Rcbound = [], [], [], []
    env_dev, env_fb, n_heavy = 0.0, 0, 0
    zero_init = hist['init'] == 'zero'
    for T in T_list:
        staged = staged_of(M, T) if stage_only is None else [i for i in (2, 1, 0) if i in stage_only]
        sols = sols_for(T, staged)
        combos = assignments(M, K, staged, bands)
        for regs in combos:
            for MD in (MDs if options else (MDc,)):
                eps = eps_by[MD]
                for ph in ((False, True) if options else (False,)):
                    for co in ((False, True) if options else (False,)):
                        lo = hi = clo = chi = nsum = csum = 0.0
                        for i in staged:
                            sq = scheme_run(h, K, eps, staged, regs, sols, ph, co, prod_on={i})
                            if any(M[j] < M[i] for j in staged) or (zero_init and any(M[j] > M[i] for j in staged)):
                                a, b, nfb, dv, nh = stage_envelope(h, K, eps, staged, regs, sols, ph, co, i, M,
                                                                   zero_init)
                                a, b = min(a, sq), max(b, sq)
                                env_fb += nfb
                                env_dev = max(env_dev, dv)
                                n_heavy += nh
                            else:
                                a = b = sq
                            nsum += sq
                            lo += a
                            hi += b
                            if i not in tail:
                                clo += a
                                chi += b
                                csum += sq
                        Rs.append(CONV * nsum / ETA_OBS)
                        Rcs.append(CONV * csum / ETA_OBS)
                        Rbound.append((CONV * lo / ETA_OBS, CONV * hi / ETA_OBS))
                        Rcbound.append((CONV * clo / ETA_OBS, CONV * chi / ETA_OBS))
    out.update(R_lo=min(b[0] for b in Rbound), R_hi=max(b[1] for b in Rbound),
               R_core_lo=min(b[0] for b in Rcbound), R_core_hi=max(b[1] for b in Rcbound),
               R_seq_lo=min(Rs), R_seq_hi=max(Rs), R_core_seq_lo=min(Rcs), R_core_seq_hi=max(Rcs),
               n_configs=len(Rs), env_check=env_dev, env_fallback=env_fb, heavy_overlap=n_heavy)
    # central configuration: relevance, hierarchy, dominant state, flags
    staged = staged_of(M, T_c) if stage_only is None else [i for i in (2, 1, 0) if i in stage_only]
    sols = sols_for(T_c, staged)
    regs = {i: regime_of(M[i]) for i in staged}
    eps = eps_by[MDc]
    Nc, Ac = scheme_run(h, K, eps, staged, regs, sols, return_A=True)
    Nc_ph = scheme_run(h, K, eps, staged, regs, sols, phantom=True)
    contrib = {i: scheme_run(h, K, eps, staged, regs, sols, prod_on={i}) for i in staged}
    out['decomposition_residual'] = abs(Nc - sum(contrib.values())) / max(abs(Nc), 1e-300)
    sens = {i: (abs(Nc - scheme_run(h, K, eps, staged, regs, sols, nowash={i})) / abs(Nc) if Nc != 0 else 0.0)
            for i in staged}
    tot_abs = sum(abs(v) for v in contrib.values())
    relevant = [i for i in staged if (tot_abs > 0 and abs(contrib[i]) / tot_abs >= REL_FRAC) or sens[i] >= REL_FRAC]
    producing = [i for i in staged if tot_abs > 0 and abs(contrib[i]) / tot_abs >= REL_FRAC]

    def hier(th):
        return all(max(M[i], M[j]) / min(M[i], M[j]) >= (max(th, HIER_HEAVY) if (M[j] > M[i] and j in staged) else th)
                   for i in relevant for j in range(3) if j != i)
    dominant = max(staged, key=lambda i: abs(contrib[i])) if staged else None
    dl2 = []
    for i in producing:
        keff = (vt * Gd.conj() if typeII else np.zeros((3, 3), complex)) + sum(
            V_EW ** 2 * np.outer(h[:, j], h[:, j]) / M[j] for j in range(3) if M[j] > M[i])
        mbar = np.linalg.norm(keff) * 1e9
        dl2.append(0.186 * (M[i] / 1e10) * mbar ** 2 / max(M[i] / T_c, 1.0))
    diagA = np.abs(np.real(np.diag(Ac)))
    dl2max = max(dl2) if dl2 else 0.0
    if dl2max > 0:                             # the Delta L = 2 washout multiplies R by a factor in [exp(-I), 1] (sec. 1.7)
        fac = math.exp(-dl2max)
        for key in ('R_lo', 'R_core_lo', 'R_seq_lo', 'R_core_seq_lo'):
            if out[key] > 0:
                out[key] *= fac
        for key in ('R_hi', 'R_core_hi', 'R_seq_hi', 'R_core_seq_hi'):
            if out[key] < 0:
                out[key] *= fac
    out.update(R_c=CONV * Nc / ETA_OBS, R_c_ph=CONV * Nc_ph / ETA_OBS, staged=staged, tail=sorted(tail), contrib={int(k): CONV * v / ETA_OBS for k, v in
                                                                                  contrib.items()},
               washout_sensitivity={int(k): v for k, v in sens.items()}, relevant=relevant,
               hierarchical=hier(HIER), hierarchical_alt=hier(HIER_ALT), dominant=dominant,
               dominant_K=float(K[dominant].sum()) if dominant is not None else None,
               dominant_M_over_w=float(M[dominant] / IN['w']) if dominant is not None else None,
               DL2_max=max(dl2) if dl2 else 0.0, DL2=bool(dl2 and max(dl2) > DL2_MAX),
               late_decay=bool(dominant is not None and K[dominant].sum() < LATE_K),
               flavour_cancellation=float(diagA.max() / abs(Nc)) if Nc != 0 else None,
               K=K.tolist(), eps_central=eps_by[MDc].tolist())
    return out


def exact_eval(card, u, cls):
    """Exact evaluation of one point of a card in class cls."""
    p = card.point(np.atleast_2d(u), cls)
    out = exact_from_mhat(p['mh'][0], p['V'][0], card.D, card.spec(p, 0, cls), cls[2], card.history, card.typeII)
    mb = float(abs(np.sum(p['U'][0, 0, :] ** 2 * p['m'][0])))
    vt = complex(out['vt'])
    out.update(u=np.array(u, float).ravel().tolist(), cls=int(cls[0]), sgn=int(cls[1]), ml=float(p['ml'][0]),
               Sigma=float(p['m'][0].sum()), mbb=mb, avt=float(abs(vt)), thvt=float(np.angle(vt) % (2 * PI)),
               window=float(p['window'][0]), delta=float(p['delta'][0]), s23=float(p['s23'][0]),
               rho=float(p['rho'][0]), sigma=float(p['sigma'][0]), rhoL=float(p['rhoL'][0]),
               sigmaL=float(p['sigmaL'][0]))
    return out


def polish(card, cls, u0, which, tabs, maxiter=400):
    """Nelder-Mead on -J (sec. 2.4): chart coordinates, phases wrapped, others clipped; initial simplex 5 % of each
    coordinate's range; penalty 1e6 at non-ACCEPTED points (counted)."""
    periodic = card.periodic
    idx = 0 if which == 'pass' else 1
    pen = [0]

    def to_cube(x):
        y = np.array(x, float)
        for k, per in enumerate(periodic):
            y[k] = y[k] % 1.0 if per else min(max(y[k], 0.0), 1.0 - 1e-12)
        return y

    def f(x):
        r = fast_eval(card, to_cube(x)[None], cls, tabs)[idx][0]
        if not np.isfinite(r):
            pen[0] += 1
            return 1e6
        return -r

    x0 = np.array(u0, float)
    r0 = -f(x0)
    sim = [x0]
    for k in range(len(x0)):
        x = x0.copy()
        x[k] = x[k] + 0.05 if (periodic[k] or x[k] + 0.05 <= 1.0) else x[k] - 0.05
        sim.append(x)
    res = minimize(f, x0, method='Nelder-Mead',
                   options=dict(maxiter=maxiter, xatol=1e-4, fatol=1e-4 * max(1.0, abs(r0) if np.isfinite(r0) else 1.0),
                                initial_simplex=np.array(sim)))
    return to_cube(res.x), (-res.fun if res.fun < 1e5 else -np.inf), pen[0]


def sobol_points(dim, m, seed):
    return qmc.Sobol(d=dim, scramble=True, rng=np.random.default_rng(seed)).random_base2(m=m)


def scan_seed(sk, card_index, variant_index, draw_index, class_index, history):
    return S_SCAN[sk] + 100000 * card_index + 10000 * variant_index + 1000 * draw_index + 10 * class_index + \
        (0 if history == 'H1' else 1)


def _diverse_top(J, lm, k, cap):
    """Indices of the k largest finite J, at most cap per decade of m_1 (lm = log10 m_1)."""
    order = np.argsort(-np.where(np.isfinite(J), J, -np.inf))
    taken, per = [], {}
    for t in order:
        if not np.isfinite(J[t]) or len(taken) >= k:
            break
        dec = int(math.floor(lm[t]))
        if per.get(dec, 0) >= cap:
            continue
        per[dec] = per.get(dec, 0) + 1
        taken.append(int(t))
    return taken


def run_card(card, tabs, card_index, variant_index, draw_index, sizes, log=say):
    """Sec. 2.4 for one card-variant-history: Sobol scan per class and seed, polish on both objectives, exact
    evaluation of candidates and of a random calibration sample; returns the evaluations and the scan statistics."""
    m_log2, npol, nex, nover, ncal, seeds = sizes
    allexact, stats = [], []
    done = set()

    def do_exact(x, cls, tag, sk, J):
        key = (tuple(np.round(np.asarray(x, float), 12)), int(cls[0]))
        if key in done:
            return
        done.add(key)
        e = exact_eval(card, x, cls)
        jp, jf, inf = fast_eval(card, np.asarray(x, float)[None], cls, tabs)
        e.update(tag=tag, seed_key=sk, J_start=J, J_fast=float(jf[0]), J_fast_pass=float(jp[0]),
                 R_fast_central=float(inf['R_central'][0]))
        allexact.append(e)

    for sk in seeds:
        pol_seed = []
        for cls in card.classes:
            seed = scan_seed(sk, card_index, variant_index, draw_index, cls[0], card.history)
            t0 = time.time()
            U = sobol_points(card.dim, m_log2 + (1 if card.free_osc else 0), seed)
            parts = [fast_eval(card, U[a:a + 8192], cls, tabs) for a in range(0, len(U), 8192)]
            Jp = np.concatenate([q[0] for q in parts])
            Jf = np.concatenate([q[1] for q in parts])
            n_exist = sum(q[2]['n_exist'] for q in parts)
            n_acc = sum(q[2]['n_acc'] for q in parts)
            n_ood = sum(q[2]['n_out_domain'] for q in parts)
            win = np.concatenate([q[2]['window'] for q in parts])
            lm = U[:, 0] * (math.log10(ML_MAX[card.order]) - math.log10(ML_MIN)) + math.log10(ML_MIN)
            half = len(U) // 2
            fin = np.isfinite(Jf)
            jmax_half = float(np.max(np.where(fin[:half], Jf[:half], -np.inf))) if fin[:half].any() else -np.inf
            jmax_all = float(np.max(np.where(fin, Jf, -np.inf))) if fin.any() else -np.inf
            cap = max(1, (npol // 2) // 4)
            starts = [(t, 'pass') for t in _diverse_top(Jp, lm, npol // 2, cap)]
            starts += [(t, 'fail') for t in _diverse_top(Jf, lm, npol // 2, cap)]
            pol, npen = [], 0
            for t, which in starts:
                x, r, pn = polish(card, cls, U[t], which, tabs)
                npen += pn
                pol.append((r, x, which))
            for which in ('pass', 'fail'):
                best = sorted([q for q in pol if q[2] == which and np.isfinite(q[0])], key=lambda q: -q[0])
                for r, x, _ in best[:max(1, nex // 2)]:
                    do_exact(x, cls, 'cand-' + which, sk, r)
                pol_seed.extend((r, x, which, cls) for r, x, _ in best)
            rng = np.random.default_rng(seed + 7)
            accidx = np.nonzero(fin)[0]
            if len(accidx) and ncal > 0:
                for t in rng.choice(accidx, size=min(ncal, len(accidx)), replace=False):
                    do_exact(U[t], cls, 'cal', sk, float(Jf[t]))
            st = dict(seed_key=sk, seed=seed, cls=int(cls[0]), sgn=int(cls[1]), bits=list(cls[2]), n=len(U),
                      n_exist=n_exist, n_accepted=n_acc, n_out_domain=n_ood, n_penalised=npen,
                      Jfail_max_half=jmax_half, Jfail_max_all=jmax_all,
                      Jpass_max_all=float(np.max(np.where(np.isfinite(Jp), Jp, -np.inf))) if np.isfinite(Jp).any()
                      else -np.inf,
                      frac_Jfail_ge_1=float(np.mean(Jf[fin] >= 1.0)) if fin.any() else 0.0,
                      window_median=float(np.median(win)), seconds=time.time() - t0)
            stats.append(st)
            log('    %s %s seed %s class %2d (sgn %+d bits %s): n %d exist %d acc %d ood %d | Jfail max %.3e (half %.3e)'
                ' Jpass max %.3e | polished %d (penalised evals %d) [%.0f s]'
                % (card.name, card.history, sk, cls[0], cls[1], cls[2], len(U), n_exist, n_acc, n_ood, jmax_all,
                   jmax_half, st['Jpass_max_all'], len(pol), npen, time.time() - t0))
        for which in ('pass', 'fail'):
            best = sorted([q for q in pol_seed if q[2] == which], key=lambda q: -q[0])
            for r, x, _, cls in best[:nover // 2]:
                do_exact(x, cls, 'over-' + which, sk, r)
    return dict(exact=allexact, stats=stats)


KEYS_SEQ = dict(R_lo='R_seq_lo', R_hi='R_seq_hi', R_core_lo='R_core_seq_lo', R_core_hi='R_core_seq_hi')


def _rk(e, key, seq=False):
    """A bracket edge of an exact point; seq=True: the sequential values alone (rule variant RV-SEQ)."""
    return e[KEYS_SEQ[key]] if seq else e[key]


def passes(e, tune=TUNE, hier_key='hierarchical', seq=False):
    return (e.get('accepted') and _rk(e, 'R_lo', seq) >= R_THR and _rk(e, 'R_core_lo', seq) >= R_THR / 2
            and not e['DL2'], e.get(hier_key) and e['Delta'] <= tune)


def diagnostics(res, seq=False):
    """Search diagnostics (sec. 3): (a) seed agreement, (b) prefix convergence, (c) calibration."""
    ex = [e for e in res['exact'] if e.get('accepted')]
    st = res['stats']
    seeds = sorted({s['seed_key'] for s in st})
    best = {sk: max([_rk(e, 'R_hi', seq) for e in ex if e['seed_key'] == sk], default=-np.inf) for sk in seeds}
    if len(seeds) >= 2:
        a, b = best[seeds[0]], best[seeds[1]]
        da = (max(a, b) < R_THR / 10) or (min(a, b) > 0 and max(a, b) / min(a, b) <= 1.5)
    else:
        da = False
    ok_b = True
    for sk in seeds:
        half = max([s['Jfail_max_half'] for s in st if s['seed_key'] == sk], default=-np.inf)
        allv = max([s['Jfail_max_all'] for s in st if s['seed_key'] == sk], default=-np.inf)
        if allv >= R_THR / 10 and not (half > 0 and allv <= 1.2 * half):
            ok_b = False
    rc = [(max(e['R_c'], e['R_c_ph']), e) for e in ex if 'R_c' in e]
    prox = [r / e['J_fast'] for r, e in rc if np.isfinite(e.get('J_fast', -np.inf)) and e['J_fast'] > 1e-3 * R_THR]
    wid = [_rk(e, 'R_hi', seq) / r for r, e in rc if r > 1e-3 * R_THR]
    c_prox = float(np.percentile(prox, 95)) if prox else np.inf
    Bw = max(1.0, float(np.percentile(wid, 95))) if wid else 1.0
    jmax = max([s['Jfail_max_all'] for s in st], default=-np.inf)
    if prox:
        ok_c = (c_prox <= 3.0) and (c_prox * Bw * max(jmax, 0.0) < R_THR / 3)
    else:
        ok_c = jmax < 1e-3 * R_THR
    return dict(seed_best=best, a_seed_agreement=bool(da), b_prefix=bool(ok_b), c_prox=c_prox, bracket_width=Bw,
                Jfail_max=jmax, c_calibration=bool(ok_c), all_pass=bool(da and ok_b and ok_c))


def theory_limited_reasons(res, seq=False):
    """Reported reasons for THEORY-LIMITED (sec. 3): 'tail' (the non-tail stages alone stay below R_thr/3 at every
    point), 'configuration' (some point with finite edges has R_lo < R_thr <= R_hi), 'overlap' (the sequential values
    alone stay below R_thr/3 at every point, so only the overlap treatment blocks the FAIL side), 'heavier' (the
    heavier-state rule widened some point), 'near-miss' (otherwise)."""
    ex = [e for e in res['exact'] if e.get('accepted')]
    out = []
    if ex and all(_rk(e, 'R_core_hi', seq) < R_THR / 3 for e in ex):
        out.append('tail')
    if any(_rk(e, 'R_lo', seq) < R_THR <= _rk(e, 'R_hi', seq) and math.isfinite(_rk(e, 'R_lo', seq))
           and math.isfinite(_rk(e, 'R_hi', seq)) for e in ex):
        out.append('configuration')
    if not seq and ex and all(e['R_seq_hi'] < R_THR / 3 for e in ex):
        out.append('overlap')
    if not seq and any(e.get('heavy_overlap', 0) for e in ex):
        out.append('heavier')
    return out or ['near-miss']


def label_of(res, tune=TUNE, hier_key='hierarchical', seq=False):
    """Sec. 3 label for one card and history (with the search diagnostics); seq=True: rule variant RV-SEQ."""
    ex = [e for e in res['exact'] if e.get('accepted')]
    if not ex:
        return 'EMPTY', {}
    flags = [passes(e, tune, hier_key, seq) for e in ex]
    if any(p and g for p, g in flags):
        return 'PASS', {}
    if any(p for p, g in flags):
        return 'FINE-TUNED-ONLY', {}
    if all(_rk(e, 'R_hi', seq) < R_THR / 3 for e in ex):
        dg = diagnostics(res, seq)
        return ('FAIL' if dg['all_pass'] else 'SEARCH-LIMITED'), dg
    return 'THEORY-LIMITED', {}


RANK = {'PASS': 4, 'FINE-TUNED-ONLY': 3, 'THEORY-LIMITED': 2, 'SEARCH-LIMITED': 2, 'FAIL': 1, 'EMPTY': 0}
